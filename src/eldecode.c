/* SPDX-License-Identifier: GPL-3.0-only */
/* Telemetry decode + reassembly stage: OTA CRC (nonce brute), then MAVLink2 and
 * CRSF reassembly with per-window JSON output.
 * Per packet: OTA CRC (SYNC from its own UID bytes, others by nonce brute
 * force), DATA-DL chunks reassembled into MAVLink2 or CRSF frames with
 * link-mode auto-lock, and one JSON line per window (eldecode_emit).
 * Not thread-safe: call feed and emit from the same thread. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "elrs_crc.h"
#include "eldecode.h"

#define OTA_VER    4
#define LOCK_HITS  3      /* valid frames needed to lock a link mode */
#define MISS_MAX   20     /* empty DATA packets in a row before unlocking */

enum { LINK_NONE = 0, LINK_MAV = 1, LINK_CRSF = 2 };

/* ---- growable arrays ---------------------------------------------------- */
#define GROW(ptr, cap, need) do { \
    if ((need) > (cap)) { \
        (cap) = (cap) ? (cap) * 2 : 256; \
        if ((cap) < (need)) (cap) = (need); \
        (ptr) = realloc((ptr), (size_t)(cap) * sizeof *(ptr)); \
        if (!(ptr)) { perror("eldecode: realloc"); exit(1); } \
    } } while (0)

/* ---- state -------------------------------------------------------------- */
static int uid4, uid5;

/* link-mode state */
static int link_mode, link_mav_hits, link_crsf_hits, link_miss;

/* MAVLink reassembly buffer. Positions are logical (the buffer only grows);
 * store[] holds logical bytes [mav_off, mav_n). */
static unsigned char *mav_store; static long mav_cap;
static long mav_off, mav_n, mav_pos;

/* CRSF reassembly buffer: live bytes are crsf_store[crsf_head .. crsf_len). */
static unsigned char *crsf_store; static long crsf_cap;
static long crsf_head, crsf_len;
static unsigned char crsf_tab[256];

/* per-window batch counters */
typedef struct { double ms, snr, cfo; int ch; } pkt_t;
typedef struct { unsigned char v[5]; } sync_t;
static pkt_t  *pkts;  static long npkts,  pkts_cap;
static sync_t *syncs; static long nsyncs, syncs_cap;
static long crc_n, crc_okn;

/* frame counts keyed by msgid (MAVLink) or 0x10000|ftype (CRSF), insertion order */
typedef struct { int key; long cnt; } msgcnt_t;
static msgcnt_t *msgs; static long nmsgs, msgs_cap;

/* telem: last sane value per field, insertion order (like a Python dict) */
enum { K_LAT, K_LON, K_ALT, K_ROLL, K_PITCH, K_YAW, K_ASP, K_GSP, K_HDG,
       K_CLIMB, K_VOLT, K_CUR, K_N };
static const char *const KNAME[K_N] = { "lat", "lon", "alt", "roll", "pitch",
    "yaw", "asp", "gsp", "hdg", "climb", "volt", "cur" };
/* physical ranges -- drop frames broken by reassembly misalignment */
static const double KLO[K_N] = { -90, -180, -500, -3.2, -3.2, -3.2, 0, 0, 0, -30, 0, -300 };
static const double KHI[K_N] = { 90, 180, 20000, 3.2, 3.2, 3.2, 120, 120, 360, 30, 60, 300 };
typedef struct { int key; double v; int is_int; } val_t;
static val_t telem[K_N]; static int ntelem;

/* ---- telem / counters --------------------------------------------------- */
static void count_msg(int key) {
    for (long i = 0; i < nmsgs; i++)
        if (msgs[i].key == key) { msgs[i].cnt++; return; }
    GROW(msgs, msgs_cap, nmsgs + 1);
    msgs[nmsgs].key = key; msgs[nmsgs].cnt = 1; nmsgs++;
}

/* telem.update(vals) if every value is in physical range */
static void telem_update(const val_t *vals, int n) {
    for (int i = 0; i < n; i++) {
        double v = vals[i].v;
        if (v != v) return;                                   /* NaN */
        if (!(KLO[vals[i].key] <= v && v <= KHI[vals[i].key])) return;
    }
    for (int i = 0; i < n; i++) {
        int j;
        for (j = 0; j < ntelem; j++) if (telem[j].key == vals[i].key) break;
        if (j == ntelem) ntelem++;
        telem[j] = vals[i];
    }
}

#define VAL(k, x, isint) do { vals[nv].key = (k); vals[nv].v = (double)(x); \
                              vals[nv].is_int = (isint); nv++; } while (0)

/* ---- little/big-endian field readers ------------------------------------ */
static unsigned le16(const unsigned char *p) { return p[0] | (p[1] << 8); }
static int le16s(const unsigned char *p) { return (short)le16(p); }
static int le32s(const unsigned char *p) {
    return (int)((unsigned)p[0] | ((unsigned)p[1] << 8) | ((unsigned)p[2] << 16) | ((unsigned)p[3] << 24));
}
static float lef32(const unsigned char *p) {
    unsigned u = (unsigned)le32s(p); float f; memcpy(&f, &u, 4); return f;
}
static unsigned be16(const unsigned char *p) { return (p[0] << 8) | p[1]; }
static int be16s(const unsigned char *p) { return (short)be16(p); }
static int be32s(const unsigned char *p) {
    return (int)(((unsigned)p[0] << 24) | ((unsigned)p[1] << 16) | ((unsigned)p[2] << 8) | (unsigned)p[3]);
}

/* ---- MAVLink2 streaming reassembler ------------------------------------- */
static int mav_known(int id) {
    switch (id) {
    case 0: case 1: case 24: case 30: case 33: case 42: case 36: case 65:
    case 74: case 141: case 147: case 230: case 241: case 245: case 253:
        return 1;
    }
    return 0;
}

static void mav_clear(void) { mav_off = 0; mav_n = 0; }   /* mav read position kept across windows */

/* Append the DATA chunk (buf[1..PLEN-3]) and parse complete 0xFD frames.
 * Returns the count of known-msgid frames; commit=0 only counts. */
static int feed_mav(const unsigned char *buf, int commit) {
    int nchunk = PLEN >= 13 ? PLEN - 3 : PLEN - 2;   /* OTA-13: 2 CRC bytes; OTA-8: 1 CRC byte (buf[PLEN-2] is data) */
    /* drop bytes that can never be read again (logical index < mav_pos) */
    long keep = mav_pos < mav_n ? mav_pos : mav_n;
    if (keep > mav_off) {
        memmove(mav_store, mav_store + (keep - mav_off), (size_t)(mav_n - keep));
        mav_off = keep;
    }
    GROW(mav_store, mav_cap, mav_n - mav_off + nchunk);
    memcpy(mav_store + (mav_n - mav_off), buf + 1, (size_t)nchunk);
    mav_n += nchunk;

    long n = mav_n;
    int hits = 0;
    while (mav_pos + 2 <= n) {
        const unsigned char *f = mav_store + (mav_pos - mav_off);
        if (f[0] != 0xFD) { mav_pos++; continue; }
        int ln = f[1];
        long end = mav_pos + 12 + ln;
        if (end > n) break;                          /* incomplete -> wait */
        long base = mav_pos + 10;
        const unsigned char *b = f + 10;             /* payload start */
        int msgid = f[7] | (f[8] << 8) | (f[9] << 16);
        if (!mav_known(msgid)) { mav_pos++; continue; }   /* misaligned start */
        hits++;
        if (!commit) { mav_pos = end; continue; }
        val_t vals[5]; int nv = 0;
        /* cockpit values at common.xml offsets from the payload start */
        if (msgid == 24 && base + 16 <= n) {             /* GPS_RAW_INT */
            VAL(K_LAT, le32s(b + 8) / 1e7, 0); VAL(K_LON, le32s(b + 12) / 1e7, 0);
        } else if (msgid == 33 && base + 20 <= n) {      /* GLOBAL_POSITION_INT */
            VAL(K_LAT, le32s(b + 4) / 1e7, 0); VAL(K_LON, le32s(b + 8) / 1e7, 0);
            VAL(K_ALT, le32s(b + 12) / 1000.0, 0);
        } else if (msgid == 30 && base + 16 <= n) {      /* ATTITUDE (rad) */
            VAL(K_ROLL, lef32(b + 4), 0); VAL(K_PITCH, lef32(b + 8), 0);
            VAL(K_YAW, lef32(b + 12), 0);
        } else if (msgid == 74 && base + 20 <= n) {      /* VFR_HUD */
            VAL(K_ASP, lef32(b), 0); VAL(K_GSP, lef32(b + 4), 0);
            VAL(K_HDG, le16s(b + 8), 1);
            VAL(K_ALT, lef32(b + 12), 0); VAL(K_CLIMB, lef32(b + 16), 0);
        } else if (msgid == 1 && base + 18 <= n) {       /* SYS_STATUS: mV, 10 mA */
            VAL(K_VOLT, le16(b + 14) / 1000.0, 0); VAL(K_CUR, le16s(b + 16) / 100.0, 0);
        }
        count_msg(msgid);
        if (nv) telem_update(vals, nv);
        mav_pos = end;
    }
    return hits;
}

/* ---- CRSF telemetry reassembler ----------------------------------------- */
static int crc8(const unsigned char *d, int n) {
    int c = 0;
    for (int i = 0; i < n; i++) c = crsf_tab[(c ^ d[i]) & 0xFF];
    return c;
}

static void crsf_clear(void) { crsf_head = crsf_len = 0; }

/* Append the DATA chunk and parse [addr][len][type][payload..][crc8] frames,
 * resyncing on a plausible (addr,len) and a valid crc8. Returns the count of
 * valid frames; commit=0 only counts. Sensor payloads are big-endian. */
static int feed_crsf(const unsigned char *buf, int commit) {
    int nchunk = PLEN >= 13 ? PLEN - 3 : PLEN - 2;   /* OTA-13: 2 CRC bytes; OTA-8: 1 CRC byte (buf[PLEN-2] is data) */
    if (crsf_head) {
        memmove(crsf_store, crsf_store + crsf_head, (size_t)(crsf_len - crsf_head));
        crsf_len -= crsf_head; crsf_head = 0;
    }
    GROW(crsf_store, crsf_cap, crsf_len + nchunk);
    memcpy(crsf_store + crsf_len, buf + 1, (size_t)nchunk);
    crsf_len += nchunk;

    int hits = 0;
    while (crsf_len - crsf_head >= 4) {
        const unsigned char *f = crsf_store + crsf_head;
        if (f[0] != 0xEA && f[0] != 0xC8 && f[0] != 0xEE && f[0] != 0x00) { crsf_head++; continue; }
        int ln = f[1];
        if (ln < 2 || ln > 62) { crsf_head++; continue; }    /* len = type+payload+crc */
        int total = ln + 2;
        if (crsf_len - crsf_head < total) break;             /* incomplete -> wait */
        if (crc8(f + 2, total - 3) != f[total - 1]) { crsf_head++; continue; }
        int ftype = f[2];
        const unsigned char *pl = f + 3;
        int npl = total - 4;
        val_t vals[5]; int nv = 0;
        if (ftype == 0x02 && npl >= 14) {                    /* GPS */
            VAL(K_LAT, be32s(pl) / 1e7, 0); VAL(K_LON, be32s(pl + 4) / 1e7, 0);
            VAL(K_GSP, be16(pl + 8) / 36.0, 0); VAL(K_HDG, be16(pl + 10) / 100.0, 0);
            VAL(K_ALT, (int)be16(pl + 12) - 1000, 1);
        } else if (ftype == 0x08 && npl >= 8) {              /* BATTERY_SENSOR */
            VAL(K_VOLT, be16(pl) / 100.0, 0); VAL(K_CUR, be16(pl + 2) / 100.0, 0);
        } else if (ftype == 0x1E && npl >= 6) {              /* ATTITUDE (pitch,roll,yaw) */
            VAL(K_ROLL, be16s(pl + 2) / 10000.0, 0); VAL(K_PITCH, be16s(pl) / 10000.0, 0);
            VAL(K_YAW, be16s(pl + 4) / 10000.0, 0);
        } else if (ftype == 0x09 && npl >= 2) {              /* BARO_ALTITUDE */
            unsigned raw = be16(pl);
            /* bit15=1 -> decimetres, 0 -> metres with a -10000 m offset */
            if (raw & 0x8000) VAL(K_ALT, (raw & 0x7FFF) / 10.0, 0);
            else              VAL(K_ALT, (int)raw - 10000, 1);
        } else if (ftype == 0x07 && npl >= 2) {              /* VARIO */
            VAL(K_CLIMB, be16s(pl) / 100.0, 0);
        }
        hits++;
        if (commit) {
            count_msg(0x10000 | ftype);
            if (nv) telem_update(vals, nv);
        }
        crsf_head += total;
    }
    return hits;
}

/* ---- link-mode dispatch (forced mode, else auto-lock) ------------------- */
static void feed_data(const unsigned char *buf) {
    if (link_mode == LINK_MAV || link_mode == LINK_CRSF) {
        int hits = link_mode == LINK_MAV ? feed_mav(buf, 1) : feed_crsf(buf, 1);
        if (hits == 0) {
            if (++link_miss >= MISS_MAX) {           /* telem lost -> search again */
                link_mode = LINK_NONE; link_miss = 0;
                mav_clear(); crsf_clear();
            }
        } else {
            link_miss = 0;
        }
        return;
    }
    /* searching: feed both, count valid frames, no telem update */
    link_mav_hits  += feed_mav(buf, 0);
    link_crsf_hits += feed_crsf(buf, 0);
    if (link_mav_hits >= LOCK_HITS && link_mav_hits > link_crsf_hits) {
        link_mode = LINK_MAV; link_miss = 0;
        crsf_clear();                                /* drop the losing buffer */
    } else if (link_crsf_hits >= LOCK_HITS && link_crsf_hits > link_mav_hits) {
        link_mode = LINK_CRSF; link_miss = 0;
        mav_clear(); mav_pos = 0;
    }
}

/* ---- public API --------------------------------------------------------- */
void eldecode_init(int mode) {
    elrs_crc_init();
    for (int i = 0; i < 256; i++) {
        int c = i;
        for (int b = 0; b < 8; b++) c = (c & 0x80) ? ((c << 1) ^ 0xD5) & 0xFF : (c << 1) & 0xFF;
        crsf_tab[i] = (unsigned char)c;
    }
    link_mode = mode == 1 ? LINK_MAV : mode == 2 ? LINK_CRSF : LINK_NONE;
    link_mav_hits = link_crsf_hits = link_miss = 0;
    mav_off = mav_n = mav_pos = 0;
    crsf_head = crsf_len = 0;
    npkts = nsyncs = nmsgs = 0; crc_n = crc_okn = 0; ntelem = 0;
}

void eldecode_set_uid(int u4, int u5) { uid4 = u4; uid5 = u5; }

void eldecode_feed(double t, int ch, double cfo, double snr,
                   const unsigned char *buf, int par_ok) {
    (void)par_ok;                                    /* accepted but not used here */
    int typ = buf[0] & 3;
    int ok;
    if (typ == 2) {
        /* SYNC: nonce 0, init from the packet's own UID4,5 (works in blind mode) */
        int isync = ((buf[5] << 8) | buf[6]) ^ (OTA_VER << 8);
        ok = elrs_crc_ok(buf, isync);
    } else {
        /* RC/DATA/LINK: brute-force the nonce; valid only if exactly one fits */
        int init = elrs_crc_init_from_uid(uid4, uid5, 0), nhit = 0;
        for (int n = 0; n < 256 && nhit < 2; n++)
            if (elrs_crc_ok(buf, init ^ n)) nhit++;
        ok = nhit == 1;
    }

    crc_n++;
    crc_okn += ok;
    if (fabs(cfo) < 50) {                            /* channels we can trust (FHSS matching) */
        GROW(pkts, pkts_cap, npkts + 1);
        pkts[npkts].ms = t * 1000; pkts[npkts].ch = ch;
        pkts[npkts].snr = snr; pkts[npkts].cfo = cfo; npkts++;
    }
    if (typ == 2 && ok) {                            /* UID4, UID5, fhssIndex, nonce, rfRate */
        GROW(syncs, syncs_cap, nsyncs + 1);
        unsigned char *s = syncs[nsyncs++].v;
        s[0] = buf[5]; s[1] = buf[6]; s[2] = buf[1]; s[3] = buf[2]; s[4] = buf[3];
    }
    if (typ == 1 && ok) feed_data(buf);
}

/* Python repr(float): shortest digits that round-trip; exponent form outside
 * 1e-4 <= |x| < 1e16. */
static void put_repr(double x) {
    char e[40];
    int p;
    if (x == 0) { fputs(signbit(x) ? "-0.0" : "0.0", stdout); return; }
    for (p = 0; p < 17; p++) {
        snprintf(e, sizeof e, "%.*e", p, x);
        if (strtod(e, NULL) == x) break;
    }
    int ex = atoi(strchr(e, 'e') + 1);
    if (ex < -4 || ex >= 16) { fputs(e, stdout); return; }
    int dec = p - ex;
    printf("%.*f", dec < 1 ? 1 : dec, x);
}

static void put_num_or_null(double x) {
    if (isfinite(x)) put_repr(x); else fputs("null", stdout);
}

void eldecode_emit(double t0, const char *rate, double period_ms, int final) {
    fputs("{\"t0\":", stdout); put_num_or_null(t0);
    fputs(",\"rate\":", stdout);
    if (rate) {
        putchar('"');
        for (const char *c = rate; *c; c++) {
            if (*c == '"' || *c == '\\') putchar('\\');
            putchar(*c);
        }
        putchar('"');
    } else fputs("null", stdout);
    fputs(",\"period_ms\":", stdout); put_num_or_null(period_ms);
    printf(",\"uid45\":[%d,%d],\"pkts\":[", uid4, uid5);
    /* glibc %.1f is correctly rounded (ties to even), same as Python round(x,1) */
    for (long i = 0; i < npkts; i++)
        printf("%s[%.1f,%d,%.1f,%.1f]", i ? "," : "", pkts[i].ms, pkts[i].ch,
               pkts[i].snr, pkts[i].cfo);
    fputs("],\"syncs\":[", stdout);
    for (long i = 0; i < nsyncs; i++) {
        const unsigned char *s = syncs[i].v;
        printf("%s[%d,%d,%d,%d,%d]", i ? "," : "", s[0], s[1], s[2], s[3], s[4]);
    }
    printf("],\"crc_n\":%ld,\"crc_ok\":%ld,\"mav\":{", crc_n, crc_okn);
    for (long i = 0; i < nmsgs; i++)
        printf("%s\"%d\":%ld", i ? "," : "", msgs[i].key, msgs[i].cnt);
    fputs("},\"telem\":{", stdout);
    for (int i = 0; i < ntelem; i++) {
        printf("%s\"%s\":", i ? "," : "", KNAME[telem[i].key]);
        if (telem[i].is_int) printf("%ld", (long)telem[i].v);
        else put_repr(telem[i].v);
    }
    fputs("},\"link\":", stdout);
    fputs(link_mode == LINK_MAV ? "\"mav\"" : link_mode == LINK_CRSF ? "\"crsf\"" : "null", stdout);
    fputs("}\n", stdout);
    fflush(stdout);

    if (!final) {      /* reassembly buffers are kept: frames span windows */
        npkts = nsyncs = nmsgs = 0;
        crc_n = crc_okn = 0;
        ntelem = 0;
    }
}
