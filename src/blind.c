/* SPDX-License-Identifier: GPL-3.0-only */
/* SYNC-free blind ELRS FHSS lock: UID4,5 from CRC-init inversion of parity-valid
 * packets, UID2,3 by brute force over the 2^16 hop seeds. See blind.h.
 *
 * Per-rate constants expected from -D: SF, NPAY, PLEN, CR_DEN, SLOT_S (double,
 * seconds per packet slot), HOP_INT (int, slots per FHSS hop). SEQ_LEN/FC_N/
 * SYNC_CH are fixed by the firmware FHSS. */
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "blind.h"
#include "elrs_crc.h"

#define SEQ_LEN 240
#define FC_N    80
#define SYNC_CH_C 40
#define OTA_VER 4

#define N_SEED   65536
#define MAX_HOPS 400
#define MIN_HOPS 30
#define TOPK     16
#define NPHASE_FINE 16
#define Q_MIN    0.6

/* --- firmware FHSS sequence for one seed index (= build_sequence_single) --- */
static void build_seq(int idx, int u4, int u5, int *seq)
{
    int u2 = idx >> 8, u3 = idx & 0xFF;
    long long seed = (((long long)u2 << 24) | ((long long)u3 << 16) |
                      ((long long)u4 << 8) | (long long)(u5 ^ 4)) & 0x7FFFFFFFLL;
    for (int i = 0; i < SEQ_LEN; i++) {
        int m = i % FC_N;
        seq[i] = (m == 0) ? SYNC_CH_C : (m == SYNC_CH_C ? 0 : m);
    }
    for (int i = 0; i < SEQ_LEN; i++) {
        if (i % FC_N) {
            seed = (214013LL * seed + 2531011LL) % 2147483648LL;
            int r = (int)((seed >> 16) % (FC_N - 1)) + 1;
            int off = (i / FC_N) * FC_N;
            int t = seq[i]; seq[i] = seq[off + r]; seq[off + r] = t;
        }
    }
}

/* max hop-match count over `nphase` sub-hop phases for one seed index
 * (= fhss._score_seeds for a single seed). */
static int score_seed(int idx, int u4, int u5, const double *ms, const int *ch,
                      int npk, int nphase, double hop_s)
{
    int seq[SEQ_LEN];
    build_seq(idx, u4, u5, seq);
    int pos[FC_N][3], cnt[FC_N];
    memset(cnt, 0, sizeof cnt);
    for (int j = 0; j < SEQ_LEN; j++) {
        int c = seq[j];
        pos[c][cnt[c]++] = j;              /* each channel occurs exactly 3x */
    }
    int best = 0, hist[SEQ_LEN];
    for (int ph = 0; ph < nphase; ph++) {
        memset(hist, 0, sizeof hist);
        double shift = (double)ph * hop_s / nphase;
        for (int j = 0; j < npk; j++) {
            int c = ch[j];
            if (c < 0 || c >= FC_N) continue;
            long long k = (long long)floor((ms[j] / 1000.0 - shift) / hop_s);
            for (int p = 0; p < 3; p++) {
                long long off = ((long long)pos[c][p] - k) % SEQ_LEN;
                if (off < 0) off += SEQ_LEN;
                hist[(int)off]++;
            }
        }
        for (int b = 0; b < SEQ_LEN; b++) if (hist[b] > best) best = hist[b];
    }
    return best;
}

/* brute all 2^16 (u2,u3): coarse 1-phase rank, fine NPHASE_FINE on top-16
 * (= fhss.recover). Fills *u2o,*u3o,*sco. */
static void recover(const double *ms, const int *ch, int npk, int u4, int u5,
                    int *u2o, int *u3o, int *sco)
{
    double hop_s = (double)HOP_INT * SLOT_S;
    int *coarse = malloc(sizeof(int) * N_SEED);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static)
#endif
    for (int idx = 0; idx < N_SEED; idx++)
        coarse[idx] = score_seed(idx, u4, u5, ms, ch, npk, 1, hop_s);

    /* top-16 by coarse score (argpartition equivalent) */
    int cand[TOPK];
    char *taken = calloc(N_SEED, 1);
    for (int t = 0; t < TOPK; t++) {
        int bi = -1, bv = -1;
        for (int idx = 0; idx < N_SEED; idx++)
            if (!taken[idx] && coarse[idx] > bv) { bv = coarse[idx]; bi = idx; }
        cand[t] = bi; taken[bi] = 1;
    }
    free(taken);
    free(coarse);

    int fine_max = -1;
    for (int t = 0; t < TOPK; t++) {
        int f = score_seed(cand[t], u4, u5, ms, ch, npk, NPHASE_FINE, hop_s);
        if (f > fine_max) fine_max = f;
    }
    /* winner = smallest tied seed index (bit7 of u2 is masked, so u2 and
     * u2^0x80 share a sequence: pick the smaller). */
    int best_idx = 0x7FFFFFFF;
    for (int t = 0; t < TOPK; t++) {
        int f = score_seed(cand[t], u4, u5, ms, ch, npk, NPHASE_FINE, hop_s);
        if (f == fine_max && cand[t] < best_idx) best_idx = cand[t];
    }
    *u2o = best_idx >> 8;
    *u3o = best_idx & 0xFF;
    *sco = fine_max;
}

/* mode with Counter.most_common(1) tie-break: highest count, ties -> first-seen
 * value. vals[] in 0..255. Returns value; *cnt_out = its count. */
static int mode_firstseen(const int *vals, int n, int *cnt_out)
{
    int cnt[256], first[256];
    for (int i = 0; i < 256; i++) { cnt[i] = 0; first[i] = -1; }
    for (int i = 0; i < n; i++) {
        int v = vals[i];
        if (first[v] < 0) first[v] = i;
        cnt[v]++;
    }
    int bv = 0, bc = -1, bf = 0;
    for (int v = 0; v < 256; v++) {
        if (cnt[v] == 0) continue;
        if (cnt[v] > bc || (cnt[v] == bc && first[v] < bf)) {
            bc = cnt[v]; bv = v; bf = first[v];
        }
    }
    *cnt_out = bc;
    return bv;
}

typedef struct { int u4, u5, n0, c; } ucand_t;

/* uid45(): UID4,5 candidates from CRC-init inversion. Returns count (0 on
 * failure), fills out[] (<= 8 entries). */
static int uid45(const bpkt_t *pk, int n, ucand_t *out)
{
    int hiver = elrs_crc_hi(OTA_VER << 8);

    /* v = [(t, crc_init_of(buf)) for p if par] */
    double *vt = malloc(sizeof(double) * n);
    int *vinit = malloc(sizeof(int) * n);
    int nv = 0;
    for (int i = 0; i < n; i++) {
        if (!pk[i].par) continue;
        vt[nv] = pk[i].t;
        vinit[nv] = elrs_crc_init_of(pk[i].buf);
        nv++;
    }
    if (nv < 3) { free(vt); free(vinit); return 0; }

    /* u4 = mode of crc_hi(init) ^ crc_hi(OTA_VER<<8) */
    int *key = malloc(sizeof(int) * nv);
    for (int i = 0; i < nv; i++) key[i] = elrs_crc_hi(vinit[i]) ^ hiver;
    int c4, u4 = mode_firstseen(key, nv, &c4);
    if (c4 < 3) { free(vt); free(vinit); free(key); return 0; }

    /* sel = packets whose key == u4 */
    double *st = malloc(sizeof(double) * nv);
    int *slo = malloc(sizeof(int) * nv);
    int ns = 0;
    for (int i = 0; i < nv; i++)
        if (key[i] == u4) { st[ns] = vt[i]; slo[ns] = vinit[i] & 0xFF; ns++; }

    double t_ref = st[0];
    int *kk = malloc(sizeof(int) * ns);
    for (int i = 0; i < ns; i++)
        kk[i] = (int)llround((st[i] - t_ref) / SLOT_S);

    /* best (count, n0, u5) over n0 0..255; reverse-sort -> last max n0 */
    int best_c = -1, best_n0 = 0, best_u5 = 0;
    int *u5s = malloc(sizeof(int) * ns);
    for (int n0 = 0; n0 < 256; n0++) {
        for (int i = 0; i < ns; i++) u5s[i] = slo[i] ^ ((n0 + kk[i]) & 255);
        int c, u5 = mode_firstseen(u5s, ns, &c);
        if (c >= best_c) { best_c = c; best_n0 = n0; best_u5 = u5; }
    }

    int nout = 0;
    if (best_c >= 3) {
        int u4s[4], nu4;
        if (PLEN >= 13) { u4s[0] = u4; nu4 = 1; }
        else { for (int hi = 0; hi < 4; hi++) u4s[hi] = (u4 & 0x3F) | (hi << 6); nu4 = 4; }
        for (int i = 0; i < nu4; i++) {
            out[nout].u4 = u4s[i]; out[nout].u5 = best_u5;
            out[nout].n0 = best_n0; out[nout].c = best_c; nout++;
            out[nout].u4 = u4s[i]; out[nout].u5 = best_u5 ^ 128;
            out[nout].n0 = best_n0 ^ 128; out[nout].c = best_c; nout++;
        }
    }
    free(vt); free(vinit); free(key); free(st); free(slo);
    free(kk); free(u5s);
    return nout;
}

int blind_lock(const bpkt_t *pk, int n, int uid_out[4], double *q_out, double *q2_out)
{
    ucand_t cands[8];
    int nc = uid45(pk, n, cands);
    if (nc == 0) return 0;

    /* hops = [(t*1000, ch) for p if |cfo|<50kHz][:400] */
    double *ms = malloc(sizeof(double) * MAX_HOPS);
    int *ch = malloc(sizeof(int) * MAX_HOPS);
    int nh = 0;
    for (int i = 0; i < n && nh < MAX_HOPS; i++) {
        if (fabs(pk[i].cfo) < 50e3) { ms[nh] = pk[i].t * 1000.0; ch[nh] = pk[i].ch; nh++; }
    }
    if (nh < MIN_HOPS) { free(ms); free(ch); return 0; }

    /* one result (q,u2,u3,u4,u5) per candidate */
    double rq[8]; int ru2[8], ru3[8], ru4[8], ru5[8];
    for (int i = 0; i < nc; i++) {
        int u2, u3, sc;
        recover(ms, ch, nh, cands[i].u4, cands[i].u5, &u2, &u3, &sc);
        rq[i] = (double)sc / (nh > 0 ? nh : 1);
        ru2[i] = u2; ru3[i] = u3; ru4[i] = cands[i].u4; ru5[i] = cands[i].u5;
    }
    free(ms); free(ch);

    /* res.sort(reverse=True) on (q,u2,u3,u4,u5): pick best, track second */
    int bi = 0;
    for (int i = 1; i < nc; i++) {
        if (rq[i] > rq[bi] ||
            (rq[i] == rq[bi] && (ru2[i] > ru2[bi] ||
             (ru2[i] == ru2[bi] && (ru3[i] > ru3[bi] ||
              (ru3[i] == ru3[bi] && (ru4[i] > ru4[bi] ||
               (ru4[i] == ru4[bi] && ru5[i] > ru5[bi]))))))))
            bi = i;
    }
    if (rq[bi] < Q_MIN) return 0;

    double q2 = 0.0;
    for (int i = 0; i < nc; i++) if (i != bi && rq[i] > q2) q2 = rq[i];

    uid_out[0] = ru2[bi]; uid_out[1] = ru3[bi];
    uid_out[2] = ru4[bi]; uid_out[3] = ru5[bi];
    *q_out = rq[bi];
    *q2_out = q2;
    return 1;
}

void blind_init(void) { elrs_crc_init(); }
