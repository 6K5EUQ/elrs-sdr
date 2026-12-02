/* SPDX-License-Identifier: GPL-3.0-only */
/* SYNC-free blind ELRS FHSS lock: recover the full UID (u2,u3,u4,u5) from a
 * list of detected packets with no SYNC packet. Per-rate constants (SF, NPAY,
 * PLEN, CR_DEN, SLOT_S, HOP_INT) come from -D flags at compile time. */
#ifndef BLIND_H
#define BLIND_H

typedef struct {
    double t;              /* packet time, seconds                         */
    int ch;               /* channel 0..79                                */
    double cfo;            /* carrier freq offset, Hz                      */
    unsigned char buf[16]; /* PLEN payload bytes                           */
    int par;              /* parity_ok (1/0)                              */
} bpkt_t;

/* Returns 1 and fills uid_out[4]={u2,u3,u4,u5}, *q_out (best hop-match ratio)
 * and *q2_out (second-best candidate's ratio, 0 if none) on lock; 0 if no lock
 * (best q < 0.6). */
int  blind_lock(const bpkt_t *pk, int n, int uid_out[4], double *q_out, double *q2_out);

/* Build CRC tables (wraps elrs_crc_init()); call once before blind_lock. */
void blind_init(void);

#endif
