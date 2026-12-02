/* SPDX-License-Identifier: GPL-3.0-only */
/* CR_LI map (see crli.c). Dimensions come from the per-rate -D flags. */
#ifndef CRLI_H
#define CRLI_H

typedef struct {
    int nO, nb;              /* nO = NPAY*SF code bits, nb = PLEN*8 payload bits */
    unsigned char *c;        /* nO      additive constant */
    unsigned char *H;        /* nb x nO left inverse  (p = H.(O^c)) */
    unsigned char *P;        /* (nO-nb) x nO parity   (P.(O^c)=0) */
} crli_map_t;

void crli_build(crli_map_t *m);
void crli_free(crli_map_t *m);
/* O: nO symbol bits (gray_decode((sym-1)%N) LSB-first per symbol). Writes PLEN
 * payload bytes, returns parity_ok (1/0). */
int crli_decode(const crli_map_t *m, const unsigned char *O, unsigned char *payload_out);

#endif
