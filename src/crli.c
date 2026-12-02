/* SPDX-License-Identifier: GPL-3.0-only */
/* SX128x LoRa long-interleaving (CR_LI) map, generated algorithmically.
 * Generates the SX128x CR_LI map: O = c XOR G.p over GF(2). Produces c, and the decode
 * side H (left inverse, p = H.(O^c)) and P (parity, P.(O^c)=0 for a codeword).
 * SF, PLEN (payload bytes) and CR_DEN come from the per-rate -D flags, so each
 * elrs_demod_<rate> binary bakes in its own map dimensions. */
#include <stdlib.h>
#include <string.h>
#include "crli.h"

#define NB   (PLEN*8)                 /* payload bits */
/* code bits = CR_DEN * nibbles; NPAY = 2 + ceil(coded/SF), so nO = NPAY*SF */
#define NO   (NPAY*SF)

/* additive-constant payload p0 (c = G.p0), truncated to PLEN bytes; origin unknown */
static const unsigned char P0_SEQ[13] =
    {0xff,0xfe,0xfc,0xf8,0xf0,0xe1,0xc2,0x85,0x0b,0x17,0x2f,0x5e,0xbc};
/* parity planes pA,pC,pB,pD -> data bit each excludes */
static const int PARITY_EXCL[4] = {3,0,2,1};

/* one plane-major code slot -> up to 3 payload-bit indices it XORs (SF-independent).
 * Order [d0,d1,d2,d3, parity...] x nnib nibbles. Returns the count (1 or 3). */
static int stream_slot(int idx, int bits[3]){
    int nnib = PLEN*2;
    int plane = idx/nnib, n = idx%nnib, d0=4*n;
    if(plane<4){ bits[0]=d0+plane; return 1; }
    int excl=PARITY_EXCL[plane-4], c=0;
    for(int j=0;j<4;j++) if(j!=excl) bits[c++]=d0+j;
    return 3;
}

/* GF(2) matrices as row-major uint8 (0/1). row r, col c -> M[r*ncol+c]. */

static void gf2_inv(const unsigned char *S, int n, unsigned char *out){
    /* out = S^-1, n x n; S assumed invertible over GF(2) */
    int w=2*n; unsigned char *A=calloc((size_t)n*w,1);
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++) A[i*w+j]=S[i*n+j]&1; A[i*w+n+i]=1; }
    for(int col=0;col<n;col++){
        int piv=-1; for(int r=col;r<n;r++) if(A[r*w+col]){ piv=r; break; }
        for(int j=0;j<w;j++){ unsigned char t=A[col*w+j]; A[col*w+j]=A[piv*w+j]; A[piv*w+j]=t; }
        for(int r=0;r<n;r++){ if(r==col||!A[r*w+col]) continue;
            for(int j=0;j<w;j++) A[r*w+j]^=A[col*w+j]; }
    }
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) out[i*n+j]=A[i*w+n+j];
    free(A);
}

void crli_build(crli_map_t *m){
    int sf=SF, nb=NB, nO=NO, nsym=NPAY;
    int coded = CR_DEN * (PLEN*2);
    m->nO=nO; m->nb=nb;
    m->c = calloc(nO,1);
    m->H = calloc((size_t)nb*nO,1);
    m->P = calloc((size_t)(nO-nb)*nO,1);
    unsigned char *W = calloc((size_t)nO*nb,1);
    unsigned char *G = calloc((size_t)nO*nb,1);

    /* reserved slots + sum rows (two regimes split at SF7) */
    char *reserved = calloc((size_t)nsym*sf,1);   /* (s,k) reserved? */
    if(sf<=6){ for(int s=0;s<2;s++) for(int k=0;k<sf;k++) reserved[s*sf+k]=1; }
    else { for(int s=0;s<8;s++){ reserved[s*sf+0]=1; reserved[s*sf+1]=1; } }

    /* step 3: place plane-major stream into W over the non-reserved slots */
    int *slot_src = malloc(sizeof(int)*nsym*sf);
    for(int i=0;i<nsym*sf;i++) slot_src[i]=-1;
    int idx=0;
    for(int s=0;s<nsym;s++) for(int k=0;k<sf;k++){
        if(reserved[s*sf+k]) continue;
        int src = idx<coded ? idx : 1+(idx-coded);
        int bits[3], nbit=stream_slot(src,bits);
        for(int b=0;b<nbit;b++) W[(s*sf+k)*nb + bits[b]] ^= 1;
        if(idx<coded) slot_src[s*sf+k]=idx;
        idx++;
    }
    /* SF>=7 sum rows: column 1 of first 8 symbols = XOR of that symbol's k=2..sf-1 */
    if(sf>=7) for(int s=0;s<8;s++){
        unsigned char *dst=&W[(s*sf+1)*nb];
        for(int k=2;k<sf;k++){ int src=slot_src[s*sf+k]; if(src<0) continue;
            int bits[3], nbit=stream_slot(src,bits);
            for(int b=0;b<nbit;b++) dst[bits[b]] ^= 1; }
    }

    /* step 4: per-symbol stride-2 suffix XOR  G[b+m] = W[b+m]^W[b+m+2]^... */
    for(int s=0;s<nsym;s++){ int base=s*sf;
        for(int mrow=0;mrow<sf;mrow++){ unsigned char *g=&G[(base+mrow)*nb];
            for(int t=mrow;t<sf;t+=2){ unsigned char *w=&W[(base+t)*nb];
                for(int j=0;j<nb;j++) g[j]^=w[j]; } } }

    /* c = G.p0 (p0 = P0_SEQ[:PLEN] bits LSB-first) */
    for(int row=0;row<nO;row++){ int acc=0; unsigned char *g=&G[row*nb];
        for(int byte=0;byte<PLEN;byte++) for(int bit=0;bit<8;bit++)
            if((P0_SEQ[byte]>>bit)&1) acc^=g[byte*8+bit];
        m->c[row]=acc&1; }

    /* left inverse H (nb x nO) + parity P ((nO-nb) x nO) from G.
     * Gaussian elimination on M = G^T (nb x nO): find nb pivot columns. */
    unsigned char *M = malloc((size_t)nb*nO);
    for(int i=0;i<nb;i++) for(int j=0;j<nO;j++) M[i*nO+j]=G[j*nb+i]&1;
    int *piv_cols=malloc(sizeof(int)*nb), npiv=0, r=0;
    char *is_piv=calloc(nO,1);
    for(int col=0;col<nO && r<nb;col++){
        int p=-1; for(int rr=r;rr<nb;rr++) if(M[rr*nO+col]){ p=rr; break; }
        if(p<0) continue;
        for(int j=0;j<nO;j++){ unsigned char t=M[r*nO+j]; M[r*nO+j]=M[p*nO+j]; M[p*nO+j]=t; }
        for(int rr=0;rr<nb;rr++){ if(rr==r||!M[rr*nO+col]) continue;
            for(int j=0;j<nO;j++) M[rr*nO+j]^=M[r*nO+j]; }
        piv_cols[npiv++]=col; is_piv[col]=1; r++;
    }
    /* Sinv = inverse of G restricted to pivot rows (nb x nb) */
    unsigned char *S=malloc((size_t)nb*nb), *Sinv=malloc((size_t)nb*nb);
    for(int i=0;i<nb;i++) for(int j=0;j<nb;j++) S[i*nb+j]=G[piv_cols[i]*nb+j]&1;
    gf2_inv(S,nb,Sinv);
    /* H[:,piv_cols] = Sinv */
    for(int i=0;i<nb;i++) for(int j=0;j<nb;j++) m->H[i*nO + piv_cols[j]]=Sinv[i*nb+j];
    /* P: one row per non-pivot column j: row[j]=1, row[piv_cols]^=G[j].Sinv */
    int pr=0;
    for(int j=0;j<nO;j++){ if(is_piv[j]) continue;
        unsigned char *prow=&m->P[pr*nO];
        prow[j]=1;
        for(int col=0;col<nb;col++){ int acc=0;
            for(int i=0;i<nb;i++) if(G[j*nb+i]) acc^=Sinv[i*nb+col];
            if(acc&1) prow[piv_cols[col]]^=1; }
        pr++;
    }

    free(W); free(G); free(reserved); free(slot_src);
    free(M); free(piv_cols); free(is_piv); free(S); free(Sinv);
}

void crli_free(crli_map_t *m){ free(m->c); free(m->H); free(m->P); m->c=m->H=m->P=NULL; }

/* payload bytes from the O bitstream: e = O^c; parity_ok = (P.e==0); p = H.e */
int crli_decode(const crli_map_t *m, const unsigned char *O, unsigned char *payload_out){
    int nO=m->nO, nb=m->nb;
    unsigned char *e=malloc(nO);
    for(int i=0;i<nO;i++) e[i]=(O[i]^m->c[i])&1;
    int par_ok=1;
    for(int i=0;i<nO-nb;i++){ int acc=0; const unsigned char *pr=&m->P[i*nO];
        for(int j=0;j<nO;j++) if(pr[j]) acc^=e[j];
        if(acc&1){ par_ok=0; break; } }
    memset(payload_out,0,PLEN);
    for(int i=0;i<nb;i++){ int acc=0; const unsigned char *h=&m->H[i*nO];
        for(int j=0;j<nO;j++) if(h[j]) acc^=e[j];
        if(acc&1) payload_out[i/8] |= 1<<(i%8); }   /* LSB-first per byte */
    free(e);
    return par_ok;
}
