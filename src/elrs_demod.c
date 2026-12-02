/* SPDX-License-Identifier: GPL-3.0-only */
/* elrs_demod.c — ExpressLRS 2.4GHz (SX1280) LoRa decoder, one binary per rate.
 *
 * Give it an IQ file; it finds every ELRS channel inside the captured band,
 * channelizes them (FFT overlap-save filter bank = LPF + decimate per channel),
 * and demodulates every burst to its NPAY symbols -> NPAY*SF gray-decoded bits.
 * By default it prints one raw "PKT ... bits:" line per burst (input to the
 * inspection or external tools). With --decode it runs the full chain in C: CR_LI inverse
 * (crli.c) + OTA CRC (elrs_crc.c) + blind UID lock from the hop pattern
 * (blind.c) + MAVLink/CRSF reassembly (eldecode.c), emitting one JSON line.
 * SF / NPAY / PLEN / CR_DEN / SLOT_S / HOP_INT are per-rate -D constants.
 *
 * Input: SigMF (.sigmf-data / .sigmf-meta: sample rate, centre frequency and
 * datatype ci16_le / cf32_le read from the meta) or a raw interleaved file
 * (.sc16 = int16 I,Q,...; .cf32 = float I,Q,...) with -s/-f given.
 * The file is streamed in segments, so multi-GB 61.44 MSPS captures are fine.
 *
 * Usage:  ./elrs_demod <iq_file> -s <sample_rate_hz> -f <center_freq_hz>
 *           [-a 0|1]  demod channels the ADC aliases in from outside the band (default 1)
 *           [-u u0,..,u5]  pin the UID (only u2..u5 are used)
 *           [--decode [--mav|--crsf] [--blind]]  full decode -> JSON (else raw PKT lines)
 *           [--rate <name> --period <ms> --t0 <unix_s>]  JSON metadata fields
 *           [--interval <s>]  emit JSON every <s> of stream time (continuous decode)
 *           [--count-parity]  print only the count of parity-valid packets (rate detect)
 *           [--dehop]  reverse-FHSS single-channel tracking (needs -u)
 *   e.g.  ./elrs_demod cap.sc16 -s 61440000 -f 2439900000 -a 1
 *         ./elrs_demod cap.sc16 -s 61440000 -f 2439900000 --decode --blind --rate 333Full --period 3.003
 * Default output (stdout, time-sorted):
 *   PKT ch<N> t<s> cfo<kHz> snr<preamble> syms:<NPAY symbols> bits:<NPAY*SF bits>
 * ELRS_DBG=1 adds per-burst sync details and per-symbol energy/snr on stderr.
 */
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <pthread.h>
#include <fftw3.h>                         /* after complex.h: fftwf_complex = float complex */
#include "crli.h"
#include "elrs_crc.h"
#include "eldecode.h"
#include "blind.h"
#ifdef _OPENMP
#include <omp.h>
#endif

/* ---- link parameters (333Hz Full = SF5/BW812.5k/CR_LI_4_8/OTA8) ---- */
#ifndef SF
#define SF        5
#endif
#define N         (1<<SF)          /* 32 bins */
#define OS        4                /* oversample at baseband */
#define NSYM      (N*OS)           /* 128 samples/symbol at fs_bb */
#define BW        812500.0
#define FS_BB     (BW*OS)          /* 3.25 MHz baseband */
#ifndef NPAY
#define NPAY      44
#endif               /* data symbols per OTA8 packet (measured:
                                      s0..s43; a half-symbol tail after s43
                                      always repeats s43's bin -> no data) */
#ifndef NPRE
#define NPRE      12               /* preamble up-chirps (250Hz=14, rest=12) */
#endif
#ifndef HOP_INT
#define HOP_INT   4                /* FHSShopInterval */
#endif
#ifndef SLOT_S
#define SLOT_S    0.003003         /* packet interval (333Hz) */
#endif
#define HOP_S     (HOP_INT*SLOT_S) /* one FHSS dwell (de-hop) */

/* ---- channelizer ---- */
#define CH_PASS   600e3            /* flat passband half-width (signal 406k + CFO) */
#define CH_STOP   750e3            /* raised-cosine down to 0 here */
#define SEG_S     0.25             /* segment core length */
#define POST_S    0.005            /* look-ahead past the core (> one packet) */

/* ---- FHSS / ISM 2.4 GHz domain ---- */
#define FREQ_START    2400400000LL
#define FREQ_STOP     2479400000LL
#define FREQ_COUNT    80
#define SYNC_CH       (FREQ_COUNT/2)      /* 40 */
#define SEQ_LEN       ((256/FREQ_COUNT)*FREQ_COUNT)  /* 240 */
#define LCG_A         214013u
#define LCG_C         2531011u
#define LCG_M         2147483648u        /* 2^31 */

static long long channel_hz(int ch){
    /* channel centre: freq_start + ch*1MHz (spacing = (stop-start)/(count-1)=1MHz) */
    return FREQ_START + (long long)ch * 1000000LL;
}

/* LCG rng (random.cpp) */
static uint32_t g_seed;
static uint32_t rng(void){ g_seed=(LCG_A*g_seed+LCG_C)%LCG_M; return g_seed>>16; }
static uint32_t rngN(uint32_t m){ return rng()%m; }

/* uid_to_seed: seed=(UID2<<24)|(UID3<<16)|(UID4<<8)|(UID5^4), masked 2^31 */
static uint32_t uid_to_seed(const int uid[6]){
    uint32_t s=((uint32_t)uid[2]<<24)|((uint32_t)uid[3]<<16)|((uint32_t)uid[4]<<8)|((uint32_t)(uid[5]^4));
    return s & 0x7FFFFFFFu;
}

/* build_sequence (FHSSrandomiseFHSSsequenceBuild) */
static void build_sequence(uint32_t seed, int *seq){
    g_seed=seed;
    for(int i=0;i<SEQ_LEN;i++){
        int m=i%FREQ_COUNT;
        if(m==0) seq[i]=SYNC_CH;
        else if(m==SYNC_CH) seq[i]=0;
        else seq[i]=m;
    }
    for(int i=0;i<SEQ_LEN;i++){
        if(i%FREQ_COUNT!=0){
            int off=(i/FREQ_COUNT)*FREQ_COUNT;
            int r=rngN(FREQ_COUNT-1)+1;
            int t=seq[i]; seq[i]=seq[off+r]; seq[off+r]=t;
        }
    }
}

/* ---- tiny iterative radix-2 FFT (len power of 2) ---- */
static void fft(double complex *a,int n,int inv){
    for(int i=1,j=0;i<n;i++){
        int bit=n>>1;
        for(;j&bit;bit>>=1) j^=bit;
        j^=bit;
        if(i<j){ double complex t=a[i]; a[i]=a[j]; a[j]=t; }
    }
    for(int len=2;len<=n;len<<=1){
        double ang=2*M_PI/len*(inv?1:-1);
        double complex wl=cos(ang)+I*sin(ang);
        for(int i=0;i<n;i+=len){
            double complex w=1;
            for(int k=0;k<len/2;k++){
                double complex u=a[i+k], v=a[i+k+len/2]*w;
                a[i+k]=u+v; a[i+k+len/2]=u-v; w*=wl;
            }
        }
    }
}

/* base up-chirp, length NSYM */
static double complex g_upchirp[NSYM];   /* conj of up-chirp = dechirp ref */
static double complex g_dnref[NSYM];      /* conj of down-chirp (for SFD)   */
static void init_chirps(void){
    /* up-chirp: exp(j*2pi*(k^2/(2N) - k/2)/OS-scaled). Match lora.base_chirp(SF,OS,up). */
    for(int k=0;k<NSYM;k++){
        double t=(double)k/OS;             /* sample index in symbol units */
        double ph=2*M_PI*( (t*t)/(2.0*N) - t/2.0 );
        double complex up=cos(ph)+I*sin(ph);
        g_upchirp[k]=conj(up);             /* dechirp with up-ref */
        double phd=-ph;                    /* down-chirp */
        double complex dn=cos(phd)+I*sin(phd);
        g_dnref[k]=conj(dn);
    }
}

/* kth smallest of a[0..n) (0-indexed), Hoare-partition quickselect, O(n);
 * returns exactly the value sort(a)[k] would, so snr is bit-identical to the
 * old full-sort median. Destroys a's order. */
static double quickselect(double *a, int n, int k){
    int lo=0, hi=n-1;
    while(lo<hi){
        double p=a[(lo+hi)/2]; int i=lo, j=hi;
        while(i<=j){ while(a[i]<p)i++; while(a[j]>p)j--;
            if(i<=j){ double t=a[i]; a[i]=a[j]; a[j]=t; i++; j--; } }
        if(k<=j) hi=j; else if(k>=i) lo=i; else break;
    }
    return a[k];
}

/* dechirp one symbol segment (NSYM baseband samples) with ref -> (bin,snr) */
static int dechirp(const double complex *seg, const double complex *ref, double *snr_out){
    double complex buf[NSYM];
    for(int k=0;k<NSYM;k++) buf[k]=seg[k]*ref[k];
    fft(buf,NSYM,0);
    /* fold OS aliases: g[b]=sum_{o} |F[o*N+b]| ... actually reshape(OS,N).sum(0) */
    double g[N]; for(int b=0;b<N;b++) g[b]=0;
    for(int o=0;o<OS;o++) for(int b=0;b<N;b++) g[b]+=cabs(buf[o*N+b]);
    int bb=0; double mx=0; for(int b=0;b<N;b++) if(g[b]>mx){mx=g[b];bb=b;}
    /* median for snr (quickselect = same value as sorting, O(N) not O(N^2)) */
    if(snr_out){
        double tmp[N]; memcpy(tmp,g,sizeof(g));
        double med=quickselect(tmp,N,N/2);
        *snr_out = mx/(med+1e-12);
    }
    return bb;
}

/* dw[j] = bb[j]*exp(-j2pi df j/FS_BB), j<n */
static void derotate(double complex *dw,const double complex *bb,long n,double df){
    double complex ph=1, w=cexp(-I*2*M_PI*df/FS_BB);
    for(long j=0;j<n;j++){ dw[j]=bb[j]*ph; ph*=w; if((j&1023)==1023) ph/=cabs(ph); }
}

/* summed preamble snr over 8 symbols from st, 0 unless all 8 bins agree */
static double pre_q(const double complex *dw,long st,int *bin){
    double q=0; int b0=-1;
    for(int k=0;k<8;k++){ double sn; int bk=dechirp(&dw[st+k*NSYM],g_upchirp,&sn); if(k==0)b0=bk; else if(bk!=b0) return 0; q+=sn; }
    *bin=b0; return q;
}

static int gray_decode(int x){ int m=x; while(x>0){ x>>=1; m^=x; } return m; }

typedef struct { int ch; double t, cfo, snr; int sym[NPAY]; } pkt_t;
typedef struct { pkt_t *v; int n, cap; } pktv_t;
static void pkt_push(pktv_t *a, const pkt_t *p){
    if(a->n==a->cap){ a->cap=a->cap?2*a->cap:64; a->v=realloc(a->v,sizeof(pkt_t)*a->cap); }
    a->v[a->n++]=*p;
}
static int cmp_dbl(const void*a,const void*b){ double x=*(const double*)a,y=*(const double*)b; return (x>y)-(x<y); }
static int pkt_better(const pkt_t*a,const pkt_t*b){
    int va=a->sym[0]==1&&a->sym[1]==1, vb=b->sym[0]==1&&b->sym[1]==1;
    if(va!=vb) return va;
    int ca=fabs(a->cfo)<50e3, cb=fabs(b->cfo)<50e3;
    if(ca!=cb) return ca;
    return a->snr>=b->snr;
}
static int cmp_pkt(const void*a,const void*b){ const pkt_t*x=a,*y=b; return (x->t>y->t)-(x->t<y->t); }

/* overlap-save channelize one channel out of the wideband spectrum blocks
 * `spec` (nblk blocks of L bins) -> baseband `bb` (nbb samples at FS_BB).
 * tb (M), y (ny) are caller scratch. Identical maths for both run modes. */
static void channelize(const fftwf_complex *spec, long nblk, long L, long M, long H, long Hm,
                       double off, double sr, long ny, long nbb, double r,
                       const float *mask, fftwf_plan pi, fftwf_complex *tb,
                       fftwf_complex *y, double complex *bb){
    long k0=lround(off*L/sr);
    for(long j=0;j<nblk;j++){
        const fftwf_complex *sp=spec+j*L;
        for(long m=0;m<M;m++){ long mm=m<M/2?m:m-M, kk=((k0+mm)%L+L)%L; tb[m]=sp[kk]*mask[m]; }
        fftwf_execute_dft(pi,tb,tb);
        double ph=-2*M_PI*(double)k0*(double)(j*H-L/4)/L;
        float complex rot=cos(ph)+I*sin(ph);
        for(long n=0;n<Hm;n++) y[j*Hm+n]=tb[M/4+n]*rot;
    }
    for(long j=0;j<nbb;j++){ double sp=j*r/FS_BB; long i0=(long)sp; double fr=sp-i0;
        bb[j]= (i0+1>=ny)?0 : y[i0]*(1-fr)+y[i0+1]*fr; }
}

/* per-symbol-block energy of one channel's baseband (same grid demod uses) */
static void block_energy(const double complex *bb, long nbb, double *pw){
    long nsym_blk=nbb/NSYM;
    for(long b=0;b<nsym_blk;b++){ double e=0;
        for(int k=0;k<NSYM;k++){ double complex v=bb[b*NSYM+k]; e+=creal(v)*creal(v)+cimag(v)*cimag(v); }
        pw[b]=e; }
}

/* Demodulate every burst in one channel's baseband (FS_BB, centred on the
 * channel). t0 = absolute time of bb[0]. Packets go to out.
 * win (optional, same block grid): the max block energy across all channels.
 * An ELRS single link transmits on one channel at a time, so a burst seen on
 * a channel whose energy is well below the per-block max is in-band leak or an
 * IQ image of the real channel -> reject it before the (expensive) sync
 * instead of demodulating ~15 copies of every burst and dropping all but one
 * in dedup. 0.5x margin keeps any genuine second signal (dedup still guards). */
static void demod_channel(const double complex *bb, long nbb, int ch, double t0, pktv_t *out, const double *win){
    /* energy burst detect (per symbol) */
    long nsym_blk=nbb/NSYM;
    if(nsym_blk<NPRE+NPAY+10) return;
    double *pw=malloc(sizeof(double)*nsym_blk), *tmp=malloc(sizeof(double)*nsym_blk);
    double pmax=0;
    for(long b=0;b<nsym_blk;b++){ double e=0; for(int k=0;k<NSYM;k++){double complex v=bb[b*NSYM+k]; e+=creal(v)*creal(v)+cimag(v)*cimag(v);} pw[b]=tmp[b]=e; if(e>pmax)pmax=e; }
    qsort(tmp,nsym_blk,sizeof(double),cmp_dbl);
    /* noise floor from the 10th percentile, not the median: a fixed-channel
     * test transmitter is on ~80% of the time, so the median is the signal */
    double thr=tmp[nsym_blk/10]*3.0; free(tmp);
    if(thr<pmax*1e-6) thr=pmax*1e-6;       /* gated recordings: noise floor is exactly 0 */

    /* per-burst sync. In a LoRa preamble (repeated up-chirps) a timing offset
     * of tau chips and a CFO of nu bins are indistinguishable: both move the
     * up-chirp bin, b_up = nu + tau. The SFD down-chirps move the other way,
     * b_dn = nu - tau, so the pair separates them. Searching df wide and
     * taking the best preamble (old code) picked arbitrary (tau,nu) combos
     * and misaligned the data symbols. */
    const long WLEN=NSYM*(NPRE+NPAY+24);
    double complex *dw=malloc(sizeof(double complex)*WLEN);
    long maxblk=nsym_blk-(NPRE+NPAY+10);
    for(long b=0;b<maxblk; ){
        if(pw[b]<thr){ b++; continue; }
        if(win && pw[b]<win[b]*0.5){ b++; continue; }   /* leak/image of another channel */
        long base=b*NSYM-2*NSYM; if(base<0) base=0;
        long wlen=WLEN; if(base+wlen>nbb) wlen=nbb-base;
        /* 1) coarse: the preamble repeats, so any alignment gives one steady
         *    bin -> 4 block-aligned windows, 3 agreeing */
        {
            int bk[4], cnt=0; double sn;
            for(int k=0;k<4;k++){ bk[k]=dechirp(&bb[b*NSYM+k*NSYM],g_upchirp,&sn); if(sn<6) bk[k]=-1-k; }
            for(int k=0;k<4;k++){ int c=0; for(int m=0;m<4;m++) c+=bk[m]==bk[k]; if(c>cnt) cnt=c; }
            if(cnt<3){ b++; continue; }
        }
        long st0=b*NSYM-base;
        /* 2) fractional alignment: df within +-half bin, st at sample step,
         *    maximise summed preamble peak (needs 8 equal bins). Timing and
         *    CFO trade off along a ridge, so scan st alone at df=0 first, then
         *    st +-2 x df +-12.5k around the best.
         *    Seed the st search with ONE dechirp per offset (the preamble peak
         *    snr is sharpest at the clean sub-sample alignment) instead of the
         *    old 8-symbol pre_q at every offset -> 8x fewer FFTs over the sweep.
         *    The refine below still uses the 8-symbol pre_q, so the final
         *    (found, df) and hence the data grid are unchanged. */
        double bestq=0,bestdf=0; long found=-1; int bup=0;
        derotate(dw,bb+base,wlen,0);
        { double seedbest=0; long seedst=st0;
          for(long st=st0; st<st0+NSYM && st+NSYM<wlen; st++){
            double sn; dechirp(&dw[st],g_upchirp,&sn);
            if(sn>seedbest){ seedbest=sn; seedst=st; }
          }
          /* confirm the seed with the real 8-symbol metric; fall back to a
           * full pre_q sweep only if the seed window is not clean (rare,
           * low-SNR) so no burst that the old code synced is dropped */
          int b0=0; double q=pre_q(dw,seedst,&b0);
          if(q>0){ bestq=q; found=seedst; bup=b0; }
          else for(long st=st0; st<st0+NSYM && st+NSYM*8<wlen; st++){
            int bq=0; double qq=pre_q(dw,st,&bq);
            if(qq>bestq){ bestq=qq; found=st; bup=bq; }
          }
        }
        if(found<0){ b++; continue; }
        { double df1=bestdf; long st1=found;
          for(double df=df1-12.5e3; df<=df1+12.5e3; df+=2.5e3){
            derotate(dw,bb+base,wlen,df);
            for(long st=st1-2; st<=st1+2 && st+NSYM*8<wlen; st++){
                if(st<0) continue;
                int b0=0; double q=pre_q(dw,st,&b0);
                if(q>bestq){ bestq=q; bestdf=df; found=st; bup=b0; }
            }
          } }
        derotate(dw,bb+base,wlen,bestdf);
        /* 3) SFD on the preamble grid: two equal-bin down-chirps in a row */
        int bdn=-1; double sbest=0;
        for(int k=4;k<26;k++){
            long p0=found+(long)k*NSYM; if(p0+2*NSYM>wlen) break;
            double s1,s2; int d1=dechirp(&dw[p0],g_dnref,&s1), d2=dechirp(&dw[p0+NSYM],g_dnref,&s2);
            if(d1==d2 && fmin(s1,s2)>sbest){ sbest=fmin(s1,s2); bdn=d1; }
        }
        if(bdn<0||sbest<6){ b++; continue; }
        /* 4) tau,nu from (bup,bdn). 2*tau is known mod N, so tau has two
         *    candidates N/2 apart; the wrong one puts the grid half a symbol
         *    off, which smears the SFD. Keep the one whose SFD is cleaner.
         *    (|nu| alone cannot decide: leak/alias copies sit far off centre.) */
        double d=(double)(((bup-bdn)%N+N)%N), tau=0, nu=0;
        long grid=0; int kd=-1; sbest=0;
        for(int c=0;c<2;c++){
            double tc=d/2-c*N/2.0;
            long gc=found-lround(tc*OS);      /* true symbol boundary */
            while(gc<0) gc+=NSYM;
            /* 5) on this grid: SFD start (two clean down-chirps) */
            for(int k=4;k<26;k++){
                long p0=gc+(long)k*NSYM; if(p0+2*NSYM>wlen) break;
                double s1,s2; dechirp(&dw[p0],g_dnref,&s1); dechirp(&dw[p0+NSYM],g_dnref,&s2);
                if(fmin(s1,s2)>sbest){ sbest=fmin(s1,s2); kd=k; grid=gc; tau=tc; }
            }
        }
        nu=fmod(bup-tau+1.5*N,N)-N/2.0;
        /* odd bup-bdn: half-chip tau leaves nu half a bin off an integer, so
         * the preamble bin rounds either way. Move the residual into df. */
        double nfr=nu-floor(nu);
        if(nfr!=0){
            bestdf+=nfr*BW/N; nu-=nfr;
            derotate(dw,bb+base,wlen,bestdf);
        }
        int hist[N]={0};
        for(int k=0;k<kd-4;k++){ double sn; int bk=dechirp(&dw[grid+k*NSYM],g_upchirp,&sn); if(sn>6) hist[bk]++; }
        int prebin=0; for(int k=1;k<N;k++) if(hist[k]>hist[prebin]) prebin=k;
        long ds=grid+(long)((kd+2.25)*NSYM);
        if(kd<0||ds+NSYM*NPAY>wlen){ b++; continue; }
        pkt_t p; p.ch=ch; p.t=t0+(double)(base+grid)/FS_BB;
        p.cfo=bestdf+(prebin>=N/2?prebin-N:prebin)*BW/N; p.snr=bestq/8;
        for(int s=0;s<NPAY;s++){
            int bn=dechirp(&dw[ds+s*NSYM],g_upchirp,NULL);
            p.sym[s]=((bn-prebin)%N+N)%N;
        }
        pkt_push(out,&p);
        if(getenv("ELRS_DBG")){
            #pragma omp critical(dbg)
            {
            fprintf(stderr,"burst ch%d t%.6fs bup%d bdn%d tau%.1f nu%.1f df%.1fk kd%d prebin%d\n",
                    ch,p.t,bup,bdn,tau,nu,bestdf/1e3,kd,prebin);
            for(int s=-3;s<NPAY+3;s++){ long p0=ds+s*NSYM; if(p0<0||p0+NSYM>wlen) continue;
                double e=0; for(int k=0;k<NSYM;k++) e+=cabs(dw[p0+k])*cabs(dw[p0+k]);
                double su,sd; int bu=dechirp(&dw[p0],g_upchirp,&su); dechirp(&dw[p0],g_dnref,&sd);
                fprintf(stderr,"  s%3d e%10.3g up%2d snr%5.1f dn%5.1f\n",s,e,((bu-prebin)%N+N)%N,su,sd); }
            }
        }
        b=(base+ds+(long)(NPAY*NSYM))/NSYM+1;
    }
    free(dw); free(pw);
}

/* ---- input ---- */
/* pull a number / string value for "key" out of a SigMF meta JSON */
static int meta_num(const char*js,const char*key,double*v){
    const char*p=strstr(js,key); if(!p) return 0;
    p=strchr(p+strlen(key),':'); if(!p) return 0;
    *v=strtod(p+1,NULL); return 1;
}
static int meta_str(const char*js,const char*key,char*v,int n){
    const char*p=strstr(js,key); if(!p) return 0;
    p=strchr(p+strlen(key),':'); if(!p) return 0;
    p=strchr(p,'"'); if(!p) return 0; p++;
    int i=0; while(*p&&*p!='"'&&i<n-1) v[i++]=*p++; v[i]=0; return 1;
}
static int ends_with(const char*s,const char*suf){ size_t a=strlen(s),b=strlen(suf); return a>=b&&!strcmp(s+a-b,suf); }

typedef struct { FILE*f; int cf32, invert, stream, eof; long nsamp;
                 float complex*cache; long csz, cbase, got_last;
                 /* live stream: a reader thread drains the pipe into this ring
                  * so processing stalls never back the FIFO up (bladeRF overrun) */
                 int threaded, rd_done; unsigned char*ring; long ring_cap, wpos, rpos;
                 pthread_t thr; pthread_mutex_t mx; pthread_cond_t cv_data, cv_space; } iqsrc_t;

/* reader thread: pull bps-aligned chunks from the pipe into the ring, blocking
 * only when the ring is full (consumer caught up) */
static void* reader_thread(void*arg){
    iqsrc_t*s=arg; int bps=s->cf32?8:4;
    for(;;){
        pthread_mutex_lock(&s->mx);
        while(s->wpos - s->rpos >= s->ring_cap) pthread_cond_wait(&s->cv_space,&s->mx);
        long woff=s->wpos % s->ring_cap;
        long freeS=(s->ring_cap-(s->wpos-s->rpos))/bps, to_endS=(s->ring_cap-woff)/bps;
        pthread_mutex_unlock(&s->mx);
        long chunkS=freeS; if(chunkS>to_endS)chunkS=to_endS; if(chunkS>65536)chunkS=65536;
        size_t gotS=fread(s->ring+woff,bps,chunkS,s->f);
        pthread_mutex_lock(&s->mx);
        s->wpos += (long)gotS*bps; if(gotS==0) s->rd_done=1;
        pthread_cond_signal(&s->cv_data); pthread_mutex_unlock(&s->mx);
        if(gotS==0) break;
    }
    return NULL;
}
/* consumer: copy `count` samples from the ring into dst (converting), waiting
 * for the reader. The byte->float copy runs outside the lock (the reader never
 * writes into [rpos,wpos), so it is stable), keeping the pipe draining. */
static long ring_pull(iqsrc_t*s, float complex*dst, long count){
    int bps=s->cf32?8:4; long got=0;
    while(got<count){
        pthread_mutex_lock(&s->mx);
        while(s->wpos-s->rpos < bps && !s->rd_done) pthread_cond_wait(&s->cv_data,&s->mx);
        long navail=(s->wpos-s->rpos)/bps, roff=s->rpos%s->ring_cap, to_endS=(s->ring_cap-roff)/bps;
        int done=s->rd_done;
        pthread_mutex_unlock(&s->mx);
        long take=count-got; if(take>navail)take=navail; if(take>to_endS)take=to_endS;
        if(take<=0){ if(done) break; continue; }
        const unsigned char*src=s->ring+roff;
        for(long i=0;i<take;i++){
            float re,im;
            if(s->cf32){ re=((const float*)src)[2*i]; im=((const float*)src)[2*i+1]; }
            else { re=((const int16_t*)src)[2*i]/2048.0f; im=((const int16_t*)src)[2*i+1]/2048.0f; }
            if(s->invert) im=-im;
            dst[got+i]=re+I*im;
        }
        pthread_mutex_lock(&s->mx);
        s->rpos += take*bps; pthread_cond_signal(&s->cv_space); pthread_mutex_unlock(&s->mx);
        got+=take;
    }
    for(long k=got;k<count;k++) dst[k]=0;    /* zero-fill past EOF */
    if(got<count) s->eof=1;
    return got;
}

/* pull one sample at file index j (>=0) from the stream; 0 past EOF */
static inline float complex stream_pull(iqsrc_t*s){
    if(s->eof) return 0;
    unsigned char b[8]; int bps=s->cf32?8:4;
    if(fread(b,bps,1,s->f)<1){ s->eof=1; return 0; }
    float re,im;
    if(s->cf32){ re=((float*)b)[0]; im=((float*)b)[1]; }
    else { re=((int16_t*)b)[0]/2048.0f; im=((int16_t*)b)[1]/2048.0f; }
    if(s->invert) im=-im;
    return re+I*im;
}
/* read n samples from index i0 (may be <0 or past the end -> zeros).
 * stream mode: calls must be monotonic in i0 (the segment loop is); a cache of
 * the last window is shifted forward and only the new tail is pulled from the
 * pipe, so the source is never seeked. */
static void iq_read(iqsrc_t*s,long i0,long n,fftwf_complex*out){
    if(s->stream){
        if(!s->cache){                     /* first window */
            s->csz=n; s->cache=calloc(n,sizeof(float complex)); s->cbase=i0;
            long nneg = i0<0 ? -i0 : 0; if(nneg>n) nneg=n;      /* look-back before data = 0 */
            for(long k=0;k<nneg;k++) s->cache[k]=0;
            if(s->threaded) s->got_last=ring_pull(s,s->cache+nneg,n-nneg);
            else { s->got_last=0; for(long k=nneg;k<n;k++){ float complex v=stream_pull(s); s->cache[k]=v; if(!s->eof) s->got_last++; } }
        } else {
            long d=i0-s->cbase;            /* advance (==C); shift cache, pull tail */
            if(d<0) d=0; if(d>n) d=n;
            memmove(s->cache,s->cache+d,(n-d)*sizeof(float complex));
            if(s->threaded) s->got_last=ring_pull(s,s->cache+(n-d),d);
            else { s->got_last=0; for(long k=n-d;k<n;k++){ float complex v=stream_pull(s); s->cache[k]=v; if(!s->eof) s->got_last++; } }
            s->cbase=i0;
        }
        for(long k=0;k<n;k++) out[k]=s->cache[k];
        return;
    }
    memset(out,0,sizeof(fftwf_complex)*n);
    long a=i0<0?0:i0, e=i0+n>s->nsamp?s->nsamp:i0+n;
    if(e<=a) return;
    int bps=s->cf32?8:4;
    void*buf=malloc((size_t)(e-a)*bps);
    fseek(s->f,a*bps,SEEK_SET);
    size_t got=fread(buf,bps,e-a,s->f);
    for(size_t k=0;k<got;k++){
        float re,im;
        if(s->cf32){ re=((float*)buf)[2*k]; im=((float*)buf)[2*k+1]; }
        else { re=((int16_t*)buf)[2*k]/2048.0f; im=((int16_t*)buf)[2*k+1]/2048.0f; }
        if(s->invert) im=-im;              /* -i: conj input (IQ-inverted link) */
        out[a-i0+k]=re+I*im;
    }
    free(buf);
}

/* sort, drop same-burst duplicates (one burst seen on two channels), print the
 * packets older than cutoff as "PKT ... bits:", and compact the rest back into
 * all (carried to the next flush so cross-segment dups still collapse).
 * cutoff=HUGE_VAL flushes everything (end of a file run). */
/* ---- integrated decode path (CR_LI inverse + CRC + MAVLink/CRSF + blind lock) ----
 * When --decode is set, flush_packets feeds each kept packet here instead of
 * printing a PKT line. Blind mode buffers packets until the UID is recovered
 * from the hop pattern, then replays them and decodes the rest live. */
static int g_decode=0, g_blind=0, g_mode=0, g_locked=0, g_countpar=0;
static long g_parcnt=0;
static crli_map_t g_map;
static double g_interval=0, g_next_emit=0, g_t0=0.0/0.0, g_period=0;   /* t0,period NAN -> null */
static const char *g_rate=NULL;
/* blind buffer: packets held until the UID is recovered */
typedef struct { double t,cfo,snr; int ch; unsigned char buf[16]; int par; } dpk_t;
static dpk_t *g_hold=NULL; static int g_hold_n=0, g_hold_cap=0, g_last_try=0;

static void decode_one(const dpk_t *d){
    if(g_interval>0 && d->t>=g_next_emit){ eldecode_emit(g_t0,g_rate,g_period,0); g_next_emit+=g_interval; }
    eldecode_feed(d->t,d->ch,d->cfo/1e3,d->snr,d->buf,d->par);   /* cfo kHz to decode */
}

static void decode_feed_pkt(const pkt_t *p){
    unsigned char O[NPAY*SF], payload[16];
    for(int s=0;s<NPAY;s++){ int g=gray_decode((p->sym[s]+N-1)%N);
        for(int k=0;k<SF;k++) O[s*SF+k]=(g>>k)&1; }
    int par = crli_decode(&g_map,O,payload);
    dpk_t d={.t=p->t,.cfo=p->cfo,.snr=p->snr,.ch=p->ch,.par=par};
    memcpy(d.buf,payload,PLEN);
    if(g_blind && !g_locked){
        if(g_hold_n==g_hold_cap){ g_hold_cap=g_hold_cap?g_hold_cap*2:256; g_hold=realloc(g_hold,sizeof(dpk_t)*g_hold_cap); }
        g_hold[g_hold_n++]=d;
        if(g_hold_n>=150 && g_hold_n-g_last_try>=50){      /* retry the lock as hops accumulate */
            g_last_try=g_hold_n;
            bpkt_t *bp=malloc(sizeof(bpkt_t)*g_hold_n);
            for(int i=0;i<g_hold_n;i++){ bp[i].t=g_hold[i].t; bp[i].ch=g_hold[i].ch;
                bp[i].cfo=g_hold[i].cfo; bp[i].par=g_hold[i].par; memcpy(bp[i].buf,g_hold[i].buf,PLEN); }
            int uid[4]; double q,q2;
            if(blind_lock(bp,g_hold_n,uid,&q,&q2)){
                fprintf(stderr,"BLIND_UID %d,%d,%d,%d q=%.3f\n",uid[0],uid[1],uid[2],uid[3],q);
                printf("BLIND_UID %d,%d,%d,%d\n",uid[0],uid[1],uid[2],uid[3]); fflush(stdout);
                eldecode_set_uid(uid[2],uid[3]); g_locked=1;
                if(g_interval>0) g_next_emit=g_hold[0].t+g_interval;
                for(int i=0;i<g_hold_n;i++) decode_one(&g_hold[i]);
                g_hold_n=0;
            }
            free(bp);
        }
        return;
    }
    decode_one(&d);
}

static void flush_packets(pktv_t*all,double cutoff,long*nout,long*ndup){
    if(!all->n) return;
    qsort(all->v,all->n,sizeof(pkt_t),cmp_pkt);
    char*drop=calloc(all->n,1);
    for(int i=0;i<all->n;i++) for(int j=i+1;j<all->n && all->v[j].t-all->v[i].t<200e-6;j++){
        if(drop[i]||drop[j]) continue;
        drop[pkt_better(&all->v[i],&all->v[j])?j:i]=1; (*ndup)++;
    }
    int keep=0;
    for(int i=0;i<all->n;i++){
        pkt_t*p=&all->v[i];
        if(p->t>=cutoff){ all->v[keep++]=*p; continue; }   /* too recent: hold */
        if(drop[i]) continue;
        if(g_countpar){ unsigned char O[NPAY*SF],pl[16];
            for(int s=0;s<NPAY;s++){ int g=gray_decode((p->sym[s]+N-1)%N); for(int k=0;k<SF;k++) O[s*SF+k]=(g>>k)&1; }
            g_parcnt += crli_decode(&g_map,O,pl); (*nout)++; continue; }
        if(g_decode){ decode_feed_pkt(p); (*nout)++; continue; }
        printf("PKT ch%d t%.6f cfo%.1fk snr%.1f syms:",p->ch,p->t,p->cfo/1e3,p->snr);
        for(int s=0;s<NPAY;s++) printf(s?",%d":"%d",p->sym[s]);
        printf(" bits:");
        for(int s=0;s<NPAY;s++){ int g=gray_decode((p->sym[s]+N-1)%N); for(int k=0;k<SF;k++) printf("%d",(g>>k)&1); }
        printf("\n"); (*nout)++;
    }
    fflush(stdout);
    all->n=keep; free(drop);
}

/* ---- de-hop (reverse-FHSS single-channel tracking) ----
 * Instead of channelizing all 80 ELRS channels and deduping, follow the known
 * hop sequence: for each time span the TX dwells on one channel, mix only that
 * channel to baseband, concatenate the spans into one continuous stream, and
 * demodulate it as a single channel. No energy-winner pass, no leak reject, no
 * dedup (the link is on exactly one channel at a time). channelize()/
 * demod_channel()/block_energy() are reused unchanged. */

/* fold a channel's RF offset to baseband the same way the channel scan does
 * (lines in main); returns 0 if the channel is unreachable at this sr. */
static int dehop_off(int ch, double cf, double sr, int alias, double *off_out){
    double off=(double)channel_hz(ch)-cf, half=sr/2.0-BW/2.0;
    if(fabs(off)>half){
        if(!alias||fabs(off)>=sr) return 0;              /* out of band, not aliased in */
        if(fabs(off)>sr/2) off += (off>0? -sr : sr);     /* fold alias into the band */
    }
    *off_out=off; return 1;
}

/* predicted hop channel at absolute time t (de-hop sequence lookup) */
static inline int dehop_chan(const int *seq, int seq_off, double subphase, double t){
    long hop=(long)floor((t-subphase)/HOP_S);
    return seq[((seq_off+hop)%SEQ_LEN+SEQ_LEN)%SEQ_LEN];
}

/* process one segment in de-hop mode. spec = this segment's forward-FFT blocks.
 * tbs/ys/bbs = NT per-thread channelize scratch. For each channel the sequence
 * visits this segment (~21 of 80), demodulate its WHOLE baseband exactly as the
 * detector would (demod_channel unchanged -- full-band noise floor, so
 * weak-preamble packets survive). The detector's `win` leak-reject is reused,
 * but driven by the sequence instead of a cross-channel energy max: win[b]=0 on
 * the blocks this channel owns (predicted hop == ch), +inf elsewhere, so the
 * burst detector skips the strong leak of the PREVIOUS hop's channel that sits
 * in this passband just before the dwell -- otherwise demod_channel syncs that
 * leak and its burst-advance overruns the dwell's first real packet. A final
 * per-packet sequence test drops any straggler. No bbcat, no dedup. */
static void de_hop_segment(const fftwf_complex *spec, long nblk,
        long L, long M, long H, long Hm, double sr, long ny, long nbb, double r,
        const float *mask, fftwf_plan pi,
        fftwf_complex **tbs, fftwf_complex **ys, double complex **bbs, int NT,
        double complex **bbpool, int pool,
        const int *seq, int seq_off, double subphase, double cf, int alias,
        double t0, pktv_t *out){
    /* 1) walk the bb grid one dwell at a time, collecting the distinct channels
     * the sequence visits this segment (~21 of 80) */
    int uch[64], nu=0;
    for(long j=0;j<nbb && nu<64;){
        double t=t0+(double)j/FS_BB;
        long hop=(long)floor((t-subphase)/HOP_S);
        int ch=seq[((seq_off+hop)%SEQ_LEN+SEQ_LEN)%SEQ_LEN];
        int f=0; for(int k=0;k<nu;k++) if(uch[k]==ch){f=1;break;} if(!f) uch[nu++]=ch;
        double tend=subphase+(double)(hop+1)*HOP_S;      /* next hop boundary (abs time) */
        long j1=(long)ceil((tend-t0)*FS_BB); if(j1>nbb)j1=nbb; if(j1<=j)j1=j+1;
        j=j1;
    }
    long nsym_blk=nbb/NSYM;
    double offc[64]; int okc[64];
    for(int d=0;d<nu;d++) okc[d]=dehop_off(uch[d],cf,sr,alias,&offc[d]);
    double *E=malloc(sizeof(double)*(long)nu*nsym_blk), *win=malloc(sizeof(double)*nsym_blk);
    /* 2) pass A: per-visited-channel block energy -> per-block max (winner).
     * Exactly the detector's leak gate, but over the ~21 visited channels only
     * (the strongest signal in any block is always one of them), so the leak of
     * the channel the TX just hopped off -- which still dominates this passband
     * in the first blocks of the dwell -- is rejected in pass B before its burst
     * advance can overrun the dwell's first real packet. The channelized
     * baseband is kept (bbpool) so pass B need not channelize again. */
    #pragma omp parallel num_threads(NT)
    {
        int tid=0;
        #ifdef _OPENMP
        tid=omp_get_thread_num();
        #endif
        #pragma omp for schedule(dynamic)
        for(int d=0;d<nu;d++){
            if(okc[d]){ double complex *bbp = d<pool? bbpool[d] : bbs[tid];
                        channelize(spec,nblk,L,M,H,Hm,offc[d],sr,ny,nbb,r,mask,pi,tbs[tid],ys[tid],bbp);
                        block_energy(bbp,nbb,E+(long)d*nsym_blk); }
            else for(long b=0;b<nsym_blk;b++) E[(long)d*nsym_blk+b]=0;
        }
    }
    for(long b=0;b<nsym_blk;b++){ double mx=0; for(int d=0;d<nu;d++){ double e=E[(long)d*nsym_blk+b]; if(e>mx)mx=e; } win[b]=mx; }
    /* 3) pass B: demod with the leak gate; keep the bursts whose time maps back
     * to this channel in the hop sequence (replaces dedup). Reuses the pass-A
     * baseband for the first `pool` channels; re-channelizes only any overflow. */
    #pragma omp parallel num_threads(NT)
    {
        int tid=0;
        #ifdef _OPENMP
        tid=omp_get_thread_num();
        #endif
        pktv_t loc={0};
        #pragma omp for schedule(dynamic)
        for(int d=0;d<nu;d++){
            if(!okc[d]) continue;
            double complex *bbp;
            if(d<pool) bbp=bbpool[d];
            else { bbp=bbs[tid]; channelize(spec,nblk,L,M,H,Hm,offc[d],sr,ny,nbb,r,mask,pi,tbs[tid],ys[tid],bbp); }
            pktv_t cp={0};
            demod_channel(bbp, nbb, uch[d], t0, &cp, win);
            for(int i=0;i<cp.n;i++)
                if(dehop_chan(seq,seq_off,subphase,cp.v[i].t)==uch[d]) pkt_push(&loc,&cp.v[i]);
            free(cp.v);
        }
        #pragma omp critical(dehop_merge)
        for(int i=0;i<loc.n;i++) pkt_push(out,&loc.v[i]);
        free(loc.v);
    }
    free(E); free(win);
}

/* bootstrap (seq_off, subphase) on the first segment by block-energy channel
 * detection (no demod) fitted to the known sequence: per block pick the
 * strongest channel, then over sub-hop phases take the (pos - hop) histogram
 * peak (ports fhss_check.fit / blind_fhss nphase scan). Returns the match
 * score; *nact = number of active (above-threshold) blocks. */
static int dehop_bootstrap(const fftwf_complex *spec, long nblk,
        long L, long M, long H, long Hm, double sr, long ny, long nbb, double r,
        const float *mask, fftwf_plan pi, fftwf_complex **tbs, fftwf_complex **ys,
        double complex **bbs, int NT, const int *chs, const double *offs, int nch,
        double t0, const int *seq, int *seq_off_out, double *subphase_out, long *nact){
    long nsym_blk=nbb/NSYM;
    double *emax=calloc(nsym_blk,sizeof(double)); int *ewin=malloc(nsym_blk*sizeof(int));
    double *tmp=malloc(nsym_blk*sizeof(double));
    double *Eb=malloc(sizeof(double)*(long)nch*nsym_blk);
    for(long b=0;b<nsym_blk;b++) ewin[b]=-1;
    #pragma omp parallel for schedule(dynamic) num_threads(NT)
    for(int ci=0;ci<nch;ci++){
        int tid=0;
        #ifdef _OPENMP
        tid=omp_get_thread_num();
        #endif
        channelize(spec,nblk,L,M,H,Hm,offs[ci],sr,ny,nbb,r,mask,pi,tbs[tid],ys[tid],bbs[tid]);
        block_energy(bbs[tid],nbb,Eb+(long)ci*nsym_blk);
    }
    for(int ci=0;ci<nch;ci++) for(long b=0;b<nsym_blk;b++){ double e=Eb[(long)ci*nsym_blk+b]; if(e>emax[b]){ emax[b]=e; ewin[b]=chs[ci]; } }
    free(Eb);
    memcpy(tmp,emax,sizeof(double)*nsym_blk);
    qsort(tmp,nsym_blk,sizeof(double),cmp_dbl);
    double thr=tmp[nsym_blk/10]*3.0, pmax=tmp[nsym_blk-1];
    if(thr<pmax*1e-6) thr=pmax*1e-6;
    /* each channel appears 240/80 = 3 times in the sequence */
    int pos[FREQ_COUNT][3], poscnt[FREQ_COUNT]; for(int c=0;c<FREQ_COUNT;c++) poscnt[c]=0;
    for(int i=0;i<SEQ_LEN;i++){ int c=seq[i]; if(c>=0&&c<FREQ_COUNT&&poscnt[c]<3) pos[c][poscnt[c]++]=i; }
    long na=0; for(long b=0;b<nsym_blk;b++) if(emax[b]>=thr && ewin[b]>=0) na++;
    int best=-1,boff=0; double bph=0; const int NPH=48;
    for(int p=0;p<NPH;p++){
        double ph=(double)p*HOP_S/NPH; int hist[SEQ_LEN]; memset(hist,0,sizeof hist);
        for(long b=0;b<nsym_blk;b++){
            if(emax[b]<thr||ewin[b]<0) continue;
            int c=ewin[b]; double tb_=t0+(double)(b*NSYM)/FS_BB;
            long hop=(long)floor((tb_-ph)/HOP_S);
            for(int q=0;q<poscnt[c];q++){ long dd=(((long)pos[c][q]-hop)%SEQ_LEN+SEQ_LEN)%SEQ_LEN; hist[dd]++; }
        }
        int mx=0,mi=0; for(int i=0;i<SEQ_LEN;i++) if(hist[i]>mx){mx=hist[i];mi=i;}
        if(mx>best){ best=mx; boff=mi; bph=ph; }
    }
    /* pass 2 (fine): seq_off fixed, slide subphase so the dwell boundary sits
     * in the inter-dwell gap -- it must keep the channel labels right (match
     * stays maximal) AND avoid splitting a packet across two channels (no
     * active block straddles a boundary). The bootstrap's coarse 250us grid
     * otherwise lands the boundary mid-packet, splitting the last packet of
     * each dwell and breaking the sync of the first packet of the next one. */
    double bsub=bph; const int NF=480; double guard=2.0*((double)NSYM/FS_BB)/HOP_S;
    int *mc=malloc(sizeof(int)*NF); double *be=malloc(sizeof(double)*NF); int maxm=0;
    for(int p=0;p<NF;p++){
        double ph=(double)p*HOP_S/NF; int m=0; double e=0;
        for(long b=0;b<nsym_blk;b++){
            if(emax[b]<thr||ewin[b]<0) continue;
            double tb_=t0+(double)(b*NSYM)/FS_BB, posf=(tb_-ph)/HOP_S; long hop=(long)floor(posf);
            if(seq[((boff+hop)%SEQ_LEN+SEQ_LEN)%SEQ_LEN]==ewin[b]) m++;
            double fp=posf-floor(posf); if(fp<guard||fp>1.0-guard) e+=emax[b];
        }
        mc[p]=m; be[p]=e; if(m>maxm) maxm=m;
    }
    double minbe=1e300; for(int p=0;p<NF;p++) if(mc[p]==maxm && be[p]<minbe) minbe=be[p];
    double sx=0,sy=0; int ncq=0;              /* circular mean of the hop-gap phases */
    for(int p=0;p<NF;p++) if(mc[p]==maxm && be[p]<=minbe+1e-9){
        double a=2*M_PI*p/NF; sx+=cos(a); sy+=sin(a); ncq++; }
    if(ncq){ double am=atan2(sy,sx); if(am<0)am+=2*M_PI; bsub=am*HOP_S/(2*M_PI); }
    free(mc); free(be);
    *seq_off_out=boff; *subphase_out=bsub; *nact=na;
    free(emax);free(ewin);free(tmp);
    return best;
}

int main(int argc,char**argv){
    if(argc<2){ fprintf(stderr,"usage: %s <iq_file> [-s sr] [-f cf] [-a 0|1] [-u u0,..,u5]\n",argv[0]); return 1; }
    const char*fn=argv[1];
    double sr=0,cf=0; int uid[6], have_uid=0, cf32=ends_with(fn,".cf32"), alias=-1, invert=0, dehop=0;
    int countpar=0;
    for(int i=2;i<argc;i++){
        if(!strcmp(argv[i],"-s")&&i+1<argc) sr=atof(argv[++i]);
        else if(!strcmp(argv[i],"-f")&&i+1<argc) cf=atof(argv[++i]);
        else if(!strcmp(argv[i],"-a")&&i+1<argc) alias=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-i")) invert=1;
        else if(!strcmp(argv[i],"--dehop")) dehop=1;
        else if(!strcmp(argv[i],"--decode")) g_decode=1;
        else if(!strcmp(argv[i],"--mav")) g_mode=1;
        else if(!strcmp(argv[i],"--crsf")) g_mode=2;
        else if(!strcmp(argv[i],"--blind")) g_blind=1;
        else if(!strcmp(argv[i],"--count-parity")) countpar=1;
        else if(!strcmp(argv[i],"--interval")&&i+1<argc) g_interval=atof(argv[++i]);
        else if(!strcmp(argv[i],"--t0")&&i+1<argc) g_t0=atof(argv[++i]);
        else if(!strcmp(argv[i],"--period")&&i+1<argc) g_period=atof(argv[++i]);
        else if(!strcmp(argv[i],"--rate")&&i+1<argc) g_rate=argv[++i];
        else if(!strcmp(argv[i],"-u")&&i+1<argc){ char*s=strdup(argv[++i]),*p=strtok(s,","); for(int k=0;k<6&&p;k++){uid[k]=atoi(p);p=strtok(NULL,",");} have_uid=1; free(s); }
        else { fprintf(stderr,"unknown arg %s\n",argv[i]); return 1; }
    }
    if(dehop && !have_uid){ fprintf(stderr,"--dehop needs -u <uid0,..,uid5> for the FHSS sequence\n"); return 1; }
    if(g_decode || countpar){
        crli_build(&g_map);
        if(countpar) g_countpar=1;
        else {
            eldecode_init(g_mode);
            if(have_uid){ eldecode_set_uid(uid[4],uid[5]); if(!g_blind) g_locked=1; }
            if(g_blind) blind_init();
        }
    }
    /* SigMF: accept either half of the pair */
    char datafn[4096], metafn[4096];
    snprintf(datafn,sizeof datafn,"%s",fn); metafn[0]=0;
    if(ends_with(fn,".sigmf-meta")){ snprintf(metafn,sizeof metafn,"%s",fn); strcpy(datafn+strlen(datafn)-4,"data"); }
    else if(ends_with(fn,".sigmf-data")){ snprintf(metafn,sizeof metafn,"%s",fn); strcpy(metafn+strlen(metafn)-4,"meta"); }
    if(metafn[0]){
        FILE*m=fopen(metafn,"rb");
        if(m){
            char js[65536]; size_t n=fread(js,1,sizeof js-1,m); js[n]=0; fclose(m);
            double v; char dt[64];
            if(sr==0&&meta_num(js,"\"core:sample_rate\"",&v)) sr=v;
            if(cf==0&&meta_num(js,"\"core:frequency\"",&v)) cf=v;
            if(meta_str(js,"\"core:datatype\"",dt,sizeof dt)){
                if(!strncmp(dt,"cf32",4)) cf32=1;
                else if(!strncmp(dt,"ci16",4)) cf32=0;
                else { fprintf(stderr,"unsupported SigMF datatype %s\n",dt); return 1; }
            }
        } else fprintf(stderr,"warning: no meta %s\n",metafn);
    }
    if(sr<=0||cf<=0){ fprintf(stderr,"sample rate / centre frequency unknown: give -s and -f\n"); return 1; }

    init_chirps();
    int seq[SEQ_LEN];                          /* FHSS hop sequence (de-hop) */
    if(have_uid){
        build_sequence(uid_to_seed(uid),seq);
        fprintf(stderr,"UID seed=%u seq[0..9]=",uid_to_seed(uid));
        for(int i=0;i<10;i++) fprintf(stderr,"%d ",seq[i]);
        fprintf(stderr,"\n");
    }

    iqsrc_t src={0}; src.cf32=cf32; src.invert=invert;
    src.stream = !strcmp(datafn,"-");      /* "-" = read IQ from stdin, no recording */
    if(src.stream){
        src.f=stdin; src.nsamp=LONG_MAX;
        int bps=cf32?8:4;
        long rb=(long)(6.0*sr)*bps; if(rb>512L*1024*1024) rb=512L*1024*1024; rb-=rb%bps;
        src.threaded=1; src.ring_cap=rb; src.ring=malloc(rb); src.wpos=src.rpos=0; src.rd_done=0;
        pthread_mutex_init(&src.mx,NULL); pthread_cond_init(&src.cv_data,NULL); pthread_cond_init(&src.cv_space,NULL);
        pthread_create(&src.thr,NULL,reader_thread,&src);
        fprintf(stderr,"stdin stream @ %.0f Hz, cf %.4f MHz, %s (live, %ld MB ring reader)\n",sr,cf/1e6,cf32?"cf32":"ci16",rb>>20);
    } else {
        src.f=fopen(datafn,"rb");
        if(!src.f){ perror(datafn); return 1; }
        fseek(src.f,0,SEEK_END); src.nsamp=ftell(src.f)/(cf32?8:4);
        fprintf(stderr,"%s: %ld samples, %.3f s @ %.0f Hz, cf %.4f MHz, %s\n",
                datafn,src.nsamp,src.nsamp/sr,sr,cf/1e6,cf32?"cf32":"ci16");
    }

    /* ---- channelizer: FFT overlap-save filter bank ----
     * Forward FFT of L wideband samples per block (hop L/2). For each channel
     * take the M bins around it, apply the mask, inverse FFT of size M and
     * keep the middle half -> that channel's signal, low-passed and
     * decimated to r = sr*M/L. Then linear-interp r -> FS_BB. */
    long L=1; while(L<sr*0.002) L<<=1; if(L<1024) L=1024;
    long M=1; while(M<L && sr*M/L<2.4e6) M<<=1;
    double r=sr*M/L;
    long H=L/2, Hm=M/2;
    /* Channels inside the band, plus (alias on, default) channels folded in
     * from outside it. Measured: raw 61.44 MSPS bladeRF captures show ch79 at
     * ch18-440k, ch1 at ch62+440k, ... with ~normal SNR, and ch9/ch70
     * straddle Nyquist; narrow-band SigMF recordings fold too (2.5 MSPS at
     * 2439.98: ch41 lands 500k below ch39). Complex sampling is periodic in
     * sr, so the mod-L bin pick below recovers them; report the real channel. */
    if(alias<0) alias=1;
    int chs[FREQ_COUNT], nch=0, nal=0; double offs[FREQ_COUNT];
    double half=sr/2-BW/2;                 /* whole signal below Nyquist */
    if(BW/2 > fmin(sr,r)/2){ fprintf(stderr,"sample rate too low for %.0f Hz LoRa\n",BW); return 1; }
    for(int ch=0;ch<FREQ_COUNT;ch++){
        double off=channel_hz(ch)-cf;
        if(fabs(off)>half){
            if(!alias||fabs(off)>=sr) continue;
            if(fabs(off)>sr/2){ off+= off>0?-sr:sr; nal++; }
        }
        chs[nch]=ch; offs[nch++]=off;
    }
    if(!nch){ fprintf(stderr,"no ELRS channel inside the captured band\n"); return 1; }
    fprintf(stderr,"FFT L=%ld M=%ld -> %.0f Hz per channel, %d channels (%d aliased from outside the band)\n",L,M,r,nch,nal);
    float *mask=malloc(sizeof(float)*M);
    for(long m=0;m<M;m++){
        long mm=m<M/2?m:m-M; double f=fabs(mm*sr/L);
        mask[m]= f<=CH_PASS?1.0f : f>=CH_STOP?0.0f : (float)(0.5*(1+cos(M_PI*(f-CH_PASS)/(CH_STOP-CH_PASS))));
        mask[m]/=L;                         /* FFTW is unnormalised */
    }

    long C=((long)(SEG_S*sr)/H+1)*H;        /* segment core, whole blocks */
    long P=H;                               /* look-back (partial preamble) */
    long Q=((long)(POST_S*sr)/H+1)*H;       /* look-ahead */
    long K=P+C+Q, nblk=K/H;
    fftwf_complex *xin=fftwf_malloc(sizeof(fftwf_complex)*(K+H));
    fftwf_complex *spec=fftwf_malloc(sizeof(fftwf_complex)*L*nblk);
    fftwf_plan pf=fftwf_plan_dft_1d(L,xin,spec,FFTW_FORWARD,FFTW_ESTIMATE);
    fftwf_complex *tb=fftwf_malloc(sizeof(fftwf_complex)*M);
    fftwf_plan pi=fftwf_plan_dft_1d(M,tb,tb,FFTW_BACKWARD,FFTW_ESTIMATE);
    fftwf_free(tb);

    pktv_t all={0}; long nout=0, ndup=0;
    long ny=nblk*Hm, nbb=(long)(ny*FS_BB/r);
    long nsym_blk=nbb/NSYM;                  /* blocks per segment (energy grid) */
    if(dehop){
        /* DE-HOP MODE: follow the FHSS sequence on one channel at a time.
         * Segments run sequentially (the drift loop refines subphase from one
         * to the next), but the dominant work per segment -- the forward FFT
         * and the ~21 channelizations -- runs across all cores. Far lighter
         * than the 2-pass 80-channel scan (~160 channelize + 80 demod/segment).
         * Handles both file (random read) and stdin stream through iq_read. */
        int NT=1;
        #ifdef _OPENMP
        NT=omp_get_max_threads();
        #endif
        fftwf_complex *xin2=fftwf_malloc(sizeof(fftwf_complex)*(K+H));
        fftwf_complex *spec2=fftwf_malloc(sizeof(fftwf_complex)*L*nblk);
        fftwf_complex **tbs=malloc(sizeof(fftwf_complex*)*NT), **ys=malloc(sizeof(fftwf_complex*)*NT);
        double complex **bbs=malloc(sizeof(double complex*)*NT);
        for(int t=0;t<NT;t++){ tbs[t]=fftwf_malloc(sizeof(fftwf_complex)*M);
            ys[t]=fftwf_malloc(sizeof(fftwf_complex)*ny); bbs[t]=malloc(sizeof(double complex)*nbb); }
        /* keep each visited channel's baseband across the 2 passes (a segment
         * visits ~21 of 80 channels; 32 covers it, overflow re-channelizes) */
        const int POOL=32; double complex **bbpool=malloc(sizeof(double complex*)*POOL);
        for(int t=0;t<POOL;t++) bbpool[t]=malloc(sizeof(double complex)*nbb);
        int seq_off=0; double subphase=0; int booted=0, drift_set=0; double drift_target=0;
        long nseg = src.stream? LONG_MAX : (src.nsamp+C-1)/C;
        for(long seg=0; seg<nseg; seg++){
            long s0=seg*C;
            iq_read(&src, s0-P-L/4, K+H, xin2);
            if(src.stream && src.eof && src.got_last==0) break;
            #pragma omp parallel for schedule(dynamic) num_threads(NT)
            for(long j=0;j<nblk;j++) fftwf_execute_dft(pf,xin2+j*H,spec2+j*L);
            double t0=(double)(s0-P)/sr;
            if(!booted){
                long nact=0;
                int sc=dehop_bootstrap(spec2,nblk,L,M,H,Hm,sr,ny,nbb,r,mask,pi,
                        tbs,ys,bbs,NT,chs,offs,nch,t0,seq,&seq_off,&subphase,&nact);
                fprintf(stderr,"de-hop bootstrap: seq_off=%d subphase=%.3fms fit=%d/%ld blocks (%.0f%%)\n",
                        seq_off,subphase*1e3,sc,nact,nact?100.0*sc/nact:0.0);
                booted=1;
            }
            pktv_t cp={0};
            de_hop_segment(spec2,nblk,L,M,H,Hm,sr,ny,nbb,r,mask,pi,tbs,ys,bbs,NT,bbpool,POOL,
                    seq,seq_off,subphase,cf,alias,t0,&cp);
            /* drift (SFO): the 4 packets per dwell are one SLOT_S (3.003ms)
             * apart, so they cluster at ONE phase modulo SLOT_S -- a stable
             * circular mean (modulo HOP_S they sit ~90 deg apart, their
             * resultant is ~0 and the mean angle wanders, which diverges the
             * loop). Hold that sub-slot phase constant across segments to track
             * the clock offset; subphase (and so the dwell boundary) rides with
             * it, staying in the inter-dwell gap. */
            double sx=0,sy=0; int ncl=0;
            for(int k=0;k<cp.n;k++){ double pt=cp.v[k].t*sr; if(pt<s0||pt>=s0+C) continue;
                double phh=(cp.v[k].t-subphase)-SLOT_S*floor((cp.v[k].t-subphase)/SLOT_S);
                double a=2*M_PI*phh/SLOT_S; sx+=cos(a); sy+=sin(a); ncl++; }
            if(ncl>=4){
                double am=atan2(sy,sx); if(am<0)am+=2*M_PI; double mph=am*SLOT_S/(2*M_PI);
                if(!drift_set){ drift_target=mph; drift_set=1; }
                else { double rr=mph-drift_target; while(rr>SLOT_S/2)rr-=SLOT_S; while(rr<-SLOT_S/2)rr+=SLOT_S;
                    subphase+=0.5*rr;
                    if(getenv("ELRS_DBG")) fprintf(stderr,"de-hop seg%ld subslot=%.3fms resid=%+.3fms subphase=%.3fms n%d\n",
                            seg,mph*1e3,rr*1e3,subphase*1e3,ncl); }
            }
            for(int k=0;k<cp.n;k++){ double pt=cp.v[k].t*sr; if(pt>=s0&&pt<s0+C) pkt_push(&all,&cp.v[k]); }
            free(cp.v);
            if(src.stream) flush_packets(&all,(double)s0/sr-1e-3,&nout,&ndup);
            if((seg&3)==0) fprintf(stderr,"\rde-hop %.2f s, %ld packets",(double)(s0+C)/sr,nout+all.n);
            if(src.stream && src.eof) break;
        }
        for(int t=0;t<NT;t++){ fftwf_free(tbs[t]); fftwf_free(ys[t]); free(bbs[t]); }
        for(int t=0;t<POOL;t++) free(bbpool[t]);
        free(bbpool); free(tbs);free(ys);free(bbs);
        fftwf_free(xin2); fftwf_free(spec2);
    } else if(!src.stream){
        /* FILE MODE: segments are independent (random-access read), so run them
         * across all cores. Each thread keeps its own file handle, FFT scratch
         * and channel buffers; FFTW plan execute_dft is thread-safe on distinct
         * arrays. Packets collected, deduped and printed once at the end. */
        long nseg=(src.nsamp+C-1)/C; long done=0;
        #pragma omp parallel
        {
            iqsrc_t s2=src; s2.f=fopen(datafn,"rb");
            fftwf_complex *xin2=fftwf_malloc(sizeof(fftwf_complex)*(K+H));
            fftwf_complex *spec2=fftwf_malloc(sizeof(fftwf_complex)*L*nblk);
            fftwf_complex *tb=fftwf_malloc(sizeof(fftwf_complex)*M);
            fftwf_complex *y=fftwf_malloc(sizeof(fftwf_complex)*ny);
            double complex *bb=malloc(sizeof(double complex)*nbb);
            double *E=malloc(sizeof(double)*nch*nsym_blk), *win=malloc(sizeof(double)*nsym_blk);
            pktv_t loc={0};
            #pragma omp for schedule(dynamic)
            for(long seg=0;seg<nseg;seg++){
                long s0=seg*C;
                iq_read(&s2,s0-P-L/4,K+H,xin2);
                for(long j=0;j<nblk;j++) fftwf_execute_dft(pf,xin2+j*H,spec2+j*L);
                /* pass A: per-channel block energy -> per-block max (winner) */
                for(int ci=0;ci<nch;ci++){
                    channelize(spec2,nblk,L,M,H,Hm,offs[ci],sr,ny,nbb,r,mask,pi,tb,y,bb);
                    block_energy(bb,nbb,E+(long)ci*nsym_blk);
                }
                for(long b=0;b<nsym_blk;b++){ double mx=0; for(int ci=0;ci<nch;ci++){ double e=E[(long)ci*nsym_blk+b]; if(e>mx)mx=e; } win[b]=mx; }
                /* pass B: demod only bursts on the strongest channel per block */
                for(int ci=0;ci<nch;ci++){
                    channelize(spec2,nblk,L,M,H,Hm,offs[ci],sr,ny,nbb,r,mask,pi,tb,y,bb);
                    pktv_t cp={0};
                    demod_channel(bb,nbb,chs[ci],(double)(s0-P)/sr,&cp,win);
                    for(int k=0;k<cp.n;k++){ double ti=cp.v[k].t*sr; if(ti>=s0 && ti<s0+C) pkt_push(&loc,&cp.v[k]); }
                    free(cp.v);
                }
                #pragma omp atomic
                done++;
                if((seg&7)==0) fprintf(stderr,"\r%ld / %ld segments",done,nseg);
            }
            #pragma omp critical(merge)
            for(int k=0;k<loc.n;k++) pkt_push(&all,&loc.v[k]);
            free(loc.v); free(bb); free(E); free(win); fftwf_free(y); fftwf_free(tb);
            fftwf_free(xin2); fftwf_free(spec2); if(s2.f) fclose(s2.f);
        }
    } else {
        /* STREAM MODE: the pipe is sequential, but for heavy SF (SF7/8) the
         * per-segment demod does not keep up on the few channels a narrowband
         * live capture holds (dedup leaves one busy channel -> one busy core).
         * So read a batch of NBATCH segments at once (still one monotonic pass
         * over the pipe, the look-back/ahead overlap carried in the cache) and
         * run the segments across all cores exactly like file mode; each thread
         * owns a whole segment (energy winner + demod), so no shared state.
         * Bits appear ~one batch behind the RF. */
        long NBATCH=(long)(1e9/(8.0*C)); if(NBATCH>16)NBATCH=16; if(NBATCH<2)NBATCH=2;
        long span=(NBATCH-1)*C + K + H;
        fftwf_complex *xbuf=fftwf_malloc(sizeof(fftwf_complex)*span);
        for(long bs=0; ; bs+=NBATCH*C){
            iq_read(&src,bs-P-L/4,span,xbuf);
            if(src.eof && src.got_last==0) break;
            #pragma omp parallel
            {
                fftwf_complex *spec2=fftwf_malloc(sizeof(fftwf_complex)*L*nblk);
                fftwf_complex *tb=fftwf_malloc(sizeof(fftwf_complex)*M);
                fftwf_complex *y=fftwf_malloc(sizeof(fftwf_complex)*ny);
                double complex *bb=malloc(sizeof(double complex)*nbb);
                double *E=malloc(sizeof(double)*nch*nsym_blk), *win=malloc(sizeof(double)*nsym_blk);
                pktv_t loc={0};
                #pragma omp for schedule(dynamic)
                for(long sg=0; sg<NBATCH; sg++){
                    long s0=bs+sg*C;
                    fftwf_complex *xw=xbuf+sg*C;      /* this segment's window */
                    for(long j=0;j<nblk;j++) fftwf_execute_dft(pf,xw+j*H,spec2+j*L);
                    /* pass A: per-channel block energy -> per-block winner */
                    for(int ci=0;ci<nch;ci++){
                        channelize(spec2,nblk,L,M,H,Hm,offs[ci],sr,ny,nbb,r,mask,pi,tb,y,bb);
                        block_energy(bb,nbb,E+(long)ci*nsym_blk);
                    }
                    for(long b=0;b<nsym_blk;b++){ double mx=0; for(int ci=0;ci<nch;ci++){ double e=E[(long)ci*nsym_blk+b]; if(e>mx)mx=e; } win[b]=mx; }
                    /* pass B: demod only the strongest channel per block */
                    for(int ci=0;ci<nch;ci++){
                        channelize(spec2,nblk,L,M,H,Hm,offs[ci],sr,ny,nbb,r,mask,pi,tb,y,bb);
                        pktv_t cp={0};
                        demod_channel(bb,nbb,chs[ci],(double)(s0-P)/sr,&cp,win);
                        for(int k=0;k<cp.n;k++){ double ti=cp.v[k].t*sr; if(ti>=s0 && ti<s0+C) pkt_push(&loc,&cp.v[k]); }
                        free(cp.v);
                    }
                }
                #pragma omp critical(merge)
                for(int k=0;k<loc.n;k++) pkt_push(&all,&loc.v[k]);
                free(loc.v); free(bb); free(E); free(win); fftwf_free(y); fftwf_free(tb); fftwf_free(spec2);
            }
            flush_packets(&all,(double)(bs+NBATCH*C)/sr-1e-3,&nout,&ndup);
            fprintf(stderr,"\r%.1f s in, %ld packets",(double)(bs+NBATCH*C)/sr,nout);
            if(src.eof) break;
        }
        fftwf_free(xbuf);
    }
    flush_packets(&all,HUGE_VAL,&nout,&ndup);          /* final: everything held */
    fprintf(stderr,"\n");
    fprintf(stderr,"demoded %ld packets (%d symbols each), %ld same-burst duplicates dropped\n",nout,NPAY,ndup);
    if(g_countpar){ printf("%ld\n",g_parcnt); fflush(stdout); }
    else if(g_decode){
        if(g_blind && !g_locked) fprintf(stderr,"blind: no UID lock (%d held packets)\n",g_hold_n);
        eldecode_emit(g_t0,g_rate,g_period,1);          /* final window */
        crli_free(&g_map); free(g_hold);
    }
    fftwf_destroy_plan(pf); fftwf_destroy_plan(pi);
    fftwf_free(xin); fftwf_free(spec); free(mask); free(all.v);
    if(src.threaded){ pthread_join(src.thr,NULL); free(src.ring);
        pthread_mutex_destroy(&src.mx); pthread_cond_destroy(&src.cv_data); pthread_cond_destroy(&src.cv_space); }
    if(!src.stream) fclose(src.f); free(src.cache);
    return 0;
}
