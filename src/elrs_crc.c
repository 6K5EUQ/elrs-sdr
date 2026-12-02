/* SPDX-License-Identifier: GPL-3.0-only */
/* ELRS OTA CRC, both packet formats.
 *  OTA-13 (PLEN>=13): 16-bit, poly 0x3D65, data = buf[0..PLEN-3], rx = buf[PLEN-2]|buf[PLEN-1]<<8
 *  OTA-8  (PLEN<13) : 14-bit, poly 0x2E57, data = [buf[0]&3, buf[1..PLEN-2]],
 *                     rx = ((buf[0]>>2)<<8)|buf[PLEN-1]
 * init = ((UID4<<8)|UID5) ^ (OTA_VER<<8) ^ nonce. */
#include <stdlib.h>
#include "elrs_crc.h"

#define OTA_VER 4

static int W, POLY, DLEN;        /* CRC width, poly, data length */
static int *ZINV;                /* value -> init (inverse of CRC-of-zeros) */

static int crc_raw_bits(const unsigned char *data, int n, int init){
    int mask=(1<<W)-1, hb=1<<(W-1), sh=W-8;
    int crc=init&mask;
    for(int i=0;i<n;i++){
        crc ^= (data[i]<<sh)&mask;
        for(int b=0;b<8;b++) crc = (crc&hb)? ((crc<<1)^POLY)&mask : (crc<<1)&mask;
    }
    return crc;
}

void elrs_crc_init(void){
    if(ZINV) return;                      /* idempotent: decode and blind both init */
    if(PLEN>=13){ W=16; POLY=0x3D65; DLEN=PLEN-2; }
    else        { W=14; POLY=0x2E57; DLEN=PLEN-1; }
    int span=1<<W;
    unsigned char *zero=calloc(DLEN,1);
    ZINV=malloc(sizeof(int)*span);
    for(int i=0;i<span;i++) ZINV[crc_raw_bits(zero,DLEN,i)]=i;   /* Z is a bijection */
    free(zero);
}

/* data bytes + received CRC for one PLEN-byte packet */
static int crc_fields(const unsigned char *buf, unsigned char *data_out){
    if(W==16){ for(int i=0;i<PLEN-2;i++) data_out[i]=buf[i]; return buf[PLEN-2]|(buf[PLEN-1]<<8); }
    data_out[0]=buf[0]&3; for(int i=1;i<=PLEN-2;i++) data_out[i]=buf[i];
    return ((buf[0]>>2)<<8)|buf[PLEN-1];
}

int elrs_crc_hi(int x){ return (x>>8) & ((1<<(W-8))-1); }

int elrs_crc_init_of(const unsigned char *buf){
    unsigned char data[16];
    int rx=crc_fields(buf,data);
    return ZINV[rx ^ crc_raw_bits(data,DLEN,0)];
}

int elrs_crc_ok(const unsigned char *buf, int init){
    unsigned char data[16];
    int rx=crc_fields(buf,data);
    return crc_raw_bits(data,DLEN,init)==rx;
}

int elrs_crc_init_from_uid(int u4,int u5,int nonce){ return ((u4<<8)|u5)^(OTA_VER<<8)^nonce; }
