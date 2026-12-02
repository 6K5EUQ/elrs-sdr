/* SPDX-License-Identifier: GPL-3.0-only */
/* ELRS OTA CRC (see elrs_crc.c). Format (16-bit vs 14-bit) comes from PLEN. */
#ifndef ELRS_CRC_H
#define ELRS_CRC_H

void elrs_crc_init(void);                         /* build tables; call once */
int  elrs_crc_hi(int x);                           /* UID-high part of a CRC init */
int  elrs_crc_init_of(const unsigned char *buf);   /* CRC init that makes this packet check */
int  elrs_crc_ok(const unsigned char *buf, int init);
int  elrs_crc_init_from_uid(int u4, int u5, int nonce);

#endif
