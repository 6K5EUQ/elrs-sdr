/* SPDX-License-Identifier: GPL-3.0-only */
/* Telemetry decode + reassembly stage (OTA CRC, MAVLink2, CRSF, JSON).
 * Per-rate constants come from -D flags (PLEN is the payload length). */
#ifndef ELDECODE_H
#define ELDECODE_H

/* mode: 0=auto, 1=mav, 2=crsf. Calls elrs_crc_init(). */
void eldecode_init(int mode);
/* CRC uid (UID4,UID5); may be called again after a blind lock. */
void eldecode_set_uid(int u4, int u5);
/* One packet: payload = PLEN bytes (already CR_LI-inverted). */
void eldecode_feed(double t, int ch, double cfo, double snr,
                   const unsigned char *payload, int par_ok);
/* Print one batch JSON line; resets the per-window counters unless final.
 * t0 / period_ms == NAN or rate == NULL print as null. */
void eldecode_emit(double t0, const char *rate, double period_ms, int final);

#endif
