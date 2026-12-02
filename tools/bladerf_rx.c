/* SPDX-License-Identifier: GPL-3.0-only */
// bladerf_rx: receive-only SC16 stream to a file/FIFO (buffered USB RX).
// (512 buffers x 16384 samples, 128 transfers, 1000 ms timeout).
// usage: bladerf_rx <out|--> <cf_hz> <sr> <bw> <gain_db> [seconds]   (seconds 0 = until SIGTERM)
// stderr: one line per error, final line "done samples=<n> errors=<e>".
#include <libbladeRF.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static volatile sig_atomic_t stop = 0;
static void on_sig(int s) { (void)s; stop = 1; }

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: %s out cf sr bw gain [sec]\n", argv[0]); return 2; }
    uint64_t cf = strtoull(argv[2], 0, 10);
    uint32_t sr = strtoul(argv[3], 0, 10), bw = strtoul(argv[4], 0, 10);
    int gain = atoi(argv[5]);
    double sec = argc > 6 ? atof(argv[6]) : 0;
    signal(SIGTERM, on_sig); signal(SIGINT, on_sig); signal(SIGPIPE, on_sig);
    struct bladerf *d;
    int s = bladerf_open(&d, NULL);
    if (s) { fprintf(stderr, "open: %s\n", bladerf_strerror(s)); return 1; }
    bladerf_channel ch = BLADERF_CHANNEL_RX(0);
    uint32_t a;
    if ((s = bladerf_set_frequency(d, ch, cf)) || (s = bladerf_set_sample_rate(d, ch, sr, &a)) ||
        (s = bladerf_set_bandwidth(d, ch, bw, &a)) || (s = bladerf_set_gain_mode(d, ch, BLADERF_GAIN_MGC)) ||
        (s = bladerf_set_gain(d, ch, gain)) ||
        (s = bladerf_sync_config(d, BLADERF_RX_X1, BLADERF_FORMAT_SC16_Q11, 512, 16384, 128, 1000)) ||
        (s = bladerf_enable_module(d, ch, true))) {
        fprintf(stderr, "setup: %s\n", bladerf_strerror(s)); bladerf_close(d); return 1;
    }
    FILE *f = strcmp(argv[1], "-") ? fopen(argv[1], "wb") : stdout;   /* "-" = stdout */
    if (!f) { perror("out"); bladerf_close(d); return 1; }
    setvbuf(f, NULL, _IOFBF, 1 << 22);
    enum { N = 16384 * 16 };
    int16_t *buf = malloc(N * 4);
    uint64_t n = 0, lim = sec > 0 ? (uint64_t)(sec * sr) : UINT64_MAX;
    int errs = 0;
    while (!stop && n < lim) {
        s = bladerf_sync_rx(d, buf, N, NULL, 1000);
        if (s) { fprintf(stderr, "rx error at %.3f s: %s\n", (double)n / sr, bladerf_strerror(s)); errs++; break; }
        if (n == 0) {   /* wall time of sample 0 (the first buffer just ended) */
            struct timespec ts; clock_gettime(CLOCK_REALTIME, &ts);
            fprintf(stderr, "t0 %.6f\n", ts.tv_sec + ts.tv_nsec * 1e-9 - (double)N / sr);
        }
        if (fwrite(buf, 4, N, f) != N) break;
        n += N;
    }
    fclose(f);
    bladerf_enable_module(d, ch, false);
    bladerf_close(d);
    fprintf(stderr, "done samples=%llu seconds=%.3f errors=%d\n", (unsigned long long)n, (double)n / sr, errs);
    return errs ? 3 : 0;
}
