# elrs-sdr

Real-time **ExpressLRS 2.4 GHz** decoder for a **bladeRF**, targeting a Raspberry Pi 5.

It captures the band with a bladeRF, auto-detects the ELRS packet rate,
channelizes and demodulates every burst on every FHSS channel, reverses the
SX1280 LoRa interleaver/CR_LI map, checks the OTA CRC, and reassembles the link
payload — recovering **CRSF** telemetry and **MAVLink** (GPS, attitude, battery)
from the downlink in real time.

---

## What it does

- **All six ELRS 2.4 GHz rates**: 50 Hz, 150 Hz, 250 Hz, 500 Hz, and the Full-telem
  rates 100 Hz Full and 333 Hz Full (SF5–SF8, CR_LI 4/8 and 4/6).
- **Rate auto-detection** by trial demodulation: the first window is demodulated
  at every rate and the rate with the most parity-valid packets is kept
  (`--elrs-rate` skips it).
- **No bind phrase needed**: the full UID is recovered blindly. UID4,5 come from
  inverting the OTA CRC init of any parity-valid packet (no SYNC packet needed),
  and UID2,3 (the hop seed) from the hop pattern — see below. RC/telemetry CRC
  checks start once that lock lands (about 0.5–0.75 s of packets).
- **Blind FHSS recovery**: brute-forces the 2^16 hop-sequence seeds (UID2,3)
  against the observed channel hops, recovering the full hop sequence.
- **CR_LI de-interleave** reconstructed algorithmically (`src/crli.c`), verified
  bit-for-bit against on-air SX1280 measurements at all six rates.
- **Payload decode**: the ELRS OTA CRC, then CRSF or MAVLink2 reassembly
  (auto-detected per stream).
- **Receive only** — there is no transmit path anywhere in the code.

## Hardware

| Part | |
| --- | --- |
| SDR | bladeRF 2.0 micro xA9 (measured) |
| Host | x86-64 laptop (measured); Raspberry Pi 5 is the target, not yet benchmarked |

**Coverage:** the defaults (2439.9 MHz, 40 MSPS) cover roughly half of the 80
ELRS channels at once. Widen `--rate` (sample rate) to cover more of the band;
raise `--freq` to move the window. 61.44 MSPS with `--alias 1` (channels the
ADC aliases in from outside the band) covers all 80 channels: 60 direct + 20
aliased, the aliased ones ~9 dB weaker after the analog filter.

**bladeRF notes (measured):**

- libbladeRF 2.5.0 with FX3 2.6.0 / FPGA 0.16.0 stalls RX within 1–31 s
  (`Transfer timed out`). libbladeRF 2.6.0 mostly fixes it.
- Remaining USB stalls depend on power: rare on mains, every few seconds on a
  battery-powered laptop. Power the bladeRF from its 5 V DC jack.

## Build

Dependencies: a C compiler with OpenMP, `libfftw3f`, and `libbladeRF`
(for the capture helper). The live path is all C — no Python.

```sh
sudo apt install build-essential libfftw3-dev libbladerf-dev
make
```

This builds one demodulator binary per rate into `build/`. `./elrs-sdr` also
builds them on first run, together with the `bladerf_rx` live-capture helper
(from `libbladeRF`). For **live capture** you need either that helper or the
`bladeRF-cli` program (a separate package — `apt install bladerf` on Debian/
Ubuntu); the entrypoint uses `bladerf_rx` when present and falls back to
`bladeRF-cli`. Decoding an existing capture with `--file` needs neither.
Each binary demodulates, inverts the CR_LI map, runs the CRC, recovers the UID by
blind FHSS lock and reassembles MAVLink/CRSF — the bash entrypoint only captures
and picks the rate.

## Quick start

Everything runs through one POSIX-bash entrypoint — no install step, so it works
as-is on any machine with a bladeRF:

```sh
./elrs-sdr                      # live from the bladeRF, one JSON line per window
./elrs-sdr --once               # a single capture window, then exit
./elrs-sdr --file cap.sc16      # decode an existing int16 IQ capture
./elrs-sdr --help               # all tunables (freq, rate, gain, uid, link ...)
./elrs-sdr --rate 61440000 --alias 1 --elrs-rate 333Full   # whole band, fixed rate
```

No key is needed. The UID is recovered blindly from the hop pattern within the
first window or two (no SYNC packet required) and then reused. To pin a known
UID instead, pass `--uid` (only u2..u5 matter):

```sh
./elrs-sdr --uid 0,0,2,3,5,6
```

The per-rate binary runs the whole decode itself:

```sh
./build/elrs_demod_333Full cap.sc16 -s 40000000 -f 2439900000 --decode --blind \
  --rate 333Full --period 3.003
```

`--decode` turns on CR_LI inverse + CRC + reassembly; `--blind` recovers the UID
from the hops (or give `-u u0,..,u5` to pin it). Without `--decode` the binary
prints one raw `PKT ... bits:` line per burst, for inspection or external tools.

## Output

One JSON object per capture window on stdout:

```json
{"t0":1700000000.0,"rate":"333Full","period_ms":3.003,"uid45":[4,5],
 "pkts":[[12.3,41,9.8,1.2]],"syncs":[[4,5,7,0,6]],"crc_n":320,"crc_ok":318,
 "mav":{"33":6,"30":6},"telem":{"lat":0.0,"lon":0.0,"alt":42.0},"link":"mav"}
```

- `t0`: window start, Unix seconds (`null` for `--file`).
- `rate` / `period_ms`: detected rate name and its packet interval.
- `uid45`: the `[UID4, UID5]` used for the CRC this window.
- `pkts`: `[t_ms, channel, snr, cfo_khz]` per burst; `snr` is the linear preamble peak / median amplitude ratio, not dB (`t_ms` restarts at 0 each window).
- `syncs`: `[UID4, UID5, fhssIndex, nonce, rfRate]` from CRC-valid SYNC packets.
- `crc_n` / `crc_ok`: packets seen / packets that passed the OTA CRC.
- `mav` / `telem`: decoded MAVLink (or CRSF) message counts and the latest values.
- `link`: the link mode that locked (`mav`, `crsf`, or `null`).

## How it works

```
[bladeRF] --USB--> capture --> rate detect --> channelize (overlap-save filter bank)
   --> per-channel LoRa dechirp + gray decode --> CR_LI de-interleave + parity
   --> blind UID lock (CRC-init inversion + hop pattern) --> OTA CRC
   --> CRSF / MAVLink reassembly --> JSON
```

The decoder is one C source compiled once per rate (`src/elrs_demod.c` plus
`src/crli.c`, `src/elrs_crc.c`, `src/eldecode.c`, `src/blind.c`). It streams the
capture in segments, so multi-GB captures at 61.44 MSPS work on the Pi. The CR_LI
de-interleave map is reconstructed algorithmically (`src/crli.c`); `src/blind.c`
brute-forces the 2^16 hop seeds to recover the UID with no binding phrase.

## Performance

All six ELRS 2.4 GHz rates decode in real time at **up to 99 % of received
packets passing the OTA CRC**, verified at every rate. The 333 Hz Full link
(SF5, CR_LI 4/8) is the most heavily instrumented — measured on the ground (a
10-minute 61.44 MSPS run over all 80 channels) and in a flight out to 140 m:

- **Decode correctness** — of the packets it receives, about **99 % pass the OTA
  CRC**: on 333 Hz Full, 98.8 % across the whole ground run, 99.8 % at SNR ≥ 25 dB,
  and 99.4 % on the flight capture. The blind UID lock never returned a wrong UID.
- **Coverage** — the share of all transmitted slots it catches depends on range
  and SNR. Downlink: ~95 % on the ground, ~73 % at 140 m in flight; uplink
  ~96–99 %.
- **All six rates** — end-to-end real-time decode reaches up to 99 % CRC at each
  rate; the CR_LI map and rate auto-detection are verified across all six.

## Legal

This tool is for decoding **your own** radio links and for **authorized** testing
only. Interception of radio communications you are not a party to may be illegal
in your jurisdiction — rules differ by country. You are responsible for operating
within the law.

## License & credits

Licensed under **GPL-3.0** (see `LICENSE`), matching the ExpressLRS project.

- [ExpressLRS](https://github.com/ExpressLRS/ExpressLRS) — the open FHSS link this
  decodes.
- [libbladeRF](https://github.com/Nuand/bladeRF) — Nuand's bladeRF driver.
