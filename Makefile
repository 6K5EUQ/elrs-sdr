# elrs-sdr — build the per-rate demodulator binaries and the bladeRF capture helper.
#
#   make            build the per-rate demodulators into build/ (no libbladeRF needed)
#   make rates      same as make
#   make bladerf_rx optional capture helper (needs libbladeRF; else bladeRF-cli is used)
#   make clean
#
# The demodulator is one C source compiled once per ELRS 2.4 GHz rate, with the
# link parameters baked in as -D constants (SF / NPAY / NPRE). The driver picks
# the right binary after it auto-detects the rate from the packet interval.

CC      ?= cc
CFLAGS  ?= -O2 -fopenmp
LDLIBS  := -lfftw3f -lm -lpthread

BUILD   := build
SRC     := src/elrs_demod.c src/crli.c src/elrs_crc.c src/eldecode.c src/blind.c
HDRS    := src/crli.h src/elrs_crc.h src/eldecode.h src/blind.h

# name : SF : NPAY : NPRE : CR_DEN : PLEN : SLOT_S : HOP_INT   (NPAY = 2 + ceil(CR_den*(OTA*2)/SF))
RATES   := 500Hz:5:22:12:6:8:0.002000:4 333Full:5:44:12:8:13:0.003003:4 \
           250Hz:6:24:14:8:8:0.004000:4 150Hz:7:21:12:8:8:0.006666:4 \
           100Full:7:32:12:8:13:0.010000:4 50Hz:8:18:12:8:8:0.020000:2

RATE_BINS := $(foreach r,$(RATES),$(BUILD)/elrs_demod_$(word 1,$(subst :, ,$(r))))

.PHONY: all rates bladerf_rx clean
all: rates

rates: $(RATE_BINS)

$(BUILD)/elrs_demod_%: $(SRC) $(HDRS) | $(BUILD)
	$(eval P := $(filter $*:%,$(RATES)))
	$(CC) $(CFLAGS) -Isrc \
	  -DSF=$(word 2,$(subst :, ,$(P))) \
	  -DNPAY=$(word 3,$(subst :, ,$(P))) \
	  -DNPRE=$(word 4,$(subst :, ,$(P))) \
	  -DCR_DEN=$(word 5,$(subst :, ,$(P))) \
	  -DPLEN=$(word 6,$(subst :, ,$(P))) \
	  -DSLOT_S=$(word 7,$(subst :, ,$(P))) \
	  -DHOP_INT=$(word 8,$(subst :, ,$(P))) \
	  -o $@ $(SRC) $(LDLIBS)

bladerf_rx: $(BUILD)/bladerf_rx
$(BUILD)/bladerf_rx: tools/bladerf_rx.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< -lbladeRF

$(BUILD):
	mkdir -p $(BUILD)

clean:
	rm -rf $(BUILD)
