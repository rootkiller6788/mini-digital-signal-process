# Makefile for mini-wavelet-transform
# Wavelet Transform Library - DWT, CWT, Denoising, Compression
#
# Targets:
#   make          - build library and tests
#   make test     - build and run tests
#   make examples - build all examples
#   make clean    - remove build artifacts

CC      := gcc
CFLAGS  := -Wall -Wextra -std=c11 -O2 -I./include
LDFLAGS := -lm

COMMON_SRC  := src/wavelet_common.c
HAAR_SRC    := src/haar_wavelet.c
DAUB_SRC    := src/daubechies_wavelet.c
DWT_SRC     := src/dwt_filterbank.c
DENOISE_SRC := src/wavelet_denoise.c

ALL_SRC := $(COMMON_SRC) $(HAAR_SRC) $(DAUB_SRC) $(DWT_SRC) $(DENOISE_SRC)
ALL_OBJ := $(ALL_SRC:.c=.o)

TEST_SRC := tests/test_wavelet.c
TEST_BIN := test_wavelet

EX1_SRC := examples/example_denoise.c
EX2_SRC := examples/example_edge_detect.c
EX3_SRC := examples/example_image_2d.c
EX1_BIN := example_denoise
EX2_BIN := example_edge_detect
EX3_BIN := example_image_2d

.PHONY: all test examples clean

all: $(ALL_OBJ) $(TEST_BIN)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(ALL_OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(ALL_OBJ) -o $(TEST_BIN) $(LDFLAGS)

examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)

$(EX1_BIN): $(ALL_OBJ) $(EX1_SRC)
	$(CC) $(CFLAGS) $(EX1_SRC) $(ALL_OBJ) -o $(EX1_BIN) $(LDFLAGS)

$(EX2_BIN): $(ALL_OBJ) $(EX2_SRC)
	$(CC) $(CFLAGS) $(EX2_SRC) $(ALL_OBJ) -o $(EX2_BIN) $(LDFLAGS)

$(EX3_BIN): $(ALL_OBJ) $(EX3_SRC)
	$(CC) $(CFLAGS) $(EX3_SRC) $(ALL_OBJ) -o $(EX3_BIN) $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

clean:
	rm -f $(ALL_OBJ) $(TEST_BIN) $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)
	rm -f src/*.o tests/*.o
