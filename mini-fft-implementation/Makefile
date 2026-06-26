# Mini FFT Implementation — Makefile
# Reference: Cooley & Tukey (1965), Oppenheim & Schafer (2010)
#
# Targets:
#   make          — build all libraries and executables
#   make test     — build and run all tests
#   make examples — build all examples
#   make clean    — remove build artifacts
#   make lines    — line count report

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -fPIC -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EX_DIR   = examples
BLD_DIR  = build

# Library sources (all .c files in src/)
LIB_SRCS = $(SRC_DIR)/fft_core.c \
           $(SRC_DIR)/fft_radix2.c \
           $(SRC_DIR)/fft_convolution.c \
           $(SRC_DIR)/fft_spectrum.c \
           $(SRC_DIR)/fft_advanced.c

LIB_OBJS = $(patsubst $(SRC_DIR)/%.c,$(BLD_DIR)/%.o,$(LIB_SRCS))

# Test sources
TST_SRCS = $(TST_DIR)/test_fft_core.c \
           $(TST_DIR)/test_fft_advanced.c

TST_BINS = $(patsubst $(TST_DIR)/%.c,$(BLD_DIR)/test_%,$(TST_SRCS))

# Example sources
EX_SRCS  = $(EX_DIR)/ex_spectrum_analyzer.c \
           $(EX_DIR)/ex_fast_convolution.c \
           $(EX_DIR)/ex_ofdm_modem.c

EX_BINS  = $(patsubst $(EX_DIR)/%.c,$(BLD_DIR)/%,$(EX_SRCS))

.PHONY: all test examples clean lines lean-check

all: $(LIB_OBJS) test examples

# Build library objects
$(BLD_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/*.h
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Build test binaries
$(BLD_DIR)/test_%: $(TST_DIR)/%.c $(LIB_OBJS)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(LIB_OBJS) -o $@ $(LDFLAGS)

# Build example binaries
$(BLD_DIR)/%: $(EX_DIR)/%.c $(LIB_OBJS)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(LIB_OBJS) -o $@ $(LDFLAGS)

# Run all tests
test: $(TST_BINS)
	@echo "=== Running FFT Tests ==="
	@fail=0; \
	for t in $(TST_BINS); do \
		echo "--- $$t ---"; \
		./$$t || fail=1; \
	done; \
	if [ $$fail -eq 0 ]; then \
		echo "=== All Tests Passed ==="; \
	else \
		echo "=== Some Tests Failed ==="; \
		exit 1; \
	fi

# Build examples
examples: $(EX_BINS)

# Check for Lean 4 formalization
lean-check:
	@if [ -f $(SRC_DIR)/fft_formal.lean ]; then \
		echo "Lean 4 formalization present: $(SRC_DIR)/fft_formal.lean"; \
	else \
		echo "Lean 4 formalization NOT FOUND"; \
	fi

# Line count report
lines:
	@echo "=== Line Count Report ==="
	@echo "include/ lines: $$(cat $(INC_DIR)/*.h 2>/dev/null | wc -l)"
	@echo "src/ lines (.c): $$(cat $(SRC_DIR)/*.c 2>/dev/null | wc -l)"
	@echo "src/ lines (.lean): $$(cat $(SRC_DIR)/*.lean 2>/dev/null | wc -l)"
	@echo "total (include + src .c): $$(cat $(INC_DIR)/*.h $(SRC_DIR)/*.c 2>/dev/null | wc -l)"

# Filler detection scan (SKILL.md §10.1)
audit:
	@echo "=== Filler Detection Scan ==="
	@echo "--- Checking _fnN patterns ---"
	@grep -rn "_fn[0-9]" $(SRC_DIR)/ $(INC_DIR)/ 2>/dev/null || echo "  (clean)"
	@echo "--- Checking _auxN patterns ---"
	@grep -rn "_aux[0-9]" $(SRC_DIR)/ $(INC_DIR)/ 2>/dev/null || echo "  (clean)"
	@echo "--- Checking _extN patterns ---"
	@grep -rn "_ext[0-9][^a-z]" $(SRC_DIR)/ $(INC_DIR)/ 2>/dev/null || echo "  (clean)"
	@echo "--- Checking filler keywords ---"
	@grep -rn "algorithm variant\|auxiliary function\|extension point\|supplemental assert" $(SRC_DIR)/ $(INC_DIR)/ 2>/dev/null || echo "  (clean)"
	@echo "--- Checking TODO/FIXME/stub/placeholder ---"
	@grep -rn "TODO\|FIXME\|stub\|placeholder" $(SRC_DIR)/ $(INC_DIR)/ $(TST_DIR)/ $(EX_DIR)/ 2>/dev/null || echo "  (clean)"
	@echo "--- Checking Lean sorry ---"
	@grep -rn "\bsorry\b" $(SRC_DIR)/*.lean 2>/dev/null || echo "  (clean)"
	@echo "=== Audit Complete ==="

# Build and run everything, then run audit
check: all lean-check audit
	@echo "=== Full Check Complete ==="

clean:
	rm -rf $(BLD_DIR)
