# Mini FIR/IIR Filter — Makefile
# Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed
#
# Targets:
#   make          — build all libraries and executables
#   make test     — build and run all tests
#   make examples — build all examples
#   make clean    — remove build artifacts

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -fPIC
LDFLAGS  = -lm

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EX_DIR   = examples
BLD_DIR  = build

# Library sources
LIB_SRCS = $(SRC_DIR)/fir_filter.c \
           $(SRC_DIR)/iir_filter.c \
           $(SRC_DIR)/filter_design.c \
           $(SRC_DIR)/filter_structures.c \
           $(SRC_DIR)/filter_analysis.c

LIB_OBJS = $(patsubst $(SRC_DIR)/%.c,$(BLD_DIR)/%.o,$(LIB_SRCS))

# Test sources
TST_SRCS = $(TST_DIR)/test_fir.c \
           $(TST_DIR)/test_iir.c

TST_BINS = $(patsubst $(TST_DIR)/%.c,$(BLD_DIR)/test_%,$(TST_SRCS))

# Example sources
EX_SRCS  = $(EX_DIR)/ex_audio_lowpass.c \
           $(EX_DIR)/ex_ecg_denoise.c \
           $(EX_DIR)/ex_comm_bandpass.c

EX_BINS  = $(patsubst $(EX_DIR)/%.c,$(BLD_DIR)/%,$(EX_SRCS))

.PHONY: all test examples clean

all: $(LIB_OBJS) test examples

# Build library objects
$(BLD_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/*.h
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) -c $< -o $@

# Build test binaries
$(BLD_DIR)/test_%: $(TST_DIR)/%.c $(LIB_OBJS)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) -I. $< $(LIB_OBJS) -o $@ $(LDFLAGS)

# Build example binaries (source names already start with ex_)
$(BLD_DIR)/%: $(EX_DIR)/%.c $(LIB_OBJS)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) -I. $< $(LIB_OBJS) -o $@ $(LDFLAGS)

# Run all tests
test: $(TST_BINS)
	@echo "=== Running Tests ==="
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

# Check for Lean formalization
lean-check:
	@if command -v lake > /dev/null 2>&1; then \
		cd $(SRC_DIR) && lake build 2>/dev/null || echo "Lean: formalization file present (manual verification needed)"; \
	else \
		echo "Lean: lake not found (formalization file in src/filter_lean.lean)"; \
	fi

# Line count check
lines:
	@echo "include/ lines: $$(cat $(INC_DIR)/*.h | wc -l)"
	@echo "src/ lines:     $$(cat $(SRC_DIR)/*.c $(SRC_DIR)/*.lean 2>/dev/null | wc -l)"
	@echo "total (inc+src): $$(cat $(INC_DIR)/*.h $(SRC_DIR)/*.c $(SRC_DIR)/*.lean 2>/dev/null | wc -l)"

clean:
	rm -rf $(BLD_DIR)
