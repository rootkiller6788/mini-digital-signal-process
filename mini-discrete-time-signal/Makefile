# Mini Discrete-Time Signal - Makefile
# Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed
#
# Targets:
#   make          - build all libraries and executables
#   make test     - build and run all tests
#   make examples - build all examples
#   make clean    - remove build artifacts

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -fPIC -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EX_DIR   = examples
BLD_DIR  = build

# Library sources
LIB_SRCS = $(SRC_DIR)/dtsignal_sequence.c \
           $(SRC_DIR)/dtsignal_transform.c \
           $(SRC_DIR)/dtsignal_convolution.c \
           $(SRC_DIR)/dtsignal_sampling.c \
           $(SRC_DIR)/dtsignal_filter.c \
           $(SRC_DIR)/dtsignal_dft.c

LIB_OBJS = $(patsubst $(SRC_DIR)/%.c,$(BLD_DIR)/%.o,$(LIB_SRCS))

# Test sources
TST_SRCS = $(TST_DIR)/test_sequence.c \
           $(TST_DIR)/test_transform.c \
           $(TST_DIR)/test_convolution.c \
           $(TST_DIR)/test_sampling.c \
           $(TST_DIR)/test_filter.c \
           $(TST_DIR)/test_dft.c

TST_BINS = $(patsubst $(TST_DIR)/test_%.c,$(BLD_DIR)/test_%,$(TST_SRCS))

# Example sources
EX_SRCS  = $(EX_DIR)/ex_sampling_reconstruct.c \
           $(EX_DIR)/ex_convolution_demo.c \
           $(EX_DIR)/ex_basic_filter.c

EX_BINS  = $(patsubst $(EX_DIR)/%.c,$(BLD_DIR)/%,$(EX_SRCS))

.PHONY: all test examples clean lines lean-check

all: $(LIB_OBJS) test examples

# Build library objects
$(BLD_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/*.h
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Build test binaries
$(BLD_DIR)/test_%: $(TST_DIR)/test_%.c $(LIB_OBJS)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(LIB_OBJS) -o $@ $(LDFLAGS)

# Build example binaries
$(BLD_DIR)/ex_%: $(EX_DIR)/ex_%.c $(LIB_OBJS)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(LIB_OBJS) -o $@ $(LDFLAGS)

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
	@if [ -f $(SRC_DIR)/dtsignal_theorems.lean ]; then \
		echo "Lean: formalization file present: src/dtsignal_theorems.lean"; \
	else \
		echo "Lean: formalization file MISSING"; \
	fi

# Line count check
lines:
	@echo "include/ lines: $$(cat $(INC_DIR)/*.h | wc -l)"
	@echo "src/ lines:     $$(cat $(SRC_DIR)/*.c $(SRC_DIR)/*.lean 2>/dev/null | wc -l)"
	@echo "total (inc+src): $$(cat $(INC_DIR)/*.h $(SRC_DIR)/*.c $(SRC_DIR)/*.lean 2>/dev/null | wc -l)"

clean:
	rm -rf $(BLD_DIR)
