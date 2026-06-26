# Makefile for mini-audio-speech-dsp
# Builds library, tests, and examples.

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -pedantic -O2 -g -Iinclude -D_USE_MATH_DEFINES
LDFLAGS  = -lm
LEAN     = lean

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXA_DIR  = examples
BLD_DIR  = build

# Library source files (exclude .lean)
LIB_SRCS = $(filter-out $(SRC_DIR)/%.lean, $(wildcard $(SRC_DIR)/*.c))
LIB_OBJS = $(patsubst $(SRC_DIR)/%.c, $(BLD_DIR)/%.o, $(LIB_SRCS))

# Test source files
TST_SRCS = $(wildcard $(TST_DIR)/*.c)
TST_BINS = $(patsubst $(TST_DIR)/%.c, $(BLD_DIR)/test_%, $(TST_SRCS))

# Example source files
EXA_SRCS = $(wildcard $(EXA_DIR)/*.c)
EXA_BINS = $(patsubst $(EXA_DIR)/%.c, $(BLD_DIR)/example_%, $(EXA_SRCS))

.PHONY: all clean test examples check-lean

all: $(BLD_DIR) $(LIB_OBJS)

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/*.h | $(BLD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Build all test binaries
tests: $(TST_BINS)

$(BLD_DIR)/test_%: $(TST_DIR)/%.c $(LIB_OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(LIB_OBJS) -o $@ $(LDFLAGS)

# Build all example binaries
examples: $(EXA_BINS)

$(BLD_DIR)/example_%: $(EXA_DIR)/%.c $(LIB_OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(LIB_OBJS) -o $@ $(LDFLAGS)

# Run all tests
test: tests
	@pass=0; fail=0; \
	for t in $(TST_BINS); do \
		echo "Running $$t..."; \
		if ./$$t > /dev/null 2>&1; then \
			echo "  PASS: $$t"; pass=$$((pass+1)); \
		else \
			echo "  FAIL: $$t"; fail=$$((fail+1)); \
		fi; \
	done; \
	echo "================================="; \
	echo "Results: $$pass passed, $$fail failed"; \
	test $$fail -eq 0

# Run all examples
run-examples: examples
	@for e in $(EXA_BINS); do \
		echo "========================================="; \
		echo "Running $$e"; \
		echo "========================================="; \
		./$$e; \
	done

# Type-check Lean files
check-lean:
	@for f in $(SRC_DIR)/*.lean; do \
		echo "Checking $$f..."; \
		$(LEAN) --check $$f || exit 1; \
	done; \
	echo "Lean checks passed"

clean:
	rm -rf $(BLD_DIR)

# Quick build without tests
quick: $(LIB_OBJS)
