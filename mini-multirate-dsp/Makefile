# Makefile -- mini-multirate-dsp
# Builds library, tests, examples

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS  = -lm

LIB_SRCS = src/multirate_core.c            src/multirate_filters.c            src/multirate_converter.c            src/multirate_filterbank.c            src/multirate_applications.c

LIB_OBJS = $(LIB_SRCS:.c=.o)

TEST_SRC  = tests/test_multirate.c
TEST_BIN  = tests/test_multirate

EX_SRC1 = examples/example_audio_src.c
EX_SRC2 = examples/example_sdr_decimation.c
EX_SRC3 = examples/example_filterbank_demo.c
EX_BIN1 = examples/example_audio_src
EX_BIN2 = examples/example_sdr_decimation
EX_BIN3 = examples/example_filterbank_demo

.PHONY: all clean test examples

all: test examples

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(TEST_SRC) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

$(EX_BIN1): $(EX_SRC1) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

$(EX_BIN2): $(EX_SRC2) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

$(EX_BIN3): $(EX_SRC3) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

examples: $(EX_BIN1) $(EX_BIN2) $(EX_BIN3)

run-example1: $(EX_BIN1)
	./$(EX_BIN1)

run-example2: $(EX_BIN2)
	./$(EX_BIN2)

run-example3: $(EX_BIN3)
	./$(EX_BIN3)

clean:
	rm -f src/*.o
	rm -f $(TEST_BIN) $(TEST_BIN).exe
	rm -f $(EX_BIN1) $(EX_BIN1).exe
	rm -f $(EX_BIN2) $(EX_BIN2).exe
	rm -f $(EX_BIN3) $(EX_BIN3).exe
