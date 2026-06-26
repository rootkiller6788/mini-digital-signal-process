# Mini DSP Processor - Makefile
CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -fPIC
LDFLAGS  = -lm
SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EX_DIR   = examples
BLD_DIR  = build
LIB_SRCS = $(SRC_DIR)/dsp_processor_arch.c $(SRC_DIR)/dsp_fixed_point.c $(SRC_DIR)/dsp_instruction_set.c $(SRC_DIR)/dsp_addressing.c $(SRC_DIR)/dsp_pipeline.c
LIB_OBJS = $(patsubst $(SRC_DIR)/%.c,$(BLD_DIR)/%.o,$(LIB_SRCS))
TST_SRCS = $(TST_DIR)/test_processor.c $(TST_DIR)/test_fixed_point.c
TST_BINS = $(patsubst $(TST_DIR)/%.c,$(BLD_DIR)/test_%,$(TST_SRCS))
EX_SRCS  = $(EX_DIR)/ex_fir_on_dsp.c $(EX_DIR)/ex_fft_butterfly.c $(EX_DIR)/ex_real_time_filter.c
EX_BINS  = $(patsubst $(EX_DIR)/%.c,$(BLD_DIR)/%,$(EX_SRCS))

.PHONY: all test examples clean lines

all: $(LIB_OBJS) test examples

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/*.h
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) -c $< -o $@

$(BLD_DIR)/test_%: $(TST_DIR)/%.c $(LIB_OBJS)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) $< $(LIB_OBJS) -o $@ $(LDFLAGS)

$(BLD_DIR)/%: $(EX_DIR)/%.c $(LIB_OBJS)
	@mkdir -p $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) $< $(LIB_OBJS) -o $@ $(LDFLAGS)

test: $(TST_BINS)
	@echo === Running Tests ===
	@fail=0; for t in $(TST_BINS); do echo --- $$t ---; ./$$t || fail=1; done; if [ $$fail -eq 0 ]; then echo === All Tests Passed ===; else echo === Some Tests Failed ===; exit 1; fi

examples: $(EX_BINS)

lines:
	@echo include/ lines: $$(cat $(INC_DIR)/*.h | wc -l)
	@echo src/ lines:     $$(cat $(SRC_DIR)/*.c $(SRC_DIR)/*.lean 2>/dev/null | wc -l)
	@echo total:           $$(cat $(INC_DIR)/*.h $(SRC_DIR)/*.c $(SRC_DIR)/*.lean 2>/dev/null | wc -l)

clean:
	rm -rf $(BLD_DIR)
