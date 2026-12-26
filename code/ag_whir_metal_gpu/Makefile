CC        := clang
CPU_SRC   := ../ag_whir_cpu/src
BUILD_DIR := build
CFLAGS    := -O3 -mcpu=native -Wall -Wextra -Werror -Isrc -I$(CPU_SRC)
OBJCFLAGS := $(CFLAGS) -fobjc-arc
LDFLAGS   := -framework Foundation -framework Metal -lpthread -lm

CPU_C_SRCS := $(CPU_SRC)/blake3.c \
              $(CPU_SRC)/merkle.c \
              $(CPU_SRC)/fields.c \
              $(CPU_SRC)/fft.c \
              $(CPU_SRC)/whir_binary.c

GPU_C_SRCS := src/threadpool.c \
              src/whir_gpu.c \
              src/bench_main.c

M_SRCS     := src/metal_engine.m \
              src/stage1a_micro.m

CPU_OBJS   := $(patsubst $(CPU_SRC)/%.c,$(BUILD_DIR)/cpu_%.o,$(CPU_C_SRCS))
GPU_OBJS   := $(patsubst src/%.c,$(BUILD_DIR)/%.o,$(GPU_C_SRCS))
M_OBJS     := $(patsubst src/%.m,$(BUILD_DIR)/%.o,$(M_SRCS))
ALL_OBJS   := $(CPU_OBJS) $(GPU_OBJS) $(M_OBJS)
TARGET     := ag_whir_metal_bench

.PHONY: all clean test bench

all: $(TARGET)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/cpu_%.o: $(CPU_SRC)/%.c | $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/%.o: src/%.c | $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/%.o: src/%.m | $(BUILD_DIR)
	$(CC) $(OBJCFLAGS) -c $< -o $@

$(TARGET): $(ALL_OBJS)
	$(CC) $(ALL_OBJS) $(LDFLAGS) -o $@

test: $(TARGET)
	./$(TARGET) --parity

bench: $(TARGET)
	./scripts/run_metal_benchmarks.sh

clean:
	rm -rf $(BUILD_DIR) $(TARGET) benchmark_output_raw.txt
