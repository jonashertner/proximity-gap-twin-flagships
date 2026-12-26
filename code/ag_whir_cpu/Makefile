CC      := cc
CFLAGS  := -O3 -mcpu=native -std=c11 -Wall -Wextra -Wpedantic -pthread -Isrc
LDFLAGS := -pthread

SRCS    := src/blake3.c src/merkle.c src/fields.c src/fft.c src/whir_binary.c src/whir_koalabear.c src/bench_main.c
TARGET  := ag_whir_bench

all: $(TARGET)

$(TARGET): $(SRCS) src/ag_constants.h src/blake3.h src/merkle.h src/fields.h src/fft.h src/whir_binary.h src/whir_koalabear.h
	$(CC) $(CFLAGS) $(SRCS) -o $(TARGET) $(LDFLAGS)

constants:
	python3 scripts/gen_and_verify_constants.py

test: $(TARGET)
	./$(TARGET) --self-test
	python3 -B scripts/cross_check_python.py ./$(TARGET)
	./$(TARGET) --single ag20_r16 4 1

bench: $(TARGET)
	./scripts/run_full_benchmarks.sh

clean:
	rm -f $(TARGET) benchmark_output_raw.txt

.PHONY: all constants test bench clean
