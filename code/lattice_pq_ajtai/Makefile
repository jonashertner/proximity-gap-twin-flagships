CC      := cc
CFLAGS  := -O3 -mcpu=native -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS := -lm -pthread
TARGET  := ajtai_bench

all: $(TARGET)

$(TARGET): ajtai_bench.c
	$(CC) $(CFLAGS) ajtai_bench.c $(LDFLAGS) -o $(TARGET)

test: $(TARGET)
	./$(TARGET) --self-test
	python3 -B cross_check_python.py ./$(TARGET)
	./$(TARGET) --case n20_4b 4

optimizer:
	python3 -B lattice_pcs_optimizer.py

clean:
	rm -f $(TARGET) lattice_security_audit.json

.PHONY: all test optimizer clean
