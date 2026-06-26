# Mini-Nichols-Chart Makefile
# Frequency Domain Nichols Chart Analysis

CC      = gcc
CFLAGS  = -std=c11 -Wall -Wextra -O2 -I./include
LDFLAGS = -lm
AR      = ar
ARFLAGS = rcs

SRC = src/nichols_chart.c \
      src/nichols_m_circles.c \
      src/nichols_n_circles.c \
      src/nichols_freq_analysis.c \
      src/nichols_performance.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_nichols.c
TEST_BIN = build/test_nichols

EXAMPLES_SRC = examples/example_dc_motor.c \
               examples/example_servo.c \
               examples/example_process_control.c
EXAMPLES_BIN = $(EXAMPLES_SRC:examples/%.c=build/%)

LIB = build/libnichols_chart.a
BUILD_DIR = build

.PHONY: all clean test examples lib count

all: lib examples

lib: $(BUILD_DIR) $(LIB)

examples: $(BUILD_DIR) $(EXAMPLES_BIN)

test: $(BUILD_DIR) $(TEST_BIN)
	@echo "Running tests..."
	@./$(TEST_BIN)
	@echo "All tests completed."

$(BUILD_DIR):
	@mkdir -p $(BUILD_DIR)

$(LIB): $(OBJ)
	$(AR) $(ARFLAGS) $@ $^

src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o $@ $(LDFLAGS)

build/example_dc_motor: $(OBJ) examples/example_dc_motor.c
	$(CC) $(CFLAGS) examples/example_dc_motor.c $(OBJ) -o $@ $(LDFLAGS)

build/example_servo: $(OBJ) examples/example_servo.c
	$(CC) $(CFLAGS) examples/example_servo.c $(OBJ) -o $@ $(LDFLAGS)

build/example_process_control: $(OBJ) examples/example_process_control.c
	$(CC) $(CFLAGS) examples/example_process_control.c $(OBJ) -o $@ $(LDFLAGS)

run-example-dc_motor: build/example_dc_motor
	@./build/example_dc_motor

run-example-servo: build/example_servo
	@./build/example_servo

run-example-process_control: build/example_process_control
	@./build/example_process_control

run-all-examples: examples
	@echo "=== Example: DC Motor ==="
	@./build/example_dc_motor
	@echo ""
	@echo "=== Example: Servo ==="
	@./build/example_servo
	@echo ""
	@echo "=== Example: Process Control ==="
	@./build/example_process_control

count:
	@echo "Line counts (include/ + src/ only, excluding .lean):"
	@echo -n "  include/*.h: "; cat include/*.h 2>/dev/null | wc -l
	@echo -n "  src/*.c:     "; cat src/*.c 2>/dev/null | wc -l
	@echo -n "  TOTAL:       "; cat include/*.h src/*.c 2>/dev/null | wc -l

clean:
	rm -rf build
	rm -f src/*.o
	rm -f tests/*.o
