# Mini-Bode-Plot Makefile
# Frequency Domain Bode Plot Analysis
#
# Builds the Bode plot library, test suite, and example programs.

CC      = gcc
CFLAGS  = -std=c11 -Wall -Wextra -O2 -I./include
LDFLAGS = -lm
AR      = ar
ARFLAGS = rcs

SRC = src/bode_core.c \
      src/bode_asymptotic.c \
      src/bode_analysis.c \
      src/bode_stability.c \
      src/bode_systems.c

OBJ = $(SRC:src/%.c=build/%.o)

TEST_SRC = tests/test_bode.c
TEST_BIN = build/test_bode

EXAMPLES_SRC = examples/example_dc_motor.c \
               examples/example_rlc_circuit.c \
               examples/example_mass_spring.c
EXAMPLES_BIN = $(EXAMPLES_SRC:examples/%.c=build/%)

LIB = build/libbode_plot.a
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

build/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o $@ $(LDFLAGS)

build/example_dc_motor: $(OBJ) examples/example_dc_motor.c
	$(CC) $(CFLAGS) examples/example_dc_motor.c $(OBJ) -o $@ $(LDFLAGS)

build/example_rlc_circuit: $(OBJ) examples/example_rlc_circuit.c
	$(CC) $(CFLAGS) examples/example_rlc_circuit.c $(OBJ) -o $@ $(LDFLAGS)

build/example_mass_spring: $(OBJ) examples/example_mass_spring.c
	$(CC) $(CFLAGS) examples/example_mass_spring.c $(OBJ) -o $@ $(LDFLAGS)

run-example-dc_motor: build/example_dc_motor
	@./build/example_dc_motor

run-example-rlc_circuit: build/example_rlc_circuit
	@./build/example_rlc_circuit

run-example-mass_spring: build/example_mass_spring
	@./build/example_mass_spring

run-all-examples: examples
	@echo "=== Example: DC Motor ==="
	@./build/example_dc_motor
	@echo ""
	@echo "=== Example: RLC Circuit ==="
	@./build/example_rlc_circuit
	@echo ""
	@echo "=== Example: Mass-Spring-Damper ==="
	@./build/example_mass_spring

count:
	@echo "Line counts (include/ + src/ only, excluding .lean):"
	@echo -n "  include/*.h: "; cat include/*.h 2>/dev/null | wc -l
	@echo -n "  src/*.c:     "; cat src/*.c 2>/dev/null | wc -l
	@echo -n "  TOTAL:       "; cat include/*.h src/*.c 2>/dev/null | wc -l

clean:
	rm -rf build
