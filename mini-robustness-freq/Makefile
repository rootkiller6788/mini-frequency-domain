# Mini-Robustness-Freq Makefile
# Frequency Domain Robustness Analysis
#
# Targets:
#   make          — build library + all examples
#   make test     — build and run tests
#   make clean    — remove all build artifacts
#   make all      — build everything (lib, tests, examples)

CC      = gcc
CFLAGS  = -std=c11 -Wall -Wextra -O2 -I./include
LDFLAGS = -lm
AR      = ar
ARFLAGS = rcs

# Source files
SRC = src/robustness_freq.c \
      src/sensitivity_functions.c \
      src/uncertainty_models.c \
      src/small_gain.c \
      src/loop_shaping.c

# Object files
OBJ = $(SRC:.c=.o)

# Test files
TEST_SRC = tests/test_robustness_freq.c
TEST_BIN = build/test_robustness_freq

# Example files
EXAMPLES_SRC = examples/example_margins.c \
               examples/example_sensitivity.c \
               examples/example_uncertainty.c
EXAMPLES_BIN = $(EXAMPLES_SRC:examples/%.c=build/%)

# Library
LIB = build/librobustness_freq.a

# Build directories
BUILD_DIR = build

.PHONY: all clean test examples lib

all: lib examples

lib: $(BUILD_DIR) $(LIB)

examples: $(BUILD_DIR) $(EXAMPLES_BIN)

test: $(BUILD_DIR) $(TEST_BIN)
	@echo "Running tests..."
	@./$(TEST_BIN)
	@echo "All tests completed."

$(BUILD_DIR):
	@mkdir -p $(BUILD_DIR)

# Static library
$(LIB): $(OBJ)
	$(AR) $(ARFLAGS) $@ $^

# Compile source files
src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

# Link test
$(TEST_BIN): $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o $@ $(LDFLAGS)

# Link examples
build/example_margins: $(OBJ) examples/example_margins.c
	$(CC) $(CFLAGS) examples/example_margins.c $(OBJ) -o $@ $(LDFLAGS)

build/example_sensitivity: $(OBJ) examples/example_sensitivity.c
	$(CC) $(CFLAGS) examples/example_sensitivity.c $(OBJ) -o $@ $(LDFLAGS)

build/example_uncertainty: $(OBJ) examples/example_uncertainty.c
	$(CC) $(CFLAGS) examples/example_uncertainty.c $(OBJ) -o $@ $(LDFLAGS)

# Run individual examples
run-example-margins: build/example_margins
	@./build/example_margins

run-example-sensitivity: build/example_sensitivity
	@./build/example_sensitivity

run-example-uncertainty: build/example_uncertainty
	@./build/example_uncertainty

run-all-examples: examples
	@echo "=== Example: Margins ==="
	@./build/example_margins
	@echo ""
	@echo "=== Example: Sensitivity ==="
	@./build/example_sensitivity
	@echo ""
	@echo "=== Example: Uncertainty ==="
	@./build/example_uncertainty

# Count lines in include/ + src/
count:
	@echo "Line counts (include/ + src/ only):"
	@echo -n "  include/*.h: "; cat include/*.h 2>/dev/null | wc -l
	@echo -n "  src/*.c:     "; cat src/*.c 2>/dev/null | wc -l
	@echo -n "  TOTAL:       "; cat include/*.h src/*.c 2>/dev/null | wc -l

clean:
	rm -rf build
	rm -f src/*.o
	rm -f tests/*.o
