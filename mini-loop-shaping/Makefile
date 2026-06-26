# Makefile for mini-loop-shaping
# Loop Shaping Design in Frequency Domain
#
# Build:   make
# Test:    make test
# Clean:   make clean
# Examples: make examples

CC      = gcc
CFLAGS  = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm

SRCDIR  = src
OBJDIR  = build
TESTDIR = tests
EXAMDIR = examples

SRCS = $(SRCDIR)/loop_shape_spec.c \
       $(SRCDIR)/loop_transfer.c \
       $(SRCDIR)/transfer_function.c \
       $(SRCDIR)/compensator_design.c \
       $(SRCDIR)/sensitivity_analysis.c \
       $(SRCDIR)/bode_integral.c \
       $(SRCDIR)/loop_shape_design.c \
       $(SRCDIR)/loop_shape_advanced.c \
       $(SRCDIR)/loop_shape_utils.c

OBJS = $(patsubst $(SRCDIR)/%.c,$(OBJDIR)/%.o,$(SRCS))

TEST_SRC = $(TESTDIR)/test_loop_shaping.c
TEST_BIN = $(OBJDIR)/test_loop_shaping

EXAMPLES = $(OBJDIR)/example_dc_motor \
           $(OBJDIR)/example_flexible_beam \
           $(OBJDIR)/example_sensitivity

.PHONY: all clean test examples

all: $(OBJS)
	@echo "All objects compiled successfully."
	@echo "Run 'make test' to run tests."
	@echo "Run 'make examples' to build examples."

$(OBJDIR)/%.o: $(SRCDIR)/%.c include/*.h
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(OBJS) $(TEST_SRC)
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJS) -o $@ $(LDFLAGS)

test: $(TEST_BIN)
	@echo "Running loop shaping tests..."
	./$(TEST_BIN)
	@echo "All tests passed."

$(OBJDIR)/example_dc_motor: $(OBJS) $(EXAMDIR)/example_dc_motor.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_dc_motor.c $(OBJS) -o $@ $(LDFLAGS)

$(OBJDIR)/example_flexible_beam: $(OBJS) $(EXAMDIR)/example_flexible_beam.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_flexible_beam.c $(OBJS) -o $@ $(LDFLAGS)

$(OBJDIR)/example_sensitivity: $(OBJS) $(EXAMDIR)/example_sensitivity.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_sensitivity.c $(OBJS) -o $@ $(LDFLAGS)

examples: $(EXAMPLES)
	@echo "Running examples..."
	./$(OBJDIR)/example_dc_motor
	./$(OBJDIR)/example_flexible_beam
	./$(OBJDIR)/example_sensitivity
	@echo "All examples completed."

clean:
	rm -rf $(OBJDIR)
