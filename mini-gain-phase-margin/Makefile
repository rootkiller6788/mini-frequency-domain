# Makefile for mini-gain-phase-margin
# Gain and Phase Margin Analysis in Frequency Domain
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

SRCS = $(SRCDIR)/gain_phase_margin.c \
       $(SRCDIR)/frequency_response.c \
       $(SRCDIR)/nyquist_margin.c \
       $(SRCDIR)/robust_margins.c \
       $(SRCDIR)/margin_optimization.c \
       $(SRCDIR)/bode_stability.c

OBJS = $(patsubst $(SRCDIR)/%.c,$(OBJDIR)/%.o,$(SRCS))

TEST_SRC = $(TESTDIR)/test_gain_phase_margin.c
TEST_BIN = $(OBJDIR)/test_gain_phase_margin

EXAMPLES = $(OBJDIR)/example_dc_motor_margins \
           $(OBJDIR)/example_servo_margins \
           $(OBJDIR)/example_robust_margins

.PHONY: all clean test examples

all: $(OBJS)
	@echo "All objects compiled successfully."
	@echo "Run 'make test' to run tests."
	@echo "Run 'make examples' to build and run examples."

$(OBJDIR)/%.o: $(SRCDIR)/%.c include/*.h
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(OBJS) $(TEST_SRC)
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJS) -o $@ $(LDFLAGS)

test: $(TEST_BIN)
	@echo "Running gain-phase margin tests..."
	./$(TEST_BIN)
	@echo "All tests passed."

$(OBJDIR)/example_dc_motor_margins: $(OBJS) $(EXAMDIR)/example_dc_motor_margins.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_dc_motor_margins.c $(OBJS) -o $@ $(LDFLAGS)

$(OBJDIR)/example_servo_margins: $(OBJS) $(EXAMDIR)/example_servo_margins.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_servo_margins.c $(OBJS) -o $@ $(LDFLAGS)

$(OBJDIR)/example_robust_margins: $(OBJS) $(EXAMDIR)/example_robust_margins.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_robust_margins.c $(OBJS) -o $@ $(LDFLAGS)

examples: $(EXAMPLES)
	@echo "Running DC motor margin example..."
	./$(OBJDIR)/example_dc_motor_margins
	@echo ""
	@echo "Running servo margin example..."
	./$(OBJDIR)/example_servo_margins
	@echo ""
	@echo "Running robust margin example..."
	./$(OBJDIR)/example_robust_margins
	@echo ""
	@echo "All examples completed."

clean:
	rm -rf $(OBJDIR)
