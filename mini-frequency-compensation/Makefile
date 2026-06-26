# Makefile for mini-frequency-compensation
# Frequency Domain Compensator Design (Lead, Lag, Lead-Lag, PID)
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

SRCS = $(SRCDIR)/comp_transfer_func.c \
       $(SRCDIR)/comp_utils.c \
       $(SRCDIR)/lead_design.c \
       $(SRCDIR)/lag_design.c \
       $(SRCDIR)/lead_lag_design.c \
       $(SRCDIR)/pid_freq_tuning.c \
       $(SRCDIR)/compensator_bode.c \
       $(SRCDIR)/compensator_optimization.c

OBJS = $(patsubst $(SRCDIR)/%.c,$(OBJDIR)/%.o,$(SRCS))

TEST_SRC = $(TESTDIR)/test_freq_compensation.c
TEST_BIN = $(OBJDIR)/test_freq_compensation

EXAMPLES = $(OBJDIR)/example_dc_motor_compensation \
           $(OBJDIR)/example_servo_lead_lag \
           $(OBJDIR)/example_pid_freq_comparison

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
	@echo "Running frequency compensation tests..."
	./$(TEST_BIN)
	@echo "All tests completed."

$(OBJDIR)/example_dc_motor_compensation: $(OBJS) $(EXAMDIR)/example_dc_motor_compensation.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_dc_motor_compensation.c $(OBJS) -o $@ $(LDFLAGS)

$(OBJDIR)/example_servo_lead_lag: $(OBJS) $(EXAMDIR)/example_servo_lead_lag.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_servo_lead_lag.c $(OBJS) -o $@ $(LDFLAGS)

$(OBJDIR)/example_pid_freq_comparison: $(OBJS) $(EXAMDIR)/example_pid_freq_comparison.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_pid_freq_comparison.c $(OBJS) -o $@ $(LDFLAGS)

examples: $(EXAMPLES)
	@echo "=== Running DC Motor Compensation Example ==="
	./$(OBJDIR)/example_dc_motor_compensation
	@echo ""
	@echo "=== Running Servo Lead-Lag Example ==="
	./$(OBJDIR)/example_servo_lead_lag
	@echo ""
	@echo "=== Running PID Frequency Comparison Example ==="
	./$(OBJDIR)/example_pid_freq_comparison
	@echo "All examples completed."

clean:
	rm -rf $(OBJDIR)
