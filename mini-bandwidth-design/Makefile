# Makefile for mini-bandwidth-design
# Bandwidth Design in Frequency Domain

CC      = gcc
CFLAGS  = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm

SRCDIR  = src
OBJDIR  = build
TESTDIR = tests
EXAMDIR = examples

SRCS = $(SRCDIR)/bandwidth_spec.c \
       $(SRCDIR)/bandwidth_loop.c \
       $(SRCDIR)/bandwidth_limits.c \
       $(SRCDIR)/bandwidth_allocation.c \
       $(SRCDIR)/bandwidth_optimization.c \
       $(SRCDIR)/bandwidth_design.c

OBJS = $(patsubst $(SRCDIR)/%.c,$(OBJDIR)/%.o,$(SRCS))

TEST_SRC = $(TESTDIR)/test_bandwidth.c
TEST_BIN = $(OBJDIR)/test_bandwidth

EXAMPLES = $(OBJDIR)/example_servo \
           $(OBJDIR)/example_cascade \
           $(OBJDIR)/example_waterbed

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
	@echo "Running bandwidth design tests..."
	./$(TEST_BIN)
	@echo "All tests passed."

$(OBJDIR)/example_servo: $(OBJS) $(EXAMDIR)/example_servo.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_servo.c $(OBJS) -o $@ $(LDFLAGS)

$(OBJDIR)/example_cascade: $(OBJS) $(EXAMDIR)/example_cascade.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_cascade.c $(OBJS) -o $@ $(LDFLAGS)

$(OBJDIR)/example_waterbed: $(OBJS) $(EXAMDIR)/example_waterbed.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $(EXAMDIR)/example_waterbed.c $(OBJS) -o $@ $(LDFLAGS)

examples: $(EXAMPLES)
	@echo "Running examples..."
	./$(OBJDIR)/example_servo
	@echo ""
	./$(OBJDIR)/example_cascade
	@echo ""
	./$(OBJDIR)/example_waterbed
	@echo "All examples completed."

clean:
	rm -rf $(OBJDIR)
