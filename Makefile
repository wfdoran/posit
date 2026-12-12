CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -pedantic
AR      ?= ar

LIB      = libposit.a
OBJS     = posit.o
TEST_BIN = test/test_posit

.PHONY: all test test-exhaustive clean

all: $(LIB)

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

posit.o: posit.c posit.h
	$(CC) $(CFLAGS) -c -o $@ posit.c

$(TEST_BIN): test/test_posit.c $(LIB) posit.h
	$(CC) $(CFLAGS) -I. -o $@ test/test_posit.c $(LIB) -lm

test: $(TEST_BIN)
	./$(TEST_BIN)

# Checks all 2^32 operand pairs for each arithmetic operation and for the
# comparisons, and all 2^32 floats.  Takes a long time (tens of minutes).
test-exhaustive: $(TEST_BIN)
	./$(TEST_BIN) 0 --exhaustive

clean:
	rm -f $(OBJS) $(LIB) $(TEST_BIN)
