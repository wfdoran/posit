CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -pedantic
AR      ?= ar

LIB      = libposit.a
OBJS     = posit.o
TEST_BIN = test/test_posit

.PHONY: all test test-exhaustive check-elementary gen-elementary clean

all: $(LIB)

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

posit.o: posit.c posit.h posit16_elementary.inc
	$(CC) $(CFLAGS) -c -o $@ posit.c

$(TEST_BIN): test/test_posit.c test/elementary_expected.inc \
            test/elementary_pairs.inc $(LIB) posit.h
	$(CC) $(CFLAGS) -I. -o $@ test/test_posit.c $(LIB) -lm

test: $(TEST_BIN)
	./$(TEST_BIN)

# Checks all 2^32 operand pairs for each arithmetic operation, for the
# comparisons and for single quire operations, all 2^32 floats and all
# 32-bit integers.  Takes a long time (about an hour).
test-exhaustive: $(TEST_BIN)
	./$(TEST_BIN) 0 --exhaustive

# Compares every result of every Section 5.5-5.8 function on the test
# inputs with MPFR and lists the inputs that differ.  Needs Python 3 and gmpy2.
check-elementary: $(TEST_BIN)
	python3 tools/gen_elementary.py --check ./$(TEST_BIN)

# Regenerates posit16_elementary.inc, test/elementary_pairs.inc and
# test/elementary_expected.inc.  Needs Python 3, gmpy2 and a C compiler;
# takes a few minutes.  Only needed if the reference computation in
# tools/gen_elementary.py changes.
gen-elementary:
	python3 tools/gen_elementary.py --generate

clean:
	rm -f $(OBJS) $(LIB) $(TEST_BIN)
