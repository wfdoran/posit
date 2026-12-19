CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -pedantic
AR      ?= ar

LIB      = libposit.a
OBJS     = posit.o
TEST_BIN = test/test_posit
TEST32_BIN = test/test_posit32
TEST8_BIN = test/test_posit8

.PHONY: all test test8 test16 test32 test-exhaustive check-elementary \
        gen-elementary check-elementary32 gen-elementary32 gen-elementary8 \
        clean

all: $(LIB)

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

posit.o: posit.c posit.h posit16_elementary.inc posit8_elementary.inc
	$(CC) $(CFLAGS) -c -o $@ posit.c

$(TEST_BIN): test/test_posit.c test/elementary_expected.inc \
            test/elementary_pairs.inc $(LIB) posit.h
	$(CC) $(CFLAGS) -I. -o $@ test/test_posit.c $(LIB) -lm

$(TEST32_BIN): test/test_posit32.c test/elementary32_expected.inc \
              test/elementary32_inputs.inc $(LIB) posit.h
	$(CC) $(CFLAGS) -I. -o $@ test/test_posit32.c $(LIB) -lm

$(TEST8_BIN): test/test_posit8.c test/elementary8_expected.inc $(LIB) posit.h
	$(CC) $(CFLAGS) -I. -o $@ test/test_posit8.c $(LIB) -lm

test: test8 test16 test32

test8: $(TEST8_BIN)
	./$(TEST8_BIN)

test16: $(TEST_BIN)
	./$(TEST_BIN)

test32: $(TEST32_BIN)
	./$(TEST32_BIN)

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

# The same for posit32: compares the results of every Section 5.5-5.8
# function on the posit32 test inputs with MPFR.
check-elementary32: $(TEST32_BIN)
	python3 tools/gen_elementary32.py --check ./$(TEST32_BIN)

# Regenerates test/elementary32_inputs.inc and
# test/elementary32_expected.inc.  Scans every posit32 for hard inputs
# with tools/scan_hard32.c first (long; add --no-scan to skip the scan).
gen-elementary32:
	python3 tools/gen_elementary32.py --generate

# Regenerates posit8_elementary.inc and test/elementary8_expected.inc from
# MPFR results for every posit8 input (needs Python 3 and gmpy2; seconds).
gen-elementary8:
	python3 tools/gen_elementary8.py

clean:
	rm -f $(OBJS) $(LIB) $(TEST_BIN) $(TEST32_BIN) $(TEST8_BIN)
