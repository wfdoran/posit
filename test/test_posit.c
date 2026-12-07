/* Unit tests for posit16 add, sub, mul and div.

   Each result is checked against a reference that is independent of
   posit.c: operands are decoded to double with a direct reading of the
   standard's Section 3.3 formula, the operation is done in double, and the
   result is rounded with the Section 4.1 algorithm (find neighbours u < x
   < w, compare x against the (n+1)-bit midpoint posit v).

   Why double is enough: posit16 significands have at most 12 bits and
   scales lie in [-56, 56].
     - mul: the product fits in 24 bits, so it is exact.
     - add/sub: if the scales differ by at most ~40 the sum is exact.  If
       they differ by more, the sum is within 2^-40 (relative) of the
       larger operand, a posit, while every midpoint v is at least ~2^-14
       away from any posit.  Double rounding cannot move x onto or across v.
     - div: if a/b != v then |a - v*b| is a nonzero multiple of a granule
       about 2^-27 of a, so a/b is far more than one double ulp from v.
   Because rounding to double is monotonic and v is exactly a double, the
   comparison of x against v is always decided correctly.

   Usage: test_posit [random-pairs-per-op] [--exhaustive]  */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "posit.h"

static long failures = 0;
static long checks = 0;

/* ---------- Reference implementation (doubles) ---------- */

/* Value of an n-bit posit (n <= 32), read straight from Section 3.3:
   p = ((1 - 3s) + f) * 2^((1 - 2s) * (4r + e + s)).  Returns NAN for NaR. */
static double ref_value(uint32_t bits, int n)
{
  uint32_t mask = (n == 32) ? UINT32_MAX : ((UINT32_C(1) << n) - 1);
  int s, i, k, r, e, m;
  int bit[32] = { 0 };
  double f;

  bits &= mask;
  if ((bits & ~(UINT32_C(1) << (n - 1))) == 0)
    return (bits == 0) ? 0.0 : NAN;

  /* bit[0] is the bit after S; bits past the LSB read as 0.  */
  s = (int)((bits >> (n - 1)) & 1);
  for (i = 0; i < n - 1; i++)
    bit[i] = (int)((bits >> (n - 2 - i)) & 1);

  k = 0;
  while (k < n - 1 && bit[k] == bit[0])
    k++;
  r = bit[0] ? k - 1 : -k;
  i = k + 1; /* skip the terminator, if present */

  e = 0;
  for (int j = 0; j < 2; j++, i++)
    e = 2 * e + (i < n - 1 ? bit[i] : 0);

  f = 0.0;
  m = 0;
  for (; i < n - 1; i++) {
    m++;
    f += bit[i] * ldexp(1.0, -m);
  }
  return ((1 - 3 * s) + f) * ldexp(1.0, (1 - 2 * s) * (4 * r + e + s));
}

static double pos_val[0x8000]; /* values of 0x0000 .. 0x7FFF */

static void ref_init(void)
{
  for (uint32_t i = 0; i < 0x8000; i++)
    pos_val[i] = ref_value(i, 16);
}

/* Round a real x to posit16 per Section 4.1.  */
static uint16_t ref_round(double x)
{
  uint16_t u;
  double v;
  int neg;
  uint32_t lo, hi;

  if (isnan(x))
    return POSIT16_NAR_BITS;
  if (x == 0.0)
    return POSIT16_ZERO_BITS;
  neg = x < 0;
  x = fabs(x);

  if (x >= pos_val[0x7FFF]) {
    u = POSIT16_MAXPOS_BITS;
  } else if (x <= pos_val[0x0001]) {
    u = POSIT16_MINPOS_BITS;
  } else {
    /* Largest u with pos_val[u] <= x.  */
    lo = 1;
    hi = 0x7FFF;
    while (hi - lo > 1) {
      uint32_t mid = (lo + hi) / 2;
      if (pos_val[mid] <= x)
        lo = mid;
      else
        hi = mid;
    }
    u = (uint16_t)lo;
    if (pos_val[u] != x) {
      v = ref_value(((uint32_t)u << 1) | 1, 17);
      if (x > v || (x == v && (u & 1)))
        u++;
    }
  }
  return neg ? (uint16_t)(0u - u) : u;
}

enum op { OP_ADD, OP_SUB, OP_MUL, OP_DIV };
static const char *op_name[] = { "padd16", "psub16", "pmul16", "pdiv16" };

static uint16_t ref_op(enum op op, uint16_t a, uint16_t b)
{
  double da, db, x = 0.0;

  if (a == POSIT16_NAR_BITS || b == POSIT16_NAR_BITS)
    return POSIT16_NAR_BITS;
  da = (a & 0x8000) ? -pos_val[(uint16_t)(0u - a)] : pos_val[a];
  db = (b & 0x8000) ? -pos_val[(uint16_t)(0u - b)] : pos_val[b];
  switch (op) {
  case OP_ADD: x = da + db; break;
  case OP_SUB: x = da - db; break;
  case OP_MUL: x = da * db; break;
  case OP_DIV:
    if (db == 0.0)
      return POSIT16_NAR_BITS;
    x = da / db;
    break;
  }
  return ref_round(x);
}

static uint16_t run_op(enum op op, uint16_t a, uint16_t b)
{
  posit16_t pa = { .v = a }, pb = { .v = b }, c = { .v = 0 };
  switch (op) {
  case OP_ADD: c = padd16(pa, pb); break;
  case OP_SUB: c = psub16(pa, pb); break;
  case OP_MUL: c = pmul16(pa, pb); break;
  case OP_DIV: c = pdiv16(pa, pb); break;
  }
  return c.v;
}

/* ---------- Checking helpers ---------- */

#define MAX_REPORTED 20

static void fail(const char *what, uint16_t a, uint16_t b, uint16_t got,
                 uint16_t want)
{
  failures++;
  if (failures <= MAX_REPORTED)
    printf("  FAIL %s(0x%04X, 0x%04X) = 0x%04X, expected 0x%04X\n", what, a,
           b, got, want);
}

static void check_against_ref(enum op op, uint16_t a, uint16_t b)
{
  uint16_t got = run_op(op, a, b), want = ref_op(op, a, b);
  checks++;
  if (got != want)
    fail(op_name[op], a, b, got, want);
}

static void expect(enum op op, uint16_t a, uint16_t b, uint16_t want)
{
  uint16_t got = run_op(op, a, b);
  checks++;
  if (got != want)
    fail(op_name[op], a, b, got, want);
}

/* splitmix64: small, deterministic, good enough for test inputs.  */
static uint64_t rng_state = UINT64_C(0x5EED5EED12345678);
static uint64_t rng_next(void)
{
  uint64_t z = (rng_state += UINT64_C(0x9E3779B97F4A7C15));
  z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
  return z ^ (z >> 31);
}

static void section(const char *name)
{
  printf("%s\n", name);
}

/* ---------- Tests ---------- */

/* The reference decoder itself, against values from the standard.  */
static void test_reference(void)
{
  struct { uint32_t bits; int n; double want; } cases[] = {
    { 0x0000, 16, 0.0 },
    { 0x4000, 16, 1.0 },
    { 0xC000, 16, -1.0 },
    { 0x4800, 16, 2.0 },
    { 0x5000, 16, 4.0 },
    { 0x6000, 16, 16.0 },
    { 0x3000, 16, 0.25 },
    { 0x7FFF, 16, 0x1p56 },      /* maxPos = 2^(4n-8) */
    { 0x0001, 16, 0x1p-56 },     /* minPos = 2^(-4n+8) */
    { 0x8001, 16, -0x1p56 },
    { 0xFFFF, 16, -0x1p-56 },
    { 0x4400, 16, 1.5 },
    { 0x0003, 17, 0x1p-54 },     /* midpoint between minPos and next */
  };
  section("reference decoder");
  for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
    double got = ref_value(cases[i].bits, cases[i].n);
    checks++;
    if (got != cases[i].want) {
      failures++;
      printf("  FAIL ref_value(0x%04X, %d) = %a, expected %a\n",
             (unsigned)cases[i].bits, cases[i].n, got, cases[i].want);
    }
  }
  checks++;
  if (!isnan(ref_value(0x8000, 16))) {
    failures++;
    printf("  FAIL ref_value(NaR) is not NaN\n");
  }
  /* Posit order must equal 2's complement integer order.  */
  for (uint32_t i = 1; i < 0x8000; i++) {
    checks++;
    if (!(pos_val[i] > pos_val[i - 1])) {
      failures++;
      printf("  FAIL reference values not increasing at 0x%04X\n",
             (unsigned)i);
      break;
    }
  }
}

static void test_known_values(void)
{
  const uint16_t NAR = POSIT16_NAR_BITS, ZERO = POSIT16_ZERO_BITS,
                 ONE = POSIT16_ONE_BITS, MAXP = POSIT16_MAXPOS_BITS,
                 MINP = POSIT16_MINPOS_BITS, M_ONE = 0xC000, TWO = 0x4800,
                 THREE = 0x4C00, FOUR = 0x5000, HALF = 0x3800;

  section("known values");
  expect(OP_ADD, ONE, ONE, TWO);
  expect(OP_ADD, ONE, TWO, THREE);
  expect(OP_ADD, ONE, M_ONE, ZERO);
  expect(OP_ADD, ZERO, ZERO, ZERO);
  expect(OP_ADD, ZERO, THREE, THREE);
  expect(OP_ADD, MAXP, MAXP, MAXP);     /* saturates, never NaR */
  expect(OP_ADD, MINP, 0xFFFF, ZERO);   /* minPos + -minPos */
  expect(OP_ADD, MAXP, MINP, MAXP);
  expect(OP_ADD, NAR, ONE, NAR);
  expect(OP_ADD, ONE, NAR, NAR);
  expect(OP_ADD, NAR, NAR, NAR);

  expect(OP_SUB, THREE, ONE, TWO);
  expect(OP_SUB, ONE, ONE, ZERO);
  expect(OP_SUB, ZERO, ONE, M_ONE);
  expect(OP_SUB, ONE, ZERO, ONE);
  expect(OP_SUB, NAR, ZERO, NAR);
  expect(OP_SUB, ZERO, NAR, NAR);

  expect(OP_MUL, TWO, TWO, FOUR);
  expect(OP_MUL, M_ONE, M_ONE, ONE);
  expect(OP_MUL, TWO, HALF, ONE);
  expect(OP_MUL, ZERO, MAXP, ZERO);
  expect(OP_MUL, MAXP, MAXP, MAXP);     /* never overflows */
  expect(OP_MUL, MINP, MINP, MINP);     /* never underflows to 0 */
  expect(OP_MUL, 0xFFFF, MINP, 0xFFFF); /* -minPos */
  expect(OP_MUL, NAR, ZERO, NAR);
  expect(OP_MUL, ZERO, NAR, NAR);

  expect(OP_DIV, ONE, TWO, HALF);
  expect(OP_DIV, FOUR, TWO, TWO);
  expect(OP_DIV, ONE, M_ONE, M_ONE);
  expect(OP_DIV, ZERO, ONE, ZERO);
  expect(OP_DIV, ONE, ZERO, NAR);
  expect(OP_DIV, ZERO, ZERO, NAR);
  expect(OP_DIV, NAR, ONE, NAR);
  expect(OP_DIV, ONE, NAR, NAR);
  expect(OP_DIV, MINP, MAXP, MINP);
  expect(OP_DIV, MAXP, MINP, MAXP);
  expect(OP_DIV, ONE, MAXP, MINP);      /* exact: 2^-56 */
}

/* All pairs from a list of values near the edges of the format.  */
static void test_special_pairs(void)
{
  static const uint16_t base[] = {
    0x0000, 0x0001, 0x0002, 0x0003, 0x0004, 0x0007, 0x0008, 0x0010,
    0x00FF, 0x0100, 0x0FFF, 0x1000, 0x3FFF, 0x4000, 0x4001, 0x4400,
    0x47FF, 0x4800, 0x7000, 0x7EFF, 0x7F00, 0x7FFC, 0x7FFD, 0x7FFE,
    0x7FFF, 0x2AAA, 0x5555, 0x3C00, 0x0555, 0x7AAA,
  };
  enum { NB = sizeof base / sizeof base[0] };
  uint16_t vals[2 * NB + 1];
  int nv = 0;

  section("special pairs");
  for (int i = 0; i < NB; i++) {
    vals[nv++] = base[i];
    if (base[i] != 0)
      vals[nv++] = (uint16_t)(0u - base[i]);
  }
  vals[nv++] = POSIT16_NAR_BITS;

  for (int op = OP_ADD; op <= OP_DIV; op++)
    for (int i = 0; i < nv; i++)
      for (int j = 0; j < nv; j++)
        check_against_ref((enum op)op, vals[i], vals[j]);
}

/* Algebraic identities that must hold exactly.  */
static void test_identities(void)
{
  section("identities (all posits)");
  for (uint32_t i = 0; i < 0x10000; i++) {
    uint16_t a = (uint16_t)i, neg = (uint16_t)(0u - a);
    uint16_t want_self_div =
        (a == POSIT16_ZERO_BITS || a == POSIT16_NAR_BITS) ? POSIT16_NAR_BITS
                                                          : POSIT16_ONE_BITS;
    uint16_t want_zero =
        (a == POSIT16_NAR_BITS) ? POSIT16_NAR_BITS : POSIT16_ZERO_BITS;

    expect(OP_ADD, a, POSIT16_ZERO_BITS, a);
    expect(OP_ADD, a, neg, want_zero);
    expect(OP_SUB, a, a, want_zero);
    expect(OP_MUL, a, POSIT16_ONE_BITS, a);
    expect(OP_MUL, a, 0xC000, neg);
    expect(OP_DIV, a, POSIT16_ONE_BITS, a);
    expect(OP_DIV, a, a, want_self_div);
  }
}

/* One operand fixed at interesting values, the other exhaustive.  */
static void test_one_exhaustive(void)
{
  static const uint16_t fixed[] = { 0x4000, 0x0001, 0x7FFF, 0x4001,
                                    0x3FFF, 0x5555, 0xB000, 0x0100 };
  section("one operand exhaustive");
  for (int op = OP_ADD; op <= OP_DIV; op++)
    for (size_t f = 0; f < sizeof fixed / sizeof fixed[0]; f++)
      for (uint32_t i = 0; i < 0x10000; i++) {
        check_against_ref((enum op)op, fixed[f], (uint16_t)i);
        check_against_ref((enum op)op, (uint16_t)i, fixed[f]);
      }
}

static void test_random(long n)
{
  printf("random pairs (%ld per op)\n", n);
  for (int op = OP_ADD; op <= OP_DIV; op++)
    for (long i = 0; i < n; i++) {
      uint64_t r = rng_next();
      check_against_ref((enum op)op, (uint16_t)r, (uint16_t)(r >> 16));
    }
}

static void test_all_pairs(void)
{
  for (int op = OP_ADD; op <= OP_DIV; op++) {
    long before = failures;
    printf("all 2^32 pairs: %s ...", op_name[op]);
    fflush(stdout);
    for (uint32_t a = 0; a < 0x10000; a++)
      for (uint32_t b = 0; b < 0x10000; b++)
        check_against_ref((enum op)op, (uint16_t)a, (uint16_t)b);
    printf(" %s\n", failures == before ? "ok" : "FAILED");
  }
}

int main(int argc, char **argv)
{
  long nrandom = 1000000;
  int exhaustive = 0;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--exhaustive") == 0)
      exhaustive = 1;
    else
      nrandom = strtol(argv[i], NULL, 10);
  }

  ref_init();
  test_reference();
  test_known_values();
  test_special_pairs();
  test_identities();
  test_one_exhaustive();
  test_random(nrandom);
  if (exhaustive)
    test_all_pairs();

  if (failures) {
    printf("FAILED: %ld of %ld checks\n", failures, checks);
    return EXIT_FAILURE;
  }
  printf("PASSED: %ld checks\n", checks);
  return EXIT_SUCCESS;
}
