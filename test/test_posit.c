/* Unit tests for posit16: the Section 5.2 basic functions, the Section 5.3
   comparisons, add, sub, mul, div and float/double conversions.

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

   Conversions from float and double need no such argument: the input is
   already an exact real, so the reference rounds it directly.

   The functions of Sections 5.5 to 5.8 are checked against hashes of
   correctly rounded results computed with MPFR by tools/gen_elementary.py:
   on every input for one-argument functions, and on fixed structured and
   pseudo-random input sets for the others.

   The Section 5.11 quire functions are checked against a separate 288-bit
   integer reference (32-bit limbs) whose results are rounded through the
   double reference above, and against add, sub and mul.

   The Section 6.4 integer conversions are checked against rint on the
   exact double value, and against ref_round on the exact integer.

   Usage: test_posit [random-cases] [--exhaustive]
          test_posit --dump NAME  */

#include <fenv.h>
#include <float.h>
#include <limits.h>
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
static const char *op_name[] = { "p16_add", "p16_sub", "p16_mul", "p16_div" };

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
  case OP_ADD: c = p16_add(pa, pb); break;
  case OP_SUB: c = p16_sub(pa, pb); break;
  case OP_MUL: c = p16_mul(pa, pb); break;
  case OP_DIV: c = p16_div(pa, pb); break;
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

/* ---------- Conversions to and from float and double ---------- */

static uint32_t fbits(float f)
{
  uint32_t b;
  memcpy(&b, &f, sizeof b);
  return b;
}

static uint64_t dbits(double d)
{
  uint64_t b;
  memcpy(&b, &d, sizeof b);
  return b;
}

static float ffrom(uint32_t b)
{
  float f;
  memcpy(&f, &b, sizeof f);
  return f;
}

static double dfrom(uint64_t b)
{
  double d;
  memcpy(&d, &b, sizeof d);
  return d;
}

/* Section 6.5: infinities and NaNs give NaR, everything else rounds.  */
static uint16_t ref_from_double(double x)
{
  return isfinite(x) ? ref_round(x) : POSIT16_NAR_BITS;
}

static void check_dtop(double x)
{
  uint16_t got = p16_from_double(x).v, want = ref_from_double(x);
  checks++;
  if (got != want) {
    failures++;
    if (failures <= MAX_REPORTED)
      printf("  FAIL p16_from_double(%a [0x%016llX]) = 0x%04X, "
             "expected 0x%04X\n",
             x, (unsigned long long)dbits(x), got, want);
  }
}

static void check_ftop(float x)
{
  /* float -> double is exact, so the double reference applies.  */
  uint16_t got = p16_from_float(x).v, want = ref_from_double((double)x);
  checks++;
  if (got != want) {
    failures++;
    if (failures <= MAX_REPORTED)
      printf("  FAIL p16_from_float(%a [0x%08lX]) = 0x%04X, expected 0x%04X\n",
             (double)x, (unsigned long)fbits(x), got, want);
  }
}

static void expect_dtop(uint64_t xbits, uint16_t want)
{
  uint16_t got = p16_from_double(dfrom(xbits)).v;
  checks++;
  if (got != want) {
    failures++;
    printf("  FAIL p16_from_double(0x%016llX) = 0x%04X, expected 0x%04X\n",
           (unsigned long long)xbits, got, want);
  }
}

static void expect_ftop(uint32_t xbits, uint16_t want)
{
  uint16_t got = p16_from_float(ffrom(xbits)).v;
  checks++;
  if (got != want) {
    failures++;
    printf("  FAIL p16_from_float(0x%08lX) = 0x%04X, expected 0x%04X\n",
           (unsigned long)xbits, got, want);
  }
}

static void check_true(int ok, const char *what, uint16_t p)
{
  checks++;
  if (!ok) {
    failures++;
    if (failures <= MAX_REPORTED)
      printf("  FAIL %s for posit 0x%04X\n", what, p);
  }
}

/* posit -> float/double for every posit, plus round trips.  */
static void test_to_ieee(void)
{
  section("p16_to_float, p16_to_double (all posits)");
  for (uint32_t i = 0; i < 0x10000; i++) {
    uint16_t p = (uint16_t)i;
    posit16_t a = { .v = p };
    float f = p16_to_float(a);
    double d = p16_to_double(a);

    if (p == POSIT16_NAR_BITS) {
      check_true(fbits(f) == UINT32_C(0x7FC00000), "p16_to_float(NaR) bits",
                 p);
      check_true(dbits(d) == UINT64_C(0x7FF8000000000000),
                 "p16_to_double(NaR) bits", p);
    } else {
      double want = (p & 0x8000) ? -pos_val[(uint16_t)(0u - p)] : pos_val[p];
      check_true((double)f == want, "p16_to_float value", p);
      check_true(d == want, "p16_to_double value", p);
      if (p == POSIT16_ZERO_BITS) {
        check_true(fbits(f) == 0, "p16_to_float(0) is +0.0", p);
        check_true(dbits(d) == 0, "p16_to_double(0) is +0.0", p);
      }
    }
    check_true(p16_from_float(f).v == p,
               "p16_from_float(p16_to_float(p)) == p", p);
    check_true(p16_from_double(d).v == p,
               "p16_from_double(p16_to_double(p)) == p", p);
  }
}

static void test_from_ieee_known(void)
{
  const uint16_t NAR = POSIT16_NAR_BITS, ZERO = POSIT16_ZERO_BITS,
                 MAXP = POSIT16_MAXPOS_BITS, MINP = POSIT16_MINPOS_BITS;

  section("p16_from_float, p16_from_double known values");
  expect_dtop(dbits(1.0), POSIT16_ONE_BITS);
  expect_dtop(dbits(-1.0), 0xC000);
  expect_dtop(UINT64_C(0x0000000000000000), ZERO);     /* +0 */
  expect_dtop(UINT64_C(0x8000000000000000), ZERO);     /* -0 */
  expect_dtop(UINT64_C(0x7FF0000000000000), NAR);      /* +inf */
  expect_dtop(UINT64_C(0xFFF0000000000000), NAR);      /* -inf */
  expect_dtop(UINT64_C(0x7FF8000000000000), NAR);      /* quiet NaN */
  expect_dtop(UINT64_C(0xFFF8000000000000), NAR);      /* -quiet NaN */
  expect_dtop(UINT64_C(0x7FF0000000000001), NAR);      /* signaling NaN */
  expect_dtop(UINT64_C(0x7FFFFFFFFFFFFFFF), NAR);      /* NaN, max payload */
  expect_dtop(dbits(DBL_MAX), MAXP);
  expect_dtop(dbits(-DBL_MAX), 0x8001);                /* -maxPos */
  expect_dtop(dbits(DBL_TRUE_MIN), MINP);              /* subnormal */
  expect_dtop(dbits(-DBL_TRUE_MIN), 0xFFFF);           /* -minPos */
  expect_dtop(dbits(DBL_MIN), MINP);
  expect_dtop(dbits(0x1p56), MAXP);
  expect_dtop(dbits(0x1p-56), MINP);
  expect_dtop(dbits(0x1p-54), 0x0002);    /* tie, 0x0001 is odd: up */
  expect_dtop(dbits(1.0 + 0x1p-12), 0x4000); /* tie, 0x4000 is even: down */
  expect_dtop(dbits(1.0 + 3 * 0x1p-12), 0x4002); /* tie, 0x4001 odd: up */

  expect_ftop(fbits(1.0f), POSIT16_ONE_BITS);
  expect_ftop(UINT32_C(0x00000000), ZERO);             /* +0 */
  expect_ftop(UINT32_C(0x80000000), ZERO);             /* -0 */
  expect_ftop(UINT32_C(0x7F800000), NAR);              /* +inf */
  expect_ftop(UINT32_C(0xFF800000), NAR);              /* -inf */
  expect_ftop(UINT32_C(0x7FC00000), NAR);              /* quiet NaN */
  expect_ftop(UINT32_C(0x7F800001), NAR);              /* signaling NaN */
  expect_ftop(UINT32_C(0xFFFFFFFF), NAR);              /* -NaN */
  expect_ftop(fbits(FLT_MAX), MAXP);
  expect_ftop(fbits(-FLT_MAX), 0x8001);
  expect_ftop(UINT32_C(0x00000001), MINP);             /* smallest subnormal */
  expect_ftop(UINT32_C(0x807FFFFF), 0xFFFF);           /* -largest subnormal */
  expect_ftop(fbits(0x1p-54f), 0x0002);
}

/* Values at and next to every rounding boundary: each posit, and each
   midpoint between neighbours (the (n+1)-bit posit U1).  Midpoints have at
   most 14 significant bits, so they are exact in float as well.  */
static void test_from_ieee_boundaries(void)
{
  section("p16_from_float, p16_from_double at every posit and midpoint");
  for (uint32_t u = 1; u < 0x8000; u++) {
    double pts[2];
    int npts = 0;

    pts[npts++] = pos_val[u];
    if (u < 0x7FFF)
      pts[npts++] = ref_value((u << 1) | 1, 17);

    for (int i = 0; i < npts; i++) {
      for (int sgn = -1; sgn <= 1; sgn += 2) {
        double x = sgn * pts[i];
        float f = (float)x;

        check_dtop(x);
        check_dtop(nextafter(x, 0.0));
        check_dtop(nextafter(x, sgn * INFINITY));
        check_ftop(f);
        check_ftop(nextafterf(f, 0.0f));
        check_ftop(nextafterf(f, sgn * INFINITY));
      }
    }
  }
}

static void test_from_ieee_random(long n)
{
  printf("p16_from_float, p16_from_double random (%ld each)\n", n);
  for (long i = 0; i < n; i++) {
    uint64_t r = rng_next();
    /* Half fully random bit patterns, half with exponents near the posit16
       range [-56, 56].  */
    if (i & 1) {
      check_dtop(dfrom(r));
      check_ftop(ffrom((uint32_t)r));
    } else {
      uint64_t e = (uint64_t)(1023 - 64 + (int)((r >> 52) % 129));
      uint64_t fe = (uint64_t)(127 - 64 + (int)((r >> 52) % 129));
      uint64_t s = r >> 63;
      check_dtop(dfrom((s << 63) | (e << 52) | (r & ((UINT64_C(1) << 52) - 1))));
      check_ftop(ffrom((uint32_t)((s << 31) | (fe << 23) | (r & 0x7FFFFF))));
    }
  }
}

static void test_all_floats(void)
{
  long before = failures;
  printf("all 2^32 floats: p16_from_float ...");
  fflush(stdout);
  for (uint64_t b = 0; b <= UINT32_MAX; b++)
    check_ftop(ffrom((uint32_t)b));
  printf(" %s\n", failures == before ? "ok" : "FAILED");
}

/* ---------- 5.2 Basic functions of one posit value argument ---------- */

static double signed_val(uint16_t p) /* p != NaR */
{
  return (p & 0x8000) ? -pos_val[(uint16_t)(0u - p)] : pos_val[p];
}

/* All 65,535 real posits in increasing order of value, independent of the
   claim that value order equals 2's complement order.  */
static uint16_t by_value[0xFFFF];
static int value_index[0x10000]; /* inverse of by_value; -1 for NaR */

static int cmp_by_value(const void *a, const void *b)
{
  double x = signed_val(*(const uint16_t *)a);
  double y = signed_val(*(const uint16_t *)b);
  return (x > y) - (x < y);
}

static void by_value_init(void)
{
  int n = 0;
  for (uint32_t i = 0; i < 0x10000; i++)
    if (i != POSIT16_NAR_BITS)
      by_value[n++] = (uint16_t)i;
  qsort(by_value, 0xFFFF, sizeof by_value[0], cmp_by_value);
  value_index[POSIT16_NAR_BITS] = -1;
  for (int i = 0; i < 0xFFFF; i++)
    value_index[by_value[i]] = i;
}

enum fn1 {
  F_NEG, F_ABS, F_SIGN, F_NEAREST, F_CEIL, F_FLOOR, F_NEXT, F_PRIOR, F_COUNT
};
static const char *fn1_name[] = { "p16_neg",     "p16_abs",  "p16_sign",
                                  "p16_nearest", "p16_ceil", "p16_floor",
                                  "p16_next",    "p16_prior" };

static uint16_t run_fn1(enum fn1 f, uint16_t a)
{
  posit16_t x = { .v = a }, c = { .v = 0 };
  switch (f) {
  case F_NEG: c = p16_neg(x); break;
  case F_ABS: c = p16_abs(x); break;
  case F_SIGN: c = p16_sign(x); break;
  case F_NEAREST: c = p16_nearest(x); break;
  case F_CEIL: c = p16_ceil(x); break;
  case F_FLOOR: c = p16_floor(x); break;
  case F_NEXT: c = p16_next(x); break;
  case F_PRIOR: c = p16_prior(x); break;
  case F_COUNT: break;
  }
  return c.v;
}

/* Nearest integer, ties to even, without depending on the FP rounding
   mode.  */
static double ref_nearest(double x)
{
  double f = floor(x), d = x - f;
  if (d > 0.5 || (d == 0.5 && fmod(f, 2.0) != 0.0))
    f += 1.0;
  return f;
}

/* Integer results are exactly representable, so ref_round does not
   actually round them.  It also turns -0.0 into posit zero.  */
static uint16_t ref_fn1(enum fn1 f, uint16_t a, int idx)
{
  double x;

  if (f == F_NEXT) /* successor in value order; maxPos -> NaR -> -maxPos */
    return a == POSIT16_NAR_BITS ? by_value[0]
           : idx == 0xFFFE      ? POSIT16_NAR_BITS
                                : by_value[idx + 1];
  if (f == F_PRIOR)
    return a == POSIT16_NAR_BITS ? by_value[0xFFFE]
           : idx == 0           ? POSIT16_NAR_BITS
                                : by_value[idx - 1];
  if (a == POSIT16_NAR_BITS)
    return POSIT16_NAR_BITS;

  x = signed_val(a);
  switch (f) {
  case F_NEG: x = -x; break;
  case F_ABS: x = fabs(x); break;
  case F_SIGN: x = (x > 0) - (x < 0); break;
  case F_NEAREST: x = ref_nearest(x); break;
  case F_CEIL: x = ceil(x); break;
  case F_FLOOR: x = floor(x); break;
  default: break;
  }
  return ref_round(x);
}

static void expect1(enum fn1 f, uint16_t a, uint16_t want)
{
  uint16_t got = run_fn1(f, a);
  checks++;
  if (got != want) {
    failures++;
    if (failures <= MAX_REPORTED)
      printf("  FAIL %s(0x%04X) = 0x%04X, expected 0x%04X\n", fn1_name[f], a,
             got, want);
  }
}

static void test_basic_known(void)
{
  const uint16_t NAR = POSIT16_NAR_BITS, ZERO = POSIT16_ZERO_BITS,
                 ONE = POSIT16_ONE_BITS, M_ONE = 0xC000, TWO = 0x4800,
                 M_TWO = 0xB800, HALF = 0x3800, M_HALF = 0xC800,
                 ONE_HALF = 0x4400, M_ONE_HALF = 0xBC00, TWO_HALF = 0x4A00,
                 MAXP = POSIT16_MAXPOS_BITS, MINP = POSIT16_MINPOS_BITS,
                 M_MAXP = 0x8001, M_MINP = 0xFFFF;

  section("basic functions known values");
  expect1(F_NEG, ONE, M_ONE);
  expect1(F_NEG, ZERO, ZERO);
  expect1(F_NEG, NAR, NAR);
  expect1(F_NEG, MAXP, M_MAXP);
  expect1(F_ABS, M_ONE, ONE);
  expect1(F_ABS, ONE, ONE);
  expect1(F_ABS, NAR, NAR);
  expect1(F_ABS, M_MINP, MINP);
  expect1(F_SIGN, MINP, ONE);
  expect1(F_SIGN, M_MAXP, M_ONE);
  expect1(F_SIGN, ZERO, ZERO);
  expect1(F_SIGN, NAR, NAR);               /* Section 5.1 */

  expect1(F_NEAREST, HALF, ZERO);          /* tie to even 0 */
  expect1(F_NEAREST, M_HALF, ZERO);        /* no negative zero */
  expect1(F_NEAREST, ONE_HALF, TWO);       /* tie to even 2 */
  expect1(F_NEAREST, TWO_HALF, TWO);       /* tie to even 2 */
  expect1(F_NEAREST, M_ONE_HALF, M_TWO);
  expect1(F_NEAREST, MINP, ZERO);
  expect1(F_NEAREST, MAXP, MAXP);
  expect1(F_NEAREST, NAR, NAR);
  expect1(F_CEIL, MINP, ONE);
  expect1(F_CEIL, M_MINP, ZERO);
  expect1(F_CEIL, M_ONE_HALF, M_ONE);
  expect1(F_CEIL, MAXP, MAXP);
  expect1(F_CEIL, NAR, NAR);
  expect1(F_FLOOR, MINP, ZERO);
  expect1(F_FLOOR, M_MINP, M_ONE);
  expect1(F_FLOOR, ONE_HALF, ONE);
  expect1(F_FLOOR, M_MAXP, M_MAXP);
  expect1(F_FLOOR, NAR, NAR);

  expect1(F_NEXT, ZERO, MINP);
  expect1(F_NEXT, M_MINP, ZERO);
  expect1(F_NEXT, MAXP, NAR);              /* wraps */
  expect1(F_NEXT, NAR, M_MAXP);
  expect1(F_PRIOR, ZERO, M_MINP);
  expect1(F_PRIOR, MINP, ZERO);
  expect1(F_PRIOR, M_MAXP, NAR);           /* wraps */
  expect1(F_PRIOR, NAR, MAXP);
}

static void test_basic_all(void)
{
  section("basic functions (all posits)");
  by_value_init();
  for (uint32_t i = 0; i < 0x10000; i++) {
    uint16_t a = (uint16_t)i;
    int idx = value_index[a];
    for (int f = 0; f < F_COUNT; f++)
      expect1((enum fn1)f, a, ref_fn1((enum fn1)f, a, idx));
  }
}

/* ---------- 5.3 Comparison functions ---------- */

/* Reference order: rank by real value from the independent sort, with NaR
   below everything (Section 5.3) and equal only to itself.  Requires
   by_value_init().  */
static int ref_rank(uint16_t p)
{
  return value_index[p] + 1; /* NaR has index -1, so rank 0 */
}

static void check_compare(uint16_t a, uint16_t b)
{
  posit16_t pa = { .v = a }, pb = { .v = b };
  int ra = ref_rank(a), rb = ref_rank(b);
  struct { const char *name; bool got, want; } r[] = {
    { "p16_cmpeq", p16_cmpeq(pa, pb), ra == rb },
    { "p16_cmpneq", p16_cmpneq(pa, pb), ra != rb },
    { "p16_cmpgt", p16_cmpgt(pa, pb), ra > rb },
    { "p16_cmpge", p16_cmpge(pa, pb), ra >= rb },
    { "p16_cmplt", p16_cmplt(pa, pb), ra < rb },
    { "p16_cmple", p16_cmple(pa, pb), ra <= rb },
  };
  for (size_t i = 0; i < sizeof r / sizeof r[0]; i++) {
    checks++;
    if (r[i].got != r[i].want) {
      failures++;
      if (failures <= MAX_REPORTED)
        printf("  FAIL %s(0x%04X, 0x%04X) = %d, expected %d\n", r[i].name, a,
               b, r[i].got, r[i].want);
    }
  }
}

static void expect_cmp(const char *name, bool got, bool want)
{
  checks++;
  if (got != want) {
    failures++;
    printf("  FAIL %s = %d, expected %d\n", name, got, want);
  }
}

static void test_compare(long n)
{
  const posit16_t NAR = POSIT16_NAR, ZERO = POSIT16_ZERO, ONE = POSIT16_ONE,
                  M_ONE = { .v = 0xC000 }, MAXP = POSIT16_MAXPOS,
                  M_MAXP = { .v = 0x8001 }, MINP = POSIT16_MINPOS,
                  M_MINP = { .v = 0xFFFF };

  section("comparisons known values");
  expect_cmp("NaR == NaR", p16_cmpeq(NAR, NAR), true);   /* Section 5.1 */
  expect_cmp("NaR != NaR", p16_cmpneq(NAR, NAR), false);
  expect_cmp("NaR < -maxPos", p16_cmplt(NAR, M_MAXP), true);
  expect_cmp("NaR <= NaR", p16_cmple(NAR, NAR), true);
  expect_cmp("NaR > 0", p16_cmpgt(NAR, ZERO), false);
  expect_cmp("NaR >= NaR", p16_cmpge(NAR, NAR), true);
  expect_cmp("maxPos > NaR", p16_cmpgt(MAXP, NAR), true);
  expect_cmp("-1 < 1", p16_cmplt(M_ONE, ONE), true);
  expect_cmp("-minPos < 0", p16_cmplt(M_MINP, ZERO), true);
  expect_cmp("0 < minPos", p16_cmplt(ZERO, MINP), true);
  expect_cmp("-maxPos < -1", p16_cmplt(M_MAXP, M_ONE), true);
  expect_cmp("1 >= 1", p16_cmpge(ONE, ONE), true);
  expect_cmp("1 > 1", p16_cmpgt(ONE, ONE), false);
  expect_cmp("1 == 1", p16_cmpeq(ONE, ONE), true);
  expect_cmp("1 != -1", p16_cmpneq(ONE, M_ONE), true);

  section("comparisons: each posit against neighbours and specials");
  for (uint32_t i = 0; i < 0x10000; i++) {
    static const uint16_t specials[] = { 0x8000, 0x8001, 0xC000, 0xFFFF,
                                         0x0000, 0x0001, 0x4000, 0x7FFF };
    uint16_t a = (uint16_t)i;
    check_compare(a, a);
    check_compare(a, (uint16_t)(a + 1u));
    check_compare((uint16_t)(a + 1u), a);
    for (size_t s = 0; s < sizeof specials / sizeof specials[0]; s++) {
      check_compare(a, specials[s]);
      check_compare(specials[s], a);
    }
  }

  printf("comparisons random pairs (%ld)\n", n);
  for (long i = 0; i < n; i++) {
    uint64_t r = rng_next();
    check_compare((uint16_t)r, (uint16_t)(r >> 16));
  }
}

static void test_compare_all_pairs(void)
{
  long before = failures;
  printf("all 2^32 pairs: comparisons ...");
  fflush(stdout);
  for (uint32_t a = 0; a < 0x10000; a++)
    for (uint32_t b = 0; b < 0x10000; b++)
      check_compare((uint16_t)a, (uint16_t)b);
  printf(" %s\n", failures == before ? "ok" : "FAILED");
}

/* ---------- 5.5 Elementary functions ---------- */

/* Same order as FUNCTIONS in tools/gen_elementary.py.  */
static const struct {
  const char *name;
  posit16_t (*fn)(posit16_t);
} elem_fns[] = {
  { "sqrt", p16_sqrt },     { "rsqrt", p16_rsqrt },   { "exp", p16_exp },
  { "expm1", p16_expm1 },   { "exp2", p16_exp2 },     { "exp2m1", p16_exp2m1 },
  { "exp10", p16_exp10 },   { "exp10m1", p16_exp10m1 },
  { "log", p16_log },       { "logp1", p16_logp1 },   { "log2", p16_log2 },
  { "log2p1", p16_log2p1 }, { "log10", p16_log10 },
  { "log10p1", p16_log10p1 },
  { "sin", p16_sin },       { "sinpi", p16_sinpi },   { "cos", p16_cos },
  { "cospi", p16_cospi },   { "tan", p16_tan },       { "tanpi", p16_tanpi },
  { "asin", p16_asin },     { "asinpi", p16_asinpi }, { "acos", p16_acos },
  { "acospi", p16_acospi }, { "atan", p16_atan },     { "atanpi", p16_atanpi },
  { "sinh", p16_sinh },     { "cosh", p16_cosh },     { "tanh", p16_tanh },
  { "asinh", p16_asinh },   { "acosh", p16_acosh },   { "atanh", p16_atanh },
};
enum { N_ELEM = sizeof elem_fns / sizeof elem_fns[0] };

/* Hashes of the correctly rounded results, from tools/gen_elementary.py
   (320-bit MPFR, independent of posit.c and of the C math library).  */
static const struct {
  const char *name;
  uint64_t hash;
} elem_expected[] = {
#include "elementary_expected.inc"
};

/* The test inputs of the other functions, defined identically in
   tools/gen_elementary.py.  Results are passed to a sink in input order.  */

typedef struct {
  uint64_t hash; /* FNV-1a 64 */
  FILE *dump;    /* or write each result, low byte first */
} sink_t;

static void sink(sink_t *k, uint16_t r)
{
  if (k->dump) {
    putc(r & 0xFF, k->dump);
    putc(r >> 8, k->dump);
    return;
  }
  k->hash = (k->hash ^ (r & 0xFF)) * UINT64_C(0x100000001B3);
  k->hash = (k->hash ^ (r >> 8)) * UINT64_C(0x100000001B3);
}

static uint64_t sm_next(uint64_t *state)
{
  uint64_t z = (*state += UINT64_C(0x9E3779B97F4A7C15));
  z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
  return z ^ (z >> 31);
}

static posit16_t PB(uint64_t bits)
{
  posit16_t p = { .v = (uint16_t)bits };
  return p;
}

#define N_RANDOM_PAIRS (1L << 20)
#define N_RANDOM_TRIPLES (1L << 20)
#define N_RANDOM_INT (1L << 18)

/* The inputs of the pow, atan2 and atan2pi tables in posit.c.  */
static const uint16_t hard_pairs[][2] = {
#include "elementary_pairs.inc"
};

static void run_pairs(posit16_t (*fn)(posit16_t, posit16_t), sink_t *k)
{
  static const uint16_t specials[] = {
    0x0001, 0x0002, 0x0003, 0x7FFD, 0x7FFE, 0x7FFF, 0x3FFF,
    0x4000, 0x4001, 0x3800, 0x4800, 0x5000, 0x8000, 0x8001,
    0x8002, 0xBFFF, 0xC000, 0xC001, 0xFFFD, 0xFFFE, 0xFFFF,
  };
  static uint16_t set[0x10000];
  static int nset = 0;
  uint64_t st = UINT64_C(0x0123456789ABCDEF);

  if (nset == 0) {
    static unsigned char mark[0x10000];
    for (uint32_t i = 0; i < 0x10000; i += 257)
      mark[i] = 1;
    for (size_t i = 0; i < sizeof specials / sizeof specials[0]; i++)
      mark[specials[i]] = 1;
    for (uint32_t i = 0; i < 0x10000; i++)
      if (mark[i])
        set[nset++] = (uint16_t)i;
  }
  for (int i = 0; i < nset; i++)
    for (int j = 0; j < nset; j++)
      sink(k, fn(PB(set[i]), PB(set[j])).v);
  for (long i = 0; i < N_RANDOM_PAIRS; i++) {
    uint64_t r = sm_next(&st);
    sink(k, fn(PB(r), PB(r >> 16)).v);
  }
  for (long i = 0; i < N_RANDOM_PAIRS; i++) {
    uint64_t r = sm_next(&st);
    uint16_t m = (uint16_t)(0x3000 + ((r >> 16) & 0xFFFF) % 0x2800);
    sink(k, fn(PB(r), PB((r >> 40) & 1 ? 0u - m : m)).v);
  }
  for (size_t i = 0; i < sizeof hard_pairs / sizeof hard_pairs[0]; i++)
    sink(k, fn(PB(hard_pairs[i][0]), PB(hard_pairs[i][1])).v);
}

static void run_triples(posit16_t (*fn)(posit16_t, posit16_t, posit16_t),
                        sink_t *k)
{
  static const uint16_t t[] = {
    0x0000, 0x0001, 0x0002, 0x7FFE, 0x7FFF, 0x8000, 0x8001, 0xFFFF, 0x4000,
    0xC000, 0x4001, 0x3FFF, 0x2000, 0x6000, 0x5555, 0x2AAA, 0x1234, 0x7000,
  };
  enum { NT = sizeof t / sizeof t[0] };
  uint64_t st = UINT64_C(0xFEDCBA9876543210);

  for (int a = 0; a < NT; a++)
    for (int b = 0; b < NT; b++)
      for (int c = 0; c < NT; c++)
        sink(k, fn(PB(t[a]), PB(t[b]), PB(t[c])).v);
  for (long i = 0; i < N_RANDOM_TRIPLES; i++) {
    uint64_t r = sm_next(&st);
    sink(k, fn(PB(r), PB(r >> 16), PB(r >> 32)).v);
  }
}

static void run_ints(posit16_t (*fn)(posit16_t, long long), sink_t *k)
{
  static const long long specials[] = {
    100, -100, 1000, -1000, 12345, -12345, 65537, -65537, 1LL << 20,
    -(1LL << 20), (1LL << 31) - 1, -((1LL << 31) - 1), 1LL << 31,
    -(1LL << 31), (1LL << 40) + 1, -((1LL << 40) + 1), (1LL << 53) + 1,
    -((1LL << 53) + 1), 1LL << 62, -(1LL << 62), LLONG_MAX, LLONG_MIN,
    -LLONG_MAX,
  };
  uint64_t st = UINT64_C(0x5DEECE66D);

  for (long long n = -64; n <= 64; n++)
    for (uint32_t x = 0; x < 0x10000; x++)
      sink(k, fn(PB(x), n).v);
  for (size_t i = 0; i < sizeof specials / sizeof specials[0]; i++)
    for (uint32_t x = 0; x < 0x10000; x++)
      sink(k, fn(PB(x), specials[i]).v);
  for (long i = 0; i < N_RANDOM_INT; i++) {
    uint64_t r1 = sm_next(&st), r2 = sm_next(&st);
    long long n = (long long)(r2 >> (1 + ((r1 >> 16) & 0xFFFF) % 63));
    if ((r1 >> 22) & 1)
      n = -n;
    sink(k, fn(PB(r1), n).v);
  }
}

/* Every function in the order of elementary_expected.inc.  */
static const struct {
  const char *name;
  posit16_t (*fn2)(posit16_t, posit16_t);
  posit16_t (*fn3)(posit16_t, posit16_t, posit16_t);
  posit16_t (*fni)(posit16_t, long long);
} more_fns[] = {
  { "hypot", p16_hypot, NULL, NULL },
  { "pow", p16_pow, NULL, NULL },
  { "atan2", p16_atan2, NULL, NULL },
  { "atan2pi", p16_atan2pi, NULL, NULL },
  { "fmm", NULL, p16_fmm, NULL },
  { "compoundn", NULL, NULL, p16_compoundn },
  { "rootn", NULL, NULL, p16_rootn },
};
enum { N_MORE = sizeof more_fns / sizeof more_fns[0], N_ALL = N_ELEM + N_MORE };

static const char *fn_name(int i)
{
  return i < N_ELEM ? elem_fns[i].name : more_fns[i - N_ELEM].name;
}

static void run_fn(int i, sink_t *k)
{
  if (i < N_ELEM) {
    for (uint32_t j = 0; j < 0x10000; j++)
      sink(k, elem_fns[i].fn(PB(j)).v);
    return;
  }
  i -= N_ELEM;
  if (more_fns[i].fn2)
    run_pairs(more_fns[i].fn2, k);
  else if (more_fns[i].fn3)
    run_triples(more_fns[i].fn3, k);
  else
    run_ints(more_fns[i].fni, k);
}

static void check_elementary_hashes(const char *mode, int first, int last)
{
  for (int i = first; i < last; i++) {
    sink_t k = { UINT64_C(0xCBF29CE484222325), NULL };
    run_fn(i, &k);
    checks++;
    if (strcmp(fn_name(i), elem_expected[i].name) != 0
        || k.hash != elem_expected[i].hash) {
      failures++;
      printf("  FAIL p16_%s%s: results differ from the MPFR reference "
             "(run: make check-elementary)\n",
             fn_name(i), mode);
    }
  }
}

static void test_elementary_all(void)
{
  section("Sections 5.5-5.8 (against MPFR hashes)");
  checks++;
  if (N_ALL != sizeof elem_expected / sizeof elem_expected[0]) {
    failures++;
    printf("  FAIL elementary_expected.inc has %zu entries, expected %d\n",
           sizeof elem_expected / sizeof elem_expected[0], (int)N_ALL);
    return;
  }
  check_elementary_hashes("", 0, N_ALL);
}

/* For tools/gen_elementary.py --check.  */
static int dump_fn(const char *name)
{
  for (int i = 0; i < N_ALL; i++)
    if (strcmp(fn_name(i), name) == 0) {
      sink_t k = { 0, stdout };
      run_fn(i, &k);
      return EXIT_SUCCESS;
    }
  fprintf(stderr, "unknown function %s\n", name);
  return EXIT_FAILURE;
}

/* The results must not depend on the floating-point rounding mode.  */
static void test_elementary_rounding_modes(void)
{
  static const struct { int mode; const char *name; } modes[] = {
#ifdef FE_UPWARD
    { FE_UPWARD, " (FE_UPWARD)" },
#endif
#ifdef FE_DOWNWARD
    { FE_DOWNWARD, " (FE_DOWNWARD)" },
#endif
#ifdef FE_TOWARDZERO
    { FE_TOWARDZERO, " (FE_TOWARDZERO)" },
#endif
    { -1, NULL }
  };
  section("elementary functions in other rounding modes");
  for (int m = 0; modes[m].name; m++) {
    if (fesetround(modes[m].mode) != 0)
      continue;
    check_elementary_hashes(modes[m].name, 0, N_ALL);
    fesetround(FE_TONEAREST);
  }
}

static uint16_t P(double x)
{
  return p16_from_double(x).v;
}

static void expect_elem(const char *name, posit16_t (*fn)(posit16_t),
                        uint16_t a, uint16_t want)
{
  posit16_t x = { .v = a };
  uint16_t got = fn(x).v;
  checks++;
  if (got != want) {
    failures++;
    printf("  FAIL p16_%s(0x%04X) = 0x%04X, expected 0x%04X\n", name, a, got,
           want);
  }
}

#define EXPECT_ELEM(name, in, want) expect_elem(#name, p16_##name, in, want)

static void test_elementary_known(void)
{
  const uint16_t NAR = POSIT16_NAR_BITS, ZERO = POSIT16_ZERO_BITS,
                 ONE = POSIT16_ONE_BITS, MAXP = POSIT16_MAXPOS_BITS,
                 MINP = POSIT16_MINPOS_BITS, M_MAXP = 0x8001;

  section("elementary functions known values");
  for (int i = 0; i < N_ELEM; i++)
    expect_elem(elem_fns[i].name, elem_fns[i].fn, NAR, NAR);

  EXPECT_ELEM(sqrt, P(4), P(2));
  EXPECT_ELEM(sqrt, ZERO, ZERO);            /* footnote 6 */
  EXPECT_ELEM(sqrt, P(-1), NAR);
  EXPECT_ELEM(rsqrt, P(4), P(0.5));
  EXPECT_ELEM(rsqrt, ZERO, NAR);
  EXPECT_ELEM(rsqrt, P(-4), NAR);

  EXPECT_ELEM(exp, ZERO, ONE);
  EXPECT_ELEM(exp, MAXP, MAXP);             /* saturates */
  EXPECT_ELEM(exp, M_MAXP, MINP);           /* never 0 */
  EXPECT_ELEM(expm1, ZERO, ZERO);
  EXPECT_ELEM(expm1, M_MAXP, P(-1));
  EXPECT_ELEM(exp2, P(10), P(1024));
  EXPECT_ELEM(exp2, P(54), P(0x1p52));      /* exact tie, to even */
  EXPECT_ELEM(exp2, P(-54), P(0x1p-52));    /* exact tie, to even */
  EXPECT_ELEM(exp2, M_MAXP, MINP);
  EXPECT_ELEM(exp2m1, P(11), P(2048));      /* 2047 is a tie */
  EXPECT_ELEM(exp2m1, P(-1), P(-0.5));
  EXPECT_ELEM(exp10, P(2), P(100));
  EXPECT_ELEM(exp10, P(4), P(9984));        /* tie 9984/10016, to even */
  EXPECT_ELEM(exp10, M_MAXP, MINP);
  EXPECT_ELEM(exp10m1, P(1), P(9));

  EXPECT_ELEM(log, ONE, ZERO);
  EXPECT_ELEM(log, ZERO, NAR);
  EXPECT_ELEM(log, P(-1), NAR);
  EXPECT_ELEM(logp1, ZERO, ZERO);
  EXPECT_ELEM(logp1, P(-1), NAR);
  EXPECT_ELEM(logp1, P(-2), NAR);
  EXPECT_ELEM(log2, P(8), P(3));
  EXPECT_ELEM(log2, MINP, P(-56));
  EXPECT_ELEM(log2, ZERO, NAR);
  EXPECT_ELEM(log2p1, ONE, ONE);
  EXPECT_ELEM(log2p1, P(-1), NAR);
  EXPECT_ELEM(log10, P(1000), P(3));
  EXPECT_ELEM(log10, ZERO, NAR);
  EXPECT_ELEM(log10p1, P(9), ONE);
  EXPECT_ELEM(log10p1, P(-1), NAR);

  EXPECT_ELEM(sin, ZERO, ZERO);
  EXPECT_ELEM(cos, ZERO, ONE);
  EXPECT_ELEM(tan, ZERO, ZERO);
  EXPECT_ELEM(sinpi, ONE, ZERO);
  EXPECT_ELEM(sinpi, P(0.5), ONE);
  EXPECT_ELEM(sinpi, P(-0.5), P(-1));
  EXPECT_ELEM(sinpi, P(1.5), P(-1));
  EXPECT_ELEM(sinpi, MAXP, ZERO);           /* maxPos is an even integer */
  EXPECT_ELEM(cospi, ZERO, ONE);
  EXPECT_ELEM(cospi, ONE, P(-1));
  EXPECT_ELEM(cospi, P(0.5), ZERO);
  EXPECT_ELEM(cospi, P(-1.5), ZERO);
  EXPECT_ELEM(cospi, MAXP, ONE);
  EXPECT_ELEM(tanpi, ONE, ZERO);
  EXPECT_ELEM(tanpi, P(0.25), ONE);
  EXPECT_ELEM(tanpi, P(-0.25), P(-1));
  EXPECT_ELEM(tanpi, P(0.5), NAR);          /* pole */
  EXPECT_ELEM(tanpi, P(-2.5), NAR);

  EXPECT_ELEM(asin, P(2), NAR);
  EXPECT_ELEM(asin, ZERO, ZERO);
  EXPECT_ELEM(asinpi, ONE, P(0.5));
  EXPECT_ELEM(asinpi, P(-1), P(-0.5));
  EXPECT_ELEM(asinpi, P(1.5), NAR);
  EXPECT_ELEM(acos, ONE, ZERO);
  EXPECT_ELEM(acos, P(-2), NAR);
  EXPECT_ELEM(acospi, P(-1), ONE);
  EXPECT_ELEM(acospi, ZERO, P(0.5));
  EXPECT_ELEM(atanpi, ONE, P(0.25));
  EXPECT_ELEM(atanpi, MAXP, P(0.5));
  EXPECT_ELEM(atanpi, M_MAXP, P(-0.5));

  EXPECT_ELEM(sinh, MAXP, MAXP);
  EXPECT_ELEM(sinh, M_MAXP, M_MAXP);
  EXPECT_ELEM(cosh, M_MAXP, MAXP);
  EXPECT_ELEM(cosh, ZERO, ONE);
  EXPECT_ELEM(tanh, MAXP, ONE);
  EXPECT_ELEM(tanh, M_MAXP, P(-1));
  EXPECT_ELEM(asinh, ZERO, ZERO);
  EXPECT_ELEM(acosh, ONE, ZERO);
  EXPECT_ELEM(acosh, P(0.5), NAR);
  EXPECT_ELEM(atanh, ONE, NAR);
  EXPECT_ELEM(atanh, P(-1), NAR);
  EXPECT_ELEM(atanh, ZERO, ZERO);
}

static void expect_bits(const char *what, uint16_t got, uint16_t want)
{
  checks++;
  if (got != want) {
    failures++;
    printf("  FAIL %s = 0x%04X, expected 0x%04X\n", what, got, want);
  }
}

#define EXPECT2(name, a, b, want)                                           \
  expect_bits("p16_" #name "(" #a ", " #b ")",                              \
              p16_##name(PB(a), PB(b)).v, want)
#define EXPECT3(name, a, b, c, want)                                        \
  expect_bits("p16_" #name "(" #a ", " #b ", " #c ")",                      \
              p16_##name(PB(a), PB(b), PB(c)).v, want)
#define EXPECTN(name, a, n, want)                                           \
  expect_bits("p16_" #name "(" #a ", " #n ")", p16_##name(PB(a), n).v, want)

static void test_more_known(void)
{
  const uint16_t NAR = POSIT16_NAR_BITS, ZERO = POSIT16_ZERO_BITS,
                 ONE = POSIT16_ONE_BITS, MAXP = POSIT16_MAXPOS_BITS,
                 MINP = POSIT16_MINPOS_BITS;
  const double PI = 3.14159265358979323846;

  section("Sections 5.6-5.8 known values");

  EXPECT2(hypot, P(3), P(4), P(5));
  EXPECT2(hypot, P(-3), P(4), P(5));
  EXPECT2(hypot, P(5), P(-12), P(13));
  EXPECT2(hypot, ZERO, ZERO, ZERO);
  EXPECT2(hypot, ZERO, P(-7), P(7));
  EXPECT2(hypot, NAR, ONE, NAR);
  EXPECT2(hypot, ZERO, NAR, NAR);
  EXPECT2(hypot, MAXP, MAXP, MAXP);
  EXPECT2(hypot, MINP, MINP, MINP);

  EXPECT2(pow, P(2), P(10), P(1024));
  EXPECT2(pow, P(-2), P(3), P(-8));
  EXPECT2(pow, P(-2), P(-2), P(0.25));
  EXPECT2(pow, P(-2), P(0.5), NAR); /* not real */
  EXPECT2(pow, P(4), P(0.5), P(2));
  EXPECT2(pow, P(5), ZERO, ONE);
  EXPECT2(pow, P(-5), ZERO, ONE);
  EXPECT2(pow, ZERO, ZERO, NAR);
  EXPECT2(pow, ZERO, P(2), ZERO);
  EXPECT2(pow, ZERO, P(-1), NAR);
  EXPECT2(pow, NAR, ZERO, NAR);
  EXPECT2(pow, ONE, NAR, NAR);
  EXPECT2(pow, P(2), P(100), MAXP);
  EXPECT2(pow, P(2), P(-100), MINP);
  EXPECT2(pow, P(-2), P(101), 0x8001); /* -maxPos */

  /* Standard argument order: atan2(x, y) is the angle of x + iy.  */
  EXPECT2(atan2, ONE, ZERO, ZERO);
  EXPECT2(atan2, ZERO, ONE, P(PI / 2));
  EXPECT2(atan2, P(-1), ZERO, P(PI));
  EXPECT2(atan2, ZERO, P(-1), P(-PI / 2));
  EXPECT2(atan2, ONE, ONE, P(PI / 4));
  EXPECT2(atan2, P(-1), P(-1), P(-3 * PI / 4));
  EXPECT2(atan2, ZERO, ZERO, NAR);
  EXPECT2(atan2, NAR, ONE, NAR);
  EXPECT2(atan2, ONE, P(0x1p-20), P(0x1p-20)); /* small angle */
  EXPECT2(atan2, MAXP, MINP, MINP);
  EXPECT2(atan2pi, P(-1), ZERO, ONE);
  EXPECT2(atan2pi, ZERO, ONE, P(0.5));
  EXPECT2(atan2pi, ONE, P(-1), P(-0.25));
  EXPECT2(atan2pi, P(-1), P(-1), P(-0.75));
  EXPECT2(atan2pi, ZERO, ZERO, NAR);

  EXPECT3(fmm, P(2), P(3), P(4), P(24));
  EXPECT3(fmm, P(-2), P(3), P(0.5), P(-3));
  EXPECT3(fmm, ZERO, MAXP, MAXP, ZERO);
  EXPECT3(fmm, NAR, ZERO, ONE, NAR);
  EXPECT3(fmm, ONE, ONE, NAR, NAR);
  EXPECT3(fmm, MAXP, MAXP, MINP, MAXP); /* 2^56: no overflow inside */
  EXPECT3(fmm, MINP, MINP, MAXP, MINP);

  EXPECTN(compoundn, P(-3), 0, ONE); /* n = 0 gives 1 for every real */
  EXPECTN(compoundn, P(-1), 0, ONE);
  EXPECTN(compoundn, NAR, 0, NAR);
  EXPECTN(compoundn, P(-1), 3, ZERO);
  EXPECTN(compoundn, P(-1), -1, NAR);
  EXPECTN(compoundn, ONE, 10, P(1024));
  EXPECTN(compoundn, P(0.5), 2, P(2.25));
  EXPECTN(compoundn, P(-3), 3, P(-8)); /* x < -1: real result */
  EXPECTN(compoundn, P(-3), 2, P(4));
  EXPECTN(compoundn, P(-3), -1, P(-0.5));
  EXPECTN(compoundn, ZERO, LLONG_MIN, ONE);
  EXPECTN(compoundn, ONE, LLONG_MAX, MAXP);
  EXPECTN(compoundn, P(-0.5), LLONG_MAX, MINP);
  EXPECTN(compoundn, P(-2), LLONG_MAX, P(-1));
  EXPECTN(compoundn, P(-2), LLONG_MIN, ONE);

  EXPECTN(rootn, P(8), 3, P(2));
  EXPECTN(rootn, P(-8), 3, P(-2));
  EXPECTN(rootn, P(-8), 2, NAR);
  EXPECTN(rootn, P(4), 0, NAR);
  EXPECTN(rootn, ZERO, 3, ZERO);
  EXPECTN(rootn, ZERO, -2, NAR);
  EXPECTN(rootn, P(4), -2, P(0.5));
  EXPECTN(rootn, P(16), 4, P(2));
  EXPECTN(rootn, P(3), 1, P(3));
  EXPECTN(rootn, P(4), -1, P(0.25));
  EXPECTN(rootn, NAR, 1, NAR);
  EXPECTN(rootn, MAXP, 56, P(2));
  EXPECTN(rootn, MAXP, -56, P(0.5));
  EXPECTN(rootn, MAXP, LLONG_MAX, ONE);
  EXPECTN(rootn, P(-2), LLONG_MIN, NAR);
}

/* ---------- Section 5.11 quire functions ---------- */

/* Reference quire: a 288-bit 2's complement integer (nine 32-bit limbs,
   least significant first) times 2^-112, which cannot overflow during one
   operation, plus a NaR flag.  After each operation the value must fit the
   256-bit quire and must not be -2^255 (the NaR encoding), or it is NaR.  */
typedef struct {
  uint32_t w[9];
  int nar;
} rq_t;

static const rq_t RQ_ZERO = { { 0 }, 0 };

static rq_t rq_neg(rq_t a)
{
  uint64_t c = 1;
  for (int i = 0; i < 9; i++) {
    c += (uint32_t)~a.w[i];
    a.w[i] = (uint32_t)c;
    c >>= 32;
  }
  return a;
}

static void rq_check(rq_t *a)
{
  int nar_pattern = a->w[8] == UINT32_MAX && a->w[7] == UINT32_C(0x80000000);
  for (int i = 0; i < 7; i++)
    nar_pattern = nar_pattern && a->w[i] == 0;
  if (a->w[8] != ((a->w[7] >> 31) ? UINT32_MAX : 0) || nar_pattern)
    a->nar = 1;
}

static rq_t rq_add(rq_t a, rq_t b)
{
  uint64_t c = 0;
  if (a.nar || b.nar)
    return (rq_t){ { 0 }, 1 };
  for (int i = 0; i < 9; i++) {
    c += (uint64_t)a.w[i] + b.w[i];
    a.w[i] = (uint32_t)c;
    c >>= 32;
  }
  rq_check(&a);
  return a;
}

/* x must be a multiple of 2^-112 below 2^225 in magnitude, or NaN.  */
static rq_t rq_from_double(double x)
{
  rq_t r = RQ_ZERO;
  double y;

  if (isnan(x)) {
    r.nar = 1;
    return r;
  }
  y = ldexp(fabs(x), 112); /* an integer, exactly */
  for (int i = 8; i >= 0; i--) {
    double d = ldexp(1.0, 32 * i), limb = floor(y / d);
    r.w[i] = (uint32_t)limb;
    y -= limb * d;
  }
  return x < 0 ? rq_neg(r) : r;
}

static int rq_bit(const rq_t *a, int k)
{
  return k >= 0 && (int)((a->w[k / 32] >> (k % 32)) & 1);
}

/* Round with ref_round: the magnitude is cut to 41 significant bits, with
   the last bit set if anything nonzero was cut (round to odd).  Posit16
   values and midpoints have at most 13 significant bits, so every
   comparison ref_round makes comes out as it would for the exact value. */
static uint16_t rq_round(rq_t a)
{
  int neg, top;
  uint64_t m = 0;
  int sticky = 0;
  double d;

  if (a.nar)
    return POSIT16_NAR_BITS;
  neg = (int)(a.w[8] >> 31);
  if (neg)
    a = rq_neg(a);
  for (top = 287; top >= 0 && !rq_bit(&a, top); top--)
    continue;
  if (top < 0)
    return POSIT16_ZERO_BITS;
  for (int k = top; k > top - 41; k--)
    m = 2 * m + (uint64_t)rq_bit(&a, k);
  for (int k = top - 41; k >= 0; k--)
    sticky |= rq_bit(&a, k);
  d = ldexp((double)(m | (uint64_t)sticky), top - 40 - 112);
  return ref_round(neg ? -d : d);
}

static int rq_matches(const rq_t *r, quire16_t q)
{
  if (r->nar)
    return q.v[3] == UINT64_C(0x8000000000000000)
           && (q.v[0] | q.v[1] | q.v[2]) == 0;
  for (int i = 0; i < 4; i++)
    if (q.v[i] != (r->w[2 * i] | (uint64_t)r->w[2 * i + 1] << 32))
      return 0;
  return 1;
}

static rq_t rq_posit(uint16_t p)
{
  return rq_from_double(ref_value(p, 16));
}

static rq_t rq_product(uint16_t a, uint16_t b) /* exact in double */
{
  return rq_from_double(ref_value(a, 16) * ref_value(b, 16));
}

static void expect_quire(const char *what, quire16_t got, rq_t want)
{
  checks++;
  if (!rq_matches(&want, got)) {
    failures++;
    printf("  FAIL %s = %016llX %016llX %016llX %016llX\n", what,
           (unsigned long long)got.v[3], (unsigned long long)got.v[2],
           (unsigned long long)got.v[1], (unsigned long long)got.v[0]);
  }
}

static int q_is_nar(quire16_t q)
{
  return q.v[3] == UINT64_C(0x8000000000000000)
         && (q.v[0] | q.v[1] | q.v[2]) == 0;
}

static posit16_t P_(double x)
{
  return PB(P(x));
}

static void test_quire_known(void)
{
  const posit16_t ONE = POSIT16_ONE, MAXP = POSIT16_MAXPOS,
                  MINP = POSIT16_MINPOS, NAR = POSIT16_NAR;
  quire16_t q, big;
  char what[64];

  section("Section 5.11 quire known values");
  q = p16_ptoq(ONE); /* bit 112 */
  checks++;
  if (q.v[0] != 0 || q.v[1] != UINT64_C(1) << 48 || q.v[2] != 0
      || q.v[3] != 0) {
    failures++;
    printf("  FAIL p16_ptoq(1) is not bit 112\n");
  }
  q = p16_qmuladd(QUIRE16_ZERO, MINP, MINP); /* 2^-112: bit 0 */
  checks++;
  if (q.v[0] != 1 || q.v[1] != 0 || q.v[2] != 0 || q.v[3] != 0) {
    failures++;
    printf("  FAIL minPos * minPos is not bit 0\n");
  }
  expect_bits("p16_qtop(minPos^2)", p16_qtop(q).v, POSIT16_MINPOS_BITS);
  q = p16_qmulsub(QUIRE16_ZERO, MINP, MINP); /* all ones */
  checks++;
  if ((q.v[0] & q.v[1] & q.v[2] & q.v[3]) != UINT64_MAX) {
    failures++;
    printf("  FAIL -(minPos * minPos) is not all ones\n");
  }
  expect_bits("p16_qtop(-minPos^2)", p16_qtop(q).v, 0xFFFF);

  /* maxPos^2 + 1 - maxPos^2 is exactly 1.  */
  q = p16_qmuladd(QUIRE16_ZERO, MAXP, MAXP);
  q = p16_qadd(q, ONE);
  expect_bits("p16_qtop(maxPos^2 + 1)", p16_qtop(q).v,
              POSIT16_MAXPOS_BITS);
  q = p16_qmulsub(q, MAXP, MAXP);
  expect_bits("p16_qtop(maxPos^2 + 1 - maxPos^2)", p16_qtop(q).v,
              POSIT16_ONE_BITS);
  q = p16_qsub(q, ONE);
  expect_bits("p16_qtop(... - 1)", p16_qtop(q).v, POSIT16_ZERO_BITS);
  checks++;
  if (q.v[0] | q.v[1] | q.v[2] | q.v[3]) {
    failures++;
    printf("  FAIL quire zero is not all zero bits\n");
  }

  /* 1 + 2^-12 is the midpoint between 1 and the next posit, so it rounds
     to the even 1.  2^-112 in the lowest limb breaks the tie either way. */
  q = p16_qadd(p16_ptoq(ONE), P_(0x1p-12));
  expect_bits("p16_qtop(1 + 2^-12)", p16_qtop(q).v, POSIT16_ONE_BITS);
  expect_bits("p16_qtop(1 + 2^-12 + 2^-112)",
              p16_qtop(p16_qmuladd(q, MINP, MINP)).v, 0x4001);
  expect_bits("p16_qtop(1 + 2^-12 - 2^-112)",
              p16_qtop(p16_qmulsub(q, MINP, MINP)).v, POSIT16_ONE_BITS);
  /* The same at 2^20 + 2^13, where the leading bit is bit 132, so the
     2^-112 lies in a limb below the 63 bits that are kept.  */
  q = p16_qadd(p16_ptoq(P_(0x1p20)), P_(0x1p13));
  expect_bits("p16_qtop(2^20 + 2^13)", p16_qtop(q).v, P(0x1p20));
  expect_bits("p16_qtop(2^20 + 2^13 + 2^-112)",
              p16_qtop(p16_qmuladd(q, MINP, MINP)).v,
              (uint16_t)(P(0x1p20) + 1));
  expect_bits("p16_qtop(2^20 + 2^13 - 2^-112)",
              p16_qtop(p16_qmulsub(q, MINP, MINP)).v, P(0x1p20));

  /* 2^224 doubled 30 times is 2^254, the largest power of 2; once more
     overflows.  The same for negative values ends on -2^255, which is the
     NaR encoding.  */
  for (int neg = 0; neg < 2; neg++) {
    big = neg ? p16_qmulsub(QUIRE16_ZERO, MAXP, MAXP)
              : p16_qmuladd(QUIRE16_ZERO, MAXP, MAXP);
    for (int i = 0; i < 30; i++)
      big = p16_qaddq(big, big);
    snprintf(what, sizeof what, "%s2^254 is not NaR", neg ? "-" : "");
    checks++;
    if (q_is_nar(big)) {
      failures++;
      printf("  FAIL %s\n", what);
    }
    expect_bits(neg ? "p16_qtop(-2^254)" : "p16_qtop(2^254)",
                p16_qtop(big).v, neg ? 0x8001 : POSIT16_MAXPOS_BITS);
    checks++;
    if (!q_is_nar(p16_qaddq(big, big))) {
      failures++;
      printf("  FAIL %s2^255 is not NaR\n", neg ? "-" : "");
    }
  }
  /* 2^254 + (2^254 - 2^-112) is the largest quire value: no overflow.  */
  big = p16_qmuladd(QUIRE16_ZERO, MAXP, MAXP);
  for (int i = 0; i < 30; i++)
    big = p16_qaddq(big, big);
  q = p16_qaddq(big, p16_qmulsub(big, MINP, MINP));
  checks++;
  if (q_is_nar(q) || q.v[3] != UINT64_C(0x7FFFFFFFFFFFFFFF)
      || (q.v[0] & q.v[1] & q.v[2]) != UINT64_MAX) {
    failures++;
    printf("  FAIL largest quire value\n");
  }
  checks++;
  if (!q_is_nar(p16_qmuladd(q, MINP, MINP))) {
    failures++;
    printf("  FAIL largest quire value + minPos^2 is not NaR\n");
  }

  /* NaR in, NaR out.  */
  q = p16_ptoq(ONE);
  checks += 12;
  failures += !q_is_nar(p16_ptoq(NAR));
  failures += !q_is_nar(p16_qneg(QUIRE16_NAR));
  failures += !q_is_nar(p16_qabs(QUIRE16_NAR));
  failures += !q_is_nar(p16_qadd(q, NAR));
  failures += !q_is_nar(p16_qadd(QUIRE16_NAR, ONE));
  failures += !q_is_nar(p16_qsub(q, NAR));
  failures += !q_is_nar(p16_qaddq(q, QUIRE16_NAR));
  failures += !q_is_nar(p16_qsubq(QUIRE16_NAR, q));
  failures += !q_is_nar(p16_qmuladd(q, NAR, POSIT16_ZERO));
  failures += !q_is_nar(p16_qmulsub(q, POSIT16_ZERO, NAR));
  failures += !q_is_nar(p16_qmuladd(QUIRE16_NAR, ONE, ONE));
  failures += p16_qtop(QUIRE16_NAR).v != POSIT16_NAR_BITS;
  expect_bits("p16_qtop(QUIRE16_ZERO)", p16_qtop(QUIRE16_ZERO).v,
              POSIT16_ZERO_BITS);
}

static void test_quire_all_posits(void)
{
  char what[64];

  section("Section 5.11 ptoq, qtop, qneg, qabs on all posits");
  for (uint32_t i = 0; i < 0x10000; i++) {
    uint16_t p = (uint16_t)i, np = (uint16_t)(0u - i);
    uint16_t ap = (p & 0x8000) && p != 0x8000 ? np : p;
    quire16_t q = p16_ptoq(PB(p));
    snprintf(what, sizeof what, "p16_ptoq(0x%04X)", p);
    expect_quire(what, q, rq_posit(p));
    snprintf(what, sizeof what, "p16_qneg(p16_ptoq(0x%04X))", p);
    expect_quire(what, p16_qneg(q), rq_posit(np));
    snprintf(what, sizeof what, "p16_qabs(p16_ptoq(0x%04X))", p);
    expect_quire(what, p16_qabs(q), rq_posit(ap));
    snprintf(what, sizeof what, "p16_qtop(p16_ptoq(0x%04X))", p);
    expect_bits(what, p16_qtop(q).v, p);
  }
}

/* One quire operation on one or two posits agrees with the (exhaustively
   tested) arithmetic functions.  */
static void expect_pair(const char *what, uint16_t a, uint16_t b,
                        uint16_t got, uint16_t want)
{
  checks++;
  if (got != want) {
    failures++;
    printf("  FAIL %s, a = 0x%04X, b = 0x%04X: 0x%04X, expected 0x%04X\n",
           what, a, b, got, want);
  }
}

static void check_quire_pair(uint16_t a, uint16_t b)
{
  posit16_t pa = PB(a), pb = PB(b);
  quire16_t qa = p16_ptoq(pa);
  uint16_t mul = p16_mul(pa, pb).v;

  expect_pair("p16_qtop(p16_qadd(ptoq(a), b))", a, b,
              p16_qtop(p16_qadd(qa, pb)).v, p16_add(pa, pb).v);
  expect_pair("p16_qtop(p16_qsub(ptoq(a), b))", a, b,
              p16_qtop(p16_qsub(qa, pb)).v, p16_sub(pa, pb).v);
  expect_pair("p16_qtop(p16_qsubq(ptoq(a), ptoq(b)))", a, b,
              p16_qtop(p16_qsubq(qa, p16_ptoq(pb))).v, p16_sub(pa, pb).v);
  expect_pair("p16_qtop(p16_qmuladd(0, a, b))", a, b,
              p16_qtop(p16_qmuladd(QUIRE16_ZERO, pa, pb)).v, mul);
  expect_pair("p16_qtop(p16_qmulsub(0, a, b))", a, b,
              p16_qtop(p16_qmulsub(QUIRE16_ZERO, pa, pb)).v,
              mul == POSIT16_NAR_BITS ? mul : (uint16_t)(0u - mul));
}

static void test_quire_pairs(long n)
{
  static const uint16_t sp[] = { 0x0000, 0x0001, 0x0002, 0x3FFF, 0x4000,
                                 0x4001, 0x7FFE, 0x7FFF, 0x8000, 0x8001,
                                 0x8002, 0xBFFF, 0xC000, 0xC001, 0xFFFE,
                                 0xFFFF };
  enum { NSP = sizeof sp / sizeof sp[0] };
  uint64_t st = UINT64_C(0x51C0FFEE);

  section("Section 5.11 single operations against add, sub, mul");
  for (int i = 0; i < NSP; i++)
    for (int j = 0; j < NSP; j++)
      check_quire_pair(sp[i], sp[j]);
  for (long i = 0; i < n; i++) {
    uint64_t r = sm_next(&st);
    check_quire_pair((uint16_t)r, (uint16_t)(r >> 16));
  }
}

static void test_quire_all_pairs(void)
{
  section("Section 5.11 single operations, all 2^32 pairs");
  for (uint32_t a = 0; a < 0x10000; a++)
    for (uint32_t b = 0; b < 0x10000; b++)
      check_quire_pair((uint16_t)a, (uint16_t)b);
}

static uint16_t random_posit(uint64_t *st)
{
  uint64_t r = sm_next(st);
  if ((r & 511) == 0)
    return POSIT16_NAR_BITS;
  if (((r >> 9) & 3) == 0) { /* large magnitudes, to reach the carry bits */
    uint16_t m = (uint16_t)(0x7FC0u + ((r >> 17) & 0x3F)); /* >= 2^36 */
    return (r >> 16) & 1 ? (uint16_t)(0u - m) : m;
  }
  return (uint16_t)(r >> 16);
}

/* Random sequences of all ten operations on two accumulators, checked
   against the reference after every step.  Every fourth sequence starts
   near the top of the range and doubles often, to reach overflow.  */
static void test_quire_sequences(long nseq)
{
  uint64_t st = UINT64_C(0xACC0ACC0ACC0);
  char what[96];
  long nar_seen = 0, steps = 0;

  section("Section 5.11 random operation sequences against a reference");
  for (long s = 0; s < nseq; s++) {
    quire16_t q[2] = { QUIRE16_ZERO_INIT, QUIRE16_ZERO_INIT };
    rq_t r[2] = { RQ_ZERO, RQ_ZERO };
    int len = 1 + (int)(sm_next(&st) % 256);
    int stress = s % 4 == 0; /* start big and double often: overflows */

    if (stress)
      for (int i = 0; i < 2; i++) {
        uint16_t a = (uint16_t)(0x7FC0u + (sm_next(&st) & 0x3F));
        q[i] = p16_qmuladd(q[i], PB(a), PB(a));
        r[i] = rq_add(r[i], rq_product(a, a));
      }

    for (int k = 0; k < len; k++, steps++) {
      uint64_t c = sm_next(&st);
      int i = (int)(c & 1), op = (int)((c >> 1) % 32);
      uint16_t a = random_posit(&st), b = random_posit(&st);
      const char *name;

      if (stress && op >= 16)
        op = 18;
      switch (op) {
      case 0: case 1: case 2:
        name = "p16_qadd";
        q[i] = p16_qadd(q[i], PB(a));
        r[i] = rq_add(r[i], rq_posit(a));
        break;
      case 3: case 4:
        name = "p16_qsub";
        q[i] = p16_qsub(q[i], PB(a));
        r[i] = rq_add(r[i], rq_neg(rq_posit(a)));
        break;
      case 5: case 6: case 7: case 8:
        name = "p16_qmuladd";
        q[i] = p16_qmuladd(q[i], PB(a), PB(b));
        r[i] = rq_add(r[i], rq_product(a, b));
        break;
      case 9: case 10: case 11:
        name = "p16_qmulsub";
        q[i] = p16_qmulsub(q[i], PB(a), PB(b));
        r[i] = rq_add(r[i], rq_neg(rq_product(a, b)));
        break;
      case 12: case 13:
        name = "p16_qaddq";
        q[i] = p16_qaddq(q[i], q[1 - i]);
        r[i] = rq_add(r[i], r[1 - i]);
        break;
      case 14: case 15:
        name = "p16_qsubq";
        q[i] = p16_qsubq(q[i], q[1 - i]);
        r[i] = r[1 - i].nar ? r[1 - i] : rq_add(r[i], rq_neg(r[1 - i]));
        break;
      case 16:
        name = "p16_qneg";
        q[i] = p16_qneg(q[i]);
        if (!r[i].nar)
          r[i] = rq_neg(r[i]);
        break;
      case 17:
        name = "p16_qabs";
        q[i] = p16_qabs(q[i]);
        if (!r[i].nar && (r[i].w[8] >> 31))
          r[i] = rq_neg(r[i]);
        break;
      case 18: case 19: case 20: case 21:
        name = "p16_qaddq (doubling)";
        q[i] = p16_qaddq(q[i], q[i]);
        r[i] = rq_add(r[i], r[i]);
        break;
      default:
        name = "p16_ptoq";
        q[i] = p16_ptoq(PB(a));
        r[i] = rq_posit(a);
        break;
      }
      nar_seen += r[i].nar;
      checks += 2;
      if (!rq_matches(&r[i], q[i])) {
        snprintf(what, sizeof what, "%s (sequence %ld, step %d)", name, s,
                 k);
        checks--;
        expect_quire(what, q[i], r[i]);
      }
      if (p16_qtop(q[i]).v != rq_round(r[i])) {
        snprintf(what, sizeof what,
                 "p16_qtop after %s (sequence %ld, step %d)", name, s, k);
        checks--;
        expect_bits(what, p16_qtop(q[i]).v, rq_round(r[i]));
      }
      if (failures > 20)
        return;
    }
  }
  /* The sequences must reach NaR (by overflow or NaR inputs) often
     enough to test it, but not so often that little else is tested.  */
  checks++;
  if (nar_seen < steps / 50 || nar_seen > steps / 2) {
    failures++;
    printf("  FAIL sequences hit NaR in %ld of %ld steps\n", nar_seen, steps);
  }
}

/* ---------- Section 6.4 integer conversions ---------- */

static const struct {
  const char *name;
  int bits, is_signed;
} int_types[] = {
  { "i8", 8, 1 },  { "i16", 16, 1 }, { "i32", 32, 1 }, { "i64", 64, 1 },
  { "u8", 8, 0 },  { "u16", 16, 0 }, { "u32", 32, 0 }, { "u64", 64, 0 },
};
enum { N_INT_TYPES = sizeof int_types / sizeof int_types[0] };

/* Library posit -> integer, widened.  Signed results are sign-extended
   into an int64_t and then stored as its bits.  */
static uint64_t lib_to_int(int t, posit16_t a)
{
  switch (t) {
  case 0: return (uint64_t)(int64_t)p16_to_i8(a);
  case 1: return (uint64_t)(int64_t)p16_to_i16(a);
  case 2: return (uint64_t)(int64_t)p16_to_i32(a);
  case 3: return (uint64_t)p16_to_i64(a);
  case 4: return p16_to_u8(a);
  case 5: return p16_to_u16(a);
  case 6: return p16_to_u32(a);
  default: return p16_to_u64(a);
  }
}

/* x must be in the range of type t.  */
static uint16_t lib_from_int(int t, uint64_t x)
{
  switch (t) {
  case 0: return p16_from_i8((int8_t)(int64_t)x).v;
  case 1: return p16_from_i16((int16_t)(int64_t)x).v;
  case 2: return p16_from_i32((int32_t)(int64_t)x).v;
  case 3: return p16_from_i64((int64_t)x).v;
  case 4: return p16_from_u8((uint8_t)x).v;
  case 5: return p16_from_u16((uint16_t)x).v;
  case 6: return p16_from_u32((uint32_t)x).v;
  default: return p16_from_u64(x).v;
  }
}

/* The MSB-set pattern of type t, widened like lib_to_int.  */
static uint64_t int_msb(int t)
{
  int bits = int_types[t].bits;
  if (int_types[t].is_signed)
    return (uint64_t)(-(int64_t)((UINT64_C(1) << (bits - 1)) - 1) - 1);
  return UINT64_C(1) << (bits - 1);
}

/* Reference posit -> integer: round the exact double value to nearest,
   ties to even (rint in the default rounding mode), then range check.  */
static uint64_t ref_to_int(int t, uint16_t p)
{
  int bits = int_types[t].bits;
  double v = ref_value(p, 16), r, lo, hi;

  if (isnan(v))
    return int_msb(t);
  r = rint(v);
  if (int_types[t].is_signed) {
    lo = -ldexp(1.0, bits - 1);
    hi = ldexp(1.0, bits - 1) - 1; /* exact for bits <= 32; 2^63 is above
                                      every posit16 anyway */
  } else {
    lo = 0;
    hi = ldexp(1.0, bits) - 1;
  }
  if (r < lo || r > hi)
    return int_msb(t);
  if (r < 0)
    return (uint64_t)(int64_t)r;
  return (uint64_t)r;
}

/* Reference integer -> posit.  The magnitude is cut to 40 significant bits
   with the last bit set if anything was cut (round to odd), which keeps
   every comparison ref_round makes against 13-bit midpoints exact.  */
static uint16_t ref_from_int(int t, uint64_t x)
{
  int neg = int_types[t].is_signed && (int64_t)x < 0;
  uint64_t mag = neg ? 0 - x : x;
  int e = 0;
  double d;

  if (x == int_msb(t))
    return POSIT16_NAR_BITS;
  while (mag >> 40) {
    mag = (mag >> 1) | (mag & 1); /* sticky stays in bit 0 */
    e++;
  }
  d = ldexp((double)mag, e);
  return ref_round(neg ? -d : d);
}

static void check_from_int(int t, uint64_t x)
{
  uint16_t got = lib_from_int(t, x), want = ref_from_int(t, x);
  checks++;
  if (got != want) {
    failures++;
    if (failures < 30)
      printf("  FAIL p16_from_%s(%s%llu) = 0x%04X, expected 0x%04X\n",
             int_types[t].name,
             int_types[t].is_signed && (int64_t)x < 0 ? "-" : "",
             (unsigned long long)(int_types[t].is_signed && (int64_t)x < 0
                                      ? 0 - x : x),
             got, want);
  }
}

/* Is x in the range of type t?  x is a value as an int64_t (signed) or
   uint64_t (unsigned).  */
static int in_range(int t, uint64_t x, int negative)
{
  int bits = int_types[t].bits;
  if (int_types[t].is_signed) {
    int64_t v = (int64_t)x;
    if (bits == 64)
      return 1;
    return v >= -((int64_t)1 << (bits - 1))
           && v <= ((int64_t)1 << (bits - 1)) - 1;
  }
  return !negative && (bits == 64 || x <= (UINT64_C(1) << bits) - 1);
}

static void check_from_int_near(int t, uint64_t mag)
{
  for (int d = -1; d <= 1; d++)
    for (int sgn = 0; sgn < 2; sgn++) {
      uint64_t m = mag + (uint64_t)(int64_t)d, x = sgn ? 0 - m : m;
      if (int_types[t].is_signed && m > UINT64_C(0x8000000000000000))
        continue;
      if (!int_types[t].is_signed && sgn && m != 0)
        continue;
      if (in_range(t, x, sgn && m != 0))
        check_from_int(t, x);
    }
}

static void test_int_conversions(long n)
{
  uint64_t st = UINT64_C(0x1A7E6E25);
  const uint16_t NAR = POSIT16_NAR_BITS;

  section("Section 6.4 posit to integer, all posits");
  for (int t = 0; t < N_INT_TYPES; t++)
    for (uint32_t i = 0; i < 0x10000; i++) {
      uint64_t got = lib_to_int(t, PB(i)), want = ref_to_int(t, (uint16_t)i);
      checks++;
      if (got != want) {
        failures++;
        if (failures < 30)
          printf("  FAIL p16_to_%s(0x%04X) = 0x%llX, expected 0x%llX\n",
                 int_types[t].name, i, (unsigned long long)got,
                 (unsigned long long)want);
      }
    }

  section("Section 6.4 integer to posit");
  for (int t = 0; t < N_INT_TYPES; t++) {
    int bits = int_types[t].bits;
    if (bits <= 16) { /* every value */
      for (uint32_t i = 0; i < (UINT32_C(1) << bits); i++) {
        uint64_t x = i;
        if (int_types[t].is_signed && (i >> (bits - 1)))
          x = (uint64_t)((int64_t)i - ((int64_t)1 << bits));
        check_from_int(t, x);
      }
      continue;
    }
    /* Around every integer posit value and every integer midpoint.  */
    for (uint32_t u = 1; u < 0x8000; u++) {
      double v = pos_val[u], m = ref_value((u << 1) | 1, 17);
      if (v >= 1 && v == floor(v) && v < 0x1p63)
        check_from_int_near(t, (uint64_t)v);
      if (m >= 1 && m == floor(m) && m < 0x1p63)
        check_from_int_near(t, (uint64_t)m);
    }
    /* The ends of the range.  */
    check_from_int_near(t, 0);
    check_from_int_near(t, UINT64_C(1) << (bits - 1));
    check_from_int_near(t, (UINT64_C(1) << (bits - 1)) - 1);
    if (!int_types[t].is_signed)
      check_from_int_near(t, bits == 64 ? UINT64_MAX - 1
                                        : (UINT64_C(1) << bits) - 2);
    /* Random values with random bit lengths.  */
    for (long i = 0; i < n / 4; i++) {
      uint64_t r = sm_next(&st), len = 1 + sm_next(&st) % (uint64_t)bits;
      uint64_t x = len == 64 ? r : r & ((UINT64_C(1) << len) - 1);
      if (int_types[t].is_signed && bits < 64 && len == (uint64_t)bits)
        x = (uint64_t)((int64_t)(x << (64 - bits)) >> (64 - bits));
      else if (int_types[t].is_signed && (r >> 63) && bits < 64)
        x = 0 - x;
      check_from_int(t, x);
    }
  }

  section("Section 6.4 known values");
  expect_bits("p16_from_u8(128)", p16_from_u8(128).v, NAR);
  expect_bits("p16_from_i8(-128)", p16_from_i8(INT8_MIN).v, NAR);
  expect_bits("p16_from_i64(INT64_MIN)", p16_from_i64(INT64_MIN).v, NAR);
  expect_bits("p16_from_u64(2^63)",
              p16_from_u64(UINT64_C(1) << 63).v, NAR);
  expect_bits("p16_from_u64(UINT64_MAX)", p16_from_u64(UINT64_MAX).v,
              POSIT16_MAXPOS_BITS);
  expect_bits("p16_from_i64(INT64_MIN + 1)",
              p16_from_i64(INT64_MIN + 1).v, 0x8001);
  expect_bits("p16_from_i32(-1)", p16_from_i32(-1).v, P(-1));
  expect_bits("p16_from_u32(1000)", p16_from_u32(1000).v, P(1000));
  expect_bits("p16_from_i16(0)", p16_from_i16(0).v, POSIT16_ZERO_BITS);
  checks += 16;
  failures += p16_to_i32(PB(P(2.5))) != 2;
  failures += p16_to_i32(PB(P(3.5))) != 4;
  failures += p16_to_i32(PB(P(-2.5))) != -2;
  failures += p16_to_i32(PB(P(-0.25))) != 0;
  failures += p16_to_u8(PB(P(-0.25))) != 0;
  failures += p16_to_u8(PB(P(-1))) != 0x80;
  failures += p16_to_u8(PB(P(255))) != 255;
  failures += p16_to_u8(PB(P(256))) != 0x80;
  failures += p16_to_i8(PB(P(127))) != 127;
  failures += p16_to_i8(PB(P(128))) != INT8_MIN;
  failures += p16_to_i8(PB(P(-128))) != INT8_MIN;
  failures += p16_to_i16(PB(POSIT16_NAR_BITS)) != INT16_MIN;
  failures += p16_to_u16(PB(POSIT16_NAR_BITS)) != 0x8000;
  failures += p16_to_i64(PB(POSIT16_MAXPOS_BITS)) != INT64_C(1) << 56;
  failures += p16_to_i32(PB(POSIT16_MAXPOS_BITS)) != INT32_MIN;
  failures += p16_to_u64(PB(POSIT16_MINPOS_BITS)) != 0;
}

static void test_int_conversions_all(void)
{
  section("Section 6.4 all 32-bit integers to posit");
  for (uint64_t i = 0; i <= UINT32_MAX; i++) {
    check_from_int(6, i);
    check_from_int(2, (uint64_t)(int64_t)(int32_t)(uint32_t)i);
  }
}

/* ---------- Section 6.3 decimal strings ---------- */

/* Reference: a decimal with at most a few digits is never within 2^-53
   (relative) of a posit16 midpoint unless it is exactly on it, so
   strtod followed by ref_round rounds such strings correctly.  */
static uint16_t ref_parse_short(const char *s)
{
  return ref_round(strtod(s, NULL));
}

/* Significant digits in a formatted number.  */
static int sig_digits(const char *s)
{
  int n = 0, started = 0, trailing = 0;
  for (; *s && *s != 'e'; s++) {
    if (*s < '0' || *s > '9')
      continue;
    if (*s != '0')
      started = 1;
    if (!started)
      continue;
    n++;
    trailing = *s == '0' ? trailing + 1 : 0;
  }
  return n - trailing;
}

/* The reference shortest round-trip string's value and digit count:
   the nearest nd-digit decimal (printf rounds exactly, ties to even), or
   failing that its other neighbour, for the smallest nd that works.  */
static double ref_shortest(uint16_t p, int *ndigits, int *exp10)
{
  double x = fabs(ref_value(p, 16));
  char b[64];

  for (int nd = 1; nd <= 17; nd++) {
    double v, w, step;
    int e;
    snprintf(b, sizeof b, "%.*e", nd - 1, x);
    v = strtod(b, NULL);
    e = atoi(strchr(b, 'e') + 1);
    step = pow(10.0, e - nd + 1);
    if (ref_round(v) == p) {
      *ndigits = nd;
      *exp10 = e;
      return v;
    }
    /* the other neighbour, computed exactly as digits * 10^(e-nd+1) */
    {
      long long dig = llround(v / step) + (x > v ? 1 : -1);
      snprintf(b, sizeof b, "%llde%d", dig, e - nd + 1);
      w = strtod(b, NULL);
      if (ref_round(w) == p) {
        snprintf(b, sizeof b, "%.*e", nd - 1, w);
        *ndigits = nd;
        *exp10 = atoi(strchr(b, 'e') + 1);
        return w;
      }
    }
    (void)step;
  }
  *ndigits = 0;
  *exp10 = 0;
  return 0;
}

static void test_to_str(void)
{
  char b[64];
  long bad = 0;
  int longest = 0;

  section("Section 6.3 p16_to_str on all posits");
  for (uint32_t i = 0; i < 0x10000; i++) {
    uint16_t p = (uint16_t)i, back;
    bool valid;
    int len = p16_to_str(b, sizeof b, PB(p));

    checks++;
    if (len != (int)strlen(b) || len > 10) {
      failures++;
      printf("  FAIL p16_to_str(0x%04X) = \"%s\", length %d\n", p, b, len);
      continue;
    }
    if (len > longest)
      longest = len;
    back = p16_from_str(b, &valid).v;
    checks++;
    if (back != p || !valid) {
      failures++;
      printf("  FAIL p16_from_str(p16_to_str(0x%04X) = \"%s\") = 0x%04X\n",
             p, b, back);
      continue;
    }
    if (p == POSIT16_NAR_BITS || p == 0) {
      checks++;
      if (strcmp(b, p ? "NaR" : "0") != 0) {
        failures++;
        printf("  FAIL p16_to_str(0x%04X) = \"%s\"\n", p, b);
      }
      continue;
    }
    {
      int nd, e;
      double want = ref_shortest(p & 0x8000 ? (uint16_t)(0u - p) : p, &nd, &e);
      double got = fabs(strtod(b, NULL));
      int expo = strchr(b, 'e') != NULL;
      checks += 3;
      if (ref_parse_short(b) != p || got != want || sig_digits(b) != nd
          || expo != (e < -4 || e > 5) || ((p & 0x8000) != 0) != (b[0] == '-')) {
        failures++;
        if (bad++ < 10)
          printf("  FAIL p16_to_str(0x%04X) = \"%s\", expected the value "
                 "%.17g with %d digits\n", p, b, want, nd);
      }
    }
  }
  checks++;
  if (longest != 10) { /* such as "-1.044e+06" */
    failures++;
    printf("  FAIL longest string has %d characters, expected 10\n", longest);
  }

  /* snprintf conventions.  */
  {
    posit16_t x = PB(0x8001); /* "-7e+16" */
    char t[8] = "zzzzzzz";
    checks += 5;
    failures += p16_to_str(NULL, 0, x) != 6;
    failures += p16_to_str(t, 1, x) != 6 || t[0] != '\0' || t[1] != 'z';
    failures += p16_to_str(t, 4, x) != 6 || strcmp(t, "-7e") != 0;
    failures += p16_to_str(t, 7, x) != 6 || strcmp(t, "-7e+16") != 0;
    failures += p16_to_str(t, sizeof t, PB(P(0.1))) != 3
                || strcmp(t, "0.1") != 0;
  }
}

static void expect_parse(const char *s, uint16_t want, bool want_valid)
{
  bool valid = !want_valid;
  uint16_t got = p16_from_str(s, &valid).v;
  checks++;
  if (got != want || valid != want_valid) {
    failures++;
    if (failures < 40)
      printf("  FAIL p16_from_str(\"%.60s%s\") = 0x%04X (valid %d), "
             "expected 0x%04X (valid %d)\n", s, strlen(s) > 60 ? "..." : "",
             got, (int)valid, want, (int)want_valid);
  }
}

/* The exact decimal expansion of a double holding a short dyadic, as an
   integer digit string and a power of ten: value = digits * 10^*e.  */
static void exact_decimal(double v, char *digits, int *e)
{
  char b[128], *p = digits;
  int n;

  snprintf(b, sizeof b, "%.90e", v); /* exact: at most ~65 digits needed */
  *p++ = b[0];
  for (char *c = b + 2; *c != 'e'; c++)
    *p++ = *c;
  *p = '\0';
  *e = atoi(strchr(b, 'e') + 1) - 90;
  n = (int)strlen(digits);
  while (n > 1 && digits[n - 1] == '0') {
    digits[--n] = '\0';
    ++*e;
  }
}

static void test_from_str(long nrandom)
{
  static char big[12000];
  char digits[128], b[400];
  const uint16_t NAR = POSIT16_NAR_BITS, ONE = POSIT16_ONE_BITS,
                 MAXP = POSIT16_MAXPOS_BITS, MINP = POSIT16_MINPOS_BITS;
  uint64_t st = UINT64_C(0xDEC1AA1);
  int e;

  section("Section 6.3 p16_from_str syntax");
  {
    static const char *good[] = { "0", "-0", "+0", "007", "1.", ".5", "1e5",
                                  "+1.5e-3", "1E+20", "  42", "42  ",
                                  " \t\n\v\f\r1\r\n", "0.000", "00.00e00",
                                  "1e-0", "5e+003" };
    static const char *bad[] = { "", " ", ".", "+", "-", "e5", "1e", "1e+",
                                 "+-1", "1.2.3", "inf", "nan", "-NaR",
                                 "+NaR", "nar", "NAR", "NaR1", "0x1p3",
                                 "1,5", "1_000", "1.5abc", "1 2", "1e5.5",
                                 "--1", "1e--1", ". 5", "1 e5" };
    for (size_t i = 0; i < sizeof good / sizeof good[0]; i++)
      expect_parse(good[i], ref_parse_short(good[i]), true);
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++)
      expect_parse(bad[i], NAR, false);
    expect_parse("NaR", NAR, true);
    expect_parse("  NaR \n", NAR, true);
    checks++;
    failures += p16_from_str("2", NULL).v != P(2); /* valid may be NULL */
  }

  section("Section 6.3 p16_from_str range and long inputs");
  expect_parse("1e18", MAXP, true);
  expect_parse("-1e18", 0x8001, true);
  expect_parse("1e999999999999999999999", MAXP, true);
  expect_parse("1e-18", MINP, true);
  expect_parse("-1e-999999999999999999999", 0xFFFF, true);
  expect_parse("0e999999999999999999999", 0, true);
  expect_parse("72057594037927936", MAXP, true);
  expect_parse("1.3877787807814457e-17", MINP, true);
  /* "1" then 5000 zeros, scaled back to 1; and the same with the digit
     far after the point.  */
  strcpy(big, "1");
  memset(big + 1, '0', 5000);
  strcpy(big + 5001, "e-5000");
  expect_parse(big, ONE, true);
  big[5001] = '\0';
  expect_parse(big, MAXP, true);
  strcpy(big, "0.");
  memset(big + 2, '0', 5000);
  strcpy(big + 5002, "1e5001");
  expect_parse(big, ONE, true);
  big[5003] = '\0';
  expect_parse(big, MINP, true);

  section("Section 6.3 p16_from_str at every posit and midpoint");
  for (uint32_t u = 1; u < 0x7FFF; u++) {
    uint16_t lo = (uint16_t)u, hi = (uint16_t)(u + 1);
    uint16_t even = (lo & 1) ? hi : lo;
    int n;

    for (int sgn = 0; sgn < 2; sgn++) {
      const char *sign = sgn ? "-" : "";
#define S(x) (sgn ? (uint16_t)(0u - (x)) : (x))
      /* the posit itself, and just above it */
      exact_decimal(pos_val[u], digits, &e);
      snprintf(b, sizeof b, "%s%se%d", sign, digits, e);
      expect_parse(b, S(lo), true);
      snprintf(b, sizeof b, "%s%s0000000001e%d", sign, digits, e - 10);
      expect_parse(b, S(lo), true);
      /* the midpoint: a tie, then just above and just below it */
      exact_decimal(ref_value((u << 1) | 1, 17), digits, &e);
      snprintf(b, sizeof b, "%s%se%d", sign, digits, e);
      expect_parse(b, S(even), true);
      snprintf(b, sizeof b, "%s%s0000000001e%d", sign, digits, e - 10);
      expect_parse(b, S(hi), true);
      n = (int)strlen(digits);
      digits[n - 1]--; /* last digit is nonzero */
      snprintf(b, sizeof b, "%s%s9999999999e%d", sign, digits, e - 10);
      expect_parse(b, S(lo), true);
      digits[n - 1]++;
      /* far beyond the 100 kept digits: zeros keep the tie, a 1 breaks it */
      if (u % 64 == 0) {
        char z[260];
        memset(z, '0', 250);
        z[250] = '\0';
        snprintf(big, sizeof big, "%s%s%se%d", sign, digits, z, e - 250);
        expect_parse(big, S(even), true);
        snprintf(big, sizeof big, "%s%s%s1e%d", sign, digits, z, e - 251);
        expect_parse(big, S(hi), true);
      }
#undef S
    }
  }

  section("Section 6.3 p16_from_str random decimals");
  for (long i = 0; i < nrandom / 4; i++) {
    int nd = 1 + (int)(sm_next(&st) % 25), ex = (int)(sm_next(&st) % 60) - 35;
    int len = 0;
    double y;
    uint16_t want;
    if (sm_next(&st) & 1)
      b[len++] = '-';
    for (int k = 0; k < nd; k++) {
      if (k == 1 && (sm_next(&st) & 1))
        b[len++] = '.';
      b[len++] = (char)('0' + sm_next(&st) % 10);
    }
    snprintf(b + len, sizeof b - (size_t)len, "e%d", ex);
    y = strtod(b, NULL);
    want = ref_round(y);
    /* Skip the rare strings too close to a midpoint for strtod's double
       to decide; the midpoint tests above cover those exactly.  */
    if (ref_round(y * (1 + 0x1p-40)) != want
        || ref_round(y * (1 - 0x1p-40)) != want)
      continue;
    expect_parse(b, want, true);
  }
}

/* ---------- Section 6.5 long double ---------- */

/* Reference long double -> posit: posit values and midpoints are exact in
   long double, so comparing against them decides the rounding exactly.  */
static uint16_t ref_from_long_double(long double x)
{
  uint16_t u;
  uint32_t lo = 1, hi = 0x7FFF;
  long double a, v;
  int neg;

  if (isnan(x) || isinf(x))
    return POSIT16_NAR_BITS;
  if (x == 0)
    return POSIT16_ZERO_BITS;
  neg = x < 0;
  a = neg ? -x : x;
  if (a >= pos_val[0x7FFF])
    u = POSIT16_MAXPOS_BITS;
  else if (a <= pos_val[1])
    u = POSIT16_MINPOS_BITS;
  else {
    while (hi - lo > 1) {
      uint32_t mid = (lo + hi) / 2;
      if ((long double)pos_val[mid] <= a)
        lo = mid;
      else
        hi = mid;
    }
    u = (uint16_t)lo;
    v = (long double)ref_value(((uint32_t)u << 1) | 1, 17);
    if ((long double)pos_val[u] != a && (a > v || (a == v && (u & 1))))
      u++;
  }
  return neg ? (uint16_t)(0u - u) : u;
}

static void check_from_ld(long double x)
{
  uint16_t got = p16_from_long_double(x).v, want = ref_from_long_double(x);
  checks++;
  if (got != want) {
    failures++;
    if (failures < 30)
      printf("  FAIL p16_from_long_double(%.25Lg) = 0x%04X, expected 0x%04X\n",
             x, got, want);
  }
}

/* At, and one long double ulp either side of, every posit and midpoint.  */
static void check_from_ld_boundaries(void)
{
  for (uint32_t u = 1; u < 0x8000; u++) {
    long double pts[2];
    pts[0] = pos_val[u];
    pts[1] = u < 0x7FFF ? (long double)ref_value((u << 1) | 1, 17) : 0;
    for (int k = 0; k < 2; k++) {
      long double x = pts[k];
      if (x == 0)
        continue;
      for (int sgn = 0; sgn < 2; sgn++) {
        long double y = sgn ? -x : x;
        check_from_ld(y);
        check_from_ld(nextafterl(y, HUGE_VALL));
        check_from_ld(nextafterl(y, -HUGE_VALL));
      }
    }
  }
}

static void test_long_double(long n)
{
  uint64_t st = UINT64_C(0x10D0B1E);

  section("Section 6.5 posit to long double, all posits");
  for (uint32_t i = 0; i < 0x10000; i++) {
    long double got = p16_to_long_double(PB(i));
    double want = ref_value(i, 16);
    checks++;
    if (i == POSIT16_NAR_BITS ? !(isnan(got) && !signbit(got))
                              : got != (long double)want
                                    || (i == 0 && signbit(got))) {
      failures++;
      printf("  FAIL p16_to_long_double(0x%04X) = %.25Lg\n", i, got);
    }
  }

  section("Section 6.5 long double to posit");
  checks++;
  failures += LDBL_MANT_DIG < DBL_MANT_DIG; /* C guarantees this */
  check_from_ld_boundaries();
  check_from_ld(0.0L);
  check_from_ld(-0.0L);
  check_from_ld(HUGE_VALL);
  check_from_ld(-HUGE_VALL);
  check_from_ld(NAN);
  check_from_ld(LDBL_MAX);
  check_from_ld(-LDBL_MAX);
  check_from_ld(LDBL_MIN);
  check_from_ld(nextafterl(0.0L, 1.0L)); /* smallest subnormal */
  check_from_ld(-nextafterl(0.0L, 1.0L));
  if (LDBL_MAX_EXP > 2000) { /* beyond the range of double */
    check_from_ld(ldexpl(1.0L, 2000));
    check_from_ld(ldexpl(1.0L, -2000));
  }
  expect_bits("p16_from_long_double(-0.0L)",
              p16_from_long_double(-0.0L).v, POSIT16_ZERO_BITS);
  expect_bits("p16_from_long_double(NaN)", p16_from_long_double(NAN).v,
              POSIT16_NAR_BITS);
  expect_bits("p16_from_long_double(LDBL_MAX)",
              p16_from_long_double(LDBL_MAX).v, POSIT16_MAXPOS_BITS);
  /* Random significands of LDBL_MANT_DIG bits, scales around the posit
     range.  */
  for (long i = 0; i < n; i++) {
    uint64_t r = sm_next(&st), r2 = sm_next(&st);
    long double m = ldexpl((long double)(r >> 1), -63); /* [0, 1) */
    if (LDBL_MANT_DIG > 64)
      m += ldexpl((long double)(r2 >> 16), -63 - 48);
    m = ldexpl(m, (int)(r2 % 140) - 70);
    check_from_ld((r2 >> 8) & 1 ? -m : m);
  }

  section("Section 6.5 long double to posit in other rounding modes");
  {
    static const int modes[] = {
#ifdef FE_UPWARD
      FE_UPWARD,
#endif
#ifdef FE_DOWNWARD
      FE_DOWNWARD,
#endif
#ifdef FE_TOWARDZERO
      FE_TOWARDZERO,
#endif
      FE_TONEAREST
    };
    int saved = fegetround();
    for (size_t m = 0; m + 1 < sizeof modes / sizeof modes[0]; m++) {
      long f0 = failures;
      if (fesetround(modes[m]) != 0)
        continue;
      for (uint32_t u = 1; u < 0x7FFF; u++) {
        long double v = (long double)ref_value((u << 1) | 1, 17);
        uint16_t lo = (uint16_t)u, hi = (uint16_t)(u + 1);
        checks += 3;
        failures += p16_from_long_double(v).v != ((lo & 1) ? hi : lo);
        failures += p16_from_long_double(nextafterl(v, HUGE_VALL)).v != hi;
        failures += p16_from_long_double(nextafterl(v, 0)).v != lo;
      }
      fesetround(saved);
      if (failures != f0)
        printf("  FAIL p16_from_long_double differs in rounding mode %d\n",
               modes[m]);
    }
    fesetround(saved);
  }
}

int main(int argc, char **argv)
{
  long nrandom = 1000000;
  int exhaustive = 0;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--dump") == 0 && i + 1 < argc)
      return dump_fn(argv[i + 1]);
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
  test_basic_known();
  test_basic_all();
  test_compare(nrandom);
  test_elementary_known();
  test_more_known();
  test_elementary_all();
  test_elementary_rounding_modes();
  test_to_ieee();
  test_from_ieee_known();
  test_from_ieee_boundaries();
  test_from_ieee_random(nrandom);
  test_long_double(nrandom);
  test_quire_known();
  test_quire_all_posits();
  test_quire_pairs(nrandom);
  test_quire_sequences(nrandom / 20);
  test_int_conversions(nrandom);
  test_to_str();
  test_from_str(nrandom);
  if (exhaustive) {
    test_int_conversions_all();
    test_quire_all_pairs();
    test_all_pairs();
    test_all_floats();
    test_compare_all_pairs();
  }

  if (failures) {
    printf("FAILED: %ld of %ld checks\n", failures, checks);
    return EXIT_FAILURE;
  }
  printf("PASSED: %ld checks\n", checks);
  return EXIT_SUCCESS;
}
