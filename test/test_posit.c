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

   The Section 5.5 elementary functions are checked on every input against
   hashes of correctly rounded results computed with MPFR by
   tools/gen_elementary.py.

   Usage: test_posit [random-cases] [--exhaustive]
          test_posit --dump-elementary  */

#include <fenv.h>
#include <float.h>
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

static uint64_t fnv1a64_results(posit16_t (*fn)(posit16_t))
{
  uint64_t h = UINT64_C(0xCBF29CE484222325);
  for (uint32_t i = 0; i < 0x10000; i++) {
    posit16_t x = { .v = (uint16_t)i };
    uint16_t r = fn(x).v;
    h = (h ^ (r & 0xFF)) * UINT64_C(0x100000001B3);
    h = (h ^ (r >> 8)) * UINT64_C(0x100000001B3);
  }
  return h;
}

static void check_elementary_hashes(const char *mode)
{
  for (int i = 0; i < N_ELEM; i++) {
    uint64_t got = fnv1a64_results(elem_fns[i].fn);
    checks++;
    if (strcmp(elem_fns[i].name, elem_expected[i].name) != 0
        || got != elem_expected[i].hash) {
      failures++;
      printf("  FAIL p16_%s%s: results differ from the MPFR reference "
             "(run: make check-elementary)\n",
             elem_fns[i].name, mode);
    }
  }
}

static void test_elementary_all(void)
{
  section("elementary functions (all posits, against MPFR hashes)");
  checks++;
  if (N_ELEM != sizeof elem_expected / sizeof elem_expected[0]) {
    failures++;
    printf("  FAIL elementary_expected.inc has %zu entries, expected %d\n",
           sizeof elem_expected / sizeof elem_expected[0], (int)N_ELEM);
    return;
  }
  check_elementary_hashes("");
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
    check_elementary_hashes(modes[m].name);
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

/* For tools/gen_elementary.py --check: every result of every function.  */
static void dump_elementary(void)
{
  for (int i = 0; i < N_ELEM; i++)
    for (uint32_t j = 0; j < 0x10000; j++) {
      posit16_t x = { .v = (uint16_t)j };
      printf("%s %04X %04X\n", elem_fns[i].name, (unsigned)j,
             elem_fns[i].fn(x).v);
    }
}

int main(int argc, char **argv)
{
  long nrandom = 1000000;
  int exhaustive = 0;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--dump-elementary") == 0) {
      dump_elementary();
      return EXIT_SUCCESS;
    }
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
  test_elementary_all();
  test_elementary_rounding_modes();
  test_to_ieee();
  test_from_ieee_known();
  test_from_ieee_boundaries();
  test_from_ieee_random(nrandom);
  if (exhaustive) {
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
