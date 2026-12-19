/* Unit tests for posit8.

   posit8 has 256 values, so almost everything is tested exhaustively:
   every operand pair for the arithmetic and comparisons, every triple
   for fmm, every input of every elementary function (in all four IEEE
   rounding modes), every posit16 for the conversions between precisions,
   every 8- and 16-bit integer.  Results are checked against a reference
   that is independent of posit.c:

   - Posits are decoded with a direct reading of the standard's Section
     3.3 formula, applied to the raw bits (negative posits included), into
     exact doubles.  posit8 values and their 9-bit midpoints have at most
     5 significant bits, so sums, products and the comparisons below are
     exact in double.
   - Exact results are rounded by comparing them with posit values and
     with the 9-bit midpoint posits: the Section 4.1 rounding algorithm.
     Quotients x / y are compared as x against m * y.  Quire contents and
     decimal strings are compared exactly with a small bignum.
   - The functions of Sections 5.5 to 5.8 are checked against correctly
     rounded results computed with MPFR by tools/gen_elementary8.py
     (test/elementary8_expected.inc), input by input.

   Usage: test_posit8 [random-cases]  */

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

#define NAR 0x80u
#define MAXPOS 0x7Fu

static posit8_t PB(unsigned bits)
{
  posit8_t p;
  p.v = (uint8_t)bits;
  return p;
}

static unsigned neg8(unsigned p)
{
  return (0u - p) & 0xFF;
}

static void section(const char *name)
{
  printf("%s\n", name);
}

static void expect_u(const char *what, uint64_t a, uint64_t b, uint64_t got,
                     uint64_t want)
{
  checks++;
  if (got != want) {
    failures++;
    if (failures <= 50)
      printf("  FAIL %s(0x%02llX, 0x%02llX) = 0x%02llX, expected 0x%02llX\n",
             what, (unsigned long long)a, (unsigned long long)b,
             (unsigned long long)got, (unsigned long long)want);
  }
}

static uint64_t rng_state = UINT64_C(0x8BADF00D12345678);

static uint64_t rnd(void)
{
  uint64_t z = (rng_state += UINT64_C(0x9E3779B97F4A7C15));
  z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
  return z ^ (z >> 31);
}

/* ---------- Reference posit decoding (Section 3.3) ---------- */

/* The n-bit posit (n <= 16), read with the standard's formula
   p = ((1 - 3s) + f) * 2^((1 - 2s)(4r + e + s)) straight from the raw
   bits.  NAN for NaR.  */
static double ref_value(unsigned bits, int n)
{
  unsigned mask = (1u << n) - 1;
  int s, k = 0, r, e = 0, m = 0, i;
  int rest[16];
  double f = 0;

  bits &= mask;
  if ((bits & (mask >> 1)) == 0)
    return bits == 0 ? 0.0 : NAN;
  s = (int)(bits >> (n - 1));
  for (i = 0; i < n - 1; i++)
    rest[i] = (int)((bits >> (n - 2 - i)) & 1);
  while (k < n - 1 && rest[k] == rest[0])
    k++;
  r = rest[0] ? k - 1 : -k;
  i = k + 1;
  for (int j = 0; j < 2; j++, i++)
    e = 2 * e + (i < n - 1 ? rest[i] : 0);
  for (; i < n - 1; i++, m++)
    f = 2 * f + rest[i];
  return ldexp((1 - 3 * s) + ldexp(f, -m), (1 - 2 * s) * (4 * r + e + s));
}

static double VAL[256]; /* value of each posit8; VAL[NAR] is NAN */
static double MID[128]; /* MID[u]: midpoint between u and u + 1, 0 < u < 127 */

static void init_tables(void)
{
  for (unsigned u = 0; u < 256; u++)
    VAL[u] = ref_value(u, 8);
  for (unsigned u = 1; u < MAXPOS; u++)
    MID[u] = ref_value((u << 1) | 1, 9);
}

/* (-1)^sign * num / den rounded per Section 4.1, num and den > 0, where
   v * den and m * den are exact in double for every posit value v and
   midpoint m (true when den has at most 48 significant bits).  */
static unsigned ref_round_q(int sign, double num, double den)
{
  unsigned lo = 1, hi = MAXPOS, u;

  if (num < VAL[1] * den) {
    u = 1; /* below minPos: never rounds to zero */
  } else if (num >= VAL[MAXPOS] * den) {
    u = MAXPOS;
  } else {
    while (hi - lo > 1) { /* VAL[lo] den <= num < VAL[hi] den */
      unsigned mid = (lo + hi) / 2;
      if (VAL[mid] * den <= num)
        lo = mid;
      else
        hi = mid;
    }
    u = lo;
    if (VAL[u] * den != num) {
      double m = MID[u] * den;
      if (num > m || (num == m && (u & 1)))
        u++;
    }
  }
  return sign ? neg8(u) : u;
}

/* An exact double (any value) rounded per Section 4.1.  */
static unsigned ref_round(double x)
{
  if (isnan(x) || isinf(x))
    return NAR;
  if (x == 0)
    return 0;
  if (fabs(x) >= 0x1p25)
    return x > 0 ? MAXPOS : neg8(MAXPOS);
  if (fabs(x) < 0x1p-40) /* far below minPos; keeps den * v exact */
    return x > 0 ? 1 : neg8(1);
  return ref_round_q(x < 0, fabs(x), 1.0);
}

static unsigned ref_add(unsigned a, unsigned b)
{
  if (a == NAR || b == NAR)
    return NAR;
  return ref_round(VAL[a] + VAL[b]); /* exact: 4-bit significands, 2^+-24 */
}

static unsigned ref_mul(unsigned a, unsigned b)
{
  if (a == NAR || b == NAR)
    return NAR;
  return ref_round(VAL[a] * VAL[b]);
}

static unsigned ref_div(unsigned a, unsigned b)
{
  if (a == NAR || b == NAR || b == 0)
    return NAR;
  if (a == 0)
    return 0;
  return ref_round_q((VAL[a] < 0) != (VAL[b] < 0), fabs(VAL[a]),
                     fabs(VAL[b]));
}

static unsigned ref_fmm(unsigned a, unsigned b, unsigned c)
{
  if (a == NAR || b == NAR || c == NAR)
    return NAR;
  return ref_round(VAL[a] * VAL[b] * VAL[c]); /* 12 bits: exact */
}

/* ---------- Tests ---------- */

static void test_reference(void)
{
  section("reference decoder sanity");
  expect_u("ref minPos", 1, 0, VAL[1] == 0x1p-24, 1);
  expect_u("ref maxPos", MAXPOS, 0, VAL[MAXPOS] == 0x1p24, 1);
  expect_u("ref one", 0x40, 0, VAL[0x40] == 1.0, 1);
  expect_u("ref 2^-20", 2, 0, VAL[2] == 0x1p-20, 1);
  expect_u("ref 2^20", 0x7E, 0, VAL[0x7E] == 0x1p20, 1);
  expect_u("ref 1+1/8", 0x41, 0, VAL[0x41] == 1.125, 1);
  expect_u("ref -minPos", 0xFF, 0, VAL[0xFF] == -0x1p-24, 1);
  expect_u("ref mid(1)", 1, 0, MID[1] == 0x1p-22, 1);
  for (unsigned p = 1; p < 256; p++) {
    if (p == NAR)
      continue;
    expect_u("ref symmetry", p, 0, VAL[p] == -VAL[neg8(p)], 1);
    if (p < MAXPOS) {
      expect_u("ref monotonic", p, 0,
               VAL[p] < MID[p] && MID[p] < VAL[p + 1], 1);
    }
  }
}

static void test_arithmetic(void)
{
  section("arithmetic on all pairs");
  for (unsigned a = 0; a < 256; a++)
    for (unsigned b = 0; b < 256; b++) {
      expect_u("p8_add", a, b, p8_add(PB(a), PB(b)).v, ref_add(a, b));
      expect_u("p8_sub", a, b, p8_sub(PB(a), PB(b)).v, ref_add(a, neg8(b)));
      expect_u("p8_mul", a, b, p8_mul(PB(a), PB(b)).v, ref_mul(a, b));
      expect_u("p8_div", a, b, p8_div(PB(a), PB(b)).v, ref_div(a, b));
    }
}

static void test_fmm(void)
{
  section("fmm on all triples");
  for (unsigned a = 0; a < 256; a++)
    for (unsigned b = 0; b < 256; b++)
      for (unsigned c = 0; c < 256; c++) {
        unsigned got = p8_fmm(PB(a), PB(b), PB(c)).v;
        unsigned want = ref_fmm(a, b, c);
        checks++;
        if (got != want) {
          failures++;
          if (failures <= 50)
            printf("  FAIL p8_fmm(0x%02X, 0x%02X, 0x%02X) = 0x%02X, "
                   "expected 0x%02X\n", a, b, c, got, want);
        }
      }
}

static double ref_nearest(double x)
{
  double f = floor(x), d = x - f;
  if (d > 0.5 || (d == 0.5 && fmod(f, 2.0) != 0))
    return f + 1;
  return f;
}

static void test_basic(void)
{
  section("Section 5.2 basic functions and 5.3 comparisons, all inputs");
  for (unsigned a = 0; a < 256; a++) {
    double x = VAL[a];
    int isnar = a == NAR;
    expect_u("p8_neg", a, 0, p8_neg(PB(a)).v, neg8(a));
    expect_u("p8_abs", a, 0, p8_abs(PB(a)).v, (a & 0x80) ? neg8(a) : a);
    expect_u("p8_sign", a, 0, p8_sign(PB(a)).v,
             isnar ? NAR : x > 0 ? 0x40 : x < 0 ? 0xC0 : 0);
    expect_u("p8_nearest", a, 0, p8_nearest(PB(a)).v,
             isnar ? NAR : ref_round(ref_nearest(x)));
    expect_u("p8_ceil", a, 0, p8_ceil(PB(a)).v,
             isnar ? NAR : ref_round(ceil(x)));
    expect_u("p8_floor", a, 0, p8_floor(PB(a)).v,
             isnar ? NAR : ref_round(floor(x)));
    expect_u("p8_next", a, 0, p8_next(PB(a)).v, (a + 1) & 0xFF);
    expect_u("p8_prior", a, 0, p8_prior(PB(a)).v, (a - 1) & 0xFF);
    /* Rounding to an integer is exact: pIntMax = 16 and every posit8
       of magnitude 8 or more is an integer.  */
    if (!isnar)
      expect_u("p8_nearest exact", a, 0,
               VAL[p8_nearest(PB(a)).v] == ref_nearest(x), 1);
    for (unsigned b = 0; b < 256; b++) {
      double y = VAL[b];
      int c;
      if (a == NAR || b == NAR)
        c = (a == NAR) && (b == NAR) ? 0 : (a == NAR ? -1 : 1);
      else
        c = x < y ? -1 : x > y ? 1 : 0;
      checks++;
      if (p8_cmpeq(PB(a), PB(b)) != (c == 0)
          || p8_cmpneq(PB(a), PB(b)) != (c != 0)
          || p8_cmplt(PB(a), PB(b)) != (c < 0)
          || p8_cmple(PB(a), PB(b)) != (c <= 0)
          || p8_cmpgt(PB(a), PB(b)) != (c > 0)
          || p8_cmpge(PB(a), PB(b)) != (c >= 0)) {
        failures++;
        printf("  FAIL comparison of 0x%02X and 0x%02X\n", a, b);
      }
    }
  }
}

/* ---------- 6.1 conversions between precisions ---------- */

static void test_precision(long n)
{
  section("Section 6.1 conversions with posit16 and posit32");
  for (unsigned a = 0; a < 256; a++) {
    posit8_t p = PB(a);
    expect_u("p8_to_p16", a, 0, p8_to_p16(p).v, (uint64_t)a << 8);
    expect_u("p16_from_p8", a, 0, p16_from_p8(p).v, (uint64_t)a << 8);
    expect_u("p8_to_p32", a, 0, p8_to_p32(p).v, (uint64_t)a << 24);
    expect_u("p32_from_p8", a, 0, p32_from_p8(p).v, (uint64_t)a << 24);
    expect_u("p16_to_p8 round trip", a, 0, p16_to_p8(p8_to_p16(p)).v, a);
    expect_u("p32_to_p8 round trip", a, 0, p32_to_p8(p8_to_p32(p)).v, a);
    if (a != NAR)
      expect_u("p8_to_p16 value", a, 0,
               p16_to_double(p8_to_p16(p)) == VAL[a], 1);
  }
  /* Every posit16: the value is exact in double.  */
  for (unsigned b = 0; b < 0x10000; b++) {
    posit16_t p = { .v = (uint16_t)b };
    unsigned want = b == 0x8000 ? NAR : ref_round(p16_to_double(p));
    expect_u("p16_to_p8", b, 0, p16_to_p8(p).v, want);
    expect_u("p8_from_p16", b, 0, p8_from_p16(p).v, want);
  }
  /* posit32: at and next to every posit8 midpoint, and random.  */
  for (unsigned u = 0; u < 256; u++) {
    uint32_t m = ((uint32_t)u << 24) | 0x800000;
    for (int d = -2; d <= 2; d++) {
      uint32_t a = m + (uint32_t)d;
      posit32_t p = { .v = a };
      unsigned want = a == 0x80000000u ? NAR : ref_round(p32_to_double(p));
      expect_u("p32_to_p8", a, 0, p32_to_p8(p).v, want);
      expect_u("p8_from_p32", a, 0, p8_from_p32(p).v, want);
    }
  }
  for (long i = 0; i < n; i++) {
    posit32_t p = { .v = (uint32_t)rnd() };
    unsigned want = p.v == 0x80000000u ? NAR : ref_round(p32_to_double(p));
    expect_u("p32_to_p8", p.v, 0, p32_to_p8(p).v, want);
  }
}

struct tb_s;
static unsigned ref_round_tb(int sign, const struct tb_s *mag, int e);

/* ---------- 6.5 float, double and long double ---------- */

static uint64_t dbits(double d)
{
  uint64_t b;
  memcpy(&b, &d, sizeof b);
  return b;
}

static uint32_t fbits(float f)
{
  uint32_t b;
  memcpy(&b, &f, sizeof b);
  return b;
}

static void check_from_double(double x)
{
  expect_u("p8_from_double", dbits(x), 0, p8_from_double(x).v, ref_round(x));
}

static void check_from_float(float x)
{
  expect_u("p8_from_float", fbits(x), 0, p8_from_float(x).v,
           ref_round((double)x));
}


static unsigned ref_from_ld(long double x);

static void check_from_ld(long double x)
{
  expect_u("p8_from_long_double", dbits((double)x), 0,
           p8_from_long_double(x).v, ref_from_ld(x));
}

static void test_ieee(long n)
{
  static const int modes[] = {
    FE_TONEAREST,
#ifdef FE_UPWARD
    FE_UPWARD,
#endif
#ifdef FE_DOWNWARD
    FE_DOWNWARD,
#endif
#ifdef FE_TOWARDZERO
    FE_TOWARDZERO,
#endif
  };

  section("Section 6.5 float, double and long double");
  for (size_t m = 0; m < sizeof modes / sizeof modes[0]; m++) {
    if (fesetround(modes[m]) != 0)
      continue;
    for (unsigned a = 0; a < 256; a++) {
      if (a == NAR) {
        expect_u("p8_to_float(NaR)", a, m, fbits(p8_to_float(PB(a))),
                 0x7FC00000);
        expect_u("p8_to_double(NaR)", a, m, dbits(p8_to_double(PB(a))),
                 UINT64_C(0x7FF8000000000000));
        checks++;
        if (!isnan(p8_to_long_double(PB(a)))) {
          failures++;
          printf("  FAIL p8_to_long_double(NaR)\n");
        }
        continue;
      }
      expect_u("p8_to_double", a, m, dbits(p8_to_double(PB(a))),
               dbits(VAL[a] + 0.0));
      expect_u("p8_to_float", a, m, fbits(p8_to_float(PB(a))),
               fbits((float)VAL[a] + 0.0f));
      expect_u("p8_to_long_double", a, m,
               p8_to_long_double(PB(a)) == (long double)VAL[a], 1);
    }
    fesetround(FE_TONEAREST);
  }
  {
    static const double sp[] = { 0.0, -0.0, 1.0, -1.0, 0x1p24, 0x1p25,
                                 0x1p-24, 0x1p-25, 0x1p-22, 0x1p-23,
                                 1e300, -1e300, 1e-300, 4.9e-324, DBL_MAX,
                                 DBL_MIN, 0x1p22, 0x1p23, 3.0e7 };
    for (size_t i = 0; i < sizeof sp / sizeof sp[0]; i++) {
      check_from_double(sp[i]);
      check_from_float((float)sp[i]);
      check_from_ld(sp[i]);
    }
    expect_u("p8_from_double(inf)", 0, 0, p8_from_double(INFINITY).v, NAR);
    expect_u("p8_from_double(nan)", 0, 0, p8_from_double(NAN).v, NAR);
    expect_u("p8_from_float(-inf)", 0, 0, p8_from_float(-INFINITY).v, NAR);
    expect_u("p8_from_long_double(nan)", 0, 0,
             p8_from_long_double((long double)NAN).v, NAR);
  }
  /* At and next to every posit and midpoint.  */
  for (unsigned u = 1; u <= MAXPOS; u++) {
    double pts[2] = { VAL[u], u < MAXPOS ? MID[u] : VAL[u] };
    for (int k = 0; k < 2; k++) {
      double x = pts[k];
      float fx = (float)x;
      long double lx = (long double)x;
      for (int s = 0; s < 2; s++) {
        double sx = s ? -x : x;
        check_from_double(sx);
        check_from_double(nextafter(sx, 0));
        check_from_double(nextafter(sx, s ? -INFINITY : INFINITY));
        check_from_float(s ? -fx : fx);
        check_from_float(nextafterf(s ? -fx : fx, 0));
        check_from_float(nextafterf(s ? -fx : fx, s ? -INFINITY : INFINITY));
        check_from_ld(s ? -lx : lx);
        check_from_ld(nextafterl(s ? -lx : lx, 0));
        check_from_ld(nextafterl(s ? -lx : lx, s ? -INFINITY : INFINITY));
      }
    }
  }
  for (long i = 0; i < n; i++) {
    uint64_t r = rnd();
    double d;
    float f;
    uint32_t r32 = (uint32_t)r;
    memcpy(&d, &r, sizeof d);
    memcpy(&f, &r32, sizeof f);
    check_from_double(d);
    check_from_float(f);
    /* Doubles of moderate magnitude, with random low bits.  */
    check_from_double(ldexp((double)(r >> 11), (int)((r >> 3) % 64) - 80));
  }
}

/* ---------- 6.4 integer conversions ---------- */

static const struct {
  const char *name;
  int bits, is_signed;
} int_types[] = {
  { "i8", 8, 1 }, { "i16", 16, 1 }, { "i32", 32, 1 }, { "i64", 64, 1 },
  { "u8", 8, 0 }, { "u16", 16, 0 }, { "u32", 32, 0 }, { "u64", 64, 0 },
};

static uint64_t type_mask(int t)
{
  int b = int_types[t].bits;
  return b == 64 ? UINT64_MAX : (UINT64_C(1) << b) - 1;
}

static uint64_t lib_to_int(int t, posit8_t a)
{
  switch (t) {
  case 0: return (uint64_t)(int64_t)p8_to_i8(a) & 0xFF;
  case 1: return (uint64_t)(int64_t)p8_to_i16(a) & 0xFFFF;
  case 2: return (uint64_t)(int64_t)p8_to_i32(a) & 0xFFFFFFFF;
  case 3: return (uint64_t)p8_to_i64(a);
  case 4: return p8_to_u8(a);
  case 5: return p8_to_u16(a);
  case 6: return p8_to_u32(a);
  default: return p8_to_u64(a);
  }
}

static unsigned lib_from_int(int t, uint64_t x)
{
  switch (t) {
  case 0: return p8_from_i8((int8_t)(uint8_t)x).v;
  case 1: return p8_from_i16((int16_t)(uint16_t)x).v;
  case 2: return p8_from_i32((int32_t)(uint32_t)x).v;
  case 3: return p8_from_i64((int64_t)x).v;
  case 4: return p8_from_u8((uint8_t)x).v;
  case 5: return p8_from_u16((uint16_t)x).v;
  case 6: return p8_from_u32((uint32_t)x).v;
  default: return p8_from_u64(x).v;
  }
}

static uint64_t ref_to_int(int t, unsigned p)
{
  int b = int_types[t].bits;
  uint64_t msb = UINT64_C(1) << (b - 1);
  double r;
  if (p == NAR)
    return msb;
  r = ref_nearest(VAL[p]);
  if (int_types[t].is_signed) {
    if (r < -ldexp(1.0, b - 1) || r >= ldexp(1.0, b - 1))
      return msb;
    return (uint64_t)(int64_t)r & type_mask(t);
  }
  if (r < 0 || r >= ldexp(1.0, b))
    return msb;
  return (uint64_t)r;
}

static unsigned ref_from_int(int t, uint64_t x)
{
  int b = int_types[t].bits;
  uint64_t msb = UINT64_C(1) << (b - 1), mag;
  int neg = 0;
  x &= type_mask(t);
  if (x == msb)
    return NAR;
  mag = x;
  if (int_types[t].is_signed && (x & msb)) {
    mag = (0 - x) & type_mask(t);
    neg = 1;
  }
  if (mag == 0)
    return 0;
  if (mag >= (UINT64_C(1) << 25))
    return neg ? neg8(MAXPOS) : MAXPOS;
  return ref_round_q(neg, (double)mag, 1.0); /* exact below 2^25 */
}

static void check_from_int(int t, uint64_t x)
{
  x &= type_mask(t);
  expect_u("p8_from_int", x, (uint64_t)t, lib_from_int(t, x),
           ref_from_int(t, x));
}

static void test_int_conversions(long n)
{
  section("Section 6.4 integer conversions");
  for (int t = 0; t < 8; t++) {
    for (unsigned a = 0; a < 256; a++)
      expect_u("p8_to_int", a, (uint64_t)t, lib_to_int(t, PB(a)),
               ref_to_int(t, a));
    if (int_types[t].bits <= 16) {
      for (uint64_t x = 0; x <= type_mask(t); x++)
        check_from_int(t, x);
      continue;
    }
    for (uint64_t x = 0; x < 70000; x++) {
      check_from_int(t, x);
      check_from_int(t, 0 - x);
    }
    for (int k = 16; k < 64; k++)
      for (int d = -2; d <= 2; d++) {
        uint64_t x = (UINT64_C(1) << k) + (uint64_t)(int64_t)d;
        check_from_int(t, x);
        check_from_int(t, 0 - x);
        check_from_int(t, x + (x >> 1)); /* near the midpoints */
        check_from_int(t, x + (x >> 2));
      }
    check_from_int(t, UINT64_MAX);
    check_from_int(t, UINT64_C(1) << 63);
    for (long i = 0; i < n / 8; i++) {
      uint64_t r = rnd();
      check_from_int(t, r >> (r & 63));
    }
  }
}

/* ---------- A small bignum for exact decimal and quire comparisons ---------- */

#define TB_LIMBS 24

typedef struct tb_s {
  uint32_t w[TB_LIMBS];
  int n;
} tb;

static void tb_norm(tb *a)
{
  while (a->n > 0 && a->w[a->n - 1] == 0)
    a->n--;
}

static void tb_set(tb *a, uint64_t x)
{
  memset(a, 0, sizeof *a);
  a->w[0] = (uint32_t)x;
  a->w[1] = (uint32_t)(x >> 32);
  a->n = 2;
  tb_norm(a);
}

static void tb_mul32(tb *a, uint32_t m)
{
  uint64_t c = 0;
  for (int i = 0; i < a->n; i++) {
    c += (uint64_t)a->w[i] * m;
    a->w[i] = (uint32_t)c;
    c >>= 32;
  }
  if (c) {
    if (a->n >= TB_LIMBS) {
      printf("tb overflow\n");
      exit(2);
    }
    a->w[a->n++] = (uint32_t)c;
  }
}

static void tb_add_small(tb *a, uint32_t v)
{
  uint64_t c = v;
  for (int i = 0; c && i < TB_LIMBS; i++) {
    c += a->w[i];
    a->w[i] = (uint32_t)c;
    c >>= 32;
    if (i >= a->n)
      a->n = i + 1;
  }
}

static void tb_shl(tb *a, int bits)
{
  int limbs = bits / 32, r = bits % 32;
  if (a->n == 0 || bits == 0)
    return;
  if (a->n + limbs + 1 > TB_LIMBS) {
    printf("tb overflow in shift\n");
    exit(2);
  }
  for (int i = a->n + limbs; i >= 0; i--) {
    uint64_t hi = (i - limbs >= 0 && i - limbs < a->n) ? a->w[i - limbs] : 0;
    uint64_t lo = (i - limbs - 1 >= 0 && i - limbs - 1 < a->n)
                      ? a->w[i - limbs - 1]
                      : 0;
    a->w[i] = (uint32_t)((hi << r) | (r ? lo >> (32 - r) : 0));
  }
  a->n += limbs + 1;
  tb_norm(a);
}

static int tb_cmp(const tb *a, const tb *b)
{
  if (a->n != b->n)
    return a->n < b->n ? -1 : 1;
  for (int i = a->n - 1; i >= 0; i--)
    if (a->w[i] != b->w[i])
      return a->w[i] < b->w[i] ? -1 : 1;
  return 0;
}

static int tb_bitlen(const tb *a)
{
  int b = 0;
  if (a->n == 0)
    return 0;
  for (uint32_t t = a->w[a->n - 1]; t; t >>= 1)
    b++;
  return 32 * (a->n - 1) + b;
}

/* sign(A 2^ea - B 2^eb), A and B nonzero.  */
static int dy_cmp(const tb *A, int ea, const tb *B, int eb)
{
  int la = tb_bitlen(A) + ea, lb = tb_bitlen(B) + eb, t;
  tb x, y;
  if (la != lb)
    return la < lb ? -1 : 1;
  x = *A;
  y = *B;
  t = ea < eb ? ea : eb;
  tb_shl(&x, ea - t);
  tb_shl(&y, eb - t);
  return tb_cmp(&x, &y);
}

/* A positive exact double as F * 2^E.  */
static void dyadic(double v, tb *F, int *E)
{
  int e;
  double m = frexp(v, &e);
  tb_set(F, (uint64_t)ldexp(m, 53));
  *E = e - 53;
}

/* sign * mag * 2^e rounded per Section 4.1 (mag nonzero).  */
static unsigned ref_round_tb(int sign, const tb *mag, int e)
{
  unsigned u = 0;
  tb F;
  int E;

  for (unsigned k = MAXPOS; k >= 1; k--) { /* largest posit <= value */
    dyadic(VAL[k], &F, &E);
    if (dy_cmp(mag, e, &F, E) >= 0) {
      u = k;
      break;
    }
  }
  if (u == 0) {
    u = 1;
  } else if (u < MAXPOS) {
    dyadic(VAL[u], &F, &E);
    if (dy_cmp(mag, e, &F, E) != 0) {
      int c;
      dyadic(MID[u], &F, &E);
      c = dy_cmp(mag, e, &F, E);
      if (c > 0 || (c == 0 && (u & 1)))
        u++;
    }
  }
  return sign ? neg8(u) : u;
}

/* A long double rounded exactly (at most 64 significant bits, as on
   x87).  */
static unsigned ref_from_ld(long double x)
{
  int e;
  long double m;
  tb t;
  if (isnan(x) || isinf(x))
    return NAR;
  if (x == 0)
    return 0;
  m = frexpl(fabsl(x), &e);
  tb_set(&t, (uint64_t)ldexpl(m, 64));
  return ref_round_tb(x < 0, &t, e - 64);
}

/* ---------- 6.3 decimal strings ---------- */

/* Parse a plain decimal (digits, optional point, optional exponent) into
   sign, N and q (value N 10^q).  Returns 0 for zero.  */
static int parse_plain(const char *s, int *neg, tb *N, int *q)
{
  int point = 0, any = 0;
  tb_set(N, 0);
  *q = 0;
  *neg = 0;
  if (*s == '-' || *s == '+')
    *neg = *s++ == '-';
  for (;; s++) {
    if (*s == '.') {
      point = 1;
      continue;
    }
    if (*s < '0' || *s > '9')
      break;
    tb_mul32(N, 10);
    tb_add_small(N, (uint32_t)(*s - '0'));
    any |= *s != '0';
    *q -= point;
  }
  if (*s == 'e' || *s == 'E')
    *q += atoi(s + 1);
  return any;
}

/* The decimal string s rounded by the reference.  */
static unsigned ref_parse(const char *s)
{
  int neg, q;
  tb N, F;
  int E;

  if (!parse_plain(s, &neg, &N, &q))
    return 0;
  /* N 10^q vs F 2^E  <=>  N 5^q 2^q vs F 2^E (q >= 0), or
     N 2^q vs F 5^-q 2^E (q < 0).  Round by comparing with every posit
     and midpoint: the value is mag 2^q with mag = N 5^q, or compare
     against scaled posits when q < 0.  */
  {
    unsigned u = 0, k;
    for (k = MAXPOS; k >= 1; k--) {
      tb L = N, R;
      dyadic(VAL[k], &F, &E);
      R = F;
      if (q >= 0)
        for (int i = 0; i < q; i++)
          tb_mul32(&L, 5);
      else
        for (int i = 0; i < -q; i++)
          tb_mul32(&R, 5);
      if (dy_cmp(&L, q, &R, E) >= 0) {
        u = k;
        break;
      }
    }
    if (u == 0) {
      u = 1;
    } else if (u < MAXPOS) {
      tb L = N, R;
      int c, exact;
      dyadic(VAL[u], &F, &E);
      R = F;
      if (q >= 0)
        for (int i = 0; i < q; i++)
          tb_mul32(&L, 5);
      else
        for (int i = 0; i < -q; i++)
          tb_mul32(&R, 5);
      exact = dy_cmp(&L, q, &R, E) == 0;
      if (!exact) {
        L = N;
        dyadic(MID[u], &F, &E);
        R = F;
        if (q >= 0)
          for (int i = 0; i < q; i++)
            tb_mul32(&L, 5);
        else
          for (int i = 0; i < -q; i++)
            tb_mul32(&R, 5);
        c = dy_cmp(&L, q, &R, E);
        if (c > 0 || (c == 0 && (u & 1)))
          u++;
      }
    }
    return neg ? neg8(u) : u;
  }
}

static int sig_digits(const char *s)
{
  int n = 0, started = 0, trailing = 0;
  for (; *s && *s != 'e'; s++) {
    if (*s < '0' || *s > '9')
      continue;
    if (*s != '0')
      started = 1;
    if (started) {
      n++;
      trailing = *s == '0' ? trailing + 1 : 0;
    }
  }
  return n - trailing;
}

static void check_from_str(const char *s)
{
  unsigned want = ref_parse(s);
  bool valid;
  unsigned got = p8_from_str(s, &valid).v;
  checks++;
  if (!valid || got != want) {
    failures++;
    printf("  FAIL p8_from_str(\"%s\") = 0x%02X, expected 0x%02X\n", s, got,
           want);
  }
}

static void test_strings(long n)
{
  char s[64], t[64], buf[200];
  int maxlen = 0;

  section("Section 6.3 decimal strings");
  for (unsigned a = 0; a < 256; a++) {
    int len = p8_to_str(s, sizeof s, PB(a));
    bool valid;
    unsigned back = p8_from_str(s, &valid).v;
    int nd = sig_digits(s);

    if (len > maxlen)
      maxlen = len;
    checks++;
    if (len != (int)strlen(s) || len > POSIT8_STR_MAX - 1 || !valid
        || back != a || (a != NAR && nd > 2)) {
      failures++;
      printf("  FAIL p8_to_str(0x%02X) = \"%s\" (len %d, back 0x%02X)\n", a,
             s, len, back);
      continue;
    }
    if (a == NAR || a == 0)
      continue;
    /* Shortest: no decimal with one digit fewer converts back.  */
    if (nd > 1) {
      double x = fabs(VAL[a]);
      char big[80], digits[24];
      int e10, k = nd - 1;
      snprintf(big, sizeof big, "%.40e", x);
      e10 = atoi(strchr(big, 'e') + 1);
      digits[0] = big[0];
      for (int i = 1; i < k; i++)
        digits[i] = big[i + 1];
      digits[k] = '\0';
      for (int up = 0; up < 2; up++) {
        unsigned long long dv = strtoull(digits, NULL, 10) + (unsigned)up;
        snprintf(t, sizeof t, "%llue%d", dv, e10 - (k - 1));
        checks++;
        if (dv > 0 && p8_from_str(t, NULL).v == p8_abs(PB(a)).v) {
          failures++;
          printf("  FAIL p8_to_str(0x%02X) = \"%s\" but \"%s\" also "
                 "converts back\n", a, s, t);
        }
      }
    }
    /* The digits are the nearest correct ones.  */
    checks++;
    if (ref_parse(s) != a) {
      failures++;
      printf("  FAIL p8_to_str(0x%02X) = \"%s\" does not round back by the "
             "reference\n", a, s);
    }
  }
  expect_u("POSIT8_STR_MAX is tight", (uint64_t)maxlen, 0,
           (uint64_t)maxlen + 1, POSIT8_STR_MAX);
  {
    char small[4];
    int len = p8_to_str(small, sizeof small, POSIT8_MINPOS);
    expect_u("p8_to_str length query", 1, 0,
             (uint64_t)p8_to_str(NULL, 0, POSIT8_MINPOS), (uint64_t)len);
    expect_u("p8_to_str truncation", 1, 0, strlen(small), 3);
  }
  /* Every midpoint exactly, nudged up and down, and negated.  */
  for (unsigned u = 1; u < MAXPOS; u++) {
    char nudged[200];
    char *e;
    size_t mant;
    snprintf(buf, sizeof buf, "%.60e", MID[u]); /* exact */
    check_from_str(buf);
    e = strchr(buf, 'e');
    mant = (size_t)(e - buf);
    memcpy(nudged, buf, mant);
    strcpy(nudged + mant, "0000000001");
    strcat(nudged, e);
    check_from_str(nudged);
    nudged[0] = '-';
    memcpy(nudged + 1, buf, mant);
    strcpy(nudged + 1 + mant, e);
    check_from_str(nudged);
    /* Just below: the expansion minus one unit in a far digit.  */
    snprintf(nudged, sizeof nudged, "%.20e", nextafter(MID[u], 0));
    check_from_str(nudged);
  }
  for (long i = 0; i < n; i++) {
    uint64_t r = rnd();
    snprintf(buf, sizeof buf, "%.*e", (int)(r % 12),
             ldexp((double)(r >> 11), (int)((r >> 4) % 70) - 90));
    check_from_str(buf);
  }
  {
    bool valid;
    static const char *bad[] = { "", "abc", "1e", "--1", "1.2.3", "inf",
                                 "nan", "0x10", " 1 2" };
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++) {
      unsigned r = p8_from_str(bad[i], &valid).v;
      checks++;
      if (valid || r != NAR) {
        failures++;
        printf("  FAIL p8_from_str(\"%s\") accepted\n", bad[i]);
      }
    }
    expect_u("p8_from_str(NaR)", 0, 0, p8_from_str(" NaR ", &valid).v, NAR);
    expect_u("p8_from_str(1e999999999)", 0, 0,
             p8_from_str("1e999999999", NULL).v, MAXPOS);
    expect_u("p8_from_str(-1e-999999999)", 0, 0,
             p8_from_str("-1e-999999999", NULL).v, 0xFF);
    expect_u("p8_from_str(1)", 0, 0, p8_from_str("1", NULL).v, 0x40);
    expect_u("p8_from_str(17)", 0, 0, p8_from_str("17", NULL).v,
             ref_round(16));
  }
}

/* ---------- 5.11 quire ---------- */

/* Reference quire: 192-bit 2's complement (6 limbs), value int * 2^-48,
   plus a NaR flag.  */
#define RQ_LIMBS 6

typedef struct {
  uint32_t w[RQ_LIMBS];
  int nar;
} rq_t;

static rq_t rq_zero(void)
{
  rq_t r;
  memset(&r, 0, sizeof r);
  return r;
}

static rq_t rq_neg(rq_t a)
{
  uint64_t c = 1;
  if (a.nar)
    return a;
  for (int i = 0; i < RQ_LIMBS; i++) {
    c += (uint32_t)~a.w[i];
    a.w[i] = (uint32_t)c;
    c >>= 32;
  }
  return a;
}

static int rq_negative(const rq_t *a)
{
  return (a->w[RQ_LIMBS - 1] >> 31) != 0;
}

/* NaR unless the value is in (-2^127, 2^127): it must fit in 128-bit 2's
   complement, and -2^127 is the NaR pattern itself.  */
static void rq_check(rq_t *a)
{
  rq_t m;
  if (a->nar)
    return;
  m = rq_negative(a) ? rq_neg(*a) : *a;
  for (int i = 4; i < RQ_LIMBS; i++)
    if (m.w[i])
      a->nar = 1;
  if (m.w[3] >> 31)
    a->nar = 1;
}

static rq_t rq_add(rq_t a, rq_t b)
{
  uint64_t c = 0;
  if (a.nar || b.nar) {
    a.nar = 1;
    return a;
  }
  for (int i = 0; i < RQ_LIMBS; i++) {
    c += (uint64_t)a.w[i] + b.w[i];
    a.w[i] = (uint32_t)c;
    c >>= 32;
  }
  rq_check(&a);
  return a;
}

/* The exact value v (a double: a posit or a product of two) times 2^48.  */
static rq_t rq_value(double v)
{
  rq_t r = rq_zero();
  tb F;
  int E;
  if (isnan(v)) {
    r.nar = 1;
    return r;
  }
  if (v == 0)
    return r;
  dyadic(fabs(v), &F, &E);
  if (E + 48 >= 0) {
    tb_shl(&F, E + 48);
  } else { /* the bits shifted out are zero */
    uint64_t x = (uint64_t)F.w[0] | ((uint64_t)F.w[1] << 32);
    tb_set(&F, x >> -(E + 48));
  }
  for (int i = 0; i < F.n && i < RQ_LIMBS; i++)
    r.w[i] = F.w[i];
  return v < 0 ? rq_neg(r) : r;
}

static unsigned rq_round(rq_t a)
{
  int neg;
  tb t;
  if (a.nar)
    return NAR;
  neg = rq_negative(&a);
  if (neg)
    a = rq_neg(a);
  memset(&t, 0, sizeof t);
  for (int i = 0; i < RQ_LIMBS; i++)
    t.w[i] = a.w[i];
  t.n = RQ_LIMBS;
  tb_norm(&t);
  if (t.n == 0)
    return 0;
  return ref_round_tb(neg, &t, -48);
}

static int rq_matches(const rq_t *r, quire8_t q)
{
  int qnar = q.v[1] == UINT64_C(0x8000000000000000) && q.v[0] == 0;
  if (r->nar || qnar)
    return r->nar && qnar;
  return q.v[0] == ((uint64_t)r->w[0] | ((uint64_t)r->w[1] << 32))
         && q.v[1] == ((uint64_t)r->w[2] | ((uint64_t)r->w[3] << 32));
}

static void expect_quire(const char *what, quire8_t got, rq_t want)
{
  checks++;
  if (!rq_matches(&want, got)) {
    failures++;
    if (failures <= 50)
      printf("  FAIL %s: quire differs\n", what);
  }
  expect_u(what, 0, 0, p8_qtop(got).v, rq_round(want));
}

static void test_quire(long n)
{
  section("Section 5.11 quire");
  {
    quire8_t q = p8_qadd(QUIRE8_ZERO, POSIT8_ONE);
    expect_u("quire 1.0 at bit 48", 0, 0, q.v[0], UINT64_C(1) << 48);
    q = p8_qmuladd(QUIRE8_ZERO, POSIT8_MAXPOS, POSIT8_MAXPOS);
    q = p8_qmuladd(q, POSIT8_MINPOS, POSIT8_MINPOS);
    expect_u("quire lsb", 0, 0, q.v[0], 1);
    q = p8_qmulsub(q, POSIT8_MAXPOS, POSIT8_MAXPOS);
    expect_u("maxPos^2 + minPos^2 - maxPos^2", 0, 0, p8_qtop(q).v, 1);
    expect_u("qtop(NaR)", 0, 0, p8_qtop(QUIRE8_NAR).v, NAR);
    /* 2^31 - 1 products of maxPos^2 fit; one more overflows.  */
    q = QUIRE8_ZERO;
    q.v[1] = UINT64_C(0x7FFFFFFF00000000); /* (2^31 - 1) * 2^96 */
    expect_u("quire near the top", 0, 0, p8_qtop(q).v, MAXPOS);
    q = p8_qmuladd(q, POSIT8_MAXPOS, POSIT8_MAXPOS);
    expect_u("quire overflow", 0, 0, p8_qtop(q).v, NAR);
  }
  /* Every posit, every pair.  */
  for (unsigned a = 0; a < 256; a++) {
    quire8_t q = p8_ptoq(PB(a));
    rq_t r = rq_value(VAL[a]);
    expect_quire("p8_ptoq", q, r);
    expect_quire("p8_qneg", p8_qneg(q), rq_neg(r));
    expect_quire("p8_qabs", p8_qabs(q), rq_negative(&r) ? rq_neg(r) : r);
    for (unsigned b = 0; b < 256; b++) {
      expect_u("qadd vs add", a, b, p8_qtop(p8_qadd(q, PB(b))).v,
               p8_add(PB(a), PB(b)).v);
      expect_u("qsub vs sub", a, b, p8_qtop(p8_qsub(q, PB(b))).v,
               p8_sub(PB(a), PB(b)).v);
      expect_u("qmuladd vs mul", a, b,
               p8_qtop(p8_qmuladd(QUIRE8_ZERO, PB(a), PB(b))).v,
               p8_mul(PB(a), PB(b)).v);
      expect_u("qmulsub vs -mul", a, b,
               p8_qtop(p8_qmulsub(QUIRE8_ZERO, PB(a), PB(b))).v,
               neg8(p8_mul(PB(a), PB(b)).v));
    }
  }
  /* Random sequences on two accumulators.  */
  for (long s = 0; s < n / 40; s++) {
    quire8_t q[2] = { QUIRE8_ZERO, QUIRE8_ZERO };
    rq_t r[2] = { rq_zero(), rq_zero() };
    int big = (rnd() & 3) == 0;
    for (int step = 0; step < 40; step++) {
      int k = (int)(rnd() % 2), op = (int)(rnd() % 10);
      unsigned a = (unsigned)rnd() & 0xFF, b = (unsigned)rnd() & 0xFF;
      if (big && (rnd() & 1)) {
        a = MAXPOS - (unsigned)(rnd() % 4);
        b = MAXPOS - (unsigned)(rnd() % 4);
      }
      switch (op) {
      case 0: q[k] = p8_qadd(q[k], PB(a)); r[k] = rq_add(r[k], rq_value(VAL[a])); break;
      case 1: q[k] = p8_qsub(q[k], PB(a)); r[k] = rq_add(r[k], rq_neg(rq_value(VAL[a]))); break;
      case 2: q[k] = p8_qmuladd(q[k], PB(a), PB(b)); r[k] = rq_add(r[k], rq_value(VAL[a] * VAL[b])); break;
      case 3: q[k] = p8_qmulsub(q[k], PB(a), PB(b)); r[k] = rq_add(r[k], rq_neg(rq_value(VAL[a] * VAL[b]))); break;
      case 4: q[k] = p8_qaddq(q[k], q[!k]); r[k] = rq_add(r[k], r[!k]); break;
      case 5: q[k] = p8_qsubq(q[k], q[!k]); r[k] = rq_add(r[k], rq_neg(r[!k])); break;
      case 6: q[k] = p8_qneg(q[k]); r[k] = rq_neg(r[k]); break;
      case 7: q[k] = p8_qabs(q[k]); if (rq_negative(&r[k])) r[k] = rq_neg(r[k]); break;
      case 8: q[k] = p8_qaddq(q[k], q[k]); r[k] = rq_add(r[k], r[k]); break;
      default: q[k] = p8_ptoq(PB(a)); r[k] = rq_value(VAL[a]); break;
      }
      expect_quire("quire sequence", q[k], r[k]);
    }
  }
}

/* ---------- 5.5-5.8 against MPFR, every input ---------- */

#include "elementary8_expected.inc"

static posit8_t (*const elem_fns[])(posit8_t) = {
  p8_sqrt, p8_rsqrt, p8_exp, p8_expm1, p8_exp2, p8_exp2m1, p8_exp10,
  p8_exp10m1, p8_log, p8_logp1, p8_log2, p8_log2p1, p8_log10, p8_log10p1,
  p8_sin, p8_sinpi, p8_cos, p8_cospi, p8_tan, p8_tanpi, p8_asin, p8_asinpi,
  p8_acos, p8_acospi, p8_atan, p8_atanpi, p8_sinh, p8_cosh, p8_tanh,
  p8_asinh, p8_acosh, p8_atanh,
};
enum { N_ELEM = sizeof elem_fns / sizeof elem_fns[0] };

static posit8_t (*const two_fns[])(posit8_t, posit8_t) = {
  p8_hypot, p8_pow, p8_atan2, p8_atan2pi,
};
static const char *const two_names[] = { "hypot", "pow", "atan2", "atan2pi" };

static posit8_t (*const int_fns[])(posit8_t, long long) = {
  p8_compoundn, p8_rootn,
};
static const char *const int_names[] = { "compoundn", "rootn" };

static long elem_failures;

static void elem_fail(const char *name, const char *mode, const char *args,
                      unsigned got, unsigned want)
{
  failures++;
  elem_failures++;
  if (elem_failures <= 30)
    printf("  FAIL p8_%s(%s)%s = 0x%02X, expected 0x%02X\n", name, args,
           mode, got, want);
}

static void check_elementary(const char *mode)
{
  char args[64];

  for (int f = 0; f < N_ELEM; f++)
    for (unsigned x = 0; x < 256; x++) {
      unsigned got = elem_fns[f](PB(x)).v, want = expected8_one[f][x];
      checks++;
      if (got != want) {
        snprintf(args, sizeof args, "0x%02X", x);
        elem_fail(elem8_names[f], mode, args, got, want);
      }
    }
  for (int f = 0; f < 4; f++)
    for (unsigned a = 0; a < 256; a++)
      for (unsigned b = 0; b < 256; b++) {
        unsigned got = two_fns[f](PB(a), PB(b)).v;
        unsigned want = expected8_two[f][a][b];
        checks++;
        if (got != want) {
          snprintf(args, sizeof args, "0x%02X, 0x%02X", a, b);
          elem_fail(two_names[f], mode, args, got, want);
        }
      }
  for (int f = 0; f < 2; f++)
    for (size_t i = 0; i < sizeof elem8_n / sizeof elem8_n[0]; i++)
      for (unsigned x = 0; x < 256; x++) {
        unsigned got = int_fns[f](PB(x), elem8_n[i]).v;
        unsigned want = expected8_int[f][i][x];
        checks++;
        if (got != want) {
          snprintf(args, sizeof args, "0x%02X, %lld", x, elem8_n[i]);
          elem_fail(int_names[f], mode, args, got, want);
        }
      }
}

static void test_elementary(void)
{
  static const struct { int mode; const char *name; } modes[] = {
    { FE_TONEAREST, "" },
#ifdef FE_UPWARD
    { FE_UPWARD, " (FE_UPWARD)" },
#endif
#ifdef FE_DOWNWARD
    { FE_DOWNWARD, " (FE_DOWNWARD)" },
#endif
#ifdef FE_TOWARDZERO
    { FE_TOWARDZERO, " (FE_TOWARDZERO)" },
#endif
  };

  section("Sections 5.5-5.8 against MPFR, every input, all rounding modes");
  checks++;
  if (N_ELEM != sizeof elem8_names / sizeof elem8_names[0]) {
    failures++;
    printf("  FAIL elementary8_expected.inc lists %zu functions, "
           "expected %d\n", sizeof elem8_names / sizeof elem8_names[0],
           (int)N_ELEM);
    return;
  }
  for (size_t m = 0; m < sizeof modes / sizeof modes[0]; m++) {
    if (fesetround(modes[m].mode) != 0)
      continue;
    check_elementary(modes[m].name);
    fesetround(FE_TONEAREST);
  }
}

int main(int argc, char **argv)
{
  long nrandom = 1000000;

  if (argc > 1)
    nrandom = strtol(argv[1], NULL, 10);

  init_tables();
  test_reference();
  test_arithmetic();
  test_fmm();
  test_basic();
  test_precision(nrandom);
  test_ieee(nrandom);
  test_int_conversions(nrandom);
  test_strings(nrandom / 10);
  test_quire(nrandom);
  test_elementary();

  if (failures) {
    printf("FAILED: %ld of %ld checks\n", failures, checks);
    return EXIT_FAILURE;
  }
  printf("PASSED: %ld checks\n", checks);
  return EXIT_SUCCESS;
}
