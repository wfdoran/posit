/* A C11 implementation of posit arithmetic (2022 standard).

   posit16: n = 16, es = 2.  minPos = 2^-56, maxPos = 2^56.

   Every operation follows the same plan:
     1. Handle the exception values (0 and NaR).
     2. Decode each operand into sign, scale and an integer significand.
     3. Compute the exact result as sign, scale, significand and a sticky
        bit (set when nonzero bits were discarded below the significand).
     4. Encode and round once, per Section 4.1 of the standard.  */

#include "posit.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

/* The float/double conversions read and write IEEE 754 bit patterns.  */
_Static_assert(FLT_RADIX == 2 && FLT_MANT_DIG == 24 && FLT_MAX_EXP == 128
                   && FLT_MIN_EXP == -125 && sizeof(float) == 4,
               "float must be IEEE 754 binary32");
_Static_assert(DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024
                   && DBL_MIN_EXP == -1021 && sizeof(double) == 8,
               "double must be IEEE 754 binary64");

/* Decoded nonzero, non-NaR posit16.  The value is
   (-1)^sign * 2^scale * sig / 2^31, with the hidden bit at bit 31,
   so 2^31 <= sig < 2^32.  */
typedef struct {
  int sign;
  int scale;
  uint32_t sig;
} unpacked16;

#define SCALE16_MAX 56 /* maxPos = 2^56 */
#define SCALE16_MIN (-56) /* minPos = 2^-56 */

static int clz32(uint32_t x) /* x != 0 */
{
#if defined(__GNUC__)
  return __builtin_clz(x);
#else
  int n = 0;
  while (!(x & UINT32_C(0x80000000))) {
    x <<= 1;
    n++;
  }
  return n;
#endif
}

static int clz64(uint64_t x) /* x != 0 */
{
#if defined(__GNUC__)
  return __builtin_clzll(x);
#else
  int n = 0;
  while (!(x & UINT64_C(0x8000000000000000))) {
    x <<= 1;
    n++;
  }
  return n;
#endif
}

static uint16_t negate_bits16(uint16_t p)
{
  return (uint16_t)(0u - p);
}

/* p must not be zero or NaR.  */
static unpacked16 decode16(uint16_t p)
{
  unpacked16 u;
  uint32_t x, y;
  int k, r, e;

  u.sign = p >> 15;
  if (u.sign)
    p = negate_bits16(p); /* exact; decode the magnitude */

  /* The 15 bits after the sign go to bits 31..17 of x.  */
  x = (uint32_t)p << 17;
  if (x & UINT32_C(0x80000000)) {
    k = clz32(~x); /* run of 1s; at most 15 since bits 16..0 of ~x are 1 */
    r = k - 1;
  } else {
    k = clz32(x); /* run of 0s; x != 0 because p != 0 */
    r = -k;
  }

  /* Drop the regime run and its terminator (k + 1 <= 16).  Bits shifted
     past the LSB are 0, matching the standard's truncated fields.  */
  y = x << (k + 1);
  e = (int)(y >> 30);
  u.scale = 4 * r + e;
  u.sig = UINT32_C(0x80000000) | ((y << 2) >> 1);
  return u;
}

/* Round and encode the positive value 2^scale * sig / 2^62, where
   2^62 <= sig < 2^63.  sticky is nonzero if the exact value is slightly
   larger than that (nonzero bits below sig were discarded).  */
static uint16_t encode16(int sign, int scale, uint64_t sig, int sticky)
{
  uint16_t p;

  if (scale >= SCALE16_MAX) {
    p = POSIT16_MAXPOS_BITS; /* exactly maxPos, or larger */
  } else if (scale < SCALE16_MIN) {
    p = POSIT16_MINPOS_BITS; /* smaller than minPos */
  } else {
    /* Floor division without relying on >> of a negative int.  */
    int r = scale >= 0 ? scale / 4 : -((3 - scale) / 4);
    int e = scale - 4 * r;
    int len; /* regime length including terminator, <= 15 here */
    uint64_t regime, frac, str;
    int guard;

    if (r >= 0) {
      len = r + 2; /* r + 1 ones, then a 0 */
      regime = ((UINT64_C(1) << (r + 1)) - 1) << 1;
    } else {
      len = 1 - r; /* -r zeros, then a 1 */
      regime = 1;
    }

    /* The posit bit string (without the sign bit) as if it had infinite
       precision, left-aligned at bit 63: regime, 2 exponent bits,
       fraction.  */
    frac = sig & ((UINT64_C(1) << 62) - 1);
    str = regime << (64 - len);
    str |= (uint64_t)e << (62 - len);
    str |= frac >> len;
    sticky |= (frac & ((UINT64_C(1) << len) - 1)) != 0;

    /* Keep 15 bits, round to nearest with ties to an even encoding.
       Rounding a bit string this way is the Section 4.1 algorithm.  The
       range checks above keep p in [minPos, maxPos].  */
    p = (uint16_t)(str >> 49);
    guard = (int)((str >> 48) & 1);
    sticky |= (str & ((UINT64_C(1) << 48) - 1)) != 0;
    if (guard && (sticky || (p & 1)))
      p++;
  }
  return sign ? negate_bits16(p) : p;
}

/* ---------- 5.2 Basic functions of one posit value argument ---------- */

posit16_t p16_neg(posit16_t x)
{
  /* 2's complement; leaves 0 and NaR unchanged.  */
  posit16_t c = { .v = negate_bits16(x.v) };
  return c;
}

posit16_t p16_abs(posit16_t x)
{
  /* NaR is its own negation, so it stays NaR.  */
  posit16_t c = { .v = (x.v & 0x8000) ? negate_bits16(x.v) : x.v };
  return c;
}

posit16_t p16_sign(posit16_t x)
{
  posit16_t c;

  if (x.v == POSIT16_NAR_BITS || x.v == POSIT16_ZERO_BITS)
    c.v = x.v; /* sign(NaR) is NaR, sign(0) is 0 */
  else if (x.v & 0x8000)
    c.v = negate_bits16(POSIT16_ONE_BITS);
  else
    c.v = POSIT16_ONE_BITS;
  return c;
}

enum round_int_mode { RI_NEAREST, RI_CEIL, RI_FLOOR };

/* Round x to an integer-valued posit.  Every posit16 with |x| >= 512 is
   already an integer, and every integer up to 512 is a posit16, so the
   result is always exact; no Section 4.1 rounding is needed.  */
static uint16_t round_int16(uint16_t x, enum round_int_mode mode)
{
  unpacked16 u;
  uint32_t n; /* magnitude of the result */
  int up;     /* round the magnitude up */
  int top;

  if (x == POSIT16_NAR_BITS || x == POSIT16_ZERO_BITS)
    return x;

  u = decode16(x);
  if (u.scale >= 11)
    return x; /* at most 11 fraction bits: already an integer */

  if (u.scale < 0) {
    /* 0 < |x| < 1: the integer part is 0.  The fraction is above, at or
       below one half when scale is -1 with fraction bits, -1 exactly, or
       less than -1.  */
    int above_half = u.scale == -1 && u.sig != UINT32_C(0x80000000);
    n = 0;
    if (mode == RI_NEAREST)
      up = above_half; /* exactly one half rounds to 0, the even integer */
    else
      up = (mode == RI_CEIL) != u.sign; /* away from zero for ceil of a
                                           positive or floor of a negative */
  } else {
    int shift = 31 - u.scale; /* 21..31 */
    uint32_t rem = u.sig & ((UINT32_C(1) << shift) - 1);
    uint32_t half = UINT32_C(1) << (shift - 1);

    n = u.sig >> shift;
    if (rem == 0)
      return x; /* already an integer */
    if (mode == RI_NEAREST)
      up = rem > half || (rem == half && (n & 1));
    else
      up = (mode == RI_CEIL) != u.sign;
  }

  n += (uint32_t)up;
  if (n == 0)
    return POSIT16_ZERO_BITS; /* no negative zero */
  top = 31 - clz32(n);
  return encode16(u.sign, top, (uint64_t)n << (62 - top), 0);
}

posit16_t p16_nearest(posit16_t x)
{
  posit16_t c = { .v = round_int16(x.v, RI_NEAREST) };
  return c;
}

posit16_t p16_ceil(posit16_t x)
{
  posit16_t c = { .v = round_int16(x.v, RI_CEIL) };
  return c;
}

posit16_t p16_floor(posit16_t x)
{
  posit16_t c = { .v = round_int16(x.v, RI_FLOOR) };
  return c;
}

/* next and prior step through the representations as bit strings,
   wrapping around: next(maxPos) is NaR and next(NaR) is -maxPos.  They are
   the only functions that do not map NaR to NaR (Section 5.1).  */
posit16_t p16_next(posit16_t x)
{
  posit16_t c = { .v = (uint16_t)(x.v + 1u) };
  return c;
}

posit16_t p16_prior(posit16_t x)
{
  posit16_t c = { .v = (uint16_t)(x.v - 1u) };
  return c;
}

/* ---------- 5.3 Comparison functions of two posit value arguments ---------- */

/* Posits compare as their representations read as 2's complement integers.
   NaR, the most negative integer, is below every real posit and equal to
   itself.  Flipping the sign bit maps 2's complement order onto unsigned
   order, which avoids the implementation-defined conversion of values
   >= 0x8000 to int16_t.  */
static unsigned order_key16(posit16_t x)
{
  return (unsigned)(x.v ^ 0x8000u);
}

bool p16_cmpeq(posit16_t a, posit16_t b)
{
  return a.v == b.v;
}

bool p16_cmpneq(posit16_t a, posit16_t b)
{
  return a.v != b.v;
}

bool p16_cmpgt(posit16_t a, posit16_t b)
{
  return order_key16(a) > order_key16(b);
}

bool p16_cmpge(posit16_t a, posit16_t b)
{
  return order_key16(a) >= order_key16(b);
}

bool p16_cmplt(posit16_t a, posit16_t b)
{
  return order_key16(a) < order_key16(b);
}

bool p16_cmple(posit16_t a, posit16_t b)
{
  return order_key16(a) <= order_key16(b);
}

/* ---------- 5.4 Arithmetic functions of two posit value arguments ---------- */

static uint16_t add_bits16(uint16_t a, uint16_t b)
{
  unpacked16 ua, ub, big, small;
  uint64_t mb, ms, sig;
  int d, scale, sticky = 0;

  if (a == POSIT16_NAR_BITS || b == POSIT16_NAR_BITS)
    return POSIT16_NAR_BITS;
  if (a == POSIT16_ZERO_BITS)
    return b;
  if (b == POSIT16_ZERO_BITS)
    return a;

  ua = decode16(a);
  ub = decode16(b);
  if (ua.scale > ub.scale || (ua.scale == ub.scale && ua.sig >= ub.sig)) {
    big = ua;
    small = ub;
  } else {
    big = ub;
    small = ua;
  }

  /* Hidden bits at bit 61, so a carry fits in bit 62.  */
  mb = (uint64_t)big.sig << 30;
  ms = (uint64_t)small.sig << 30;
  d = big.scale - small.scale; /* 0 <= d <= 112 */
  if (d >= 62) {
    ms = 0;
    sticky = 1;
  } else if (d > 0) {
    sticky = (ms & ((UINT64_C(1) << d) - 1)) != 0;
    ms >>= d;
  }

  scale = big.scale;
  if (big.sign == small.sign) {
    sig = mb + ms;
    if (sig >> 62)
      scale++;
    else
      sig <<= 1;
  } else {
    int top;

    /* The exact value is mb - (ms + epsilon) with 0 < epsilon < 1 when
       sticky is set.  Write it as (mb - ms - 1) + (1 - epsilon); the
       sticky bit stays set.  */
    sig = mb - ms;
    if (sticky)
      sig -= 1;
    if (sig == 0)
      return POSIT16_ZERO_BITS; /* exact cancellation */
    top = 63 - clz64(sig); /* top <= 61 */
    scale += top - 61;
    sig <<= 62 - top;
  }
  return encode16(big.sign, scale, sig, sticky);
}

posit16_t p16_add(posit16_t a, posit16_t b)
{
  posit16_t c = { .v = add_bits16(a.v, b.v) };
  return c;
}

posit16_t p16_sub(posit16_t a, posit16_t b)
{
  /* Negation is exact and maps NaR to NaR and 0 to 0.  */
  posit16_t c = { .v = add_bits16(a.v, negate_bits16(b.v)) };
  return c;
}

posit16_t p16_mul(posit16_t a, posit16_t b)
{
  posit16_t c;
  unpacked16 ua, ub;
  uint64_t prod;
  int scale, sticky = 0;

  if (a.v == POSIT16_NAR_BITS || b.v == POSIT16_NAR_BITS) {
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  if (a.v == POSIT16_ZERO_BITS || b.v == POSIT16_ZERO_BITS) {
    c.v = POSIT16_ZERO_BITS;
    return c;
  }

  ua = decode16(a.v);
  ub = decode16(b.v);
  prod = (uint64_t)ua.sig * ub.sig; /* 2^62 <= prod < 2^64, exact */
  scale = ua.scale + ub.scale;
  if (prod >> 63) {
    sticky = (int)(prod & 1);
    prod >>= 1;
    scale++;
  }
  c.v = encode16(ua.sign ^ ub.sign, scale, prod, sticky);
  return c;
}

posit16_t p16_div(posit16_t a, posit16_t b)
{
  posit16_t c;
  unpacked16 ua, ub;
  uint64_t num, q, sig;
  int scale;

  /* x / 0 is not arbitrarily close to a unique real (Section 5.1).  */
  if (a.v == POSIT16_NAR_BITS || b.v == POSIT16_NAR_BITS
      || b.v == POSIT16_ZERO_BITS) {
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  if (a.v == POSIT16_ZERO_BITS) {
    c.v = POSIT16_ZERO_BITS;
    return c;
  }

  ua = decode16(a.v);
  ub = decode16(b.v);
  num = (uint64_t)ua.sig << 32;
  q = num / ub.sig; /* 2^31 < q < 2^33: at least 31 significant bits */
  scale = ua.scale - ub.scale;
  if (q >> 32) {
    sig = q << 30;
  } else {
    sig = q << 31;
    scale--;
  }
  c.v = encode16(ua.sign ^ ub.sign, scale, sig, (num % ub.sig) != 0);
  return c;
}

/* ---------- 5.5 Elementary functions of one posit value argument ----------

   Each function evaluates a double approximation with the C math library
   and rounds it to posit16 with p16_from_double.  Rounding twice gives the
   correctly rounded result unless the exact value lies within the double's
   error of a posit16 rounding midpoint.  tools/gen_elementary.py found,
   with 320-bit MPFR arithmetic, every input whose exact result is within a
   relative distance of 2^-40 of a midpoint (12 inputs in all, mostly exact
   ties such as 2^54 and 10^4).  Those come from the tables in
   posit16_elementary.inc.  Everything else is correctly rounded provided
   the double approximation is within 2^-41 of the exact value (relative),
   that is, about 2000 ulps.  The kernels below lose at most a few ulps on
   top of the math library's own error.

   Kernels return NAN where the result is NaR, never an infinity: log(0) and
   similar poles are caught before calling the math library.  An infinity
   from the math library means the exact result overflowed double, so it
   rounds to +-maxPos.  */

#include "posit16_elementary.inc"

/* Correctly rounded double values of pi, ln 2 and ln 10.  M_PI and friends
   are POSIX, not ISO C.  */
#define PI_D 0x1.921fb54442d18p+1
#define LN2_D 0x1.62e42fefa39efp-1
#define LN10_D 0x1.26bb1bbb55516p+1

static int hard_lookup16(const uint16_t (*tab)[2], int n, uint16_t x,
                         uint16_t *result)
{
  int lo = 0, hi = n - 1;

  while (lo <= hi) {
    int mid = (lo + hi) / 2;
    if (tab[mid][0] == x) {
      *result = tab[mid][1];
      return 1;
    }
    if (tab[mid][0] < x)
      lo = mid + 1;
    else
      hi = mid - 1;
  }
  return 0;
}

/* Round a double approximation of a result.  An infinity means the exact
   result overflowed double, so it rounds to +-maxPos; NaN gives NaR.  */
static uint16_t round_double16(double y)
{
  if (isinf(y))
    return y > 0 ? POSIT16_MAXPOS_BITS : negate_bits16(POSIT16_MAXPOS_BITS);
  return p16_from_double(y).v;
}

static uint16_t elem16(uint16_t x, const uint16_t (*hard)[2], int nhard,
                       double (*kernel)(double))
{
  posit16_t px = { .v = x };
  uint16_t r;
  double y;

  if (x == POSIT16_NAR_BITS)
    return POSIT16_NAR_BITS;
  if (hard_lookup16(hard, nhard, x, &r))
    return r;
  y = kernel(p16_to_double(px));
  return round_double16(y);
}

/* exp, exp2 and exp10 are positive but underflow double for very negative
   x; any positive value below minPos rounds to minPos.  */
static double positive(double y)
{
  return y == 0.0 ? DBL_TRUE_MIN : y;
}

static double k_sqrt(double x) { return x < 0 ? NAN : sqrt(x); }
static double k_rsqrt(double x) { return x <= 0 ? NAN : 1.0 / sqrt(x); }

static double k_exp(double x) { return positive(exp(x)); }
static double k_expm1(double x) { return expm1(x); }
static double k_exp2(double x) { return positive(exp2(x)); }
static double k_exp10(double x) { return positive(pow(10.0, x)); }

/* 2^x - 1 and 10^x - 1.  Near 0 use expm1 to avoid cancellation;
   elsewhere the subtraction loses nothing significant.  */
static double k_exp2m1(double x)
{
  return fabs(x) < 1.0 ? expm1(x * LN2_D) : exp2(x) - 1.0;
}

static double k_exp10m1(double x)
{
  return fabs(x) < 0.5 ? expm1(x * LN10_D) : pow(10.0, x) - 1.0;
}

static double k_log(double x) { return x <= 0 ? NAN : log(x); }
static double k_log2(double x) { return x <= 0 ? NAN : log2(x); }
static double k_log10(double x) { return x <= 0 ? NAN : log10(x); }
static double k_logp1(double x) { return x <= -1 ? NAN : log1p(x); }
static double k_log2p1(double x) { return x <= -1 ? NAN : log1p(x) / LN2_D; }
static double k_log10p1(double x)
{
  return x <= -1 ? NAN : log1p(x) / LN10_D;
}

static double k_sin(double x) { return sin(x); }
static double k_cos(double x) { return cos(x); }
static double k_tan(double x) { return tan(x); }

/* sinpi, cospi and tanpi reduce the argument exactly before multiplying
   by pi, so large arguments lose nothing and the exact zeros, ones and
   poles are found exactly.  fmod is exact, and every subtraction below
   is exact because the operands are posit16 values reduced to [0, 2]
   with at least 2^-13 resolution where they are subtracted from 1/2, 1 or
   2.

   Rounding pi*a to double adds an absolute error of about 2^-53.  Where
   the result is near zero (cos near pi/2, tan near pi/2) that would be a
   large relative error, so cospi and tanpi switch to the complementary
   function of pi*(1/2 - a) on (1/4, 1/2].  sin(pi*a) on [0, 1/2] needs no
   switch: it is near its maximum where pi*a is largest.  */
static double k_sinpi(double x)
{
  double a = fmod(fabs(x), 2.0), s = x < 0 ? -1.0 : 1.0;

  if (a >= 1.0) {
    a -= 1.0; /* sin(pi (a + 1)) = -sin(pi a) */
    s = -s;
  }
  if (a > 0.5)
    a = 1.0 - a; /* a in [0, 1/2] */
  if (a == 0.0)
    return 0.0;
  return s * sin(PI_D * a);
}

static double k_cospi(double x)
{
  double a = fmod(fabs(x), 2.0), s = 1.0;

  if (a > 1.0)
    a = 2.0 - a; /* a in [0, 1] */
  if (a > 0.5) {
    a = 1.0 - a; /* cos(pi (1 - a)) = -cos(pi a) */
    s = -1.0;
  }
  if (a == 0.5)
    return 0.0;
  return s * (a <= 0.25 ? cos(PI_D * a) : sin(PI_D * (0.5 - a)));
}

static double k_tanpi(double x)
{
  double a = fmod(fabs(x), 1.0), s = x < 0 ? -1.0 : 1.0;

  if (a > 0.5) {
    a = 1.0 - a; /* tan(pi (1 - a)) = -tan(pi a) */
    s = -s;
  }
  if (a == 0.0)
    return 0.0;
  if (a == 0.5)
    return NAN; /* pole */
  return s * (a <= 0.25 ? tan(PI_D * a) : 1.0 / tan(PI_D * (0.5 - a)));
}

static double k_asin(double x) { return fabs(x) > 1 ? NAN : asin(x); }
static double k_acos(double x) { return fabs(x) > 1 ? NAN : acos(x); }
static double k_atan(double x) { return atan(x); }
static double k_asinpi(double x) { return k_asin(x) / PI_D; }
static double k_acospi(double x) { return k_acos(x) / PI_D; }
static double k_atanpi(double x) { return atan(x) / PI_D; }

static double k_sinh(double x) { return sinh(x); }
static double k_cosh(double x) { return cosh(x); }
static double k_tanh(double x) { return tanh(x); }
static double k_asinh(double x) { return asinh(x); }
static double k_acosh(double x) { return x < 1 ? NAN : acosh(x); }
static double k_atanh(double x) { return fabs(x) >= 1 ? NAN : atanh(x); }

#define ELEM16(name, NAME)                                                  \
  posit16_t p16_##name(posit16_t x)                                         \
  {                                                                         \
    posit16_t c = { .v = elem16(x.v, hard16_##name, HARD16_##NAME##_N,      \
                                k_##name) };                                \
    return c;                                                               \
  }

ELEM16(sqrt, SQRT)
ELEM16(rsqrt, RSQRT)
ELEM16(exp, EXP)
ELEM16(expm1, EXPM1)
ELEM16(exp2, EXP2)
ELEM16(exp2m1, EXP2M1)
ELEM16(exp10, EXP10)
ELEM16(exp10m1, EXP10M1)
ELEM16(log, LOG)
ELEM16(logp1, LOGP1)
ELEM16(log2, LOG2)
ELEM16(log2p1, LOG2P1)
ELEM16(log10, LOG10)
ELEM16(log10p1, LOG10P1)
ELEM16(sin, SIN)
ELEM16(sinpi, SINPI)
ELEM16(cos, COS)
ELEM16(cospi, COSPI)
ELEM16(tan, TAN)
ELEM16(tanpi, TANPI)
ELEM16(asin, ASIN)
ELEM16(asinpi, ASINPI)
ELEM16(acos, ACOS)
ELEM16(acospi, ACOSPI)
ELEM16(atan, ATAN)
ELEM16(atanpi, ATANPI)
ELEM16(sinh, SINH)
ELEM16(cosh, COSH)
ELEM16(tanh, TANH)
ELEM16(asinh, ASINH)
ELEM16(acosh, ACOSH)
ELEM16(atanh, ATANH)

/* ---------- 5.6 Elementary functions of two posit value arguments ---------- */

/* |x| = odd * 2^e, for x not zero or NaR.  */
static void odd_form16(uint16_t x, uint64_t *odd, int *e)
{
  unpacked16 u = decode16(x);
  uint32_t s = u.sig;
  int tz = 0;

  while (!(s & 1)) {
    s >>= 1;
    tz++;
  }
  *odd = s;
  *e = u.scale - 31 + tz;
}

static uint16_t abs_bits16(uint16_t x)
{
  return (x & 0x8000) ? negate_bits16(x) : x;
}

/* floor(sqrt(n)), bit by bit.  */
static uint64_t isqrt64(uint64_t n)
{
  uint64_t r = 0, bit = UINT64_C(1) << 62;

  while (bit > n)
    bit >>= 2;
  while (bit) {
    if (n >= r + bit) {
      n -= r + bit;
      r = (r >> 1) + bit;
    } else {
      r >>= 1;
    }
    bit >>= 2;
  }
  return r;
}

/* hypot is computed exactly in integers.  With |a| = A 2^(sa-11) and
   |b| = B 2^(sb-11), A and B 12-bit integers and sa >= sb:
   a^2 + b^2 = (A^2 4^(sa-sb) + B^2) 4^(sb-11).
   If sa - sb >= 8 then (b/a)^2 < 2^-14, so the result lies strictly between
   |a| and |a| (1 + 2^-15), closer to |a| than the next midpoint (at least
   2^-13 away relatively): it rounds to |a|.  Otherwise the sum fits in 39
   bits, and an integer square root with remainder gives the result to 24
   bits plus a sticky bit.  */
posit16_t p16_hypot(posit16_t a, posit16_t b)
{
  posit16_t c;
  unpacked16 ua, ub, t;
  uint16_t big;
  uint64_t A, B, S, r;
  int d, top;

  if (a.v == POSIT16_NAR_BITS || b.v == POSIT16_NAR_BITS) {
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  if (a.v == POSIT16_ZERO_BITS || b.v == POSIT16_ZERO_BITS) {
    c.v = abs_bits16((uint16_t)(a.v | b.v)); /* the other one, or 0 */
    return c;
  }

  ua = decode16(a.v);
  ub = decode16(b.v);
  big = a.v;
  if (ub.scale > ua.scale) {
    t = ua;
    ua = ub;
    ub = t;
    big = b.v;
  }
  d = ua.scale - ub.scale;
  if (d >= 8) {
    c.v = abs_bits16(big);
    return c;
  }
  A = ua.sig >> 20;
  B = ub.sig >> 20;
  S = ((A * A) << (2 * d)) + B * B; /* < 2^39 */
  S <<= 24;                         /* < 2^63; root gains 12 bits */
  r = isqrt64(S);
  top = 63 - clz64(r);
  /* sqrt(S) = r + fraction, and the result is sqrt(S) 2^(sb-23).  */
  c.v = encode16(0, ub.scale - 23 + top, r << (62 - top), S != r * r);
  return c;
}

static int hard_lookup2_16(const uint16_t (*tab)[3], int n, uint16_t a,
                           uint16_t b, uint16_t *result)
{
  uint32_t key = ((uint32_t)a << 16) | b;
  int lo = 0, hi = n - 1;

  while (lo <= hi) {
    int mid = (lo + hi) / 2;
    uint32_t k = ((uint32_t)tab[mid][0] << 16) | tab[mid][1];
    if (k == key) {
      *result = tab[mid][2];
      return 1;
    }
    if (k < key)
      lo = mid + 1;
    else
      hi = mid - 1;
  }
  return 0;
}

/* b is an integer-valued posit.  Every posit16 integer of magnitude 2^12
   or more is even, since at most 11 fraction bits follow the hidden bit.  */
static int is_odd_integer16(uint16_t b)
{
  unpacked16 u = decode16(b);

  if (u.scale < 0 || u.scale >= 12)
    return 0;
  return (int)(((u.sig >> 20) >> (11 - u.scale)) & 1);
}

/* pow, atan2 and atan2pi work like the one-argument functions: a double
   approximation from the C math library, rounded to posit16, except for
   the inputs in posit16_elementary.inc whose exact results lie within
   2^-40 of a rounding midpoint.  Those were found by evaluating all 2^32
   input pairs (tools/gen_elementary.py).

   pow follows Section 5.1: pow(0, 0) is NaR (x^y has no limit there),
   pow(0, y < 0) is NaR (a pole), a negative base needs an integer exponent
   (otherwise the value is complex), and a NaR argument always gives NaR,
   even pow(1, NaR) and pow(NaR, 0).  */
posit16_t p16_pow(posit16_t a, posit16_t b)
{
  posit16_t c;
  uint16_t r;
  double y;
  int neg = 0;

  if (a.v == POSIT16_NAR_BITS || b.v == POSIT16_NAR_BITS) {
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  if (b.v == POSIT16_ZERO_BITS) {
    c.v = a.v == POSIT16_ZERO_BITS ? POSIT16_NAR_BITS : POSIT16_ONE_BITS;
    return c;
  }
  if (a.v == POSIT16_ZERO_BITS) {
    c.v = (b.v & 0x8000) ? POSIT16_NAR_BITS : POSIT16_ZERO_BITS;
    return c;
  }
  if (hard_lookup2_16(hard16_pow, HARD16_POW_N, a.v, b.v, &r)) {
    c.v = r;
    return c;
  }
  if (a.v & 0x8000) {
    if (round_int16(b.v, RI_NEAREST) != b.v) {
      c.v = POSIT16_NAR_BITS; /* complex */
      return c;
    }
    neg = is_odd_integer16(b.v);
  }
  y = positive(pow(fabs(p16_to_double(a)), p16_to_double(b)));
  c.v = round_double16(neg ? -y : y);
  return c;
}

/* y / x rounded as if the quotient were slightly smaller in magnitude
   than it is.  For atan2(y, x) with x > 0 and |y/x| < 2^-13:
   atan(r) = r (1 - d) with 0 < d < r^2 / 3 < 2^-27.  If r = y/x is a
   posit16 or a rounding midpoint, atan(r) lies just below it in magnitude.
   Otherwise r is at least 2^-25 (relative) from every midpoint, because
   y, x and the midpoint have short significands, so the factor (1 - d)
   cannot move it across one.  Either way, rounding "r minus a little"
   gives the correctly rounded atan2.  A double evaluation cannot do this:
   for tiny r it returns r itself, and a midpoint would round to even.  */
static uint16_t div_below16(uint16_t y, uint16_t x)
{
  unpacked16 uy = decode16(y), ux = decode16(x);
  uint64_t num = (uint64_t)uy.sig << 32, q = num / ux.sig, sig;
  int scale = uy.scale - ux.scale, sticky = (num % ux.sig) != 0;

  if (q >> 32) {
    sig = q << 30;
  } else {
    sig = q << 31;
    scale--;
  }
  if (!sticky) { /* exact quotient: make it slightly smaller */
    if (sig == UINT64_C(1) << 62) {
      scale--;
      sig = UINT64_C(0x7FFFFFFFFFFFFFFF);
    } else {
      sig--;
    }
    sticky = 1;
  }
  return encode16(uy.sign ^ ux.sign, scale, sig, sticky);
}

/* Argument order follows the standard: arcTan2(x, y) is the angle of
   x + iy, in (-pi, pi].  That is C's atan2(y, x).  The angle of a negative
   real is +pi (posits have no signed zero), and the angle of 0 is NaR.  */
static uint16_t atan2_common16(posit16_t x, posit16_t y,
                               const uint16_t (*hard)[3], int nhard,
                               double scale)
{
  uint16_t r;

  if (x.v == POSIT16_NAR_BITS || y.v == POSIT16_NAR_BITS
      || (x.v == POSIT16_ZERO_BITS && y.v == POSIT16_ZERO_BITS))
    return POSIT16_NAR_BITS;
  if (scale == 1.0 && !(x.v & 0x8000) && x.v != POSIT16_ZERO_BITS
      && y.v != POSIT16_ZERO_BITS
      && decode16(y.v).scale - decode16(x.v).scale <= -14)
    return div_below16(y.v, x.v); /* small angle */
  if (hard_lookup2_16(hard, nhard, x.v, y.v, &r))
    return r;
  return round_double16(atan2(p16_to_double(y), p16_to_double(x)) / scale);
}

posit16_t p16_atan2(posit16_t x, posit16_t y)
{
  posit16_t c = { .v = atan2_common16(x, y, hard16_atan2, HARD16_ATAN2_N,
                                      1.0) };
  return c;
}

posit16_t p16_atan2pi(posit16_t x, posit16_t y)
{
  posit16_t c = { .v = atan2_common16(x, y, hard16_atan2pi,
                                      HARD16_ATAN2PI_N, PI_D) };
  return c;
}

/* ---------- 5.7 Functions of three posit value arguments ---------- */

/* Exact: the product of three 12-bit significands fits in 36 bits.  */
posit16_t p16_fmm(posit16_t a, posit16_t b, posit16_t c)
{
  posit16_t r;
  unpacked16 ua, ub, uc;
  uint64_t prod;
  int top;

  if (a.v == POSIT16_NAR_BITS || b.v == POSIT16_NAR_BITS
      || c.v == POSIT16_NAR_BITS) {
    r.v = POSIT16_NAR_BITS;
    return r;
  }
  if (a.v == POSIT16_ZERO_BITS || b.v == POSIT16_ZERO_BITS
      || c.v == POSIT16_ZERO_BITS) {
    r.v = POSIT16_ZERO_BITS;
    return r;
  }
  ua = decode16(a.v);
  ub = decode16(b.v);
  uc = decode16(c.v);
  /* Each sig >> 20 is the 12-bit significand with value scale 2^-11.  */
  prod = (uint64_t)(ua.sig >> 20) * (ub.sig >> 20) * (uc.sig >> 20);
  top = 63 - clz64(prod);
  r.v = encode16(ua.sign ^ ub.sign ^ uc.sign,
                 ua.scale + ub.scale + uc.scale - 33 + top,
                 prod << (62 - top), 0);
  return r;
}

/* ---------- 5.8 Functions of one posit value argument and one integer
   argument ----------

   n ranges over all of long long, so these cannot be tabulated.  Instead
   they are evaluated as exp(t) with t = n log(1 + x) or log(x) / n in
   double-double arithmetic (about 106 bits), which leaves a relative error
   far below 2^-80.  Rounding that to posit16 is correct unless the exact
   result is within 2^-70 of a rounding midpoint.  The only way to be that
   close in practice is to be exactly on it, and an exact result requires
   a power of a small integer: B^n with B odd can only equal a midpoint's
   odd part (less than 2^14) when |n| <= 56.  When the double-double value
   is that close to a midpoint, the code decides exactly, in integers,
   whether the result is the midpoint.  */

typedef struct {
  double hi, lo;
} dd;

static const dd DD_ONE = { 1.0, 0.0 };
static const dd DD_LN2 = { 0x1.62e42fefa39efp-1, 0x1.abc9e3b39803fp-56 };

static dd dd_make(double hi, double lo)
{
  dd r;
  r.hi = hi;
  r.lo = lo;
  return r;
}

static dd two_sum(double a, double b)
{
  double s = a + b, bb = s - a;
  return dd_make(s, (a - (s - bb)) + (b - bb));
}

static dd quick_two_sum(double a, double b) /* |a| >= |b| */
{
  double s = a + b;
  return dd_make(s, b - (s - a));
}

static dd two_prod(double a, double b)
{
  double p = a * b;
  return dd_make(p, fma(a, b, -p));
}

static dd dd_add(dd a, dd b)
{
  dd s = two_sum(a.hi, b.hi), t = two_sum(a.lo, b.lo);
  s.lo += t.hi;
  s = quick_two_sum(s.hi, s.lo);
  s.lo += t.lo;
  return quick_two_sum(s.hi, s.lo);
}

static dd dd_neg(dd a)
{
  return dd_make(-a.hi, -a.lo);
}

static dd dd_sub(dd a, dd b)
{
  return dd_add(a, dd_neg(b));
}

static dd dd_mul(dd a, dd b)
{
  dd p = two_prod(a.hi, b.hi);
  p.lo += a.hi * b.lo + a.lo * b.hi;
  return quick_two_sum(p.hi, p.lo);
}

static dd dd_mul_d(dd a, double b)
{
  dd p = two_prod(a.hi, b);
  p.lo += a.lo * b;
  return quick_two_sum(p.hi, p.lo);
}

static dd dd_div(dd a, dd b)
{
  double q1 = a.hi / b.hi, q2, q3;
  dd r = dd_sub(a, dd_mul_d(b, q1));
  q2 = r.hi / b.hi;
  r = dd_sub(r, dd_mul_d(b, q2));
  q3 = r.hi / b.hi;
  return dd_add(quick_two_sum(q1, q2), dd_make(q3, 0.0));
}

static dd dd_from_ll(long long n)
{
  /* Both parts are exact in double; the dd sum of two doubles is exact. */
  long long q = n / 4294967296LL, r = n % 4294967296LL;
  return two_sum((double)q * 4294967296.0, (double)r);
}

/* 1/i as double-doubles, i = 2..12 (from MPFR).  */
static const dd DD_INV[13] = {
  { 0.0, 0.0 }, { 1.0, 0.0 },
  { 0x1.0000000000000p-1, 0x0.0p+0 }, /* 1/2 */
  { 0x1.5555555555555p-2, 0x1.5555555555555p-56 }, /* 1/3 */
  { 0x1.0000000000000p-2, 0x0.0p+0 }, /* 1/4 */
  { 0x1.999999999999ap-3, -0x1.999999999999ap-57 }, /* 1/5 */
  { 0x1.5555555555555p-3, 0x1.5555555555555p-57 }, /* 1/6 */
  { 0x1.2492492492492p-3, 0x1.2492492492492p-57 }, /* 1/7 */
  { 0x1.0000000000000p-3, 0x0.0p+0 }, /* 1/8 */
  { 0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71cp-58 }, /* 1/9 */
  { 0x1.999999999999ap-4, -0x1.999999999999ap-58 }, /* 1/10 */
  { 0x1.745d1745d1746p-4, -0x1.745d1745d1746p-59 }, /* 1/11 */
  { 0x1.5555555555555p-4, 0x1.5555555555555p-58 }, /* 1/12 */
};

/* 1/(2k+1) as double-doubles, k = 0..20 (from MPFR).  */
static const dd DD_INV_ODD[21] = {
  { 0x1.0000000000000p+0, 0x0.0p+0 }, /* 1/1 */
  { 0x1.5555555555555p-2, 0x1.5555555555555p-56 }, /* 1/3 */
  { 0x1.999999999999ap-3, -0x1.999999999999ap-57 }, /* 1/5 */
  { 0x1.2492492492492p-3, 0x1.2492492492492p-57 }, /* 1/7 */
  { 0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71cp-58 }, /* 1/9 */
  { 0x1.745d1745d1746p-4, -0x1.745d1745d1746p-59 }, /* 1/11 */
  { 0x1.3b13b13b13b14p-4, -0x1.3b13b13b13b14p-58 }, /* 1/13 */
  { 0x1.1111111111111p-4, 0x1.1111111111111p-60 }, /* 1/15 */
  { 0x1.e1e1e1e1e1e1ep-5, 0x1.e1e1e1e1e1e1ep-61 }, /* 1/17 */
  { 0x1.af286bca1af28p-5, 0x1.af286bca1af28p-59 }, /* 1/19 */
  { 0x1.8618618618618p-5, 0x1.8618618618618p-59 }, /* 1/21 */
  { 0x1.642c8590b2164p-5, 0x1.642c8590b2164p-60 }, /* 1/23 */
  { 0x1.47ae147ae147bp-5, -0x1.eb851eb851eb8p-61 }, /* 1/25 */
  { 0x1.2f684bda12f68p-5, 0x1.2f684bda12f68p-59 }, /* 1/27 */
  { 0x1.1a7b9611a7b96p-5, 0x1.1a7b9611a7b96p-61 }, /* 1/29 */
  { 0x1.0842108421084p-5, 0x1.0842108421084p-60 }, /* 1/31 */
  { 0x1.f07c1f07c1f08p-6, -0x1.f07c1f07c1f08p-61 }, /* 1/33 */
  { 0x1.d41d41d41d41dp-6, 0x1.0750750750750p-60 }, /* 1/35 */
  { 0x1.bacf914c1bad0p-6, -0x1.bacf914c1bad0p-60 }, /* 1/37 */
  { 0x1.a41a41a41a41ap-6, 0x1.0690690690690p-60 }, /* 1/39 */
  { 0x1.8f9c18f9c18fap-6, -0x1.f3831f3831f38p-61 }, /* 1/41 */
};

/* e^a for |a| <= 41.  a = k ln2 + r, then e^(r/1024) by its Taylor
   series and ten squarings, carried as expm1 to keep precision.  */
static dd dd_exp(dd a)
{
  double k = floor(a.hi / DD_LN2.hi + 0.5);
  dd r = dd_sub(a, dd_mul_d(DD_LN2, k)), p = DD_ONE, s;

  r = dd_make(ldexp(r.hi, -10), ldexp(r.lo, -10)); /* |r| < 2^-11 */
  for (int i = 12; i >= 2; i--)
    p = dd_add(DD_ONE, dd_mul(dd_mul(r, p), DD_INV[i]));
  s = dd_mul(r, p); /* expm1(r) */
  for (int i = 0; i < 10; i++)
    s = dd_add(dd_mul_d(s, 2.0), dd_mul(s, s)); /* expm1(2r) */
  s = dd_add(s, DD_ONE);
  return dd_make(ldexp(s.hi, (int)k), ldexp(s.lo, (int)k));
}

/* log(a) for e^-41 <= a <= e^41: one Newton step from the double log,
   x + a e^-x - 1, doubles the precision.  The absolute error is about
   2^-100; callers only use it where |log a| >= 2^-13.  */
static dd dd_log(dd a)
{
  double x = log(a.hi);
  dd t = dd_sub(dd_mul(a, dd_exp(dd_make(-x, 0.0))), DD_ONE);
  return dd_add(dd_make(x, 0.0), t);
}

/* log(1 + x) with small relative error even for tiny x:
   2 atanh(u), u = x / (2 + x), for |x| < 1/4 (then u^2 < 0.021).  */
static dd dd_log1p(double x)
{
  dd u, u2, p;

  if (fabs(x) >= 0.25)
    return dd_log(two_sum(1.0, x)); /* 1 + x is exact as a dd */
  u = dd_div(dd_make(x, 0.0), two_sum(2.0, x));
  u2 = dd_mul(u, u);
  p = DD_INV_ODD[20];
  for (int k = 19; k >= 0; k--)
    p = dd_add(DD_INV_ODD[k], dd_mul(u2, p));
  return dd_mul_d(dd_mul(u, p), 2.0);
}

/* Value of the rounding midpoint between the positive posits u and u + 1:
   the 17-bit posit u followed by a 1 bit (Section 4.1).  0 < u < maxPos. */
static double mid_value16(uint16_t u)
{
  uint32_t x = (uint32_t)((((uint32_t)u << 1) | 1) & 0xFFFF) << 16;
  uint32_t y;
  int k, r;

  if (x & UINT32_C(0x80000000)) {
    k = clz32(~x); /* at most 16: bits 15..0 of ~x are 1 */
    r = k - 1;
  } else {
    k = clz32(x);
    r = -k;
  }
  y = x << (k + 1); /* k + 1 <= 17 */
  return ldexp(1.0 + ldexp((double)(y << 2), -32), 4 * r + (int)(y >> 30));
}

/* Round a positive double-double y = y.hi + y.lo to posit16.  The value is
   compared exactly with the midpoints on either side of the posit nearest
   to y.hi: hi - m is exact when hi and m are close (Sterbenz), and adding
   lo cannot change the sign of a nonzero sum in any rounding mode, so this
   does not assume y is normalized to nearest.  If y is within 2^-70 of a
   midpoint, *ambiguous is set, *mid receives the midpoint and *if_exact
   the result for an exact tie.  */
static uint16_t round_dd16(dd y, int *ambiguous, uint16_t *if_exact,
                           double *mid)
{
  uint16_t c = p16_from_double(y.hi).v; /* positive, nearest to y.hi */

  *ambiguous = 0;
  for (int side = 0; side < 2; side++) {
    uint16_t lo = side ? c : (uint16_t)(c - 1); /* midpoint lo..lo+1 */
    double m, d;

    if (lo == 0 || lo == POSIT16_MAXPOS_BITS)
      continue; /* below minPos or above maxPos: saturation */
    m = mid_value16(lo);
    d = (y.hi - m) + y.lo;
    if (fabs(d) < ldexp(m, -70)) {
      *ambiguous = 1;
      *mid = m;
      *if_exact = (lo & 1) ? (uint16_t)(lo + 1) : lo; /* tie: even */
      return d > 0 ? (uint16_t)(lo + 1) : lo;
    }
    if (side == 0 && d < 0)
      return lo; /* below the lower midpoint */
    if (side == 1 && d > 0)
      return (uint16_t)(lo + 1); /* above the upper midpoint */
  }
  return c;
}

/* Odd form of a positive normal double: v = odd * 2^e.  */
static void odd_form_double(double v, uint64_t *odd, int *e)
{
  uint64_t bits, m;
  int ex;

  memcpy(&bits, &v, sizeof bits);
  ex = (int)((bits >> 52) & 0x7FF) - 1075;
  m = (bits & ((UINT64_C(1) << 52) - 1)) | (UINT64_C(1) << 52);
  while (!(m & 1)) {
    m >>= 1;
    ex++;
  }
  *odd = m;
  *e = ex;
}

/* Is (b * 2^be)^n == t * 2^te exactly?  b and t odd, n != 0.  */
static int int_pow_equals(uint64_t b, int be, long long n, uint64_t t, int te)
{
  if (n > 0) {
    uint64_t p = 1;
    for (long long i = 0; i < n; i++) {
      if (b > 1 && p > t / b)
        return 0; /* b^n > t */
      p *= b;
      if (b == 1)
        break;
    }
    if (p != t)
      return 0;
  } else if (b != 1 || t != 1) {
    return 0; /* b^n with n < 0 is not an odd integer unless b = 1 */
  }
  /* be * n == te, without overflow.  */
  if (be == 0)
    return te == 0;
  return te % be == 0 && te / be == n;
}

/* Saturate, or evaluate e^t and round.  The result has magnitude e^t; the
   caller applies the sign and resolves ties.  */
static uint16_t exp_round16(dd t, int *ambiguous, uint16_t *if_exact,
                            double *mid)
{
  *ambiguous = 0;
  if (t.hi > 40.0) /* e^40 > maxPos = e^38.8 */
    return POSIT16_MAXPOS_BITS;
  if (t.hi < -40.0)
    return POSIT16_MINPOS_BITS;
  return round_dd16(dd_exp(t), ambiguous, if_exact, mid);
}

/* compound(x, n) = (1 + x)^n.  Section 5.1 makes this NaR only at the pole
   x = -1, n < 0.  For x < -1 the result is real: (1 + x)^n has the sign of
   (-1)^n.  For n = 0 it is 1 for every real x, including x = -1, because
   (1 + x)^0 = 1 for all x near -1.  */
posit16_t p16_compoundn(posit16_t x, long long n)
{
  posit16_t c;
  double xd;
  int neg, amb;
  uint16_t r, tie;
  double mid = 0;

  if (x.v == POSIT16_NAR_BITS) {
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  if (n == 0) {
    c.v = POSIT16_ONE_BITS;
    return c;
  }
  if (x.v == 0xC000) { /* x = -1: 0^n */
    c.v = n > 0 ? POSIT16_ZERO_BITS : POSIT16_NAR_BITS;
    return c;
  }
  xd = p16_to_double(x);
  neg = xd < -1.0 && (n % 2 != 0);
  r = exp_round16(dd_mul(xd < -1.0 ? dd_log(two_sum(-1.0, -xd))
                                   : dd_log1p(xd),
                         dd_from_ll(n)),
                  &amb, &tie, &mid);
  if (amb) {
    /* 1 + x = (2^k + X) / 2^k for x = X 2^-k, or 1 + X 2^e.  If its odd
       part exceeds 2^40, no power of it is a midpoint.  */
    uint64_t X, base_odd, mid_odd;
    int ex, mid_e, base_e = 0, exact = 0;
    long long num = 0;

    odd_form16(x.v, &X, &ex);
    if (ex >= 0 && ex <= 40) {
      num = 1 + ((x.v & 0x8000) ? -1 : 1) * (long long)(X << ex);
      base_e = 0;
      exact = 1;
    } else if (ex < 0 && ex >= -40) {
      num = (1LL << -ex) + ((x.v & 0x8000) ? -1 : 1) * (long long)X;
      base_e = ex;
      exact = 1;
    }
    if (exact) {
      base_odd = (uint64_t)(num < 0 ? -num : num);
      while (!(base_odd & 1)) {
        base_odd >>= 1;
        base_e++;
      }
      odd_form_double(mid, &mid_odd, &mid_e);
      if (int_pow_equals(base_odd, base_e, n, mid_odd, mid_e))
        r = tie;
    }
  }
  c.v = neg ? negate_bits16(r) : r;
  return c;
}

/* rootn(x, n) = x^(1/n): NaR for n = 0, for x < 0 with n even (complex),
   and for x = 0 with n < 0 (a pole).  For odd n a negative x has the
   negative real root.  */
posit16_t p16_rootn(posit16_t x, long long n)
{
  posit16_t c;
  int neg, amb;
  uint16_t r, tie;
  double mid = 0;

  if (x.v == POSIT16_NAR_BITS || n == 0) {
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  if (x.v == POSIT16_ZERO_BITS) {
    c.v = n > 0 ? POSIT16_ZERO_BITS : POSIT16_NAR_BITS;
    return c;
  }
  neg = (x.v & 0x8000) != 0;
  if (neg && n % 2 == 0) {
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  r = exp_round16(dd_div(dd_log(dd_make(fabs(p16_to_double(x)), 0.0)),
                         dd_from_ll(n)),
                  &amb, &tie, &mid);
  if (amb) {
    /* x^(1/n) = v  <=>  v^n = |x|.  For posit16 this never finds a tie (a
       midpoint whose n-th power is a posit would need a short significand,
       which midpoints only have beyond 2^+-44, where |n| >= 2 overflows);
       the check is kept so the code does not depend on that argument.  */
    uint64_t X, mid_odd;
    int ex, mid_e;

    odd_form16(x.v, &X, &ex);
    odd_form_double(mid, &mid_odd, &mid_e);
    if (int_pow_equals(mid_odd, mid_e, n, X, ex))
      r = tie;
  }
  c.v = neg ? negate_bits16(r) : r;
  return c;
}

/* ---------- 5.11 Functions involving quire value arguments ---------- */

/* See posit.h for the quire16_t layout: a 256-bit 2's complement integer,
   least significant limb first, times 2^-112.  Every posit16 (a 12-bit
   significand times 2^-56 .. 2^56) and every product of two posit16 values
   (2^-112 .. 2^112) is an exact multiple of 2^-112 below 2^225, so
   conversion and accumulation are exact.  The 31 carry-guard bits above
   bit 224 absorb at least 2^31 - 1 maximal products before the integer
   can overflow; an overflow gives NaR (Section 5.11).  The NaR pattern
   (the sign bit alone) is also the most negative integer, -2^255, so an
   exact result of -2^143 is NaR too: it has no other encoding.  */

_Static_assert(sizeof(quire16_t) == 32, "quire16_t must be 4 x 64 bits");

#define Q16_SIGN UINT64_C(0x8000000000000000)
#define Q16_FRAC_BITS 112 /* value = integer * 2^-112 */

static int q16_is_nar(quire16_t q)
{
  return q.v[3] == Q16_SIGN && (q.v[2] | q.v[1] | q.v[0]) == 0;
}

/* -q in 2's complement (the NaR pattern maps to itself).  */
static quire16_t q16_negate(quire16_t q)
{
  quire16_t r;
  uint64_t carry = 1;

  for (int i = 0; i < 4; i++) {
    r.v[i] = ~q.v[i] + carry;
    carry = carry && r.v[i] == 0;
  }
  return r;
}

/* a + b; NaR on overflow.  Neither argument may be NaR.  */
static quire16_t q16_add(quire16_t a, quire16_t b)
{
  quire16_t r;
  uint64_t carry = 0;

  for (int i = 0; i < 4; i++) {
    uint64_t t = a.v[i] + carry;
    carry = t < carry;
    r.v[i] = t + b.v[i];
    carry += r.v[i] < t;
  }
  /* Overflow: both operands have the same sign and the result does not. */
  if ((((a.v[3] ^ r.v[3]) & (b.v[3] ^ r.v[3])) & Q16_SIGN) != 0)
    return QUIRE16_NAR;
  return r;
}

/* m * 2^s as a quire.  If s < 0, the bits shifted out must be zero, and
   m * 2^s must be below 2^255.  */
static quire16_t q16_shifted(uint64_t m, int s)
{
  quire16_t q = QUIRE16_ZERO_INIT;
  int w, b;

  if (s < 0) {
    m >>= -s;
    s = 0;
  }
  w = s / 64;
  b = s % 64;
  q.v[w] = m << b;
  if (b != 0 && w < 3)
    q.v[w + 1] = m >> (64 - b);
  return q;
}

/* The exact quire value of a posit that is not NaR.  */
static quire16_t q16_from_posit(uint16_t p)
{
  unpacked16 u;
  quire16_t q;

  if (p == POSIT16_ZERO_BITS)
    return QUIRE16_ZERO;
  u = decode16(p);
  /* value = sig * 2^(scale - 31), so the integer is
     sig * 2^(scale - 31 + 112), a shift of 25 .. 137.  */
  q = q16_shifted(u.sig, u.scale - 31 + Q16_FRAC_BITS);
  return u.sign ? q16_negate(q) : q;
}

/* The exact quire value of a * b, neither of them NaR.  */
static quire16_t q16_product(uint16_t a, uint16_t b)
{
  unpacked16 ua, ub;
  quire16_t q;

  if (a == POSIT16_ZERO_BITS || b == POSIT16_ZERO_BITS)
    return QUIRE16_ZERO;
  ua = decode16(a);
  ub = decode16(b);
  /* The significands have at most 12 bits: sig >> 20 is exact.  value =
     m * 2^(sa + sb - 22), so the integer is m * 2^(sa + sb + 90), a shift
     of -22 .. 202.  For negative shifts the product is still a multiple
     of 2^-112, so only zero bits are shifted out.  */
  q = q16_shifted((uint64_t)(ua.sig >> 20) * (ub.sig >> 20),
                  ua.scale + ub.scale - 22 + Q16_FRAC_BITS);
  return ua.sign != ub.sign ? q16_negate(q) : q;
}

quire16_t p16_ptoq(posit16_t a)
{
  return a.v == POSIT16_NAR_BITS ? QUIRE16_NAR : q16_from_posit(a.v);
}

quire16_t p16_qneg(quire16_t q)
{
  return q16_negate(q); /* NaR stays NaR */
}

quire16_t p16_qabs(quire16_t q)
{
  return (q.v[3] & Q16_SIGN) ? q16_negate(q) : q; /* NaR stays NaR */
}

quire16_t p16_qadd(quire16_t q, posit16_t a)
{
  if (q16_is_nar(q) || a.v == POSIT16_NAR_BITS)
    return QUIRE16_NAR;
  return q16_add(q, q16_from_posit(a.v));
}

quire16_t p16_qsub(quire16_t q, posit16_t a)
{
  if (q16_is_nar(q) || a.v == POSIT16_NAR_BITS)
    return QUIRE16_NAR;
  return q16_add(q, q16_from_posit(negate_bits16(a.v)));
}

quire16_t p16_qaddq(quire16_t q, quire16_t t)
{
  if (q16_is_nar(q) || q16_is_nar(t))
    return QUIRE16_NAR;
  return q16_add(q, t);
}

quire16_t p16_qsubq(quire16_t q, quire16_t t)
{
  if (q16_is_nar(q) || q16_is_nar(t))
    return QUIRE16_NAR;
  return q16_add(q, q16_negate(t)); /* -t cannot overflow: t is not NaR */
}

quire16_t p16_qmuladd(quire16_t q, posit16_t a, posit16_t b)
{
  if (q16_is_nar(q) || a.v == POSIT16_NAR_BITS || b.v == POSIT16_NAR_BITS)
    return QUIRE16_NAR;
  return q16_add(q, q16_product(a.v, b.v));
}

quire16_t p16_qmulsub(quire16_t q, posit16_t a, posit16_t b)
{
  if (q16_is_nar(q) || a.v == POSIT16_NAR_BITS || b.v == POSIT16_NAR_BITS)
    return QUIRE16_NAR;
  return q16_add(q, q16_product(negate_bits16(a.v), b.v));
}

/* Rounds per Section 4.1: the top 63 bits of the magnitude become the
   significand and everything below them the sticky bit.  */
posit16_t p16_qtop(quire16_t q)
{
  posit16_t r;
  int sign, i, top, shift, w, b, sticky = 0;
  uint64_t sig;

  if (q16_is_nar(q)) {
    r.v = POSIT16_NAR_BITS;
    return r;
  }
  sign = (q.v[3] & Q16_SIGN) != 0;
  if (sign)
    q = q16_negate(q); /* below 2^255, since q is not NaR */
  for (i = 3; i >= 0 && q.v[i] == 0; i--)
    continue;
  if (i < 0) {
    r.v = POSIT16_ZERO_BITS;
    return r;
  }
  top = 64 * i + 63 - clz64(q.v[i]); /* index of the leading 1 */
  shift = top - 62; /* bit that lands at bit 0 of sig */
  if (shift <= 0) {
    sig = q.v[0] << -shift;
  } else {
    w = shift / 64;
    b = shift % 64;
    sig = q.v[w] >> b;
    if (b != 0 && w < 3)
      sig |= q.v[w + 1] << (64 - b);
    sticky = b != 0 && (q.v[w] & ((UINT64_C(1) << b) - 1)) != 0;
    for (int j = 0; j < w; j++)
      sticky |= q.v[j] != 0;
  }
  r.v = encode16(sign, top - Q16_FRAC_BITS, sig, sticky);
  return r;
}

/* ---------- 6.3 Conversions to and from decimal character strings ---------- */

/* A small fixed-size unsigned bignum, for exact comparisons between a
   decimal N * 10^q and a dyadic M * 2^e.  In the parser N has at most 101
   digits (336 bits) and -119 <= q <= 17; midpoints have M < 2^14 and
   -70 < e < 60.  The largest operand is then below 2^600.  */
#define BIG_LIMBS 24 /* 768 bits */

typedef struct {
  uint32_t w[BIG_LIMBS]; /* least significant first */
  int n;                 /* limbs in use; w[n..] are 0 */
} big;

static void big_set(big *b, uint64_t x)
{
  memset(b->w, 0, sizeof b->w);
  b->w[0] = (uint32_t)x;
  b->w[1] = (uint32_t)(x >> 32);
  b->n = b->w[1] ? 2 : b->w[0] ? 1 : 0;
}

/* b = b * m + a.  */
static void big_mul_add(big *b, uint32_t m, uint32_t a)
{
  uint64_t c = a;
  for (int i = 0; i < b->n; i++) {
    c += (uint64_t)b->w[i] * m;
    b->w[i] = (uint32_t)c;
    c >>= 32;
  }
  if (c != 0 && b->n < BIG_LIMBS)
    b->w[b->n++] = (uint32_t)c;
}

static void big_mul_pow5(big *b, int k)
{
  for (; k >= 13; k -= 13)
    big_mul_add(b, UINT32_C(1220703125), 0); /* 5^13 */
  if (k > 0) {
    uint32_t m = 1;
    while (k-- > 0)
      m *= 5;
    big_mul_add(b, m, 0);
  }
}

static void big_shl(big *b, int bits)
{
  int limbs = bits / 32, r = bits % 32;

  if (b->n == 0 || bits == 0)
    return;
  for (int i = b->n - 1 + limbs + 1; i >= 0; i--) {
    uint64_t hi = (i - limbs < b->n && i - limbs >= 0) ? b->w[i - limbs] : 0;
    uint64_t lo = (i - limbs - 1 >= 0 && i - limbs - 1 < b->n)
                      ? b->w[i - limbs - 1]
                      : 0;
    uint32_t v = (uint32_t)((hi << r) | (r ? lo >> (32 - r) : 0));
    if (i < BIG_LIMBS)
      b->w[i] = v;
  }
  b->n += limbs + 1;
  if (b->n > BIG_LIMBS)
    b->n = BIG_LIMBS;
  while (b->n > 0 && b->w[b->n - 1] == 0)
    b->n--;
}

static int big_cmp(const big *a, const big *b)
{
  if (a->n != b->n)
    return a->n < b->n ? -1 : 1;
  for (int i = a->n - 1; i >= 0; i--)
    if (a->w[i] != b->w[i])
      return a->w[i] < b->w[i] ? -1 : 1;
  return 0;
}

/* Sign of N * 10^q - M * 2^e, for N, M > 0.  */
static int cmp_dec_bin(const big *n, int q, uint64_t m, int e)
{
  big l = *n, r;
  int t = q < e ? q : e;

  big_set(&r, m);
  if (q > 0)
    big_mul_pow5(&l, q); /* N 10^q = N 5^q 2^q */
  else
    big_mul_pow5(&r, -q); /* times 5^-q on both sides */
  big_shl(&l, q - t);
  big_shl(&r, e - t);
  return big_cmp(&l, &r);
}

/* The midpoint between the positive posits u and u + 1 as M * 2^e.  */
static void mid_dyadic16(uint16_t u, uint64_t *m, int *e)
{
  int ex;
  double f = frexp(mid_value16(u), &ex); /* exact: 13 bits */
  *m = (uint64_t)ldexp(f, 53);
  *e = ex - 53;
}

/* N * 10^q > 0 rounded to a positive posit per Section 4.1.  guess is an
   approximation of the value, used only as a starting point.  */
static uint16_t round_decimal16(const big *n, int q, double guess)
{
  uint16_t c = p16_from_double(guess).v; /* in [minPos, maxPos] */
  uint64_t m;
  int e, r;

  for (;;) {
    if (c > POSIT16_MINPOS_BITS) {
      mid_dyadic16((uint16_t)(c - 1), &m, &e);
      r = cmp_dec_bin(n, q, m, e);
      if (r < 0) {
        c--;
        continue;
      }
      if (r == 0)
        return (c & 1) ? (uint16_t)(c - 1) : c; /* tie: even */
    }
    if (c < POSIT16_MAXPOS_BITS) {
      mid_dyadic16(c, &m, &e);
      r = cmp_dec_bin(n, q, m, e);
      if (r > 0) {
        c++;
        continue;
      }
      if (r == 0)
        return (c & 1) ? (uint16_t)(c + 1) : c;
    }
    return c;
  }
}

static int is_space(char c)
{
  return c == ' ' || c == '\t' || c == '\n' || c == '\v' || c == '\f'
         || c == '\r';
}

static int is_digit(char c)
{
  return c >= '0' && c <= '9';
}

#define DEC_DIGITS 100 /* significant digits kept exactly */
#define EXP_CLAMP 1000000L

posit16_t p16_from_str(const char *s, bool *valid)
{
  posit16_t r = { .v = POSIT16_NAR_BITS };
  big n;
  int neg = 0, sticky = 0, ndig = 0, nlead = 0, any = 0;
  long q = 0, ex = 0;
  uint64_t lead = 0; /* the first 19 significant digits, for the guess */
  bool ok = false;

  big_set(&n, 0);
  while (is_space(*s))
    s++;
  if (s[0] == 'N' && s[1] == 'a' && s[2] == 'R') {
    s += 3;
    ok = true; /* r is NaR */
    goto tail;
  }
  if (*s == '+' || *s == '-')
    neg = *s++ == '-';
  for (int point = 0;; s++) {
    if (*s == '.' && !point) {
      point = 1;
      continue;
    }
    if (!is_digit(*s))
      break;
    any = 1;
    if (ndig == 0 && *s == '0') { /* leading zero */
      q -= point;
      continue;
    }
    if (ndig < DEC_DIGITS) {
      big_mul_add(&n, 10, (uint32_t)(*s - '0'));
      if (nlead < 19) {
        lead = 10 * lead + (uint64_t)(*s - '0');
        nlead++;
      }
      ndig++;
      q -= point;
    } else {
      sticky |= *s != '0';
      q += !point;
    }
    if (q < -EXP_CLAMP)
      q = -EXP_CLAMP; /* only reached by absurdly long inputs */
    if (q > EXP_CLAMP)
      q = EXP_CLAMP;
  }
  if (!any)
    goto done; /* no digits: invalid */
  if (*s == 'e' || *s == 'E') {
    int eneg = 0, edig = 0;
    s++;
    if (*s == '+' || *s == '-')
      eneg = *s++ == '-';
    for (; is_digit(*s); s++, edig++)
      if (ex < EXP_CLAMP)
        ex = 10 * ex + (*s - '0');
    if (!edig)
      goto done;
    q += eneg ? -ex : ex;
  }
  ok = true;
  if (ndig == 0) {
    r.v = POSIT16_ZERO_BITS;
  } else {
    long mag; /* the value is in [10^mag, 10^(mag+1)) */
    if (sticky) { /* a digit 1 below the kept digits stands for the rest */
      big_mul_add(&n, 10, 1);
      ndig++;
      q--;
    }
    mag = q + ndig - 1;
    if (mag >= 18) /* above 10^18 > maxPos */
      r.v = POSIT16_MAXPOS_BITS;
    else if (mag <= -19) /* below 10^-18 < minPos */
      r.v = POSIT16_MINPOS_BITS;
    else
      r.v = round_decimal16(&n, (int)q,
                            (double)lead * pow(10.0, (double)(mag - nlead + 1)));
    if (neg)
      r.v = negate_bits16(r.v);
  }
tail:
  while (is_space(*s))
    s++;
  if (*s != '\0') {
    ok = false;
    r.v = POSIT16_NAR_BITS;
  }
done:
  if (!ok)
    r.v = POSIT16_NAR_BITS;
  if (valid)
    *valid = ok;
  return r;
}

/* x = M * 2^e > 0 rounded to the shortest decimal D * 10^q (D with at most
   five digits, or more if ever needed) that converts back to the posit p.
   Among the shortest, the nearest to x; ties to an even last digit.  */
static void shortest16(uint16_t p, uint64_t m, int e, double x, uint64_t *d,
                       int *q)
{
  big one, t;
  int k = (int)floor(log10(x));

  /* Make 10^k <= x < 10^(k+1) exactly.  */
  big_set(&one, 1);
  while (cmp_dec_bin(&one, k, m, e) > 0)
    k--;
  while (cmp_dec_bin(&one, k + 1, m, e) <= 0)
    k++;

  for (int nd = 1;; nd++) {
    int qq = k - nd + 1;
    uint64_t f = (uint64_t)floor(x / pow(10.0, qq)), c;
    int okf, okc;

    /* Make f * 10^qq <= x < (f + 1) * 10^qq exactly.  */
    for (;;) {
      big_set(&t, f);
      if (f > 0 && cmp_dec_bin(&t, qq, m, e) > 0) {
        f--;
        continue;
      }
      big_set(&t, f + 1);
      if (cmp_dec_bin(&t, qq, m, e) <= 0) {
        f++;
        continue;
      }
      break;
    }
    big_set(&t, f);
    if (cmp_dec_bin(&t, qq, m, e) == 0) { /* x is exactly f * 10^qq */
      *d = f;
      *q = qq;
      return;
    }
    c = f + 1;
    okf = f > 0 && round_decimal16(&t, qq, (double)f * pow(10.0, qq)) == p;
    big_set(&t, c);
    okc = round_decimal16(&t, qq, (double)c * pow(10.0, qq)) == p;
    if (okf && okc) { /* the nearer, comparing x with (f + 1/2) 10^qq */
      int r;
      big_set(&t, 10 * f + 5);
      r = cmp_dec_bin(&t, qq - 1, m, e);
      okf = r > 0 || (r == 0 && f % 2 == 0);
      okc = !okf;
    }
    if (okf || okc) {
      *d = okf ? f : c;
      *q = qq;
      return;
    }
  }
}

int p16_to_str(char *s, size_t size, posit16_t a)
{
  char buf[40], digits[24];
  int len = 0, nd, k;

  if (a.v == POSIT16_NAR_BITS) {
    len = sprintf(buf, "NaR");
  } else if (a.v == POSIT16_ZERO_BITS) {
    len = sprintf(buf, "0");
  } else {
    uint16_t p = (a.v & 0x8000) ? negate_bits16(a.v) : a.v;
    unpacked16 u = decode16(p);
    uint64_t d;
    int q;

    /* 12 significant bits: value = (sig >> 20) * 2^(scale - 11).  */
    shortest16(p, u.sig >> 20, u.scale - 11, p16_to_double((posit16_t){ p }),
               &d, &q);
    while (d % 10 == 0) {
      d /= 10;
      q++;
    }
    nd = sprintf(digits, "%llu", (unsigned long long)d);
    k = q + nd - 1; /* value = d.ddd * 10^k */
    if (a.v & 0x8000)
      buf[len++] = '-';
    if (k >= -4 && k <= 5) { /* fixed notation, like %g */
      if (k >= 0) {
        for (int i = 0; i <= k; i++)
          buf[len++] = i < nd ? digits[i] : '0';
        if (nd > k + 1) {
          buf[len++] = '.';
          for (int i = k + 1; i < nd; i++)
            buf[len++] = digits[i];
        }
      } else {
        buf[len++] = '0';
        buf[len++] = '.';
        for (int i = 0; i < -k - 1; i++)
          buf[len++] = '0';
        for (int i = 0; i < nd; i++)
          buf[len++] = digits[i];
      }
    } else { /* d.ddde+kk */
      buf[len++] = digits[0];
      if (nd > 1) {
        buf[len++] = '.';
        for (int i = 1; i < nd; i++)
          buf[len++] = digits[i];
      }
      len += sprintf(buf + len, "e%c%02d", k < 0 ? '-' : '+', k < 0 ? -k : k);
    }
    buf[len] = '\0';
  }
  if (size > 0) {
    size_t n = (size_t)len < size - 1 ? (size_t)len : size - 1;
    memcpy(s, buf, n);
    s[n] = '\0';
  }
  return len;
}

/* ---------- 6.4 Conversions to and from integer formats ---------- */

/* The posit rounded to the nearest integer, ties to even, as a signed
   magnitude: |a| <= maxPos = 2^56, so it fits in 64 bits.  Returns 0 for
   NaR.  */
static int round_to_integer16(posit16_t a, int *neg, uint64_t *mag)
{
  uint16_t r;
  unpacked16 u;

  if (a.v == POSIT16_NAR_BITS)
    return 0;
  r = p16_nearest(a).v;
  *neg = 0;
  *mag = 0;
  if (r == POSIT16_ZERO_BITS)
    return 1;
  u = decode16(r); /* an integer, so 0 <= scale <= 56 */
  *neg = u.sign;
  *mag = u.scale <= 31 ? u.sig >> (31 - u.scale)
                       : (uint64_t)u.sig << (u.scale - 31);
  return 1;
}

/* The rounded value if it is in [-2^(bits-1), 2^(bits-1) - 1], else the
   MSB pattern, which is the type's minimum.  (A value that rounds to the
   minimum gives the same bits as an error; Section 6.4 allows no other
   encoding.)  */
static int64_t to_signed16(posit16_t a, int bits)
{
  uint64_t mag, lim = UINT64_C(1) << (bits - 1); /* |minimum| */
  int neg;

  if (!round_to_integer16(a, &neg, &mag) || mag > lim - !neg)
    return -(int64_t)(lim - 1) - 1;
  return neg ? -(int64_t)mag : (int64_t)mag;
}

/* The rounded value if it is in [0, 2^bits - 1], else the MSB pattern
   2^(bits-1).  */
static uint64_t to_unsigned16(posit16_t a, int bits)
{
  uint64_t mag, msb = UINT64_C(1) << (bits - 1);
  int neg;

  if (!round_to_integer16(a, &neg, &mag) || (neg && mag != 0)
      || (mag >> (bits - 1)) > 1)
    return msb;
  return mag;
}

int8_t p16_to_i8(posit16_t a) { return (int8_t)to_signed16(a, 8); }
int16_t p16_to_i16(posit16_t a) { return (int16_t)to_signed16(a, 16); }
int32_t p16_to_i32(posit16_t a) { return (int32_t)to_signed16(a, 32); }
int64_t p16_to_i64(posit16_t a) { return to_signed16(a, 64); }
uint8_t p16_to_u8(posit16_t a) { return (uint8_t)to_unsigned16(a, 8); }
uint16_t p16_to_u16(posit16_t a) { return (uint16_t)to_unsigned16(a, 16); }
uint32_t p16_to_u32(posit16_t a) { return (uint32_t)to_unsigned16(a, 32); }
uint64_t p16_to_u64(posit16_t a) { return to_unsigned16(a, 64); }

/* sign * mag rounded per Section 4.1.  */
static posit16_t from_magnitude16(int neg, uint64_t mag)
{
  posit16_t r;
  int lz;

  if (mag == 0) {
    r.v = POSIT16_ZERO_BITS;
    return r;
  }
  lz = clz64(mag);
  mag <<= lz; /* leading 1 at bit 63 */
  /* Hidden bit at 62: the bit shifted out goes to sticky.  */
  r.v = encode16(neg, 63 - lz, mag >> 1, (int)(mag & 1));
  return r;
}

static posit16_t from_signed16(int64_t x, int bits)
{
  uint64_t lim = UINT64_C(1) << (bits - 1);
  uint64_t mag = x < 0 ? 0 - (uint64_t)x : (uint64_t)x;

  if (x < 0 && mag == lim) { /* MSB set, all other bits 0 */
    posit16_t r = { .v = POSIT16_NAR_BITS };
    return r;
  }
  return from_magnitude16(x < 0, mag);
}

static posit16_t from_unsigned16(uint64_t x, int bits)
{
  if (x == UINT64_C(1) << (bits - 1)) { /* MSB set, all other bits 0 */
    posit16_t r = { .v = POSIT16_NAR_BITS };
    return r;
  }
  return from_magnitude16(0, x);
}

posit16_t p16_from_i8(int8_t x) { return from_signed16(x, 8); }
posit16_t p16_from_i16(int16_t x) { return from_signed16(x, 16); }
posit16_t p16_from_i32(int32_t x) { return from_signed16(x, 32); }
posit16_t p16_from_i64(int64_t x) { return from_signed16(x, 64); }
posit16_t p16_from_u8(uint8_t x) { return from_unsigned16(x, 8); }
posit16_t p16_from_u16(uint16_t x) { return from_unsigned16(x, 16); }
posit16_t p16_from_u32(uint32_t x) { return from_unsigned16(x, 32); }
posit16_t p16_from_u64(uint64_t x) { return from_unsigned16(x, 64); }

/* ---------- Conversions to and from IEEE 754 float and double ---------- */

#define FLOAT_QNAN_BITS UINT32_C(0x7FC00000)
#define DOUBLE_QNAN_BITS UINT64_C(0x7FF8000000000000)

/* posit16 has at most 11 fraction bits and scales in [-56, 56], well inside
   the normal range of both float (8 bits of exponent) and double, so these
   conversions are exact.  */
float p16_to_float(posit16_t a)
{
  uint32_t bits;
  float f;

  if (a.v == POSIT16_NAR_BITS) {
    bits = FLOAT_QNAN_BITS;
  } else if (a.v == POSIT16_ZERO_BITS) {
    bits = 0;
  } else {
    unpacked16 u = decode16(a.v);
    /* Fraction bits 30..20 of sig go to float bits 22..12; the bits shifted
       out are zero.  */
    bits = ((uint32_t)u.sign << 31) | ((uint32_t)(u.scale + 127) << 23)
           | ((u.sig & UINT32_C(0x7FFFFFFF)) >> 8);
  }
  memcpy(&f, &bits, sizeof f);
  return f;
}

double p16_to_double(posit16_t a)
{
  uint64_t bits;
  double d;

  if (a.v == POSIT16_NAR_BITS) {
    bits = DOUBLE_QNAN_BITS;
  } else if (a.v == POSIT16_ZERO_BITS) {
    bits = 0;
  } else {
    unpacked16 u = decode16(a.v);
    bits = ((uint64_t)u.sign << 63) | ((uint64_t)(u.scale + 1023) << 52)
           | ((uint64_t)(u.sig & UINT32_C(0x7FFFFFFF)) << 21);
  }
  memcpy(&d, &bits, sizeof d);
  return d;
}

posit16_t p16_from_float(float x)
{
  posit16_t c;
  uint32_t bits, mant;
  int sign, bexp, scale;
  uint64_t sig;

  memcpy(&bits, &x, sizeof bits);
  sign = (int)(bits >> 31);
  bexp = (int)((bits >> 23) & 0xFF);
  mant = bits & UINT32_C(0x7FFFFF);

  if (bexp == 0xFF) { /* infinity or NaN */
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  if (bexp == 0) {
    int top;

    if (mant == 0) { /* +0 or -0 */
      c.v = POSIT16_ZERO_BITS;
      return c;
    }
    /* Subnormal: mant * 2^-149.  */
    top = 31 - clz32(mant);
    scale = top - 149;
    sig = (uint64_t)mant << (62 - top);
  } else {
    scale = bexp - 127;
    sig = (uint64_t)(mant | UINT32_C(0x800000)) << 39;
  }
  c.v = encode16(sign, scale, sig, 0);
  return c;
}

posit16_t p16_from_double(double x)
{
  posit16_t c;
  uint64_t bits, mant, sig;
  int sign, bexp, scale;

  memcpy(&bits, &x, sizeof bits);
  sign = (int)(bits >> 63);
  bexp = (int)((bits >> 52) & 0x7FF);
  mant = bits & ((UINT64_C(1) << 52) - 1);

  if (bexp == 0x7FF) { /* infinity or NaN */
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  if (bexp == 0) {
    int top;

    if (mant == 0) { /* +0 or -0 */
      c.v = POSIT16_ZERO_BITS;
      return c;
    }
    /* Subnormal: mant * 2^-1074.  */
    top = 63 - clz64(mant);
    scale = top - 1074;
    sig = mant << (62 - top);
  } else {
    scale = bexp - 1023;
    sig = (mant | (UINT64_C(1) << 52)) << 10;
  }
  c.v = encode16(sign, scale, sig, 0);
  return c;
}

/* ---------- Conversions to and from long double ---------- */

long double p16_to_long_double(posit16_t a)
{
  return (long double)p16_to_double(a); /* exact; NaR stays a quiet NaN */
}

posit16_t p16_from_long_double(long double x)
{
  posit16_t c;
  long double m, t;
  uint64_t hi;
  int e, sign;

  if (isnan(x) || isinf(x)) {
    c.v = POSIT16_NAR_BITS;
    return c;
  }
  if (x == 0.0L) {
    c.v = POSIT16_ZERO_BITS;
    return c;
  }
  sign = x < 0.0L;
  m = frexpl(sign ? -x : x, &e); /* exact: x = m 2^e, 1/2 <= m < 1 */
  /* t = m 2^63 is in [2^62, 2^63), exactly.  Its integer part becomes the
     significand with the hidden bit at 62; any fraction (formats with more
     than 63 significand bits) is the sticky bit.  The conversion to an
     integer truncates and the subtraction is exact, so neither depends
     on the rounding mode.  */
  t = ldexpl(m, 63);
  hi = (uint64_t)t;
  c.v = encode16(sign, e - 1, hi, t - (long double)hi != 0.0L);
  return c;
}
