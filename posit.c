/* A C11 implementation of posit arithmetic (2022 standard).

   posit16: n = 16, es = 2.  minPos = 2^-56, maxPos = 2^56.
   posit32: n = 32, es = 2.  minPos = 2^-120, maxPos = 2^120 (from the
   "posit32" banner below on).
   posit8:  n = 8, es = 2.  minPos = 2^-24, maxPos = 2^24 (from the
   "posit8" banner below on).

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

/* A parsed decimal: (-1)^neg * n * 10^q, n with ndig digits (ndig == 0
   for zero).  lead holds the first nlead <= 19 digits, for a starting
   guess.  */
typedef struct {
  int neg;
  big n;
  int ndig;
  long q;
  uint64_t lead;
  int nlead;
} decimal;

/* Parses the syntax documented in posit.h.  Returns 0 for invalid input,
   1 for "NaR" and 2 for a number.  Digits beyond the first DEC_DIGITS
   significant ones only count through whether any is nonzero: a digit 1
   is appended in their place.  */
static int parse_decimal(const char *s, decimal *d)
{
  int sticky = 0, any = 0, kind = 2;
  long ex = 0;

  d->neg = 0;
  d->ndig = 0;
  d->q = 0;
  d->lead = 0;
  d->nlead = 0;
  big_set(&d->n, 0);
  while (is_space(*s))
    s++;
  if (s[0] == 'N' && s[1] == 'a' && s[2] == 'R') {
    s += 3;
    kind = 1;
    goto tail;
  }
  if (*s == '+' || *s == '-')
    d->neg = *s++ == '-';
  for (int point = 0;; s++) {
    if (*s == '.' && !point) {
      point = 1;
      continue;
    }
    if (!is_digit(*s))
      break;
    any = 1;
    if (d->ndig == 0 && *s == '0') { /* leading zero */
      d->q -= point;
      continue;
    }
    if (d->ndig < DEC_DIGITS) {
      big_mul_add(&d->n, 10, (uint32_t)(*s - '0'));
      if (d->nlead < 19) {
        d->lead = 10 * d->lead + (uint64_t)(*s - '0');
        d->nlead++;
      }
      d->ndig++;
      d->q -= point;
    } else {
      sticky |= *s != '0';
      d->q += !point;
    }
    if (d->q < -EXP_CLAMP)
      d->q = -EXP_CLAMP; /* only reached by absurdly long inputs */
    if (d->q > EXP_CLAMP)
      d->q = EXP_CLAMP;
  }
  if (!any)
    return 0; /* no digits */
  if (*s == 'e' || *s == 'E') {
    int eneg = 0, edig = 0;
    s++;
    if (*s == '+' || *s == '-')
      eneg = *s++ == '-';
    for (; is_digit(*s); s++, edig++)
      if (ex < EXP_CLAMP)
        ex = 10 * ex + (*s - '0');
    if (!edig)
      return 0;
    d->q += eneg ? -ex : ex;
  }
  if (d->ndig > 0 && sticky) { /* a digit 1 stands for the rest */
    big_mul_add(&d->n, 10, 1);
    d->ndig++;
    d->q--;
  }
tail:
  while (is_space(*s))
    s++;
  return *s == '\0' ? kind : 0;
}

/* The starting guess for round_decimal16 and round_decimal32.  */
static double decimal_guess(const decimal *d)
{
  long mag = d->q + d->ndig - 1;
  return (double)d->lead * pow(10.0, (double)(mag - d->nlead + 1));
}

posit16_t p16_from_str(const char *s, bool *valid)
{
  posit16_t r = { .v = POSIT16_NAR_BITS };
  decimal d;
  int kind = parse_decimal(s, &d);

  if (kind == 2) {
    if (d.ndig == 0) {
      r.v = POSIT16_ZERO_BITS;
    } else {
      long mag = d.q + d.ndig - 1; /* the value is in [10^mag, 10^(mag+1)) */
      if (mag >= 18) /* above 10^18 > maxPos */
        r.v = POSIT16_MAXPOS_BITS;
      else if (mag <= -19) /* below 10^-18 < minPos */
        r.v = POSIT16_MINPOS_BITS;
      else
        r.v = round_decimal16(&d.n, (int)d.q, decimal_guess(&d));
      if (d.neg)
        r.v = negate_bits16(r.v);
    }
  }
  if (valid)
    *valid = kind != 0;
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

/* Formats (-1)^neg * d * 10^q (d > 0) into buf: fixed notation from
   1e-4 to below 1e6, %g-style exponent notation otherwise.  Returns the
   length.  */
static int format_decimal(char *buf, int neg, uint64_t d, int q)
{
  char digits[24];
  int len = 0, nd, k;

  while (d % 10 == 0) {
    d /= 10;
    q++;
  }
  nd = sprintf(digits, "%llu", (unsigned long long)d);
  k = q + nd - 1; /* value = d.ddd * 10^k */
  if (neg)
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
  return len;
}

/* snprintf-style output of the len-byte string buf.  */
static int copy_out(char *s, size_t size, const char *buf, int len)
{
  if (size > 0) {
    size_t n = (size_t)len < size - 1 ? (size_t)len : size - 1;
    memcpy(s, buf, n);
    s[n] = '\0';
  }
  return len;
}

int p16_to_str(char *s, size_t size, posit16_t a)
{
  char buf[40];
  int len;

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
    len = format_decimal(buf, (a.v & 0x8000) != 0, d, q);
  }
  return copy_out(s, size, buf, len);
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

/* ======================================================================

   posit32: n = 32, es = 2.  minPos = 2^-120, maxPos = 2^120.

   The posit32 code follows the posit16 code above, function by function.
   Decoding gives the same unpacked form (the significand still fits in 32
   bits: a hidden bit and at most 27 fraction bits), and encode32 rounds a
   63-bit significand exactly as encode16 does.  The differences are in
   the functions whose posit16 versions relied on exhaustive search or on
   double precision being far wider than the format; see the comments at
   each.

   ====================================================================== */

typedef struct {
  int sign;
  int scale;
  uint32_t sig; /* hidden bit at bit 31, so 2^31 <= sig < 2^32 */
} unpacked32;

#define SCALE32_MAX 120 /* maxPos = 2^120 */
#define SCALE32_MIN (-120) /* minPos = 2^-120 */

static uint32_t negate_bits32(uint32_t p)
{
  return (uint32_t)(UINT32_C(0) - p);
}

static posit32_t mk32(uint32_t v)
{
  posit32_t c;
  c.v = v;
  return c;
}

/* p must not be zero or NaR.  */
static unpacked32 decode32(uint32_t p)
{
  unpacked32 u;
  uint64_t x, y;
  int k, r, e;

  u.sign = (int)(p >> 31);
  if (u.sign)
    p = negate_bits32(p);

  /* The 31 bits after the sign go to bits 63..33 of x.  */
  x = (uint64_t)p << 33;
  if (x >> 63) {
    k = clz64(~x); /* run of 1s; at most 31 since bits 32..0 of ~x are 1 */
    r = k - 1;
  } else {
    k = clz64(x); /* run of 0s; x != 0 because p != 0 */
    r = -k;
  }
  y = x << (k + 1); /* k + 1 <= 32 */
  e = (int)(y >> 62);
  u.scale = 4 * r + e;
  u.sig = UINT32_C(0x80000000) | (uint32_t)((y << 2) >> 33);
  return u;
}

/* Round and encode the positive value 2^scale * sig / 2^62, where
   2^62 <= sig < 2^63, as encode16 does.  */
static uint32_t encode32(int sign, int scale, uint64_t sig, int sticky)
{
  uint32_t p;

  if (scale >= SCALE32_MAX) {
    p = POSIT32_MAXPOS_BITS;
  } else if (scale < SCALE32_MIN) {
    p = POSIT32_MINPOS_BITS;
  } else {
    int r = scale >= 0 ? scale / 4 : -((3 - scale) / 4);
    int e = scale - 4 * r;
    int len; /* regime length including terminator, <= 31 here */
    uint64_t regime, frac, str;
    int guard;

    if (r >= 0) {
      len = r + 2;
      regime = ((UINT64_C(1) << (r + 1)) - 1) << 1;
    } else {
      len = 1 - r;
      regime = 1;
    }
    frac = sig & ((UINT64_C(1) << 62) - 1);
    str = regime << (64 - len);
    str |= (uint64_t)e << (62 - len);
    str |= frac >> len;
    sticky |= (frac & ((UINT64_C(1) << len) - 1)) != 0;

    /* Keep 31 bits, round to nearest with ties to an even encoding.  */
    p = (uint32_t)(str >> 33);
    guard = (int)((str >> 32) & 1);
    sticky |= (str & UINT64_C(0xFFFFFFFF)) != 0;
    if (guard && (sticky || (p & 1)))
      p++;
  }
  return sign ? negate_bits32(p) : p;
}

/* mag * 2^shift rounded per Section 4.1 (mag > 0).  */
static uint32_t encode_u64_32(int sign, uint64_t mag, int shift)
{
  int lz = clz64(mag);

  mag <<= lz; /* leading 1 at bit 63 */
  return encode32(sign, 63 - lz + shift, mag >> 1, (int)(mag & 1));
}

/* ---------- posit32: 5.2 Basic functions ---------- */

posit32_t p32_neg(posit32_t x)
{
  return mk32(negate_bits32(x.v));
}

posit32_t p32_abs(posit32_t x)
{
  return mk32((x.v >> 31) ? negate_bits32(x.v) : x.v);
}

posit32_t p32_sign(posit32_t x)
{
  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  return mk32((x.v >> 31) ? negate_bits32(POSIT32_ONE_BITS)
                          : POSIT32_ONE_BITS);
}

/* Every posit32 with |x| >= 2^22 is an integer, and every integer up to
   pIntMax = 2^23 is a posit32, so the result is always exact.  */
static uint32_t round_int32(uint32_t x, enum round_int_mode mode)
{
  unpacked32 u;
  uint32_t n;
  int up, top;

  if (x == POSIT32_NAR_BITS || x == POSIT32_ZERO_BITS)
    return x;

  u = decode32(x);
  if (u.scale >= 27)
    return x; /* at most 27 fraction bits: already an integer */

  if (u.scale < 0) {
    int above_half = u.scale == -1 && u.sig != UINT32_C(0x80000000);
    n = 0;
    if (mode == RI_NEAREST)
      up = above_half;
    else
      up = (mode == RI_CEIL) != u.sign;
  } else {
    int shift = 31 - u.scale; /* 5..31 */
    uint32_t rem = u.sig & ((UINT32_C(1) << shift) - 1);
    uint32_t half = UINT32_C(1) << (shift - 1);

    n = u.sig >> shift;
    if (rem == 0)
      return x;
    if (mode == RI_NEAREST)
      up = rem > half || (rem == half && (n & 1));
    else
      up = (mode == RI_CEIL) != u.sign;
  }

  n += (uint32_t)up;
  if (n == 0)
    return POSIT32_ZERO_BITS;
  top = 31 - clz32(n);
  return encode32(u.sign, top, (uint64_t)n << (62 - top), 0);
}

posit32_t p32_nearest(posit32_t x)
{
  return mk32(round_int32(x.v, RI_NEAREST));
}

posit32_t p32_ceil(posit32_t x)
{
  return mk32(round_int32(x.v, RI_CEIL));
}

posit32_t p32_floor(posit32_t x)
{
  return mk32(round_int32(x.v, RI_FLOOR));
}

posit32_t p32_next(posit32_t x)
{
  return mk32((uint32_t)(x.v + 1u));
}

posit32_t p32_prior(posit32_t x)
{
  return mk32((uint32_t)(x.v - 1u));
}

/* ---------- posit32: 5.3 Comparison functions ---------- */

static uint32_t order_key32(posit32_t x)
{
  return x.v ^ UINT32_C(0x80000000);
}

bool p32_cmpeq(posit32_t a, posit32_t b)
{
  return a.v == b.v;
}

bool p32_cmpneq(posit32_t a, posit32_t b)
{
  return a.v != b.v;
}

bool p32_cmpgt(posit32_t a, posit32_t b)
{
  return order_key32(a) > order_key32(b);
}

bool p32_cmpge(posit32_t a, posit32_t b)
{
  return order_key32(a) >= order_key32(b);
}

bool p32_cmplt(posit32_t a, posit32_t b)
{
  return order_key32(a) < order_key32(b);
}

bool p32_cmple(posit32_t a, posit32_t b)
{
  return order_key32(a) <= order_key32(b);
}

/* ---------- posit32: 5.4 Arithmetic functions ---------- */

static uint32_t add_bits32(uint32_t a, uint32_t b)
{
  unpacked32 ua, ub, big, small;
  uint64_t mb, ms, sig;
  int d, scale, sticky = 0;

  if (a == POSIT32_NAR_BITS || b == POSIT32_NAR_BITS)
    return POSIT32_NAR_BITS;
  if (a == POSIT32_ZERO_BITS)
    return b;
  if (b == POSIT32_ZERO_BITS)
    return a;

  ua = decode32(a);
  ub = decode32(b);
  if (ua.scale > ub.scale || (ua.scale == ub.scale && ua.sig >= ub.sig)) {
    big = ua;
    small = ub;
  } else {
    big = ub;
    small = ua;
  }

  /* Hidden bits at bit 61, so a carry fits in bit 62.  A 28-bit
     significand shifted to bit 61 leaves 34 zero bits below it, so the
     guard and sticky bits are exact as for posit16.  */
  mb = (uint64_t)big.sig << 30;
  ms = (uint64_t)small.sig << 30;
  d = big.scale - small.scale; /* 0 <= d <= 240 */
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

    sig = mb - ms;
    if (sticky)
      sig -= 1;
    if (sig == 0)
      return POSIT32_ZERO_BITS;
    top = 63 - clz64(sig);
    scale += top - 61;
    sig <<= 62 - top;
  }
  return encode32(big.sign, scale, sig, sticky);
}

posit32_t p32_add(posit32_t a, posit32_t b)
{
  return mk32(add_bits32(a.v, b.v));
}

posit32_t p32_sub(posit32_t a, posit32_t b)
{
  return mk32(add_bits32(a.v, negate_bits32(b.v)));
}

posit32_t p32_mul(posit32_t a, posit32_t b)
{
  unpacked32 ua, ub;
  uint64_t prod;
  int scale, sticky = 0;

  if (a.v == POSIT32_NAR_BITS || b.v == POSIT32_NAR_BITS)
    return mk32(POSIT32_NAR_BITS);
  if (a.v == POSIT32_ZERO_BITS || b.v == POSIT32_ZERO_BITS)
    return mk32(POSIT32_ZERO_BITS);

  ua = decode32(a.v);
  ub = decode32(b.v);
  prod = (uint64_t)ua.sig * ub.sig; /* 2^62 <= prod < 2^64, exact */
  scale = ua.scale + ub.scale;
  if (prod >> 63) {
    sticky = (int)(prod & 1);
    prod >>= 1;
    scale++;
  }
  return mk32(encode32(ua.sign ^ ub.sign, scale, prod, sticky));
}

posit32_t p32_div(posit32_t a, posit32_t b)
{
  unpacked32 ua, ub;
  uint64_t num, q, sig;
  int scale;

  if (a.v == POSIT32_NAR_BITS || b.v == POSIT32_NAR_BITS
      || b.v == POSIT32_ZERO_BITS)
    return mk32(POSIT32_NAR_BITS);
  if (a.v == POSIT32_ZERO_BITS)
    return mk32(POSIT32_ZERO_BITS);

  ua = decode32(a.v);
  ub = decode32(b.v);
  num = (uint64_t)ua.sig << 32;
  q = num / ub.sig; /* 2^31 < q < 2^33: at least 31 significant bits */
  scale = ua.scale - ub.scale;
  if (q >> 32) {
    sig = q << 30;
  } else {
    sig = q << 31;
    scale--;
  }
  return mk32(encode32(ua.sign ^ ub.sign, scale, sig, (num % ub.sig) != 0));
}

/* ---------- posit32: 6.1 Conversions between precisions ---------- */

posit32_t p16_to_p32(posit16_t a)
{
  /* Section 6.1: appending zero bits is exact.  */
  return mk32((uint32_t)a.v << 16);
}

posit16_t p32_to_p16(posit32_t a)
{
  posit16_t c;

  if (a.v == POSIT32_NAR_BITS || a.v == POSIT32_ZERO_BITS) {
    c.v = (uint16_t)(a.v >> 16);
  } else {
    unpacked32 u = decode32(a.v);
    c.v = encode16(u.sign, u.scale, (uint64_t)u.sig << 31, 0);
  }
  return c;
}

posit32_t p32_from_p16(posit16_t a)
{
  return p16_to_p32(a);
}

posit16_t p16_from_p32(posit32_t a)
{
  return p32_to_p16(a);
}

/* ---------- posit32: conversions to and from float and double ---------- */

double p32_to_double(posit32_t a)
{
  uint64_t bits;
  double d;

  if (a.v == POSIT32_NAR_BITS) {
    bits = DOUBLE_QNAN_BITS;
  } else if (a.v == POSIT32_ZERO_BITS) {
    bits = 0;
  } else {
    unpacked32 u = decode32(a.v);
    bits = ((uint64_t)u.sign << 63) | ((uint64_t)(u.scale + 1023) << 52)
           | ((uint64_t)(u.sig & UINT32_C(0x7FFFFFFF)) << 21);
  }
  memcpy(&d, &bits, sizeof d);
  return d;
}

/* The double is exact, so the conversion to float rounds once, in the
   current rounding mode, as Section 6.5 asks.  */
float p32_to_float(posit32_t a)
{
  if (a.v == POSIT32_NAR_BITS) {
    uint32_t bits = FLOAT_QNAN_BITS;
    float f;
    memcpy(&f, &bits, sizeof f);
    return f;
  }
  return (float)p32_to_double(a);
}

long double p32_to_long_double(posit32_t a)
{
  return (long double)p32_to_double(a); /* exact */
}

posit32_t p32_from_float(float x)
{
  uint32_t bits, mant;
  int sign, bexp, scale;
  uint64_t sig;

  memcpy(&bits, &x, sizeof bits);
  sign = (int)(bits >> 31);
  bexp = (int)((bits >> 23) & 0xFF);
  mant = bits & UINT32_C(0x7FFFFF);

  if (bexp == 0xFF)
    return mk32(POSIT32_NAR_BITS);
  if (bexp == 0) {
    int top;
    if (mant == 0)
      return mk32(POSIT32_ZERO_BITS);
    top = 31 - clz32(mant);
    scale = top - 149;
    sig = (uint64_t)mant << (62 - top);
  } else {
    scale = bexp - 127;
    sig = (uint64_t)(mant | UINT32_C(0x800000)) << 39;
  }
  return mk32(encode32(sign, scale, sig, 0));
}

posit32_t p32_from_double(double x)
{
  uint64_t bits, mant, sig;
  int sign, bexp, scale;

  memcpy(&bits, &x, sizeof bits);
  sign = (int)(bits >> 63);
  bexp = (int)((bits >> 52) & 0x7FF);
  mant = bits & ((UINT64_C(1) << 52) - 1);

  if (bexp == 0x7FF)
    return mk32(POSIT32_NAR_BITS);
  if (bexp == 0) {
    int top;
    if (mant == 0)
      return mk32(POSIT32_ZERO_BITS);
    top = 63 - clz64(mant);
    scale = top - 1074;
    sig = mant << (62 - top);
  } else {
    scale = bexp - 1023;
    sig = (mant | (UINT64_C(1) << 52)) << 10;
  }
  return mk32(encode32(sign, scale, sig, 0));
}

posit32_t p32_from_long_double(long double x)
{
  long double m, t;
  uint64_t hi;
  int e, sign;

  if (isnan(x) || isinf(x))
    return mk32(POSIT32_NAR_BITS);
  if (x == 0.0L)
    return mk32(POSIT32_ZERO_BITS);
  sign = x < 0.0L;
  m = frexpl(sign ? -x : x, &e);
  t = ldexpl(m, 63);
  hi = (uint64_t)t;
  return mk32(encode32(sign, e - 1, hi, t - (long double)hi != 0.0L));
}

/* ---------- posit32: 6.4 Conversions to and from integer formats ---------- */

/* The posit rounded to the nearest integer, ties to even, as a signed
   magnitude.  Returns 0 for NaR and for magnitudes of 2^64 or more, which
   are out of range for every type.  */
static int round_to_integer32(posit32_t a, int *neg, uint64_t *mag)
{
  uint32_t r;
  unpacked32 u;

  if (a.v == POSIT32_NAR_BITS)
    return 0;
  r = round_int32(a.v, RI_NEAREST);
  *neg = 0;
  *mag = 0;
  if (r == POSIT32_ZERO_BITS)
    return 1;
  u = decode32(r); /* an integer, so scale >= 0 */
  if (u.scale >= 64)
    return 0;
  *neg = u.sign;
  *mag = u.scale <= 31 ? u.sig >> (31 - u.scale)
                       : (uint64_t)u.sig << (u.scale - 31);
  return 1;
}

static int64_t to_signed32(posit32_t a, int bits)
{
  uint64_t mag, lim = UINT64_C(1) << (bits - 1);
  int neg;

  if (!round_to_integer32(a, &neg, &mag) || mag > lim - !neg)
    return -(int64_t)(lim - 1) - 1;
  if (neg && mag != 0)
    return -(int64_t)(mag - 1) - 1; /* mag may be 2^63 */
  return (int64_t)mag;
}

static uint64_t to_unsigned32(posit32_t a, int bits)
{
  uint64_t mag, msb = UINT64_C(1) << (bits - 1);
  int neg;

  if (!round_to_integer32(a, &neg, &mag) || (neg && mag != 0)
      || (mag >> (bits - 1)) > 1)
    return msb;
  return mag;
}

int8_t p32_to_i8(posit32_t a) { return (int8_t)to_signed32(a, 8); }
int16_t p32_to_i16(posit32_t a) { return (int16_t)to_signed32(a, 16); }
int32_t p32_to_i32(posit32_t a) { return (int32_t)to_signed32(a, 32); }
int64_t p32_to_i64(posit32_t a) { return to_signed32(a, 64); }
uint8_t p32_to_u8(posit32_t a) { return (uint8_t)to_unsigned32(a, 8); }
uint16_t p32_to_u16(posit32_t a) { return (uint16_t)to_unsigned32(a, 16); }
uint32_t p32_to_u32(posit32_t a) { return (uint32_t)to_unsigned32(a, 32); }
uint64_t p32_to_u64(posit32_t a) { return to_unsigned32(a, 64); }

static posit32_t from_signed32(int64_t x, int bits)
{
  uint64_t lim = UINT64_C(1) << (bits - 1);
  uint64_t mag = x < 0 ? 0 - (uint64_t)x : (uint64_t)x;

  if (x < 0 && mag == lim)
    return mk32(POSIT32_NAR_BITS);
  if (mag == 0)
    return mk32(POSIT32_ZERO_BITS);
  return mk32(encode_u64_32(x < 0, mag, 0));
}

static posit32_t from_unsigned32(uint64_t x, int bits)
{
  if (x == UINT64_C(1) << (bits - 1))
    return mk32(POSIT32_NAR_BITS);
  if (x == 0)
    return mk32(POSIT32_ZERO_BITS);
  return mk32(encode_u64_32(0, x, 0));
}

posit32_t p32_from_i8(int8_t x) { return from_signed32(x, 8); }
posit32_t p32_from_i16(int16_t x) { return from_signed32(x, 16); }
posit32_t p32_from_i32(int32_t x) { return from_signed32(x, 32); }
posit32_t p32_from_i64(int64_t x) { return from_signed32(x, 64); }
posit32_t p32_from_u8(uint8_t x) { return from_unsigned32(x, 8); }
posit32_t p32_from_u16(uint16_t x) { return from_unsigned32(x, 16); }
posit32_t p32_from_u32(uint32_t x) { return from_unsigned32(x, 32); }
posit32_t p32_from_u64(uint64_t x) { return from_unsigned32(x, 64); }

/* ---------- posit32: 5.11 Functions involving quire value arguments ----------

   Same design as quire16_t: a 512-bit 2's complement integer times
   2^-240 (minPos^2).  Every posit32 and every product of two posit32
   values is an exact multiple of 2^-240 below 2^481, leaving 31 carry
   guard bits.  NaR is the sign bit alone, so an exact result of -2^271 is
   NaR too.  */

_Static_assert(sizeof(quire32_t) == 64, "quire32_t must be 8 x 64 bits");

#define Q32_LIMBS 8
#define Q32_FRAC_BITS 240

static int q32_is_nar(const quire32_t *q)
{
  uint64_t rest = 0;
  for (int i = 0; i < Q32_LIMBS - 1; i++)
    rest |= q->v[i];
  return q->v[Q32_LIMBS - 1] == Q16_SIGN && rest == 0;
}

static quire32_t q32_negate(quire32_t q)
{
  quire32_t r;
  uint64_t carry = 1;

  for (int i = 0; i < Q32_LIMBS; i++) {
    r.v[i] = ~q.v[i] + carry;
    carry = carry && r.v[i] == 0;
  }
  return r;
}

static quire32_t q32_add(quire32_t a, quire32_t b)
{
  quire32_t r;
  uint64_t carry = 0;

  for (int i = 0; i < Q32_LIMBS; i++) {
    uint64_t t = a.v[i] + carry;
    carry = t < carry;
    r.v[i] = t + b.v[i];
    carry += r.v[i] < t;
  }
  if ((((a.v[7] ^ r.v[7]) & (b.v[7] ^ r.v[7])) & Q16_SIGN) != 0)
    return QUIRE32_NAR;
  return r;
}

/* m * 2^s as a quire.  If s < 0 the bits shifted out must be zero.  */
static quire32_t q32_shifted(uint64_t m, int s)
{
  quire32_t q = QUIRE32_ZERO_INIT;
  int w, b;

  if (s < 0) {
    m >>= -s;
    s = 0;
  }
  w = s / 64;
  b = s % 64;
  q.v[w] = m << b;
  if (b != 0 && w < Q32_LIMBS - 1)
    q.v[w + 1] = m >> (64 - b);
  return q;
}

static quire32_t q32_from_posit(uint32_t p)
{
  unpacked32 u;
  quire32_t q;

  if (p == POSIT32_ZERO_BITS)
    return QUIRE32_ZERO;
  u = decode32(p);
  /* value = sig * 2^(scale - 31): a shift of 89 .. 329.  */
  q = q32_shifted(u.sig, u.scale - 31 + Q32_FRAC_BITS);
  return u.sign ? q32_negate(q) : q;
}

static quire32_t q32_product(uint32_t a, uint32_t b)
{
  unpacked32 ua, ub;
  quire32_t q;

  if (a == POSIT32_ZERO_BITS || b == POSIT32_ZERO_BITS)
    return QUIRE32_ZERO;
  ua = decode32(a);
  ub = decode32(b);
  /* 28-bit significands (sig >> 4 is exact), so the product has at most
     56 bits: value = m * 2^(sa + sb - 54), a shift of -54 .. 426.  For
     negative shifts only zero bits are shifted out, since every posit32
     is a multiple of minPos.  */
  q = q32_shifted((uint64_t)(ua.sig >> 4) * (ub.sig >> 4),
                  ua.scale + ub.scale - 54 + Q32_FRAC_BITS);
  return ua.sign != ub.sign ? q32_negate(q) : q;
}

quire32_t p32_ptoq(posit32_t a)
{
  return a.v == POSIT32_NAR_BITS ? QUIRE32_NAR : q32_from_posit(a.v);
}

quire32_t p32_qneg(quire32_t q)
{
  return q32_negate(q);
}

quire32_t p32_qabs(quire32_t q)
{
  return (q.v[7] & Q16_SIGN) ? q32_negate(q) : q;
}

quire32_t p32_qadd(quire32_t q, posit32_t a)
{
  if (q32_is_nar(&q) || a.v == POSIT32_NAR_BITS)
    return QUIRE32_NAR;
  return q32_add(q, q32_from_posit(a.v));
}

quire32_t p32_qsub(quire32_t q, posit32_t a)
{
  if (q32_is_nar(&q) || a.v == POSIT32_NAR_BITS)
    return QUIRE32_NAR;
  return q32_add(q, q32_from_posit(negate_bits32(a.v)));
}

quire32_t p32_qaddq(quire32_t q, quire32_t t)
{
  if (q32_is_nar(&q) || q32_is_nar(&t))
    return QUIRE32_NAR;
  return q32_add(q, t);
}

quire32_t p32_qsubq(quire32_t q, quire32_t t)
{
  if (q32_is_nar(&q) || q32_is_nar(&t))
    return QUIRE32_NAR;
  return q32_add(q, q32_negate(t));
}

quire32_t p32_qmuladd(quire32_t q, posit32_t a, posit32_t b)
{
  if (q32_is_nar(&q) || a.v == POSIT32_NAR_BITS || b.v == POSIT32_NAR_BITS)
    return QUIRE32_NAR;
  return q32_add(q, q32_product(a.v, b.v));
}

quire32_t p32_qmulsub(quire32_t q, posit32_t a, posit32_t b)
{
  if (q32_is_nar(&q) || a.v == POSIT32_NAR_BITS || b.v == POSIT32_NAR_BITS)
    return QUIRE32_NAR;
  return q32_add(q, q32_product(negate_bits32(a.v), b.v));
}

posit32_t p32_qtop(quire32_t q)
{
  int sign, i, top, shift, w, b, sticky = 0;
  uint64_t sig;

  if (q32_is_nar(&q))
    return mk32(POSIT32_NAR_BITS);
  sign = (q.v[7] & Q16_SIGN) != 0;
  if (sign)
    q = q32_negate(q);
  for (i = Q32_LIMBS - 1; i >= 0 && q.v[i] == 0; i--)
    continue;
  if (i < 0)
    return mk32(POSIT32_ZERO_BITS);
  top = 64 * i + 63 - clz64(q.v[i]);
  shift = top - 62;
  if (shift <= 0) {
    sig = q.v[0] << -shift;
  } else {
    w = shift / 64;
    b = shift % 64;
    sig = q.v[w] >> b;
    if (b != 0 && w < Q32_LIMBS - 1)
      sig |= q.v[w + 1] << (64 - b);
    sticky = b != 0 && (q.v[w] & ((UINT64_C(1) << b) - 1)) != 0;
    for (int j = 0; j < w; j++)
      sticky |= q.v[j] != 0;
  }
  return mk32(encode32(sign, top - Q32_FRAC_BITS, sig, sticky));
}

/* ---------- posit32: rounding by exact comparison with midpoints ---------- */

/* Value of the rounding midpoint between the positive posits u and u + 1:
   the 33-bit posit u followed by a 1 bit.  0 < u < maxPos.  At most 30
   significant bits, so exact as a double.  */
static double mid_value32(uint32_t u)
{
  uint64_t x = (uint64_t)((((uint64_t)u << 1) | 1) & UINT64_C(0xFFFFFFFF))
               << 32;
  uint64_t y;
  int k, r;

  if (x >> 63) {
    k = clz64(~x); /* at most 32: bits 31..0 of ~x are 1 */
    r = k - 1;
  } else {
    k = clz64(x);
    r = -k;
  }
  y = x << (k + 1); /* k + 1 <= 33 */
  return ldexp(1.0 + ldexp((double)(y << 2), -64), 4 * r + (int)(y >> 62));
}

/* The midpoint between u and u + 1 as M * 2^e.  */
static void mid_dyadic32(uint32_t u, uint64_t *m, int *e)
{
  int ex;
  double f = frexp(mid_value32(u), &ex);
  *m = (uint64_t)ldexp(f, 53);
  *e = ex - 53;
}

/* cmp(ctx, M, e) gives the sign of (exact value - M * 2^e) for a positive
   exact value.  */
typedef int (*mid_cmp_fn)(const void *ctx, uint64_t m, int e);

/* The exact positive value rounded per Section 4.1, by walking from the
   guess c (a positive posit) to the posit whose midpoints bracket it.  */
static uint32_t walk32(uint32_t c, mid_cmp_fn cmp, const void *ctx)
{
  uint64_t m;
  int e, r;

  for (;;) {
    if (c > POSIT32_MINPOS_BITS) {
      mid_dyadic32(c - 1, &m, &e);
      r = cmp(ctx, m, e);
      if (r < 0) {
        c--;
        continue;
      }
      if (r == 0)
        return (c & 1) ? c - 1 : c;
    }
    if (c < POSIT32_MAXPOS_BITS) {
      mid_dyadic32(c, &m, &e);
      r = cmp(ctx, m, e);
      if (r > 0) {
        c++;
        continue;
      }
      if (r == 0)
        return (c & 1) ? c + 1 : c;
    }
    return c;
  }
}

/* A positive guess as a posit32 in [minPos, maxPos].  */
static uint32_t guess32(double x)
{
  if (!(x > 0)) /* NaN or not positive: start anywhere */
    return POSIT32_ONE_BITS;
  return p32_from_double(x).v;
}

/* ---------- posit32: 6.3 Conversions to and from decimal strings ---------- */

typedef struct {
  const big *n;
  int q;
} dec_ctx;

static int cmp_decimal(const void *ctx, uint64_t m, int e)
{
  const dec_ctx *d = ctx;
  return cmp_dec_bin(d->n, d->q, m, e);
}

static uint32_t round_decimal32(const big *n, int q, double guess)
{
  dec_ctx d;
  d.n = n;
  d.q = q;
  return walk32(guess32(guess), cmp_decimal, &d);
}

posit32_t p32_from_str(const char *s, bool *valid)
{
  posit32_t r = { .v = POSIT32_NAR_BITS };
  decimal d;
  int kind = parse_decimal(s, &d);

  if (kind == 2) {
    if (d.ndig == 0) {
      r.v = POSIT32_ZERO_BITS;
    } else {
      long mag = d.q + d.ndig - 1; /* the value is in [10^mag, 10^(mag+1)) */
      if (mag >= 37) /* at least 10^37 > maxPos */
        r.v = POSIT32_MAXPOS_BITS;
      else if (mag <= -38) /* below 10^-37 < minPos */
        r.v = POSIT32_MINPOS_BITS;
      else
        r.v = round_decimal32(&d.n, (int)d.q, decimal_guess(&d));
      if (d.neg)
        r.v = negate_bits32(r.v);
    }
  }
  if (valid)
    *valid = kind != 0;
  return r;
}

/* As shortest16, for posit32: the shortest decimal D * 10^q that converts
   back to p (at most 10 digits), the nearest to x = M * 2^e among those,
   ties to an even last digit.  */
static void shortest32(uint32_t p, uint64_t m, int e, double x, uint64_t *d,
                       int *q)
{
  big one, t;
  int k = (int)floor(log10(x));

  big_set(&one, 1);
  while (cmp_dec_bin(&one, k, m, e) > 0)
    k--;
  while (cmp_dec_bin(&one, k + 1, m, e) <= 0)
    k++;

  for (int nd = 1;; nd++) {
    int qq = k - nd + 1;
    uint64_t f = (uint64_t)floor(x / pow(10.0, qq)), c;
    int okf, okc;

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
    if (cmp_dec_bin(&t, qq, m, e) == 0) {
      *d = f;
      *q = qq;
      return;
    }
    c = f + 1;
    okf = f > 0 && round_decimal32(&t, qq, (double)f * pow(10.0, qq)) == p;
    big_set(&t, c);
    okc = round_decimal32(&t, qq, (double)c * pow(10.0, qq)) == p;
    if (okf && okc) {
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

int p32_to_str(char *s, size_t size, posit32_t a)
{
  char buf[48];
  int len;

  if (a.v == POSIT32_NAR_BITS) {
    len = sprintf(buf, "NaR");
  } else if (a.v == POSIT32_ZERO_BITS) {
    len = sprintf(buf, "0");
  } else {
    uint32_t p = (a.v >> 31) ? negate_bits32(a.v) : a.v;
    unpacked32 u = decode32(p);
    uint64_t d;
    int q;

    /* 28 significant bits: value = (sig >> 4) * 2^(scale - 27).  */
    shortest32(p, u.sig >> 4, u.scale - 27, p32_to_double(mk32(p)), &d, &q);
    len = format_decimal(buf, (a.v >> 31) != 0, d, q);
  }
  return copy_out(s, size, buf, len);
}

/* ---------- posit32: exact comparisons for sqrt, rsqrt and hypot ---------- */

/* *a += *b.  */
static void big_add(big *a, const big *b)
{
  uint64_t c = 0;
  int n = a->n > b->n ? a->n : b->n;

  for (int i = 0; i < n; i++) {
    c += (uint64_t)a->w[i] + b->w[i];
    a->w[i] = (uint32_t)c;
    c >>= 32;
  }
  a->n = n;
  if (c != 0 && n < BIG_LIMBS)
    a->w[a->n++] = (uint32_t)c;
}

/* Strip trailing zero bits: m * 2^e with m odd (m != 0).  */
static void make_odd(uint64_t *m, int *e)
{
  while (!(*m & 1)) {
    *m >>= 1;
    (*e)++;
  }
}

/* b = m^2 * 2^s, for odd m < 2^32 and s >= 0.  */
static void big_square_shl(big *b, uint64_t m, int s)
{
  big_set(b, m);
  big_mul_add(b, (uint32_t)m, 0);
  big_shl(b, s);
}

/* |x| = odd * 2^e, for x not zero or NaR.  odd < 2^28.  */
static void odd_form32(uint32_t x, uint64_t *odd, int *e)
{
  unpacked32 u = decode32(x);
  *odd = u.sig;
  *e = u.scale - 31;
  make_odd(odd, e);
}

typedef struct {
  uint64_t x; /* positive x = x * 2^ex, x odd */
  int ex;
  uint64_t y; /* second operand for hypot, y * 2^ey (0 if none) */
  int ey;
} sq_ctx;

/* sign(1/sqrt(x) - m) = sign(1 - m^2 x).  */
static int cmp_rsqrt(const void *ctx, uint64_t m, int e)
{
  const sq_ctx *c = ctx;
  big lhs, rhs;
  int k;

  make_odd(&m, &e);
  k = 2 * e + c->ex; /* m^2 x = m^2 * c->x * 2^k */
  big_square_shl(&rhs, m, 0);
  big_mul_add(&rhs, (uint32_t)c->x, 0);
  big_set(&lhs, 1);
  if (k >= 0)
    big_shl(&rhs, k);
  else
    big_shl(&lhs, -k);
  return big_cmp(&lhs, &rhs);
}

/* sign(sqrt(x^2 + y^2) - m) = sign(x^2 + y^2 - m^2).  */
static int cmp_hypot(const void *ctx, uint64_t m, int e)
{
  const sq_ctx *c = ctx;
  big s, t;
  int lo;

  make_odd(&m, &e);
  lo = 2 * e < 2 * c->ex ? 2 * e : 2 * c->ex;
  if (2 * c->ey < lo)
    lo = 2 * c->ey;
  big_square_shl(&s, c->x, 2 * c->ex - lo);
  big_square_shl(&t, c->y, 2 * c->ey - lo);
  big_add(&s, &t);
  big_square_shl(&t, m, 2 * e - lo);
  return big_cmp(&s, &t);
}

/* ---------- posit32: double-double kernels ----------

   The posit16 elementary functions round a double result and take the
   few inputs where that fails from tables found by exhaustive search.
   Neither carries over: a double is only about 2^-24 wider than a posit32
   midpoint, so thousands of inputs per function would round wrongly, and
   2^64 input pairs cannot be searched.  Instead every posit32 function is
   evaluated in double-double arithmetic, with a relative error estimated
   below 2^-95.  round_dd32 then compares the result exactly with the
   nearest midpoints.  A result within 2^-80 of a midpoint is checked
   for an exact tie where one is possible (pow, compoundn, rootn), and the
   functions that have exact ties at simple inputs (exp2 and exp10 at
   integers, and so on) handle those inputs exactly before getting here.
   Every other function is transcendental at every input where it is not
   handled exactly, so its result is never a midpoint; being within 2^-80
   of one without being on it is possible in principle but would take
   about 2^51 random inputs to see once.  */

static const dd DD_PI = { 0x1.921fb54442d18p+1, 0x1.1a62633145c07p-53 };
static const dd DD_PIO2 = { 0x1.921fb54442d18p+0, 0x1.1a62633145c07p-54 };
static const dd DD_LN10 = { 0x1.26bb1bbb55516p+1, -0x1.f48ad494ea3e9p-53 };

/* ln 2 in three parts for argument reduction: k * LN2_C1 and k * LN2_C2
   are exact for |k| < 2^9.  */
#define LN2_C1 0x1.62e42fefa3800p-1
#define LN2_C2 0x1.ef35793c76600p-45
#define LN2_C3 0x1.3007e5ed5e81ep-89
#define INV_LN2 0x1.71547652b82fep+0

/* 1/n! as double-doubles (from MPFR).  */
static const dd DD_INV_FACT[31] = {
  { 0x1.0000000000000p+0, 0x0.0p+0 }, /* 1/0! */
  { 0x1.0000000000000p+0, 0x0.0p+0 }, /* 1/1! */
  { 0x1.0000000000000p-1, 0x0.0p+0 }, /* 1/2! */
  { 0x1.5555555555555p-3, 0x1.5555555555555p-57 }, /* 1/3! */
  { 0x1.5555555555555p-5, 0x1.5555555555555p-59 }, /* 1/4! */
  { 0x1.1111111111111p-7, 0x1.1111111111111p-63 }, /* 1/5! */
  { 0x1.6c16c16c16c17p-10, -0x1.f49f49f49f49fp-65 }, /* 1/6! */
  { 0x1.a01a01a01a01ap-13, 0x1.a01a01a01a01ap-73 }, /* 1/7! */
  { 0x1.a01a01a01a01ap-16, 0x1.a01a01a01a01ap-76 }, /* 1/8! */
  { 0x1.71de3a556c734p-19, -0x1.c154f8ddc6c00p-73 }, /* 1/9! */
  { 0x1.27e4fb7789f5cp-22, 0x1.cbbc05b4fa99ap-76 }, /* 1/10! */
  { 0x1.ae64567f544e4p-26, -0x1.c062e06d1f209p-80 }, /* 1/11! */
  { 0x1.1eed8eff8d898p-29, -0x1.2aec959e14c06p-83 }, /* 1/12! */
  { 0x1.6124613a86d09p-33, 0x1.f28e0cc748ebep-87 }, /* 1/13! */
  { 0x1.93974a8c07c9dp-37, 0x1.05d6f8a2efd1fp-92 }, /* 1/14! */
  { 0x1.ae7f3e733b81fp-41, 0x1.1d8656b0ee8cbp-97 }, /* 1/15! */
  { 0x1.ae7f3e733b81fp-45, 0x1.1d8656b0ee8cbp-101 }, /* 1/16! */
  { 0x1.952c77030ad4ap-49, 0x1.ac981465ddc6cp-103 }, /* 1/17! */
  { 0x1.6827863b97d97p-53, 0x1.eec01221a8b0bp-107 }, /* 1/18! */
  { 0x1.2f49b46814157p-57, 0x1.2650f61dbdcb4p-112 }, /* 1/19! */
  { 0x1.e542ba4020225p-62, 0x1.ea72b4afe3c2fp-120 }, /* 1/20! */
  { 0x1.71b8ef6dcf572p-66, -0x1.d043ae40c4647p-120 }, /* 1/21! */
  { 0x1.0ce396db7f853p-70, -0x1.aebcdbd20331cp-124 }, /* 1/22! */
  { 0x1.761b41316381ap-75, -0x1.3423c7d91404fp-130 }, /* 1/23! */
  { 0x1.f2cf01972f578p-80, -0x1.9ada5fcc1ab14p-135 }, /* 1/24! */
  { 0x1.3f3ccdd165fa9p-84, -0x1.58ddadf344487p-139 }, /* 1/25! */
  { 0x1.88e85fc6a4e5ap-89, -0x1.71c37ebd16540p-143 }, /* 1/26! */
  { 0x1.d1ab1c2dccea3p-94, 0x1.054d0c78aea14p-149 }, /* 1/27! */
  { 0x1.0a18a2635085dp-98, 0x1.b9e2e28e1aa54p-153 }, /* 1/28! */
  { 0x1.259f98b4358adp-103, 0x1.eaf8c39dd9bc5p-157 }, /* 1/29! */
  { 0x1.3932c5047d60ep-108, 0x1.832b7b530a627p-162 }, /* 1/30! */
};

static dd dd_scale(dd a, int k)
{
  return dd_make(ldexp(a.hi, k), ldexp(a.lo, k));
}

static dd dd_d(double x)
{
  return dd_make(x, 0.0);
}

/* sqrt(a), a > 0: one Newton step from the double square root.  */
static dd ddx_sqrt(dd a)
{
  double s = sqrt(a.hi);
  dd r = dd_sub(a, two_prod(s, s));
  return quick_two_sum(s, r.hi / (2.0 * s));
}

/* e^a - 1 for |a| <= 0.5: the Taylor series of a/32 (14 terms, error
   below 2^-110), then five doublings expm1(2r) = 2 expm1(r) + expm1(r)^2,
   which keep the relative error.  */
static dd ddx_expm1_small(dd a)
{
  dd r = dd_scale(a, -5), p = DD_INV_FACT[14];

  for (int n = 13; n >= 1; n--)
    p = dd_add(DD_INV_FACT[n], dd_mul(r, p));
  p = dd_mul(r, p);
  for (int i = 0; i < 5; i++)
    p = dd_add(dd_mul_d(p, 2.0), dd_mul(p, p));
  return p;
}

/* e^a for |a| <= 90.  a = k ln2 + r with |r| <= ln2/2, the reduction done
   with ln 2 in three parts so that it loses nothing.  */
static dd ddx_exp(dd a)
{
  double k = floor(a.hi * INV_LN2 + 0.5);
  dd r = dd_sub(a, dd_d(k * LN2_C1));

  r = dd_sub(r, dd_d(k * LN2_C2));
  r = dd_sub(r, dd_d(k * LN2_C3));
  return dd_scale(dd_add(DD_ONE, ddx_expm1_small(r)), (int)k);
}

/* e^a - 1 for a <= 90, with small relative error for small a.  */
static dd ddx_expm1(dd a)
{
  if (fabs(a.hi) <= 0.5)
    return ddx_expm1_small(a);
  if (a.hi < -50.0) /* -1 + e^a, e^a < 2^-72: rounds as -1 does */
    return dd_d(-1.0);
  return dd_sub(ddx_exp(a), DD_ONE);
}

static dd ddx_log(dd a);

/* log(1 + u) for u > -1, with small relative error for small u:
   2 atanh(v), v = u / (2 + u), for |u| < 1/4 (then v^2 < 0.021 and 21
   terms give 2^-118).  */
static dd ddx_log1p(dd u)
{
  dd v, v2, p;

  if (fabs(u.hi) >= 0.25)
    return ddx_log(dd_add(DD_ONE, u));
  v = dd_div(u, dd_add(dd_d(2.0), u));
  v2 = dd_mul(v, v);
  p = DD_INV_ODD[20];
  for (int k = 19; k >= 0; k--)
    p = dd_add(DD_INV_ODD[k], dd_mul(v2, p));
  return dd_mul_d(dd_mul(v, p), 2.0);
}

/* log(a) for 2^-125 < a < 2^125.  Near 1 through ddx_log1p, for relative
   accuracy; elsewhere y = log(a.hi) refined by log(a e^-y) = w - w^2/2,
   w = a e^-y - 1 = O(2^-52).  */
static dd ddx_log(dd a)
{
  double y;
  dd w;

  if (a.hi > 0.75 && a.hi < 1.25)
    return ddx_log1p(dd_sub(a, DD_ONE));
  y = log(a.hi);
  w = dd_sub(dd_mul(a, ddx_exp(dd_d(-y))), DD_ONE);
  w = dd_sub(w, dd_mul_d(dd_mul(w, w), 0.5));
  return dd_add(dd_d(y), w);
}

/* sin(r) and cos(r) for |r| <= 0.8, by their Taylor series to the r^29
   and r^30 terms (error below 2^-110).  */
static void ddx_sincos(dd r, dd *s, dd *c)
{
  dd r2 = dd_mul(r, r), p;

  p = DD_INV_FACT[29];
  for (int n = 27; n >= 1; n -= 2)
    p = dd_sub(DD_INV_FACT[n], dd_mul(r2, p));
  *s = dd_mul(r, p);
  p = DD_INV_FACT[30];
  for (int n = 28; n >= 0; n -= 2)
    p = dd_sub(DD_INV_FACT[n], dd_mul(r2, p));
  *c = p;
}

/* 2/pi in binary: TWO_OVER_PI[w] holds bits 32w+1 .. 32w+32 after the
   binary point (from MPFR).  */
static const uint32_t TWO_OVER_PI[12] = {
  0xA2F9836E, 0x4E441529, 0xFC2757D1, 0xF534DDC0, 0xDB629599, 0x3C439041,
  0xFE5163AB, 0xDEBBC561, 0xB7246E3A, 0x424DD2E0, 0x06492EEA, 0x09D1921C,
};

static uint32_t word_at(const uint32_t *p, int n, int i)
{
  return i >= 0 && i < n ? p[i] : 0;
}

/* Bits pos .. pos + 63 of the little-endian integer p[0..n-1], pos >= 0. */
static uint64_t bits64_at(const uint32_t *p, int n, int pos)
{
  int w = pos >> 5, s = pos & 31;
  uint64_t lo = (uint64_t)word_at(p, n, w)
                | ((uint64_t)word_at(p, n, w + 1) << 32);

  if (s == 0)
    return lo;
  return (lo >> s) | ((uint64_t)word_at(p, n, w + 2) << (64 - s));
}

/* Payne-Hanek reduction.  x = X * 2^e > 0 with X < 2^28 an integer and
   e <= 93.  Returns the quadrant q (mod 4) and sets *r = x - q pi/2, with
   |r| <= pi/4.

   x * 2/pi mod 4 only needs the bits of 2/pi from about 2^(-e) down:
   higher bits contribute multiples of 4.  Eight words (256 bits) from
   there give the fraction to at least 223 bits, so even an x within
   2^-100 of a multiple of pi/2 (no posit32 comes nearly that close)
   keeps over 120 significant bits.  */
static int reduce_pio2(uint64_t X, int e, dd *r)
{
  int w0 = e - 2 > 0 ? (e - 2) / 32 : 0;
  int B = 32 * (w0 + 8) - e; /* the binary point of the product */
  uint32_t p[9];
  uint64_t carry = 0, f2, f1, f0, hi, lo;
  int q, neg, ex = -192;
  dd f;

  for (int j = 0; j < 8; j++) {
    carry += (uint64_t)TWO_OVER_PI[w0 + 7 - j] * X;
    p[j] = (uint32_t)carry;
    carry >>= 32;
  }
  p[8] = (uint32_t)carry;
  q = (int)(bits64_at(p, 9, B) & 3);
  f2 = bits64_at(p, 9, B - 64); /* B >= 223, so B - 192 >= 31 */
  f1 = bits64_at(p, 9, B - 128);
  f0 = bits64_at(p, 9, B - 192);
  neg = (int)(f2 >> 63);
  if (neg) { /* fraction >= 1/2: take fraction - 1 in the next quadrant */
    f0 = ~f0 + 1;
    f1 = ~f1 + (f0 == 0);
    f2 = ~f2 + (f0 == 0 && f1 == 0);
    q++;
  }
  /* The fraction is (f2 f1 f0) * 2^ex; normalize it.  */
  for (int i = 0; i < 2 && f2 == 0; i++) {
    f2 = f1;
    f1 = f0;
    f0 = 0;
    ex -= 64;
  }
  if (f2 == 0) {
    *r = dd_d(0.0); /* cannot happen: pi is irrational */
    return q & 3;
  }
  {
    int lz = clz64(f2);
    if (lz) {
      f2 = (f2 << lz) | (f1 >> (64 - lz));
      f1 = (f1 << lz) | (f0 >> (64 - lz));
      ex -= lz;
    }
  }
  hi = f2 >> 11;                              /* 53 bits */
  lo = ((f2 & 0x7FF) << 42) | (f1 >> 22);     /* the next 53 */
  f = quick_two_sum(ldexp((double)hi, ex + 139), ldexp((double)lo, ex + 86));
  *r = dd_mul(f, DD_PIO2);
  if (neg)
    *r = dd_neg(*r);
  return q & 3;
}

/* x reduced modulo pi/2: x = q pi/2 + r.  */
static int reduce32(uint32_t x, double xd, dd *r)
{
  uint64_t X;
  int e;
  unpacked32 u;
  int q;

  if (fabs(xd) < 0.78) {
    *r = dd_d(xd);
    return 0;
  }
  u = decode32(x);
  X = u.sig >> 4;
  e = u.scale - 27;
  q = reduce_pio2(X, e, r);
  if (u.sign) {
    *r = dd_neg(*r);
    q = (4 - q) & 3;
  }
  return q;
}

/* atan(u) for any dd u.  For |u| <= 1, y = atan(u.hi) is refined by
   atan(u) = y + atan((u - t) / (1 + u t)), t = tan(y); the argument of the
   second atan is O(2^-52), so atan of it is the argument itself to
   2^-150.  For |u| > 1, atan(u) = pi/2 - atan(1/u).  */
static dd ddx_atan(dd u)
{
  int neg = u.hi < 0, inv;
  double y;
  dd s, c, t, res;

  if (u.hi == 0.0)
    return u;
  if (neg)
    u = dd_neg(u);
  inv = u.hi > 1.0;
  if (inv)
    u = dd_div(DD_ONE, u);
  y = atan(u.hi);
  ddx_sincos(dd_d(y), &s, &c);
  t = dd_div(s, c);
  res = dd_add(dd_d(y),
               dd_div(dd_sub(u, t), dd_add(DD_ONE, dd_mul(u, t))));
  if (inv)
    res = dd_sub(DD_PIO2, res);
  return neg ? dd_neg(res) : res;
}

/* ---------- posit32: rounding a double-double result ---------- */

#define AMBIG32 (-80) /* closer than 2^-80 to a midpoint: check for a tie */

/* tie(ctx, m, e) says whether the exact result is exactly m * 2^e (m
   odd), a midpoint.  */
typedef int (*tie_fn32)(const void *ctx, uint64_t m, int e);

/* Round y = y.hi + y.lo per Section 4.1: NaN gives NaR, infinities
   saturate.  The value is compared with the midpoints on either side of
   the posit nearest y.hi; see round_dd16.  */
static uint32_t round_dd32(dd y, tie_fn32 tie, const void *ctx)
{
  int sign = 0;
  uint32_t c, r;

  if (isnan(y.hi))
    return POSIT32_NAR_BITS;
  if (y.hi == 0.0)
    return POSIT32_ZERO_BITS;
  if (y.hi < 0) {
    y = dd_neg(y);
    sign = 1;
  }
  if (isinf(y.hi))
    return sign ? negate_bits32(POSIT32_MAXPOS_BITS) : POSIT32_MAXPOS_BITS;
  c = p32_from_double(y.hi).v;
  r = c;
  for (int side = 0; side < 2; side++) {
    uint32_t lo = side ? c : c - 1;
    double m, d;

    if (lo == 0 || lo == POSIT32_MAXPOS_BITS)
      continue;
    m = mid_value32(lo);
    d = (y.hi - m) + y.lo;
    if (fabs(d) < ldexp(m, AMBIG32)) {
      uint64_t mo;
      int me;
      odd_form_double(m, &mo, &me);
      if (tie && tie(ctx, mo, me))
        r = (lo & 1) ? lo + 1 : lo;
      else
        r = d > 0 ? lo + 1 : lo;
      break;
    }
    if (side == 0 && d < 0) {
      r = lo;
      break;
    }
    if (side == 1 && d > 0) {
      r = lo + 1;
      break;
    }
  }
  return sign ? negate_bits32(r) : r;
}

/* e^t, saturating.  */
static uint32_t exp_round32(dd t, tie_fn32 tie, const void *ctx)
{
  if (t.hi > 83.5) /* e^83.5 > maxPos = e^83.18 */
    return POSIT32_MAXPOS_BITS;
  if (t.hi < -83.5)
    return POSIT32_MINPOS_BITS;
  return round_dd32(ddx_exp(t), tie, ctx);
}

/* e^t - 1, saturating.  */
static uint32_t expm1_round32(dd t)
{
  if (t.hi > 83.5)
    return POSIT32_MAXPOS_BITS;
  return round_dd32(ddx_expm1(t), NULL, NULL);
}

static int is_integer32(uint32_t x)
{
  return round_int32(x, RI_NEAREST) == x;
}

static uint32_t neg_if32(int neg, uint32_t p)
{
  return neg ? negate_bits32(p) : p;
}

/* ---------- posit32: 5.5 Elementary functions ---------- */

/* Exact: sqrt of X * 2^E with the integer square root of a 62- or 63-bit
   integer (31 bits of root) and its remainder.  */
posit32_t p32_sqrt(posit32_t x)
{
  unpacked32 u;
  uint64_t S, R;
  int E, s, top;

  if (x.v == POSIT32_ZERO_BITS)
    return x;
  if (x.v >> 31) /* negative or NaR */
    return mk32(POSIT32_NAR_BITS);
  u = decode32(x.v);
  E = u.scale - 31; /* x = sig * 2^E */
  s = E % 2 != 0 ? 31 : 30; /* make E - s even */
  S = (uint64_t)u.sig << s;
  R = isqrt64(S);
  top = 63 - clz64(R);
  return mk32(encode32(0, top + (E - s) / 2, R << (62 - top), S != R * R));
}

/* Rounded by exact comparison: 1/sqrt(x) > m iff m^2 x < 1.  */
posit32_t p32_rsqrt(posit32_t x)
{
  sq_ctx c;
  double xd;

  if (x.v == POSIT32_ZERO_BITS || (x.v >> 31))
    return mk32(POSIT32_NAR_BITS);
  odd_form32(x.v, &c.x, &c.ex);
  c.y = 0;
  c.ey = 0;
  xd = p32_to_double(x);
  return mk32(walk32(guess32(1.0 / sqrt(xd)), cmp_rsqrt, &c));
}

posit32_t p32_exp(posit32_t x)
{
  if (x.v == POSIT32_NAR_BITS)
    return x;
  if (x.v == POSIT32_ZERO_BITS)
    return mk32(POSIT32_ONE_BITS);
  return mk32(exp_round32(dd_d(p32_to_double(x)), NULL, NULL));
}

posit32_t p32_expm1(posit32_t x)
{
  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  return mk32(expm1_round32(dd_d(p32_to_double(x))));
}

/* 2^x is irrational unless x is an integer; at integers it is computed
   exactly (2^-118, for one, is the midpoint between minPos and 2^-116).  */
posit32_t p32_exp2(posit32_t x)
{
  double xd;

  if (x.v == POSIT32_NAR_BITS)
    return x;
  xd = p32_to_double(x);
  if (is_integer32(x.v)) {
    if (xd > 1000.0)
      return mk32(POSIT32_MAXPOS_BITS);
    if (xd < -1000.0)
      return mk32(POSIT32_MINPOS_BITS);
    return mk32(encode32(0, (int)xd, UINT64_C(1) << 62, 0));
  }
  return mk32(exp_round32(dd_mul_d(DD_LN2, xd), NULL, NULL));
}

/* 2^x - 1, exactly at integers (2^24 - 1 and -(1 - 2^-29) are
   midpoints).  */
posit32_t p32_exp2m1(posit32_t x)
{
  double xd;

  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  xd = p32_to_double(x);
  if (is_integer32(x.v)) {
    int k;
    if (xd > 1000.0)
      return mk32(POSIT32_MAXPOS_BITS);
    k = xd < -1000.0 ? -1000 : (int)xd;
    if (k > 0) {
      if (k <= 63)
        return mk32(encode_u64_32(0, (UINT64_C(1) << k) - 1, 0));
      /* 2^k - 1 = 2^(k-1) (2 - 2^(1-k)): just below 2^k.  */
      return mk32(encode32(0, k - 1, UINT64_MAX >> 1, 1));
    }
    /* -(1 - 2^k) = -(2^-k - 1) 2^k.  */
    if (-k <= 63)
      return mk32(encode_u64_32(1, (UINT64_C(1) << -k) - 1, k));
    return mk32(encode32(1, -1, UINT64_MAX >> 1, 1));
  }
  return mk32(expm1_round32(dd_mul_d(DD_LN2, xd)));
}

static const uint64_t POW10_U64[20] = {
  UINT64_C(1), UINT64_C(10), UINT64_C(100), UINT64_C(1000),
  UINT64_C(10000), UINT64_C(100000), UINT64_C(1000000),
  UINT64_C(10000000), UINT64_C(100000000), UINT64_C(1000000000),
  UINT64_C(10000000000), UINT64_C(100000000000), UINT64_C(1000000000000),
  UINT64_C(10000000000000), UINT64_C(100000000000000),
  UINT64_C(1000000000000000), UINT64_C(10000000000000000),
  UINT64_C(100000000000000000), UINT64_C(1000000000000000000),
  UINT64_C(10000000000000000000),
};

/* 10^x is rational only at integers.  For 0 <= x <= 19 it is computed
   exactly; beyond that 10^x and 10^x - 1 have odd parts far longer than
   any midpoint's, and for negative integers they are not dyadic.  */
posit32_t p32_exp10(posit32_t x)
{
  double xd;

  if (x.v == POSIT32_NAR_BITS)
    return x;
  xd = p32_to_double(x);
  if (xd >= 0 && xd <= 19 && is_integer32(x.v))
    return mk32(encode_u64_32(0, POW10_U64[(int)xd], 0));
  return mk32(exp_round32(dd_mul_d(DD_LN10, xd), NULL, NULL));
}

/* 10^x - 1 (10^7 - 1 is a midpoint).  */
posit32_t p32_exp10m1(posit32_t x)
{
  double xd;

  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  xd = p32_to_double(x);
  if (xd >= 1 && xd <= 19 && is_integer32(x.v))
    return mk32(encode_u64_32(0, POW10_U64[(int)xd] - 1, 0));
  return mk32(expm1_round32(dd_mul_d(DD_LN10, xd)));
}

/* The logarithms of rationals are irrational except at exact powers,
   where the result is an integer and so a posit, never a midpoint.  */
static uint32_t log_common32(posit32_t x, int p1, const dd *base)
{
  double xd;
  dd y;

  if (x.v == POSIT32_NAR_BITS)
    return x.v;
  xd = p32_to_double(x);
  if (p1) {
    if (xd <= -1.0)
      return POSIT32_NAR_BITS;
    if (xd == 0.0)
      return POSIT32_ZERO_BITS;
    y = ddx_log1p(dd_d(xd));
  } else {
    if (xd <= 0.0)
      return POSIT32_NAR_BITS;
    if (xd == 1.0)
      return POSIT32_ZERO_BITS;
    y = ddx_log(dd_d(xd));
  }
  if (base)
    y = dd_div(y, *base);
  return round_dd32(y, NULL, NULL);
}

posit32_t p32_log(posit32_t x) { return mk32(log_common32(x, 0, NULL)); }
posit32_t p32_logp1(posit32_t x) { return mk32(log_common32(x, 1, NULL)); }
posit32_t p32_log2(posit32_t x) { return mk32(log_common32(x, 0, &DD_LN2)); }
posit32_t p32_log2p1(posit32_t x)
{
  return mk32(log_common32(x, 1, &DD_LN2));
}
posit32_t p32_log10(posit32_t x)
{
  return mk32(log_common32(x, 0, &DD_LN10));
}
posit32_t p32_log10p1(posit32_t x)
{
  return mk32(log_common32(x, 1, &DD_LN10));
}

enum trig32 { T_SIN, T_COS, T_TAN };

static uint32_t trig_common32(posit32_t x, enum trig32 f)
{
  double xd;
  dd r, s, c, y;
  int q;

  if (x.v == POSIT32_NAR_BITS)
    return x.v;
  if (x.v == POSIT32_ZERO_BITS)
    return f == T_COS ? POSIT32_ONE_BITS : POSIT32_ZERO_BITS;
  xd = p32_to_double(x);
  q = reduce32(x.v, xd, &r);
  ddx_sincos(r, &s, &c);
  switch (f) {
  case T_SIN:
    y = (q & 1) ? c : s;
    if (q & 2)
      y = dd_neg(y);
    break;
  case T_COS:
    y = (q & 1) ? s : c;
    if (q == 1 || q == 2)
      y = dd_neg(y);
    break;
  default:
    y = (q & 1) ? dd_neg(dd_div(c, s)) : dd_div(s, c);
    break;
  }
  return round_dd32(y, NULL, NULL);
}

posit32_t p32_sin(posit32_t x) { return mk32(trig_common32(x, T_SIN)); }
posit32_t p32_cos(posit32_t x) { return mk32(trig_common32(x, T_COS)); }
posit32_t p32_tan(posit32_t x) { return mk32(trig_common32(x, T_TAN)); }

/* sinpi, cospi and tanpi reduce the argument exactly, as for posit16:
   every posit32 of magnitude >= 1/2 is a multiple of 2^-28, so the
   subtractions from 1/2, 1 and 2 below are exact.  The only rational
   values are 0, +-1/2 (not at dyadic arguments) and +-1, all found
   exactly here.  */
posit32_t p32_sinpi(posit32_t x)
{
  double xd, a, s;
  dd sn, cs;

  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  xd = p32_to_double(x);
  a = fmod(fabs(xd), 2.0);
  s = xd < 0 ? -1.0 : 1.0;
  if (a >= 1.0) {
    a -= 1.0;
    s = -s;
  }
  if (a > 0.5)
    a = 1.0 - a; /* a in [0, 1/2] */
  if (a == 0.0)
    return mk32(POSIT32_ZERO_BITS);
  if (a == 0.5)
    return mk32(s > 0 ? POSIT32_ONE_BITS : negate_bits32(POSIT32_ONE_BITS));
  if (a <= 0.25) {
    ddx_sincos(dd_mul_d(DD_PI, a), &sn, &cs);
    return mk32(neg_if32(s < 0, round_dd32(sn, NULL, NULL)));
  }
  ddx_sincos(dd_mul_d(DD_PI, 0.5 - a), &sn, &cs);
  return mk32(neg_if32(s < 0, round_dd32(cs, NULL, NULL)));
}

posit32_t p32_cospi(posit32_t x)
{
  double a;
  int neg = 0;
  dd sn, cs;

  if (x.v == POSIT32_NAR_BITS)
    return x;
  a = fmod(fabs(p32_to_double(x)), 2.0);
  if (a > 1.0)
    a = 2.0 - a; /* [0, 1] */
  if (a > 0.5) {
    a = 1.0 - a;
    neg = 1;
  }
  if (a == 0.5)
    return mk32(POSIT32_ZERO_BITS);
  if (a == 0.0)
    return mk32(neg_if32(neg, POSIT32_ONE_BITS));
  if (a <= 0.25) {
    ddx_sincos(dd_mul_d(DD_PI, a), &sn, &cs);
    return mk32(neg_if32(neg, round_dd32(cs, NULL, NULL)));
  }
  ddx_sincos(dd_mul_d(DD_PI, 0.5 - a), &sn, &cs);
  return mk32(neg_if32(neg, round_dd32(sn, NULL, NULL)));
}

posit32_t p32_tanpi(posit32_t x)
{
  double xd, a;
  int neg;
  dd sn, cs;

  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  xd = p32_to_double(x);
  a = fmod(fabs(xd), 1.0);
  neg = xd < 0;
  if (a > 0.5) {
    a = 1.0 - a;
    neg = !neg;
  }
  if (a == 0.0)
    return mk32(POSIT32_ZERO_BITS);
  if (a == 0.5)
    return mk32(POSIT32_NAR_BITS); /* pole */
  if (a == 0.25)
    return mk32(neg_if32(neg, POSIT32_ONE_BITS));
  if (a < 0.25) {
    ddx_sincos(dd_mul_d(DD_PI, a), &sn, &cs);
    return mk32(neg_if32(neg, round_dd32(dd_div(sn, cs), NULL, NULL)));
  }
  ddx_sincos(dd_mul_d(DD_PI, 0.5 - a), &sn, &cs);
  return mk32(neg_if32(neg, round_dd32(dd_div(cs, sn), NULL, NULL)));
}

/* asin(x) = atan(x / sqrt((1 - x)(1 + x))) and
   acos(x) = 2 atan(sqrt((1 - x) / (1 + x))); 1 - x and 1 + x are exact as
   double-doubles.  */
static dd asin_dd(double x)
{
  dd d = dd_mul(two_sum(1.0, -x), two_sum(1.0, x));
  return ddx_atan(dd_div(dd_d(x), ddx_sqrt(d)));
}

static dd acos_dd(double x)
{
  dd d = dd_div(two_sum(1.0, -x), two_sum(1.0, x));
  return dd_mul_d(ddx_atan(ddx_sqrt(d)), 2.0);
}

/* The ...pi forms are rational only at x = 0, +-1/2 and +-1 (Niven); at
   +-1/2 the results (1/6, 1/3, 2/3) are not dyadic, so never midpoints. */
static uint32_t asin_common32(posit32_t x, int is_acos, int pi_form)
{
  double xd;
  dd y;

  if (x.v == POSIT32_NAR_BITS)
    return x.v;
  xd = p32_to_double(x);
  if (fabs(xd) > 1.0)
    return POSIT32_NAR_BITS;
  if (is_acos) {
    if (xd == 1.0)
      return POSIT32_ZERO_BITS;
    if (xd == -1.0)
      return pi_form ? POSIT32_ONE_BITS : round_dd32(DD_PI, NULL, NULL);
    if (xd == 0.0 && pi_form)
      return 0x38000000; /* 1/2 */
    y = acos_dd(xd);
  } else {
    if (xd == 0.0)
      return POSIT32_ZERO_BITS;
    if (fabs(xd) == 1.0) {
      uint32_t r = pi_form ? 0x38000000 : round_dd32(DD_PIO2, NULL, NULL);
      return neg_if32(xd < 0, r);
    }
    y = asin_dd(xd);
  }
  if (pi_form)
    y = dd_div(y, DD_PI);
  return round_dd32(y, NULL, NULL);
}

posit32_t p32_asin(posit32_t x) { return mk32(asin_common32(x, 0, 0)); }
posit32_t p32_asinpi(posit32_t x) { return mk32(asin_common32(x, 0, 1)); }
posit32_t p32_acos(posit32_t x) { return mk32(asin_common32(x, 1, 0)); }
posit32_t p32_acospi(posit32_t x) { return mk32(asin_common32(x, 1, 1)); }

posit32_t p32_atan(posit32_t x)
{
  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  return mk32(round_dd32(ddx_atan(dd_d(p32_to_double(x))), NULL, NULL));
}

/* atanpi(+-1) = +-1/4 is a posit, found by rounding like any other.  */
posit32_t p32_atanpi(posit32_t x)
{
  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  return mk32(round_dd32(dd_div(ddx_atan(dd_d(p32_to_double(x))), DD_PI),
                         NULL, NULL));
}

/* sinh = (E + E / (E + 1)) / 2 with E = expm1(|x|): no cancellation.  */
posit32_t p32_sinh(posit32_t x)
{
  double xd;
  dd E;

  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  xd = p32_to_double(x);
  if (fabs(xd) > 84.0) /* sinh(84) > maxPos */
    return mk32(neg_if32(xd < 0, POSIT32_MAXPOS_BITS));
  E = ddx_expm1(dd_d(fabs(xd)));
  E = dd_mul_d(dd_add(E, dd_div(E, dd_add(E, DD_ONE))), 0.5);
  return mk32(neg_if32(xd < 0, round_dd32(E, NULL, NULL)));
}

posit32_t p32_cosh(posit32_t x)
{
  double xd;
  dd E;

  if (x.v == POSIT32_NAR_BITS)
    return x;
  if (x.v == POSIT32_ZERO_BITS)
    return mk32(POSIT32_ONE_BITS);
  xd = fabs(p32_to_double(x));
  if (xd > 84.0)
    return mk32(POSIT32_MAXPOS_BITS);
  E = ddx_exp(dd_d(xd));
  E = dd_mul_d(dd_add(E, dd_div(DD_ONE, E)), 0.5);
  return mk32(round_dd32(E, NULL, NULL));
}

/* tanh = E / (E + 2) with E = expm1(2|x|).  */
posit32_t p32_tanh(posit32_t x)
{
  double xd;
  dd E;

  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  xd = p32_to_double(x);
  if (fabs(xd) > 40.0) /* 1 - tanh < 2^-115: rounds to 1 */
    return mk32(neg_if32(xd < 0, POSIT32_ONE_BITS));
  E = ddx_expm1(dd_d(2.0 * fabs(xd)));
  E = dd_div(E, dd_add(E, dd_d(2.0)));
  return mk32(neg_if32(xd < 0, round_dd32(E, NULL, NULL)));
}

/* asinh |x| = log1p(|x| + x^2 / (1 + sqrt(1 + x^2))).  */
posit32_t p32_asinh(posit32_t x)
{
  double xd, a;
  dd x2, t;

  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  xd = p32_to_double(x);
  a = fabs(xd);
  x2 = two_prod(a, a);
  t = dd_add(dd_d(a),
             dd_div(x2, dd_add(DD_ONE, ddx_sqrt(dd_add(DD_ONE, x2)))));
  return mk32(neg_if32(xd < 0, round_dd32(ddx_log1p(t), NULL, NULL)));
}

/* acosh x = log1p((x - 1) + sqrt((x - 1)(x + 1))).  */
posit32_t p32_acosh(posit32_t x)
{
  double xd;
  dd xm1, t;

  if (x.v == POSIT32_NAR_BITS)
    return x;
  xd = p32_to_double(x);
  if (xd < 1.0)
    return mk32(POSIT32_NAR_BITS);
  if (xd == 1.0)
    return mk32(POSIT32_ZERO_BITS);
  xm1 = two_sum(xd, -1.0);
  t = dd_add(xm1, ddx_sqrt(dd_mul(xm1, two_sum(xd, 1.0))));
  return mk32(round_dd32(ddx_log1p(t), NULL, NULL));
}

/* atanh |x| = log1p(2|x| / (1 - |x|)) / 2.  */
posit32_t p32_atanh(posit32_t x)
{
  double xd, a;
  dd t;

  if (x.v == POSIT32_NAR_BITS || x.v == POSIT32_ZERO_BITS)
    return x;
  xd = p32_to_double(x);
  a = fabs(xd);
  if (a >= 1.0)
    return mk32(POSIT32_NAR_BITS);
  t = dd_div(dd_d(2.0 * a), two_sum(1.0, -a));
  return mk32(neg_if32(xd < 0, round_dd32(dd_mul_d(ddx_log1p(t), 0.5),
                                          NULL, NULL)));
}

/* ---------- posit32: 5.6 Elementary functions of two arguments ---------- */

/* Exact.  If the scales differ by 16 or more, (b/a)^2 < 2^-30 and the
   result lies strictly between |a| and |a| (1 + 2^-31), closer to |a| than
   the next midpoint (at least 2^-29 away relatively): it rounds to |a|.
   Otherwise it is rounded by exact comparison with midpoints: hypot > m
   iff a^2 + b^2 > m^2.  */
posit32_t p32_hypot(posit32_t a, posit32_t b)
{
  unpacked32 ua, ub;
  sq_ctx c;
  double ad, bd;

  if (a.v == POSIT32_NAR_BITS || b.v == POSIT32_NAR_BITS)
    return mk32(POSIT32_NAR_BITS);
  if (a.v == POSIT32_ZERO_BITS || b.v == POSIT32_ZERO_BITS)
    return p32_abs(mk32(a.v | b.v));
  ua = decode32(a.v);
  ub = decode32(b.v);
  if (ua.scale - ub.scale >= 16)
    return p32_abs(a);
  if (ub.scale - ua.scale >= 16)
    return p32_abs(b);
  odd_form32(a.v, &c.x, &c.ex);
  odd_form32(b.v, &c.y, &c.ey);
  ad = p32_to_double(a);
  bd = p32_to_double(b);
  return mk32(walk32(guess32(sqrt(ad * ad + bd * bd)), cmp_hypot, &c));
}

typedef struct {
  uint32_t a; /* |a|, a posit32 */
  uint32_t b;
} pow_ctx;

/* Is |a|^b exactly m * 2^e (m odd)?  With |a| = A 2^ea (A odd) and
   b = B 2^eb (B odd): for an integer b compare powers directly.  For
   b = B / 2^j, |a|^b = m needs |a| to be a perfect 2^j-th power (B is odd),
   so take j exact square roots first.  */
static int pow_tie32(const void *ctx, uint64_t m, int e)
{
  const pow_ctx *p = ctx;
  uint64_t A, B;
  int ea, eb, bneg = (int)(p->b >> 31);
  long long n;

  odd_form32(p->a, &A, &ea);
  odd_form32(p->b, &B, &eb);
  if (eb >= 0) {
    if (eb > 34)
      return 0; /* |b| >= 2^35: never near a midpoint unless |a| = 1 */
    n = (long long)(B << eb);
  } else {
    for (int j = -eb; j > 0; j--) {
      uint64_t r;
      if (ea % 2 != 0)
        return 0;
      r = isqrt64(A);
      if (r * r != A)
        return 0;
      A = r;
      ea /= 2;
    }
    n = (long long)B;
  }
  return int_pow_equals(A, ea, bneg ? -n : n, m, e);
}

/* b is an integer-valued posit.  Integers of magnitude 2^28 or more are
   even.  */
static int is_odd_integer32(uint32_t b)
{
  unpacked32 u = decode32(b);

  if (u.scale < 0 || u.scale >= 28)
    return 0;
  return (int)((u.sig >> (31 - u.scale)) & 1);
}

/* pow follows the same Section 5.1 rules as p16_pow.  It is evaluated as
   e^(b log|a|) in double-double; ties (such as 3^2 halfway between two
   posits at large scales) are found by pow_tie32.  */
posit32_t p32_pow(posit32_t a, posit32_t b)
{
  pow_ctx c;
  int neg = 0;
  double ad, bd;

  if (a.v == POSIT32_NAR_BITS || b.v == POSIT32_NAR_BITS)
    return mk32(POSIT32_NAR_BITS);
  if (b.v == POSIT32_ZERO_BITS)
    return mk32(a.v == POSIT32_ZERO_BITS ? POSIT32_NAR_BITS
                                         : POSIT32_ONE_BITS);
  if (a.v == POSIT32_ZERO_BITS)
    return mk32((b.v >> 31) ? POSIT32_NAR_BITS : POSIT32_ZERO_BITS);
  if (a.v >> 31) {
    if (!is_integer32(b.v))
      return mk32(POSIT32_NAR_BITS); /* complex */
    neg = is_odd_integer32(b.v);
  }
  c.a = p32_abs(a).v;
  c.b = b.v;
  if (c.a == POSIT32_ONE_BITS)
    return mk32(neg_if32(neg, POSIT32_ONE_BITS));
  ad = p32_to_double(mk32(c.a));
  bd = p32_to_double(b);
  return mk32(neg_if32(neg, exp_round32(dd_mul_d(ddx_log(dd_d(ad)), bd),
                                        pow_tie32, &c)));
}

/* As div_below16: y / x rounded as if slightly smaller in magnitude.  For
   x > 0 and |y/x| < 2^-29, atan(r) = r (1 - d) with 0 < d < 2^-59.  A
   quotient of two 28-bit significands that is not exactly a midpoint is
   at least 2^-58 (relative) away from every midpoint, so rounding "r
   minus a little" is correct.  */
static uint32_t div_below32(uint32_t y, uint32_t x)
{
  unpacked32 uy = decode32(y), ux = decode32(x);
  uint64_t num = (uint64_t)uy.sig << 32, q = num / ux.sig, sig;
  int scale = uy.scale - ux.scale, sticky = (num % ux.sig) != 0;

  if (q >> 32) {
    sig = q << 30;
  } else {
    sig = q << 31;
    scale--;
  }
  if (!sticky) {
    if (sig == UINT64_C(1) << 62) {
      scale--;
      sig = UINT64_C(0x7FFFFFFFFFFFFFFF);
    } else {
      sig--;
    }
    sticky = 1;
  }
  return encode32(uy.sign ^ ux.sign, scale, sig, sticky);
}

/* Standard argument order: the angle of x + iy, in (-pi, pi].  atan2pi's
   rational values (0, +-1/4, +-1/2, +-3/4, 1) are posits.  */
static uint32_t atan2_common32(posit32_t x, posit32_t y, int pi_form)
{
  double xd, yd;
  dd t;

  if (x.v == POSIT32_NAR_BITS || y.v == POSIT32_NAR_BITS
      || (x.v == POSIT32_ZERO_BITS && y.v == POSIT32_ZERO_BITS))
    return POSIT32_NAR_BITS;
  xd = p32_to_double(x);
  yd = p32_to_double(y);
  if (y.v == POSIT32_ZERO_BITS) {
    if (xd > 0)
      return POSIT32_ZERO_BITS;
    return pi_form ? POSIT32_ONE_BITS : round_dd32(DD_PI, NULL, NULL);
  }
  if (x.v == POSIT32_ZERO_BITS) {
    uint32_t r = pi_form ? 0x38000000 : round_dd32(DD_PIO2, NULL, NULL);
    return neg_if32(yd < 0, r);
  }
  if (!pi_form && xd > 0
      && decode32(y.v).scale - decode32(x.v).scale <= -30)
    return div_below32(y.v, x.v);
  t = ddx_atan(dd_div(dd_d(fabs(yd)), dd_d(fabs(xd))));
  if (xd < 0)
    t = dd_sub(DD_PI, t);
  if (pi_form)
    t = dd_div(t, DD_PI);
  return neg_if32(yd < 0, round_dd32(t, NULL, NULL));
}

posit32_t p32_atan2(posit32_t x, posit32_t y)
{
  return mk32(atan2_common32(x, y, 0));
}

posit32_t p32_atan2pi(posit32_t x, posit32_t y)
{
  return mk32(atan2_common32(x, y, 1));
}

/* ---------- posit32: 5.7 Functions of three arguments ---------- */

/* Exact: the product of three 28-bit significands, 84 bits, as two 64-bit
   halves.  */
posit32_t p32_fmm(posit32_t a, posit32_t b, posit32_t c)
{
  unpacked32 ua, ub, uc;
  uint64_t ab, lo, hi, H, L, sig;
  int top, sticky, scale;

  if (a.v == POSIT32_NAR_BITS || b.v == POSIT32_NAR_BITS
      || c.v == POSIT32_NAR_BITS)
    return mk32(POSIT32_NAR_BITS);
  if (a.v == POSIT32_ZERO_BITS || b.v == POSIT32_ZERO_BITS
      || c.v == POSIT32_ZERO_BITS)
    return mk32(POSIT32_ZERO_BITS);
  ua = decode32(a.v);
  ub = decode32(b.v);
  uc = decode32(c.v);
  ab = (uint64_t)(ua.sig >> 4) * (ub.sig >> 4); /* < 2^56 */
  lo = (ab & UINT64_C(0xFFFFFFFF)) * (uc.sig >> 4); /* < 2^60 */
  hi = (ab >> 32) * (uc.sig >> 4); /* < 2^52 */
  L = lo + (hi << 32);
  H = (hi >> 32) + (L < lo);
  /* The product is H 2^64 + L, with value scale 2^-81.  */
  if (H) {
    top = 127 - clz64(H);
  } else {
    top = 63 - clz64(L);
  }
  if (top <= 62) {
    sig = L << (62 - top);
    sticky = 0;
  } else {
    int sh = top - 62; /* 1 .. 21 */
    sig = (L >> sh) | (H << (64 - sh));
    sticky = (L & ((UINT64_C(1) << sh) - 1)) != 0;
  }
  scale = ua.scale + ub.scale + uc.scale - 81 + top;
  return mk32(encode32(ua.sign ^ ub.sign ^ uc.sign, scale, sig, sticky));
}

/* ---------- posit32: 5.8 Functions of one posit and one integer ---------- */

typedef struct {
  uint32_t x;
  long long n;
} xn_ctx;

/* Is (1 + x)^n exactly m * 2^e?  1 + x is computed exactly when its odd
   part fits in 63 bits; otherwise its odd part exceeds 2^34, and no power
   of it equals a midpoint's odd part (below 2^30).  */
static int compound_tie32(const void *ctx, uint64_t m, int e)
{
  const xn_ctx *c = ctx;
  uint64_t X, base;
  int ex, be;
  long long num;
  int xneg = (int)(c->x >> 31);

  odd_form32(c->x, &X, &ex);
  if (ex >= 0 && ex <= 34) {
    num = 1 + (xneg ? -1 : 1) * (long long)(X << ex);
    be = 0;
  } else if (ex < 0 && ex >= -62) {
    num = (long long)(UINT64_C(1) << -ex) + (xneg ? -1 : 1) * (long long)X;
    be = ex;
  } else {
    return 0;
  }
  if (num == 0)
    return 0;
  base = (uint64_t)(num < 0 ? -num : num);
  make_odd(&base, &be);
  return int_pow_equals(base, be, c->n, m, e);
}

/* compound(x, n) = (1 + x)^n with the same rules as p16_compoundn,
   evaluated as e^(n log|1 + x|).  */
posit32_t p32_compoundn(posit32_t x, long long n)
{
  double xd;
  int neg;
  xn_ctx c;
  dd l;

  if (x.v == POSIT32_NAR_BITS)
    return x;
  if (n == 0)
    return mk32(POSIT32_ONE_BITS);
  if (x.v == negate_bits32(POSIT32_ONE_BITS)) /* x = -1: 0^n */
    return mk32(n > 0 ? POSIT32_ZERO_BITS : POSIT32_NAR_BITS);
  if (x.v == POSIT32_ZERO_BITS)
    return mk32(POSIT32_ONE_BITS);
  xd = p32_to_double(x);
  neg = xd < -1.0 && (n % 2 != 0);
  l = xd < -1.0 ? ddx_log(two_sum(-1.0, -xd)) : ddx_log1p(dd_d(xd));
  c.x = x.v;
  c.n = n;
  return mk32(neg_if32(neg, exp_round32(dd_mul(l, dd_from_ll(n)),
                                        compound_tie32, &c)));
}

/* x^(1/n) = m  <=>  m^n = |x|.  */
static int rootn_tie32(const void *ctx, uint64_t m, int e)
{
  const xn_ctx *c = ctx;
  uint64_t X;
  int ex;

  odd_form32(c->x, &X, &ex);
  return int_pow_equals(m, e, c->n, X, ex);
}

posit32_t p32_rootn(posit32_t x, long long n)
{
  int neg;
  xn_ctx c;

  if (x.v == POSIT32_NAR_BITS || n == 0)
    return mk32(POSIT32_NAR_BITS);
  if (x.v == POSIT32_ZERO_BITS)
    return mk32(n > 0 ? POSIT32_ZERO_BITS : POSIT32_NAR_BITS);
  neg = (int)(x.v >> 31);
  if (neg && n % 2 == 0)
    return mk32(POSIT32_NAR_BITS);
  c.x = p32_abs(x).v;
  c.n = n;
  if (c.x == POSIT32_ONE_BITS)
    return mk32(neg_if32(neg, POSIT32_ONE_BITS));
  return mk32(neg_if32(neg, exp_round32(
      dd_div(ddx_log(dd_d(p32_to_double(mk32(c.x)))), dd_from_ll(n)),
      rootn_tie32, &c)));
}

/* ======================================================================

   posit8: n = 8, es = 2.  minPos = 2^-24, maxPos = 2^24.

   The posit8 code follows the posit16 code function by function.  A
   posit8 with 8 zero bits appended is a posit16 with the same value
   (Section 6.1), so decoding reuses decode16; encode8 rounds a 63-bit
   significand to 7 bits exactly as encode16 rounds to 15.  The elementary
   functions use the same double kernels as posit16, with their own table
   of hard inputs (posit8_elementary.inc), and every result of every
   function is verified exhaustively by test/test_posit8.c.

   ====================================================================== */

#define SCALE8_MAX 24 /* maxPos = 2^24 */
#define SCALE8_MIN (-24) /* minPos = 2^-24 */

static uint8_t negate_bits8(uint8_t p)
{
  return (uint8_t)(0u - p);
}

static posit8_t mk8(uint8_t v)
{
  posit8_t c;
  c.v = v;
  return c;
}

/* p must not be zero or NaR.  */
static unpacked16 decode8(uint8_t p)
{
  return decode16((uint16_t)(p << 8));
}

/* As encode16: round and encode the positive value 2^scale * sig / 2^62,
   2^62 <= sig < 2^63, plus a little if sticky.  */
static uint8_t encode8(int sign, int scale, uint64_t sig, int sticky)
{
  uint8_t p;

  if (scale >= SCALE8_MAX) {
    p = POSIT8_MAXPOS_BITS;
  } else if (scale < SCALE8_MIN) {
    p = POSIT8_MINPOS_BITS;
  } else {
    int r = scale >= 0 ? scale / 4 : -((3 - scale) / 4);
    int e = scale - 4 * r;
    int len; /* regime length including terminator, <= 7 here */
    uint64_t regime, frac, str;
    int guard;

    if (r >= 0) {
      len = r + 2;
      regime = ((UINT64_C(1) << (r + 1)) - 1) << 1;
    } else {
      len = 1 - r;
      regime = 1;
    }
    frac = sig & ((UINT64_C(1) << 62) - 1);
    str = regime << (64 - len);
    str |= (uint64_t)e << (62 - len);
    str |= frac >> len;
    sticky |= (frac & ((UINT64_C(1) << len) - 1)) != 0;

    /* Keep 7 bits, round to nearest, ties to an even encoding.  */
    p = (uint8_t)(str >> 57);
    guard = (int)((str >> 56) & 1);
    sticky |= (str & ((UINT64_C(1) << 56) - 1)) != 0;
    if (guard && (sticky || (p & 1)))
      p++;
  }
  return sign ? negate_bits8(p) : p;
}

/* ---------- posit8: 5.2 Basic functions ---------- */

posit8_t p8_neg(posit8_t x)
{
  return mk8(negate_bits8(x.v));
}

posit8_t p8_abs(posit8_t x)
{
  return mk8((x.v & 0x80) ? negate_bits8(x.v) : x.v);
}

posit8_t p8_sign(posit8_t x)
{
  if (x.v == POSIT8_NAR_BITS || x.v == POSIT8_ZERO_BITS)
    return x;
  return mk8((x.v & 0x80) ? negate_bits8(POSIT8_ONE_BITS) : POSIT8_ONE_BITS);
}

/* As round_int16.  Every posit8 with |x| >= 8 is an integer (at most 3
   fraction bits), and every integer up to 16 is a posit8, so the result
   is exact.  */
static uint8_t round_int8(uint8_t x, enum round_int_mode mode)
{
  unpacked16 u;
  uint32_t n;
  int up, top;

  if (x == POSIT8_NAR_BITS || x == POSIT8_ZERO_BITS)
    return x;
  u = decode8(x);
  if (u.scale >= 3)
    return x;
  if (u.scale < 0) {
    int above_half = u.scale == -1 && u.sig != UINT32_C(0x80000000);
    n = 0;
    if (mode == RI_NEAREST)
      up = above_half;
    else
      up = (mode == RI_CEIL) != u.sign;
  } else {
    int shift = 31 - u.scale; /* 29..31 */
    uint32_t rem = u.sig & ((UINT32_C(1) << shift) - 1);
    uint32_t half = UINT32_C(1) << (shift - 1);

    n = u.sig >> shift;
    if (rem == 0)
      return x;
    if (mode == RI_NEAREST)
      up = rem > half || (rem == half && (n & 1));
    else
      up = (mode == RI_CEIL) != u.sign;
  }
  n += (uint32_t)up;
  if (n == 0)
    return POSIT8_ZERO_BITS;
  top = 31 - clz32(n);
  return encode8(u.sign, top, (uint64_t)n << (62 - top), 0);
}

posit8_t p8_nearest(posit8_t x) { return mk8(round_int8(x.v, RI_NEAREST)); }
posit8_t p8_ceil(posit8_t x) { return mk8(round_int8(x.v, RI_CEIL)); }
posit8_t p8_floor(posit8_t x) { return mk8(round_int8(x.v, RI_FLOOR)); }

posit8_t p8_next(posit8_t x)
{
  return mk8((uint8_t)(x.v + 1u));
}

posit8_t p8_prior(posit8_t x)
{
  return mk8((uint8_t)(x.v - 1u));
}

/* ---------- posit8: 5.3 Comparison functions ---------- */

static unsigned order_key8(posit8_t x)
{
  return (unsigned)(x.v ^ 0x80u);
}

bool p8_cmpeq(posit8_t a, posit8_t b) { return a.v == b.v; }
bool p8_cmpneq(posit8_t a, posit8_t b) { return a.v != b.v; }
bool p8_cmpgt(posit8_t a, posit8_t b) { return order_key8(a) > order_key8(b); }
bool p8_cmpge(posit8_t a, posit8_t b) { return order_key8(a) >= order_key8(b); }
bool p8_cmplt(posit8_t a, posit8_t b) { return order_key8(a) < order_key8(b); }
bool p8_cmple(posit8_t a, posit8_t b) { return order_key8(a) <= order_key8(b); }

/* ---------- posit8: 5.4 Arithmetic functions ---------- */

/* As add_bits16.  */
static uint8_t add_bits8(uint8_t a, uint8_t b)
{
  unpacked16 ua, ub, big, small;
  uint64_t mb, ms, sig;
  int d, scale, sticky = 0;

  if (a == POSIT8_NAR_BITS || b == POSIT8_NAR_BITS)
    return POSIT8_NAR_BITS;
  if (a == POSIT8_ZERO_BITS)
    return b;
  if (b == POSIT8_ZERO_BITS)
    return a;
  ua = decode8(a);
  ub = decode8(b);
  if (ua.scale > ub.scale || (ua.scale == ub.scale && ua.sig >= ub.sig)) {
    big = ua;
    small = ub;
  } else {
    big = ub;
    small = ua;
  }
  mb = (uint64_t)big.sig << 30;
  ms = (uint64_t)small.sig << 30;
  d = big.scale - small.scale; /* 0 <= d <= 48 */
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

    sig = mb - ms;
    if (sticky)
      sig -= 1;
    if (sig == 0)
      return POSIT8_ZERO_BITS;
    top = 63 - clz64(sig);
    scale += top - 61;
    sig <<= 62 - top;
  }
  return encode8(big.sign, scale, sig, sticky);
}

posit8_t p8_add(posit8_t a, posit8_t b)
{
  return mk8(add_bits8(a.v, b.v));
}

posit8_t p8_sub(posit8_t a, posit8_t b)
{
  return mk8(add_bits8(a.v, negate_bits8(b.v)));
}

posit8_t p8_mul(posit8_t a, posit8_t b)
{
  unpacked16 ua, ub;
  uint64_t prod;
  int scale, sticky = 0;

  if (a.v == POSIT8_NAR_BITS || b.v == POSIT8_NAR_BITS)
    return POSIT8_NAR;
  if (a.v == POSIT8_ZERO_BITS || b.v == POSIT8_ZERO_BITS)
    return POSIT8_ZERO;
  ua = decode8(a.v);
  ub = decode8(b.v);
  prod = (uint64_t)ua.sig * ub.sig;
  scale = ua.scale + ub.scale;
  if (prod >> 63) {
    sticky = (int)(prod & 1);
    prod >>= 1;
    scale++;
  }
  return mk8(encode8(ua.sign ^ ub.sign, scale, prod, sticky));
}

posit8_t p8_div(posit8_t a, posit8_t b)
{
  unpacked16 ua, ub;
  uint64_t num, q, sig;
  int scale;

  if (a.v == POSIT8_NAR_BITS || b.v == POSIT8_NAR_BITS
      || b.v == POSIT8_ZERO_BITS)
    return POSIT8_NAR;
  if (a.v == POSIT8_ZERO_BITS)
    return POSIT8_ZERO;
  ua = decode8(a.v);
  ub = decode8(b.v);
  num = (uint64_t)ua.sig << 32;
  q = num / ub.sig;
  scale = ua.scale - ub.scale;
  if (q >> 32) {
    sig = q << 30;
  } else {
    sig = q << 31;
    scale--;
  }
  return mk8(encode8(ua.sign ^ ub.sign, scale, sig, (num % ub.sig) != 0));
}

/* ---------- posit8: 5.5 Elementary functions ----------

   As for posit16: the double kernels above, rounded to posit8, except for
   the inputs in posit8_elementary.inc whose exact results lie within 2^-40
   of a posit8 rounding midpoint (tools/gen_elementary8.py, which evaluates
   every input with MPFR).  */

#include "posit8_elementary.inc"

static int hard_lookup8(const uint8_t (*tab)[2], int n, uint8_t x,
                        uint8_t *result)
{
  for (int i = 0; i < n; i++)
    if (tab[i][0] == x) {
      *result = tab[i][1];
      return 1;
    }
  return 0;
}

static uint8_t round_double8(double y)
{
  if (isinf(y))
    return y > 0 ? POSIT8_MAXPOS_BITS : negate_bits8(POSIT8_MAXPOS_BITS);
  return p8_from_double(y).v;
}

static uint8_t elem8(uint8_t x, const uint8_t (*hard)[2], int nhard,
                     double (*kernel)(double))
{
  uint8_t r;

  if (x == POSIT8_NAR_BITS)
    return POSIT8_NAR_BITS;
  if (hard_lookup8(hard, nhard, x, &r))
    return r;
  return round_double8(kernel(p8_to_double(mk8(x))));
}

#define ELEM8(name, NAME)                                                   \
  posit8_t p8_##name(posit8_t x)                                            \
  {                                                                         \
    return mk8(elem8(x.v, hard8_##name, HARD8_##NAME##_N, k_##name));       \
  }

ELEM8(sqrt, SQRT)
ELEM8(rsqrt, RSQRT)
ELEM8(exp, EXP)
ELEM8(expm1, EXPM1)
ELEM8(exp2, EXP2)
ELEM8(exp2m1, EXP2M1)
ELEM8(exp10, EXP10)
ELEM8(exp10m1, EXP10M1)
ELEM8(log, LOG)
ELEM8(logp1, LOGP1)
ELEM8(log2, LOG2)
ELEM8(log2p1, LOG2P1)
ELEM8(log10, LOG10)
ELEM8(log10p1, LOG10P1)
ELEM8(sin, SIN)
ELEM8(sinpi, SINPI)
ELEM8(cos, COS)
ELEM8(cospi, COSPI)
ELEM8(tan, TAN)
ELEM8(tanpi, TANPI)
ELEM8(asin, ASIN)
ELEM8(asinpi, ASINPI)
ELEM8(acos, ACOS)
ELEM8(acospi, ACOSPI)
ELEM8(atan, ATAN)
ELEM8(atanpi, ATANPI)
ELEM8(sinh, SINH)
ELEM8(cosh, COSH)
ELEM8(tanh, TANH)
ELEM8(asinh, ASINH)
ELEM8(acosh, ACOSH)
ELEM8(atanh, ATANH)

/* ---------- posit8: 5.6 Elementary functions of two arguments ---------- */

static uint8_t abs_bits8(uint8_t x)
{
  return (x & 0x80) ? negate_bits8(x) : x;
}

/* |x| = odd * 2^e, for x not zero or NaR.  */
static void odd_form8(uint8_t x, uint64_t *odd, int *e)
{
  odd_form16((uint16_t)(x << 8), odd, e);
}

/* As p16_hypot, exactly in integers.  |a| = A 2^(sa-3), |b| = B 2^(sb-3)
   with A, B 4-bit integers and sa >= sb.  If sa - sb >= 8 the result is
   within a factor 1 + 2^-15 of |a|, far closer than the next midpoint, so
   it rounds to |a|.  Otherwise A^2 4^(sa-sb) + B^2 < 2^22; shifted left by
   40 its integer square root has 31 bits, plus a sticky bit.  */
posit8_t p8_hypot(posit8_t a, posit8_t b)
{
  unpacked16 ua, ub, t;
  uint8_t big;
  uint64_t A, B, S, r;
  int d, top;

  if (a.v == POSIT8_NAR_BITS || b.v == POSIT8_NAR_BITS)
    return POSIT8_NAR;
  if (a.v == POSIT8_ZERO_BITS || b.v == POSIT8_ZERO_BITS)
    return mk8(abs_bits8((uint8_t)(a.v | b.v)));
  ua = decode8(a.v);
  ub = decode8(b.v);
  big = a.v;
  if (ub.scale > ua.scale) {
    t = ua;
    ua = ub;
    ub = t;
    big = b.v;
  }
  d = ua.scale - ub.scale;
  if (d >= 8)
    return mk8(abs_bits8(big));
  A = ua.sig >> 28;
  B = ub.sig >> 28;
  S = ((A * A) << (2 * d)) + B * B; /* < 2^22 */
  S <<= 40;                         /* < 2^62; the root gains 20 bits */
  r = isqrt64(S);
  top = 63 - clz64(r);
  /* sqrt(S) = r + fraction, and the result is sqrt(S) 2^(sb-3-20).  */
  return mk8(encode8(0, ub.scale - 23 + top, r << (62 - top), S != r * r));
}

static int hard_lookup2_8(const uint8_t (*tab)[3], int n, uint8_t a,
                          uint8_t b, uint8_t *result)
{
  for (int i = 0; i < n; i++)
    if (tab[i][0] == a && tab[i][1] == b) {
      *result = tab[i][2];
      return 1;
    }
  return 0;
}

/* b is an integer-valued posit.  Every posit8 integer of magnitude 16 or
   more is even, since at most 2 fraction bits follow the hidden bit
   there.  */
static int is_odd_integer8(uint8_t b)
{
  unpacked16 u = decode8(b);

  if (u.scale < 0 || u.scale >= 4)
    return 0;
  return (int)(((u.sig >> 28) >> (3 - u.scale)) & 1);
}

/* As p16_pow, with the posit8 hard cases.  */
posit8_t p8_pow(posit8_t a, posit8_t b)
{
  uint8_t r;
  double y;
  int neg = 0;

  if (a.v == POSIT8_NAR_BITS || b.v == POSIT8_NAR_BITS)
    return POSIT8_NAR;
  if (b.v == POSIT8_ZERO_BITS)
    return a.v == POSIT8_ZERO_BITS ? POSIT8_NAR : POSIT8_ONE;
  if (a.v == POSIT8_ZERO_BITS)
    return (b.v & 0x80) ? POSIT8_NAR : POSIT8_ZERO;
  if (hard_lookup2_8(hard8_pow, HARD8_POW_N, a.v, b.v, &r))
    return mk8(r);
  if (a.v & 0x80) {
    if (round_int8(b.v, RI_NEAREST) != b.v)
      return POSIT8_NAR; /* complex */
    neg = is_odd_integer8(b.v);
  }
  y = positive(pow(fabs(p8_to_double(a)), p8_to_double(b)));
  return mk8(round_double8(neg ? -y : y));
}

/* As div_below16: y / x rounded as if slightly smaller in magnitude, for
   atan2 with x > 0 and |y/x| < 2^-4.  Then atan(r) = r (1 - d) with
   0 < d < r^2 / 3 < 2^-9.5.  A quotient r of two 4-bit significands that
   is not a posit8 or a midpoint (5-bit significands) is more than 2^-9
   (relative) from every midpoint, so the factor (1 - d) cannot move it
   across one; if r is a posit or a midpoint, atan(r) lies just below it.  */
static uint8_t div_below8(uint8_t y, uint8_t x)
{
  unpacked16 uy = decode8(y), ux = decode8(x);
  uint64_t num = (uint64_t)uy.sig << 32, q = num / ux.sig, sig;
  int scale = uy.scale - ux.scale, sticky = (num % ux.sig) != 0;

  if (q >> 32) {
    sig = q << 30;
  } else {
    sig = q << 31;
    scale--;
  }
  if (!sticky) {
    if (sig == UINT64_C(1) << 62) {
      scale--;
      sig = UINT64_C(0x7FFFFFFFFFFFFFFF);
    } else {
      sig--;
    }
    sticky = 1;
  }
  return encode8(uy.sign ^ ux.sign, scale, sig, sticky);
}

static uint8_t atan2_common8(posit8_t x, posit8_t y, const uint8_t (*hard)[3],
                             int nhard, double scale)
{
  uint8_t r;

  if (x.v == POSIT8_NAR_BITS || y.v == POSIT8_NAR_BITS
      || (x.v == POSIT8_ZERO_BITS && y.v == POSIT8_ZERO_BITS))
    return POSIT8_NAR_BITS;
  if (scale == 1.0 && !(x.v & 0x80) && x.v != POSIT8_ZERO_BITS
      && y.v != POSIT8_ZERO_BITS
      && decode8(y.v).scale - decode8(x.v).scale <= -5)
    return div_below8(y.v, x.v); /* small angle: |y/x| < 2^-4 */
  if (hard_lookup2_8(hard, nhard, x.v, y.v, &r))
    return r;
  return round_double8(atan2(p8_to_double(y), p8_to_double(x)) / scale);
}

posit8_t p8_atan2(posit8_t x, posit8_t y)
{
  return mk8(atan2_common8(x, y, hard8_atan2, HARD8_ATAN2_N, 1.0));
}

posit8_t p8_atan2pi(posit8_t x, posit8_t y)
{
  return mk8(atan2_common8(x, y, hard8_atan2pi, HARD8_ATAN2PI_N, PI_D));
}

/* ---------- posit8: 5.7 Functions of three arguments ---------- */

/* Exact: the product of three 4-bit significands fits in 12 bits.  */
posit8_t p8_fmm(posit8_t a, posit8_t b, posit8_t c)
{
  unpacked16 ua, ub, uc;
  uint64_t prod;
  int top;

  if (a.v == POSIT8_NAR_BITS || b.v == POSIT8_NAR_BITS
      || c.v == POSIT8_NAR_BITS)
    return POSIT8_NAR;
  if (a.v == POSIT8_ZERO_BITS || b.v == POSIT8_ZERO_BITS
      || c.v == POSIT8_ZERO_BITS)
    return POSIT8_ZERO;
  ua = decode8(a.v);
  ub = decode8(b.v);
  uc = decode8(c.v);
  /* Each sig >> 28 is the 4-bit significand with value scale 2^-3.  */
  prod = (uint64_t)(ua.sig >> 28) * (ub.sig >> 28) * (uc.sig >> 28);
  top = 63 - clz64(prod);
  return mk8(encode8(ua.sign ^ ub.sign ^ uc.sign,
                     ua.scale + ub.scale + uc.scale - 9 + top,
                     prod << (62 - top), 0));
}

/* ---------- posit8: 5.8 Functions of one posit and one integer ----------

   As for posit16: exp(t) in double-double, with the same exact check
   when the result is within 2^-70 of a midpoint.  */

/* The midpoint between the positive posits u and u + 1: the 9-bit posit
   u followed by a 1 bit, which as a posit16 (7 zero bits appended) has
   the same value.  0 < u < maxPos.  */
static double mid_value8(uint8_t u)
{
  unpacked16 m = decode16((uint16_t)((((unsigned)u << 1) | 1) << 7));
  return ldexp((double)m.sig, m.scale - 31);
}

/* As round_dd16.  */
static uint8_t round_dd8(dd y, int *ambiguous, uint8_t *if_exact, double *mid)
{
  uint8_t c = p8_from_double(y.hi).v;

  *ambiguous = 0;
  for (int side = 0; side < 2; side++) {
    uint8_t lo = side ? c : (uint8_t)(c - 1);
    double m, d;

    if (lo == 0 || lo == POSIT8_MAXPOS_BITS)
      continue;
    m = mid_value8(lo);
    d = (y.hi - m) + y.lo;
    if (fabs(d) < ldexp(m, -70)) {
      *ambiguous = 1;
      *mid = m;
      *if_exact = (lo & 1) ? (uint8_t)(lo + 1) : lo;
      return d > 0 ? (uint8_t)(lo + 1) : lo;
    }
    if (side == 0 && d < 0)
      return lo;
    if (side == 1 && d > 0)
      return (uint8_t)(lo + 1);
  }
  return c;
}

static uint8_t exp_round8(dd t, int *ambiguous, uint8_t *if_exact,
                          double *mid)
{
  *ambiguous = 0;
  if (t.hi > 18.0) /* e^18 > maxPos = e^16.6 */
    return POSIT8_MAXPOS_BITS;
  if (t.hi < -18.0)
    return POSIT8_MINPOS_BITS;
  return round_dd8(dd_exp(t), ambiguous, if_exact, mid);
}

/* As p16_compoundn.  */
posit8_t p8_compoundn(posit8_t x, long long n)
{
  double xd, mid = 0;
  int neg, amb;
  uint8_t r, tie;

  if (x.v == POSIT8_NAR_BITS)
    return POSIT8_NAR;
  if (n == 0)
    return POSIT8_ONE;
  if (x.v == 0xC0) /* x = -1: 0^n */
    return n > 0 ? POSIT8_ZERO : POSIT8_NAR;
  xd = p8_to_double(x);
  neg = xd < -1.0 && (n % 2 != 0);
  r = exp_round8(dd_mul(xd < -1.0 ? dd_log(two_sum(-1.0, -xd))
                                  : dd_log1p(xd),
                        dd_from_ll(n)),
                 &amb, &tie, &mid);
  if (amb) {
    uint64_t X, base_odd, mid_odd;
    int ex, mid_e, base_e = 0, exact = 0;
    long long num = 0;

    odd_form8(x.v, &X, &ex);
    if (ex >= 0 && ex <= 40) {
      num = 1 + ((x.v & 0x80) ? -1 : 1) * (long long)(X << ex);
      exact = 1;
    } else if (ex < 0 && ex >= -40) {
      num = (1LL << -ex) + ((x.v & 0x80) ? -1 : 1) * (long long)X;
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
  return mk8(neg ? negate_bits8(r) : r);
}

/* As p16_rootn.  */
posit8_t p8_rootn(posit8_t x, long long n)
{
  int neg, amb;
  uint8_t r, tie;
  double mid = 0;

  if (x.v == POSIT8_NAR_BITS || n == 0)
    return POSIT8_NAR;
  if (x.v == POSIT8_ZERO_BITS)
    return n > 0 ? POSIT8_ZERO : POSIT8_NAR;
  neg = (x.v & 0x80) != 0;
  if (neg && n % 2 == 0)
    return POSIT8_NAR;
  r = exp_round8(dd_div(dd_log(dd_make(fabs(p8_to_double(x)), 0.0)),
                        dd_from_ll(n)),
                 &amb, &tie, &mid);
  if (amb) {
    uint64_t X, mid_odd;
    int ex, mid_e;

    odd_form8(x.v, &X, &ex);
    odd_form_double(mid, &mid_odd, &mid_e);
    if (int_pow_equals(mid_odd, mid_e, n, X, ex))
      r = tie;
  }
  return mk8(neg ? negate_bits8(r) : r);
}

/* ---------- posit8: 5.11 Functions involving quire value arguments ----------

   quire8_t is a 128-bit 2's complement integer times 2^-48 (minPos^2).
   Every posit8 and every product of two is an exact multiple of 2^-48
   below 2^97, and the 31 carry-guard bits above bit 96 absorb at least
   2^31 - 1 maximal products.  NaR is the sign bit alone, so an exact
   result of -2^79 is NaR too.  */

_Static_assert(sizeof(quire8_t) == 16, "quire8_t must be 2 x 64 bits");

#define Q8_SIGN UINT64_C(0x8000000000000000)
#define Q8_FRAC_BITS 48

static int q8_is_nar(quire8_t q)
{
  return q.v[1] == Q8_SIGN && q.v[0] == 0;
}

static quire8_t q8_negate(quire8_t q)
{
  quire8_t r;

  r.v[0] = ~q.v[0] + 1;
  r.v[1] = ~q.v[1] + (r.v[0] == 0);
  return r;
}

static quire8_t q8_add(quire8_t a, quire8_t b)
{
  quire8_t r;

  r.v[0] = a.v[0] + b.v[0];
  r.v[1] = a.v[1] + b.v[1] + (r.v[0] < a.v[0]);
  if ((((a.v[1] ^ r.v[1]) & (b.v[1] ^ r.v[1])) & Q8_SIGN) != 0)
    return QUIRE8_NAR;
  return r;
}

/* m * 2^s; for s < 0 the bits shifted out must be zero.  */
static quire8_t q8_shifted(uint64_t m, int s)
{
  quire8_t q = QUIRE8_ZERO_INIT;
  int w, b;

  if (s < 0) {
    m >>= -s;
    s = 0;
  }
  w = s / 64;
  b = s % 64;
  q.v[w] = m << b;
  if (b != 0 && w < 1)
    q.v[1] = m >> (64 - b);
  return q;
}

static quire8_t q8_from_posit(uint8_t p)
{
  unpacked16 u;
  quire8_t q;

  if (p == POSIT8_ZERO_BITS)
    return QUIRE8_ZERO;
  u = decode8(p);
  /* A shift of -7 .. 40; for negative shifts only zero bits go.  */
  q = q8_shifted(u.sig, u.scale - 31 + Q8_FRAC_BITS);
  return u.sign ? q8_negate(q) : q;
}

static quire8_t q8_product(uint8_t a, uint8_t b)
{
  unpacked16 ua, ub;
  quire8_t q;

  if (a == POSIT8_ZERO_BITS || b == POSIT8_ZERO_BITS)
    return QUIRE8_ZERO;
  ua = decode8(a);
  ub = decode8(b);
  /* 4-bit significands: value = m * 2^(sa + sb - 6), a shift of -6 .. 88. */
  q = q8_shifted((uint64_t)(ua.sig >> 28) * (ub.sig >> 28),
                 ua.scale + ub.scale - 6 + Q8_FRAC_BITS);
  return ua.sign != ub.sign ? q8_negate(q) : q;
}

quire8_t p8_ptoq(posit8_t a)
{
  return a.v == POSIT8_NAR_BITS ? QUIRE8_NAR : q8_from_posit(a.v);
}

quire8_t p8_qneg(quire8_t q)
{
  return q8_negate(q);
}

quire8_t p8_qabs(quire8_t q)
{
  return (q.v[1] & Q8_SIGN) ? q8_negate(q) : q;
}

quire8_t p8_qadd(quire8_t q, posit8_t a)
{
  if (q8_is_nar(q) || a.v == POSIT8_NAR_BITS)
    return QUIRE8_NAR;
  return q8_add(q, q8_from_posit(a.v));
}

quire8_t p8_qsub(quire8_t q, posit8_t a)
{
  if (q8_is_nar(q) || a.v == POSIT8_NAR_BITS)
    return QUIRE8_NAR;
  return q8_add(q, q8_from_posit(negate_bits8(a.v)));
}

quire8_t p8_qaddq(quire8_t q, quire8_t t)
{
  if (q8_is_nar(q) || q8_is_nar(t))
    return QUIRE8_NAR;
  return q8_add(q, t);
}

quire8_t p8_qsubq(quire8_t q, quire8_t t)
{
  if (q8_is_nar(q) || q8_is_nar(t))
    return QUIRE8_NAR;
  return q8_add(q, q8_negate(t));
}

quire8_t p8_qmuladd(quire8_t q, posit8_t a, posit8_t b)
{
  if (q8_is_nar(q) || a.v == POSIT8_NAR_BITS || b.v == POSIT8_NAR_BITS)
    return QUIRE8_NAR;
  return q8_add(q, q8_product(a.v, b.v));
}

quire8_t p8_qmulsub(quire8_t q, posit8_t a, posit8_t b)
{
  if (q8_is_nar(q) || a.v == POSIT8_NAR_BITS || b.v == POSIT8_NAR_BITS)
    return QUIRE8_NAR;
  return q8_add(q, q8_product(negate_bits8(a.v), b.v));
}

posit8_t p8_qtop(quire8_t q)
{
  int sign, top, shift, sticky = 0;
  uint64_t sig;

  if (q8_is_nar(q))
    return POSIT8_NAR;
  sign = (q.v[1] & Q8_SIGN) != 0;
  if (sign)
    q = q8_negate(q);
  if (q.v[1] != 0)
    top = 64 + 63 - clz64(q.v[1]);
  else if (q.v[0] != 0)
    top = 63 - clz64(q.v[0]);
  else
    return POSIT8_ZERO;
  shift = top - 62; /* the bit that lands at bit 0 of sig */
  if (shift <= 0) {
    sig = q.v[0] << -shift;
  } else if (shift < 64) {
    sig = (q.v[0] >> shift) | (q.v[1] << (64 - shift));
    sticky = (q.v[0] & ((UINT64_C(1) << shift) - 1)) != 0;
  } else {
    sig = q.v[1] >> (shift - 64);
    sticky = q.v[0] != 0
             || (shift > 64
                 && (q.v[1] & ((UINT64_C(1) << (shift - 64)) - 1)) != 0);
  }
  return mk8(encode8(sign, top - Q8_FRAC_BITS, sig, sticky));
}

/* ---------- posit8: 6.1 Conversions between precisions ---------- */

posit16_t p8_to_p16(posit8_t a)
{
  posit16_t c = { .v = (uint16_t)(a.v << 8) };
  return c;
}

posit32_t p8_to_p32(posit8_t a)
{
  return mk32((uint32_t)a.v << 24);
}

posit8_t p16_to_p8(posit16_t a)
{
  unpacked16 u;

  if (a.v == POSIT16_NAR_BITS || a.v == POSIT16_ZERO_BITS)
    return mk8((uint8_t)(a.v >> 8));
  u = decode16(a.v);
  return mk8(encode8(u.sign, u.scale, (uint64_t)u.sig << 31, 0));
}

posit8_t p32_to_p8(posit32_t a)
{
  unpacked32 u;

  if (a.v == POSIT32_NAR_BITS || a.v == POSIT32_ZERO_BITS)
    return mk8((uint8_t)(a.v >> 24));
  u = decode32(a.v);
  return mk8(encode8(u.sign, u.scale, (uint64_t)u.sig << 31, 0));
}

posit16_t p16_from_p8(posit8_t a) { return p8_to_p16(a); }
posit32_t p32_from_p8(posit8_t a) { return p8_to_p32(a); }
posit8_t p8_from_p16(posit16_t a) { return p16_to_p8(a); }
posit8_t p8_from_p32(posit32_t a) { return p32_to_p8(a); }

/* ---------- posit8: 6.3 Conversions to and from decimal strings ---------- */

static void mid_dyadic8(uint8_t u, uint64_t *m, int *e)
{
  int ex;
  double f = frexp(mid_value8(u), &ex); /* exact: 5 bits */
  *m = (uint64_t)ldexp(f, 53);
  *e = ex - 53;
}

/* As round_decimal16.  */
static uint8_t round_decimal8(const big *n, int q, double guess)
{
  uint8_t c = p8_from_double(guess).v; /* in [minPos, maxPos] */
  uint64_t m;
  int e, r;

  for (;;) {
    if (c > POSIT8_MINPOS_BITS) {
      mid_dyadic8((uint8_t)(c - 1), &m, &e);
      r = cmp_dec_bin(n, q, m, e);
      if (r < 0) {
        c--;
        continue;
      }
      if (r == 0)
        return (c & 1) ? (uint8_t)(c - 1) : c;
    }
    if (c < POSIT8_MAXPOS_BITS) {
      mid_dyadic8(c, &m, &e);
      r = cmp_dec_bin(n, q, m, e);
      if (r > 0) {
        c++;
        continue;
      }
      if (r == 0)
        return (c & 1) ? (uint8_t)(c + 1) : c;
    }
    return c;
  }
}

posit8_t p8_from_str(const char *s, bool *valid)
{
  posit8_t r = POSIT8_NAR;
  decimal d;
  int kind = parse_decimal(s, &d);

  if (kind == 2) {
    if (d.ndig == 0) {
      r.v = POSIT8_ZERO_BITS;
    } else {
      long mag = d.q + d.ndig - 1; /* the value is in [10^mag, 10^(mag+1)) */
      if (mag >= 8) /* at least 10^8 > maxPos */
        r.v = POSIT8_MAXPOS_BITS;
      else if (mag <= -9) /* below 10^-8 < minPos */
        r.v = POSIT8_MINPOS_BITS;
      else
        r.v = round_decimal8(&d.n, (int)d.q, decimal_guess(&d));
      if (d.neg)
        r.v = negate_bits8(r.v);
    }
  }
  if (valid)
    *valid = kind != 0;
  return r;
}

/* As shortest16.  */
static void shortest8(uint8_t p, uint64_t m, int e, double x, uint64_t *d,
                      int *q)
{
  big one, t;
  int k = (int)floor(log10(x));

  big_set(&one, 1);
  while (cmp_dec_bin(&one, k, m, e) > 0)
    k--;
  while (cmp_dec_bin(&one, k + 1, m, e) <= 0)
    k++;

  for (int nd = 1;; nd++) {
    int qq = k - nd + 1;
    uint64_t f = (uint64_t)floor(x / pow(10.0, qq)), c;
    int okf, okc;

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
    if (cmp_dec_bin(&t, qq, m, e) == 0) {
      *d = f;
      *q = qq;
      return;
    }
    c = f + 1;
    okf = f > 0 && round_decimal8(&t, qq, (double)f * pow(10.0, qq)) == p;
    big_set(&t, c);
    okc = round_decimal8(&t, qq, (double)c * pow(10.0, qq)) == p;
    if (okf && okc) {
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

int p8_to_str(char *s, size_t size, posit8_t a)
{
  char buf[40];
  int len;

  if (a.v == POSIT8_NAR_BITS) {
    len = sprintf(buf, "NaR");
  } else if (a.v == POSIT8_ZERO_BITS) {
    len = sprintf(buf, "0");
  } else {
    uint8_t p = abs_bits8(a.v);
    unpacked16 u = decode8(p);
    uint64_t d;
    int q;

    /* 4 significant bits: value = (sig >> 28) * 2^(scale - 3).  */
    shortest8(p, u.sig >> 28, u.scale - 3, p8_to_double(mk8(p)), &d, &q);
    len = format_decimal(buf, (a.v & 0x80) != 0, d, q);
  }
  return copy_out(s, size, buf, len);
}

/* ---------- posit8: 6.4 Conversions to and from integer formats ---------- */

static int round_to_integer8(posit8_t a, int *neg, uint64_t *mag)
{
  uint8_t r;
  unpacked16 u;

  if (a.v == POSIT8_NAR_BITS)
    return 0;
  r = p8_nearest(a).v;
  *neg = 0;
  *mag = 0;
  if (r == POSIT8_ZERO_BITS)
    return 1;
  u = decode8(r); /* an integer, so 0 <= scale <= 24 */
  *neg = u.sign;
  *mag = u.sig >> (31 - u.scale);
  return 1;
}

static int64_t to_signed8(posit8_t a, int bits)
{
  uint64_t mag, lim = UINT64_C(1) << (bits - 1);
  int neg;

  if (!round_to_integer8(a, &neg, &mag) || mag > lim - !neg)
    return -(int64_t)(lim - 1) - 1;
  return neg ? -(int64_t)mag : (int64_t)mag; /* mag <= 2^24 */
}

static uint64_t to_unsigned8(posit8_t a, int bits)
{
  uint64_t mag, msb = UINT64_C(1) << (bits - 1);
  int neg;

  if (!round_to_integer8(a, &neg, &mag) || (neg && mag != 0)
      || (mag >> (bits - 1)) > 1)
    return msb;
  return mag;
}

int8_t p8_to_i8(posit8_t a) { return (int8_t)to_signed8(a, 8); }
int16_t p8_to_i16(posit8_t a) { return (int16_t)to_signed8(a, 16); }
int32_t p8_to_i32(posit8_t a) { return (int32_t)to_signed8(a, 32); }
int64_t p8_to_i64(posit8_t a) { return to_signed8(a, 64); }
uint8_t p8_to_u8(posit8_t a) { return (uint8_t)to_unsigned8(a, 8); }
uint16_t p8_to_u16(posit8_t a) { return (uint16_t)to_unsigned8(a, 16); }
uint32_t p8_to_u32(posit8_t a) { return (uint32_t)to_unsigned8(a, 32); }
uint64_t p8_to_u64(posit8_t a) { return to_unsigned8(a, 64); }

static posit8_t from_magnitude8(int neg, uint64_t mag)
{
  int lz;

  if (mag == 0)
    return POSIT8_ZERO;
  lz = clz64(mag);
  mag <<= lz;
  return mk8(encode8(neg, 63 - lz, mag >> 1, (int)(mag & 1)));
}

static posit8_t from_signed8(int64_t x, int bits)
{
  uint64_t lim = UINT64_C(1) << (bits - 1);
  uint64_t mag = x < 0 ? 0 - (uint64_t)x : (uint64_t)x;

  if (x < 0 && mag == lim)
    return POSIT8_NAR;
  return from_magnitude8(x < 0, mag);
}

static posit8_t from_unsigned8(uint64_t x, int bits)
{
  if (x == UINT64_C(1) << (bits - 1))
    return POSIT8_NAR;
  return from_magnitude8(0, x);
}

posit8_t p8_from_i8(int8_t x) { return from_signed8(x, 8); }
posit8_t p8_from_i16(int16_t x) { return from_signed8(x, 16); }
posit8_t p8_from_i32(int32_t x) { return from_signed8(x, 32); }
posit8_t p8_from_i64(int64_t x) { return from_signed8(x, 64); }
posit8_t p8_from_u8(uint8_t x) { return from_unsigned8(x, 8); }
posit8_t p8_from_u16(uint16_t x) { return from_unsigned8(x, 16); }
posit8_t p8_from_u32(uint32_t x) { return from_unsigned8(x, 32); }
posit8_t p8_from_u64(uint64_t x) { return from_unsigned8(x, 64); }

/* ---------- posit8: float, double and long double ---------- */

/* Every posit8 is a posit16 value, so these are exact.  */
float p8_to_float(posit8_t a)
{
  return p16_to_float(p8_to_p16(a));
}

double p8_to_double(posit8_t a)
{
  return p16_to_double(p8_to_p16(a));
}

long double p8_to_long_double(posit8_t a)
{
  return (long double)p8_to_double(a);
}

posit8_t p8_from_float(float x)
{
  return p8_from_double((double)x); /* exact widening */
}

posit8_t p8_from_double(double x)
{
  uint64_t bits, mant, sig;
  int sign, bexp, scale;

  memcpy(&bits, &x, sizeof bits);
  sign = (int)(bits >> 63);
  bexp = (int)((bits >> 52) & 0x7FF);
  mant = bits & ((UINT64_C(1) << 52) - 1);
  if (bexp == 0x7FF)
    return POSIT8_NAR;
  if (bexp == 0) {
    int top;

    if (mant == 0)
      return POSIT8_ZERO;
    top = 63 - clz64(mant);
    scale = top - 1074;
    sig = mant << (62 - top);
  } else {
    scale = bexp - 1023;
    sig = (mant | (UINT64_C(1) << 52)) << 10;
  }
  return mk8(encode8(sign, scale, sig, 0));
}

/* As p16_from_long_double.  */
posit8_t p8_from_long_double(long double x)
{
  long double m, t;
  uint64_t hi;
  int e, sign;

  if (isnan(x) || isinf(x))
    return POSIT8_NAR;
  if (x == 0.0L)
    return POSIT8_ZERO;
  sign = x < 0.0L;
  m = frexpl(sign ? -x : x, &e);
  t = ldexpl(m, 63);
  hi = (uint64_t)t;
  return mk8(encode8(sign, e - 1, hi, t - (long double)hi != 0.0L));
}
