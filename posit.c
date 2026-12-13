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
  if (isinf(y))
    return y > 0 ? POSIT16_MAXPOS_BITS : negate_bits16(POSIT16_MAXPOS_BITS);
  return p16_from_double(y).v; /* NaN gives NaR */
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
