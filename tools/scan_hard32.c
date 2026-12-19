/* Scan posit32 inputs for results near a rounding midpoint.  Used by
   tools/gen_elementary32.py --generate.

   Usage: scan_hard32 NAME FIRST LAST
     For a one-argument function NAME, scans the posit32 bit patterns
     FIRST..LAST (hex, inclusive).
   Usage: scan_hard32 NAME SEED COUNT
     For pow, atan2, atan2pi, compoundn and rootn, scans COUNT (hex)
     pseudo-random inputs from SEED (hex).

   Prints the inputs (hex; for the integer functions "x n") whose result,
   approximated in long double, lies within a relative distance of 2^-48
   of a posit32 midpoint.  The exact results are then checked with MPFR.
   With the x87 64-bit long double the approximation error is far below
   2^-48, so this lists every input within about 2^-50 of a midpoint.
   This file does not use posit.c.  Results in the extreme regimes
   (|scale| > 104), where few fraction bits remain, are not scanned.  */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI_L 3.141592653589793238462643383279502884L
#define LN2_L 0.693147180559945309417232121458176568L
#define LN10_L 2.302585092994045684017991454684364208L
#define THRESH 0x1p-48L

static int clz64(uint64_t x) /* x != 0 */
{
#if defined(__GNUC__)
  return __builtin_clzll(x);
#else
  int n = 0;
  while (!(x >> 63)) {
    x <<= 1;
    n++;
  }
  return n;
#endif
}

/* Value of a posit32, NAN for NaR.  Decodes the magnitude (2's
   complement negation is exact for posits).  Only used to find
   candidates, which MPFR then checks.  */
static long double posit_value(uint32_t bits)
{
  int s = (int)(bits >> 31), k, r, e;
  uint32_t p;
  uint64_t x, y;
  long double v;

  if ((bits & 0x7FFFFFFF) == 0)
    return bits ? NAN : 0.0L;
  p = s ? (uint32_t)(0u - bits) : bits;
  x = (uint64_t)p << 33;
  if (x >> 63) {
    k = clz64(~x);
    r = k - 1;
  } else {
    k = clz64(x);
    r = -k;
  }
  y = x << (k + 1);
  e = (int)(y >> 62);
  v = ldexpl(1.0L + ldexpl((long double)(y << 2), -64), 4 * r + e);
  return s ? -v : v;
}

/* Is y within THRESH (relative) of a posit32 midpoint?  */
static int near_mid(long double y)
{
  int s, r, len, fb;
  long double t, d;

  if (isnan(y) || isinf(y) || y == 0)
    return 0;
  y = fabsl(y);
  s = ilogbl(y);
  if (s > 104 || s < -104)
    return 0;
  r = s >= 0 ? s / 4 : -((3 - s) / 4);
  len = r >= 0 ? r + 2 : 1 - r;
  fb = 29 - len; /* fraction bits at this scale */
  t = ldexpl(y, fb - s); /* in units of the posit spacing */
  d = fabsl(t - floorl(t) - 0.5L);
  return d < THRESH * t;
}

static long double sinpi_l(long double x)
{
  long double a = fmodl(fabsl(x), 2.0L), s = x < 0 ? -1 : 1;
  if (a >= 1) {
    a -= 1;
    s = -s;
  }
  if (a > 0.5L)
    a = 1 - a;
  if (a == 0)
    return 0;
  return s * (a <= 0.25L ? sinl(PI_L * a) : cosl(PI_L * (0.5L - a)));
}

static long double cospi_l(long double x)
{
  long double a = fmodl(fabsl(x), 2.0L), s = 1;
  if (a > 1)
    a = 2 - a;
  if (a > 0.5L) {
    a = 1 - a;
    s = -1;
  }
  if (a == 0.5L)
    return 0;
  return s * (a <= 0.25L ? cosl(PI_L * a) : sinl(PI_L * (0.5L - a)));
}

static long double tanpi_l(long double x)
{
  long double a = fmodl(fabsl(x), 1.0L), s = x < 0 ? -1 : 1;
  if (a > 0.5L) {
    a = 1 - a;
    s = -s;
  }
  if (a == 0 || a == 0.5L)
    return 0;
  return s * (a <= 0.25L ? tanl(PI_L * a) : 1 / tanl(PI_L * (0.5L - a)));
}

static long double expm1_base(long double x, long double ln, long double b)
{
  return fabsl(x) < 1 ? expm1l(x * ln) : powl(b, x) - 1;
}

static long double f1(const char *n, long double x)
{
#define IS(s) (strcmp(n, s) == 0)
  if (IS("sqrt")) return x < 0 ? NAN : sqrtl(x);
  if (IS("rsqrt")) return x <= 0 ? NAN : 1 / sqrtl(x);
  if (IS("exp")) return expl(x);
  if (IS("expm1")) return expm1l(x);
  if (IS("exp2")) return exp2l(x);
  if (IS("exp2m1")) return expm1_base(x, LN2_L, 2);
  if (IS("exp10")) return powl(10, x);
  if (IS("exp10m1")) return expm1_base(x, LN10_L, 10);
  if (IS("log")) return x <= 0 ? NAN : logl(x);
  if (IS("logp1")) return x <= -1 ? NAN : log1pl(x);
  if (IS("log2")) return x <= 0 ? NAN : log2l(x);
  if (IS("log2p1")) return x <= -1 ? NAN : log1pl(x) / LN2_L;
  if (IS("log10")) return x <= 0 ? NAN : log10l(x);
  if (IS("log10p1")) return x <= -1 ? NAN : log1pl(x) / LN10_L;
  if (IS("sin")) return sinl(x);
  if (IS("sinpi")) return sinpi_l(x);
  if (IS("cos")) return cosl(x);
  if (IS("cospi")) return cospi_l(x);
  if (IS("tan")) return tanl(x);
  if (IS("tanpi")) return tanpi_l(x);
  if (IS("asin")) return asinl(x);
  if (IS("asinpi")) return asinl(x) / PI_L;
  if (IS("acos")) return acosl(x);
  if (IS("acospi")) return acosl(x) / PI_L;
  if (IS("atan")) return atanl(x);
  if (IS("atanpi")) return atanl(x) / PI_L;
  if (IS("sinh")) return sinhl(x);
  if (IS("cosh")) return coshl(x);
  if (IS("tanh")) return tanhl(x);
  if (IS("asinh")) return asinhl(x);
  if (IS("acosh")) return acoshl(x);
  if (IS("atanh")) return atanhl(x);
#undef IS
  fprintf(stderr, "unknown function %s\n", n);
  exit(1);
}

static uint64_t sm_next(uint64_t *state)
{
  uint64_t z = (*state += UINT64_C(0x9E3779B97F4A7C15));
  z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
  return z ^ (z >> 31);
}

/* A random posit32: uniform bits, or (half the time) moderate magnitude
   with a random sign.  */
static uint32_t rand_posit(uint64_t r)
{
  uint32_t p;
  if (r & 1)
    return (uint32_t)(r >> 32);
  p = 0x10000000 + (uint32_t)((r >> 1) % 0x60000000);
  return (r >> 40) & 1 ? (uint32_t)(0u - p) : p;
}

/* The posit32 bit pattern of a small nonzero integer.  */
static uint32_t int_posit(int n)
{
  uint32_t lo = 1, hi = 0x7FFFFFFF;
  long double mag = fabsl((long double)n);
  while (hi - lo > 1) {
    uint32_t mid = lo + (hi - lo) / 2;
    if (posit_value(mid) <= mag)
      lo = mid;
    else
      hi = mid;
  }
  return n < 0 ? (uint32_t)(0u - lo) : lo;
}

int main(int argc, char **argv)
{
  const char *name;
  uint64_t a1, a2;

  if (argc != 4) {
    fprintf(stderr, "usage: scan_hard32 NAME FIRST LAST\n");
    return 1;
  }
  name = argv[1];
  a1 = strtoull(argv[2], NULL, 16);
  a2 = strtoull(argv[3], NULL, 16);

  if (strcmp(name, "pow") == 0 || strcmp(name, "atan2") == 0
      || strcmp(name, "atan2pi") == 0) {
    uint64_t st = a1;
    int which = name[0] == 'p' ? 0 : strcmp(name, "atan2") == 0 ? 1 : 2;
    for (uint64_t i = 0; i < a2; i++) {
      uint64_t r1 = sm_next(&st), r2 = sm_next(&st);
      uint32_t pa = rand_posit(r1), pb = rand_posit(r2);
      long double x = posit_value(pa), y = posit_value(pb), v;
      if (which == 0) {
        if ((r2 >> 20) % 4 == 0) { /* small integer exponents often */
          int n = (int)((r2 >> 24) % 64) - 32;
          if (n == 0)
            continue;
          pb = int_posit(n);
          y = n;
        }
        if (x <= 0 || isnan(y))
          continue;
        v = powl(x, y);
      } else {
        v = atan2l(y, x);
        if (which == 2)
          v /= PI_L;
      }
      if (near_mid(v))
        printf("%08X %08X\n", pa, pb);
    }
    return 0;
  }
  if (strcmp(name, "compoundn") == 0 || strcmp(name, "rootn") == 0) {
    uint64_t st = a1;
    int comp = name[0] == 'c';
    for (uint64_t i = 0; i < a2; i++) {
      uint64_t r1 = sm_next(&st), r2 = sm_next(&st);
      uint32_t pa = rand_posit(r1);
      long long n = (long long)(r2 % 2001) - 1000;
      long double x = posit_value(pa), v;
      if (n == 0 || isnan(x))
        continue;
      if (comp) {
        if (x <= -1)
          continue;
        v = expl((long double)n * log1pl(x));
      } else {
        if (x <= 0)
          continue;
        v = powl(x, 1.0L / (long double)n);
        /* powl's argument 1/n is rounded: refine with one Newton step */
        v = v - (powl(v, (long double)n) - x) / ((long double)n
                                                 * powl(v, (long double)n - 1));
      }
      if (near_mid(v))
        printf("%08X %lld\n", pa, n);
    }
    return 0;
  }
  for (uint64_t b = a1; b <= a2; b++) {
    long double x = posit_value((uint32_t)b);
    if (isnan(x))
      continue;
    if (near_mid(f1(name, x)))
      printf("%08X\n", (unsigned)b);
  }
  return 0;
}
