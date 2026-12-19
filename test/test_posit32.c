/* Unit tests for posit32.

   posit32 has 2^32 values, so most tests are random (with structured edge
   cases), not exhaustive.  Results are checked against a reference that
   is independent of posit.c:

   - Posits are decoded with a direct reading of the standard's Section
     3.3 formula, applied to the raw bits (negative posits included), into
     an exact dyadic rational F * 2^E.
   - Exact results (sums, products, quotients with a sticky bit, decimal
     strings, quire contents, integers, IEEE values) are compared exactly,
     with a small bignum, against posit values and against the (n+1)-bit
     midpoint posits, which is the Section 4.1 rounding algorithm.
   - sqrt, rsqrt and hypot results are verified by exact comparison of
     squares with the squares of the bracketing midpoints.
   - The functions of Sections 5.5 to 5.8 are checked against hashes of
     correctly rounded results computed with MPFR by
     tools/gen_elementary32.py, on structured, hard and random inputs.

   Usage: test_posit32 [random-cases]
          test_posit32 --dump NAME  */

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

#define MAXPOS POSIT32_MAXPOS_BITS
#define NAR POSIT32_NAR_BITS

static posit32_t PB(uint64_t bits)
{
  posit32_t p;
  p.v = (uint32_t)bits;
  return p;
}

static uint32_t neg32(uint32_t p)
{
  return (uint32_t)(UINT32_C(0) - p);
}

static void section(const char *name)
{
  printf("%s\n", name);
}

static void fail_msg(const char *what, uint64_t a, uint64_t b, uint64_t got,
                     uint64_t want)
{
  failures++;
  if (failures <= 50)
    printf("  FAIL %s(0x%08llX, 0x%08llX) = 0x%08llX, expected 0x%08llX\n",
           what, (unsigned long long)a, (unsigned long long)b,
           (unsigned long long)got, (unsigned long long)want);
}

static void expect_u(const char *what, uint64_t a, uint64_t b, uint64_t got,
                     uint64_t want)
{
  checks++;
  if (got != want)
    fail_msg(what, a, b, got, want);
}

static uint64_t rng_state = UINT64_C(0x5EED5EED12345678);

static uint64_t sm_next(uint64_t *state)
{
  uint64_t z = (*state += UINT64_C(0x9E3779B97F4A7C15));
  z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
  return z ^ (z >> 31);
}

static uint64_t rnd(void)
{
  return sm_next(&rng_state);
}

/* A random posit32: uniform bits, or (half the time) a value of moderate
   magnitude.  */
static uint32_t random_posit(void)
{
  uint64_t r = rnd();
  if (r & 1)
    return (uint32_t)(r >> 32);
  {
    uint32_t p = 0x20000000 + (uint32_t)((r >> 1) % 0x40000000);
    return (r >> 40) & 1 ? neg32(p) : p;
  }
}

/* ---------- A small bignum (unsigned, 32-bit limbs) ---------- */

#define TB_LIMBS 48

typedef struct {
  uint32_t w[TB_LIMBS];
  int n; /* limbs in use */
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

static void tb_mul64(tb *a, uint64_t m)
{
  tb hi = *a;
  tb_mul32(a, (uint32_t)m);
  tb_mul32(&hi, (uint32_t)(m >> 32));
  /* a += hi << 32 */
  {
    uint64_t c = 0;
    int n = hi.n + 1 > a->n ? hi.n + 1 : a->n;
    if (n > TB_LIMBS) {
      printf("tb overflow\n");
      exit(2);
    }
    for (int i = 0; i < n; i++) {
      c += (uint64_t)a->w[i] + (i >= 1 ? hi.w[i - 1] : 0);
      a->w[i] = (uint32_t)c;
      c >>= 32;
    }
    a->n = n;
    tb_norm(a);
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

static void tb_add(tb *a, const tb *b)
{
  uint64_t c = 0;
  int n = a->n > b->n ? a->n : b->n;
  for (int i = 0; i < n; i++) {
    c += (uint64_t)a->w[i] + b->w[i];
    a->w[i] = (uint32_t)c;
    c >>= 32;
  }
  a->n = n;
  if (c)
    a->w[a->n++] = (uint32_t)c;
}

static void tb_sub(tb *a, const tb *b) /* a >= b */
{
  int64_t c = 0;
  for (int i = 0; i < a->n; i++) {
    c += (int64_t)a->w[i] - (i < b->n ? b->w[i] : 0);
    a->w[i] = (uint32_t)c;
    c = c < 0 ? -1 : 0;
  }
  tb_norm(a);
}

/* a = floor(a / d); returns the remainder.  */
static uint32_t tb_div32(tb *a, uint32_t d)
{
  uint64_t r = 0;
  for (int i = a->n - 1; i >= 0; i--) {
    r = (r << 32) | a->w[i];
    a->w[i] = (uint32_t)(r / d);
    r %= d;
  }
  tb_norm(a);
  return (uint32_t)r;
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

static void tb_mulpow5(tb *a, int k)
{
  for (; k >= 13; k -= 13)
    tb_mul32(a, UINT32_C(1220703125));
  for (; k > 0; k--)
    tb_mul32(a, 5);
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

/* ---------- Reference posit decoding (Section 3.3) ---------- */

/* The n-bit posit bits (n <= 33), read with the standard's formula
   p = ((1 - 3s) + f) * 2^((1 - 2s)(4r + e + s)) straight from the raw
   bits.  Returns 0 for zero, -1 for NaR, else 1 with the value
   (-1)^sign * F * 2^E.  */
static int ref_decode(uint64_t bits, int n, int *sign, uint64_t *F, int *E)
{
  uint64_t mask = (UINT64_C(1) << n) - 1, f = 0;
  int s, k = 0, r, e = 0, m = 0, i;
  int rest[40];

  bits &= mask;
  if ((bits & (mask >> 1)) == 0)
    return bits == 0 ? 0 : -1;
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
    f = 2 * f + (uint64_t)rest[i];
  /* (1 - 3s + f / 2^m) * 2^X with X = (1 - 2s)(4r + e + s).  */
  if (s == 0) {
    *sign = 0;
    *F = (UINT64_C(1) << m) + f;
    *E = 4 * r + e - m;
  } else {
    *sign = 1;
    *F = (UINT64_C(1) << (m + 1)) - f; /* -(-2 + f/2^m) * 2^m */
    *E = -(4 * r + e + 1) - m;
  }
  return 1;
}

/* Exact double value of an n-bit posit (n <= 33); NAN for NaR.  */
static double ref_double(uint64_t bits, int n)
{
  int s, E;
  uint64_t F;
  int k = ref_decode(bits, n, &s, &F, &E);
  if (k == 0)
    return 0.0;
  if (k < 0)
    return NAN;
  return ldexp(s ? -(double)F : (double)F, E);
}

/* Value of the positive posit u, or the midpoint between u and u + 1.  */
static void pos_parts(uint32_t u, int mid, uint64_t *F, int *E)
{
  int s;
  ref_decode(mid ? ((uint64_t)u << 1) | 1 : u, mid ? 33 : 32, &s, F, E);
}

/* cmp(ctx, F, E) = sign(V - F 2^E) for the exact positive value V.  */
typedef int (*vcmp_fn)(const void *ctx, uint64_t F, int E);

static int cmp_posit(vcmp_fn cmp, const void *ctx, uint32_t u, int mid)
{
  uint64_t F;
  int E;
  pos_parts(u, mid, &F, &E);
  return cmp(ctx, F, E);
}

/* The largest positive posit whose value is <= x (x > 0), by binary
   search on exact double values; clamped to [minPos, maxPos].  */
static uint32_t search_double(double x)
{
  uint32_t lo = 1, hi = MAXPOS;
  if (!(x < INFINITY))
    return MAXPOS;
  if (x <= ref_double(1, 32))
    return 1;
  if (x >= ref_double(MAXPOS, 32))
    return MAXPOS;
  while (hi - lo > 1) {
    uint32_t mid = lo + (hi - lo) / 2;
    if (ref_double(mid, 32) <= x)
      lo = mid;
    else
      hi = mid;
  }
  return lo;
}

/* Section 4.1 rounding of an exact positive value V given by a comparator
   and an approximation.  */
static uint32_t ref_round_cmp(double approx, vcmp_fn cmp, const void *ctx)
{
  uint32_t u = search_double(approx);
  int c, cm;

  while (u > 1 && cmp_posit(cmp, ctx, u, 0) < 0)
    u--;
  while (u < MAXPOS && cmp_posit(cmp, ctx, u + 1, 0) >= 0)
    u++;
  c = cmp_posit(cmp, ctx, u, 0);
  if (c == 0 || u == MAXPOS || c < 0)
    return u; /* exact, saturated, or below minPos */
  cm = cmp_posit(cmp, ctx, u, 1);
  if (cm < 0)
    return u;
  if (cm > 0)
    return u + 1;
  return (u & 1) ? u + 1 : u;
}

/* V = mag * 2^e, plus a little if sticky.  */
typedef struct {
  const tb *mag;
  int e;
  int sticky;
} dy_ctx;

static int cmp_dy(const void *ctx, uint64_t F, int E)
{
  const dy_ctx *d = ctx;
  tb f;
  int c;
  tb_set(&f, F);
  c = dy_cmp(d->mag, d->e, &f, E);
  if (c == 0 && d->sticky)
    c = 1;
  return c;
}

static double tb_approx(const tb *a, int e)
{
  double x = 0;
  int top = a->n - 1, i;
  for (i = top; i >= 0 && i > top - 3; i--)
    x = x * 4294967296.0 + a->w[i];
  e += 32 * (i + 1);
  if (e > 2000)
    return INFINITY;
  if (e < -2000)
    return 0x1p-1000;
  return ldexp(x, e);
}

/* (-1)^sign * (mag * 2^e + sticky) rounded to posit32.  */
static uint32_t ref_round(int sign, const tb *mag, int e, int sticky)
{
  dy_ctx d;
  uint32_t u;
  if (mag->n == 0)
    return 0; /* callers never pass sticky without a magnitude */
  d.mag = mag;
  d.e = e;
  d.sticky = sticky;
  u = ref_round_cmp(tb_approx(mag, e), cmp_dy, &d);
  return sign ? neg32(u) : u;
}

static uint32_t ref_round_u64(int sign, uint64_t m, int e)
{
  tb t;
  if (m == 0)
    return 0;
  tb_set(&t, m);
  return ref_round(sign, &t, e, 0);
}

/* ---------- Reference arithmetic ---------- */

static uint32_t ref_add(uint32_t a, uint32_t b)
{
  int sa, sb, ea, eb, ka, kb, t;
  uint64_t fa, fb;
  tb A, B;

  ka = ref_decode(a, 32, &sa, &fa, &ea);
  kb = ref_decode(b, 32, &sb, &fb, &eb);
  if (ka < 0 || kb < 0)
    return NAR;
  if (ka == 0)
    return b;
  if (kb == 0)
    return a;
  t = ea < eb ? ea : eb;
  tb_set(&A, fa);
  tb_shl(&A, ea - t);
  tb_set(&B, fb);
  tb_shl(&B, eb - t);
  if (sa == sb) {
    tb_add(&A, &B);
    return ref_round(sa, &A, t, 0);
  }
  if (tb_cmp(&A, &B) == 0)
    return 0;
  if (tb_cmp(&A, &B) > 0) {
    tb_sub(&A, &B);
    return ref_round(sa, &A, t, 0);
  }
  tb_sub(&B, &A);
  return ref_round(sb, &B, t, 0);
}

static uint32_t ref_mul(uint32_t a, uint32_t b)
{
  int sa, sb, ea, eb, ka, kb;
  uint64_t fa, fb;
  ka = ref_decode(a, 32, &sa, &fa, &ea);
  kb = ref_decode(b, 32, &sb, &fb, &eb);
  if (ka < 0 || kb < 0)
    return NAR;
  if (ka == 0 || kb == 0)
    return 0;
  return ref_round_u64(sa ^ sb, fa * fb, ea + eb);
}

static uint32_t ref_div(uint32_t a, uint32_t b)
{
  int sa, sb, ea, eb, ka, kb;
  uint64_t fa, fb;
  uint32_t rem;
  tb Q;
  ka = ref_decode(a, 32, &sa, &fa, &ea);
  kb = ref_decode(b, 32, &sb, &fb, &eb);
  if (ka < 0 || kb <= 0)
    return NAR;
  if (ka == 0)
    return 0;
  tb_set(&Q, fa);
  tb_shl(&Q, 96);
  rem = tb_div32(&Q, (uint32_t)fb);
  return ref_round(sa ^ sb, &Q, ea - eb - 96, rem != 0);
}

static uint32_t ref_fmm(uint32_t a, uint32_t b, uint32_t c)
{
  int s[3], e[3], k[3];
  uint64_t f[3];
  uint32_t in[3] = { a, b, c };
  tb P;
  for (int i = 0; i < 3; i++)
    k[i] = ref_decode(in[i], 32, &s[i], &f[i], &e[i]);
  if (k[0] < 0 || k[1] < 0 || k[2] < 0)
    return NAR;
  if (k[0] == 0 || k[1] == 0 || k[2] == 0)
    return 0;
  tb_set(&P, f[0] * f[1]);
  tb_mul32(&P, (uint32_t)f[2]);
  return ref_round(s[0] ^ s[1] ^ s[2], &P, e[0] + e[1] + e[2], 0);
}

static const char *op_name[] = { "p32_add", "p32_sub", "p32_mul", "p32_div" };

static uint32_t run_op(int op, uint32_t a, uint32_t b)
{
  switch (op) {
  case 0: return p32_add(PB(a), PB(b)).v;
  case 1: return p32_sub(PB(a), PB(b)).v;
  case 2: return p32_mul(PB(a), PB(b)).v;
  default: return p32_div(PB(a), PB(b)).v;
  }
}

static uint32_t ref_op(int op, uint32_t a, uint32_t b)
{
  switch (op) {
  case 0: return ref_add(a, b);
  case 1: return ref_add(a, neg32(b));
  case 2: return ref_mul(a, b);
  default: return ref_div(a, b);
  }
}

static void check_op(int op, uint32_t a, uint32_t b)
{
  expect_u(op_name[op], a, b, run_op(op, a, b), ref_op(op, a, b));
}

/* ---------- Tests ---------- */

static const uint32_t specials[] = {
  0x00000000, 0x00000001, 0x00000002, 0x00000003, 0x00000004, 0x00000007,
  0x7FFFFFFF, 0x7FFFFFFE, 0x7FFFFFFD, 0x7FFFFFF0, 0x40000000, 0x40000001,
  0x3FFFFFFF, 0x48000000, 0x38000000, 0x50000000, 0x30000000, 0x60000000,
  0x20000000, 0x70000000, 0x10000000, 0x00010000, 0x7FFF0000, 0x55555555,
  0x2AAAAAAA, 0x12345678, 0x0FFFFFFF, 0x40000010, 0x80000000, 0x80000001,
  0x80000002, 0xFFFFFFFF, 0xFFFFFFFE, 0xC0000000, 0xBFFFFFFF, 0xC0000001,
  0xB8000000, 0xC8000000, 0xEDCBA988, 0xA0000000,
};
enum { N_SPECIALS = sizeof specials / sizeof specials[0] };

static void test_reference(void)
{
  section("reference decoder sanity");
  /* Table 1 of the standard, and a few hand-computed values.  */
  expect_u("ref minPos", 1, 0, ref_double(1, 32) == 0x1p-120, 1);
  expect_u("ref maxPos", MAXPOS, 0, ref_double(MAXPOS, 32) == 0x1p120, 1);
  expect_u("ref one", 0x40000000, 0, ref_double(0x40000000, 32) == 1.0, 1);
  expect_u("ref -one", 0xC0000000, 0, ref_double(0xC0000000, 32) == -1.0, 1);
  expect_u("ref 2^-116", 2, 0, ref_double(2, 32) == 0x1p-116, 1);
  expect_u("ref 2^116", 0x7FFFFFFE, 0, ref_double(0x7FFFFFFE, 32) == 0x1p116,
           1);
  expect_u("ref 1+2^-27", 0x40000001, 0,
           ref_double(0x40000001, 32) == 1.0 + 0x1p-27, 1);
  expect_u("ref -minPos", 0xFFFFFFFF, 0,
           ref_double(0xFFFFFFFF, 32) == -0x1p-120, 1);
  expect_u("ref mid(1)", 1, 0, ref_double(3, 33) == 0x1p-118, 1);
  /* Negative posits decode to the negation of their 2's complement.  */
  for (int i = 0; i < 100000; i++) {
    uint32_t p = (uint32_t)rnd();
    if (p == NAR || p == 0)
      continue;
    checks++;
    if (ref_double(p, 32) != -ref_double(neg32(p), 32)) {
      failures++;
      printf("  FAIL ref decode symmetry at 0x%08X\n", p);
      break;
    }
  }
  /* Monotonic in the bit pattern.  */
  for (int i = 0; i < 100000; i++) {
    uint32_t p = (uint32_t)rnd() & 0x7FFFFFFE;
    checks++;
    if (!(ref_double(p, 32) < ref_double(p + 1, 32))) {
      failures++;
      printf("  FAIL ref monotonic at 0x%08X\n", p);
      break;
    }
  }
}

static void test_known_values(void)
{
  section("known values");
  expect_u("p32_add", 0x40000000, 0x40000000,
           p32_add(POSIT32_ONE, POSIT32_ONE).v, 0x48000000);
  expect_u("p32_div", 0x40000000, 0, p32_div(POSIT32_ONE, POSIT32_ZERO).v,
           NAR);
  expect_u("p32_mul", MAXPOS, MAXPOS, p32_mul(POSIT32_MAXPOS,
                                              POSIT32_MAXPOS).v, MAXPOS);
  expect_u("p32_mul", 1, 1, p32_mul(POSIT32_MINPOS, POSIT32_MINPOS).v, 1);
  expect_u("p32_sub", 0x40000000, 0x40000000,
           p32_sub(POSIT32_ONE, POSIT32_ONE).v, 0);
  expect_u("p32_add", MAXPOS, 0xFFFFFFFF, p32_add(PB(MAXPOS), PB(0xFFFFFFFF)).v,
           MAXPOS);
  expect_u("p32_add(maxPos, minPos)", 0, 0,
           p32_add(POSIT32_MAXPOS, POSIT32_MINPOS).v, MAXPOS);
  expect_u("p32_sub(minPos, minPos)", 0, 0,
           p32_sub(POSIT32_MINPOS, POSIT32_MINPOS).v, 0);
  /* 1 + 2^-28 is halfway between 1 and 1 + 2^-27: ties to even, 1.  */
  expect_u("p32_add tie", 0, 0,
           p32_add(POSIT32_ONE, p32_from_double(0x1p-28)).v, 0x40000000);
  expect_u("p32_add tie up", 0, 0,
           p32_add(PB(0x40000001), p32_from_double(0x1p-28)).v, 0x40000002);
}

static void test_special_pairs(void)
{
  section("arithmetic on special pairs");
  for (int op = 0; op < 4; op++)
    for (int i = 0; i < N_SPECIALS; i++)
      for (int j = 0; j < N_SPECIALS; j++)
        check_op(op, specials[i], specials[j]);
}

static void test_random(long n)
{
  section("arithmetic on random pairs");
  for (int op = 0; op < 4; op++)
    for (long i = 0; i < n; i++)
      check_op(op, random_posit(), random_posit());
  /* Operands with nearby scales, where cancellation and carries happen. */
  for (int op = 0; op < 2; op++)
    for (long i = 0; i < n / 4; i++) {
      uint32_t a = random_posit();
      uint32_t b = a + (uint32_t)(rnd() % 4096) - 2048;
      check_op(op, a, (rnd() & 1) ? neg32(b) : b);
    }
}

static void test_identities(long n)
{
  section("identities on random posits");
  for (long i = 0; i < n; i++) {
    uint32_t a = (uint32_t)rnd();
    if (a == NAR)
      continue;
    expect_u("a + 0", a, 0, p32_add(PB(a), POSIT32_ZERO).v, a);
    expect_u("a * 1", a, 0, p32_mul(PB(a), POSIT32_ONE).v, a);
    expect_u("a / 1", a, 0, p32_div(PB(a), POSIT32_ONE).v, a);
    expect_u("a - a", a, 0, p32_sub(PB(a), PB(a)).v, 0);
    expect_u("-a", a, 0, p32_neg(PB(a)).v, neg32(a));
    if (a != 0)
      expect_u("a / a", a, 0, p32_div(PB(a), PB(a)).v, 0x40000000);
  }
}

/* ---------- 5.2 basic functions and 5.3 comparisons ---------- */

static double ref_nearest(double x)
{
  double f = floor(x), d = x - f;
  if (d > 0.5 || (d == 0.5 && fmod(f, 2.0) != 0))
    return f + 1;
  return f;
}

static void check_basic(uint32_t a)
{
  double x = ref_double(a, 32);
  uint32_t want;
  int isnar = a == NAR;

  expect_u("p32_neg", a, 0, p32_neg(PB(a)).v, neg32(a));
  expect_u("p32_abs", a, 0, p32_abs(PB(a)).v, (a >> 31) ? neg32(a) : a);
  want = isnar ? NAR : x > 0 ? 0x40000000 : x < 0 ? 0xC0000000 : 0;
  expect_u("p32_sign", a, 0, p32_sign(PB(a)).v, want);
  want = isnar ? NAR : p32_from_double(ref_nearest(x)).v;
  expect_u("p32_nearest", a, 0, p32_nearest(PB(a)).v, want);
  want = isnar ? NAR : p32_from_double(ceil(x)).v;
  expect_u("p32_ceil", a, 0, p32_ceil(PB(a)).v, want);
  want = isnar ? NAR : p32_from_double(floor(x)).v;
  expect_u("p32_floor", a, 0, p32_floor(PB(a)).v, want);
  expect_u("p32_next", a, 0, p32_next(PB(a)).v, (uint32_t)(a + 1));
  expect_u("p32_prior", a, 0, p32_prior(PB(a)).v, (uint32_t)(a - 1));
  /* The rounded integer must be exactly representable (pIntMax = 2^23). */
  if (!isnar && fabs(x) < 0x1p23) {
    checks++;
    if (ref_double(p32_nearest(PB(a)).v, 32) != ref_nearest(x)
        || ref_double(p32_ceil(PB(a)).v, 32) != ceil(x)
        || ref_double(p32_floor(PB(a)).v, 32) != floor(x)) {
      failures++;
      printf("  FAIL rounding to integer not exact at 0x%08X\n", a);
    }
  }
}

static void check_compare(uint32_t a, uint32_t b)
{
  double x = ref_double(a, 32), y = ref_double(b, 32);
  /* NaR is below everything and equal to itself.  */
  int c;
  if (a == NAR || b == NAR)
    c = (a == NAR) && (b == NAR) ? 0 : (a == NAR ? -1 : 1);
  else
    c = x < y ? -1 : x > y ? 1 : 0;
  checks++;
  if (p32_cmpeq(PB(a), PB(b)) != (c == 0) || p32_cmpneq(PB(a), PB(b)) != (c != 0)
      || p32_cmplt(PB(a), PB(b)) != (c < 0) || p32_cmple(PB(a), PB(b)) != (c <= 0)
      || p32_cmpgt(PB(a), PB(b)) != (c > 0) || p32_cmpge(PB(a), PB(b)) != (c >= 0)) {
    failures++;
    printf("  FAIL comparison of 0x%08X and 0x%08X\n", a, b);
  }
}

static void test_basic(long n)
{
  section("Section 5.2 basic functions and 5.3 comparisons");
  for (int i = 0; i < N_SPECIALS; i++) {
    check_basic(specials[i]);
    for (int j = 0; j < N_SPECIALS; j++)
      check_compare(specials[i], specials[j]);
  }
  /* Every posit in [-2^24, 2^24] with few fraction bits, and around the
     half-integers.  */
  for (int32_t k = -4096; k <= 4096; k++) {
    double x = k / 8.0;
    uint32_t p = p32_from_double(x).v;
    for (int d = -2; d <= 2; d++)
      check_basic(p + (uint32_t)d);
  }
  for (long i = 0; i < n; i++) {
    uint32_t a = random_posit(), b = random_posit();
    check_basic(a);
    check_compare(a, b);
    check_compare(a, a + 1);
    check_compare(a, a - 1);
  }
}

/* ---------- 6.1 conversions between precisions ---------- */

static void test_precision(long n)
{
  section("Section 6.1 conversions between posit16 and posit32");
  for (uint32_t b = 0; b < 0x10000; b++) {
    posit16_t p = { .v = (uint16_t)b };
    uint32_t q = p16_to_p32(p).v;
    expect_u("p16_to_p32", b, 0, q, b << 16);
    expect_u("p32_to_p16 round trip", b, 0, p32_to_p16(PB(q)).v, b);
    expect_u("p32_from_p16", b, 0, p32_from_p16(p).v, q);
    /* The value is unchanged.  */
    checks++;
    if (b != 0x8000 && ref_double(q, 32) != p16_to_double(p)) {
      failures++;
      printf("  FAIL p16_to_p32 value at 0x%04X\n", b);
    }
  }
  /* p32_to_p16 rounds per Section 4.1: compare with p16_from_double of
     the exact value (a posit32 is exact in double).  */
  for (long i = 0; i < n; i++) {
    uint32_t a = random_posit();
    uint32_t want = a == NAR ? 0x8000 : p16_from_double(ref_double(a, 32)).v;
    expect_u("p32_to_p16", a, 0, p32_to_p16(PB(a)).v, want);
    expect_u("p16_from_p32", a, 0, p16_from_p32(PB(a)).v, want);
  }
  /* Exactly at, and next to, every posit16 midpoint.  */
  for (uint32_t b = 0; b < 0x10000; b++) {
    uint32_t m = (b << 16) | 0x8000;
    for (int d = -1; d <= 1; d++) {
      uint32_t a = m + (uint32_t)d;
      uint32_t want = a == NAR ? 0x8000
                               : p16_from_double(ref_double(a, 32)).v;
      expect_u("p32_to_p16", a, 0, p32_to_p16(PB(a)).v, want);
      expect_u("p16_from_p32", a, 0, p16_from_p32(PB(a)).v, want);
    }
  }
}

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

/* The exact double x rounded to posit32 by the reference.  */
static uint32_t ref_from_double(double x)
{
  int e;
  double m;
  if (isnan(x) || isinf(x))
    return NAR;
  if (x == 0)
    return 0;
  m = frexp(fabs(x), &e);
  return ref_round_u64(x < 0, (uint64_t)ldexp(m, 53), e - 53);
}

static uint32_t ref_from_long_double(long double x)
{
  int e;
  long double m;
  if (isnan(x) || isinf(x))
    return NAR;
  if (x == 0)
    return 0;
  m = frexpl(fabsl(x), &e);
  /* At most 64 significant bits in the formats tested here (x87).  */
  return ref_round_u64(x < 0, (uint64_t)ldexpl(m, 64), e - 64);
}

static void check_from_double(double x)
{
  expect_u("p32_from_double", dbits(x), 0, p32_from_double(x).v,
           ref_from_double(x));
}

static void check_from_float(float x)
{
  expect_u("p32_from_float", fbits(x), 0, p32_from_float(x).v,
           ref_from_double((double)x));
}

static void check_from_ld(long double x)
{
  expect_u("p32_from_long_double", dbits((double)x), 0,
           p32_from_long_double(x).v, ref_from_long_double(x));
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
  /* To double and long double: exact.  */
  expect_u("p32_to_double(NaR)", NAR, 0, dbits(p32_to_double(POSIT32_NAR)),
           UINT64_C(0x7FF8000000000000));
  expect_u("p32_to_double(0)", 0, 0, dbits(p32_to_double(POSIT32_ZERO)), 0);
  expect_u("p32_to_float(NaR)", NAR, 0, fbits(p32_to_float(POSIT32_NAR)),
           0x7FC00000);
  expect_u("p32_to_float(0)", 0, 0, fbits(p32_to_float(POSIT32_ZERO)), 0);
  for (long i = 0; i < n; i++) {
    uint32_t a = random_posit();
    double x = ref_double(a, 32);
    if (a == NAR)
      continue;
    expect_u("p32_to_double", a, 0, dbits(p32_to_double(PB(a))),
             dbits(x == 0 ? 0.0 : x));
    checks++;
    if (p32_to_long_double(PB(a)) != (long double)x) {
      failures++;
      printf("  FAIL p32_to_long_double(0x%08X)\n", a);
    }
  }
  /* To float: rounded once in the current mode.  The reference converts
     the exact double, which is also a single rounding.  */
  for (size_t m = 0; m < sizeof modes / sizeof modes[0]; m++) {
    if (fesetround(modes[m]) != 0)
      continue;
    for (long i = 0; i < n / 4; i++) {
      uint32_t a = random_posit();
      volatile double x = ref_double(a, 32);
      volatile float want = (float)x;
      if (a == NAR || a == 0)
        continue;
      expect_u("p32_to_float", a, (uint64_t)m, fbits(p32_to_float(PB(a))),
               fbits(want));
    }
    /* A posit exactly halfway between two floats: 1 + 2^-24.  */
    {
      uint32_t a = 0x40000000 | (1u << 3); /* 1 + 2^-24 */
      volatile double src = 1.0 + 0x1p-24;
      volatile float want = (float)src;
      expect_u("p32_to_float tie", a, (uint64_t)m,
               fbits(p32_to_float(PB(a))), fbits(want));
    }
    fesetround(FE_TONEAREST);
  }
  /* From double, float and long double: at and next to posits and
     midpoints, specials, random values.  */
  {
    static const double sp[] = { 0.0, -0.0, 1.0, -1.0, 0x1p120, 0x1p121,
                                 0x1p-120, 0x1p-121, 0x1p-118, 0x1p-119,
                                 1e300, -1e300, 1e-300, 4.9e-324, DBL_MAX,
                                 DBL_MIN, 0x1p118, 0x1p119 };
    for (size_t i = 0; i < sizeof sp / sizeof sp[0]; i++) {
      check_from_double(sp[i]);
      check_from_float((float)sp[i]);
      check_from_ld(sp[i]);
    }
    expect_u("p32_from_double(inf)", 0, 0, p32_from_double(INFINITY).v, NAR);
    expect_u("p32_from_double(nan)", 0, 0, p32_from_double(NAN).v, NAR);
    expect_u("p32_from_float(inf)", 0, 0, p32_from_float(-INFINITY).v, NAR);
    expect_u("p32_from_long_double(nan)", 0, 0,
             p32_from_long_double((long double)NAN).v, NAR);
  }
  for (long i = 0; i < n; i++) {
    uint32_t a = random_posit() & 0x7FFFFFFF;
    double x, mid;
    if (a == 0 || a == MAXPOS)
      continue;
    x = ref_double(a, 32);
    mid = ref_double(((uint64_t)a << 1) | 1, 33);
    check_from_double(x);
    check_from_double(-mid);
    check_from_double(mid);
    check_from_double(nextafter(mid, 0));
    check_from_double(nextafter(mid, INFINITY));
    check_from_float((float)mid);
    check_from_float(nextafterf((float)mid, 0));
    check_from_float(nextafterf((float)mid, INFINITY));
    check_from_ld((long double)mid);
    check_from_ld(nextafterl((long double)mid, 0));
    check_from_ld(nextafterl((long double)mid, INFINITY));
    {
      uint64_t r = rnd();
      double d;
      memcpy(&d, &r, sizeof d);
      check_from_double(d);
      check_from_float((float)d);
    }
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

static uint64_t lib_to_int(int t, posit32_t a)
{
  switch (t) {
  case 0: return (uint64_t)(int64_t)p32_to_i8(a) & 0xFF;
  case 1: return (uint64_t)(int64_t)p32_to_i16(a) & 0xFFFF;
  case 2: return (uint64_t)(int64_t)p32_to_i32(a) & 0xFFFFFFFF;
  case 3: return (uint64_t)p32_to_i64(a);
  case 4: return p32_to_u8(a);
  case 5: return p32_to_u16(a);
  case 6: return p32_to_u32(a);
  default: return p32_to_u64(a);
  }
}

static uint32_t lib_from_int(int t, uint64_t x)
{
  switch (t) {
  case 0: return p32_from_i8((int8_t)(uint8_t)x).v;
  case 1: return p32_from_i16((int16_t)(uint16_t)x).v;
  case 2: return p32_from_i32((int32_t)(uint32_t)x).v;
  case 3: return p32_from_i64((int64_t)x).v;
  case 4: return p32_from_u8((uint8_t)x).v;
  case 5: return p32_from_u16((uint16_t)x).v;
  case 6: return p32_from_u32((uint32_t)x).v;
  default: return p32_from_u64(x).v;
  }
}

static uint64_t type_mask(int t)
{
  int b = int_types[t].bits;
  return b == 64 ? UINT64_MAX : (UINT64_C(1) << b) - 1;
}

/* The expected bits (masked to the type) of p32_to_<type>(p).  */
static uint64_t ref_to_int(int t, uint32_t p)
{
  int b = int_types[t].bits;
  uint64_t msb = UINT64_C(1) << (b - 1);
  double r;
  if (p == NAR)
    return msb;
  r = ref_nearest(ref_double(p, 32));
  if (int_types[t].is_signed) {
    double lo = -ldexp(1.0, b - 1), hi = ldexp(1.0, b - 1);
    if (r < lo || r >= hi)
      return msb;
    return (uint64_t)(int64_t)r & type_mask(t);
  }
  if (r < 0 || r >= ldexp(1.0, b))
    return msb;
  return (uint64_t)r;
}

static uint32_t ref_from_int(int t, uint64_t x)
{
  int b = int_types[t].bits;
  uint64_t msb = UINT64_C(1) << (b - 1);
  x &= type_mask(t);
  if (x == msb)
    return NAR;
  if (int_types[t].is_signed && (x & msb)) {
    uint64_t mag = (0 - x) & type_mask(t);
    return ref_round_u64(1, mag, 0);
  }
  return ref_round_u64(0, x, 0);
}

static void check_to_int(int t, uint32_t p)
{
  expect_u("p32_to_int", p, (uint64_t)t, lib_to_int(t, PB(p)),
           ref_to_int(t, p));
}

static void check_from_int(int t, uint64_t x)
{
  x &= type_mask(t);
  expect_u("p32_from_int", x, (uint64_t)t, lib_from_int(t, x),
           ref_from_int(t, x));
}

static void test_int_conversions(long n)
{
  section("Section 6.4 integer conversions");
  for (int t = 0; t < 8; t++) {
    for (int i = 0; i < N_SPECIALS; i++)
      check_to_int(t, specials[i]);
    for (long i = 0; i < n / 8; i++)
      check_to_int(t, random_posit());
    /* Posits at and around integers and half-integers near the type's
       range ends.  */
    for (int k = -3; k <= 3; k++) {
      double ends[] = { ldexp(1.0, int_types[t].bits - 1),
                        ldexp(1.0, int_types[t].bits), 0.5, 1.5, 2.5 };
      for (size_t e = 0; e < sizeof ends / sizeof ends[0]; e++) {
        uint32_t p = p32_from_double(ends[e]).v + (uint32_t)k;
        check_to_int(t, p);
        check_to_int(t, neg32(p));
      }
    }
    if (int_types[t].bits <= 16) {
      for (uint64_t x = 0; x <= type_mask(t); x++)
        check_from_int(t, x);
    } else {
      static const uint64_t sp[] = { 0, 1, 2, 0x7FFFFF, 0x800000, 0x800001,
                                     0xFFFFFF, 0x1000001, 0x7FFFFFFF,
                                     0x80000000, 0xFFFFFFFF };
      for (size_t i = 0; i < sizeof sp / sizeof sp[0]; i++) {
        check_from_int(t, sp[i]);
        check_from_int(t, 0 - sp[i]);
      }
      check_from_int(t, UINT64_MAX);
      check_from_int(t, UINT64_C(1) << 63);
      check_from_int(t, (UINT64_C(1) << 63) - 1);
      check_from_int(t, (UINT64_C(1) << 63) + 1);
      for (long i = 0; i < n / 8; i++) {
        uint64_t r = rnd();
        check_from_int(t, r >> (r & 63));
        /* Integers at and next to integer-valued posits and midpoints. */
        {
          uint32_t p = random_posit() & 0x7FFFFFFF;
          double v = ref_double(p, 32);
          double m = ref_double(((uint64_t)p << 1) | 1, 33);
          if (v >= 1 && v < 0x1p63) {
            check_from_int(t, (uint64_t)v);
            check_from_int(t, (uint64_t)v + 1);
            check_from_int(t, (uint64_t)v - 1);
          }
          if (m >= 1 && m < 0x1p63 && m == floor(m)) {
            check_from_int(t, (uint64_t)m);
            check_from_int(t, (uint64_t)m + 1);
            check_from_int(t, (uint64_t)m - 1);
            check_from_int(t, 0 - (uint64_t)m);
          }
        }
      }
    }
  }
}

/* ---------- 6.3 decimal strings ---------- */

/* A decimal N * 10^q with N > 0.  */
typedef struct {
  tb n;
  int q;
} dec_ctx;

static int cmp_dec(const void *ctx, uint64_t F, int E)
{
  const dec_ctx *d = ctx;
  tb l = d->n, r;
  tb_set(&r, F);
  if (d->q >= 0)
    tb_mulpow5(&l, d->q);
  else
    tb_mulpow5(&r, -d->q);
  return dy_cmp(&l, d->q, &r, E);
}

/* Parse a plain decimal (digits, optional point, optional exponent) into
   sign, N and q.  Returns 0 for zero.  */
static int parse_plain(const char *s, int *neg, dec_ctx *d)
{
  int point = 0, any = 0;
  tb_set(&d->n, 0);
  d->q = 0;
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
    tb_mul32(&d->n, 10);
    if (*s != '0') {
      tb nd;
      tb_set(&nd, (uint64_t)(*s - '0'));
      tb_add(&d->n, &nd);
    }
    any |= *s != '0';
    d->q -= point;
  }
  if (*s == 'e' || *s == 'E')
    d->q += atoi(s + 1);
  return any;
}

/* The decimal string s rounded by the reference.  */
static uint32_t ref_parse(const char *s)
{
  int neg;
  dec_ctx d;
  uint32_t u;
  if (!parse_plain(s, &neg, &d))
    return 0;
  u = ref_round_cmp(fabs(strtod(s, NULL)), cmp_dec, &d);
  return neg ? neg32(u) : u;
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

static void check_to_str(uint32_t a)
{
  char s[64], t[64];
  int len = p32_to_str(s, sizeof s, PB(a));
  bool valid;
  uint32_t back = p32_from_str(s, &valid).v;
  int nd = sig_digits(s);

  checks++;
  if (len != (int)strlen(s) || len > POSIT32_STR_MAX - 1 || !valid
      || back != a || (a != NAR && nd > 10)) {
    failures++;
    printf("  FAIL p32_to_str(0x%08X) = \"%s\" (len %d, back 0x%08X)\n", a, s,
           len, back);
    return;
  }
  if (a == NAR || a == 0)
    return;
  /* Shortest: no decimal with one digit fewer converts back.  The only
     candidates are the two nearest such decimals; with printf's exact
     expansion of the value, take them by truncation and by adding one
     unit in the last place.  */
  if (nd > 1) {
    double x = fabs(ref_double(a, 32));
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
      if (dv > 0 && p32_from_str(t, NULL).v == p32_abs(PB(a)).v) {
        failures++;
        printf("  FAIL p32_to_str(0x%08X) = \"%s\" but \"%s\" also "
               "converts back\n", a, s, t);
      }
    }
  }
  /* The digits are the nearest correct ones: compare with the reference
     decimal parse.  */
  checks++;
  if (ref_parse(s) != a) {
    failures++;
    printf("  FAIL p32_to_str(0x%08X) = \"%s\" does not round back by the "
           "reference\n", a, s);
  }
}

static void check_from_str(const char *s)
{
  uint32_t want = ref_parse(s);
  bool valid;
  uint32_t got = p32_from_str(s, &valid).v;
  checks++;
  if (!valid || got != want) {
    failures++;
    printf("  FAIL p32_from_str(\"%s\") = 0x%08X, expected 0x%08X\n", s, got,
           want);
  }
}

static void test_strings(long n)
{
  char buf[200];
  section("Section 6.3 decimal strings");
  for (int i = 0; i < N_SPECIALS; i++)
    check_to_str(specials[i]);
  for (long i = 0; i < n / 10; i++)
    check_to_str(random_posit());
  /* Truncation and length queries.  */
  {
    char s[4];
    int len = p32_to_str(s, sizeof s, POSIT32_MINPOS);
    expect_u("p32_to_str length query", 1, 0,
             p32_to_str(NULL, 0, POSIT32_MINPOS), (uint64_t)len);
    expect_u("p32_to_str truncation", 1, 0, strlen(s), 3);
  }
  /* Midpoints, exactly and nudged.  */
  for (long i = 0; i < n / 20; i++) {
    uint32_t a = random_posit() & 0x7FFFFFFF;
    double m;
    if (a == 0 || a == MAXPOS)
      continue;
    m = ref_double(((uint64_t)a << 1) | 1, 33);
    snprintf(buf, sizeof buf, "%.80e", m); /* exact */
    check_from_str(buf);
    {
      char nudged[200];
      char *e = strchr(buf, 'e');
      size_t mant = (size_t)(e - buf);
      memcpy(nudged, buf, mant);
      strcpy(nudged + mant, "0000000001");
      strcat(nudged, e);
      check_from_str(nudged);
      nudged[0] = '-';
      memcpy(nudged + 1, buf, mant);
      strcpy(nudged + 1 + mant, e);
      check_from_str(nudged);
    }
  }
  for (long i = 0; i < n / 20; i++) {
    uint64_t r = rnd();
    snprintf(buf, sizeof buf, "%.*e", (int)(r % 25),
             ldexp((double)(r >> 11), (int)((r >> 4) % 260) - 180));
    check_from_str(buf);
  }
  {
    bool valid;
    static const char *bad[] = { "", "abc", "1e", "--1", "1.2.3", "inf",
                                 "nan", "0x10", " 1 2" };
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++) {
      uint32_t r = p32_from_str(bad[i], &valid).v;
      checks++;
      if (valid || r != NAR) {
        failures++;
        printf("  FAIL p32_from_str(\"%s\") accepted\n", bad[i]);
      }
    }
    expect_u("p32_from_str(NaR)", 0, 0, p32_from_str(" NaR ", &valid).v, NAR);
    expect_u("p32_from_str(1e999999999)", 0, 0,
             p32_from_str("1e999999999", NULL).v, MAXPOS);
    expect_u("p32_from_str(-1e-999999999)", 0, 0,
             p32_from_str("-1e-999999999", NULL).v, 0xFFFFFFFF);
    expect_u("p32_from_str(0.000)", 0, 0, p32_from_str("0.000", NULL).v, 0);
    expect_u("p32_from_str(1)", 0, 0, p32_from_str("1", NULL).v, 0x40000000);
  }
}

/* ---------- 5.11 quire ---------- */

/* Reference quire: 544-bit 2's complement (17 limbs), value int * 2^-240,
   plus a NaR flag.  */
#define RQ_LIMBS 17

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

static rq_t rq_nar(void)
{
  rq_t r = rq_zero();
  r.nar = 1;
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

/* NaR unless the value fits in 512-bit 2's complement and is not -2^511
   (the NaR pattern).  */
static void rq_check(rq_t *a)
{
  rq_t m;
  int neg = rq_negative(a);
  if (a->nar)
    return;
  m = neg ? rq_neg(*a) : *a;
  /* |a| must be below 2^511 (or a NaR pattern).  */
  for (int i = 16; i < RQ_LIMBS; i++)
    if (m.w[i])
      a->nar = 1;
  if (m.w[15] >> 31)
    a->nar = 1;
}

static rq_t rq_add(rq_t a, rq_t b)
{
  uint64_t c = 0;
  if (a.nar || b.nar)
    return rq_nar();
  for (int i = 0; i < RQ_LIMBS; i++) {
    c += (uint64_t)a.w[i] + b.w[i];
    a.w[i] = (uint32_t)c;
    c >>= 32;
  }
  rq_check(&a);
  return a;
}

static rq_t rq_from_tb(int neg, const tb *m, int shift)
{
  rq_t r = rq_zero();
  tb t = *m;
  tb_shl(&t, shift);
  for (int i = 0; i < t.n && i < RQ_LIMBS; i++)
    r.w[i] = t.w[i];
  return neg ? rq_neg(r) : r;
}

static rq_t rq_posit(uint32_t p)
{
  int s, E;
  uint64_t F;
  int k = ref_decode(p, 32, &s, &F, &E);
  tb t;
  if (k < 0)
    return rq_nar();
  if (k == 0)
    return rq_zero();
  tb_set(&t, F);
  return rq_from_tb(s, &t, E + 240);
}

static rq_t rq_product(uint32_t a, uint32_t b)
{
  int sa, sb, ea, eb, ka, kb;
  uint64_t fa, fb;
  tb t;
  ka = ref_decode(a, 32, &sa, &fa, &ea);
  kb = ref_decode(b, 32, &sb, &fb, &eb);
  if (ka < 0 || kb < 0)
    return rq_nar();
  if (ka == 0 || kb == 0)
    return rq_zero();
  tb_set(&t, fa * fb);
  return rq_from_tb(sa ^ sb, &t, ea + eb + 240);
}

static uint32_t rq_round(rq_t a)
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
  return ref_round(neg, &t, -240, 0);
}

static int rq_matches(const rq_t *r, quire32_t q)
{
  int qnar = q.v[7] == UINT64_C(0x8000000000000000);
  for (int i = 0; i < 7; i++)
    qnar = qnar && q.v[i] == 0;
  if (r->nar || qnar)
    return r->nar && qnar;
  for (int i = 0; i < 8; i++) {
    uint64_t want = (uint64_t)r->w[2 * i] | ((uint64_t)r->w[2 * i + 1] << 32);
    if (q.v[i] != want)
      return 0;
  }
  return 1;
}

static void expect_quire(const char *what, quire32_t got, rq_t want)
{
  checks++;
  if (!rq_matches(&want, got)) {
    failures++;
    printf("  FAIL %s: quire differs\n", what);
  }
  expect_u(what, 0, 0, p32_qtop(got).v, rq_round(want));
}

static void test_quire(long n)
{
  section("Section 5.11 quire");
  /* Known values.  */
  {
    quire32_t q = QUIRE32_ZERO;
    q = p32_qadd(q, POSIT32_ONE);
    expect_u("qtop(1)", 0, 0, p32_qtop(q).v, 0x40000000);
    expect_u("quire 1.0 at bit 240", 0, 0, q.v[3], UINT64_C(1) << 48);
    q = p32_qmuladd(QUIRE32_ZERO, POSIT32_MAXPOS, POSIT32_MAXPOS);
    q = p32_qmuladd(q, POSIT32_MINPOS, POSIT32_MINPOS);
    q = p32_qmulsub(q, POSIT32_MAXPOS, POSIT32_MAXPOS);
    expect_u("maxPos^2 + minPos^2 - maxPos^2", 0, 0, p32_qtop(q).v, 1);
    expect_u("quire lsb", 0, 0, q.v[0], 1);
    expect_u("qtop(NaR)", 0, 0, p32_qtop(QUIRE32_NAR).v, NAR);
    expect_u("ptoq(NaR)", 0, 0,
             p32_qtop(p32_qadd(p32_ptoq(POSIT32_NAR), POSIT32_ONE)).v, NAR);
    /* Overflow: keep adding maxPos^2 until the carry guard bits run out:
       2^31 - 1 products fit, so start near the top.  */
    q = QUIRE32_ZERO;
    q.v[7] = UINT64_C(0x7FFFFFFF00000000); /* 2^31 - 1 times 2^480 ... */
    q = p32_qmuladd(q, POSIT32_MAXPOS, POSIT32_MAXPOS);
    expect_u("quire overflow", 0, 0, p32_qtop(q).v, NAR);
  }
  /* ptoq / qtop round trip and qneg, qabs.  */
  for (long i = 0; i < n / 4; i++) {
    uint32_t a = random_posit();
    quire32_t q = p32_ptoq(PB(a));
    rq_t r = rq_posit(a);
    expect_quire("p32_ptoq", q, r);
    expect_quire("p32_qneg", p32_qneg(q), rq_neg(r));
    expect_quire("p32_qabs", p32_qabs(q), rq_negative(&r) ? rq_neg(r) : r);
  }
  /* Single operations against add, sub and mul.  */
  for (long i = 0; i < n / 4; i++) {
    uint32_t a = random_posit(), b = random_posit();
    quire32_t qa = p32_ptoq(PB(a));
    expect_u("qadd vs add", a, b, p32_qtop(p32_qadd(qa, PB(b))).v,
             p32_add(PB(a), PB(b)).v);
    expect_u("qsub vs sub", a, b, p32_qtop(p32_qsub(qa, PB(b))).v,
             p32_sub(PB(a), PB(b)).v);
    expect_u("qmuladd vs mul", a, b,
             p32_qtop(p32_qmuladd(QUIRE32_ZERO, PB(a), PB(b))).v,
             p32_mul(PB(a), PB(b)).v);
  }
  /* Random sequences on two accumulators.  */
  for (long s = 0; s < n / 50; s++) {
    quire32_t q[2] = { QUIRE32_ZERO, QUIRE32_ZERO };
    rq_t r[2] = { rq_zero(), rq_zero() };
    int big = (rnd() & 3) == 0;
    for (int step = 0; step < 40; step++) {
      int k = (int)(rnd() % 2), op = (int)(rnd() % 10);
      uint32_t a = random_posit(), b = random_posit();
      if (big && (rnd() & 1)) {
        a = 0x7FFFFFFF - (uint32_t)(rnd() % 8);
        b = 0x7FFFFFFF - (uint32_t)(rnd() % 8);
      }
      switch (op) {
      case 0: q[k] = p32_qadd(q[k], PB(a)); r[k] = rq_add(r[k], rq_posit(a)); break;
      case 1: q[k] = p32_qsub(q[k], PB(a)); r[k] = rq_add(r[k], rq_neg(rq_posit(a))); break;
      case 2: q[k] = p32_qmuladd(q[k], PB(a), PB(b)); r[k] = rq_add(r[k], rq_product(a, b)); break;
      case 3: q[k] = p32_qmulsub(q[k], PB(a), PB(b)); r[k] = rq_add(r[k], rq_neg(rq_product(a, b))); break;
      case 4: q[k] = p32_qaddq(q[k], q[!k]); r[k] = rq_add(r[k], r[!k]); break;
      case 5: q[k] = p32_qsubq(q[k], q[!k]); r[k] = rq_add(r[k], rq_neg(r[!k])); break;
      case 6: q[k] = p32_qneg(q[k]); r[k] = rq_neg(r[k]); break;
      case 7: q[k] = p32_qabs(q[k]); if (rq_negative(&r[k])) r[k] = rq_neg(r[k]); break;
      case 8: q[k] = p32_qaddq(q[k], q[k]); r[k] = rq_add(r[k], r[k]); break;
      default: q[k] = p32_ptoq(PB(a)); r[k] = rq_posit(a); break;
      }
      /* A quire holding exactly -2^511 is NaR by its bit pattern.  */
      if (!r[k].nar && rq_negative(&r[k])) {
        rq_t m = rq_neg(r[k]);
        int is_min = (m.w[15] == 0x80000000u);
        for (int i = 0; i < 15; i++)
          is_min = is_min && m.w[i] == 0;
        if (is_min)
          r[k].nar = 1;
      }
      expect_quire("quire sequence", q[k], r[k]);
    }
  }
}

/* ---------- sqrt, rsqrt and hypot by exact checking ---------- */

/* sign(x - m^2) and friends via exact comparisons.  For a positive
   result r of f, check that the exact value lies between the midpoints
   on either side of r (ties to even).  cmpm(ctx, u, mid) returns
   sign(exact - value) with value the posit u or its upper midpoint.  */

typedef struct {
  int kind; /* 0 sqrt, 1 rsqrt, 2 hypot */
  uint64_t fa, fb;
  int ea, eb;
} sq_ctx;

/* sign(f(x) - F 2^E).  */
static int cmp_sq(const void *ctx, uint64_t F, int E)
{
  const sq_ctx *c = ctx;
  tb l, r, t;
  int el, er;
  switch (c->kind) {
  case 0: /* sqrt(a) vs v: a vs v^2 */
    tb_set(&l, c->fa);
    el = c->ea;
    tb_set(&r, F);
    tb_mul64(&r, F);
    er = 2 * E;
    break;
  case 1: /* 1/sqrt(a) vs v: 1 vs v^2 a */
    tb_set(&l, 1);
    el = 0;
    tb_set(&r, F);
    tb_mul64(&r, F);
    tb_mul64(&r, c->fa);
    er = 2 * E + c->ea;
    break;
  default: { /* hypot vs v: a^2 + b^2 vs v^2 */
    int lo = c->ea < c->eb ? c->ea : c->eb;
    tb_set(&l, c->fa);
    tb_mul64(&l, c->fa);
    tb_shl(&l, 2 * (c->ea - lo));
    tb_set(&t, c->fb);
    tb_mul64(&t, c->fb);
    tb_shl(&t, 2 * (c->eb - lo));
    tb_add(&l, &t);
    el = 2 * lo;
    tb_set(&r, F);
    tb_mul64(&r, F);
    er = 2 * E;
  }
  }
  return dy_cmp(&l, el, &r, er);
}

static void test_sqrt_hypot(long n)
{
  section("sqrt, rsqrt and hypot (exact check)");
  for (long i = 0; i < n / 4; i++) {
    uint32_t a = random_posit() & 0x7FFFFFFF, b = random_posit();
    sq_ctx c;
    int s;
    if (a == 0)
      continue;
    ref_decode(a, 32, &s, &c.fa, &c.ea);
    c.kind = 0;
    expect_u("p32_sqrt", a, 0, p32_sqrt(PB(a)).v,
             ref_round_cmp(sqrt(ref_double(a, 32)), cmp_sq, &c));
    c.kind = 1;
    expect_u("p32_rsqrt", a, 0, p32_rsqrt(PB(a)).v,
             ref_round_cmp(1 / sqrt(ref_double(a, 32)), cmp_sq, &c));
    if (b == 0 || b == NAR)
      continue;
    if (rnd() & 1) /* similar scales are the interesting case */
      b = (a + (uint32_t)(rnd() % 0x10000000)) & 0x7FFFFFFF;
    if (b == 0)
      continue;
    {
      int sb;
      uint32_t ub = (b >> 31) ? neg32(b) : b;
      double h = hypot(ref_double(a, 32), ref_double(ub, 32));
      ref_decode(ub, 32, &sb, &c.fb, &c.eb);
      c.kind = 2;
      expect_u("p32_hypot", a, b, p32_hypot(PB(a), PB(b)).v,
               ref_round_cmp(h, cmp_sq, &c));
    }
  }
}

static void test_fmm(long n)
{
  section("fmm against the exact reference");
  for (long i = 0; i < n / 4; i++) {
    uint32_t a = random_posit(), b = random_posit(), c = random_posit();
    expect_u("p32_fmm", a, b, p32_fmm(PB(a), PB(b), PB(c)).v,
             ref_fmm(a, b, c));
  }
}

/* ---------- 5.5-5.8 against MPFR hashes ---------- */

#include "elementary32_inputs.inc"

static const struct {
  const char *name;
  uint64_t hash;
} elem_expected[] = {
#include "elementary32_expected.inc"
};

static const struct {
  const char *name;
  posit32_t (*fn)(posit32_t);
  const uint32_t *hard;
  size_t nhard;
} elem_fns[] = {
#define F(n) { #n, p32_##n, elem32_hard_##n, sizeof elem32_hard_##n / 4 }
  F(sqrt), F(rsqrt), F(exp), F(expm1), F(exp2), F(exp2m1), F(exp10),
  F(exp10m1), F(log), F(logp1), F(log2), F(log2p1), F(log10), F(log10p1),
  F(sin), F(sinpi), F(cos), F(cospi), F(tan), F(tanpi), F(asin), F(asinpi),
  F(acos), F(acospi), F(atan), F(atanpi), F(sinh), F(cosh), F(tanh),
  F(asinh), F(acosh), F(atanh),
#undef F
};
enum { N_ELEM = sizeof elem_fns / sizeof elem_fns[0] };

typedef struct {
  uint64_t hash;
  FILE *dump;
} sink_t;

static void sink(sink_t *k, uint32_t r)
{
  if (k->dump) {
    for (int i = 0; i < 4; i++)
      putc((r >> (8 * i)) & 0xFF, k->dump);
    return;
  }
  for (int i = 0; i < 4; i++)
    k->hash = (k->hash ^ ((r >> (8 * i)) & 0xFF)) * UINT64_C(0x100000001B3);
}

#define N_RANDOM_ONE (1L << 15)
#define N_RANDOM_PAIRS (1L << 16)
#define N_RANDOM_TRIPLES (1L << 17)
#define N_RANDOM_INT (1L << 16)

static uint32_t moderate(uint64_t r)
{
  uint32_t p = 0x20000000 + (uint32_t)((r & 0xFFFFFFFF) % 0x40000000);
  return (r >> 40) & 1 ? neg32(p) : p;
}

static void run_one(int i, sink_t *k)
{
  posit32_t (*fn)(posit32_t) = elem_fns[i].fn;
  uint64_t st = UINT64_C(0x0BADC0FFEE0DDF00);
  for (size_t j = 0; j < sizeof elem32_one / 4; j++)
    sink(k, fn(PB(elem32_one[j])).v);
  if (!(elem_fns[i].nhard == 1 && elem_fns[i].hard[0] == 0))
    for (size_t j = 0; j < elem_fns[i].nhard; j++)
      sink(k, fn(PB(elem_fns[i].hard[j])).v);
  for (long j = 0; j < N_RANDOM_ONE; j++)
    sink(k, fn(PB(sm_next(&st))).v);
  for (long j = 0; j < N_RANDOM_ONE; j++)
    sink(k, fn(PB(moderate(sm_next(&st)))).v);
}

static void run_pairs(posit32_t (*fn)(posit32_t, posit32_t), sink_t *k)
{
  uint64_t st = UINT64_C(0x0123456789ABCDEF);
  for (size_t j = 0; j < sizeof elem32_pairs / sizeof elem32_pairs[0]; j++)
    sink(k, fn(PB(elem32_pairs[j][0]), PB(elem32_pairs[j][1])).v);
  for (long j = 0; j < N_RANDOM_PAIRS; j++) {
    uint64_t r = sm_next(&st);
    sink(k, fn(PB(r), PB(r >> 32)).v);
  }
  for (long j = 0; j < N_RANDOM_PAIRS; j++) {
    uint64_t r1 = sm_next(&st), r2 = sm_next(&st);
    sink(k, fn(PB(r1), PB(moderate(r2))).v);
  }
}

static void run_triples(sink_t *k)
{
  static const uint32_t t[] = {
    0, 1, 2, 0x7FFFFFFE, 0x7FFFFFFF, 0x80000000, 0xFFFFFFFF, 0x80000001,
    0x40000000, 0xC0000000, 0x40000001, 0x3FFFFFFF, 0x20000000, 0x60000000,
    0x55555555, 0x2AAAAAAA, 0x12345678, 0x70000000,
  };
  enum { NT = sizeof t / sizeof t[0] };
  uint64_t st = UINT64_C(0xFEDCBA9876543210);
  for (int a = 0; a < NT; a++)
    for (int b = 0; b < NT; b++)
      for (int c = 0; c < NT; c++)
        sink(k, p32_fmm(PB(t[a]), PB(t[b]), PB(t[c])).v);
  for (long j = 0; j < N_RANDOM_TRIPLES; j++) {
    uint64_t r1 = sm_next(&st), r2 = sm_next(&st);
    sink(k, p32_fmm(PB(r1), PB(r1 >> 32), PB(r2)).v);
  }
}

static void run_ints(posit32_t (*fn)(posit32_t, long long), sink_t *k)
{
  uint64_t st = UINT64_C(0x5DEECE66D);
  for (size_t j = 0; j < sizeof elem32_ints / sizeof elem32_ints[0]; j++)
    sink(k, fn(PB(elem32_ints[j].x), elem32_ints[j].n).v);
  for (long j = 0; j < N_RANDOM_INT; j++) {
    uint64_t r1 = sm_next(&st), r2 = sm_next(&st);
    long long n = (long long)(r2 >> (1 + ((r1 >> 32) & 0xFFFF) % 63));
    if ((r1 >> 50) & 1)
      n = -n;
    sink(k, fn(PB(r1), n).v);
  }
}

static const char *more_names[] = { "hypot", "pow", "atan2", "atan2pi",
                                    "fmm", "compoundn", "rootn" };
enum { N_ALL = N_ELEM + 7 };

static const char *fn_name(int i)
{
  return i < N_ELEM ? elem_fns[i].name : more_names[i - N_ELEM];
}

static void run_fn(int i, sink_t *k)
{
  if (i < N_ELEM) {
    run_one(i, k);
    return;
  }
  switch (i - N_ELEM) {
  case 0: run_pairs(p32_hypot, k); break;
  case 1: run_pairs(p32_pow, k); break;
  case 2: run_pairs(p32_atan2, k); break;
  case 3: run_pairs(p32_atan2pi, k); break;
  case 4: run_triples(k); break;
  case 5: run_ints(p32_compoundn, k); break;
  default: run_ints(p32_rootn, k); break;
  }
}

static void check_elementary_hashes(const char *mode)
{
  for (int i = 0; i < N_ALL; i++) {
    sink_t k = { UINT64_C(0xCBF29CE484222325), NULL };
    run_fn(i, &k);
    checks++;
    if (strcmp(fn_name(i), elem_expected[i].name) != 0
        || k.hash != elem_expected[i].hash) {
      failures++;
      printf("  FAIL p32_%s%s: results differ from the MPFR reference "
             "(run: make check-elementary32)\n", fn_name(i), mode);
    }
  }
}

static void test_elementary(int all_modes)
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
  section("Sections 5.5-5.8 (against MPFR hashes)");
  checks++;
  if (N_ALL != sizeof elem_expected / sizeof elem_expected[0]) {
    failures++;
    printf("  FAIL elementary32_expected.inc has %zu entries, expected %d\n",
           sizeof elem_expected / sizeof elem_expected[0], (int)N_ALL);
    return;
  }
  check_elementary_hashes("");
  if (!all_modes)
    return;
  section("Sections 5.5-5.8 in other rounding modes");
  for (int m = 0; modes[m].name; m++) {
    if (fesetround(modes[m].mode) != 0)
      continue;
    check_elementary_hashes(modes[m].name);
    fesetround(FE_TONEAREST);
  }
}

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

/* Known values: exact cases, poles, domain edges, ties.  */
static void expect_fn1(const char *name, posit32_t (*fn)(posit32_t),
                       double x, uint32_t want)
{
  uint32_t a = p32_from_double(x).v;
  expect_u(name, a, 0, fn(PB(a)).v, want);
}

static uint32_t P(double x)
{
  return p32_from_double(x).v;
}

static void test_elementary_known(void)
{
  section("Sections 5.5-5.8 known values");
  expect_fn1("p32_sqrt", p32_sqrt, -1, NAR);
  expect_fn1("p32_sqrt", p32_sqrt, 4, P(2));
  expect_fn1("p32_rsqrt", p32_rsqrt, 0, NAR);
  expect_fn1("p32_rsqrt", p32_rsqrt, 0.25, P(2));
  expect_fn1("p32_exp", p32_exp, 0, P(1));
  expect_fn1("p32_exp", p32_exp, 1000, MAXPOS);
  expect_fn1("p32_exp", p32_exp, -1000, 1);
  expect_fn1("p32_exp2", p32_exp2, -118, 2);        /* tie: to 2^-116 */
  expect_fn1("p32_exp2", p32_exp2, -119, 1);
  expect_fn1("p32_exp2", p32_exp2, 118, 0x7FFFFFFE);  /* tie: to 2^116 */
  expect_fn1("p32_exp2", p32_exp2, 10, P(1024));
  expect_fn1("p32_exp2m1", p32_exp2m1, 24, P(16777216.0)); /* tie: up */
  expect_fn1("p32_exp2m1", p32_exp2m1, -29, neg32(P(1)));
  expect_fn1("p32_exp10m1", p32_exp10m1, 7, P(10000000.0)); /* tie */
  expect_fn1("p32_exp10", p32_exp10, 3, P(1000));
  expect_fn1("p32_expm1", p32_expm1, -1000, neg32(P(1)));
  expect_fn1("p32_log", p32_log, 0, NAR);
  expect_fn1("p32_log", p32_log, -1, NAR);
  expect_fn1("p32_log", p32_log, 1, 0);
  expect_fn1("p32_log2", p32_log2, 0x1p100, P(100));
  expect_fn1("p32_log10", p32_log10, 1e9, P(9));
  expect_fn1("p32_logp1", p32_logp1, -1, NAR);
  expect_fn1("p32_log2p1", p32_log2p1, 7, P(3));
  expect_fn1("p32_sinpi", p32_sinpi, 1e30, 0);
  expect_fn1("p32_sinpi", p32_sinpi, 0.5, P(1));
  expect_fn1("p32_sinpi", p32_sinpi, -1.5, P(1));
  expect_fn1("p32_cospi", p32_cospi, 0.5, 0);
  expect_fn1("p32_cospi", p32_cospi, 1, neg32(P(1)));
  expect_fn1("p32_tanpi", p32_tanpi, 0.5, NAR);
  expect_fn1("p32_tanpi", p32_tanpi, 0.25, P(1));
  expect_fn1("p32_tanpi", p32_tanpi, -0.75, P(1));
  expect_fn1("p32_asin", p32_asin, 1.5, NAR);
  expect_fn1("p32_asinpi", p32_asinpi, 1, P(0.5));
  expect_fn1("p32_acospi", p32_acospi, -1, P(1));
  expect_fn1("p32_acospi", p32_acospi, 0, P(0.5));
  expect_fn1("p32_acos", p32_acos, 1, 0);
  expect_fn1("p32_atanpi", p32_atanpi, 1, P(0.25));
  expect_fn1("p32_acosh", p32_acosh, 0.5, NAR);
  expect_fn1("p32_acosh", p32_acosh, 1, 0);
  expect_fn1("p32_atanh", p32_atanh, 1, NAR);
  expect_fn1("p32_tanh", p32_tanh, 100, P(1));
  expect_fn1("p32_sinh", p32_sinh, -100, neg32(MAXPOS));
  expect_fn1("p32_cosh", p32_cosh, 0, P(1));
  /* 5.6-5.8 special cases.  */
  expect_u("p32_pow(0, 0)", 0, 0, p32_pow(PB(0), PB(0)).v, NAR);
  expect_u("p32_pow(0, -1)", 0, 0, p32_pow(PB(0), PB(P(-1))).v, NAR);
  expect_u("p32_pow(-8, 1/3)", 0, 0, p32_pow(PB(P(-8)), PB(P(1.0 / 3))).v,
           NAR);
  expect_u("p32_pow(-2, 3)", 0, 0, p32_pow(PB(P(-2)), PB(P(3))).v, P(-8));
  expect_u("p32_pow(NaR, 0)", 0, 0, p32_pow(POSIT32_NAR, PB(0)).v, NAR);
  expect_u("p32_pow(4, 0.5)", 0, 0, p32_pow(PB(P(4)), PB(P(0.5))).v, P(2));
  expect_u("p32_pow(10, 7)", 0, 0, p32_pow(PB(P(10)), PB(P(7))).v,
           P(10000000.0));
  expect_u("p32_atan2(0, 0)", 0, 0, p32_atan2(PB(0), PB(0)).v, NAR);
  expect_u("p32_atan2pi(-1, 0)", 0, 0, p32_atan2pi(PB(P(-1)), PB(0)).v, P(1));
  expect_u("p32_atan2pi(0, -1)", 0, 0, p32_atan2pi(PB(0), PB(P(-1))).v,
           P(-0.5));
  expect_u("p32_atan2pi(1, 1)", 0, 0, p32_atan2pi(PB(P(1)), PB(P(1))).v,
           P(0.25));
  expect_u("p32_atan2(1, minPos)", 0, 0, p32_atan2(PB(P(1)), PB(1)).v, 1);
  expect_u("p32_hypot(3, 4)", 0, 0, p32_hypot(PB(P(3)), PB(P(-4))).v, P(5));
  expect_u("p32_hypot(maxPos, maxPos)", 0, 0,
           p32_hypot(POSIT32_MAXPOS, POSIT32_MAXPOS).v, MAXPOS);
  expect_u("p32_fmm(maxPos, maxPos, minPos)", 0, 0,
           p32_fmm(POSIT32_MAXPOS, POSIT32_MAXPOS, POSIT32_MINPOS).v, MAXPOS);
  expect_u("p32_compoundn(-1, -1)", 0, 0,
           p32_compoundn(PB(P(-1)), -1).v, NAR);
  expect_u("p32_compoundn(-1, 0)", 0, 0, p32_compoundn(PB(P(-1)), 0).v, P(1));
  expect_u("p32_compoundn(-3, 3)", 0, 0, p32_compoundn(PB(P(-3)), 3).v,
           P(-8));
  expect_u("p32_compoundn(1, LLONG_MIN)", 0, 0,
           p32_compoundn(PB(P(1)), LLONG_MIN).v, 1);
  expect_u("p32_rootn(-8, 3)", 0, 0, p32_rootn(PB(P(-8)), 3).v, P(-2));
  expect_u("p32_rootn(-8, 2)", 0, 0, p32_rootn(PB(P(-8)), 2).v, NAR);
  expect_u("p32_rootn(0, -1)", 0, 0, p32_rootn(PB(0), -1).v, NAR);
  expect_u("p32_rootn(x, 0)", 0, 0, p32_rootn(PB(P(2)), 0).v, NAR);
}

int main(int argc, char **argv)
{
  long nrandom = 1000000;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--dump") == 0 && i + 1 < argc)
      return dump_fn(argv[i + 1]);
    nrandom = strtol(argv[i], NULL, 10);
  }

  test_reference();
  test_known_values();
  test_special_pairs();
  test_random(nrandom);
  test_identities(nrandom / 4);
  test_basic(nrandom / 4);
  test_precision(nrandom / 4);
  test_ieee(nrandom / 4);
  test_int_conversions(nrandom);
  test_strings(nrandom / 4);
  test_quire(nrandom / 4);
  test_sqrt_hypot(nrandom);
  test_fmm(nrandom);
  test_elementary_known();
  test_elementary(1);

  if (failures) {
    printf("FAILED: %ld of %ld checks\n", failures, checks);
    return EXIT_FAILURE;
  }
  printf("PASSED: %ld checks\n", checks);
  return EXIT_SUCCESS;
}
