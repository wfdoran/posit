#ifndef POSIT_H
#define POSIT_H

/* A C11 implementation of posit arithmetic (2022 standard).  */

#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>

typedef struct {
  uint16_t v;
} posit16_t;

/* The quire16 format (Section 3.4): a 256-bit 2's complement integer
   times 2^-112.  Limbs are least significant first: v[0] holds bits 0-63,
   and the sign bit is bit 63 of v[3].  1.0 is bit 112 (bit 48 of v[1]).
   NaR is the sign bit alone.  */
typedef struct {
  uint64_t v[4];
} quire16_t;

#define POSIT16_NAR_BITS    (UINT16_C(0x8000))
#define POSIT16_ZERO_BITS   (UINT16_C(0x0000))
#define POSIT16_ONE_BITS    (UINT16_C(0x4000))
#define POSIT16_MAXPOS_BITS (UINT16_C(0x7FFF))
#define POSIT16_MINPOS_BITS (UINT16_C(0x0001))

#define POSIT16_NAR    ((posit16_t) {.v = POSIT16_NAR_BITS})
#define POSIT16_ZERO   ((posit16_t) {.v = POSIT16_ZERO_BITS})
#define POSIT16_ONE    ((posit16_t) {.v = POSIT16_ONE_BITS})
#define POSIT16_MAXPOS ((posit16_t) {.v = POSIT16_MAXPOS_BITS})
#define POSIT16_MINPOS ((posit16_t) {.v = POSIT16_MINPOS_BITS})

/* No integer type holds 256 bits, so instead of *_BITS constants the quire
   constants come as brace initializers, for static initialization...  */
#define QUIRE16_ZERO_INIT {.v = {0, 0, 0, 0}}
#define QUIRE16_NAR_INIT  {.v = {0, 0, 0, UINT64_C(0x8000000000000000)}}

/* ...and as quire16_t compound literals, for passing to functions.  */
#define QUIRE16_ZERO ((quire16_t) QUIRE16_ZERO_INIT)
#define QUIRE16_NAR  ((quire16_t) QUIRE16_NAR_INIT)

/* 5.2 Basic functions of one posit value argument. */

posit16_t p16_neg(posit16_t x);

posit16_t p16_abs(posit16_t x);

posit16_t p16_sign(posit16_t x);

posit16_t p16_nearest(posit16_t x);

posit16_t p16_ceil(posit16_t x);

posit16_t p16_floor(posit16_t x);

posit16_t p16_next(posit16_t x);

posit16_t p16_prior(posit16_t x);

/* 5.3 Comparison functions of two posit value arguments. */

bool p16_cmpeq(posit16_t a, posit16_t b);

bool p16_cmpneq(posit16_t a, posit16_t b);

bool p16_cmpgt(posit16_t a, posit16_t b);

bool p16_cmpge(posit16_t a, posit16_t b);

bool p16_cmplt(posit16_t a, posit16_t b);

bool p16_cmple(posit16_t a, posit16_t b);


/* 5.4 Arithmetic functions of two posit value arguments. */

posit16_t p16_add(posit16_t a, posit16_t b);

posit16_t p16_sub(posit16_t a, posit16_t b);

posit16_t p16_mul(posit16_t a, posit16_t b);

posit16_t p16_div(posit16_t a, posit16_t b);

/* 5.5 Elementary functions of one posit value argument. */

posit16_t p16_sqrt(posit16_t x);
posit16_t p16_rsqrt(posit16_t x);
posit16_t p16_exp(posit16_t x);
posit16_t p16_expm1(posit16_t x);
posit16_t p16_exp2(posit16_t x);
posit16_t p16_exp2m1(posit16_t x);
posit16_t p16_exp10(posit16_t x);
posit16_t p16_exp10m1(posit16_t x);
posit16_t p16_log(posit16_t x);
posit16_t p16_logp1(posit16_t x);
posit16_t p16_log2(posit16_t x);
posit16_t p16_log2p1(posit16_t x);
posit16_t p16_log10(posit16_t x);
posit16_t p16_log10p1(posit16_t x);
posit16_t p16_sin(posit16_t x);
posit16_t p16_sinpi(posit16_t x);
posit16_t p16_cos(posit16_t x);
posit16_t p16_cospi(posit16_t x);
posit16_t p16_tan(posit16_t x);
posit16_t p16_tanpi(posit16_t x);
posit16_t p16_asin(posit16_t x);
posit16_t p16_asinpi(posit16_t x);
posit16_t p16_acos(posit16_t x);
posit16_t p16_acospi(posit16_t x);
posit16_t p16_atan(posit16_t x);
posit16_t p16_atanpi(posit16_t x);
posit16_t p16_sinh(posit16_t x);
posit16_t p16_cosh(posit16_t x);
posit16_t p16_tanh(posit16_t x);
posit16_t p16_asinh(posit16_t x);
posit16_t p16_acosh(posit16_t x);
posit16_t p16_atanh(posit16_t x);

/* 5.6 Elementary functions of two posit value arguments */
/* p16_atan2(x, y) and p16_atan2pi(x, y) use the standard's argument order:
   the angle of the point (x, y), which is C's atan2(y, x).  */
posit16_t p16_hypot(posit16_t a, posit16_t b);
posit16_t p16_pow(posit16_t a, posit16_t b);
posit16_t p16_atan2(posit16_t a, posit16_t b);
posit16_t p16_atan2pi(posit16_t a, posit16_t b);

/* 5.7 Functions of three posit value arguments */
posit16_t p16_fmm(posit16_t a, posit16_t b, posit16_t c);


/* 5.8 Functions of one posit value argument and one integer argument */
posit16_t p16_compoundn(posit16_t x, long long n);
posit16_t p16_rootn(posit16_t x, long long n);

/* 5.11 Functions involving quire value arguments */

quire16_t p16_ptoq(posit16_t a);
quire16_t p16_qneg(quire16_t q);
quire16_t p16_qabs(quire16_t q);
quire16_t p16_qadd(quire16_t q, posit16_t a);
quire16_t p16_qsub(quire16_t q, posit16_t a);
quire16_t p16_qaddq(quire16_t q, quire16_t t);
quire16_t p16_qsubq(quire16_t q, quire16_t t);
quire16_t p16_qmuladd(quire16_t q, posit16_t a, posit16_t b);
quire16_t p16_qmulsub(quire16_t q, posit16_t a, posit16_t b);
posit16_t p16_qtop(quire16_t q);

/* 6.3 Conversion to/from string.

   p16_to_str follows the conventions of snprintf with the format
     string replaced with a posit16_t.

     - write a terminating NUL if size > 0, truncating if needed;
     
     - return the length the full string needs, not counting the NUL;
     
     - allow s == NULL with size == 0 to ask for the length.

     A buffer of POSIT16_STR_MAX bytes always holds the full string
     (at most 10 characters plus the NUL).

     The output is the shortest decimal string that converts back to the
     same posit; among those, the one nearest the posit's value.  It uses
     fixed notation from 1e-4 to below 1e6 and %g-style exponent notation
     otherwise ("7e+16").  NaR prints as "NaR" and zero as "0".

   p16_from_str.  The input s is a NUL-terminated string.

     - limited accepted syntax: regular expression for accepted notation

       ^[ \t\n\v\f\r]*([+-]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?|NaR)[ \t\n\v\f\r]*$

       Any string that does not match this results in a NaR return
       value and valid set to false.  Otherwise valid is set to true,
       including for "NaR".  valid may be NULL if you do not want this
       information.

       Notes: hex float not accepted; "inf" and "nan" not accepted.

     - The value is rounded per Section 4.1, correctly for any number of
       digits.  Overflows and underflows are rounded to +-maxPos and
       +-minPos; they are valid input, not NaR.
 */

#define POSIT16_STR_MAX 11

int p16_to_str(char *s, size_t size, posit16_t a);
posit16_t p16_from_str(const char *s, bool *valid);

/* 6.4 Conversion to/from integer formats.

   p16_to_*: the posit is rounded to the nearest integer, ties to even (as
   p16_nearest).  If that is out of the type's range, or the posit is NaR,
   the result is the value whose representation has the MSB set and all
   other bits 0: INT8_MIN ... INT64_MIN, and 0x80, 0x8000, 0x80000000 and
   0x8000000000000000 for the unsigned types (so a negative posit gives
   0x80... for an unsigned type, unless it rounds to 0).

   p16_from_*: that same value (MSB set, all other bits 0) converts to NaR,
   for the unsigned types too: p16_from_u8(128) is NaR.  Every other
   integer is rounded per Section 4.1, saturating at maxPos.  */
int8_t p16_to_i8(posit16_t a);
int16_t p16_to_i16(posit16_t a);
int32_t p16_to_i32(posit16_t a);
int64_t p16_to_i64(posit16_t a);
uint8_t p16_to_u8(posit16_t a);
uint16_t p16_to_u16(posit16_t a);
uint32_t p16_to_u32(posit16_t a);
uint64_t p16_to_u64(posit16_t a);

posit16_t p16_from_i8(int8_t x);
posit16_t p16_from_i16(int16_t x);
posit16_t p16_from_i32(int32_t x);
posit16_t p16_from_i64(int64_t x);
posit16_t p16_from_u8(uint8_t x);
posit16_t p16_from_u16(uint16_t x);
posit16_t p16_from_u32(uint32_t x);
posit16_t p16_from_u64(uint64_t x);

/* Conversions between posit16 and IEEE 754 float/double (Section 6.5).

   float and double must be IEEE 754 binary32 and binary64; posit.c checks
   this at compile time.  The conversions work on bit patterns, so they do
   not depend on the floating-point environment (rounding mode,
   flush-to-zero or denormals-are-zero) and raise no floating-point
   exceptions.

   p16_to_float, p16_to_double: every posit16 value is exactly
   representable as a float and as a double, so these never round.  Zero
   gives +0.0.  NaR gives the positive quiet NaN with an all-zero payload
   (0x7FC00000 and 0x7FF8000000000000).

   p16_from_float, p16_from_double: +0.0 and -0.0 give zero.  Infinities
   and every NaN (quiet or signaling, any sign or payload) give NaR.  Other
   values are rounded per Section 4.1.  Values beyond maxPos saturate to
   +-maxPos and nonzero values below minPos (including all subnormals) to
   +-minPos; they never become NaR or zero.  */
float p16_to_float(posit16_t a);

double p16_to_double(posit16_t a);

posit16_t p16_from_float(float x);

posit16_t p16_from_double(double x);

/* Conversions between posit16 and long double (Section 6.5).

   long double may be any of the formats C compilers use: the x87 80-bit
   extended format (x86 and x86-64), IEEE binary128 (AArch64 Linux), the
   IBM double-double (PowerPC) or the same format as double (MSVC, 32-bit
   ARM).  These functions only rely on C's frexpl and ldexpl, so they
   work with all of them, and they do not depend on the rounding mode.

   p16_to_long_double: exact, since long double is at least as precise as
   double.  Zero gives +0.0L.  NaR gives a positive quiet NaN.

   p16_from_long_double: rounded per Section 4.1 directly from the full
   long double significand (not through double, which would round twice).
   Zeros, infinities, NaNs and out-of-range values are treated as for
   p16_from_double.  */
long double p16_to_long_double(posit16_t a);

posit16_t p16_from_long_double(long double x);

/* ====================================================================== */
/* posit32: n = 32, es = 2.  minPos = 2^-120, maxPos = 2^120.

   Every p16_ function has a p32_ counterpart with the same semantics.
   Differences are noted where they occur.  */

typedef struct {
  uint32_t v;
} posit32_t;

/* The quire32 format (Section 3.4): a 512-bit 2's complement integer
   times 2^-240.  Limbs are least significant first: v[0] holds bits 0-63,
   and the sign bit is bit 63 of v[7].  1.0 is bit 240 (bit 48 of v[3]).
   NaR is the sign bit alone.  */
typedef struct {
  uint64_t v[8];
} quire32_t;

#define POSIT32_NAR_BITS    (UINT32_C(0x80000000))
#define POSIT32_ZERO_BITS   (UINT32_C(0x00000000))
#define POSIT32_ONE_BITS    (UINT32_C(0x40000000))
#define POSIT32_MAXPOS_BITS (UINT32_C(0x7FFFFFFF))
#define POSIT32_MINPOS_BITS (UINT32_C(0x00000001))

#define POSIT32_NAR    ((posit32_t) {.v = POSIT32_NAR_BITS})
#define POSIT32_ZERO   ((posit32_t) {.v = POSIT32_ZERO_BITS})
#define POSIT32_ONE    ((posit32_t) {.v = POSIT32_ONE_BITS})
#define POSIT32_MAXPOS ((posit32_t) {.v = POSIT32_MAXPOS_BITS})
#define POSIT32_MINPOS ((posit32_t) {.v = POSIT32_MINPOS_BITS})

#define QUIRE32_ZERO_INIT {.v = {0, 0, 0, 0, 0, 0, 0, 0}}
#define QUIRE32_NAR_INIT                                                     \
  {.v = {0, 0, 0, 0, 0, 0, 0, UINT64_C(0x8000000000000000)}}

#define QUIRE32_ZERO ((quire32_t) QUIRE32_ZERO_INIT)
#define QUIRE32_NAR  ((quire32_t) QUIRE32_NAR_INIT)

/* 5.2 Basic functions of one posit value argument. */
posit32_t p32_neg(posit32_t x);
posit32_t p32_abs(posit32_t x);
posit32_t p32_sign(posit32_t x);
posit32_t p32_nearest(posit32_t x);
posit32_t p32_ceil(posit32_t x);
posit32_t p32_floor(posit32_t x);
posit32_t p32_next(posit32_t x);
posit32_t p32_prior(posit32_t x);

/* 5.3 Comparison functions of two posit value arguments. */
bool p32_cmpeq(posit32_t a, posit32_t b);
bool p32_cmpneq(posit32_t a, posit32_t b);
bool p32_cmpgt(posit32_t a, posit32_t b);
bool p32_cmpge(posit32_t a, posit32_t b);
bool p32_cmplt(posit32_t a, posit32_t b);
bool p32_cmple(posit32_t a, posit32_t b);

/* 5.4 Arithmetic functions of two posit value arguments. */
posit32_t p32_add(posit32_t a, posit32_t b);
posit32_t p32_sub(posit32_t a, posit32_t b);
posit32_t p32_mul(posit32_t a, posit32_t b);
posit32_t p32_div(posit32_t a, posit32_t b);

/* 5.5 Elementary functions of one posit value argument. */
posit32_t p32_sqrt(posit32_t x);
posit32_t p32_rsqrt(posit32_t x);
posit32_t p32_exp(posit32_t x);
posit32_t p32_expm1(posit32_t x);
posit32_t p32_exp2(posit32_t x);
posit32_t p32_exp2m1(posit32_t x);
posit32_t p32_exp10(posit32_t x);
posit32_t p32_exp10m1(posit32_t x);
posit32_t p32_log(posit32_t x);
posit32_t p32_logp1(posit32_t x);
posit32_t p32_log2(posit32_t x);
posit32_t p32_log2p1(posit32_t x);
posit32_t p32_log10(posit32_t x);
posit32_t p32_log10p1(posit32_t x);
posit32_t p32_sin(posit32_t x);
posit32_t p32_sinpi(posit32_t x);
posit32_t p32_cos(posit32_t x);
posit32_t p32_cospi(posit32_t x);
posit32_t p32_tan(posit32_t x);
posit32_t p32_tanpi(posit32_t x);
posit32_t p32_asin(posit32_t x);
posit32_t p32_asinpi(posit32_t x);
posit32_t p32_acos(posit32_t x);
posit32_t p32_acospi(posit32_t x);
posit32_t p32_atan(posit32_t x);
posit32_t p32_atanpi(posit32_t x);
posit32_t p32_sinh(posit32_t x);
posit32_t p32_cosh(posit32_t x);
posit32_t p32_tanh(posit32_t x);
posit32_t p32_asinh(posit32_t x);
posit32_t p32_acosh(posit32_t x);
posit32_t p32_atanh(posit32_t x);

/* 5.6 Elementary functions of two posit value arguments.  Same argument
   order as the p16_ versions: p32_atan2(x, y) is C's atan2(y, x).  */
posit32_t p32_hypot(posit32_t a, posit32_t b);
posit32_t p32_pow(posit32_t a, posit32_t b);
posit32_t p32_atan2(posit32_t a, posit32_t b);
posit32_t p32_atan2pi(posit32_t a, posit32_t b);

/* 5.7 Functions of three posit value arguments */
posit32_t p32_fmm(posit32_t a, posit32_t b, posit32_t c);

/* 5.8 Functions of one posit value argument and one integer argument */
posit32_t p32_compoundn(posit32_t x, long long n);
posit32_t p32_rootn(posit32_t x, long long n);

/* 5.11 Functions involving quire value arguments */
quire32_t p32_ptoq(posit32_t a);
quire32_t p32_qneg(quire32_t q);
quire32_t p32_qabs(quire32_t q);
quire32_t p32_qadd(quire32_t q, posit32_t a);
quire32_t p32_qsub(quire32_t q, posit32_t a);
quire32_t p32_qaddq(quire32_t q, quire32_t t);
quire32_t p32_qsubq(quire32_t q, quire32_t t);
quire32_t p32_qmuladd(quire32_t q, posit32_t a, posit32_t b);
quire32_t p32_qmulsub(quire32_t q, posit32_t a, posit32_t b);
posit32_t p32_qtop(quire32_t q);

/* 6.1 Conversions between precisions.  p16_to_p32 is exact (it appends
   16 zero bits); p32_to_p16 rounds per Section 4.1.  p32_from_p16 and
   p16_from_p32 are the same conversions, named for the result type to
   match p16_from_double and the like.  */
posit32_t p16_to_p32(posit16_t a);
posit16_t p32_to_p16(posit32_t a);
posit32_t p32_from_p16(posit16_t a);
posit16_t p16_from_p32(posit32_t a);

/* 6.3 Conversion to/from string.  Same conventions and syntax as
   p16_to_str and p16_from_str.  No posit32 needs more than 10 significant
   digits, and a buffer of POSIT32_STR_MAX bytes always holds the full
   string (at most 16 characters plus the NUL: a sign, 10 digits, a point
   and a four-character exponent).  */
#define POSIT32_STR_MAX 17

int p32_to_str(char *s, size_t size, posit32_t a);
posit32_t p32_from_str(const char *s, bool *valid);

/* 6.4 Conversion to/from integer formats.  Same rules as the p16_
   versions.  */
int8_t p32_to_i8(posit32_t a);
int16_t p32_to_i16(posit32_t a);
int32_t p32_to_i32(posit32_t a);
int64_t p32_to_i64(posit32_t a);
uint8_t p32_to_u8(posit32_t a);
uint16_t p32_to_u16(posit32_t a);
uint32_t p32_to_u32(posit32_t a);
uint64_t p32_to_u64(posit32_t a);

posit32_t p32_from_i8(int8_t x);
posit32_t p32_from_i16(int16_t x);
posit32_t p32_from_i32(int32_t x);
posit32_t p32_from_i64(int64_t x);
posit32_t p32_from_u8(uint8_t x);
posit32_t p32_from_u16(uint16_t x);
posit32_t p32_from_u32(uint32_t x);
posit32_t p32_from_u64(uint64_t x);

/* 6.5 Conversions between posit32 and IEEE 754 float/double/long double.

   p32_to_double and p32_to_long_double are exact: a posit32 has at most
   28 significant bits and a scale within +-120.

   p32_to_float is NOT always exact: 28 bits do not fit in a float's 24.
   It rounds per the floating-point rounding mode in use, as Section 6.5
   requires, and may raise the inexact exception.  Every posit32 is within
   the normal float range, so it never overflows or underflows.  Zero gives
   +0.0f and NaR the quiet NaN 0x7FC00000.

   p32_from_float, p32_from_double and p32_from_long_double round per
   Section 4.1, with the same treatment of zeros, infinities, NaNs and
   out-of-range values as the p16_ versions.  */
float p32_to_float(posit32_t a);
double p32_to_double(posit32_t a);
long double p32_to_long_double(posit32_t a);
posit32_t p32_from_float(float x);
posit32_t p32_from_double(double x);
posit32_t p32_from_long_double(long double x);

/* ====================================================================== */
/* posit8: n = 8, es = 2.  minPos = 2^-24, maxPos = 2^24.

   Every p16_ function has a p8_ counterpart with the same semantics.
   Differences are noted where they occur.  */

typedef struct {
  uint8_t v;
} posit8_t;

/* The quire8 format (Section 3.4): a 128-bit 2's complement integer times
   2^-48.  Limbs are least significant first: v[0] holds bits 0-63, and
   the sign bit is bit 63 of v[1].  1.0 is bit 48 of v[0].  NaR is the
   sign bit alone.  */
typedef struct {
  uint64_t v[2];
} quire8_t;

#define POSIT8_NAR_BITS    (UINT8_C(0x80))
#define POSIT8_ZERO_BITS   (UINT8_C(0x00))
#define POSIT8_ONE_BITS    (UINT8_C(0x40))
#define POSIT8_MAXPOS_BITS (UINT8_C(0x7F))
#define POSIT8_MINPOS_BITS (UINT8_C(0x01))

#define POSIT8_NAR    ((posit8_t) {.v = POSIT8_NAR_BITS})
#define POSIT8_ZERO   ((posit8_t) {.v = POSIT8_ZERO_BITS})
#define POSIT8_ONE    ((posit8_t) {.v = POSIT8_ONE_BITS})
#define POSIT8_MAXPOS ((posit8_t) {.v = POSIT8_MAXPOS_BITS})
#define POSIT8_MINPOS ((posit8_t) {.v = POSIT8_MINPOS_BITS})

#define QUIRE8_ZERO_INIT {.v = {0, 0}}
#define QUIRE8_NAR_INIT  {.v = {0, UINT64_C(0x8000000000000000)}}

#define QUIRE8_ZERO ((quire8_t) QUIRE8_ZERO_INIT)
#define QUIRE8_NAR  ((quire8_t) QUIRE8_NAR_INIT)

/* 5.2 Basic functions of one posit value argument. */
posit8_t p8_neg(posit8_t x);
posit8_t p8_abs(posit8_t x);
posit8_t p8_sign(posit8_t x);
posit8_t p8_nearest(posit8_t x);
posit8_t p8_ceil(posit8_t x);
posit8_t p8_floor(posit8_t x);
posit8_t p8_next(posit8_t x);
posit8_t p8_prior(posit8_t x);

/* 5.3 Comparison functions of two posit value arguments. */
bool p8_cmpeq(posit8_t a, posit8_t b);
bool p8_cmpneq(posit8_t a, posit8_t b);
bool p8_cmpgt(posit8_t a, posit8_t b);
bool p8_cmpge(posit8_t a, posit8_t b);
bool p8_cmplt(posit8_t a, posit8_t b);
bool p8_cmple(posit8_t a, posit8_t b);

/* 5.4 Arithmetic functions of two posit value arguments. */
posit8_t p8_add(posit8_t a, posit8_t b);
posit8_t p8_sub(posit8_t a, posit8_t b);
posit8_t p8_mul(posit8_t a, posit8_t b);
posit8_t p8_div(posit8_t a, posit8_t b);

/* 5.5 Elementary functions of one posit value argument. */
posit8_t p8_sqrt(posit8_t x);
posit8_t p8_rsqrt(posit8_t x);
posit8_t p8_exp(posit8_t x);
posit8_t p8_expm1(posit8_t x);
posit8_t p8_exp2(posit8_t x);
posit8_t p8_exp2m1(posit8_t x);
posit8_t p8_exp10(posit8_t x);
posit8_t p8_exp10m1(posit8_t x);
posit8_t p8_log(posit8_t x);
posit8_t p8_logp1(posit8_t x);
posit8_t p8_log2(posit8_t x);
posit8_t p8_log2p1(posit8_t x);
posit8_t p8_log10(posit8_t x);
posit8_t p8_log10p1(posit8_t x);
posit8_t p8_sin(posit8_t x);
posit8_t p8_sinpi(posit8_t x);
posit8_t p8_cos(posit8_t x);
posit8_t p8_cospi(posit8_t x);
posit8_t p8_tan(posit8_t x);
posit8_t p8_tanpi(posit8_t x);
posit8_t p8_asin(posit8_t x);
posit8_t p8_asinpi(posit8_t x);
posit8_t p8_acos(posit8_t x);
posit8_t p8_acospi(posit8_t x);
posit8_t p8_atan(posit8_t x);
posit8_t p8_atanpi(posit8_t x);
posit8_t p8_sinh(posit8_t x);
posit8_t p8_cosh(posit8_t x);
posit8_t p8_tanh(posit8_t x);
posit8_t p8_asinh(posit8_t x);
posit8_t p8_acosh(posit8_t x);
posit8_t p8_atanh(posit8_t x);

/* 5.6 Elementary functions of two posit value arguments.  Same argument
   order as the p16_ versions: p8_atan2(x, y) is C's atan2(y, x).  */
posit8_t p8_hypot(posit8_t a, posit8_t b);
posit8_t p8_pow(posit8_t a, posit8_t b);
posit8_t p8_atan2(posit8_t a, posit8_t b);
posit8_t p8_atan2pi(posit8_t a, posit8_t b);

/* 5.7 Functions of three posit value arguments */
posit8_t p8_fmm(posit8_t a, posit8_t b, posit8_t c);

/* 5.8 Functions of one posit value argument and one integer argument */
posit8_t p8_compoundn(posit8_t x, long long n);
posit8_t p8_rootn(posit8_t x, long long n);

/* 5.11 Functions involving quire value arguments */
quire8_t p8_ptoq(posit8_t a);
quire8_t p8_qneg(quire8_t q);
quire8_t p8_qabs(quire8_t q);
quire8_t p8_qadd(quire8_t q, posit8_t a);
quire8_t p8_qsub(quire8_t q, posit8_t a);
quire8_t p8_qaddq(quire8_t q, quire8_t t);
quire8_t p8_qsubq(quire8_t q, quire8_t t);
quire8_t p8_qmuladd(quire8_t q, posit8_t a, posit8_t b);
quire8_t p8_qmulsub(quire8_t q, posit8_t a, posit8_t b);
posit8_t p8_qtop(quire8_t q);

/* 6.1 Conversions between precisions.  Widening (p8_to_p16, p8_to_p32)
   is exact: it appends zero bits.  Narrowing (p16_to_p8, p32_to_p8)
   rounds per Section 4.1.  The _from_ names are the same conversions,
   named for the result type.  */
posit16_t p8_to_p16(posit8_t a);
posit32_t p8_to_p32(posit8_t a);
posit8_t p16_to_p8(posit16_t a);
posit8_t p32_to_p8(posit32_t a);
posit16_t p16_from_p8(posit8_t a);
posit32_t p32_from_p8(posit8_t a);
posit8_t p8_from_p16(posit16_t a);
posit8_t p8_from_p32(posit32_t a);

/* 6.3 Conversion to/from string.  Same conventions and syntax as
   p16_to_str and p16_from_str.  No posit8 needs more than 2 significant
   digits, and a buffer of POSIT8_STR_MAX bytes always holds the full
   string (at most 7 characters plus the NUL, as in "-0.0015" and
   "-300000").  */
#define POSIT8_STR_MAX 8

int p8_to_str(char *s, size_t size, posit8_t a);
posit8_t p8_from_str(const char *s, bool *valid);

/* 6.4 Conversion to/from integer formats.  Same rules as for posit16.
   Every integer up to pIntMax = 16 is a posit8; larger integers round per
   Section 4.1, so p8_from_i32(17) is 16.  */
int8_t p8_to_i8(posit8_t a);
int16_t p8_to_i16(posit8_t a);
int32_t p8_to_i32(posit8_t a);
int64_t p8_to_i64(posit8_t a);
uint8_t p8_to_u8(posit8_t a);
uint16_t p8_to_u16(posit8_t a);
uint32_t p8_to_u32(posit8_t a);
uint64_t p8_to_u64(posit8_t a);

posit8_t p8_from_i8(int8_t x);
posit8_t p8_from_i16(int16_t x);
posit8_t p8_from_i32(int32_t x);
posit8_t p8_from_i64(int64_t x);
posit8_t p8_from_u8(uint8_t x);
posit8_t p8_from_u16(uint16_t x);
posit8_t p8_from_u32(uint32_t x);
posit8_t p8_from_u64(uint64_t x);

/* Conversions between posit8 and IEEE 754 float, double and long double
   (Section 6.5).  Every posit8 value is exactly representable in all
   three, so the to_ conversions never round; the from_ conversions round
   per Section 4.1.  Same special values as for posit16.  */
float p8_to_float(posit8_t a);
double p8_to_double(posit8_t a);
posit8_t p8_from_float(float x);
posit8_t p8_from_double(double x);
long double p8_to_long_double(posit8_t a);
posit8_t p8_from_long_double(long double x);

#endif
