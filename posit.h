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


#endif
