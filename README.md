# posit

A C11 implementation of posit arithmetic, following the
[Standard for Posit™ Arithmetic (2022)](docs/posit_standard-2.pdf).

Posits are a fixed-size alternative to IEEE 754 floats. They have no
infinities, no signed zero, and no overflow or underflow: results saturate at
±maxPos and ±minPos. There is one exception value, NaR ("Not a Real"). The
2022 standard fixes the exponent size at es = 2 for every precision.

## Status

Three precisions are implemented: posit8 (`posit8_t`, `p8_` functions),
posit16 (`posit16_t`, `p16_` functions) and posit32 (`posit32_t`, `p32_`
functions). Every `p16_` function in the table below has a `p8_` and a
`p32_` counterpart with the same semantics. Differences are described in
[posit8](#posit8) and [posit32](#posit32).

| Function | Standard name | Notes |
|---|---|---|
| `p16_neg(x)` | `negate` | exact |
| `p16_abs(x)` | `abs` | exact |
| `p16_sign(x)` | `sign` | 1, -1 or 0 as a posit; `sign(NaR)` is NaR |
| `p16_nearest(x)` | `nearestInt` | ties to the even integer |
| `p16_ceil(x)` | `ceil` | |
| `p16_floor(x)` | `floor` | |
| `p16_next(x)` | `next` | wraps: `next(maxPos)` is NaR, `next(NaR)` is -maxPos |
| `p16_prior(x)` | `prior` | wraps: `prior(-maxPos)` is NaR, `prior(NaR)` is maxPos |
| `p16_cmpeq(a, b)` | `compareEqual` | `NaR == NaR` is true |
| `p16_cmpneq(a, b)` | `compareNotEqual` | |
| `p16_cmpgt(a, b)` | `compareGreater` | |
| `p16_cmpge(a, b)` | `compareGreaterEqual` | |
| `p16_cmplt(a, b)` | `compareLess` | NaR is less than every real posit |
| `p16_cmple(a, b)` | `compareLessEqual` | |
| `p16_add(a, b)` | `addition` | correctly rounded |
| `p16_sub(a, b)` | `subtraction` | correctly rounded |
| `p16_mul(a, b)` | `multiplication` | correctly rounded |
| `p16_div(a, b)` | `division` | correctly rounded; `x / 0` is NaR |
| `p16_sqrt(x)` … `p16_atanh(x)` | the 32 elementary functions (§5.5) | correctly rounded; see [Elementary functions](#elementary-functions) |
| `p16_hypot(a, b)` | `hypot` (§5.6) | correctly rounded |
| `p16_pow(a, b)` | `pow` (§5.6) | correctly rounded |
| `p16_atan2(x, y)` | `arcTan2` (§5.6) | correctly rounded; standard argument order, see below |
| `p16_atan2pi(x, y)` | `arcTan2Pi` (§5.6) | correctly rounded |
| `p16_fmm(a, b, c)` | `fMM` (§5.7) | `a × b × c` with one rounding |
| `p16_compoundn(x, n)` | `compound` (§5.8) | `(1 + x)ⁿ`, correctly rounded |
| `p16_rootn(x, n)` | `rootn` (§5.8) | `x^(1/n)`, correctly rounded |
| `p16_ptoq(a)` | `pToQ` (§5.11) | exact |
| `p16_qneg(q)`, `p16_qabs(q)` | `qNegate`, `qAbs` (§5.11) | exact |
| `p16_qadd(q, a)`, `p16_qsub(q, a)` | `qAddP`, `qSubP` (§5.11) | exact; NaR on overflow |
| `p16_qaddq(q, t)`, `p16_qsubq(q, t)` | `qAddQ`, `qSubQ` (§5.11) | exact; NaR on overflow |
| `p16_qmuladd(q, a, b)`, `p16_qmulsub(q, a, b)` | `qMulAdd`, `qMulSub` (§5.11) | exact; NaR on overflow |
| `p16_qtop(q)` | `qToP` (§5.11) | correctly rounded |
| `p16_to_str(s, n, a)` | conversion to a decimal string (§6.3) | shortest string that converts back; see [Decimal strings](#decimal-strings) |
| `p16_from_str(s, &valid)` | conversion from a decimal string (§6.3) | correctly rounded for any number of digits |
| `p16_to_i8(a)` … `p16_to_u64(a)` | conversion to integers (§6.4) | nearest, ties to even; see [Integer conversions](#integer-conversions) |
| `p16_from_i8(x)` … `p16_from_u64(x)` | conversion from integers (§6.4) | correctly rounded |
| `p16_to_float(a)` | conversion to `float` (§6.5) | exact |
| `p16_to_double(a)` | conversion to `double` (§6.5) | exact |
| `p16_from_float(x)` | conversion from `float` (§6.5) | correctly rounded |
| `p16_from_double(x)` | conversion from `double` (§6.5) | correctly rounded |
| `p16_to_long_double(a)` | conversion to `long double` (§6.5) | exact |
| `p16_from_long_double(x)` | conversion from `long double` (§6.5) | correctly rounded |
| `p16_to_p32(a)` | `p16To32` (§6.1) | exact |
| `p32_to_p16(a)` | `p32To16` (§6.1) | correctly rounded |
| `p32_from_p16(a)` | same as `p16_to_p32` | exact |
| `p16_from_p32(a)` | same as `p32_to_p16` | correctly rounded |
| `p8_to_p16(a)`, `p8_to_p32(a)` | `p8To16`, `p8To32` (§6.1) | exact |
| `p16_to_p8(a)`, `p32_to_p8(a)` | `p16To8`, `p32To8` (§6.1) | correctly rounded |
| `p16_from_p8(a)`, `p32_from_p8(a)` | same as `p8_to_p16`, `p8_to_p32` | exact |
| `p8_from_p16(a)`, `p8_from_p32(a)` | same as `p16_to_p8`, `p32_to_p8` | correctly rounded |

Every function and conversion that the 2022 standard requires for these
three precisions is implemented. Planned work outside the standard is listed
in [TODO.md](TODO.md).

Deviations from the 2022 standard in the implemented functions: none. The
choices the standard leaves open are listed under
[Float and double conversions](#float-and-double-conversions).

## Formats

| Property | posit8 | posit16 | posit32 |
|---|---|---|---|
| Precision n | 8 bits | 16 bits | 32 bits |
| Exponent bits es | 2 | 2 | 2 |
| Fraction bits | 0 to 3 | 0 to 11 | 0 to 27 |
| minPos | 2⁻²⁴ ≈ 6.0 × 10⁻⁸ (`0x01`) | 2⁻⁵⁶ ≈ 1.4 × 10⁻¹⁷ (`0x0001`) | 2⁻¹²⁰ ≈ 7.5 × 10⁻³⁷ (`0x00000001`) |
| maxPos | 2²⁴ ≈ 1.7 × 10⁷ (`0x7F`) | 2⁵⁶ ≈ 7.2 × 10¹⁶ (`0x7FFF`) | 2¹²⁰ ≈ 1.3 × 10³⁶ (`0x7FFFFFFF`) |
| One | `0x40` | `0x4000` | `0x40000000` |
| NaR | `0x80` | `0x8000` | `0x80000000` |
| pIntMax | 16 | 1024 | 2²³ |
| Quire | 128 bits (`quire8_t`) | 256 bits (`quire16_t`) | 512 bits (`quire32_t`) |

## Usage

```c
#include "posit.h"

posit16_t two = p16_add(POSIT16_ONE, POSIT16_ONE);  /* bits 0x4800 */
posit16_t x   = p16_div(POSIT16_ONE, POSIT16_ZERO); /* NaR */

if (x.v == POSIT16_NAR_BITS) {
    /* ... */
}
```

`posit16_t` is a struct wrapping the 16-bit pattern (`.v`), so the compiler
rejects accidental integer arithmetic or comparison on posits. Each constant
comes in two forms:

- `POSIT16_NAR`, `POSIT16_ZERO`, `POSIT16_ONE`, `POSIT16_MAXPOS` and
  `POSIT16_MINPOS` are `posit16_t` compound literals, for passing to
  functions.
- The matching `*_BITS` constants are integer constant expressions, for
  static initializers, `switch` labels and comparisons with `.v`.

The posit8 and posit32 names follow the same pattern: `posit8_t`,
`POSIT8_ONE`, `POSIT32_NAR_BITS`, `quire32_t`, `QUIRE8_ZERO` and so on.

## posit8

Each `p8_` function behaves like its `p16_` counterpart: same Section 5.1
rules, saturation, argument order, string syntax and integer conversion
rules, and the same methods. The differences are only in the numbers:

- **Strings.** No posit8 needs more than 2 significant digits. The longest
  output is 7 characters (`-0.0015`, `-300000`), so `POSIT8_STR_MAX` is 8.
  maxPos prints as `2e+07` and minPos as `6e-08`.
- **Integer conversions.** Every integer up to pIntMax = 16 is a posit8.
  Larger integers round per §4.1, so `p8_from_i32(17)` is 16.
- **Quire.** `quire8_t` is a 128-bit 2's complement integer times 2⁻⁴⁸
  (minPos²), as two `uint64_t` limbs, least significant first. 1.0 is bit
  48. It has the same 31 carry-guard bits, and NaR is again the sign bit
  alone, which makes an exact result of −2⁷⁹ NaR too.
- **Elementary functions** work as for posit16 (a `double` from the C
  math library, rounded, with a table of hard inputs). The table,
  `posit8_elementary.inc`, comes from evaluating every input with MPFR:
  53 inputs whose results lie within 2⁻⁴⁰ of a midpoint. All 53 are exact
  ties: 50 of `pow`, such as (2⁻¹¹)² = 2⁻²², the midpoint between the
  posits 2⁻²⁴ and 2⁻²⁰, plus `log2(2¹⁸) = 18`, `log2(2⁻¹⁸) = −18` and
  `exp2m1(−5) = −31/32`. As for posit16, `atan2` of a tiny angle is computed
  exactly as y/x rounded slightly down.
- **Conversions between precisions.** `p8_to_p16` and `p8_to_p32` append
  zero bits, which §6.1 says is exact. `p16_to_p8` and `p32_to_p8` round
  per §4.1, saturating at the posit8 minPos and maxPos.

## posit32

Each `p32_` function behaves like its `p16_` counterpart: same Section
5.1 rules for NaR, same saturation, same argument order (`p32_atan2(x,
y)` is C's `atan2(y, x)`), same string syntax and the same integer
conversion rules. The differences:

- **`p32_to_float` rounds.** A posit32 has up to 28 significant bits and a
  `float` has 24, so this conversion rounds, per the floating-point
  rounding mode in use, as §6.5 says. It may raise the inexact exception.
  It never overflows or underflows, since every posit32 is within the
  normal `float` range. `p32_to_double` and `p32_to_long_double` are
  exact.
- **Strings.** No posit32 needs more than 10 significant digits, §6.3's
  number. So the output is at most 16 characters: a sign, 10 digits, a
  point and a four-character exponent such as `e-35`. `POSIT32_STR_MAX`
  is 17. Fixed notation is used in the same range as
  for posit16, so maxPos prints as `1e+36` and minPos as `8e-37`.
- **Integer conversions.** A posit32 can round to an integer of 2⁶⁴ or
  more, which is out of range for every type and gives the MSB pattern.
  Every integer up to pIntMax = 2²³ is a posit32. Larger integers round
  per §4.1, so `p32_from_i32(16777217)` is 16777216.
- **Quire.** `quire32_t` is a 512-bit 2's complement integer times 2⁻²⁴⁰
  (minPos²), as eight `uint64_t` limbs, least significant first. 1.0 is
  bit 240. It has the same 31 carry-guard bits, so it holds at least
  2³¹ − 1 products of maxPos with itself before it can overflow. NaR is
  again the sign bit alone, which makes an exact result of −2²⁷¹ NaR too.
- **Elementary functions** are computed differently, because the posit16
  method does not scale. See [Elementary functions](#elementary-functions).
- **Conversions between precisions.** `p16_to_p32` appends 16 zero bits,
  which §6.1 says is exact. `p32_to_p16` rounds per §4.1, saturating at
  the posit16 minPos and maxPos.

## Float and double conversions

Section 6.5 of the standard covers conversions between posits and IEEE 754
floats. For posit16 these are well defined. The standard leaves a few details
open, and this library settles them as follows.

- **Exactness.** Every posit16 value (at most 12 significant bits, scale
  within ±56) is exactly representable as a `float` and as a `double`. So
  `p16_to_float` and `p16_to_double` never round, and the standard's "per
  the float rounding mode in use" never applies. posit32 has up to 28
  significant bits, which do not fit in a `float`, so `p32_to_float` does
  round in the current mode (see [posit32](#posit32)).
- **Which NaN.** The standard says NaR converts to "quiet NaN" but not which
  one. This library returns the positive quiet NaN with an all-zero payload
  (`0x7FC00000` for float, `0x7FF8000000000000` for double).
- **Floating-point environment.** The conversions work directly on bit
  patterns, so the result does not depend on the current rounding mode or on
  flush-to-zero or denormals-are-zero settings. They raise no floating-point
  exceptions, not even for a signaling NaN input. The standard leaves error
  reporting to the implementation (Section 1.3).
- **IEEE 754 is required.** `float` and `double` must be binary32 and
  binary64. `posit.c` checks this with `_Static_assert` and will not compile
  otherwise.
- **Out-of-range values** follow Section 4.1, which can be surprising:
  `p16_from_double(1e300)` is maxPos and `p16_from_double(1e-300)` is
  minPos. Only infinities and NaNs give NaR, and only ±0.0 gives zero. All float and double
  subnormals are below minPos, so they become ±minPos.
- **`long double`.** Section 6.5 covers "the IEEE Std 754 float formats
  supported in the computing environment". On x86-64, `long double` is the
  80-bit x87 extended format, which IEEE 754 allows as an extended format.
  So this library converts it too, with `p16_to_long_double` and
  `p16_from_long_double`.
  - **Formats.** `long double` differs between platforms: x87 extended,
    IEEE binary128 (AArch64 Linux), IBM double-double (PowerPC) or plain
    `double` (MSVC, 32-bit ARM). These two functions use only `frexpl`
    and `ldexpl`, not bit patterns, so they work with all of them.
  - **Rounding.** `p16_from_long_double` rounds from the full significand
    once. Converting to `double` first would round twice: an x87 value one
    ulp above a posit16 midpoint becomes the midpoint as a `double`, then
    rounds the wrong way.
  - **Environment.** The result does not depend on the rounding mode.
    Unlike the `float` and `double` conversions, these are not
    bit-pattern code, so they may raise the inexact exception.
  - **NaN.** NaR converts to a positive quiet NaN.
  - **Tested here:** only the x87 format.
- **Other float types.** `_Float16` and `__float128` are compiler
  extensions in C11 and are not covered.

## Decimal strings

Section 6.3 only says that 5 significant decimal digits are enough to
identify any posit16. It leaves the syntax and the functions open.

**`p16_to_str(s, n, a)`** works like `snprintf`. It writes at most `n`
bytes including the terminating NUL, truncating if needed. It returns the
length of the full string, so `p16_to_str(NULL, 0, a)` asks for the
length.
- **Shortest output.** It writes the shortest decimal that converts back
  to exactly `a`. Among those, it picks the one nearest the posit's
  value, with ties going to an even last digit. So the posit nearest 0.1
  prints as `0.1`, not `0.099976`.
- **Digits.** No posit16 needs more than 5 digits, which is §6.3's
  number.
- **Format.** Fixed notation is used from 10⁻⁴ up to below 10⁶, and `%g`
  style exponent notation outside that range: `7e+16` (maxPos), `1e-17`
  (minPos), `-1.044e+06`. NaR prints as `NaR` and zero as `0`.
- **Length.** The longest output is 10 characters, so an 11-byte buffer
  always fits.
- **Integers in fixed notation.** These can print rounded. For example,
  131072 = 2¹⁷ prints as `131070`, which converts back to the same posit.

**`p16_from_str(s, &valid)`** accepts the whole string only if it matches

```
^[ \t\n\v\f\r]*([+-]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?|NaR)[ \t\n\v\f\r]*$
```

- **Invalid input:** anything else gives NaR with `valid` set to false.
  `NaR` itself gives NaR with `valid` set to true. `valid` may be NULL.
- **Not accepted:** hex floats, `inf` and `nan`.
- **Locale:** the decimal point is always `.`, whatever the locale.
- **Correct rounding:** the result is correctly rounded per §4.1 however
  many digits the input has. `1.000244140625` is exactly halfway between 1
  and the next posit, so it rounds to the even one, 1. But
  `1.0002441406250000000001` rounds up.
- **How:** the decimal value is compared exactly with posit16 midpoints
  using a small fixed-size bignum. It does not go through `strtod`,
  because rounding to a double first and then to a posit can round the
  wrong way.
- **Long inputs:** digits past the 100th significant one only matter
  through whether any of them is nonzero. Every posit16 midpoint has
  at most about 61 significant digits, so this is exact.
- **Range:** values beyond maxPos or below minPos saturate, so
  `1e999999999` is maxPos. They are valid input, not NaR.

## Integer conversions

Section 6.4 asks for conversions to and from every integer format in the
computing environment. This library covers the C11 exact-width types:
`int8_t` to `int64_t` and `uint8_t` to `uint64_t`.

- **Rounding to an integer.** The standard says "after rounding" without
  saying how. Here the posit is rounded to the nearest integer, ties to
  even, as `p16_nearest` does: `p16_to_i32` of 2.5 is 2 and of 3.5 is 4.
  This is not C's truncating float-to-int conversion.
- **Errors.** NaR, or a value outside the type's range after rounding,
  gives the value whose bit pattern is the MSB alone. For signed types that
  is the minimum (`INT32_MIN` and so on), so a posit that rounds to exactly
  the minimum gives the same bits as an error. The standard leaves no other
  encoding for it.
- **Unsigned types use the same rule.** The standard does not exempt
  them, so the MSB pattern is `0x80`, `0x8000`, `0x80000000` or
  `0x8000000000000000`. A negative posit converts to that pattern unless it
  rounds to 0, so `p16_to_u8(-1)` is 128 and `p16_to_u8(-0.25)` is 0. In
  the other direction, `p16_from_u8(128)` and `p16_from_u32(2147483648)`
  are NaR, just as `p16_from_i8(-128)` is.
- **Integers to posits** are rounded per §4.1 and saturate: integers above
  2⁵⁶ give maxPos.

## Elementary functions

The §5.5 functions take the names of their C `<math.h>` counterparts,
prefixed with `p16_`:

| Group | Functions |
|---|---|
| roots | `sqrt`, `rsqrt` |
| exponentials | `exp`, `expm1`, `exp2`, `exp2m1`, `exp10`, `exp10m1` |
| logarithms | `log`, `logp1`, `log2`, `log2p1`, `log10`, `log10p1` |
| trigonometric | `sin`, `sinpi`, `cos`, `cospi`, `tan`, `tanpi` |
| inverse trigonometric | `asin`, `asinpi`, `acos`, `acospi`, `atan`, `atanpi` |
| hyperbolic | `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` |

`rsqrt`, `exp2m1`, `exp10`, `exp10m1`, `logp1`, `log2p1`, `log10p1` and the
`...pi` functions are new in C23; the rest are C89 or C99. Every function
is correctly rounded for all 65,536 inputs.

**NaR results.** Following §5.1, a function returns NaR when its value is
not a unique real number near the input: NaR in, outside the real domain,
or at a pole. Concretely: `sqrt` of a negative; `rsqrt` of zero or a
negative; `log`, `log2`, `log10` of zero or a negative; the `...p1` logs of
-1 or less; `asin`, `acos` and their `...pi` forms outside [-1, 1]; `acosh`
below 1; `atanh` of ±1 or beyond; and `tanpi` at odd multiples of 1/2.
`tan` has no pole at any posit, since π/2 is irrational. Results that are
real but out of range follow §4.1 like everything else: `p16_exp(maxPos)`
is maxPos and `p16_exp(-maxPos)` is minPos, never NaR or zero.

**How they are computed.** Each function evaluates a `double` approximation
with the C math library and rounds that to posit16. The C23 functions are
built from C99 ones; `sinpi`, `cospi` and `tanpi` reduce their argument
exactly first, so huge arguments and the exact zeros, ones and poles come
out exactly. Rounding twice is safe unless the exact result lies extremely
close to a posit16 rounding midpoint. `tools/gen_elementary.py` uses
320-bit MPFR arithmetic to find every input whose exact result is within a
relative distance of 2⁻⁴⁰ of a midpoint. There are 12 such inputs, mostly
exact ties such as 2⁵⁴ and 10⁴, and their results come from tables in
`posit16_elementary.inc`.

**Requirements.** Programs that use these functions must link with `-lm`.
The results are correct as long as the C math library is accurate to
within 2⁻⁴¹ relative, about 2,000 ulps; mainstream libraries are within a
few ulps. `make test` checks every result on your platform, in all four
IEEE rounding modes. Do not build `posit.c` with `-ffast-math`, which
breaks the NaN and infinity handling, and the double-double arithmetic
the posit32 functions rely on.

### posit32

Neither part of the posit16 method carries over. A `double` has only
about 24 bits more than a posit32 midpoint needs, so rounding a `double`
result would go wrong for thousands of inputs per function. Finding them
all takes a scan of 2³² inputs per function, and for `pow` and `atan2`,
2⁶⁴ input pairs. Instead:

- **sqrt, rsqrt, hypot and fmm are exact.** `sqrt` uses an integer
  square root with remainder. `fmm` multiplies three 28-bit significands
  exactly. `rsqrt` and `hypot` start from a `double` estimate and pick
  the result by comparing exactly with the neighbouring midpoints: for
  `hypot`, a² + b² against m², in integer arithmetic.
- **Everything else is evaluated in double-double arithmetic**, about 106
  bits, with relative error estimated below 2⁻⁹⁵:
  - `exp` is reduced by multiples of ln 2, split into three parts so the
    reduction loses nothing, then summed as a Taylor series.
  - `log` is one Newton step from the C library's `log`, with a series
    near 1 to keep the relative error small.
  - `sin`, `cos` and `tan` use a Payne–Hanek reduction with 320 bits of
    2/π, so huge arguments such as 2¹⁰⁰ are reduced exactly.
  - `atan` is one Newton step from the C library's `atan`. `asin`, `acos`
    and `atan2` are built from it.
  - The hyperbolic functions and their inverses use `expm1` and `log1p`
    forms that avoid cancellation.
- **One exact comparison per result.** The result is compared exactly
  with the nearest posit32 rounding midpoints. If it is closer than 2⁻⁸⁰
  (relative) to one, the function decides exactly whether the true value
  is that midpoint:
  - `pow` checks whether a^b equals the midpoint in integer arithmetic,
    including fractional exponents b = B/2ʲ, by taking exact square
    roots. 3² = 9, for one, is exact, and some such powers land exactly on
    a midpoint.
  - `compoundn` and `rootn` use the same integer test as their posit16
    versions.
  - Inputs where a function has an exact rational result are handled
    before any approximation. `exp2` and `exp2m1` at integers are
    computed exactly: 2⁻¹¹⁸ and 2²⁴ − 1 are midpoints. So are `exp10` and
    `exp10m1` at integers up to 19 (10⁷ − 1 is a midpoint), the zeros,
    ones and poles of `sinpi`, `cospi` and `tanpi`, and the special
    values of the inverse functions.
  - Everywhere else the exact result is transcendental, so it is never a
    midpoint. It could still lie within 2⁻⁸⁰ of one without being on it.
    That is not ruled out by proof, but random inputs would hit such a
    case about once in 2⁵¹.

So the posit32 elementary functions are correctly rounded except
possibly at inputs whose exact result lies within 2⁻⁸⁰ of a midpoint
without being on it. Unlike posit16, this is not verified exhaustively.
`make test` checks the results against MPFR on about 100,000 inputs per
function. These include every input within 2⁻⁵⁰ of a midpoint found by
scanning all 2³² posits; see [Building and testing](#building-and-testing).
The posit32 functions need the C library only for starting values, so its
accuracy matters far less than for posit16. The results do not depend on
the rounding mode.

## Functions of two and three arguments

These are the §5.6–5.8 functions. All are correctly rounded for every input.

- **`p16_atan2(x, y)` uses the standard's argument order.** It returns the
  angle of the point (x, y), in (-π, π]. C's `atan2` takes its arguments
  the other way round, so `p16_atan2(x, y)` corresponds to C's
  `atan2(y, x)`. The same goes for `p16_atan2pi`, which returns the angle
  divided by π, in (-1, 1]. Posits have no signed zero, so the angle of a
  negative real is +π (or 1), and the angle of (0, 0) is NaR.
- **`p16_pow(a, b)`** is NaR for `pow(0, 0)`, for `pow(0, b)` with `b < 0`,
  and for a negative `a` unless `b` is an integer (the result would not be
  real). `pow(a, 0)` is 1 for every other real `a`. A negative `a` with an
  integer `b` gives a real result with sign `(-1)ᵇ`.
- **`p16_compoundn(x, n)`** is `(1 + x)ⁿ`. For `x < -1` it gives the real
  result, so `p16_compoundn(-3, 3)` is -8. `n = 0` gives 1 for every real
  `x`, including -1. `x = -1` gives 0 for `n > 0` and NaR for `n < 0`.
- **`p16_rootn(x, n)`** is NaR for `n = 0`, for a negative `x` with even `n`,
  and for `x = 0` with `n < 0`.
- **`p16_hypot` and `p16_fmm`** are computed exactly in integer arithmetic,
  with one rounding. `p16_fmm(maxPos, maxPos, minPos)` is maxPos exactly:
  the intermediate product never saturates.
- **`n` is `long long`**, as in C's `compoundn` and `rootn`. Every value
  works, including `LLONG_MIN`.

How they are computed:

- `pow`, `atan2` and `atan2pi` use the same method as the one-argument
  functions: a `double` result from the C math library, rounded once, with
  a table for the inputs whose exact result lies within 2⁻⁴⁰ of a rounding
  midpoint.
  - `tools/scan_hard2.c` runs over all 2³² input pairs to find candidates.
    MPFR then confirms them.
  - The pow table holds 663 entries, nearly all exact ties such as
    `pow(10, 4)` = 10,000, which lies exactly halfway between two posits.
    The atan2pi table holds 46.
  - The atan2 table is empty. For very small angles (`|y/x| < 2⁻¹³`,
    `x > 0`), atan2 is computed exactly from `y/x` instead, because there
    the double result is too close to `y/x` to round correctly.
- `compoundn` and `rootn` take an integer `n` of any size, so no table
  could cover them.
  - They work in double-double arithmetic (about 100 bits), as `exp(n ×
    log(1 + x))` and `exp(log(x) / n)`.
  - When the result falls within 2⁻⁷⁰ of a midpoint, an exact integer test
    decides whether it is a tie.
  - Exact ties do happen for `compoundn`; for posit16 `rootn` they turn
    out to be impossible.

## Quire

This section describes `quire16_t`; `quire8_t` and `quire32_t` are the
same at half and twice the size (see [posit8](#posit8) and
[posit32](#posit32)).

The quire (§3.4, §5.11) is a 256-bit fixed-point accumulator. It holds
sums of posit16 values and of products of two posit16 values exactly, so a
dot product or a sum can be rounded once at the end with `p16_qtop`.

```c
quire16_t q = QUIRE16_ZERO;
for (int i = 0; i < n; i++)
    q = p16_qmuladd(q, x[i], y[i]);
posit16_t dot = p16_qtop(q);  /* x . y, rounded once */
```

- **Layout.** `quire16_t` holds the 256-bit 2's complement integer as four
  `uint64_t` limbs, least significant first. The value is that integer
  times 2⁻¹¹² (minPos²), so 1.0 is bit 112. `QUIRE16_ZERO` and
  `QUIRE16_NAR` are values to pass to functions. `QUIRE16_ZERO_INIT` and
  `QUIRE16_NAR_INIT` are brace initializers for static variables, since no
  integer type can hold a 256-bit constant.
- **By value.** Quires are passed and returned by value (32 bytes), like
  the standard's functions. Write `q = p16_qmuladd(q, a, b)` to
  accumulate.
- **Overflow.** Every operation is exact until the 256-bit integer
  overflows. That takes at least 2³¹ − 1 products of maxPos with itself.
  An overflow gives NaR, as §5.11 requires, and NaR stays NaR.
- **NaR encoding.** NaR is the sign bit alone, which is also the bit
  pattern of the most negative integer, -2²⁵⁵. So an exact result of
  -2¹⁴³ is NaR too; the format has no other encoding for it.

## Building and testing

```sh
make                  # builds libposit.a
make test             # runs the posit8, posit16 and posit32 unit tests
make test8            # posit8 only (a few seconds; exhaustive)
make test16           # posit16 only (under a minute)
make test32           # posit32 only (under a minute)
make test-exhaustive  # posit16: all 2^32 operand pairs per operation,
                      # comparison and single quire operation, all 2^32
                      # floats and all 32-bit integers (about an hour)
make clean
```

These two targets need Python 3 and gmpy2; nothing else does:

```sh
make check-elementary # compares every §5.5-5.8 test result with MPFR
                      # and lists any input that differs
make gen-elementary   # regenerates posit16_elementary.inc,
                      # test/elementary_pairs.inc and
                      # test/elementary_expected.inc (also needs a C
                      # compiler; a few minutes)
make gen-elementary8     # regenerates posit8_elementary.inc and
                         # test/elementary8_expected.inc (seconds)
make check-elementary32  # the same check as check-elementary, for posit32
make gen-elementary32    # regenerates test/elementary32_inputs.inc and
                         # test/elementary32_expected.inc (needs a C
                         # compiler; about an hour on 12 cores, for the
                         # scan of all 2^32 posits per function)
```

`make test` checks the results against an independent reference implementation
in the test file, which decodes posits with the standard's formula and rounds
with the standard's Section 4.1 algorithm. It covers:

- known values;
- every pair drawn from a set of edge-case values;
- identities over all 65,536 posits;
- all eight Section 5.2 basic functions on all 65,536 posits. `next` and
  `prior` are checked against an independent sort of all posits by value;
- the six Section 5.3 comparisons, against the same sort, for each posit
  against its neighbours and special values, plus random pairs;
- one operand fixed with the other run exhaustively;
- 1,000,000 random pairs per operation;
- posit to float and double for all 65,536 posits, including the exact NaN
  and +0.0 bit patterns and round trips;
- float and double to posit at, and one ulp either side of, every posit and
  every rounding midpoint, plus infinities, NaNs, signed zeros, subnormals and
  1,000,000 random inputs;
- the same for `long double`. The reference compares exactly in
  `long double`, the midpoint cases are repeated in every rounding mode,
  and there are values beyond the range of `double`;
- the 32 elementary functions on all 65,536 inputs each, against hashes of
  the correctly rounded results computed with MPFR by
  `tools/gen_elementary.py`, in every IEEE rounding mode, plus known values
  for the domain edges, poles, saturation and exact ties;
- the §5.6–5.8 functions on fixed input sets, against MPFR hashes in the
  same way, in every rounding mode:
  - two-argument functions: every pair from a set of about 280 values, plus
    2,097,152 random pairs and every table entry;
  - `fmm`: 5,832 structured triples and 1,048,576 random triples;
  - `compoundn` and `rootn`: all 65,536 posits for each `n` from -64 to 64
    and 23 large or extreme `n`, plus 262,144 random `(x, n)` pairs;
- known values for the §5.6–5.8 special cases;
- the quire functions against a separate 288-bit reference in the test
  file:
  - `ptoq`, `qneg`, `qabs` and the `qtop` round trip on all 65,536 posits;
  - single operations checked against `add`, `sub` and `mul` on 1,000,000
    random pairs (all 2³² pairs with `make test-exhaustive`);
  - 50,000 random sequences of all ten operations on two accumulators.
    The quire is compared bit for bit after every step, along with its
    `qtop` result. A quarter of the sequences start near the top of the
    range and double often, so they reach overflow;
  - known values for exact cancellation, rounding ties broken by bits far
    below the kept bits, the largest quire value, and overflow at both
    ends;
- decimal strings:
  - `p16_to_str` on all 65,536 posits. Each result must convert back
    exactly, have the reference's digit count and value (from `printf`
    and `strtod`), and use the right notation. The tests also cover
    `snprintf`-style truncation and length queries;
  - `p16_from_str` on the exact decimal expansion of every posit and every
    rounding midpoint, both signs: the tie itself, and the same digits
    nudged just above and just below by a digit 10 places further on.
    Some of these are padded past 100 digits;
  - syntax (accepted and rejected strings), saturation, 5,000-digit
    inputs, and random decimals against `strtod`;
- integer conversions:
  - every posit to all eight integer types, against a reference that
    rounds the exact value with `rint`;
  - every 8-bit and 16-bit integer to a posit;
  - for the 32-bit and 64-bit types, the integers at and one either side of
    every integer posit value and every integer rounding midpoint, the
    ends of each range and random integers of random length (all 32-bit
    integers with `make test-exhaustive`).

`test/test_posit N` uses `N` random cases instead of 1,000,000.

`make test32` runs `test/test_posit32`. posit32 is too large to test
exhaustively, so it uses random and structured inputs (`test/test_posit32
N` sets the number of random cases; 1,000,000 by default). Its reference
does not use posit.c:

- It decodes posits with the standard's §3.3 formula, applied directly to
  the raw bits, negative posits included, into exact dyadic rationals.
- It computes exact results with a small bignum: sums, products,
  quotients with a sticky bit, three-way products, quire contents,
  decimal values and integers.
- It rounds them by exact comparison with posit values and with the
  33-bit midpoint posits. That is the §4.1 algorithm.

It covers:

- arithmetic: special pairs, 1,000,000 random pairs per operation and
  pairs with nearby scales (cancellation and carries);
- the basic functions and comparisons: special values, every posit near
  the multiples of 1/8 up to 512, and random posits;
- `p16_to_p32` on all 65,536 posit16 values; `p32_to_p16` on random
  posit32 values and at and next to every posit16 midpoint;
- `float`, `double` and `long double` conversions at, and one ulp either
  side of, random posits and midpoints, specials and random values;
  `p32_to_float` in all four rounding modes, including an exact tie;
- integer conversions: every 8-bit and 16-bit integer, integers at and
  next to integer posits and midpoints, range ends, random values;
- decimal strings: round trips, the shortest-output rule (no decimal with
  one digit fewer converts back), exact parsing at and next to midpoints,
  syntax;
- the quire against a 544-bit reference, including random sequences that
  reach overflow;
- `sqrt`, `rsqrt` and `hypot` against exact integer comparisons, and
  `fmm` against the exact product;
- the §5.5–5.8 functions against MPFR hashes, in all four rounding modes.
  The inputs are:
  - structured: values near 0, ±1, ±2, minPos, maxPos and NaR; powers of
    2 and 10; small integers and fractions; multiples of π/2 up to huge
    arguments; domain edges and saturation thresholds;
  - every known exact tie for `pow` and `compoundn` with small bases, and
    the integer ties of `exp2`, `exp2m1` and `exp10m1`;
  - hard cases: for each one-argument function, the 1,024 inputs whose
    exact results lie closest to a midpoint, from a scan of all 2³²
    posits. Each lies within 2⁻⁵⁰ of a midpoint, closer than a double
    can resolve. For pow, atan2, atan2pi, compoundn and rootn, the hard
    cases come from 2²⁶–2²⁷ random inputs each;
  - random inputs: 65,536 per one-argument function, 131,072 pairs for
    each two-argument function, 131,072 triples for `fmm` and 65,536
    (x, n) pairs for `compoundn` and `rootn`.

`make test8` runs `test/test_posit8`. posit8 is small enough to test
almost everything exhaustively. Its reference does not use posit.c: it
decodes posits with the standard's §3.3 formula into exact doubles (posit8
values and midpoints have at most 5 significant bits, so the sums,
products and comparisons it needs are exact) and rounds with the §4.1
algorithm. It covers:

- every operand pair for `add`, `sub`, `mul`, `div` and the comparisons,
  and every triple for `fmm` (2²⁴);
- every posit for the basic functions;
- every posit16 for `p16_to_p8`, and posit32 values at and next to every
  posit8 midpoint plus random ones for `p32_to_p8`;
- `float`, `double` and `long double` conversions at and next to every
  posit and midpoint, specials and random values, and every posit in all
  four rounding modes;
- every posit and every 8-bit and 16-bit integer for the integer
  conversions, and integers near every power of two;
- every posit for `p8_to_str`, and every midpoint exactly and nudged for
  `p8_from_str`, against an exact bignum parse;
- every posit and every pair for the single quire operations, and random
  sequences against a 192-bit reference that reach overflow;
- every input of every §5.5–5.8 function against MPFR, in all four
  rounding modes: all 256 posits for the one-argument functions, all
  65,536 pairs for `hypot`, `pow`, `atan2` and `atan2pi`, and all 256
  posits with 168 values of n (−70 to 70, large values up to ±2⁶³) for
  `compoundn` and `rootn`. The expected results are in
  `test/elementary8_expected.inc`.

## Implementation notes

Each operation decodes its operands into sign, scale and an integer
significand, then computes the exact result in 64-bit integer arithmetic,
keeping a sticky bit for any discarded nonzero bits. The result is rounded
exactly once. Rounding works on the infinitely precise posit bit string:
round to nearest, ties to the encoding whose last bit is 0, with
saturation at minPos and maxPos. This is equivalent to the standard's
algorithm. The arithmetic, basic and comparison functions do no
floating-point arithmetic, and the float and double conversions work on
bit patterns. The quire functions work in 256-bit integer arithmetic. Only the
elementary functions, `pow`, `atan2`, `atan2pi`, `compoundn` and `rootn`
use floating point (see above).

The posit8 code also mirrors the posit16 code. A posit8 with 8 zero bits
appended is a posit16 with the same value, so `decode8` is `decode16` on
the widened pattern, and `encode8` rounds to 7 bits exactly as `encode16`
rounds to 15.

The posit32 code mirrors the posit16 code function by function: the
decoded significand still fits in 32 bits, and `encode32` rounds a 63-bit
significand exactly as `encode16` does. For posit32, `sqrt` and `fmm` use
no floating point at all, and `rsqrt` and `hypot` use it only for a
starting guess.

## References

- `docs/posit_standard-2.pdf`: Standard for Posit Arithmetic (2022). **This is
  the standard implemented here.**
- `docs/posit_standard.pdf`: Posit Standard 3.2 draft (2018). Superseded. It
  uses es = 1 for posit16, which gives different values.
- `docs/BeatingFloatingPoint.pdf`: Gustafson & Yonemoto, *Beating Floating
  Point at its Own Game: Posit Arithmetic* (2017).
- `docs/2401.14117v1.pdf`: *Evaluation of POSIT Arithmetic with Accelerators*
  (2024).
