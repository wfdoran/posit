# posit

A C11 implementation of posit arithmetic, following the
[Standard for Posit™ Arithmetic (2022)](docs/posit_standard-2.pdf).

Posits are a fixed-size alternative to IEEE 754 floats. They have no
infinities, no signed zero, and no overflow or underflow: results saturate at
±maxPos and ±minPos. There is one exception value, NaR ("Not a Real"). The
2022 standard fixes the exponent size at es = 2 for every precision.

## Status

This is an early, partial implementation. Implemented so far:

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
| `p16_to_float(a)` | conversion to `float` (§6.5) | exact |
| `p16_to_double(a)` | conversion to `double` (§6.5) | exact |
| `p16_from_float(x)` | conversion from `float` (§6.5) | correctly rounded |
| `p16_from_double(x)` | conversion from `double` (§6.5) | correctly rounded |

The rest of the 2022 standard is still to come: the elementary functions, quire operations, and conversions to and from integers and other posit precisions.
The library is **not yet posit compliant**. Planned work outside the standard
is listed in [TODO.md](TODO.md).

Deviations from the 2022 standard in the implemented functions: none. The
choices the standard leaves open are listed under
[Float and double conversions](#float-and-double-conversions).

## posit16 format

| Property | Value |
|---|---|
| Precision n | 16 bits |
| Exponent bits es | 2 |
| Fraction bits | 0 to 11 |
| minPos | 2⁻⁵⁶ ≈ 1.4 × 10⁻¹⁷ (`0x0001`) |
| maxPos | 2⁵⁶ ≈ 7.2 × 10¹⁶ (`0x7FFF`) |
| One | `0x4000` |
| NaR | `0x8000` |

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

## Float and double conversions

Section 6.5 of the standard covers conversions between posits and IEEE 754
floats. For posit16 these are well defined. The standard leaves a few details
open, and this library settles them as follows.

- **Exactness.** Every posit16 value (at most 12 significant bits, scale
  within ±56) is exactly representable as a `float` and as a `double`. So
  `p16_to_float` and `p16_to_double` never round, and the standard's "per
  the float rounding mode in use" never applies. Wider posit formats will
  need a decision here; posit32 has up to 28 significant bits, which do not
  fit in a `float`.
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
- **Other float types.** Section 6.5 covers "the IEEE Std 754 float formats
  supported in the computing environment". This library reads that as the
  standard binary formats C provides, `float` and `double`. On x86-64,
  `long double` is the 80-bit x87 format. IEEE 754 allows it as an extended
  format, but it is not one of the standard binary formats, so it is treated
  as optional here (see [TODO.md](TODO.md)). `_Float16` and `__float128` are
  compiler extensions in C11 and are not covered.

## Building and testing

```sh
make                  # builds libposit.a
make test             # runs the unit tests (a few seconds)
make test-exhaustive  # all 2^32 operand pairs per operation, all 2^32 floats,
                      # and all 2^32 comparison pairs (slow)
make clean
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
  1,000,000 random inputs.

`test/test_posit N` uses `N` random cases instead of 1,000,000.

## Implementation notes

Each operation decodes its operands into sign, scale and an integer
significand, then computes the exact result in 64-bit integer arithmetic,
keeping a sticky bit for any discarded nonzero bits. The result is rounded
exactly once. Rounding works on the infinitely precise posit bit string:
round to nearest, ties to the encoding whose last bit is 0, with
saturation at minPos and maxPos. This is equivalent to the standard's
algorithm. The library does no floating-point arithmetic; the float and
double conversions work on bit patterns.

## References

- `docs/posit_standard-2.pdf`: Standard for Posit Arithmetic (2022). **This is
  the standard implemented here.**
- `docs/posit_standard.pdf`: Posit Standard 3.2 draft (2018). Superseded. It
  uses es = 1 for posit16, which gives different values.
- `docs/BeatingFloatingPoint.pdf`: Gustafson & Yonemoto, *Beating Floating
  Point at its Own Game: Posit Arithmetic* (2017).
- `docs/2401.14117v1.pdf`: *Evaluation of POSIT Arithmetic with Accelerators*
  (2024).
