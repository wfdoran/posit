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
| `padd16(a, b)` | `addition` | correctly rounded |
| `psub16(a, b)` | `subtraction` | correctly rounded |
| `pmul16(a, b)` | `multiplication` | correctly rounded |
| `pdiv16(a, b)` | `division` | correctly rounded; `x / 0` is NaR |

The rest of the 2022 standard is still to come: comparisons, negate, abs,
sign, rounding to integers, next and prior, the elementary functions, quire
operations, and conversions to and from integers, IEEE floats and other posit
precisions. The library is **not yet posit compliant**.

Deviations from the 2022 standard in the implemented functions: none.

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

posit16_t two = padd16(POSIT16_ONE, POSIT16_ONE);   /* bits 0x4800 */
posit16_t x   = pdiv16(POSIT16_ONE, POSIT16_ZERO);  /* NaR */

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

## Building and testing

```sh
make                  # builds libposit.a
make test             # runs the unit tests (a few seconds)
make test-exhaustive  # checks all 2^32 operand pairs for each operation (slow)
make clean
```

`make test` checks the results against an independent reference implementation
in the test file, which decodes posits with the standard's formula and rounds
with the standard's Section 4.1 algorithm. It covers:

- known values;
- every pair drawn from a set of edge-case values;
- identities over all 65,536 posits;
- one operand fixed with the other run exhaustively;
- 1,000,000 random pairs per operation.

`test/test_posit N` runs `N` random pairs per operation instead.

## Implementation notes

Each operation decodes its operands into sign, scale and an integer
significand, then computes the exact result in 64-bit integer arithmetic,
keeping a sticky bit for any discarded nonzero bits. The result is rounded
exactly once. Rounding works on the infinitely precise posit bit string:
round to nearest, ties to the encoding whose last bit is 0, with
saturation at minPos and maxPos. This is equivalent to the standard's
algorithm. No floating point is used in the library.

## References

- `docs/posit_standard-2.pdf`: Standard for Posit Arithmetic (2022). **This is
  the standard implemented here.**
- `docs/posit_standard.pdf`: Posit Standard 3.2 draft (2018). Superseded. It
  uses es = 1 for posit16, which gives different values.
- `docs/BeatingFloatingPoint.pdf`: Gustafson & Yonemoto, *Beating Floating
  Point at its Own Game: Posit Arithmetic* (2017).
- `docs/2401.14117v1.pdf`: *Evaluation of POSIT Arithmetic with Accelerators*
  (2024).
