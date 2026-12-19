#!/usr/bin/env python3
"""Reference values for the posit8 functions of Sections 5.5 to 5.8.

Computes correctly rounded results with MPFR (through gmpy2) at 320 bits,
rounding to posit8 with the Section 4.1 rule.  Nothing here uses posit.c,
the C math library or IEEE doubles.  The function definitions (domains,
saturation, exact zeros of sinpi and the like) are shared with
tools/gen_elementary32.py.

posit8 is small enough to evaluate every input: all 256 posits for the
one-argument functions, all 65,536 pairs for hypot, pow, atan2 and
atan2pi, and all 256 posits with 168 integers n for compoundn and rootn.
This script writes:

  posit8_elementary.inc          The inputs whose exact result lies within
                                 a relative distance of 2^-40 of a posit8
                                 rounding midpoint (including exact ties),
                                 with their correctly rounded results.
                                 posit.c takes these from the table and
                                 rounds a double approximation for all
                                 other inputs.

  test/elementary8_expected.inc  Every correctly rounded result, which
                                 test/test_posit8.c compares with the
                                 library's, input by input.

Usage: gen_elementary8.py   (needs Python 3 and gmpy2; about a minute)
"""

import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_elementary32 as g  # noqa: E402

import gmpy2  # noqa: E402
from gmpy2 import mpfr  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIB_FILE = os.path.join(ROOT, 'posit8_elementary.inc')
EXPECTED_FILE = os.path.join(ROOT, 'test', 'elementary8_expected.inc')

NAR = 0x80
MAXPOS = 0x7F
MINPOS = 0x01
HARD_REL = mpfr(2) ** -40   # as for posit16
TIE_REL = mpfr(2) ** -200

# The integer arguments of compoundn and rootn.  test/test_posit8.c reads
# this list from test/elementary8_expected.inc.
INT_N = (list(range(-70, 71))
         + [s * v for v in (100, 127, 128, 255, 1000, 12345, 10 ** 6,
                            2 ** 31 - 1, 2 ** 31, 10 ** 12, 2 ** 53 + 1,
                            2 ** 62, 2 ** 63 - 1)
            for s in (1, -1)]
         + [-2 ** 63])


def value(bits):
    """Exact value of a posit8 as a Fraction, or None for NaR."""
    bits &= 0xFF
    if bits == NAR:
        return None
    if bits == 0:
        return Fraction(0)
    neg = bits >> 7
    u = (-bits) & 0xFF if neg else bits
    F, E = g.posit_parts(u, 8)
    v = F * Fraction(2) ** E
    return -v if neg else v


def scale(bits):
    """floor(log2 |x|) of a nonzero, non-NaR posit8."""
    u = (-bits) & 0xFF if bits & 0x80 else bits
    F, E = g.posit_parts(u, 8)
    return E + F.bit_length() - 1


def selftest():
    for u in range(1, 0x100):
        if u == NAR:
            continue
        assert value(u) == g.posit_value_std(u, 8), hex(u)
    for u in range(1, 0x100):
        F, E = g.posit_parts(u, 9)
        assert F * Fraction(2) ** E == g.posit_value_std(u, 9), hex(u)
    assert value(MAXPOS) == 2 ** 24 and value(MINPOS) == Fraction(1, 2 ** 24)


# Positive posit values and the midpoints between neighbours, as mpfr.
POS = [None] + [mpfr(value(u).numerator) / value(u).denominator
                for u in range(1, 0x80)]


def mid(u):
    F, E = g.posit_parts((u << 1) | 1, 9)
    return gmpy2.mul_2exp(mpfr(F), E)


MID = [None] + [mid(u) for u in range(1, 0x7F)]


def round8(y):
    """Round y (mpfr, finite) per Section 4.1.  Returns (bits, kind):
    kind is None, 'hard' (within HARD_REL of a midpoint) or 'tie'."""
    if y == 0:
        return 0, None
    a = abs(y)
    kind = None
    if a >= POS[MAXPOS]:
        u = MAXPOS
    elif a <= POS[MINPOS]:
        u = MINPOS
    else:
        u = max(k for k in range(1, 0x80) if POS[k] <= a)
        if POS[u] != a:
            v = MID[u]
            rel = abs(a - v) / v
            if rel < TIE_REL:
                kind = 'tie'
                if u & 1:
                    u += 1
            else:
                if rel < HARD_REL:
                    kind = 'hard'
                if a > v:
                    u += 1
    return ((-u) & 0xFF if y < 0 else u), kind


def finish(y):
    if isinstance(y, str):
        return NAR, None
    if not isinstance(y, mpfr):
        y = mpfr(y)
    if not gmpy2.is_finite(y):
        raise RuntimeError(f'reference gave {y}')
    return round8(y)


# ---------------------------------------------------------------------------
# References.  As in gen_elementary32.py, but on posit8 values.

def ref_one(name):
    fn = dict(g.FUNCTIONS)[name]

    def f(bits):
        x = value(bits)
        return 'nar' if x is None else fn(x)
    return f


def ref_hypot(a, b):
    x, y = value(a), value(b)
    if x is None or y is None:
        return 'nar'
    return gmpy2.hypot(g.to_mpfr(x), g.to_mpfr(y))


def ref_pow(a, b):
    x, y = value(a), value(b)
    if x is None or y is None:
        return 'nar'
    if y == 0:
        return 'nar' if x == 0 else mpfr(1)
    if x == 0:
        return 'nar' if y < 0 else 0
    if x < 0 and y.denominator != 1:
        return 'nar'
    ax = g.to_mpfr(abs(x))
    t = g.to_mpfr(y) * gmpy2.log2(ax)
    if t > 200:
        r = g.BIG
    elif t < -200:
        r = g.TINY
    else:
        r = ax ** g.to_mpfr(y)
    if x < 0 and y.numerator % 2:
        r = -r
    return r


def ref_atan2(a, b):
    """Standard order: the angle of a + ib."""
    x, y = value(a), value(b)
    if x is None or y is None or (x == 0 and y == 0):
        return 'nar'
    return gmpy2.atan2(g.to_mpfr(y), g.to_mpfr(x))


def ref_atan2pi(a, b):
    r = ref_atan2(a, b)
    return r if isinstance(r, str) else r / g.pi()


def ref_compoundn(a, n):
    x = value(a)
    if x is None:
        return 'nar'
    if n == 0:
        return mpfr(1)
    base = 1 + x
    if base == 0:
        return 0 if n > 0 else 'nar'
    mb = g.to_mpfr(abs(base))
    t = n * gmpy2.log2(mb)
    if t > 200:
        r = g.BIG
    elif t < -200:
        r = g.TINY
    else:
        r = mb ** n
    if base < 0 and n % 2:
        r = -r
    return r


def ref_rootn(a, n):
    x = value(a)
    if x is None or n == 0:
        return 'nar'
    if x == 0:
        return 0 if n > 0 else 'nar'
    if x < 0 and n % 2 == 0:
        return 'nar'
    ax = g.to_mpfr(abs(x))
    # x^(1/n) = 2^(log2(x) / n); for |n| beyond 2^40 that is 1 + tiny,
    # which rounds like 1 +- 2^-300 (MPFR's root is slow for huge n).
    if abs(n) > 2 ** 40:
        r = 1 + gmpy2.sign(gmpy2.log2(ax)) * (1 if n > 0 else -1) * g.TINY
    else:
        r = gmpy2.root(ax, abs(n))
        if n < 0:
            r = 1 / r
    return -r if x < 0 else r


TWO = [('hypot', ref_hypot), ('pow', ref_pow), ('atan2', ref_atan2),
       ('atan2pi', ref_atan2pi)]
INT = [('compoundn', ref_compoundn), ('rootn', ref_rootn)]


def small_angle(a, b):
    """True where p8_atan2 takes its exact small-angle path: x > 0, y != 0
    and scale(y) - scale(x) <= -5 (x = a, y = b)."""
    return (a not in (0, NAR) and not a & 0x80 and b not in (0, NAR)
            and scale(b) - scale(a) <= -5)


# ---------------------------------------------------------------------------

def job_one(name):
    g.set_context()
    f = ref_one(name)
    return [finish(f(x)) for x in range(256)]


def job_two(args):
    name, a = args
    g.set_context()
    f = dict(TWO)[name]
    return [finish(f(a, b)) for b in range(256)]


def job_int(args):
    name, n = args
    g.set_context()
    f = dict(INT)[name]
    return [finish(f(x, n)) for x in range(256)]


def rows(values, per=32):
    out = []
    for i in range(0, len(values), per):
        out.append('    ' + ','.join(str(v) for v in values[i:i + per]) + ',')
    return '\n'.join(out)


def main():
    selftest()
    names = [n for n, _ in g.FUNCTIONS]
    with g.pool() as p:
        one = p.map(job_one, names)
        two = {name: p.map(job_two, [(name, a) for a in range(256)])
               for name, _ in TWO}
        ints = {name: p.map(job_int, [(name, n) for n in INT_N])
                for name, _ in INT}

    # Hard cases for posit.c.
    lines = ['/* Generated by tools/gen_elementary8.py.  Do not edit.',
             '',
             '   Inputs whose exact result lies within a relative distance '
             'of 2^-40 of a',
             '   posit8 rounding midpoint, with their correctly rounded '
             'results.  For',
             '   these, rounding a double approximation could go the wrong '
             'way.  Entries',
             '   are { input, result } for the one-argument functions and '
             '{ first input,',
             '   second input, result } for pow, atan2 and atan2pi.  */',
             '']
    total = 0
    for name, res in zip(names, one):
        hard = [(x, r) for x, (r, k) in enumerate(res) if k]
        total += len(hard)
        lines.append(f'static const uint8_t hard8_{name}[][2] = {{')
        lines += [f'  {{ 0x{x:02X}, 0x{r:02X} }},' for x, r in hard] or \
            ['  { 0, 0 } /* unused */']
        lines += ['};', f'#define HARD8_{name.upper()}_N {len(hard)}', '']
    for name in ('pow', 'atan2', 'atan2pi'):
        hard = [(a, b, r) for a in range(256)
                for b, (r, k) in enumerate(two[name][a])
                if k and not (name == 'atan2' and small_angle(a, b))]
        total += len(hard)
        lines.append(f'static const uint8_t hard8_{name}[][3] = {{')
        lines += [f'  {{ 0x{a:02X}, 0x{b:02X}, 0x{r:02X} }},'
                  for a, b, r in hard] or ['  { 0, 0, 0 } /* unused */']
        lines += ['};', f'#define HARD8_{name.upper()}_N {len(hard)}', '']
    with open(LIB_FILE, 'w') as f:
        f.write('\n'.join(lines))
    print(f'wrote {LIB_FILE} ({total} hard inputs)')

    # Every result, for the test.
    out = ['/* Generated by tools/gen_elementary8.py.  Do not edit.',
           '',
           '   Correctly rounded posit8 results, from MPFR, for every input:',
           '   expected8_one[f][x] for the one-argument functions in the',
           '   order of elem8_names, expected8_two[f][a][b] for hypot, pow,',
           '   atan2 and atan2pi, and expected8_int[f][i][x] for compoundn',
           '   and rootn with n = elem8_n[i].  */',
           '',
           'static const char *const elem8_names[] = {',
           '  ' + ', '.join(f'"{n}"' for n in names), '};', '',
           'static const long long elem8_n[] = {',
           rows([('(-0x7FFFFFFFFFFFFFFFLL - 1)' if n == -2 ** 63 else
                  f'{n}LL') for n in INT_N], 8), '};', '',
           f'static const uint8_t expected8_one[{len(names)}][256] = {{']
    for res in one:
        out += ['  {', rows([r for r, _ in res]), '  },']
    out += ['};', '', 'static const uint8_t expected8_two[4][256][256] = {']
    for name, _ in TWO:
        out.append(f'  {{ /* {name} */')
        for a in range(256):
            out += ['   {', rows([r for r, _ in two[name][a]]), '   },']
        out.append('  },')
    out += ['};', '',
            f'static const uint8_t expected8_int[2][{len(INT_N)}][256] = {{']
    for name, _ in INT:
        out.append(f'  {{ /* {name} */')
        for res in ints[name]:
            out += ['   {', rows([r for r, _ in res]), '   },']
        out.append('  },')
    out += ['};', '']
    with open(EXPECTED_FILE, 'w') as f:
        f.write('\n'.join(out))
    print(f'wrote {EXPECTED_FILE}')


if __name__ == '__main__':
    main()
