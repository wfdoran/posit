#!/usr/bin/env python3
"""Reference values for the posit32 functions of Sections 5.5 to 5.8.

Computes correctly rounded results with MPFR (through gmpy2) at 320 bits,
rounding to posit32 with the Section 4.1 rule.  Nothing here uses posit.c,
the C math library or IEEE doubles.

posit32 inputs cannot be checked exhaustively, so the test inputs are:
  - structured sets: values near 0, 1, 2, minPos, maxPos and NaR, powers
    of 2 and 10, small integers and fractions, multiples of pi/2, domain
    edges and saturation thresholds, and known exact ties (inputs whose
    exact result is a rounding midpoint);
  - "hard" inputs listed by tools/scan_hard32.c: inputs whose exact
    result lies very close to a rounding midpoint, found by scanning
    every posit32 (one-argument functions) or many random pairs;
  - pseudo-random inputs, generated identically here and in
    test/test_posit32.c.

Modes:
  gen_elementary32.py --generate [--no-scan]
      Rewrites test/elementary32_inputs.inc (the structured and hard
      inputs) and test/elementary32_expected.inc (hashes of the correct
      results of every function on all test inputs, checked by
      `make test`).  The scan needs a C compiler and takes about an hour
      on 12 cores; --no-scan keeps the hard inputs already in
      test/elementary32_inputs.inc, and --scan-cache DIR saves each scan
      job's output so that an interrupted run can resume.
  gen_elementary32.py --check test/test_posit32
      Runs `test/test_posit32 --dump NAME` for every function and lists the
      inputs where the library differs from the reference.

Requires Python 3 and gmpy2.  Neither is needed to build or test the
library.
"""

import argparse
import os
import re
import subprocess
import sys
from fractions import Fraction

import gmpy2
from gmpy2 import mpfr

PREC = 320
TIE_REL = mpfr(2) ** -200   # closer than this to a midpoint: an exact tie
HARD_REL = mpfr(2) ** -50   # closer than this to a midpoint: a hard case

N = 32
NAR = 0x80000000
MAXPOS = 0x7FFFFFFF
MINPOS = 0x00000001
MASK = 0xFFFFFFFF

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INPUTS_FILE = os.path.join(ROOT, 'test', 'elementary32_inputs.inc')
EXPECTED_FILE = os.path.join(ROOT, 'test', 'elementary32_expected.inc')


def set_context():
    ctx = gmpy2.context(precision=PREC)
    ctx.emax = gmpy2.get_emax_max()
    ctx.emin = gmpy2.get_emin_min()
    gmpy2.set_context(ctx)


set_context()

# ---------------------------------------------------------------------------
# Posit decoding.  posit_value_std is a direct reading of Section 3.3 of
# the standard; posit_parts is a faster equivalent, checked against it at
# startup.


def posit_value_std(bits, n):
    """Exact value of an n-bit posit as a Fraction, or None for NaR."""
    bits &= (1 << n) - 1
    if bits & ((1 << (n - 1)) - 1) == 0:
        return Fraction(0) if bits == 0 else None
    s = bits >> (n - 1)
    rest = [(bits >> (n - 2 - i)) & 1 for i in range(n - 1)]
    k = 0
    while k < n - 1 and rest[k] == rest[0]:
        k += 1
    r = k - 1 if rest[0] else -k
    i = k + 1
    e = 0
    for _ in range(2):
        e = 2 * e + (rest[i] if i < n - 1 else 0)
        i += 1
    m = max(0, n - 1 - i)
    f = Fraction(sum(rest[j] << (n - 2 - j) for j in range(i, n - 1)),
                 1 << m) if m else Fraction(0)
    p = (1 - 3 * s) + f
    exp = (1 - 2 * s) * (4 * r + e + s)
    return p * Fraction(2) ** exp


def posit_parts(u, n):
    """A positive n-bit posit u (0 < u < 2^(n-1)) as (F, E): value F 2^E."""
    w = n - 1
    if (u >> (w - 1)) & 1:
        k = w - ((~u) & ((1 << w) - 1)).bit_length()
        r = k - 1
    else:
        k = w - u.bit_length()
        r = -k
    nb = w - k - 1
    if nb >= 2:
        tail = u & ((1 << nb) - 1)
        e = tail >> (nb - 2)
        m = nb - 2
        f = tail & ((1 << m) - 1)
    elif nb == 1:
        e, m, f = (u & 1) << 1, 0, 0
    else:
        e, m, f = 0, 0, 0
    return (1 << m) + f, 4 * r + e - m


def pos_mpfr(u, n=N):
    F, E = posit_parts(u, n)
    return gmpy2.mul_2exp(mpfr(F), E)


def value(bits):
    """Exact value of a posit32 as a Fraction, or None for NaR."""
    bits &= MASK
    if bits == NAR:
        return None
    if bits == 0:
        return Fraction(0)
    neg = bits >> 31
    u = (-bits) & MASK if neg else bits
    F, E = posit_parts(u, N)
    v = F * Fraction(2) ** E
    return -v if neg else v


def selftest():
    import random
    rnd = random.Random(1)
    for n in (32, 33):
        for _ in range(3000):
            u = rnd.randrange(1, 1 << (n - 1))
            F, E = posit_parts(u, n)
            assert F * Fraction(2) ** E == posit_value_std(u, n), (n, hex(u))
        for u in [1, 2, 3, (1 << (n - 1)) - 1, (1 << (n - 1)) - 2,
                  1 << (n - 2)]:
            F, E = posit_parts(u, n)
            assert F * Fraction(2) ** E == posit_value_std(u, n), (n, hex(u))


def negate(bits):
    return (-bits) & MASK


MAXPOS_MPFR = pos_mpfr(MAXPOS)
MINPOS_MPFR = pos_mpfr(MINPOS)


def mid_mpfr(u):
    """The midpoint between positive posits u and u + 1: the 33-bit posit
    u followed by a 1 bit."""
    return pos_mpfr((u << 1) | 1, N + 1)


def round32(y):
    """Round y (mpfr, finite) per Section 4.1.  Returns (bits, kind) where
    kind is None, 'hard' (within HARD_REL of a midpoint) or 'tie'."""
    bits, kind, _ = round32_rel(y)
    return bits, kind


def round32_rel(y):
    """As round32, plus the relative distance to the nearest midpoint
    examined (1 if none)."""
    rel = mpfr(1)
    if y == 0:
        return 0, None, rel
    a = abs(y)
    kind = None
    if a >= MAXPOS_MPFR:
        u = MAXPOS
    elif a <= MINPOS_MPFR:
        u = MINPOS
    else:
        lo, hi = MINPOS, MAXPOS     # value(lo) <= a < value(hi)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if pos_mpfr(mid) <= a:
                lo = mid
            else:
                hi = mid
        u = lo
        if pos_mpfr(u) != a:
            v = mid_mpfr(u)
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
    return (negate(u) if y < 0 else u), kind, rel


def round_exact(q):
    """Round an exact Fraction per Section 4.1."""
    if q == 0:
        return 0
    a = abs(q)
    if a >= Fraction(2) ** 120:
        u = MAXPOS
    elif a <= value(MINPOS):
        u = MINPOS
    else:
        lo, hi = MINPOS, MAXPOS
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if value(mid) <= a:
                lo = mid
            else:
                hi = mid
        u = lo
        if value(u) != a:
            F, E = posit_parts((u << 1) | 1, N + 1)
            v = F * Fraction(2) ** E
            if a > v or (a == v and u & 1):
                u += 1
    return negate(u) if q < 0 else u


# ---------------------------------------------------------------------------
# The functions.  Each takes the exact input as a Fraction and returns an
# mpfr, the string 'nar' for a NaR result, or 0 for an exact zero.


def to_mpfr(q):
    return mpfr(q.numerator) / q.denominator


def pi():
    return gmpy2.const_pi()


def sinpi_exact(q):
    sign = 1
    if q < 0:
        q, sign = -q, -1
    a = q - 2 * (q // 2)
    if a >= 1:
        a, sign = a - 1, -sign
    if a > Fraction(1, 2):
        a = 1 - a
    if a == 0:
        return 0
    if a == Fraction(1, 2):
        return mpfr(sign)
    return sign * gmpy2.sin(pi() * to_mpfr(a))


def cospi_exact(q):
    a = abs(q)
    a = a - 2 * (a // 2)
    if a > 1:
        a = 2 - a
    sign = 1
    if a > Fraction(1, 2):
        a, sign = 1 - a, -1
    if a == Fraction(1, 2):
        return 0
    if a == 0:
        return mpfr(sign)
    return sign * gmpy2.cos(pi() * to_mpfr(a))


def tanpi_exact(q):
    sign = 1
    if q < 0:
        q, sign = -q, -1
    a = q - (q // 1)
    if a > Fraction(1, 2):
        a, sign = 1 - a, -sign
    if a == 0:
        return 0
    if a == Fraction(1, 2):
        return 'nar'
    if a == Fraction(1, 4):
        return mpfr(sign)
    return sign * gmpy2.tan(pi() * to_mpfr(a))


def m(fn):
    return lambda q: fn(to_mpfr(q))


def ln2():
    return gmpy2.log(mpfr(2))


def ln10():
    return gmpy2.log(mpfr(10))


# Beyond |x| = 2^12 every exponential is far outside the posit32 range;
# return a stand-in that rounds the same way as the exact result: BIG >=
# maxPos, TINY in (0, minPos), and -1 itself for the "minus 1" functions.
HUGE_X = Fraction(2) ** 12
BIG = mpfr(2) ** 300
TINY = mpfr(2) ** -300


def sat(fn, pos, neg):
    def f(q):
        if q > HUGE_X:
            return pos
        if q < -HUGE_X:
            return neg
        return fn(q)
    return f


def dom(cond, fn):
    return lambda q: fn(q) if cond(q) else 'nar'


FUNCTIONS = [
    ('sqrt', dom(lambda q: q >= 0, m(gmpy2.sqrt))),
    ('rsqrt', dom(lambda q: q > 0, m(gmpy2.rec_sqrt))),
    ('exp', sat(m(gmpy2.exp), BIG, TINY)),
    ('expm1', sat(m(gmpy2.expm1), BIG, mpfr(-1))),
    ('exp2', sat(m(gmpy2.exp2), BIG, TINY)),
    ('exp2m1', sat(lambda q: gmpy2.expm1(to_mpfr(q) * ln2()), BIG,
                   mpfr(-1))),
    ('exp10', sat(m(gmpy2.exp10), BIG, TINY)),
    ('exp10m1', sat(lambda q: gmpy2.expm1(to_mpfr(q) * ln10()), BIG,
                    mpfr(-1))),
    ('log', dom(lambda q: q > 0, m(gmpy2.log))),
    ('logp1', dom(lambda q: q > -1, m(gmpy2.log1p))),
    ('log2', dom(lambda q: q > 0, m(gmpy2.log2))),
    ('log2p1', dom(lambda q: q > -1,
                   lambda q: gmpy2.log1p(to_mpfr(q)) / ln2())),
    ('log10', dom(lambda q: q > 0, m(gmpy2.log10))),
    ('log10p1', dom(lambda q: q > -1,
                    lambda q: gmpy2.log1p(to_mpfr(q)) / ln10())),
    ('sin', m(gmpy2.sin)),
    ('sinpi', sinpi_exact),
    ('cos', m(gmpy2.cos)),
    ('cospi', cospi_exact),
    ('tan', m(gmpy2.tan)),
    ('tanpi', tanpi_exact),
    ('asin', dom(lambda q: abs(q) <= 1, m(gmpy2.asin))),
    ('asinpi', dom(lambda q: abs(q) <= 1,
                   lambda q: gmpy2.asin(to_mpfr(q)) / pi())),
    ('acos', dom(lambda q: abs(q) <= 1, m(gmpy2.acos))),
    ('acospi', dom(lambda q: abs(q) <= 1,
                   lambda q: gmpy2.acos(to_mpfr(q)) / pi())),
    ('atan', m(gmpy2.atan)),
    ('atanpi', lambda q: gmpy2.atan(to_mpfr(q)) / pi()),
    ('sinh', sat(m(gmpy2.sinh), BIG, -BIG)),
    ('cosh', sat(m(gmpy2.cosh), BIG, BIG)),
    ('tanh', m(gmpy2.tanh)),
    ('asinh', m(gmpy2.asinh)),
    ('acosh', dom(lambda q: q >= 1, m(gmpy2.acosh))),
    ('atanh', dom(lambda q: abs(q) < 1, m(gmpy2.atanh))),
]


def finish(y):
    """Round a reference result: 'nar', 0, or a finite nonzero mpfr."""
    if isinstance(y, str):
        return NAR, None
    if not isinstance(y, mpfr):
        y = mpfr(y)
    if not gmpy2.is_finite(y):
        raise RuntimeError(f'reference gave {y}')
    return round32(y)


def ref_hypot(a, b):
    x, y = value(a), value(b)
    if x is None or y is None:
        return 'nar'
    return gmpy2.hypot(to_mpfr(x), to_mpfr(y))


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
    ax = to_mpfr(abs(x))
    t = to_mpfr(y) * gmpy2.log2(ax)
    if t > 200:
        r = BIG
    elif t < -200:
        r = TINY
    else:
        r = ax ** to_mpfr(y)
    if x < 0 and y.numerator % 2:
        r = -r
    return r


def ref_atan2(a, b):
    """Standard order: the angle of a + ib."""
    x, y = value(a), value(b)
    if x is None or y is None or (x == 0 and y == 0):
        return 'nar'
    return gmpy2.atan2(to_mpfr(y), to_mpfr(x))


def ref_atan2pi(a, b):
    r = ref_atan2(a, b)
    return r if isinstance(r, str) else r / pi()


def ref_fmm(a, b, c):
    x, y, z = value(a), value(b), value(c)
    if x is None or y is None or z is None:
        return 'nar'
    p = x * y * z
    return 0 if p == 0 else to_mpfr(p)


def ref_compoundn(a, n):
    x = value(a)
    if x is None:
        return 'nar'
    if n == 0:
        return mpfr(1)
    base = 1 + x
    if base == 0:
        return 0 if n > 0 else 'nar'
    mb = to_mpfr(abs(base))
    t = n * gmpy2.log2(mb)
    if t > 200:
        r = BIG
    elif t < -200:
        r = TINY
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
    r = gmpy2.root(to_mpfr(abs(x)), abs(n))
    if n < 0:
        r = 1 / r
    return -r if x < 0 else r


# ---------------------------------------------------------------------------
# Test inputs.  The random parts are generated identically in
# test/test_posit32.c; the structured and hard parts are written to
# test/elementary32_inputs.inc.

class SplitMix64:
    def __init__(self, seed):
        self.state = seed

    def next(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)


N_RANDOM_ONE = 1 << 15      # each of two kinds
N_RANDOM_PAIRS = 1 << 16    # each of two kinds
N_RANDOM_TRIPLES = 1 << 17
N_RANDOM_INT = 1 << 16
LLONG_MAX = (1 << 63) - 1
LLONG_MIN = -(1 << 63)
N_SPECIALS = list(range(-40, 41)) + [
    100, -100, 1000, -1000, 12345, -12345, 65537, -65537, 1 << 20,
    -(1 << 20), (1 << 31) - 1, -((1 << 31) - 1), 1 << 31, -(1 << 31),
    (1 << 40) + 1, -((1 << 40) + 1), (1 << 53) + 1, -((1 << 53) + 1),
    1 << 62, -(1 << 62), LLONG_MAX, LLONG_MIN, -LLONG_MAX]


def moderate(r):
    """A posit32 in [1/16, 16) with a random sign, from 64 random bits."""
    p = 0x20000000 + (r & 0xFFFFFFFF) % 0x40000000
    return negate(p) if (r >> 40) & 1 else p


def random_one():
    rng = SplitMix64(0x0BADC0FFEE0DDF00)
    out = []
    for _ in range(N_RANDOM_ONE):
        out.append(rng.next() & MASK)
    for _ in range(N_RANDOM_ONE):
        out.append(moderate(rng.next()))
    return out


def random_pairs():
    rng = SplitMix64(0x0123456789ABCDEF)
    out = []
    for _ in range(N_RANDOM_PAIRS):
        r = rng.next()
        out.append((r & MASK, r >> 32))
    for _ in range(N_RANDOM_PAIRS):
        r1, r2 = rng.next(), rng.next()
        out.append((r1 & MASK, moderate(r2)))
    return out


def random_triples():
    rng = SplitMix64(0xFEDCBA9876543210)
    out = []
    for _ in range(N_RANDOM_TRIPLES):
        r1, r2 = rng.next(), rng.next()
        out.append((r1 & MASK, r1 >> 32, r2 & MASK))
    return out


def random_ints():
    rng = SplitMix64(0x5DEECE66D)
    out = []
    for _ in range(N_RANDOM_INT):
        r1, r2 = rng.next(), rng.next()
        n = r2 >> (1 + ((r1 >> 32) & 0xFFFF) % 63)
        if (r1 >> 50) & 1:
            n = -n
        out.append((r1 & MASK, n))
    return out


def P(q):
    """The posit32 nearest the rational q."""
    return round_exact(Fraction(q))


def with_neighbors(ps, k=2):
    out = set()
    for p in ps:
        for d in range(-k, k + 1):
            out.add((p + d) & MASK)
    return out


def structured_one():
    s = set()
    anchors = [0, MAXPOS, 0x40000000, 0x38000000, 0x48000000, NAR]
    for a in anchors:
        for d in range(-300, 301):
            s.add((a + d) & MASK)
            s.add(negate((a + d) & MASK))
    pw = [P(Fraction(2) ** k) for k in range(-122, 123)]
    s |= with_neighbors(pw)
    s |= {negate(p) for p in with_neighbors(pw)}
    for i in range(-2000, 2001):
        s.add(P(i))
    for i in range(-500, 501):
        s.add(P(Fraction(i, 2)))
        s.add(P(Fraction(i, 16)))
        s.add(P(Fraction(i, 1024)))
    for k in range(-40, 41):
        p = P(Fraction(10) ** k)
        s |= with_neighbors([p, negate(p)], 1)
    pi_q = Fraction(*gmpy2.const_pi(400).as_integer_ratio())
    for k in range(1, 1501):
        p = P(k * pi_q / 2)
        s |= with_neighbors([p, negate(p)], 1)
    for k in range(1, 200):   # large multiples, for the argument reduction
        p = P(Fraction(k) ** 9 * pi_q / 4)
        s |= with_neighbors([p, negate(p)], 1)
    edges = [Fraction(1), Fraction(1, 2), Fraction(1, 4), Fraction(3, 4)]
    for th in [83.177661667, 83.5, 41.58883, 120, 36.12359948, 84, 40,
               50, 45, 0.5, 0.25, 0.78, 1000, 22, 10.4]:
        edges.append(Fraction(th))
    for e in edges:
        p = P(e)
        s |= with_neighbors([p, negate(p)], 3)
    return s


def frac_bits(s):
    """Fraction bits of a posit32 at scale s, or None where exponent bits
    are truncated (the extreme regimes)."""
    r = s // 4
    L = r + 2 if r >= 0 else 1 - r
    if 31 - L < 2:
        return None
    return 31 - L - 2


def is_tie(v):
    """Is the positive rational v exactly a posit32 rounding midpoint?"""
    if v.denominator & (v.denominator - 1):
        return False                       # not dyadic
    if v >= Fraction(2) ** 121 or v <= Fraction(2) ** -121:
        return False
    num, den = v.numerator, v.denominator
    s = num.bit_length() - den.bit_length()
    if Fraction(2) ** s > v:
        s -= 1
    fb = frac_bits(s)
    odd = num >> ((num & -num).bit_length() - 1)
    if fb is not None and odd.bit_length() != fb + 2:
        return False                       # a posit, or not on the grid
    if odd.bit_length() > 31:
        return False
    return round32(to_mpfr(v))[1] == 'tie'


def pow_ties():
    """Pairs (a, b) where a^b is exactly a posit32 midpoint."""
    out = set()
    for B in range(3, 4096, 2):
        for k in range(-6, 7):
            a = Fraction(B) * Fraction(2) ** k
            pa = P(a)
            if value(pa) != a:
                continue
            for n in range(2, 40):
                if B ** n > 1 << 31:
                    break
                if is_tie(a ** n):
                    out.add((pa, P(n)))
                    if n % 2:
                        out.add((negate(pa), P(n)))
                    if k % 2 == 0 and n % 2 and value(P(a * a)) == a * a:
                        out.add((P(a * a), P(Fraction(n, 2))))
    for j in range(-125, 126):                 # powers of 2
        for n in (-3, -2, -1, 2, 3):
            a = Fraction(2) ** j
            if value(P(a)) == a and is_tie(a ** n):
                out.add((P(a), P(n)))
    return out


def compound_ties():
    """(x, n) where (1 + x)^n is exactly a posit32 midpoint."""
    out = set()
    for B in range(3, 4096, 2):
        for k in range(-8, 9):
            base = Fraction(B) * Fraction(2) ** k
            for sgn in (1, -1):
                x = sgn * base - 1
                px = P(x)
                if value(px) != x:
                    continue
                for n in range(1, 40):
                    if B ** n > 1 << 31:
                        break
                    if is_tie(base ** n):
                        out.add((px, n))
    return out


PAIR_SPECIAL_Q = [0, 1, -1, Fraction(1, 2), -Fraction(1, 2), 2, -2, 3, -3,
                  10, -10, Fraction(1, 10), 7.5, -7.5, Fraction(2) ** 60,
                  Fraction(2) ** -60, -Fraction(2) ** 60, Fraction(1, 3),
                  100, Fraction(2) ** 100, Fraction(2) ** -100]


def structured_pairs():
    sp = {0, MINPOS, MINPOS + 1, MAXPOS, MAXPOS - 1, NAR, 0x40000001,
          0x3FFFFFFF}
    sp |= {P(q) for q in PAIR_SPECIAL_Q}
    sp |= {negate(p) for p in sp}
    sp |= {P(Fraction(*gmpy2.const_pi(200).as_integer_ratio()))}
    sp = sorted(sp)
    out = [(a, b) for a in sp for b in sp]
    # atan2 near the small-angle threshold (scales differing by about 30)
    for d in range(-33, -26):
        for f in (1, Fraction(3, 2), Fraction(7, 4)):
            y = P(f * Fraction(2) ** d)
            for x in (P(1), P(Fraction(5, 4)), P(-1)):
                out.append((x, y))
                out.append((x, negate(y)))
    return out


def structured_triples():
    t = [0, MINPOS, MINPOS + 1, MAXPOS - 1, MAXPOS, NAR, negate(MINPOS),
         negate(MAXPOS), 0x40000000, negate(0x40000000), 0x40000001,
         0x3FFFFFFF, 0x20000000, 0x60000000, 0x55555555, 0x2AAAAAAA,
         0x12345678, 0x70000000]
    return [(a, b, c) for a in t for b in t for c in t]


def structured_ints():
    xs = {0, MINPOS, MAXPOS, NAR, 0x40000000, 0x40000001, 0x3FFFFFFF,
          0x38000000, 0x48000000}
    for k in range(-120, 121, 7):
        xs.add(P(Fraction(2) ** k))
    for q in [3, 10, Fraction(1, 3), Fraction(-1, 2), -2, -3, Fraction(-3, 2),
              7, 1000, Fraction(1, 1024), Fraction(2) ** -27,
              -Fraction(2) ** -27, Fraction(1, 7)]:
        xs.add(P(q))
    xs |= {negate(x) for x in xs}
    xs = sorted(xs)
    return [(x, n) for n in N_SPECIALS for x in xs]


# ---------------------------------------------------------------------------
# The inputs file.

def write_inputs(one, pairs, ints, hard_one):
    with open(INPUTS_FILE, 'w') as f:
        f.write(HEADER)
        f.write("""
   Structured and hard test inputs for the posit32 functions of Sections
   5.5 to 5.8.  The test also runs pseudo-random inputs generated by the
   same code in tools/gen_elementary32.py and test/test_posit32.c.  */

/* Every one-argument function runs on these.  */
static const uint32_t elem32_one[] = {
""")
        for i in range(0, len(one), 6):
            f.write('  ' + ', '.join(f'0x{v:08X}' for v in one[i:i + 6])
                    + ',\n')
        f.write('};\n\n/* Hard inputs per function: a name, then inputs. '
                ' Ends with a NULL name.  */\n')
        for name, _ in FUNCTIONS:
            vals = sorted(hard_one.get(name, []))
            f.write(f'static const uint32_t elem32_hard_{name}[] = {{\n')
            if not vals:
                f.write('  0x00000000, /* placeholder */\n')
            for i in range(0, len(vals), 6):
                f.write('  ' + ', '.join(f'0x{v:08X}' for v in vals[i:i + 6])
                        + ',\n')
            f.write('};\n')
        f.write('\n/* Pairs for hypot, pow, atan2 and atan2pi.  */\n')
        f.write('static const uint32_t elem32_pairs[][2] = {\n')
        for a, b in pairs:
            f.write(f'  {{ 0x{a:08X}, 0x{b:08X} }},\n')
        f.write('};\n\n/* (x, n) for compoundn and rootn.  */\n')
        f.write('static const struct { uint32_t x; long long n; } '
                'elem32_ints[] = {\n')
        for x, n in ints:
            nn = 'LLONG_MIN' if n == LLONG_MIN else f'{n}LL'
            f.write(f'  {{ 0x{x:08X}, {nn} }},\n')
        f.write('};\n')
    print('wrote', INPUTS_FILE)


def read_inputs():
    """(one, hard_one, pairs, ints) from the inputs file."""
    text = open(INPUTS_FILE).read()

    def block(name):
        m_ = re.search(r'static const [^\n]*\b' + re.escape(name)
                       + r'\[\][^{]*\{\n(.*?)\n\};', text, re.S)
        return m_.group(1)

    one = [int(t, 16) for t in re.findall(r'0x[0-9A-F]{8}',
                                          block('elem32_one'))]
    hard_one = {}
    for name, _ in FUNCTIONS:
        b = block(f'elem32_hard_{name}')
        hard_one[name] = ([] if 'placeholder' in b else
                          [int(t, 16) for t in re.findall(r'0x[0-9A-F]{8}', b)])
    pairs = [(int(a, 16), int(b, 16)) for a, b in re.findall(
        r'\{ (0x[0-9A-F]{8}), (0x[0-9A-F]{8}) \}', block('elem32_pairs'))]
    ints = []
    for x, n in re.findall(r'\{ (0x[0-9A-F]{8}), (\S+?) \}',
                           block('elem32_ints')):
        ints.append((int(x, 16), LLONG_MIN if n == 'LLONG_MIN'
                     else int(n[:-2])))
    return one, hard_one, pairs, ints


# ---------------------------------------------------------------------------

def ref_one(name):
    return dict(FUNCTIONS)[name]


ALL = ([(name, 'one') for name, _ in FUNCTIONS] + [
    ('hypot', 'pair'), ('pow', 'pair'), ('atan2', 'pair'),
    ('atan2pi', 'pair'), ('fmm', 'triple'), ('compoundn', 'int'),
    ('rootn', 'int')])
REF2 = {'hypot': ref_hypot, 'pow': ref_pow, 'atan2': ref_atan2,
        'atan2pi': ref_atan2pi, 'fmm': ref_fmm, 'compoundn': ref_compoundn,
        'rootn': ref_rootn}

_INPUTS = None


def inputs():
    global _INPUTS
    if _INPUTS is None:
        _INPUTS = read_inputs()
    return _INPUTS


def cases_for(name, kind):
    one, hard_one, pairs, ints = inputs()
    if kind == 'one':
        return [(v,) for v in one + hard_one[name] + random_one()]
    if kind == 'pair':
        return pairs + random_pairs()
    if kind == 'triple':
        return structured_triples() + random_triples()
    return ints + random_ints()


def evaluate(name, kind, case):
    if kind == 'one':
        x = value(case[0])
        if x is None:
            return NAR, None
        return finish(ref_one(name)(x))
    if kind == 'triple':
        x, y, z = (value(c) for c in case)
        if x is None or y is None or z is None:
            return NAR, None
        return round_exact(x * y * z), None
    return finish(REF2[name](*case))


def evaluate_chunk(job):
    name, kind, start, stop = job
    set_context()
    cases = cases_for(name, kind)[start:stop]
    return name, start, [evaluate(name, kind, c)[0] for c in cases]


def pool():
    import multiprocessing
    ctx = multiprocessing.get_context(
        'fork' if 'fork' in multiprocessing.get_all_start_methods() else None)
    return ctx.Pool()


def compute(names):
    kinds = dict(ALL)
    jobs = []
    for name in names:
        n = len(cases_for(name, kinds[name]))
        step = max(1, n // 64)
        jobs += [(name, kinds[name], i, min(n, i + step))
                 for i in range(0, n, step)]
    parts = {}
    with pool() as p:
        for name, start, out in p.imap_unordered(evaluate_chunk, jobs,
                                                 chunksize=1):
            parts.setdefault(name, []).append((start, out))
    return {name: [r for _, out in sorted(parts[name]) for r in out]
            for name in names}


def fnv1a64(values):
    h = 0xCBF29CE484222325
    for v in values:
        for sh in (0, 8, 16, 24):
            h ^= (v >> sh) & 0xFF
            h = (h * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return h


# ---------------------------------------------------------------------------
# Hard inputs.  One-argument functions: scan all 2^32 posits with
# tools/scan_hard32.c (long double approximations).  pow, atan2, atan2pi,
# compoundn and rootn: scan pseudo-random inputs.  Candidates are then
# confirmed with MPFR, and at most MAX_HARD of the closest are kept per
# function.

MAX_HARD = 1024
SCAN_PAIRS = 1 << 27      # per two-argument function
SCAN_INTS = 1 << 26       # per integer-argument function


def build_scanner():
    exe = os.path.join(ROOT, 'tools', 'scan_hard32')
    cc = os.environ.get('CC', 'cc')
    subprocess.run([cc, '-std=c11', '-O2', '-o', exe,
                    os.path.join(ROOT, 'tools', 'scan_hard32.c'), '-lm'],
                   check=True)
    return exe


SCAN_CACHE = None   # directory for scan results (--scan-cache)


def scan_job(job):
    exe, name, a1, a2 = job
    cache = (os.path.join(SCAN_CACHE, f'{name}_{a1:X}_{a2:X}.txt')
             if SCAN_CACHE else None)
    if cache and os.path.exists(cache):
        out = open(cache).read()
    else:
        out = subprocess.run([exe, name, f'{a1:X}', f'{a2:X}'], check=True,
                             capture_output=True, text=True).stdout
        if cache:
            with open(cache + '.tmp', 'w') as f:
                f.write(out)
            os.replace(cache + '.tmp', cache)
    cases = []
    for line in out.splitlines():
        t = line.split()
        if name in ('compoundn', 'rootn'):
            cases.append((int(t[0], 16), int(t[1])))
        elif len(t) == 2:
            cases.append((int(t[0], 16), int(t[1], 16)))
        else:
            cases.append((int(t[0], 16),))
    return name, cases


def verify_job(job):
    name, cases = job
    set_context()
    keep = []
    for case in cases:
        if len(case) == 1:
            v = value(case[0])
            if v is None:
                continue
            y = ref_one(name)(v)
        else:
            y = REF2[name](*case)
        if isinstance(y, str) or y == 0:
            continue
        _, kind, rel = round32_rel(mpfr(y))
        if kind:
            keep.append((rel, case))
    return name, keep


SCAN2 = ['pow', 'atan2', 'atan2pi', 'compoundn', 'rootn']


def scan_hard():
    """{name: [case, ...]} for every function scanned."""
    exe = build_scanner()
    jobs = []
    step = 1 << 26
    for name, _ in FUNCTIONS:
        jobs += [(exe, name, a, a + step - 1) for a in range(0, 1 << 32, step)]
    for i, name in enumerate(SCAN2):
        total = SCAN_INTS if name in ('compoundn', 'rootn') else SCAN_PAIRS
        per = total // 16
        jobs += [(exe, name, 0x1000 * (i + 1) + j, per) for j in range(16)]
    cand = {}
    with pool() as p:
        for i, (name, cases) in enumerate(
                p.imap_unordered(scan_job, jobs, chunksize=1)):
            cand.setdefault(name, []).extend(cases)
            if (i + 1) % 64 == 0:
                print(f'scan: {i + 1} of {len(jobs)} jobs done', flush=True)
    os.remove(exe)
    vjobs = [(name, cs[i:i + 500]) for name, cs in cand.items()
             for i in range(0, len(cs), 500)]
    found = {}
    with pool() as p:
        for name, keep in p.imap_unordered(verify_job, vjobs, chunksize=1):
            found.setdefault(name, []).extend(keep)
    hard = {}
    for name in [n for n, _ in FUNCTIONS] + SCAN2:
        ks = sorted(found.get(name, []))
        hard[name] = sorted({c for _, c in ks[:MAX_HARD]})
        print(f'{name}: {len(cand.get(name, []))} scan candidates, '
              f'{len(ks)} within 2^-50 of a midpoint, kept {len(hard[name])}')
    return hard


# ---------------------------------------------------------------------------

HEADER = """/* Generated by tools/gen_elementary32.py --generate.  Do not edit.
"""


def write_expected(results):
    with open(EXPECTED_FILE, 'w') as f:
        f.write(HEADER)
        f.write("""
   FNV-1a 64-bit hash of the correctly rounded results of each posit32
   function over its test inputs (each result as four bytes, low byte
   first).  */
""")
        for name, _ in ALL:
            f.write(f'{{ "{name}", UINT64_C(0x{fnv1a64(results[name]):016X})'
                    ' },\n')
    print('wrote', EXPECTED_FILE)


def describe(kind, case):
    if kind == 'int':
        return f'0x{case[0]:08X}, {case[1]}'
    return ', '.join(f'0x{c:08X}' for c in case)


def check(binary):
    names = [name for name, _ in ALL]
    results = compute(names)
    kinds = dict(ALL)
    bad = 0
    for name in names:
        want = results[name]
        data = subprocess.run([binary, '--dump', name], check=True,
                              capture_output=True).stdout
        got = [int.from_bytes(data[i:i + 4], 'little')
               for i in range(0, len(data), 4)]
        if len(got) != len(want):
            print(f'{name}: dump has {len(got)} results, expected {len(want)}')
            bad += 1
            continue
        cases = cases_for(name, kinds[name])
        nbad = 0
        for case, g, w in zip(cases, got, want):
            if g != w:
                nbad += 1
                if nbad <= 10:
                    print(f'p32_{name}({describe(kinds[name], case)}) = '
                          f'0x{g:08X}, expected 0x{w:08X}')
        if nbad:
            print(f'{name}: {nbad} mismatches of {len(want)}')
        bad += nbad
    print('total mismatches:', bad)
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--generate', action='store_true')
    g.add_argument('--check', metavar='TEST_BINARY')
    ap.add_argument('--no-scan', action='store_true')
    ap.add_argument('--scan-cache', metavar='DIR',
                    help='keep each scan job\'s output in DIR and reuse it, '
                    'so that an interrupted --generate can resume')
    args = ap.parse_args()
    global SCAN_CACHE
    if args.scan_cache:
        os.makedirs(args.scan_cache, exist_ok=True)
        SCAN_CACHE = args.scan_cache
    selftest()
    if args.check:
        sys.exit(check(args.check))
    if args.no_scan:
        if os.path.exists(INPUTS_FILE):
            _, hard_one, old_pairs, old_ints = read_inputs()
        else:
            hard_one, old_pairs, old_ints = {}, [], []
    else:
        hard = scan_hard()
        hard_one = {name: [c[0] for c in hard[name]] for name, _ in FUNCTIONS}
    one = sorted(structured_one())
    pairs = structured_pairs() + sorted(pow_ties())
    ints = structured_ints() + sorted(compound_ties())
    if args.no_scan:
        # keep the scanned pairs and (x, n) inputs already in the file
        seen_p, seen_i = set(pairs), set(ints)
        pairs += [c for c in old_pairs if c not in seen_p]
        ints += [c for c in old_ints if c not in seen_i]
    else:
        seen_p, seen_i = set(pairs), set(ints)
        for name in ('pow', 'atan2', 'atan2pi'):
            for c in hard[name]:
                if c not in seen_p:
                    pairs.append(c)
                    seen_p.add(c)
        for name in ('compoundn', 'rootn'):
            for c in hard[name]:
                if c not in seen_i:
                    ints.append(c)
                    seen_i.add(c)
    write_inputs(one, pairs, ints, hard_one)
    global _INPUTS
    _INPUTS = None
    results = compute([name for name, _ in ALL])
    write_expected(results)


if __name__ == '__main__':
    main()
