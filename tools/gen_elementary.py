#!/usr/bin/env python3
"""Reference values for the posit16 functions of Sections 5.5 to 5.8.

Computes correctly rounded results with MPFR (through gmpy2) at 320 bits,
rounding to posit16 with the Section 4.1 rule.  Nothing here uses posit.c,
the C math library or IEEE doubles, except the candidate scan below.

posit.c evaluates the one-argument functions, pow, atan2 and atan2pi in
double precision and rounds the double to posit16.  That can only go wrong
when the exact result lies extremely close to a rounding midpoint.  This
script finds every input whose exact result is within a relative distance
of 2^-40 of a midpoint (including exact ties), and posit.c takes those
results from tables.  For the one-argument functions it checks all 65,536
inputs directly.  For pow, atan2 and atan2pi it first runs
tools/scan_hard2.c over all 2^32 input pairs to list every pair whose
double approximation is within 2^-36 of a midpoint, then checks those
candidates with MPFR.

Modes:
  gen_elementary.py --generate
      Rewrites posit16_elementary.inc (the tables),
      test/elementary_pairs.inc (the table inputs of pow, atan2 and atan2pi,
      added to the test inputs) and test/elementary_expected.inc (hashes of
      the correct results of every function on the test inputs, checked by
      `make test`).  Needs a C
      compiler for the scan, which takes a few minutes.
  gen_elementary.py --check test/test_posit
      Runs `test/test_posit --dump NAME` for every function and lists the
      inputs where the library differs from the reference.

The test inputs are: all 65,536 posits for one-argument functions; for the
others, structured and pseudo-random sets defined identically here and in
test/test_posit.c.

Requires Python 3 and gmpy2 (pip install gmpy2).  Neither is needed to
build or test the library.
"""

import argparse
import bisect
import os
import subprocess
import sys
from fractions import Fraction

import gmpy2
from gmpy2 import mpfr

PREC = 320
TIE_REL = mpfr(2) ** -200   # closer than this to a midpoint: an exact tie
HARD_REL = mpfr(2) ** -40   # closer than this to a midpoint: a hard case

NAR = 0x8000
MAXPOS = 0x7FFF
MINPOS = 0x0001

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def set_context():
    ctx = gmpy2.context(precision=PREC)
    ctx.emax = gmpy2.get_emax_max()
    ctx.emin = gmpy2.get_emin_min()
    gmpy2.set_context(ctx)


set_context()

# ---------------------------------------------------------------------------
# Posit decoding, straight from Section 3.3 of the 2022 standard.


def posit_value(bits, n):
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
    f = Fraction(sum(rest[j] << (n - 2 - j) for j in range(i, n - 1)), 1 << m) \
        if m else Fraction(0)
    p = (1 - 3 * s) + f
    exp = (1 - 2 * s) * (4 * r + e + s)
    return p * Fraction(2) ** exp


POS_VALS = [posit_value(b, 16) for b in range(0x8000)]   # 0 .. maxPos
POS_MPFR = [mpfr(v.numerator) / v.denominator for v in POS_VALS]
MID_MPFR = [None] + [
    mpfr(m.numerator) / m.denominator
    for m in (posit_value((u << 1) | 1, 17) for u in range(1, 0x7FFF))
]


def negate(bits):
    return (-bits) & 0xFFFF


def round16(y):
    """Round y (mpfr, finite) per Section 4.1.  Returns (bits, kind) where
    kind is None, 'hard' or 'tie'."""
    if y == 0:
        return 0, None
    a = abs(y)
    kind = None
    if a >= POS_MPFR[MAXPOS]:
        u = MAXPOS
    elif a <= POS_MPFR[MINPOS]:
        u = MINPOS
    else:
        u = bisect.bisect_right(POS_MPFR, a) - 1
        if POS_MPFR[u] != a:
            v = MID_MPFR[u]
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
    return (negate(u) if y < 0 else u), kind


# ---------------------------------------------------------------------------
# The functions.  Each takes the exact input as a Fraction and returns an
# mpfr, the string 'nar' for a NaR result, or 0 for an exact zero.


def to_mpfr(q):
    return mpfr(q.numerator) / q.denominator


def pi():
    return gmpy2.const_pi()


def sinpi_exact(q):
    """sin(pi*q) with the reduction done in exact rational arithmetic."""
    sign = 1
    if q < 0:
        q, sign = -q, -1
    a = q - 2 * (q // 2)            # [0, 2)
    if a >= 1:
        a, sign = a - 1, -sign      # [0, 1)
    if a > Fraction(1, 2):
        a = 1 - a                   # [0, 1/2]
    if a == 0:
        return 0
    if a == Fraction(1, 2):
        return mpfr(sign)
    return sign * gmpy2.sin(pi() * to_mpfr(a))


def cospi_exact(q):
    a = abs(q)
    a = a - 2 * (a // 2)            # [0, 2)
    if a > 1:
        a = 2 - a                   # [0, 1]
    sign = 1
    if a > Fraction(1, 2):
        a, sign = 1 - a, -1         # [0, 1/2]
    if a == Fraction(1, 2):
        return 0
    if a == 0:
        return mpfr(sign)
    return sign * gmpy2.cos(pi() * to_mpfr(a))


def tanpi_exact(q):
    sign = 1
    if q < 0:
        q, sign = -q, -1
    a = q - (q // 1)                # [0, 1)
    if a > Fraction(1, 2):
        a, sign = 1 - a, -sign      # [0, 1/2]
    if a == 0:
        return 0
    if a == Fraction(1, 2):
        return 'nar'                # pole
    if a == Fraction(1, 4):
        return mpfr(sign)
    return sign * gmpy2.tan(pi() * to_mpfr(a))


def m(fn):
    return lambda q: fn(to_mpfr(q))


def ln2():
    return gmpy2.log(mpfr(2))


def ln10():
    return gmpy2.log(mpfr(10))


# MPFR's exponent range (about 2^30 here) cannot hold e^x for huge |x|.
# Beyond |x| = 2^20 every one of these functions is far outside the posit16
# range, so return a stand-in value that rounds the same way as the exact
# result: BIG >= maxPos, TINY in (0, minPos), and for the "minus 1"
# functions -1 itself (the exact value is in (-1, -1 + 2^-1000000), and -1
# is a posit with no midpoint that close).
HUGE_X = Fraction(2) ** 20
BIG = mpfr(2) ** 100
TINY = mpfr(2) ** -100


def sat(fn, pos, neg):
    def f(q):
        if q > HUGE_X:
            return pos
        if q < -HUGE_X:
            return neg
        return fn(q)
    return f


def dom(cond, fn):
    """NaR outside the domain given by cond(q)."""
    return lambda q: fn(q) if cond(q) else 'nar'


ONE = Fraction(1)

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
FN_BY_NAME = dict(FUNCTIONS)


def value(bits):
    """Exact value of a posit16 as a Fraction, or None for NaR."""
    if bits == NAR:
        return None
    return POS_VALS[bits] if bits < 0x8000 else -POS_VALS[negate(bits)]


def finish(y):
    """Round a reference result: 'nar', 0, or a finite nonzero mpfr."""
    if isinstance(y, str):
        return NAR, None
    if not isinstance(y, mpfr):
        y = mpfr(y)
    if not gmpy2.is_finite(y):
        raise RuntimeError(f'reference gave {y}')
    return round16(y)


# ---------------------------------------------------------------------------
# Sections 5.6 to 5.8.  Each reference takes posit16 bit patterns (and an
# integer n) and returns what finish() accepts.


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
        return 'nar'                       # complex
    ax = to_mpfr(abs(x))
    t = to_mpfr(y) * gmpy2.log2(ax)        # log2 of the magnitude
    if t > 60:
        r = BIG
    elif t < -60:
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
    if abs(n) <= 64:
        r = mb ** n
    else:
        t = n * gmpy2.log(mb)
        r = BIG if t > 41 else TINY if t < -41 else gmpy2.exp(t)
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
# Test input sets.  test/test_posit.c builds exactly the same lists.

class SplitMix64:
    def __init__(self, seed):
        self.state = seed

    def next(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)


PAIR_SPECIALS = [0x0001, 0x0002, 0x0003, 0x7FFD, 0x7FFE, 0x7FFF, 0x3FFF,
                 0x4000, 0x4001, 0x3800, 0x4800, 0x5000, 0x8000, 0x8001,
                 0x8002, 0xBFFF, 0xC000, 0xC001, 0xFFFD, 0xFFFE, 0xFFFF]
N_RANDOM_PAIRS = 1 << 20
TRIPLE_SPECIALS = [0x0000, 0x0001, 0x0002, 0x7FFE, 0x7FFF, 0x8000, 0x8001,
                   0xFFFF, 0x4000, 0xC000, 0x4001, 0x3FFF, 0x2000, 0x6000,
                   0x5555, 0x2AAA, 0x1234, 0x7000]
N_RANDOM_TRIPLES = 1 << 20
LLONG_MAX = (1 << 63) - 1
LLONG_MIN = -(1 << 63)
N_SPECIALS = list(range(-64, 65)) + [
    100, -100, 1000, -1000, 12345, -12345, 65537, -65537, 1 << 20,
    -(1 << 20), (1 << 31) - 1, -((1 << 31) - 1), 1 << 31, -(1 << 31),
    (1 << 40) + 1, -((1 << 40) + 1), (1 << 53) + 1, -((1 << 53) + 1),
    1 << 62, -(1 << 62), LLONG_MAX, LLONG_MIN, -LLONG_MAX]
N_RANDOM_INT = 1 << 18


def pair_cases():
    marked = set(range(0, 0x10000, 257)) | set(PAIR_SPECIALS)
    s = sorted(marked)
    cases = [(a, b) for a in s for b in s]
    rng = SplitMix64(0x0123456789ABCDEF)
    for _ in range(N_RANDOM_PAIRS):
        r = rng.next()
        cases.append((r & 0xFFFF, (r >> 16) & 0xFFFF))
    for _ in range(N_RANDOM_PAIRS):
        r = rng.next()
        m = 0x3000 + ((r >> 16) & 0xFFFF) % 0x2800   # about 0.25 .. 2^8
        cases.append((r & 0xFFFF, negate(m) if (r >> 40) & 1 else m))
    return cases + read_pairs_file()


PAIRS_FILE = os.path.join(ROOT, 'test', 'elementary_pairs.inc')


def read_pairs_file():
    """The pairs in test/elementary_pairs.inc (every table entry of pow,
    atan2 and atan2pi, so that the tests reach each one)."""
    out = []
    with open(PAIRS_FILE) as f:
        for line in f:
            line = line.strip()
            if line.startswith('{ 0x'):
                a, b = line.strip('{},').split(',')
                out.append((int(a, 16), int(b, 16)))
    return out


def write_pairs_file(hard2):
    pairs = sorted({(a, b) for name in SCANNED for a, b, _ in hard2[name]})
    with open(PAIRS_FILE, 'w') as f:
        f.write(HEADER)
        f.write("""
   Every input pair in the pow, atan2 and atan2pi tables of
   posit16_elementary.inc, after a first entry that keeps the list nonempty.
   They are appended to the test inputs of the two-argument functions.  */
""")
        f.write('{ 0x4000, 0x4000 },\n')
        for a, b in pairs:
            f.write(f'{{ 0x{a:04X}, 0x{b:04X} }},\n')
    print('wrote', PAIRS_FILE)


def triple_cases():
    t = TRIPLE_SPECIALS
    cases = [(a, b, c) for a in t for b in t for c in t]
    rng = SplitMix64(0xFEDCBA9876543210)
    for _ in range(N_RANDOM_TRIPLES):
        r = rng.next()
        cases.append((r & 0xFFFF, (r >> 16) & 0xFFFF, (r >> 32) & 0xFFFF))
    return cases


def int_cases():
    cases = [(x, n) for n in N_SPECIALS for x in range(0x10000)]
    rng = SplitMix64(0x5DEECE66D)
    for _ in range(N_RANDOM_INT):
        r1, r2 = rng.next(), rng.next()
        n = r2 >> (1 + ((r1 >> 16) & 0xFFFF) % 63)    # 0 <= n < 2^63
        if (r1 >> 22) & 1:
            n = -n
        cases.append((r1 & 0xFFFF, n))
    return cases


# name, kind, reference.  The order is the order of the hashes in
# test/elementary_expected.inc.
ALL = ([(name, 'one', fn) for name, fn in FUNCTIONS] + [
    ('hypot', 'pair', ref_hypot),
    ('pow', 'pair', ref_pow),
    ('atan2', 'pair', ref_atan2),
    ('atan2pi', 'pair', ref_atan2pi),
    ('fmm', 'triple', ref_fmm),
    ('compoundn', 'int', ref_compoundn),
    ('rootn', 'int', ref_rootn),
])
ALL_BY_NAME = {name: (kind, fn) for name, kind, fn in ALL}
SCANNED = ['pow', 'atan2', 'atan2pi']

_CASES = {}


def cases_for(kind):
    if kind not in _CASES:
        _CASES[kind] = {
            'one': lambda: [(b,) for b in range(0x10000)],
            'pair': pair_cases,
            'triple': triple_cases,
            'int': int_cases,
        }[kind]()
    return _CASES[kind]


def eval_one_arg(bits, fn):
    if bits == NAR:
        return NAR, None
    return finish(fn(value(bits)))


def evaluate_chunk(job):
    """Results for cases[start:stop] of one function."""
    name, start, stop = job
    set_context()
    kind, fn = ALL_BY_NAME[name]
    cases = cases_for(kind)[start:stop]
    out, hard, ties = [], [], []
    for case in cases:
        if kind == 'one':
            r, k = eval_one_arg(case[0], fn)
        else:
            r, k = finish(fn(*case))
        out.append(r)
        if kind == 'one' and k:
            hard.append((case[0], r))
            if k == 'tie':
                ties.append(case[0])
    return name, start, out, hard, ties


def pool():
    import multiprocessing
    ctx = multiprocessing.get_context(
        'fork' if 'fork' in multiprocessing.get_all_start_methods() else None)
    return ctx.Pool()


def compute(names):
    """{name: (results, hard, ties)} over each function's test cases."""
    jobs = []
    for name in names:
        n = len(cases_for(ALL_BY_NAME[name][0]))
        step = max(1, n // 48)
        jobs += [(name, i, min(n, i + step)) for i in range(0, n, step)]
    parts = {}
    with pool() as p:
        for name, start, out, hard, ties in p.imap_unordered(
                evaluate_chunk, jobs, chunksize=1):
            parts.setdefault(name, []).append((start, out, hard, ties))
    results = {}
    for name in names:
        chunks = sorted(parts[name], key=lambda c: c[0])
        results[name] = ([r for c in chunks for r in c[1]],
                         [h for c in chunks for h in c[2]],
                         [t for c in chunks for t in c[3]])
    return results


def fnv1a64(values):
    h = 0xCBF29CE484222325
    for v in values:
        for byte in (v & 0xFF, v >> 8):
            h ^= byte
            h = (h * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return h


# ---------------------------------------------------------------------------
# Hard cases of pow, atan2 and atan2pi over all 2^32 pairs.

def build_scanner():
    exe = os.path.join(ROOT, 'tools', 'scan_hard2')
    cc = os.environ.get('CC', 'cc')
    subprocess.run([cc, '-std=c11', '-O2', '-I', ROOT, '-o', exe,
                    os.path.join(ROOT, 'tools', 'scan_hard2.c'),
                    os.path.join(ROOT, 'posit.c'), '-lm'], check=True)
    return exe


def scan_job(job):
    exe, name, first, last = job
    out = subprocess.run([exe, name, f'{first:X}', f'{last:X}'], check=True,
                         capture_output=True, text=True).stdout
    return [tuple(int(t, 16) for t in line.split())
            for line in out.splitlines()]


def verify_job(job):
    name, pairs = job
    set_context()
    fn = ALL_BY_NAME[name][1]
    hard, ties = [], []
    for a, b in pairs:
        r, kind = finish(fn(a, b))
        if kind:
            hard.append((a, b, r))
            if kind == 'tie':
                ties.append((a, b))
    return name, hard, ties


def scan_hard_pairs():
    exe = build_scanner()
    step = 0x400
    jobs = [(exe, name, a, a + step - 1)
            for name in SCANNED for a in range(0, 0x10000, step)]
    with pool() as p:
        found = p.map(scan_job, jobs, chunksize=1)
    candidates = {name: [] for name in SCANNED}
    for (_, name, _, _), pairs in zip(jobs, found):
        candidates[name] += pairs
    os.remove(exe)
    vjobs = [(name, candidates[name][i:i + 200])
             for name in SCANNED for i in range(0, len(candidates[name]), 200)]
    hard = {name: [] for name in SCANNED}
    ties = {name: set() for name in SCANNED}
    with pool() as p:
        for name, h, t in p.map(verify_job, vjobs, chunksize=1):
            hard[name] += h
            ties[name] |= set(t)
    for name in SCANNED:
        hard[name].sort()
        print(f'{name}: {len(candidates[name])} scan candidates, '
              f'{len(hard[name])} hard ({len(ties[name])} exact ties)')
    return hard, ties


# ---------------------------------------------------------------------------

HEADER = """/* Generated by tools/gen_elementary.py --generate.  Do not edit.
"""


def write_generated(results, hard2, ties2):
    path = os.path.join(ROOT, 'posit16_elementary.inc')
    with open(path, 'w') as f:
        f.write(HEADER)
        f.write("""
   Inputs whose exact result lies within a relative distance of 2^-40 of a
   posit16 rounding midpoint, with their correctly rounded results.  For
   these, rounding a double approximation could go the wrong way.  Each
   table is sorted by input.  Entries are { input, result } for the
   one-argument functions and { first input, second input, result } for
   pow, atan2 and atan2pi.  */
""")
        for name, kind, _ in ALL:
            if kind != 'one':
                continue
            _, hard, ties = results[name]
            tie_set = set(ties)
            f.write(f'\nstatic const uint16_t hard16_{name}[][2] = {{\n')
            if not hard:
                f.write('  { 0, 0 } /* unused */\n')
            for b, r in hard:
                note = ' /* exact tie */' if b in tie_set else ''
                f.write(f'  {{ 0x{b:04X}, 0x{r:04X} }},{note}\n')
            f.write('};\n')
            f.write(f'#define HARD16_{name.upper()}_N {len(hard)}\n')
        for name in SCANNED:
            f.write(f'\nstatic const uint16_t hard16_{name}[][3] = {{\n')
            if not hard2[name]:
                f.write('  { 0, 0, 0 } /* unused */\n')
            for a, b, r in hard2[name]:
                note = ' /* exact tie */' if (a, b) in ties2[name] else ''
                f.write(f'  {{ 0x{a:04X}, 0x{b:04X}, 0x{r:04X} }},{note}\n')
            f.write('};\n')
            f.write(f'#define HARD16_{name.upper()}_N {len(hard2[name])}\n')
    print('wrote', path)

    path = os.path.join(ROOT, 'test', 'elementary_expected.inc')
    with open(path, 'w') as f:
        f.write(HEADER)
        f.write("""
   FNV-1a 64-bit hash of the correctly rounded results of each function
   over its test inputs (each result as two bytes, low byte first).  */
""")
        for name, _, _ in ALL:
            f.write(f'{{ "{name}", UINT64_C(0x{fnv1a64(results[name][0]):016X}) }},\n')
    print('wrote', path)


def report(results):
    total = 0
    for name, kind, _ in ALL:
        if kind != 'one':
            continue
        _, hard, ties = results[name]
        total += len(hard)
        if hard:
            print(f'{name}: {len(hard)} hard case(s)')
            for b, r in hard:
                t = '  exact tie' if b in ties else ''
                print(f'    x = 0x{b:04X} ({float(value(b))!r}) '
                      f'-> 0x{r:04X}{t}')
    print(f'one-argument hard cases: {total}')


def describe(kind, case):
    if kind == 'int':
        return f'0x{case[0]:04X}, {case[1]}'
    return ', '.join(f'0x{c:04X}' for c in case)


def check(binary):
    names = [name for name, _, _ in ALL]
    results = compute(names)
    bad = 0
    for name in names:
        kind = ALL_BY_NAME[name][0]
        want = results[name][0]
        proc = subprocess.run([binary, '--dump', name], check=True,
                              capture_output=True)
        data = proc.stdout
        got = [data[i] | (data[i + 1] << 8) for i in range(0, len(data), 2)]
        if len(got) != len(want):
            print(f'{name}: dump has {len(got)} results, expected {len(want)}')
            bad += 1
            continue
        cases = cases_for(kind)
        nbad = 0
        for case, g, w in zip(cases, got, want):
            if g != w:
                nbad += 1
                if nbad <= 10:
                    print(f'p16_{name}({describe(kind, case)}) = 0x{g:04X}, '
                          f'expected 0x{w:04X}')
        if nbad:
            print(f'{name}: {nbad} mismatches')
        bad += nbad
    print('total mismatches:', bad)
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--generate', action='store_true')
    g.add_argument('--report', action='store_true',
                   help='list the one-argument hard cases, write nothing')
    g.add_argument('--check', metavar='TEST_BINARY')
    args = ap.parse_args()
    if args.check:
        sys.exit(check(args.check))
    if args.report:
        report(compute([name for name, kind, _ in ALL if kind == 'one']))
        return
    hard2, ties2 = scan_hard_pairs()
    write_pairs_file(hard2)
    results = compute([name for name, _, _ in ALL])
    report(results)
    write_generated(results, hard2, ties2)


if __name__ == '__main__':
    main()
