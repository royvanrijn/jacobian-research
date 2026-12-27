#!/usr/bin/env python3
"""All heavy roots at every split, the F24 moment and the pinned (88,132) replay."""

from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import gcd
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

import sympy as sp


@cache
def partitions(total, largest):
    if not total:
        return ((),)
    return tuple((j,) + rest for j in range(1, min(total, largest)+1)
                 for rest in partitions(total-j, j))


@cache
def options(m, n, a, ell, b, previous):
    """State (a/ell,b) in the x^(1/ell) lattice. Keep all admissible splits."""
    X = F(a, ell)
    assert 0 < X < b
    N = m+n
    out = []
    s = (N*X-1)/(N*b-1)
    if s > previous and s >= 0:
        if any((u*ell*(X-s*b)).denominator == 1 for u in (m, n)):
            out.append((s, None, ()))
    d = gcd(a, b)
    if d == 1:
        return tuple(out)
    for low in range(b):
        h = b-low
        start = 0 if previous < 0 else int(previous*ell*h)+1
        for delta in range(start, min(a, ell*h)):
            s = F(delta, ell*h)
            E = X-s*b
            if E <= 0:
                break
            c = (1-s)/E
            if c.denominator == 1 or d % c.denominator or c*low == 1:
                continue
            gap = (s*ell).denominator
            new = ell*gap
            assert h % gap == 0
            size = h//gap
            for part in partitions(size, size):
                count = (low > 0) + len(part)*gap
                if count < 2 or count > c*b:
                    continue
                if any(c*j == 1 for j in part):
                    continue
                if all((c*j).denominator == 1 for j in part+(low,)):
                    continue
                if c*low > 1 and not options(m, n, a-delta, ell, low, s):
                    continue
                for j in set(part):
                    if c*j > 1:
                        num = new*(E+s*j)
                        assert num.denominator == 1 and j < b
                        if not options(m, n, int(num), new, j, s):
                            break
                else:
                    out.append((s, low, part))
    return tuple(out)


def census():
    cap = 135
    initial = []
    for n in range(3, cap//3+1):
        for m in range(2, n):
            if gcd(m, n) != 1:
                continue
            for a in range((29+n)//n, cap//(2*n)+1):
                for b in range(a+1, cap//n-a+1):
                    initial.append((m, n, a, b))
    print("Initial states through 134 and 135:",
          sum(n*(a+b) <= 134 for m, n, a, b in initial), len(initial))
    rows = {(m, n, a, b): opts for m, n, a, b in initial
            if (opts := options(m, n, a, 1, b, F(-1)))}
    assert rows == {
        (2, 3, 10, 30): ((F(1, 4), 2, (6, 1)),),
        (3, 4, 8, 24): ((F(1, 4), 0, (6,)),),
        (2, 3, 11, 33): ((F(1, 4), 1, (8,)),),
        (3, 4, 9, 24): ((F(1, 3), 0, (6, 1, 1)),),
        (2, 3, 12, 33): ((F(1, 3), 0, (6, 1, 1, 1, 1, 1)),
                         (F(1, 3), 0, (8, 1, 1, 1)),
                         (F(1, 3), 0, (9, 1, 1)))}
    assert not options(2, 3, 16, 3, 10, F(1, 3))
    assert options(3, 4, 14, 4, 6, F(1, 4)) == ((F(3, 8), 0, (3,)),)
    assert options(3, 4, 19, 8, 3, F(3, 8)) == ((F(25, 32), None, ()),)
    assert options(2, 3, 19, 4, 8, F(1, 4)) == ((F(7, 12), None, ()),)
    for (m, n, a, b), opts in sorted(rows.items()):
        for s, low, part in opts:
            assert s.numerator == 1
            r = s.denominator
            k = a-(b-low)//r
            print((m, n, a, b), s, low, part)
            if gcd(a, k) == 1:
                L = r*a-b
                j = max(part)
                assert (r-1)*j > L
                den = F((m+n)*L-r+1, (m+n)*j-1).denominator
                assert (m*j % den == 0 or n*j % den == 0) == (
                    (a, b, j) in [(11, 33, 8), (12, 33, 8)])


def moment():
    t, a, b, c, d = sp.symbols("t a b c d")
    E = t**2+a*t+1
    H = t**3+b*t**2+c*t+d
    B = sp.expand(3*t*E*H.diff(t)-(E+4*t*E.diff(t))*H)
    for k, u, v in [(4, b, 4*a/3), (3, c, 2*a**2/9+sp.Rational(4, 3)),
                    (2, d, 4*a*(9-a**2)/81)]:
        assert B.coeff(t, k).coeff(u) != 0
        B = sp.expand(B.subs(u, v))
        H = sp.expand(H.subs(u, v))
    relation = 5*a**4-36*a**2+54
    assert sp.expand(B-B.subs(t, 0)-4*t*relation/81) == 0
    M = sp.expand(H.subs(t, 0)**2 + 4*sp.rem(H**2*E.diff(t), E, t).coeff(t, 1))
    assert sp.rem(M-4*(a**2+6)/135, relation, a) == 0
    assert sp.gcd(M, relation, a) == 1
    print("The nine-root second moment cannot vanish.")


def replay_132():
    source = Path(__file__).parent/"sources"/"niedbala-giraudin-2611.00724v2.zip"
    assert sha256(source.read_bytes()).hexdigest() == (
        "493a2f41787839224d7ff3d2619697996a92863c80d0c32e3f948fd8cc96ba72")
    assert shutil.which("Singular")
    with tempfile.TemporaryDirectory() as work, ZipFile(source) as archive:
        script = Path(work)/"verify_88_132.py"
        script.write_bytes(archive.read("anc/verify_88_132.py"))
        r = subprocess.run([sys.executable, str(script)], cwd=work, text=True,
                           capture_output=True, check=True)
        assert not r.stderr and "NOT CHECKED" not in r.stdout, r
        assert r.stdout.count("PASS  ") == 21 and r.stdout.endswith("ALL CHECKS PASSED\n"), r
        print("All 21 ancillary checks passed, including three Singular calculations.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    census()
    moment()
    replay_132()
