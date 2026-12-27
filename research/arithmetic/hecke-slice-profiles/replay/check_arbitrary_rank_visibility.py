"""Interval and finite checks at 9517 for HECKE_ARBITRARY_RANK_VISIBILITY.

Python 3.12.3, python-flint 0.8.0, PARI/GP 2.15.4. No partner points
or raised symbols are computed. Use the leading term only as in the note.
"""

from itertools import product
from math import gcd, isqrt
from subprocess import run

import flint
from flint import arb, ctx

D = 9517
N = 431 * D**2
LIMIT = 800_000
PRIMES = [1049183, 3537973, 3542353]
QUARTICS = [
    [-1240, -30876, -141267, 181288, -68572],
    [-13507, -76110, -55467, 120368, -44476],
    [-6447, -17806, 80127, 106222, -331867],
]


def count_trace(q):
    # Direct character sum independent of PARI's point count.
    square = bytearray(q)
    for x in range(1, (q + 1)//2):
        square[x*x % q] = 1
    total = 0
    for x in range(q):
        y = cubic(x) % q
        if y:
            total += 1 - 2*square[y]
    return total


def descent_and_coefficients():
    # The output includes all finite Euler factors. Check the twist against
    # the untwisted coefficients in a separate short range.
    code = r"""
setrand(1);
E=ellinit([1,-1,1,-9,-8]); A=elltwist(E,d); P=[2065189/9,2901571511/27];
print(version());print(A[1..5]);print(A.disc);print(ellisoncurve(A,P));
print(ellglobalred(A));print(ellrootno(A));print(ellap(A,2));
v=ell2cover(A); print(#v);
for(i=1,#v,print(Vec(v[i][1]));print(ellisoncurve(A,Mod(v[i][2],y^2-v[i][1]))))
for(i=1,#qs,q=qs[i];a=ellap(A,q);print([a,valuation(q+1-a,2),ellmul(ellinit(A,q),P,(q+1-a)/2)!=[0]]);print(apply(z->#polrootsmod(z[1],q),v)))
f=x^4+17*x^2+62*x+49;g=4*x^3-3*x^2-34*x-31;
print(polresultant(f,g));print([#polrootsmod(g,31),#polrootsmod(g,307)]);
an=ellan(A,m); b=ellan(E,4096);print(sum(i=1,#b,an[i]!=kronecker(d,i)*b[i]));
print(an);
"""
    proc = run(["gp", "-fq", "-s", "256M"], text=True, capture_output=True,
               check=True, input=f"d={D};qs={PRIMES};m={LIMIT};\n" + code)
    assert not proc.stderr, proc.stderr
    lines = iter(proc.stdout.splitlines())
    version = next(lines)
    assert version == "[2, 15, 4]"
    assert next(lines) == "[-1, -7138, -9517, -769877715, -6680414076773]"
    assert int(next(lines)) == -431 * D**6 and next(lines) == "1"
    assert next(lines) == (f"[{N}, [1, 2379, 1, 5948], 8, [31, 2; 307, 2; 431, 1], "
                           "[[2, -1, 0, 2], [2, -1, 0, 4], [1, 5, 0, 1]]]")
    assert (next(lines), next(lines), next(lines)) == ("-1", "1", "3")
    for f in QUARTICS:
        assert next(lines) == str(f) and next(lines) == "1"
    expected = [(608, 20, 1), (-970, 17, 0), (3410, 17, 1)]
    for q, data, roots in zip(PRIMES, expected, [[2, 2, 0], [2, 0, 2], [0, 2, 2]], strict=True):
        assert all(q % k for k in range(2, isqrt(q) + 1))
        assert pow(-431, (q-1)//2, q) == q-1 and pow(D, (q-1)//2, q) == 1
        assert count_trace(q) == data[0]
        assert (q + 1 - data[0]) % (2 << data[1]) == 1 << data[1]
        assert next(lines) == str(list(data)) and next(lines) == str(roots)
        # Discriminant of a binary quartic from I and J.
        for a, b, c, e, f in QUARTICS:
            i = 12*a*f - 3*b*e + c*c
            j = 72*a*c*f + 9*b*c*e - 27*a*e*e - 27*b*b*f - 2*c**3
            assert a * (4*i**3 - j*j) % q
        print(q, "trace, depth, rational bit", data, "root counts", roots)
    assert next(lines) == str(431**2) and next(lines) == "[1, 3]"
    assert next(lines) == "0"
    coeffs = list(map(int, next(lines).strip("[]").split(",")))
    assert not list(lines) and len(coeffs) == LIMIT
    assert all(abs(a) <= 2*n for n, a in enumerate(coeffs, 1))
    print("GP", version, "three covers, twist coefficients through 4096 agree")
    return coeffs


def cubic(x):
    return 4*x**3 - 3*x**2 - 34*x - 31


def height():
    a, b = 217, 9
    assert a*D == 2065189 and cubic(-172) % 431**2 == 424*431
    assert (12*172**2 + 6*172 - 34) % 431 == 0
    steps = 6
    for _ in range(steps):
        a, b = (a**4 + 17*a*a*b*b + 62*a*b**3 + 49*b**4,
                b*(4*a**3 - 3*a*a*b - 34*a*b*b - 31*b**3))
        assert a > 3*b > 0 and gcd(a, b) == 1
    return (arb(a).log() + arb(0, arb(129).log()/3)) / 4**steps


def period():
    # Enclose the real root by exact bisection. Integrate with interval
    # boxes covering [0,1] after t = (x/(1-x))^2.
    den = 2**64
    lo, hi = 3*den, 4*den
    while hi - lo > 1:
        b = (lo + hi)//2
        if 4*b**3 - 3*b*b*den - 34*b*den**2 - 31*den**3 < 0:
            lo = b
        else:
            hi = b
    r = arb(lo, 1) / den
    assert cubic(r).contains(0)
    B = 3*r - arb(3)/4
    C = 3*r*r - 3*r/2 - arb(17)/2
    total, boxes = arb(0), 2**15
    for i in range(boxes):
        x = arb(2*i+1, 1) / (2*boxes)
        y = 1-x
        total += 2/(x**4 + B*x*x*y*y + C*y**4).sqrt()
    return total / (boxes * arb(D).sqrt())


def derivative(coeffs):
    c = 2*arb.pi()/arb(N).sqrt()
    total = arb(0)
    for n, a in enumerate(coeffs, 1):
        if a:
            total -= 2*a*(-n*c).ei()/n
    x = (len(coeffs) + 1)*c
    tail = 4*(-x).exp() / (x*(1-(-c).exp()))
    assert tail < arb("0.0000001")
    return total + arb(0, tail)


def check_planes():
    # All lifts of the two residual matrices give primitive kernel lines.
    # Row bits are ordered as in the displayed quartics.
    counts = []
    for i in (1, 0, 2):
        ok = 0
        for bits in product((0, 2), repeat=6):
            rows = [[bits[3*k+h] + int(h == pivot) for h in range(3)]
                    for k, pivot in enumerate((2, i))]
            kernel = [x for x in product(range(4), repeat=3)
                      if all(sum(a*b for a, b in zip(row, x)) % 4 == 0 for row in rows)]
            if len(kernel) == 4:
                assert i != 2
                assert {tuple(a % 2 for a in x) for x in kernel} == {
                    (0, 0, 0), (i, 1-i, 0)}
                ok += 1
        counts.append(ok)
    assert counts == [64, 64, 0]
    print("mod-four lifts per pair and repeated-row control", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    assert D == 31*307 and pow(D, 215, 431) == 430
    assert flint.__version__ == "0.8.0"
    ctx.prec = 112
    check_planes()
    values = descent_and_coefficients()
    H, omega, L1 = height(), period(), derivative(values)
    ratio = L1 / (8*H*omega)
    print("height", H, "period", omega, "derivative", L1, "ratio", ratio)
    assert H > 5 and H < 4*arb(4).log() and omega > 0 and L1 > 0
    assert ratio > arb("143.9") and ratio < arb("144.1")
