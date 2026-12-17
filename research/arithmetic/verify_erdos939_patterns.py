"""Contact patterns without weak points in Erdős #939 (r = 5) and the complex degree-ten identity.
Requires SymPy.  Usage: python3 verify_erdos939_patterns.py   (about a minute)

Model, as in verify_erdos939_five.py: four binary forms of degree n, any three independent, all roots of
all forms of multiplicity >= 5.  A pattern is the multiset of local rows (m1,...,m4) at the support
points, at most two positive entries per row, column sums n, up to coordinate permutation.
A single contact saves min(m,2); a shared point with orders a,b saves 3 - (a == b).  The Wronskian
inequality (2) of ERDOS_939_FIVE_FULL.md requires total saving >= n + 6."""
from itertools import permutations
import sympy as sp

MIN = 5


def saving(row):
    o = [m for m in row if m]
    return min(o[0], 2) if len(o) == 1 else 3 - (o[0] == o[1])


def patterns(n):
    out = set()

    def visit(left, rows, need):
        if sum(2 * (t // MIN) for t in left) < need:   # at most two per root, at most t // 5 roots per column
            return
        if not any(left):
            if need <= 0:
                out.add(min(tuple(sorted(tuple(r[i] for i in p) for r in rows)) for p in permutations(range(4))))
            return
        i = next(i for i, t in enumerate(left) if t)
        for a in range(MIN, left[i] + 1):
            for j in range(i, 4):
                for b in ([0] if j == i else range(MIN, left[j] + 1)):
                    row = tuple(a * (k == i) + b * (k == j) for k in range(4))
                    if rows and row > rows[-1]:
                        continue
                    visit(tuple(u - v for u, v in zip(left, row)), rows + [row], need - saving(row))

    visit((n,) * 4, [], n + 6)
    return out


EXPECTED = {10: (1, 0), 11: (0, 0), 12: (0, 0), 13: (0, 0), 14: (0, 0), 15: (4, 6), 16: (5, 7),
            17: (5, 15), 18: (15, 0), 19: (0, 0), 20: (93, 679), 21: (42, 1200), 22: (173, 3614)}


def counts():
    for n, (single, shared) in EXPECTED.items():
        P = patterns(n)
        s = sum(1 for p in P if all(sum(1 for m in r if m) == 1 for r in p))
        got = (s, len(P) - s)
        assert got == (single, shared), (n, got)
        if not P:
            assert 8 * (n // 5) < n + 6 or n < 10   # the pure root count already forbids it
        print(f"n={n}: {len(P)} patterns ({s} without shared points, {len(P) - s} with)")
    # the pure counting bound 8*floor(n/5) >= n+6 fails exactly at these degrees up to 40
    fails = [n for n in range(1, 41) if 8 * (n // 5) < n + 6]
    assert fails == [1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 19], fails
    print("8*floor(n/5) < n+6 for n <=", fails)


def degree_ten():
    x, y = sp.symbols("x y")
    I, b = sp.I, sp.sqrt(-2)
    q = [sp.expand(I**j * x**2 + b * x * y + I**(-j) * y**2) for j in range(4)]
    rel = sp.expand(sum((-1)**j * q[j]**5 for j in range(4)))
    assert sp.simplify(rel) == 0
    s = sp.exp(I * sp.pi / 4)
    for j in range(4):
        assert sp.simplify(sp.expand(q[0].subs({x: s**j * x, y: s**(-j) * y}, simultaneous=True) - q[j])) == 0
    # any three of the four are independent: the 3 x 11 coefficient matrices have rank 3
    P = [sp.Poly(sp.expand(t**5), x, y) for t in q]
    rows = [[sp.nsimplify(p.coeff_monomial(x**a * y**(10 - a))) for a in range(11)] for p in P]
    for drop in range(4):
        M = sp.Matrix([r for k, r in enumerate(rows) if k != drop])
        assert M.rank() == 3
    # every root has multiplicity five and the eight roots are distinct
    disc = sp.discriminant(sp.expand(sp.prod([t.subs(y, 1) for t in q])), x)
    assert sp.simplify(disc) != 0
    # pullback along a degree-two map keeps the identity and multiplicities that are multiples of five
    f0, f1 = x**2 + x * y + 2 * y**2, y * (x - 3 * y)
    assert sp.gcd(f0, f1) == 1
    Q = [sp.expand(t.subs({x: f0, y: f1}, simultaneous=True)) for t in q]
    assert sp.simplify(sp.expand(sum((-1)**j * Q[j]**5 for j in range(4)))) == 0
    assert all(sp.Poly(t, x, y).total_degree() == 4 for t in Q)
    print("Exact: q_0^5 - q_1^5 + q_2^5 - q_3^5 = 0, q_j = q_0(s^j x, s^-j y), any three independent;"
          " pullback by a degree-two map gives a degree-twenty identity.")


if __name__ == "__main__":
    counts()
    degree_ten()
