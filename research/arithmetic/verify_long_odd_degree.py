"""Exact arithmetic for QR9 in QUADRATIC_RANK_STEPS.md. Run with sage -python."""
from itertools import combinations, product

from sage.all import QQ, ZZ, PolynomialRing, QuadraticField, prod

if not __debug__:
    raise RuntimeError("Enable assertions for the exact checks")


def norm_classes():
    """Check all odd selections, both orientations and the positive classes."""
    t = PolynomialRing(QQ, "t").gen()
    K = QuadraticField(-15, "w")
    w = K.gen()
    v = QuadraticField(-3, "v").gen()
    e = -112 + 16*w
    assert e.trace() == -224 and e.norm() == 128**2
    roots = (v/3, w/5, (1+w)/8, (-1+w)/8)
    old = (3*t**2+1, 5*t**2+3, 4*t**2-t+1, 4*t**2+t+1)
    assert all(f(a) == 0 for f, a in zip(old, roots))
    assert prod(old).degree() == 8 and prod(old).is_squarefree()
    expected = {
        (1,): {0: 15, 2: 1, 3: 1},
        (2,): {0: 6, 1: 10},
        (3,): {0: 6, 1: 10},
        (1, 2, 3): {0: 15},
    }
    for chosen, required in expected.items():
        G = prod(old[i].monic() for i in chosen)
        for signs in product((1, -1), repeat=len(chosen)):
            points = [roots[i] if s == 1 else roots[i].conjugate()
                      for i, s in zip(chosen, signs)]
            assert prod((t-a)*(t-a.conjugate()) for a in points) == G
        for i, d in required.items():
            assert i not in chosen
            for a in (roots[i], roots[i].conjugate()):
                z = a.parent()(G(a))
                s = QQ(z.norm()).sqrt()
                r = QQ(z.trace()) + 2*s
                assert s in QQ and s > 0 and r > 0
                assert (z+s)**2 == r*z and (r/d).is_square()
                assert ZZ(d).is_squarefree() and (d*z).is_square()
        if len(chosen) == 1:
            assert len(set(required.values())) == 2
        else:
            assert G(roots[0]) == QQ(1)/135
            assert 240*G == 3*(5*t**2+3)*(16*t**4+7*t**2+1)
    print("Norm classes at old rational labels:", expected)


def residues(a, b, r, p, k):
    """Use the two disjoint charts of the projective line modulo p^k."""
    modulus = p**k
    assert b % r == 0
    pairs = [(m, 1) for m in range(modulus)]
    pairs.extend((1, n) for n in range(0, modulus, p))
    return {(r*m**4 + a*m**2*n**2 + (b//r)*n**4) % modulus
            for m, n in pairs}


def descent():
    a, b = 33, 576
    A, B = -2*a, a*a-4*b
    assert (A, B) == (-66, -1215) and B < 0
    assert ZZ(B).squarefree_part() == -15 and ZZ(24).squarefree_part() == 6
    for h, j, p, k, allowed in [(a, b, 5, 1, {1, 6}), (A, B, 2, 7, {1, -15})]:
        squares = {i**2 % (p**k) for i in range(p**k)}
        classes = {s*r for r in ZZ(abs(j)).divisors() if r.is_squarefree()
                   for s in ((1,) if j > 0 else (1, -1))}
        survivors = {r for r in classes if residues(h, j, r, p, k) & squares}
        assert survivors == allowed
        print("Descent", (h, j), "modulo", p**k, sorted(classes), "->", sorted(survivors))
    for r in (2, 3):
        assert residues(a, b, r, 5, 1) == {2, 3}
    assert residues(A, B, -1, 2, 4) == {7, 12, 15}
    assert residues(A, B, 3, 2, 4) == {3, 11, 12}
    assert residues(A, B, -3, 2, 7) == {5, 21, 29, 69, 80, 93, 117, 125}


def rational_parameters():
    x = PolynomialRing(QQ, "x").gen()
    f = x*(x**2+33*x+576)
    h = 3*(5*x**2+3)*(16*x**4+7*x**2+1)
    X = 15 + 9/x**2
    assert x**6*f(X) == 81*h
    assert h.is_squarefree() and not h.leading_coefficient().is_square()
    for p in (7, 11):
        assert f.discriminant() % p
        assert 1 + sum((y*y-f(t)) % p == 0 for t, y in product(range(p), repeat=2)) == 12
    cubic = x**3+32*x**2+768*x-9216
    assert 4*f*(33+3*x)-f.derivative()**2 == 3*(x+12)*cubic
    assert f(-12) < 0 and all(cubic(t) % 7 for t in range(7))
    assert f(0) == 0 and f(24) == 216**2
    nonzero = set((15*x**2+9-24*x**2).roots(multiplicities=False))
    assert nonzero == {-1, 1}
    candidates = nonzero | {0}
    assert h(0) == 9 and all(h(t) == 24**2 for t in nonzero)
    assert all((u-v) % 7 for u, v in combinations(candidates, 2))
    print("Orders at 7 and 11 both 12, no rational 3-torsion.")
    print("Parameters:", sorted(candidates), "with no collision at 7.")


if __name__ == "__main__":
    norm_classes()
    descent()
    rational_parameters()
