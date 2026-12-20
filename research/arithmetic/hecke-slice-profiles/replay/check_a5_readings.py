"""Test the projective tangent bound for 17 explicit quintics.

Sage 10.9. Only data below enter the computation. Fields found using
the Allombert--Page A5 lists in PARI nflistdata. We do not assume or
claim that the search exhausts prime discriminants or residual systems.
"""

from sage.all import GF, ZZ, QQ, pari
from check_a5_integral import R, dec, evaluate, reg, sextic, resolvent

# Quintic coefficients (low to high, monic term suppressed), split primes.
CASES = {
    169019: ([-128, 376, 1, 7, -1], [193, 701, 1801, 2539, 3011, 3989, 5333, 5477, 5581, 7433]),
    200483: ([-8312, -4658, -899, -83, -1], [109, 1039, 1213, 1367, 1433, 2141, 2347, 2557, 2677, 4451]),
    209939: ([-8192, -416, 46, 35, -2], [179, 857, 1373, 2687, 2963, 3359, 3851, 4831, 4871, 5923]),
    212651: ([6912, -3240, 150, 67, -2], [491, 773, 1433, 1487, 2251, 2309, 2393, 2441, 4957, 5051]),
    263083: ([1128, 1492, 798, 95, -2], [307, 439, 743, 853, 2213, 3307, 4057, 4523, 8147, 8527]),
    322403: ([1616, 676, 24, -27, -2], [263, 1171, 1889, 1993, 2309, 2741, 2927, 4261, 4789, 5647]),
    489659: ([-46696, -5158, -703, -3, -1], [1129, 2137, 2267, 2663, 4127, 5279, 5417, 5521, 6959, 6991]),
    624731: ([33184, 12132, 201, -45, -1], [1451, 1831, 3313, 4513, 5179, 5399, 5573, 6977, 7901, 7937]),
    691931: ([12616, -8620, 2406, -225, -2], [193, 227, 593, 653, 739, 809, 2309, 2557, 3407, 4363]),
    821971: ([-29152, 2580, -447, 75, -1], [811, 1489, 1931, 1933, 2027, 2659, 2671, 2791, 3319, 3659]),
    854083: ([16088, 6054, 1097, 57, -1], [223, 313, 2011, 2411, 2683, 3449, 3583, 4451, 5281, 7411]),
    903527: ([6726, 1409, -452, -2, -2], [19, 1039, 2521, 2609, 3359, 3389, 3691, 4027, 5081, 5171]),
    923179: ([-61102, 17813, 624, -214, -2], [101, 479, 877, 1753, 2339, 3539, 3877, 3929, 4073, 4787]),
    947707: ([-15214, 8045, -1040, 18, -2], [293, 941, 1103, 1117, 1129, 1427, 2087, 2137, 4397, 4919]),
    948659: ([5568, 5888, -764, -60, -1], [281, 647, 1427, 1723, 2389, 2897, 3407, 5399, 5693, 6029]),
    961643: ([-56272, 12580, 656, -227, -2], [37, 617, 887, 1019, 1601, 2819, 4421, 4787, 4789, 5309]),
    966379: ([21148, -9068, 1781, -37, -1], [421, 859, 1607, 1987, 1999, 3067, 4547, 4673, 5113, 6007]),
}


# Extra local test for the rank-eight application. Do not use any
# homology data, even at 212651.
PLUS = {212651, 263083, 489659, 624731, 691931, 821971, 903527, 947707, 948659, 966379}


def completion(p, P):
    double = [ZZ(t) for t, m in P.change_ring(GF(p)).roots() if m == 2]
    assert len(double) == 2
    for t in double:
        assert P(t) % p == 0
        hess = -2 * GF(p)(P(t) // p) / GF(p)(P.derivative(2)(t))
        assert hess and hess.is_square() == (p in PLUS)


def check(p):
    data, primes = CASES[p]
    P = R(data + [1])
    assert ZZ(p).is_prime() and p % 4 == 3 and P.is_irreducible()
    assert dec(pari(P).nfinit(), p) == [(1, 1), (2, 1), (2, 1)]
    assert dec(pari(P).nfinit(), 2) == [(1, 1)] * 5
    completion(p, P)
    if p == 169019:
        K = pari(P).nfinit()
        for l, pattern in [(3, [5]), (5, [1, 1, 3]), (7, [1, 1, 3]), (11, [1, 1, 3])]:
            assert dec(K, l) == [(1, f) for f in pattern]
        assert pow(-p, 3, 7) == 6
    # The five roots and an irreducible degree-15 resolvent imply
    # transitivity and order divisible by 15 in A5.
    F = resolvent(P)
    assert pari(F).nfdisc() == p**6 and len(F.real_roots()) == 3
    B = pari(F).bnfinit(1)
    assert dec(B, 2) == [(1, 1)] * 15
    h = ZZ(B.bnf_get_no())    # candidate only
    num = 1
    for A, r, exponent in [(P, 1, 1), (R(str(pari(sextic(P)).polredbest())), 2, 2)]:
        C = pari(A).bnfinit(1)
        assert C.bnfcertify() == 1
        assert pari(A).nfdisc() == p**2 and len(A.real_roots()) == r
        class_number = ZZ(C.bnf_get_no())
        if exponent == 1:
            assert class_number.valuation(2) == h.valuation(2)
        num *= (class_number * reg(A, C, 8192))**exponent
    den = reg(F, B, 8192)
    assert 0 < den < 2**60 and abs(num / den - h) < QQ(1) / 2**600

    us = [pari(-1), *B.bnf_get_fu()]
    assert len(us) == 9
    invisible = set(range(512))
    cand = invisible.copy()
    for l in primes:
        assert ZZ(l).is_prime() and dec(B, l) == [(1, 1)] * 15
        ts = B.idealprimedec(l)
        bits = [sum(1 << j for j, t in enumerate(ts)
                    if B.nfmodpr(a, t) ** ((l-1)//2) != 1) for a in us]
        invisible = {i for i in invisible if not evaluate(i, bits)}
        cand = {i for i in cand if evaluate(i, bits).bit_count() in (0, 8)}
    # Unit index is odd. Together with the regulator bound above,
    # this proves equality of the 2-parts of h_E and h_K.
    assert invisible == {0}
    assert len(cand) == 4 and all(i ^ j in cand for i in cand for j in cand)

    def residue(u, t):
        a, = [a for a in [1, 3, 5, 7] if B.idealval(u-a, t) >= 3]
        return a

    dy = [[residue(a, t) for t in B.idealprimedec(2)] for a in us]
    unions = []
    for subset in ([3, 7], [3, 5]):
        bits = [sum(1 << j for j, a in enumerate(row) if a in subset) for row in dy]
        z = 0
        for i in cand:
            z |= evaluate(i, bits)
        unions.append(z)
    s, t = unions
    assert s.bit_count() == t.bit_count() == 12
    cross = (s & t).bit_count()
    assert cross == (12 if p in (209939, 322403, 961643) else 9)
    if p == 169019:
        quadratic_rows(B, us, primes, cand, residue)
    print(p, "four survivors, intersection", cross, "completion",
          "+p" if p in PLUS else "-p", flush=True)


def quadratic_rows(B, units, primes, plane, residue):
    """Second scalar coefficient at 169019. Work entirely in the field E."""
    from itertools import product

    p = 169019
    assert ZZ(B.bnf_get_no()) % 2 == 1  # combined with the index proof
    assert pow(-p, 5, 11) == 10 and p % 8 == 3
    pp = B.idealprimedec(p)
    assert dec(B, p) == [(1, 1)] * 3 + [(2, 1)] * 6
    ram = [t for t in pp if t[2] == 2]
    gen = []
    for t in pp:
        if t[2] == 1:
            v = B.nfbasistoalg(B.bnfisprincipal(t)[1])
            assert B.idealhnf(v) == B.idealhnf(t)
            gen.append(v)
    basis = units + gen

    def rows(ts, l):
        return [sum(1 << j for j, t in enumerate(ts)
                    if B.nfmodpr(a, t) ** ((l-1)//2) != 1) for a in basis]

    candidates = {i for i in range(4096) if (i >> 9).bit_count() == 2}
    for l in primes:
        bits = rows(B.idealprimedec(l), l)
        weights = (0, 8) if GF(l)(-p).is_square() else (6, 10)
        candidates = {i for i in candidates if evaluate(i, bits).bit_count() in weights}
    assert len(candidates) == 108
    bits = rows(ram, p)
    assert {evaluate(i, bits).bit_count() for i in candidates} == {4}

    dy = [[residue(a, t) for t in B.idealprimedec(2)] for a in basis]
    tau, frob = [[sum(1 << j for j, a in enumerate(row) if a in subset)
                  for row in dy] for subset in ([3, 7], [3, 5])]
    pairs = {(evaluate(i, tau), evaluate(i, frob)) for i in candidates}
    assert len(pairs) == 36
    assert not {x for x, _ in pairs} & {evaluate(i, tau) for i in plane}

    # Simultaneously label the entries of the tangent rows by F4.
    # A different basis changes the labels by a common scale and field automorphism.
    K = GF(4, name="z")
    alpha = K.gen()
    i, j, _ = sorted(plane - {0})
    labels = {(int(x.trace()), int((alpha*x).trace())): x for x in K}

    def values(bits):
        x, y = evaluate(i, bits), evaluate(j, bits)
        return [labels[x >> m & 1, y >> m & 1] for m in range(15)]

    f, g = values(tau), values(frob)
    assert len(set(zip(f, g))) == 15 and (K(0), K(0)) not in zip(f, g)
    found = []
    for h, b, l in product(K, repeat=3):
        det = b + h*l
        if not det:
            continue
        r = [((v + l*u)/det)**2 for u, v in zip(f, g)]
        s = [(u + h*x**2)**2 for u, x in zip(f, r)]

        def word(v):
            return sum(int(x.trace()) << m for m, x in enumerate(v))

        if all((word([c*x*x for x in r]), word([c*x*y for x, y in zip(r, s)])) in pairs
               for c in K if c):
            found.append((h, b, l))
    assert found == [(1, 1, 0)]
    assert all(1 + d*(d*d + 1) for d in K)
    # Linearised defects in the small extension. Last two unknowns
    # absorb the mark correction and the nonzero tame coefficient.
    from sage.all import identity_matrix, matrix
    I = identity_matrix(K, 2)
    A = matrix(K, [[0, 1], [0, 0]])
    R0 = matrix(K, [[1, 0], [0, 0]])
    for d, g0 in product(K, repeat=2):
        D = matrix(K, [[d, 1], [1, d]])
        G = A + g0*I
        cols = [(D*D, D*G), (0*I, D), (D*A + A*D, A*G + D*R0),
                (0*I, A), (0*I, R0)]
        assert matrix(K, [v.list() + w.list() for v, w in cols]).rank() == 5
    print("169019: 108 classes, 36 dyadic pairs, tame weight 4, unique (1,1,0)")


def symbols():
    """Reconstruct the quotient by the sign from relative symbols at 169019."""
    from sage.all import GF, identity_matrix, matrix
    from check_59471_symbols import Manin
    from check_354871_symbols import packed, primary, reduced, restr

    M = Manin(169019)
    n = len(M.free)

    def full(l):
        return packed(M.hecke(l) if l else M.fricke(), n)

    B = primary(full(5) + 1)
    assert (n, B.nrows()) == (28171, 78)
    h = restr(full(7), B)
    B = reduced(primary(h + 1) * B)
    assert B.nrows() == 72

    I = identity_matrix(GF(2), 72)
    U, T, Y, X = (restr(full(l), B) + I for l in (0, 2, 7, 11))
    a = restr(full(3), B)**64
    ops = [a, U, T, Y, X]
    assert all(v*w == w*v for v in ops for w in ops)
    assert a*a + a + I == 0 and U*U == 0
    assert all(v**10 == 0 for v in (T, Y, X))

    # Multiplication by U identifies A/uA with uA. Polynomial values
    # are taken on the selected homology, not on the ambient space.
    Z = T + Y + a*Y**2
    W = X + Y + Y**2
    L = [I, Y, Y**2, Y**3, Y**4, Z, Y*Z, W, Y*W]
    rels = [Y**5, Y**2*Z, Y**2*W, Z**2, W**2, Z*W]
    assert all(U*v == 0 for v in rels)

    def rank(vectors):
        return matrix(GF(2), [(c*v).list() for v in vectors for c in (I, a)]).rank()

    assert rank([U*v for v in L]) == 18
    assert rank(L + [U*v for v in L]) == 36
    assert rank([U*Y**4, U*Y*Z, U*Y*W]) == 6
    print("169019: dimensions 28171, 78, 72. Binary rank 36, sign image 18.")
    print("Y chains (5,2,2) after the sign. Endpoint rank 3 over F4.")


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:] == ["--symbols"]:
        symbols()
    else:
        pari.allocatemem(512 * 1024**2)
        for p in (list(map(int, sys.argv[1:])) or CASES):
            check(p)
