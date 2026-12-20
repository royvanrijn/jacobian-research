"""Integral A5 comparisons. Run sage -python check_a5_integral.py [--symbols].

Use the 15 point stabiliser field. The PARI nflistdata A5 tables were
used for discovery. All input polynomials are below. No database or
conditional class group is used as evidence. Run with assertions enabled.
"""

import sys
from functools import reduce
from itertools import permutations
from operator import or_, xor

from sage.all import GF, QQ, ZZ, PolynomialRing, identity_matrix, matrix, pari
from sage.rings.polynomial.complex_roots import complex_roots

R = PolynomialRing(QQ, "x")
quintics = {67: R([-4, 6, -4, 2, 0, 1]), 212651: R([6912, -3240, 150, 67, -2, 1])}
tests = {67: [311, 1163, 1453, 2399, 3083], 212651: [491, 773, 1433, 1487, 2251]}


def roots(P, prec=128):
    v = complex_roots(P, min_prec=prec, retval="interval")
    assert len(v) == P.degree()
    return [z for z, m in v]


def sextic(P):
    # A pentagon and its complementary pentagon have the same square.
    r = roots(P)
    vals = []
    for u in permutations(range(1, 5)):
        i = (0,) + u
        if u[0] > u[-1]:
            continue
        a = sum(r[i[j]] * r[i[j - 1]] for j in range(5))
        v = (2 * a - P[3]) ** 2
        vals.append(v)
    # Each equivalence class has exactly two members. Pick one by edge sets.
    cycles = [(0,) + u for u in permutations(range(1, 5)) if u[0] < u[-1]]
    vals = [v for i, v in zip(cycles, vals) if 1 in (i[1], i[-1])]
    assert len(vals) == 6
    T = PolynomialRing(r[0].parent(), "X").gen()
    poly = T**0
    for v in vals:
        poly *= T - v
    M = R([z.real().unique_integer() for z in poly.list()])
    assert M.is_irreducible()
    return M


def reg(P, B, precision=1350):
    r = [a for a in roots(P, precision) if a.imag().contains_zero() or a.imag() > 0]
    if precision > 1350:
        # Refine the isolating boxes for large units. The derivative
        # on the box contains its average on the segment from the
        # midpoint to the root, so interval Newton encloses the root.
        for j, z in enumerate(r):
            for _ in range(3):
                c = z.parent()(z.center())
                d = P.derivative()(z)
                assert not d.contains_zero()
                z = c - P(c) / d
            r[j] = z
    us = [R(str(u.lift())) for u in B.bnf_get_fu()]
    assert len(us) == len(r) - 1
    for u in B.bnf_get_fu():
        assert abs(u.norm()) == 1 and B.nfalgtobasis(u).denominator() == 1
    return abs(
        matrix(
            [
                [
                    abs(u(t)).log() * (1 if t.imag().contains_zero() else 2)
                    for t in r[:-1]
                ]
                for u in us
            ]
        ).det()
    )


def certify(K, F, B, p):
    if p == 67:
        assert B.bnfcertify() == 1 and B.bnf_get_no() == 1
        return
    M = sextic(K)
    numerator = 1
    for P, h, e in [(K, 3, 1), (M, 2, 2)]:
        C = pari(P).bnfinit(1)
        assert C.bnfcertify() == 1 and C.bnf_get_no() == h
        assert pari(P).nfdisc() == p**2 and len(P.real_roots()) == e
        numerator *= (h * reg(P, C)) ** e
    den = reg(F, B)
    # Ratio is class number divided by unit index, denominator < 2^500.
    assert 0 < den < 2**60 and abs(numerator / den - 1) < QQ(1) / 2**600
    print("zeta relation: h_K=3 h_M=2 |h_F/index-1| < 2^-600")


def dec(B, l):
    return sorted((int(t[2]), int(t[3])) for t in B.idealprimedec(l))


def resolvent(P):
    # The remaining four roots of P give a cubic resolvent after fixing t.
    pari(
        "mk(P)={my(m=polcoef(P,4),b=polcoef(P,3),c=polcoef(P,2),d=polcoef(P,1),t=Mod(y,P),A=t+m,B=A*t+b,C=B*t+c,D=C*t+d,Z=B-x);return(polresultant(P,lift(Z^3-B*Z^2+(A*C-4*D)*Z+4*B*D-A^2*D-C^2),y)*(-1))}"
    )
    L = pari("mk(" + str(P).replace("x", "y") + ")")
    assert L.poldegree() == 15 and L.polisirreducible()
    F = R(str(L.polredbest()))
    return F


def field(p):
    P = quintics[p]
    assert ZZ(p).is_prime() and P.is_irreducible() and len(P.real_roots()) == 1
    K = pari(P).nfinit()
    assert pari(P).nfdisc() == (p * (8 if p == 67 else 1)) ** 2
    assert dec(K, p) == ([(1, 1), (2, 2)] if p == 67 else [(1, 1), (2, 1), (2, 1)])
    assert dec(K, 2) == ([(1, 1), (4, 1)] if p == 67 else [(1, 1)] * 5)
    for l in [3, 5, 7, 23]:
        order5 = (l in [3, 7]) == (p == 67)
        assert dec(K, l) == ([(1, 5)] if order5 else [(1, 1), (1, 1), (1, 3)])
    if p == 212651:
        v = P.change_ring(GF(p)).roots()
        rr = [ZZ(t) for t, m in v if m == 2]
        assert len(rr) == 2
        for t in rr:
            s = GF(p)(-2 * (P(t) / p)) / GF(p)(P.derivative(2)(t))
            assert s and s.is_square()
    F = resolvent(P)
    assert (
        pari(F).nfdisc() == p**6 * (2**18 if p == 67 else 1)
        and len(F.real_roots()) == 3
    )
    B = pari(F).bnfinit(1)
    assert dec(B, 2) == ([(1, 3), (4, 3)] if p == 67 else [(1, 1)] * 15)
    certify(P, F, B, p)
    return B


def evaluate(v, bits):
    return reduce(xor, (t for i, t in enumerate(bits) if v >> i & 1), 0)


def sieve(p, B):
    us = [pari(-1), *B.bnf_get_fu()]
    assert len(us) == 9
    cand = set(range(512))
    invisible = cand.copy()
    counts = []
    for l in tests[p]:
        assert ZZ(l).is_prime() and dec(B, l) == [(1, 1)] * 15
        primes = B.idealprimedec(l)
        bits = [
            sum(
                1 << j
                for j, t in enumerate(primes)
                if B.nfmodpr(u, t) ** ((l - 1) // 2) != 1
            )
            for u in us
        ]
        invisible = {v for v in invisible if not evaluate(v, bits)}
        cand = {v for v in cand if evaluate(v, bits).bit_count() in (0, 8)}
        counts.append(len(cand))
    assert invisible == {0}  # independent mod squares, unit index odd
    print(p, "remaining incl zero", counts)
    if p == 67:
        assert cand == {0}
        return
    assert len(cand) == 4 and all(v ^ w in cand for v in cand for w in cand)

    def residue(u, t):
        (a,) = [i for i in [1, 3, 5, 7] if B.idealval(u - i, t) >= 3]
        return a

    local = [[residue(u, t) for t in B.idealprimedec(2)] for u in us]
    unions = []
    for q in [[3, 7], [3, 5]]:
        bits = [sum(1 << j for j, z in enumerate(t) if z in q) for t in local]
        unions.append(reduce(or_, (evaluate(v, bits) for v in cand)))
    assert [v.bit_count() for v in unions] == [12, 12] and (
        unions[0] & unions[1]
    ).bit_count() == 9
    print("dyadic supports 12,12; intersection 9")


def symbols():
    from check_59471_symbols import Manin
    from check_354871_symbols import packed, primary, reduced, restr

    M = Manin(212651)
    n = len(M.free)

    def full(p):
        return packed(M.hecke(p) if p else M.fricke(), n)

    B = primary(full(3) + 1)
    assert (n, B.nrows()) == (35443, 58)
    d = restr(full(5), B)
    B = reduced(primary(d**2 + d + 1) * B)
    assert B.nrows() == 32
    I = identity_matrix(GF(2), 32)
    U = restr(full(0), B) + I
    t = restr(full(5), B)
    a = t**4
    V = [I, restr(full(2), B) + I, restr(full(3), B) + I, t + a]
    assert a * a + a + I == 0 and U * U == 0
    assert all(v * v == 0 for v in V[1:])
    assert all(v * w == w * v for v in V + [U, a] for w in V + [U, a])
    assert matrix(GF(2), [(U * v * s).list() for v in V for s in [I, a]]).rank() == 8
    print("212651: 35443 -> 58 -> 32; four independent classes modulo the sign over F4")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:] == ["--symbols"]:
        symbols()
    elif not sys.argv[1:]:
        pari.allocatemem(512 * 1024**2)
        for p in quintics:
            sieve(p, field(p))

    else:
        raise SystemExit("use --symbols for the homology check")
