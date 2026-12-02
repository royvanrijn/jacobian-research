"""Exact certificates for HG19, the HG1 full three-torsion field.

Run: sage -python research/arithmetic/verify_genus_three_three_torsion_field.py
SageMath 10.9. The proof in the companion note supplies the prime-to-three
isogeny, Kummer degree argument and Chebotarev theorem. No statistical
experiment is used to establish a density.
"""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from sage.all import (QQ, GF, QuadraticField, PolynomialRing, EllipticCurve,
                      matrix, block_diagonal_matrix, identity_matrix,
                      prime_range)

HERE = Path(__file__).resolve().parent
FISHER = HERE/"sources/fisher-nine-congruent-2015.pdf"
assert sha256(FISHER.read_bytes()).hexdigest() == (
    "31b5864a6b733804699ea18f220332d7e446d2afcefb3e95ffed1d3507bccea1")
K = QuadraticField(-3, "s")
s = K.gen()
zeta = (s-1)/2
R = PolynomialRing(K, "T")
T = R.gen()
K2 = K.extension(T**3-2, "u")
u = K2.gen()
R2 = PolynomialRing(K2, "T")
L = K2.extension(R2.gen()**3-5, "v")
v = L.gen()
u, s, zeta = L(u), L(s), L(zeta)
assert K.absolute_degree() == 2
assert K2.absolute_degree() == 6 and L.absolute_degree() == 18
assert zeta**2+zeta+1 == 0 and u**3 == 2 and v**3 == 5

hs = [QQ(3)/2, -QQ(3)/4, -QQ(7)/6]
thetas = [3*u**2, QQ(3)/2*v, (u*v)**2/3]
discriminants = [-QQ(13500), -QQ(135)/64, QQ(100)/729]
curves, bases = [], []
for i, (h, theta) in enumerate(zip(hs, thetas)):
    b = h+1
    E = EllipticCurve(L, [0,h*h,0,2*h*b,b*b])
    assert E.discriminant() == discriminants[i]
    assert theta**3 == 2*(27*b-4*h**3)
    P = E(0, -b)
    Q = E(-6*b/(theta+2*h), s*b*theta/(theta+2*h))
    assert 3*P == 3*Q == E(0) and Q[0] != 0
    assert -6*b/Q[0]-2*h == theta
    assert Q[1]*(theta+2*h)/(b*theta) == s
    if i != 1:
        Q = -Q
    points = [a*P+b*Q for a in range(3) for b in range(3)]
    assert len({tuple(point) for point in points}) == 9
    # Independent x-coordinate check: all four nonzero 3-division roots.
    roots = E.division_polynomial(3).roots(multiplicities=False)
    assert len(roots) == 4
    assert {point[0] for point in points if not point.is_zero()} == set(roots)
    curves.append(E)
    bases.append((P, Q))

GROUP = [(a,b,e) for a in range(3) for b in range(3) for e in (1,-1)]
ONE = (0,0,1)
F3 = GF(3)


def mul(g, h):
    a,b,e = g
    c,d,f = h
    return ((a+e*c) % 3, (b+e*d) % 3, e*f)


def action(value, g):
    a,b,e = g
    result = L(0)
    for j, cj in enumerate(L(value).list()):
        for i, dij in enumerate(K2(cj).list()):
            coefficients = K(dij).list()
            coefficient = L(coefficients[0] if coefficients else 0)
            if len(coefficients) == 2:
                coefficient += e*coefficients[1]*s
            result += coefficient*(zeta**a*u)**i*(zeta**b*v)**j
    return result


def forms(g):
    a,b,e = g
    return [a, b, (a+b) % 3]


representations = {}
for g in GROUP:
    e = g[2]
    blocks = []
    for E, (P,Q), character in zip(curves, bases, forms(g)):
        assert E([action(coordinate,g) for coordinate in P]) == P
        assert E([action(coordinate,g) for coordinate in Q]) == (
            e*Q+e*character*P)
        blocks.append(matrix(F3, [[1,e*character],[0,e]]))
    representations[g] = block_diagonal_matrix(blocks)
assert len({tuple(M.list()) for M in representations.values()}) == 18
for g in GROUP:
    for h in GROUP:
        assert representations[mul(g,h)] == representations[g]*representations[h]
I = identity_matrix(F3, 6)


def fixed_dimension(subgroup):
    return 6-matrix(F3, [
        row for g in subgroup for row in (representations[g]-I).rows()
    ]).rank()


def generated(generators):
    found = {ONE}
    frontier = [ONE]
    while frontier:
        g = frontier.pop()
        for h in generators:
            element = mul(g,h)
            if element not in found:
                found.add(element)
                frontier.append(element)
    return frozenset(found)


subgroups = {frozenset([ONE])}
frontier = list(subgroups)
while frontier:
    H = frontier.pop()
    for g in GROUP:
        HH = generated(list(H)+[g])
        if HH not in subgroups:
            subgroups.add(HH)
            frontier.append(HH)
assert len(subgroups) == 28
directions = [(1,0), (0,1), (1,1), (1,-1)]
labels = {
    "Q": frozenset(GROUP), "K": frozenset(g for g in GROUP if g[2] == 1),
    "L": frozenset([ONE])
}
for a,b in directions:
    labels[("F",a,b)] = frozenset(
        g for g in GROUP if g[2] == 1 and (a*g[0]+b*g[1]) % 3 == 0)
    for j in range(3):
        labels[("cubic",a,b,j)] = frozenset(
            g for g in GROUP if (a*g[0]+b*g[1]+g[2]*j-j) % 3 == 0)
for r in range(3):
    for t in range(3):
        labels[("ninth",r,t)] = frozenset(
            g for g in GROUP if (g[0]+g[2]*r-r) % 3 == 0
            and (g[1]+g[2]*t-t) % 3 == 0)
assert set(labels.values()) == subgroups and len(labels) == 28
for a,b in directions:
    for j in range(3):
        Hc = labels[("cubic",a,b,j)]
        for r in range(3):
            for t in range(3):
                assert (labels[("ninth",r,t)] <= Hc) == (
                    (a*r+b*t-j) % 3 == 0)
        assert labels[("F",a,b)] <= Hc
field_counts = Counter((18//len(H), int(fixed_dimension(H))) for H in subgroups)
assert field_counts == {(1,3):1, (2,3):1, (3,3):12, (6,3):1,
                        (6,4):3, (9,3):9, (18,6):1}
element_counts = Counter(int(fixed_dimension([g])) for g in GROUP)
assert element_counts == {3:11, 4:6, 6:1}

# Every possible quadratic character factors through G or adds an independent
# sign. The only nontrivial character of G is e. Neither permits invariants.
twisted_stack = matrix(F3, [
    row for g in GROUP for row in (g[2]*representations[g]-I).rows()])
assert twisted_stack.rank() == 6
assert (-I-I).rank() == 6
print("PASS: degree18, explicit elliptic bases, all18 Galois actions.")
print("PASS: all28 intermediate fields, incidence and fixed spaces:", field_counts)
print("PASS: element counts/densities:", element_counts)
print("PASS: every nontrivial rational quadratic twist has no rational3-torsion.")


def reduction_three_rank(p):
    answer = 0
    for h in hs:
        k = GF(p)
        hh = k(h)
        E = EllipticCurve(k, [0,hh**2,0,2*hh*(hh+1),(hh+1)**2])
        count = sum(1 for P in E if 3*P == E(0))
        assert count in (3,9)
        answer += 1 if count == 3 else 2
    return answer


def cubic_symbol_dimension(p):
    if p % 3 == 2:
        return 3
    cube = [power_mod(a,(p-1)//3,p) == 1 for a in (2,5,10)]
    return {0:3, 1:4, 3:6}[sum(cube)]


from sage.all import power_mod
for p in prime_range(7, 150):
    assert reduction_three_rank(p) == cubic_symbol_dimension(p)
assert [reduction_three_rank(p) for p in (7,13,127)] == [3,4,6]
print("PASS: direct reduction controls at every prime7<=p<150; 7/13/127 give3/4/6.")
