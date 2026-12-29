"""Exact check of the Gram witness and cell integrals in SIXTH_ZETA_MOMENT_LOWER_BOUND.md.

Implements Wang v2, Prop. 7.1 and Apps. A.7, B.  No optimizer or third-party
modules.  Pass --exact to print the rational costs and --reverse to change fans.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
import json
import lzma
from math import comb, factorial, lcm, prod
from pathlib import Path
import sys

DEG = 19
SHA = 'cae31bf89ac912b16300680de69523a6a9327137fde2cbf77a620bffca6b4299'
EXPECTED = 'c34ac4d64289d8952c76cbd7e740127dcd9d59f9bf30fba9c5ce82f593b3c11e'
FLOOR = 418019420743949853186
SCALE = 64 * factorial(DEG + 3)
ORIGIN = (0, 0, 0)
UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def positive(rows):
    # Round vv'/pivot to nearest integers.  Subtracting ceil(m/2) I
    # covers the maximum absolute row sum of the rounding error.
    a = [r[:] for r in rows]
    while a:
        pivot = a[0][0]
        assert pivot > 0
        v = [r[0] for r in a[1:]]
        a = [r[1:] for r in a[1:]]
        for i, row in enumerate(a):
            for j in range(i + 1):
                row[j] -= (2*v[i]*v[j] + pivot) // (2*pivot)
            row[i] -= (len(v) + 1) // 2


@cache
def partitions(n):
    return [(n-j-k, j, k) for k in range(n//3 + 1)
            for j in range(k, (n-k)//2 + 1)]


def read():
    raw = lzma.decompress(Path(__file__).with_name('sixth_zeta_gram.json.xz').read_bytes())
    assert sha256(raw).hexdigest() == SHA
    obj = json.loads(raw)
    den, matrices = obj['den'], obj['Z']
    assert type(den) is int and den > 0 and len(matrices) == 4
    blocks = []
    for index, matrix in enumerate(matrices):
        c, parity = divmod(index, 2)
        basis = [a for n in range(parity, DEG-c+1, 2)
                 for a in sorted(partitions(n), reverse=True)]
        assert len(basis) == len(matrix)
        assert all(len(row) == i+1 and all(type(x) is int for x in row)
                   for i, row in enumerate(matrix))
        positive(matrix)
        blocks.append((c, basis, matrix))
    print("Positive definite orders", [len(m) for _, _, m in blocks])
    return den, blocks


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def orbit(a):
    return tuple(sorted(a, reverse=True))


def trace_identity(den, blocks):
    # [a] denotes a permutation average, not an orbit sum. On trace zero,
    # use 4 + (X1+X2+X3)(X4+X5+X6), symmetric between the triples.
    residual = Counter({(0,)*6: -den})
    for c, basis, matrix in blocks:
        for i, row in enumerate(matrix):
            a = basis[i]
            for j, entry in enumerate(row):
                b = basis[j]
                u = entry * (1 if i == j else 2) * (-1)**sum(b)
                residual[orbit(a+b)] += (4 if c else 1)*u
                if c:
                    for e, f in product(UNIT, repeat=2):
                        residual[orbit(add(a, e) + add(b, f))] += u
    # All reductions stay in the same degree and strictly decrease lex order.
    while residual:
        a = max(residual)
        value = residual.pop(a)
        if value:
            assert a[0] > a[1]
            b = (a[0]-1,) + a[1:]
            m = b.count(b[0])
            for i in range(m, 6):
                residual[orbit(b[:i]+(b[i]+1,)+b[i+1:])] -= Q(value, m)
    if den:
        print("Trace identity through degree", 2*DEG)


def multifac(a):
    return prod(factorial(i) for i in a)


@cache
def profile(a):
    # Coefficients in increasing-exponent alternants, Wang (10).
    m = a[0]+a[1]
    out = {}
    for i, j, k in partitions(sum(a)):
        lo, hi = max(j, m-j, a[0], a[1]), min(i, m-k)
        if lo <= hi:
            v = k, j+1, i+2
            val = Q((hi-lo+1)*multifac(a)*factorial(DEG+3), multifac(v))
            assert val.denominator == 1
            out[v] = val.numerator
    return out


@cache
def terms(v):
    x, y, z = v
    return [((x,y,z), 1), ((y,z,x), 1), ((z,x,y), 1),
            ((z,y,x), -1), ((x,z,y), -1), ((y,x,z), -1)]


def cost_polynomial(blocks):
    # Transform the matrices first, then expand products of determinants.
    paired = [Counter(), Counter()]
    for c, basis, matrix in blocks:
        for i, row in enumerate(matrix):
            combo = Counter()
            for j, entry in enumerate(row):
                for v, b in profile(basis[j]).items():
                    combo[v] += b*entry*(1 if i == j else 2)
            for u, a in profile(basis[i]).items():
                for v, b in combo.items():
                    paired[c][min(u,v), max(u,v)] += a*b
    total = Counter()
    for c, table in enumerate(paired):
        poly = Counter()
        for (u, v), a in table.items():
            for (x, s), (y, t) in product(terms(u), terms(v)):
                poly[x[0]+y[0], x[1]+y[1], x[2]+y[2]] += s*t*a
        for p, coeff in poly.items():
            total[p] += (4 if c else 1)*coeff
            if c:
                for e, f in product(UNIT, repeat=2):
                    total[add(p, add(e, f))] -= coeff
    poly = {p: v*multifac(p) for p, v in total.items() if v}
    assert max(map(sum, poly)) <= 2*DEG+6 and all(sum(p)%2 == 0 for p in poly)
    return poly


def inequalities(p, region):
    # Use original p coordinates. Every entry must be nonnegative.
    x, y, z = p
    common = [x, y-x, z-y, 1-z]
    if region == 'chamber':
        return common
    k, r, delta = x+y, x+y+z, x+Q(1,2)-z
    if region == 'patch':
        return [192*k-121, 631-1000*k, 1000*x-145, 146-1000*x, delta, 1-1000*delta]
    cuts = [(67,490), (1,7), (1,4), (347,1219), (50,121), (1,1)]
    a, b, d = [(67,236,127), (391,469,1576), (301,375,1202),
               (25,39,86), (0,0,1)][region]
    s = 2*k-1  # k*sigma
    lo, hi = (Q(*w) for w in cuts[region:region+2])
    return common + [r-1, 3-2*r, s, delta, 6*x+2*r-3, 9-6*z-2*r,
                     s-lo*k, hi*k-s, d*x-a*k+b*s] + ([2*s-x] if region < 2 else [])


def determinant(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) + a[1]*(b[2]*c[0]-b[0]*c[2])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))


def triangulate(region, reverse):
    columns = [inequalities(p, region) for p in (ORIGIN, *UNIT)]
    planes = [(a-d, b-d, c-d, -d) for d, a, b, c in zip(*columns)]
    vertices = {}
    for rows in combinations(planes, 3):
        x, y, z, t = zip(*rows)
        div = determinant(x,y,z)
        if div:
            v = tuple(Q(d, div) for d in (determinant(t,y,z), determinant(x,t,z),
                                          determinant(x,y,t)))
            tests = inequalities(v, region)
            if min(tests) >= 0:
                vertices[v] = tests
    order = sorted(vertices, reverse=reverse)
    if region == 'patch':
        assert len(order) == 8
        for x, y, z in order:
            assert min(inequalities((x,y,z), 4)) >= 0 and z > x+y
    faces = {frozenset(i for i, p in enumerate(order) if not vertices[p][j])
             for j in range(len(planes))}
    faces = [f for f in faces if len(f) >= 3]
    assert all(len(f & g) <= 2 for f, g in combinations(faces, 2))
    denom = lcm(*(x.denominator for p in order for x in p))
    grid = [tuple(int((4*x-2)*denom) for x in p) for p in order]
    for f in faces:
        if 0 not in f:
            for g in faces:
                edge = g & f
                if len(edge) == 2 and min(f) not in edge:
                    pts = [grid[i] for i in (0, min(f), *sorted(edge))]
                    jac = abs(determinant(*(tuple(x-y for x, y in zip(p, pts[0]))
                                            for p in pts[1:])))
                    assert jac
                    yield denom, jac, pts


def integrator(poly):
    # h[t] = [u^t] prod_vertices (1-v.u)^(-1). Store predecessor
    # indices once. Index -1 addresses a permanently zero sentinel.
    indices = [p for n in range(max(map(sum, poly))+1) for a in partitions(n)
               for p in sorted(set(permutations(a)))]
    pos = {p: i for i, p in enumerate(indices)}
    prev = [(i, pos.get((x-1,y,z), -1), pos.get((x,y-1,z), -1),
             pos.get((x,y,z-1), -1)) for i, (x,y,z) in enumerate(indices) if i]
    coeff = [(pos[p], sum(p), val) for p, val in poly.items()]

    def integral(region, reverse):
        sums = defaultdict(int)
        for d, jac, points in triangulate(region, reverse):
            h = [1] + [0]*len(indices)
            for x, y, z in points:
                for i, a, b, c in prev:
                    h[i] += x*h[a] + y*h[b] + z*h[c]
            for i, n, val in coeff:
                sums[d, n] += jac*h[i]*val
        assert sums
        return sum(Q(v, d**(n+3)*factorial(n+3)) for (d, n), v in sums.items())
    return integral


def box_integral(poly):
    # Separate check in coordinates X=P1, Y=P1+P2, Z=P3-P1.
    # All endpoints lie on the 1/6000 grid, and the Jacobian is one.
    d = 6000
    degree = 2*DEG+6
    m = lcm(*range(1, degree+2))

    def moments(a, b):
        return [(b**i-a**i)*(m//i) for i in range(1, degree+2)]

    # 4*x-2, 4*k-4, 2-4*delta in grid units.
    x = moments(-8520, -8496)
    y = moments(-8875, -8856)
    z = moments(11976, 12000)

    @cache
    def products(j, k):
        # Integrate (Y-X)^j (X+Z)^k to a polynomial in X.
        row = [0]*(j+k+1)
        for a in range(j+1):
            t = comb(j, a)*(-1)**a*y[j-a]
            for b in range(k+1):
                row[a+b] += t*comb(k, b)*z[k-b]
        return row

    total = 0
    for (i, j, k), val in poly.items():
        moments3 = sum(v*x[i+r] for r, v in enumerate(products(j, k)))
        total += (val//multifac((i,j,k)))*moments3*d**(degree-i-j-k)
    return Q(total, m**3*d**(degree+3))


def rejection_tests():
    for check, args in [(positive, ([[1], [2, 1]],)),
                        (trace_identity, (2, [(0, [ORIGIN], [[1]])]))]:
        try:
            check(*args)
        except AssertionError:
            continue
        raise AssertionError("invalid test case passed")


def loss_slope():
    # A00[2,0] and its transpose have coefficient 1. A01[0,0] has 2.
    # This combination vanishes under permutation averaging.
    blocks = [(0, [ORIGIN, (1,1,0)], [[0], [1,0]]), (0, [(1,0,0)], [[2]])]
    trace_identity(0, blocks)
    integral = integrator(cost_polynomial(blocks))
    slope = Q(2*factorial(9), 64*SCALE**2)*sum(integral(i, False) for i in range(5))
    assert 5153278560395 < 10**14*slope < 5153278560396
    return slope


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    rejection_tests()
    den, blocks = read()
    trace_identity(den, blocks)
    poly = cost_polynomial(blocks)
    integrate = integrator(poly)
    scale = Q(factorial(9), 64 * den * SCALE**2)
    reverse = '--reverse' in sys.argv
    assert scale*integrate('chamber', reverse) == 42
    losses = [2*scale*integrate(i, reverse) for i in range(5)]
    gain = 2*scale*integrate('patch', reverse)
    assert gain == 2*scale*box_integral(poly)
    value = 42 - sum(losses)
    assert 0 < gain < losses[-1] and min(losses) > 0
    assert 40981751759 < gain*10**19 < 40981751760
    slope = loss_slope()
    print("Slope times 10^14, floored", int(slope*10**14))
    for name, val in zip(['C1','C2','C3','C4','C5','patch pair','bound'], losses+[gain,value]):
        whole, frac = divmod(int(val*10**19), 10**19)
        print(name, f'{whole}.{frac:019d}', *([val] if '--exact' in sys.argv else []))
    digest = sha256(str(value).encode()).hexdigest()
    print("Value digest", digest)
    assert digest == EXPECTED and FLOOR < value*10**19 < FLOOR+1


if __name__ == '__main__':
    main()
