"""Finite cube bounds and eight-coset searches. Standard library, assertions on."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json
from math import ceil, comb, perm
from pathlib import Path

SCALE = 10**9
BOUNDS = {(12, 50): 1, (12, 64): 277, (13, 74): 1, (13, 81): 99,
          (14, 111): 6, (14, 128): 367, (15, 165): 4, (16, 249): 10,
          (16, 256): 136}


def pair_average(n, a, b, c, k):
    d = n-a-b-c
    return Q(2**k * sum((-1)**s * comb(k, s)*perm(a, s)*perm(b, s)
                        * perm(c, k-s)*perm(d, k-s) for s in range(k+1)), perm(n, 2*k))


def check_average():
    # Compare with explicit coordinate permutations on a four-bit cube.
    for a in range(5):
        for b in range(5-a):
            for c in range(5-a-b):
                u = [1]*a + [0]*b + [1]*c + [0]*(4-a-b-c)
                v = [0]*a + [1]*(b+c) + [0]*(4-a-b-c)
                for k in range(3):
                    total = 0
                    for p in permutations(range(4)):
                        t = 1
                        for i, j in zip(p[:2*k:2], p[1:2*k:2]):
                            t *= (u[i]-u[j])*(v[i]-v[j])
                        total += t
                    assert pair_average(4, a, b, c, k) == Q(total, 24)


def bound(n, M, weights, squares):
    assert len(weights) == n+1 and all(type(v) is int for v in weights)
    grams = {}
    for k, *row in squares:
        assert all(type(v) is int for v in [k, *row])
        assert 0 <= 2*k <= n and len(row) == n-2*k+1
        g = grams.setdefault(k, [[0]*(n+1) for _ in range(n+1)])
        for i, u in enumerate(row, k):
            for j, v in enumerate(row, k):
                g[i][j] += u*v

    def value(a, b, c):
        i, j = a+c, b+c
        v = (c == 0)*SCALE**2 + (1-M*(i == 0))*weights[a+b]*SCALE
        return v - sum(pair_average(n, a, b, c, k)*g[i][j] for k, g in grams.items())

    low = min(sum(value(*p) for p in permutations((a, b, c))) / (6*SCALE**2)
              for a in range(n+1) for b in range(a, n-a+1) for c in range(b, n-a-b+1))
    assert isinstance(low, Q)
    return ceil((M**3*low-2*M**2+M)/2)


def squares():
    check_average()
    data = json.loads((Path(__file__).parent / 'hypercube_squares.json').read_text())
    out = {(r['n'], r['M']): bound(**r) for r in data}
    assert out == BOUNDS
    print("Universal lower bounds on distinct triples", out)
    for n, m, limit in [(12, 64, 84), (14, 128, 2346), (16, 256, 18579)]:
        def passes(b):
            return (2*m**2-m+2*b)**25 * 11**(3*n) < m**75
        assert passes(limit) and not passes(limit+1)


def nordstrom_robinson():
    # Systematic octacode followed by 0,1,2,3 -> 00,01,11,10.
    A = ((3, 1, 2, 1), (1, 2, 3, 1), (3, 3, 3, 2), (2, 3, 1, 1))
    for z in product(range(4), repeat=4):
        word = z + tuple(sum(a*b for a, b in zip(z, g)) % 4 for g in zip(*A))
        yield sum((0, 2, 3, 1)[v] << (2*i) for i, v in enumerate(word))


def quotient(C, n):
    kernel = {v for v in C if all(x ^ v in C for x in C)}
    assert len(kernel)*8 == len(C) and 0 in C
    basis = []

    def reduce_word(x):
        for v in basis:
            x = min(x, x ^ v)
        return x

    for u in sorted(kernel):
        v = reduce_word(u)
        if v:
            basis.append(v)
    free = [i for i in range(n) if i not in {v.bit_length()-1 for v in basis}]
    assert 2**len(free)*len(kernel) == 1 << n

    def label(x):
        u = reduce_word(x)
        return sum(((u >> i) & 1) << j for j, i in enumerate(free))

    assert {label(x) for x in kernel} == {0}
    labels = sorted({label(x) for x in C})
    assert len(labels) == 8
    return len(kernel), labels, sorted(label(1 << i) for i in range(n))


def disjoint(columns):
    # H[u][v] counts assignments of disjoint supports to syndromes u,v.
    table = [[1]]
    for bit in columns:
        n = len(table)
        if bit == n:
            table = [row+row for row in table] + [row+[0]*n for row in table]
        else:
            assert bit < n
            table = [[x+y+row[j ^ bit] for j, (x, y) in enumerate(zip(row, table[i ^ bit]))]
                     for i, row in enumerate(table)]
    assert sum(map(sum, table)) == 3**len(columns)
    return table


def cosets(C, n):
    size, R, cols = quotient(C, n)
    H = disjoint(cols)
    g = [row[i]+2*row[0] for i, row in enumerate(H)]
    # The three nonzero side labels are u,v,u^v, in arbitrary order.
    low = min(g[u]+g[v]+g[u ^ v] + 6*(H[u][v]+H[u][u ^ v]+H[v][u ^ v])
              for u in range(1, len(H)) for v in range(1, u))
    total = size*sum(H[x ^ z][y ^ z] for x, y, z in product(R, repeat=3))
    assert 3*total == size*(24*H[0][0]+56*low)
    m = len(C)
    bad = (total-2*m*m+m)//2
    print("Eight cosets", n, size, H[0][0], low, bad)
    return bad


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    squares()
    full = set(nordstrom_robinson())
    short = {x >> 1 for x in full if not x & 1}
    punctured = {x >> 1 for x in short}
    assert len(full) == 256 and len(short) == len(punctured) == 128
    assert Counter((x ^ y).bit_count() for x, y in combinations(short, 2)) == {
        6: 4480, 8: 960, 10: 2688}
    assert cosets(punctured, 14) == 5376
    assert cosets(full, 16) == 32512
