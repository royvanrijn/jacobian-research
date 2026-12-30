"""Exact projected second-order trifference certificates. Run with Python 3."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

HERE = Path(__file__).parent


@cache
def K(n, i, w):
    return sum((-1)**a * 2**(i-a) * comb(w, a) * comb(n-w, i-a)
               for a in range(i+1))


def binom(n, i):
    return comb(n, i) if 0 <= i <= n else 0


def balance(n, i, w, j):
    b = n-w-j
    return (w*binom(b, i-w+1) + j*binom(b, i-w)
            - 2*b*binom(b-1, i-w))


def cases(n):
    if n == 20:
        return ("zero", "four")
    if n == 24:
        return ("zero", "both", "six")
    return ("any",)


def cells(n, case):
    for w in [0, *range(3, n+1)]:
        if case != "zero" or w % 3 == 0:
            for j in [0, *range(3, n-w+1)]:
                yield w, j


def forms(n, case):
    """Yield name, equality flag, lower bound and coefficient of Y[w,j]."""
    def B(i, w, j):
        return 0 if j else K(n, i, w)

    def G(w, j):
        return K(n-3, 1, w) if j == 3 else 0

    yield "unit", True, 1, lambda w, j: int(j == 0)
    for i in (1, 2):
        yield f"B{i}", True, 0, lambda w, j, i=i: B(i, w, j)
    for i in (3, 4, 5):
        yield f"S{i}", i < 5, 0, lambda w, j, i=i: (j == i)-F(B(i, w, j), 3**(i-1))
    yield "tri", False, 0, lambda w, j: F(2*B(3, w, j), 9)-G(w, j)
    yield "lines", False, -F(16*((n-1)//4), 9), lambda w, j: F(8*B(4, w, j), 81)-G(w, j)
    for a in range(n):
        for i in range(1, n-a+1):
            eq = case == "zero" and a == 3 and i % 3 == 2
            yield f"R{a}.{i}", eq, 0, lambda w, j, a=a, i=i: K(n-w, i, j) if w == a else 0
    for a, i in ((3, 2), (4, n-4), (5, n-5)):
        yield f"C{a}.{i}", False, 0, lambda w, j, a=a, i=i: K(n-j, i, w) if j == a else 0
    for i in range(n):
        yield f"D{i}", True, 0, lambda w, j, i=i: balance(n, i, w, j)
    if n >= 16:
        h = 6 if n < 20 else 7 if n < 24 else 8
        assert (3**h-2)**2 * 9**n >= 9**(2*(h-1)) * 5**n
        for i in range(3, n+1):
            yield f"U{i}", False, 0, lambda w, j, i=i: F(B(i, w, j), 3**h)-(w == 0 and j == i)
    if case in ("four", "six"):
        yield "mass", False, F(4 if case == "four" else 6, 9), lambda w, j: int(not j and w % 3 != 0)
    if case == "both":
        for i in (1, 2):
            yield f"res{i}", False, F(2, 9), lambda w, j, i=i: int(not j and w % 3 == i)


def combine(n, case, prices):
    total = {c: 0 for c in cells(n, case)}
    bound = 0
    used = set()
    for label, eq, low, coeff in forms(n, case):
        if label not in prices:
            continue
        v = prices[label]
        assert label not in used and (eq or v >= 0), (n, case, label)
        used.add(label)
        bound += low*v
        for cell in total:
            total[cell] += v*coeff(*cell)
    assert used == prices.keys()
    return bound, total


def verify_duals(data):
    remaining = {(n, case) for n in range(6, 28) for case in cases(n)}
    for block in data.strip().split("\n\n"):
        header, *rows = block.splitlines()
        length, case, scale = header.split()
        n, scale = int(length), int(scale)
        assert scale > 0 and (n, case) in remaining
        remaining.remove((n, case))
        prices = {}
        for row in rows:
            key, value = row.split()
            assert key not in prices
            prices[key] = int(value)
        bound, total = combine(n, case, prices)
        for (w, j), value in total.items():
            assert value <= scale*3**w, (n, case, w, j)
        low = F(bound, scale)
        assert low > 0 and low**2 > 5**n
        print(n, case, "3^n P >=", low//1)
        floors = {10: 3328, 12: 15673, 14: 81534, 16: 391884}
        if n in floors:
            assert low >= floors[n]
            assert ((floors[n]+8)//9)*5**((16-n)//2) >= 43543
        if n == 24 and case == "zero":
            assert low > 5**12 * F(100004, 100000)
    assert not remaining
    assert (390625*7)**2 > 5*(27*45290)**2
    assert (3**9-2)**2 * 9**28 >= 9**16 * 5**28
    assert 5**4*(3**4-2) >= 43543
    for r in (3, 4):
        for j in range(3, r+1):
            count = F(25**r + 25**(r-j)*(6*7**j + 2*(-2)**j), 9)
            assert count*5**(8-2*r) >= 43543


def verify_gap(data):
    # Raw ordered pair counts M, multiplied by one common denominator d.
    n, k = 28, 10
    first, *rows = data.splitlines()
    d = int(first)
    assert d > 0
    table = [[0]*(n+1) for _ in range(n+1)]
    for line in rows:
        w, j, x = map(int, line.split())
        assert w >= 0 and j >= 0 and w+j <= n and x > 0
        assert w not in (1, 2) and j not in (1, 2) and not table[w][j]
        table[w][j] = x
    assert table[0][0] == d and table[3][0] % d != 0
    A, B = [row[0] for row in table], table[0]
    assert [sum(A[i::3]) for i in range(3)] == [x*d*3**(k-2) for x in (5, 2, 2)]
    assert B[3] == B[4] == 40*d
    assert sum(K(n-3, 1, w)*table[w][3] for w in range(n-2)) == 16*5*3**(k-2)*d
    assert all(sum(table[w][j]*balance(n, i, w, j)
                   for w, j in cells(n, "any")) == 0 for i in range(n))

    for flip, matrix, rank in ((False, table, k), (True, list(zip(*table)), n-k)):
        for w, row in enumerate(matrix):
            b = n-w
            for i in range(b+1):
                moment = sum(K(b, i, j)*row[j] for j in range(b+1))
                assert moment >= 0
                if w == 0:
                    assert moment == 3**(n-rank)*matrix[i][0]
            if not w:
                continue
            assert sum(row) >= 3**max(0, b-rank+1)*row[0]
            if flip and w in (3, 4):
                assert sum(row) == 3**(k+1-w)*row[0]
            if flip and b <= 23:
                assert sum(row) <= 3**(b//2)*row[0]
            if not flip and w <= 23:
                assert sum(row) <= 3**(b-k+w//2)*row[0]

    top = [sum(K(n-w, n-w, j)*table[w][j] for j in range(n-w+1)) for w in range(n+1)]
    assert [w for w, v in enumerate(top) if v] == [13, 14, 21, 22]
    numerator = F(sum(3**w*sum(row) for w, row in enumerate(table)), d*3**(n-k))
    assert 913867 < numerator < 913868
    ratio = numerator / (9**k * F(5, 9)**14)
    assert ratio < F(983, 1000)
    print("28 formal count", numerator//1, "< N <", numerator//1+1)


def joint(s, x):
    # Return the all-zero count, then the four counts indexed by vanishing form.
    n = len(s)
    weights = [sum((a*u+b*v) % 3 != 0 for u, v in zip(s, x))
               for a, b in ((1, 0), (0, 1), (1, 1), (1, -1))]
    u = sum(weights)//3
    assert 3*u == sum(weights)
    return (n-u, *(u-w for w in weights))


def yang(profile):
    """Expand the unnormalized full second-order substitution."""
    result = Counter()
    for powers, count in profile.items():
        terms = {(0,)*5: count}
        for i, exponent in enumerate(powers):
            for _ in range(exponent):
                new = Counter()
                for key, value in terms.items():
                    for j in range(5):
                        orthogonal = not i or j == (0, 2, 1, 4, 3)[i]
                        coeff = 1 if not j else (2 if orthogonal else -1)
                        new[key[:j]+(key[j]+1,)+key[j+1:]] += coeff*value
                terms = new
        result.update(terms)
    return result


def control(rows):
    rows = [tuple(map(int, row)) for row in rows]
    n = len(rows[0])
    words = list(product(range(3), repeat=n))
    dual = [v for v in words if all(sum(a*b for a, b in zip(v, r)) % 3 == 0 for r in rows)]
    code = [v for v in words if all(sum(a*b for a, b in zip(v, r)) % 3 == 0 for r in dual)]
    profile = Counter(joint(s, x) for s in code for x in code)
    target = Counter(joint(a, b) for a in dual for b in dual)
    assert yang(profile) == Counter({key: len(code)**2*v for key, v in target.items()})
    direct = sum(all(u or not v for u, v in zip(s, x)) for s in code for x in code)
    assert direct == sum(count for key, count in profile.items() if not key[1])
    mixed = Counter((sum(map(bool, s)), sum(map(bool, v))) for s in code for v in dual
                    if not any(a*b for a, b in zip(s, v)))
    assert direct*3**n == len(code)*sum(count*3**w for (w, j), count in mixed.items())
    pairs = Counter()
    for (z, i, *rest), count in profile.items():
        pairs[n-z-i, i] += count
    for w in range(n+1):
        for i in range(n-w+1):
            value = sum(K(n-w, i, j)*mixed[w, j] for j in range(n-w+1))
            assert 3**(n-w)*pairs[w, i] == len(code)*value
    for i in range(n):
        assert not sum(v*balance(n, i, w, j) for (w, j), v in mixed.items())
    return direct


if __name__ == "__main__":
    assert control(["1011", "0112"]) == 25
    control(["100110", "010101", "001011"])
    verify_duals((HERE / "trifferent_dual.txt").read_text())
    verify_gap((HERE / "trifferent_projection.txt").read_text())
