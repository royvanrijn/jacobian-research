"""Exact integer checks for LEHMER_TANGENT_DIRECTIONS.md, D1 and D2."""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def sigma(n, k):
    return sum(d**k for d in range(1, n + 1) if n % d == 0)


def multiply(a, b):
    # Both vectors are truncated at the required degree.
    require(len(a) == len(b), "different truncations")
    return [sum(a[i] * b[n - i] for i in range(n + 1)) for n in range(len(a))]


def counts(bound):
    s = [0] + [sigma(n, 3) for n in range(1, bound + 1)]
    s2 = [0 if n % 2 else s[n // 2] for n in range(bound + 1)]
    f = [x - y for x, y in zip(s, s2)]
    a = [256*y - 16*x for x, y in zip(s, s2)]
    a[0] = 1
    return multiply(f, multiply(f, f)), multiply(f, multiply(a, a))


# F4 with 2 denoting a primitive cube root and 3 its square.
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
SPLIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
HEXA = ((1, 1, 1), (1, 2, 3), (1, 3, 2))
SPACE = list(product(range(4), repeat=3))


def act(matrix, x):
    return tuple(MUL[a][x[0]] ^ MUL[b][x[1]] ^ MUL[c][x[2]] for a, b, c in matrix)


def directions():
    bound = 11
    f3, w = counts(bound)
    # Work in half-norm units. nz is B/4 for a specified second digit.
    zero, unit, nz = ([0] * (2*bound + 1) for _ in range(3))
    zero[0] = 1
    for j in range(1, 2*bound + 1):
        if j % 2:
            nz[j] = 2*sigma(j, 1)
        elif j % 4:
            unit[j] = 8*sigma(j // 2, 1)
        else:
            zero[j] = 24*sigma(j // (j & -j), 1)

    @lru_cache(None)
    def series(weight, units):
        a = [1] + [0] * (2*bound)
        for factor in [nz]*weight + [unit]*units + [zero]*(6-weight-units):
            a = multiply(a, factor)
        return a

    for matrix, expected in ((SPLIT, {0: 1350, 2: 15}), (HEXA, {0: 1359, 1: 6})):
        conjugate = [[MUL[a][a] for a in row] for row in matrix]
        classes = Counter()
        cosets = Counter()
        digits = [(r, act(conjugate, r)) for r in SPACE]
        for xi in SPACE:
            mask = xi + act(matrix, xi)
            weight = sum(bool(x) for x in mask)
            for eta in SPACE:
                vector = xi + eta
                if next((x for x in vector if x), 0) != 1:
                    continue
                # One vector per projective line, with leading 1.
                hist = Counter()
                for r, dr in digits:
                    correction = r + tuple(x ^ y for x, y in zip(eta, dr))
                    hist[sum(not u and bool(v) for u, v in zip(mask, correction))] += 1
                if matrix == HEXA and weight == 0:
                    cosets[hist[1], hist[3], hist[5]] += 1
                degree_one = sum(t*series(weight, j)[2] for j, t in hist.items())
                e, rem = divmod(degree_one, 8)
                require(rem == 0, "source orbit size")
                classes[e] += 1
                for n in range(1, bound + 1, 2):
                    raw = sum(t*series(weight, j)[2*n] for j, t in hist.items())
                    require(raw == 8*(512*f3[n] + e*w[n]), (matrix, vector, n))
        require(classes == expected, classes)
        if matrix == HEXA:
            require(cosets == {(1, 10, 21): 6, (0, 8, 24): 15}, cosets)
    print("PASS 1365 directions per family, all correction digits, odd degrees 1 through 11")


TABLE = [
    (7, 426, 4, 1176), (15, 142, 28, 1160), (23, 478, 92, 840),
    (31, 40, 96, 1376), (39, 486, 92, 808), (47, 476, 72, 784),
    (55, 410, 36, 1752), (63, 50, 100, 120), (71, 314, 20, 856),
    (79, 4, 104, 1136), (87, 342, 44, 1640), (95, 422, 92, 1064),
]


def certificates():
    f3, w = counts(96)
    for n in range(1, 7, 2):
        require(w[n] + 176896*f3[n] == sigma(n, 11), ("level four", n))
    rows = []
    for n in range(7, 97, 8):
        g = sum(sigma(b, 1)*sigma(n-4*b, 1) for b in range(1, n//4 + 1, 2))
        s = sigma(n, 11)
        rows.append((n, f3[n] % 512, g % 128, s % 2048))
        require((2*g + s) % 32 == 0, ("first congruence", n))
        require((4*f3[n] - 80*g - 191*s) % 2048 == 0, ("second congruence", n))
    require(rows == TABLE, "Sturm table")
    print("PASS complete projected Sturm bounds 6 and 96")


def odd_pair(n):
    # Entry i is sigma_1(2i+1) mod 128, for 2i+1 < n.
    x = bytearray(n // 2)
    for d in range(1, n, 2):
        for i in range(d // 2, len(x), d):
            x[i] = (x[i] + d) & 127
    return sum(x[b // 2]*x[(n-4*b) // 2] for b in range(1, n//4 + 1, 2)) % 128


def example():
    for n, _, g, _ in TABLE:
        require(odd_pair(n) == g, ("sieve control", n))
    p = 22642687
    require(all(p % d for d in range(2, isqrt(p) + 1)), "trial division")
    require(p + 1 == 691 * 2**15, "progression")
    g = odd_pair(p)
    require(g == 32 and (3*((p+1) // 2**14) + g//16) % 8 == 4, "branch test")
    print(f"PASS p={p}, g mod 128 = {g}, T / 2^14 mod 8 = 4")


if __name__ == "__main__":
    directions()
    certificates()
    example()
