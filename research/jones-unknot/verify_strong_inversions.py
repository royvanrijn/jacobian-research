"""Screen the prime lifts through nine crossings. Pure integer arithmetic.

Inputs are the braid notation and z^2 Conway coefficient from KnotInfo
and the exceptional grading grids from Kotelskiy–Watson–Zibrowius.
See STRONG_INVERSION_JONES.md for data conventions and proof.
"""

from collections import Counter
from itertools import permutations

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


# KnotInfo complete workbook, columns A, AS, [z^2] from BU. A digit i
# denotes sigma_i and a,b,c,d denote the inverses in that order.
BRAIDS = """
3_1 111 1
4_1 1b1b -1
5_1 11111 3
5_2 1112a2 2
6_1 112ac2c -2
6_2 111b1b -1
6_3 11b1bb 1
7_1 1111111 6
7_2 1112a23b3 3
7_3 111112a2 5
7_4 112a223b3 4
7_5 11112a22 4
7_6 11b13b3 1
7_7 a2a2c2c -1
8_1 112a23bd3d -3
8_2 11111b1b 0
8_3 112ac2cd3d -4
8_4 aaa2a23b3 -3
8_5 111b111b -1
8_6 11112ac2c -2
8_7 aaaa2a22 2
8_8 aaab13b33 2
8_9 111b1bbb -2
8_10 aaa2aa22 3
8_11 112a22c2c -1
8_12 1b13bd3d -3
8_13 11b1bbc2c 1
8_14 1112a2c2c 0
8_15 11b132223 4
8_16 aa2aa2a2 1
8_17 11b1b1bb -1
8_18 1b1b1b1b 1
8_19 11121112 5
8_20 111baaab 2
8_21 1112aa22 0
9_1 111111111 10
9_2 1112a23b34c4 4
9_3 11111112a2 9
9_4 111112a23b3 7
9_5 112a223b34c4 6
9_6 1111112a22 7
9_7 11112a23b33 5
9_8 11b1bc24c4 0
9_9 111112a222 8
9_10 112a22223b3 8
9_11 aaaa2ac2c 4
9_12 11b13b34c4 1
9_13 11112a223b3 7
9_14 aab13b3d3d -1
9_15 aaab13bd3d 2
9_16 111122a222 6
9_17 a2a222c2c -2
9_18 1112a2223b3 6
9_19 a2a223bd3d -2
9_20 111b13b33 2
9_21 aab1b3bd3d 3
9_22 a2a2c222c -1
9_23 1112a223b33 5
9_24 11b13bbb3 1
9_25 11b1322d3d 0
9_26 aaa2a2c2c 0
9_27 11b1bb3b3 0
9_28 11b13bb33 1
9_29 1bb3b1b3b 1
9_30 aa22a2c2c -1
9_31 11b1b3b33 2
9_32 aac2ca2a2 -1
9_33 ac2ca22a2 1
9_34 a2a2c2a2c -1
9_35 112a223bb4c243 7
9_36 aaa2aac2c 3
9_37 11b13bad3b3d -3
9_38 1122c2a2332 6
9_39 aab132adc2cd 2
9_40 1b13b13b3 -1
9_41 aab1322dc2cd 0
9_42 aaa211c2c -2
9_43 111211c2c 1
9_44 1112aac2c 0
9_45 aab1bac2c 2
9_46 a2a2cb1bc -2
9_47 a2a232a23 -1
9_48 aab1ba3b1b3 3
9_49 11211c2a233 6
"""

# KWZ, Table 1 and pp. 239–243. Name, signed slope, number of boxes
# with multiplicity, expected Euler span, then one entry per row.
# Rows start at the top, columns at zero. An entry j:abc has successive
# multiplicities a,b,c from column j. Origins do not affect the test.
GRIDS = """
8_2 -8 8 10 0:111 4:221
8_2 -8 8 12 0:11 3:111 7:111
8_14 4 15 14 0:11 3:142 7:131 12:1
8_14 4 15 17 0:11 4:22 8:32 12:21 16:1
8_21 -4 7 11 0:11 4:22 8:1
8_21 -4 7 11 0:11 3:12 7:11
9_8 -4 15 13 0:111 4:232 8:221
9_8 -4 15 20 0:11 4:21 8:21 12:21 16:21 20:1
9_25 -4 23 15 0:121 4:351 8:341 12:11
9_26 4 23 15 0:11 3:133 7:253 11:121
9_26 4 23 17 0:11 3:132 7:252 11:131 16:1
9_27 0 24 17 0:1 3:131 7:252 11:241 15:11
9_27 0 24 15 0:121 4:352 8:341 12:11
9_41 0 24 19 0:1 3:12 6:122 10:232 14:231 18:11
9_44 0 8 12 0:11 4:22 8:11
"""


# Taylor arithmetic at t=1 through (t-1)^2, with no division until the end.
ZERO = (0, 0, 0)
ONE = (1, 0, 0)
T = (1, 1, 0)
TI = (1, -1, 1)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y, strict=True))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


def mul(x, y):
    a, b, c = x
    d, e, f = y
    return (a*d, a*e+b*d, a*f+b*e+c*d)


def det(mat):
    total = ZERO
    for p in permutations(range(len(mat))):
        term = ONE
        for i, j in enumerate(p):
            term = mul(term, mat[i][j])
        odd = sum(j > k for i, j in enumerate(p) for k in p[i+1:]) % 2
        total = (sub if odd else add)(total, term)
    return total


def choose2(n):
    return n*(n-1)//2


def a2(word):
    gens = [int(c) if c in "1234" else 96-ord(c) for c in word]
    assert all(1 <= abs(i) <= 4 for i in gens)
    n = 1+max(map(abs, gens))
    m = [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]
    # Multiply the unreduced matrices in written order by acting on columns
    # of the representation from the rightmost letter to the leftmost.
    for gen in reversed(gens):
        i = abs(gen)-1
        x, y = m[i:i+2]
        if gen > 0:
            z = [add(u, mul(T, sub(v, u))) for u, v in zip(x, y, strict=True)]
            m[i:i+2] = z, x
        else:
            z = [add(v, mul(TI, sub(u, v))) for u, v in zip(x, y, strict=True)]
            m[i:i+2] = y, z
    # At t=1 the permutation must consist of one cycle.
    perm = [[e[0] for e in row].index(1) for row in m]
    orbit = []
    j = 0
    while j not in orbit:
        orbit.append(j)
        j = perm[j]
    assert j == 0 and len(orbit) == n
    # Quotient by the all-ones vector using the last coordinate as base.
    mat = [[sub(ONE if i == j else ZERO, sub(m[i][j], m[-1][j]))
            for j in range(n-1)] for i in range(n-1)]
    a, b, c = det(mat)
    assert a == n
    d = choose2(n)
    e = sum(choose2(i) for i in range(n))
    shift, rem = divmod(b-d, n)
    assert rem == 0
    coeff, rem = divmod(c-e-shift*d, n)
    assert rem == 0
    return coeff-choose2(shift)


def euler(rows):
    # KWZ use delta=q/2-h. A copy of V contributes 1+t^2-t^3-t^5
    # after choosing the leftmost term positive at the origin.
    out = Counter()
    count = 0
    for down, row in enumerate(rows):
        start, digits = row.split(":")
        for col, digit in enumerate(digits, start=int(start)):
            count += int(digit)
            for dx in (0, 2, 3, 5):
                out[col-down+dx] += int(digit)*(-1)**(col+dx)
    return count, {q: v for q, v in out.items() if v}


def main():
    assert mul(T, TI) == ONE
    assert a2("1") == a2("12") == 0
    assert a2("111") == a2("aaa") == 1
    assert a2("1b1b") == -1
    try:
        a2("11")
    except AssertionError:
        pass
    else:
        raise AssertionError("accepted a two-component closure")

    table = {}
    for line in BRAIDS.strip().splitlines():
        name, word, expected = line.split()
        assert name not in table
        table[name] = a2(word)
        assert table[name] == int(expected)
    assert set(table) == {f"{c}_{i}" for c, size in enumerate((1, 1, 2, 3, 7, 21, 49), 3)
                          for i in range(1, size+1)}
    passing = [k for k, v in table.items() if v == 0]
    print("Braid closures, a2 zero:", len(table), len(passing))

    # A single box realizes the k=4 Euler target. Two boxes displaced
    # by (h,delta)=(1,-1) give nonzero rank with zero Euler polynomial.
    assert euler(["0:1"]) == (1, {0: 1, 2: 1, 3: -1, 5: -1})
    assert euler(["0:1", "1:1"]) == (2, {})
    observed = Counter()
    for line in GRIDS.strip().splitlines():
        name, k, number, width, *rows = line.split()
        observed[name] += 1
        count, coeff = euler(rows)
        assert count == int(number)
        assert abs(sum(v*(-1)**(j % 2) for j, v in coeff.items())) == abs(int(k))
        span = max(coeff)-min(coeff)
        assert span == int(width)
        assert span > abs(int(k))+1
        print(name, observed[name], "k", k, "rank", 4*count, "Euler span", span)
    single = {"9_25", "9_41", "9_44"}
    assert observed == Counter({k: 1 if k in single else 2 for k in passing})
    print("Excluded grading grids:", sum(observed.values()))


if __name__ == "__main__":
    main()
