"""Exact finite certificate for the nonzero diagonal of the 431 Kummer surface."""
from fractions import Fraction as Q
from itertools import product
from math import gcd

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

F = (0, -139, -634)
H = (Q(5, 4), Q(-14279023, 2), Q(-1122817707359, 4))
D = -101
r = Q(-75313433, 10144)
primes = (61, 8689)


def cubic(model, x):
    a, b, c = model
    return ((x + a)*x + b)*x + c


def mod(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


def add(P, R, d, model, m=None):
    """Chord and tangent on d y^2 = cubic. Over Z/p^2 only divide by units."""
    if P is None or R is None:
        return P or R
    x, y = P
    u, v = R
    a, b, _ = model
    if x == u and (y == -v % m if m else y == -v):
        return None
    if x == u:
        assert y == v
        num, den = 3*x*x + 2*a*x + b, 2*d*y
    else:
        num, den = v-y, u-x
    assert not m or gcd(den, m) == 1
    slope = mod(Q(num, den), m) if m else Q(num, den)
    X = d*slope*slope - a - x - u
    Y = slope*(x-X) - y
    return (mod(X, m), mod(Y, m)) if m else (X, Y)


def primitive(P, d, model, p, bound):
    """Find k|bound such that [k]P belongs to the first, but not second, formal group."""
    x, y = R = tuple(mod(t, p*p) for t in P)
    assert y % p and mod(cubic(model, x), p*p) == d*y*y % (p*p)
    for k in range(3, bound+1):
        if bound % k:
            continue
        S = R
        for bit in bin(k-1)[3:]:
            S = add(S, S, d, model, p*p)
            if bit == '1':
                S = add(S, R, d, model, p*p)
        if S[0] % p == x % p and (S[1]+y) % p == 0:
            assert S[0] != x
            return k
    raise AssertionError("no formal step")


def seed(d, points, B):
    u, w = B
    assert cubic(H, u) == d*w*w != 0
    assert all(cubic(F, x) == d*y*y != 0 for x, y in points)
    B2 = add(B, B, d, H)
    B4 = add(B2, B2, d, H)
    cols = []
    for p, n, table in zip(primes, (32, 4304), tables):
        assert mod(u+r, p) == 0 and mod((u+r)/p, p) != 0
        assert mod(w, p) == 0 and mod(w/p, p) != 0
        primitive(B4, d, H, p, p-1)
        primitive(points[0], d, F, p, n)
        s = next(i for i in range(1, p) if (D*i*i-d) % p == 0)
        if mod(s*w/(u+r), p) > p//2:
            s = -s
        assert mod(s*w/(u+r), p)**2 % p == mod((-3*r + H[0])/D, p)
        cols.append([table[mod(x, p), mod(s*y, p)] for x, y in points])
    span = {(0, 0, 0, 0)}
    for L, R in zip(*cols):
        V = L + R
        span = {tuple((x+k*y) % m for x, y, m in zip(U, V, (32, 2, 16, 2)))
                for U in span for k in range(32)}
    assert any(a % 269 for a, _ in cols[1])
    return {(b, e, c*pow(a, -1, 8) % 8) for a, b, c, e in span if a % 2 and c % 2}


def local(p, n, G, T, star):
    assert cubic(F, G[0]) % p == D*G[1]**2 % p and not cubic(F, T) % p
    table = {}
    for j in (0, 1):
        P = (T, 0) if j else None
        for i in range(n):
            assert P not in table
            table[P] = (i, j)
            P = add(P, G, D, F, p)
        assert P == ((T, 0) if j else None)
    count = 1 + sum(1 + (0 if cubic(F, x) % p == 0 else
                          1 if pow(D*cubic(F, x), p//2, p) == 1 else -1)
                    for x in range(p))
    assert count == len(table)
    for P, (i, j) in table.items():
        if P and P[1]:
            assert (pow(D*(P[0]-star), p//2, p) == p-1) == bool(i % 2)
        elif P:
            # At the starred root use the product of the other two entries.
            x = P[0]
            z = D*(x-star) if x != star else 3*x*x-139
            assert pow(z, p//2, p) == 1
    assert table[star, 0] == (n//2, 0)
    return table


tables = (local(61, 32, (36, 51), 13, 51), local(8689, 4304, (5002, 3101), 927, 6492))

seeds = """-177661  -141356515/38291 32541660484/24850859  -135/11 8/121  -2622/341 1228/116281  -1248763481/127085211 166031429134/4751588954079
-2839  117176/17 530029/578  -97/17 28/289  -3489/1369 16364/50653
-1013  151313323/22500 4150657099/843750  -25283/2025 83218/91125  -1239197/189225 5530936/82312875
-26986  -98838979531/24287400 67605922493117929/19662593292000  -357/121 128/1331  159999/13493 27482192/182061049
-30094  57139/49 1060058/343  46931/3969 36016/250047
-894802  -1590409/9 2120116/27  386475367/55461512 21955963631/584120644384
"""


def ratios(p, ys, factors):
    assert all(ys)
    for ell in factors:
        assert any(pow(y * pow(ys[0], -1, p), (p-1)//ell, p) != 1 for y in ys)


# Check the two sets of ordinate ratios. In the second group keep the entire
# 2-part fixed and exclude the zero component of order dividing 269.
for j in range(2):
    values = [P[1] for P, (i, b) in tables[0].items() if b == j and i % 2]
    assert len(values) == 16
    ratios(61, values, (2, 3, 5))
    for a in range(1, 16, 2):
        values = [P[1] for P, (i, b) in tables[1].items()
                  if b == j and i % 16 == a and i % 269]
        assert len(values) == 268
        ratios(8689, values, (2, 3, 181))
print("Both reduction groups, sign tests, starred roots and 18 ratio tests passed.")


x, y = Q(-151085, 79524), Q(43314001, 22425768)
u, w = Q(-27862041425, 89082), Q(6576876306257009, 377885844)
assert cubic(F, x) == D*y*y and cubic(H, u) == D*w*w
assert D*y*w == Q(-284870826906092394083009, 83904755128992)
for p, a, row in [(61, 51, (36, 32, 2, 51)), (8689, 6492, (5002, 3826, 1097, 2777))]:
    assert tuple(mod(t, p) for t in (x, u, (u+r)/p, D*(x-a))) == row
    assert pow(D, p//2, p) == pow(row[3], p//2, p) == p-1
    k = mod(-3*r + H[0], p)
    assert mod(cubic(H, -r)/p**4, p) != 0 and k != 0
    assert mod(3*r*r - 2*H[0]*r + H[1], p**2) == 0
    assert pow(k, p//2, p) == p-1
    print(f"d = {D}, p = {p}, residues {row}, invariant 1/2")


d = -30094
x, y, u, w = Q(46931, 3969), Q(36016, 250047), Q(57139, 49), Q(1060058, 343)
assert cubic(F, x) == d*y*y and cubic(H, u) == d*w*w
assert d*y*w == Q(-1148960298439232, 85766121)
for p, a, row in [(61, 51, (36, 32, 55, 10)), (8689, 6492, (3265, 3826, 730, 5074))]:
    assert tuple(mod(t, p) for t in (x, u, (u+r)/p, d*(x-a))) == row
    assert pow(d, p//2, p) == pow(row[3], p//2, p) == p-1
    print(f"d = {d}, p = {p}, residues {row}, invariant 1/2")


# Each row gives d, then (u,w), then one or more pairs (x,y) on that twist.
covered = set()
for line in seeds.splitlines():
    d, *coords = line.split()
    assert len(coords) >= 4 and len(coords) % 2 == 0
    values = list(map(Q, coords))
    labels = seed(int(d), list(zip(values[2::2], values[3::2])), values[:2])
    print(f"d = {d}, labels {sorted(labels)}")
    covered.update(labels)
assert covered == set(product(range(2), range(2), (1, 3, 5, 7)))
print("All 16 simultaneous labels covered with primitive formal steps.")
