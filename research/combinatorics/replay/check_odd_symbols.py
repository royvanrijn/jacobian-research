"""Exact curve and Kurihara number checks. Run with sage -python, assertions on."""
from itertools import combinations
from math import gcd, prod
from sage.all import EllipticCurve, GF, QQ, ZZ


def check_curve(coefficients, conductor, t, point):
    E = EllipticCurve(coefficients)
    assert E.conductor() == conductor
    assert E.discriminant() == -conductor**t
    assert E(*point).order() == t
    assert E.change_ring(GF(2)).cardinality() == t
    symbol = E.modular_symbol(+1, implementation="sage")
    assert E.lseries().L_ratio() == symbol(0) == 1 / QQ(t)
    print(conductor, E.discriminant(), t, symbol(0))
    return E, symbol


if not __debug__:
    raise RuntimeError("Enable assertions.")

E, symbol = check_curve([0, -1, 1, -10, -20], 11, 5, (5, 5))
check_curve([1, -1, 1, -1, -14], 17, 4, (7, 13))
assert E.ap(3) == -1 and E.ap(17) == -2

# The four primes in order, and generators specifying the mod-three weights.
primes = (67, 79, 97, 103)
weights = {}
for p, g in zip(primes, (2, 3, 5, 5)):
    assert ZZ(p).is_prime() and p % 3 == 1
    invariants = E.change_ring(GF(p)).abelian_group().invariants()
    assert sum(1 for d in invariants if d % 3 == 0) == 1
    v = [0] * p
    r = 1
    for i in range(p - 1):
        assert i == 0 or r != 1
        v[r] = i % 3
        r = (r * g) % p
    assert r == 1
    weights[p] = v

# A convergent edge with bottom row (x,y) has the same plus integral
# as the edge 0 -> -1/r for r=y/x mod 11. For x=0 use infinity -> 0.
# Negating both endpoints leaves the real part unchanged, allowing
# either sign of the edge determinant. At r=0 the endpoint is infinity.
F = GF(3)
edge = [-symbol(0)] + [symbol(1 / QQ(i)) - symbol(0) for i in range(1, 11)]
edge.append(symbol(0))
table = [[int(F(edge[(y * pow(x, -1, 11)) % 11 if x else 11]))
          for y in range(11)] for x in range(11)]
unit = int(F(symbol(0)))


def manin(a, n):
    x, y, value = 0, 1, unit  # infinity -> 0
    while a:
        q, r = divmod(n, a)
        n, a = a, r
        x, y = y, (q * y + x) % 11
        value += table[x][y]
    return value % 3


# Check the fast Manin path against all unit symbols at the six pair levels.
pairs = []
for p, q in combinations(primes, 2):
    n = p * q
    total = 0
    for a in range(1, n):
        if gcd(a, n) == 1:
            value = int(F(symbol(QQ(a) / n)))
            assert value == manin(a, n)
            total += weights[p][a % p] * weights[q][a % q] * value
    pairs.append(total % 3)
assert pairs == [2, 0, 0, 0, 1, 1]
print("Pair residues", pairs)

# At level 52,882,363 use a < n/2 by evenness of both factors.
n = prod(primes)
A, B, C, D = (weights[p] for p in primes)
total = count = 0
for a in range(1, n // 2 + 1):
    w = A[a % 67] * B[a % 79] * C[a % 97] * D[a % 103]
    if w:
        total += w * manin(a, n)
        count += 1
assert 2 * count == prod(2 * (p - 1) // 3 for p in primes)
four = (2 * total) % 3
print(n, "residue", four)
assert unit == 2 and four == 1
assert four * unit % 3 == pairs[0] * pairs[5] % 3
