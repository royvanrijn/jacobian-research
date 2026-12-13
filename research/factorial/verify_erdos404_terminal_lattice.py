"""Reconstruct the physical phase lattices and certify Gaussian bounds.

Run under Python 3.12 from the repository root. Pipe stdout to the
companion integer enumerator, which must also pass. No reduction library
or floating-point operations are used in either part of the proof.
"""
from fractions import Fraction
from math import factorial
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions for this verifier")

P = 257
DIM = 79
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
SECOND = (0, 14, 60, 64, 71, 186, 208, 220, 237, 246)
SPARE = [i for i in range(P) if i not in ANCHORS + SECOND]
PREC = 1 << 240
SCALE = 1 << 23
UNIT = 1 << 64
BASIS = Path(__file__).with_name("erdos404_terminal_bases.txt")


def alphabets():
    assert len(SPARE) == 238 and set(ANCHORS).isdisjoint(SECOND)
    for offsets in (ANCHORS, SECOND):
        covered = {0}
        for i in offsets:
            covered |= {(a + factorial(i)) % P for a in covered}
        assert len(covered) == P


def product(a, b, c, d):
    """Endpoints of [a,b] times [c,d], before rounding."""
    values = (a*c, a*d, b*c, b*d)
    return min(values), max(values)


def ldlt(rows, modulus):
    # Gram matrix of rows divided by modulus. Lower-triangular storage.
    lo = [[0]*DIM for _ in range(DIM)]
    hi = [[0]*DIM for _ in range(DIM)]
    for i, row in enumerate(rows):
        for j in range(i+1):
            t = sum(x*y for x, y in zip(row, rows[j])) * PREC // modulus**2
            lo[i][j], hi[i][j] = t, t+1
    mu = [[0]*i for i in range(DIM)]
    diagonal = []
    upper = 1
    for i in range(DIM):
        low, high = lo[i][i], hi[i][i]
        assert low > 0
        upper *= high
        diagonal.append(low)
        for k in range(i+1, DIM):
            a, b = lo[k][i], hi[k][i]
            left = a*PREC // (high if a >= 0 else low)
            right = b*PREC // (low if b >= 0 else high) + 1
            v = ((left+right)*(1 << 31) + PREC//2) // PREC
            assert (v-1)*PREC <= (left << 32) and (right << 32) <= (v+1)*PREC
            mu[k][i] = v
            for j in range(i+1, k+1):
                small, large = product(left, right, lo[j][i], hi[j][i])
                lo[k][j] += (-large)//PREC
                hi[k][j] -= small//PREC
    return diagonal, mu, upper


def basis(stream, j, k):
    modulus = P**(16+j)
    sites = SPARE[DIM*k:DIM*(k+1)]
    a, b = 1, 0
    xrow, yrow = [], []
    for i in range(P):
        if i:
            a, b = a*(i-P*j) % modulus, (a+b*(i-P*j)) % modulus
        if i in sites:
            xrow.append(a)
            yrow.append(b)
    # Choose the first two sites as pivots. The first is a unit.
    xrow = [x*pow(xrow[0], -1, modulus) % modulus for x in xrow]
    if j > 1:
        yrow = [(y-yrow[0]*x) % modulus for x, y in zip(xrow, yrow)]
        inv = pow(yrow[1], -1, modulus)
        yrow = [y*inv*P**17 % modulus for y in yrow]
        xrow = [(x-xrow[1]//P**17*y) % modulus for x, y in zip(xrow, yrow)]
        assert yrow[:2] == [0, P**17]
    else:
        yrow = [0]*DIM
    assert xrow[0] == 1
    rows = []
    for _ in range(DIM):
        a, b, *extra = map(int, next(stream).split())
        row = [(a*x+b*y+modulus//2) % modulus - modulus//2
               for x, y in zip(xrow, yrow)]
        for col, t in zip(extra[::2], extra[1::2], strict=True):
            assert 0 <= col < DIM
            row[col] += modulus*t
        rows.append(row)
    diag, mu, upper = ldlt(rows, modulus)
    # Independent lattice vectors with index strictly below two.
    assert upper*P**(2*(15+2*j)) < 4*PREC**DIM
    return diag, mu


def normalizer(j):
    a, b = 0, 10**9
    while b-a > 1:
        mid = (a+b)//2
        if mid**DIM * P**(2*(15+2*j)) <= 10**(9*DIM):
            a = mid
        else:
            b = mid
    return a


def ceil_div(x, y):
    return -(-x//y)


def exp_neg(x, y):
    # Upper bound in units 2^-64 via (1 + x/(y*2^30))^(-2^30).
    assert x >= 0 and y > 0
    a = y << 30
    v = ceil_div(UNIT*a, a+x)
    for _ in range(30):
        v = ceil_div(v*v, UNIT)
    return v


def log_theta(diagonal, t):
    # Argument x = t * diagonal / (100 * SCALE) is at least 1/4.
    assert 4*t*diagonal >= 100*SCALE
    # For |i| >= 16 use exp(-x i^2) <= 2^(-4 |i|).
    z = UNIT + 4 + 2*sum(exp_neg(i*i*t*diagonal, 100*SCALE)
                         for i in range(1, 16))
    assert UNIT <= z <= 4*UNIT
    a = ceil_div((z-UNIT)*UNIT, z+UNIT)
    # log(z/UNIT) by the odd-power series at (z-UNIT)/(z+UNIT).
    term, result = a, 0
    for i in range(22):
        result += ceil_div(2*term, 2*i+1)
        term = ceil_div(term*a*a, UNIT**2)
    return result + ceil_div(2*term*UNIT**2, 45*(UNIT**2-a*a))


def prove():
    alphabets()
    denominator = 3*sum(normalizer(j) for j in range(1, 17))
    assert denominator == 1111708329
    total, length = Fraction(), Fraction()
    pi_squared_lower = Fraction(98695, 10000)
    with BASIS.open() as stream:
        for j in range(1, 17):
            g = normalizer(j)
            for k in range(3):
                exceptional = j == 1 and k == 2
                t = 530 if exceptional else 584 + 6*j
                radius = SCALE*(2260 - 35*(j-1) + 390*exceptional)//1000
                diag, mu = basis(stream, j, k)
                rounded = [d*SCALE*10**9//(PREC*g) for d in diag]
                print(radius)
                for d, row in zip(rounded, mu):
                    print(d, *row)
                z = sum(log_theta(d, t) for d in rounded)
                exponent = pi_squared_lower*denominator/10**9 - Fraction(t, 100)
                assert exponent > 0
                total += Fraction(g, denominator) * (
                    Fraction(z, UNIT) - exponent*radius/SCALE)
                length += Fraction(g*radius, 10**9*SCALE)
        assert not stream.read().strip()
    assert length > Fraction(24353, 10000)
    assert total < -Fraction(212, 1000)
    assert exp_neg(212, 1000)*1000 < UNIT*809
    assert exp_neg(98695*24353, 2*10**8)*10**7 < 61*UNIT
    print("Conditional on the minimum check: log mass < -0.212, "
          "sum of squared distances >= 2.4353", file=sys.stderr)


if __name__ == "__main__":
    prove()
