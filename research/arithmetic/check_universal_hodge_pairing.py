"""Exact fibre checks for the square of a principally polarized fivefold.

The exterior algebra calculation uses ordered one-forms x1,y1,x2,y2 on
each symplectic block. No contribution from the moduli base is computed.
"""

from fractions import Fraction
from functools import cache
from math import comb, factorial, prod

G = 5
# Each tuple lists signed basis wedges in increasing order.
THETA1 = ((1, (0, 1)),)
THETA2 = ((1, (2, 3)),)
ETA = ((1, (0, 3)), (-1, (1, 2)))


def triples(n):
    for a in range(n + 1):
        for b in range(n - a + 1):
            yield a, b, n - a - b


def block_product(left, right):
    value = 0
    for s, ij in left:
        for t, kl in right:
            if len(set(ij + kl)) == 4:
                swaps = sum(i > k for i in ij for k in kl)
                value += s * t * (-1)**swaps
    return value


def block_integrals():
    for a, b, c in triples(2):
        factors = [THETA1] * a + [THETA2] * b + [ETA] * c
        yield (a, b, c), block_product(*factors)


BLOCK = dict(block_integrals())


@cache
def integral(g, powers):
    """Expand ordinary powers and integrate the first four real directions."""
    if sum(powers) != 2 * g or min(powers) < 0:
        raise ValueError("expected complementary powers")
    if g == 0:
        return 1
    answer = 0
    for local, value in BLOCK.items():
        remaining = tuple(p - l for p, l in zip(powers, local))
        if value and min(remaining) >= 0:
            choices = prod(comb(p, l) for p, l in zip(powers, local))
            answer += choices * value * integral(g - 1, remaining)
    return answer


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(Fraction, row))
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in pivots:
                pivots[i] = [x / v[i] for x in v]
                break
            v = [x - v[i] * y for x, y in zip(v, pivots[i])]
    return len(pivots)


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def check():
    if BLOCK[1, 1, 0] != 1 or BLOCK[0, 0, 2] != -2:
        raise ArithmeticError(BLOCK)
    for g in (G - 1, G):
        for p in triples(2 * g):
            a, b, c = p
            # Exponential generating polynomial (uv - w^2)^g.
            coeff = (-1)**(c // 2) * comb(g, a) if a == b else 0
            if integral(g, p) != coeff * factorial(a) * factorial(b) * factorial(c):
                raise ArithmeticError((g, p))
    ranks = [
        rank([integral(G, add(u, v)) for v in triples(2 * G - r)]
             for u in triples(r))
        for r in range(2 * G + 1)
    ]
    if ranks != [1, 3, 6, 10, 15, 21, 15, 10, 6, 3, 1]:
        raise ArithmeticError(ranks)
    print("complementary ranks", ranks, "total", sum(ranks))
    # Restrict to (0 x Y)^2 on (E x Y)^2. Compare all complementary
    # pairings of its fundamental class with the proposed projection.
    kappa = G * (G + Fraction(1, 2))
    count = 0
    for test in triples(2 * G - 2):
        diagonal = integral(G, add(test, (1, 1, 0)))
        mixed = integral(G, add(test, (0, 0, 2)))
        if (diagonal - Fraction(mixed, 4)) / kappa != integral(G - 1, test):
            raise ArithmeticError(test)
        count += 1
    print("vertical projection tests", count, "kappa", kappa)
    b10 = Fraction(5, 66)
    print("with base coefficient", G / (6 * b10 * kappa))


if __name__ == "__main__":
    check()
