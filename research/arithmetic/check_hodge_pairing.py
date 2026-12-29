"""Exact numerical cross-check for H2 and the prime degrees of H7.

Inputs from Canning et al., arXiv:2601.04353v3, (2) and pp. 4–5.
The two reductions use different presentations of the product insertion.
No geometric or analytic claim is tested here.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import prod

# Absolute values of B_2 through B_12. Tuples encode products of lambda_i.
BERNOULLI = (Q(1, 6), Q(1, 30), Q(1, 42), Q(1, 30), Q(5, 66), Q(691, 2730))
TORELLI = {(1, 2, 3): 768, (2, 4): -2304, (1, 5): Q(948096, 691)}


def gamma(g):
    return prod(b / (4 * i) for i, b in enumerate(BERNOULLI[:g], 1))


@cache
def socle(g, indices):
    """Coefficient of lambda_1 ... lambda_g in compact top degree."""
    if sum(indices) != g * (g + 1) // 2 or any(i < 1 or i > g for i in indices):
        raise ValueError("expected a compact top-degree monomial")
    for pos, i in enumerate(indices):
        if i not in indices[pos + 1:]:
            continue
        rest = list(indices)
        rest.remove(i)
        rest.remove(i)
        # c(z)c(-z)=1. Each replacement increases sum of squares.
        result = 0
        for j in range(1, min(i, g - i) + 1):
            factors = rest + [i + j] + ([i - j] if i > j else [])
            result += 2 * (-1) ** (j + 1) * socle(g, tuple(sorted(factors)))
        return result
    return 1


def split_product():
    # Whitney sum on A_3 x A_3. After the top insertion on each factor,
    # lambda_0, lambda_1, lambda_2 have coefficients 1, 1, 1/2.
    coeff = (1, 1, Q(1, 2))
    answer = 0
    for indices, value in TORELLI.items():
        choices = [[(i, k - i) for i in range(3) if 0 <= k - i <= 2] for k in indices]
        for pairs in product(*choices):
            if sum(i for i, _ in pairs) == 3:
                answer += value * prod(coeff[i] * coeff[j] for i, j in pairs)
    return answer * (2 * gamma(3)) ** 2


def genus_six():
    # Ordered product projection from p. 4, with the lambda_6 insertion.
    scale = Q(120, 45360) / prod(BERNOULLI[3:])
    return gamma(6) * scale * sum(
        value * (socle(6, indices + (5, 2, 2, 6)) - socle(6, indices + (5, 3, 1, 6)))
        for indices, value in TORELLI.items()
    )


def lagrangians(p, r):
    return prod(p**i + 1 for i in range(1, r + 1))


def prime_degrees(p):
    def factor(i):
        return 1 - Q(1, p ** (2 * i))

    rows = []
    for r in range(4):
        count = prod(Q(p ** (6 - i) - p**i, p**r - p**i) for i in range(r))
        order = prod(p ** (2 * i - 1) * (p ** (2 * i) - 1) for i in range(1, 4 - r))
        source = count**2 * order
        target = lagrangians(p, r)**2
        # Iribar López, proof of Theorem 3 and Propositions 25, 27.
        # Compare with the displayed theorem too, to expose the mixed-type discrepancy.
        phi = p ** (7 * (3 - r)) * prod(factor(i) for i in range(r + 1, 4))
        correction = Q(p) ** sum(8 - 4 * i for i in range(r + 1, 4))
        correction *= prod(
            factor(j - i) / factor(j - i + 1)
            for i in range(1, r + 1) for j in range(r + 1, 4)
        )
        printed = phi * correction
        ratio = Q(phi**2, order)
        if printed != order or (printed == ratio) != (r in (0, 3)):
            raise ArithmeticError((p, r, printed, order, ratio))
        if count.denominator != 1 or source != target * ratio:
            raise ArithmeticError((p, r, count, source, target, ratio))
        rows.append((int(source), target))
    if sum(m for m, _ in rows) != lagrangians(p, 6):
        raise ArithmeticError("incomplete partition of the Hecke fibre")
    return rows


if __name__ == "__main__":
    base = split_product()
    if base != genus_six() or base != Q(1, 60480**2):
        raise ArithmeticError((base, genus_six()))
    print("ordered base", base)
    for prime, expected in [(2, Q(1, 2520)), (3, Q(351, 140))]:
        degrees = prime_degrees(prime)
        D = degrees[0][0]
        if D * base != expected:
            raise ArithmeticError((prime, D, D * base))
        print("p", prime, "degrees (source,target)", degrees, "pairing", D * base)
