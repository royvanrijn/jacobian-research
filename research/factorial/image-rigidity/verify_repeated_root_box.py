"""Exhaust the ordinary individual repeated-root box for orders 4 to 8."""
from math import comb, isqrt

P = 1_000_000_007


def coefficients(m, a, d):
    # Descending powers, with leading coefficient one.
    row = [1]
    rising = 1
    for j in range(1, m * d + 1):
        rising = rising * (a * m + j) % P
        if j % d == 0:
            row.append(comb(m, j // d) * rising % P)
    return row


def separable(row):
    if not row or row[0] != 1 or len(row) < 2:
        raise ValueError("expected a monic polynomial of positive degree")
    n = len(row) - 1
    left = row[:]
    right = [(n - i) * x % P for i, x in enumerate(row[:-1])]
    while right:
        inv = pow(right[0], -1, P)
        while len(left) >= len(right):
            scale = left[0] * inv % P
            for i, x in enumerate(right):
                left[i] = (left[i] - x * scale) % P
            while left and not left[0]:
                left.pop(0)
        left, right = right, left
    return len(left) == 1


def main():
    if P <= 8 or any(P % i == 0 for i in range(2, isqrt(P) + 1)):
        raise ArithmeticError("invalid test prime")
    if coefficients(4, 0, 1) != [1, 4, 12, 24, 24]:
        raise ArithmeticError("wrong normalization")
    if coefficients(2, 1, 2) != [1, 24, 360]:
        raise ArithmeticError("wrong shape or gap")
    if not separable([1, 24, 360]) or separable([1, 0, 2, 0, 1]):
        raise ArithmeticError("failed gcd controls")
    count = 0
    for m in range(4, 9):
        for d in range(1, 47):
            for a in range(61):
                row = coefficients(m, a, d)
                if len(row) != m + 1 or not separable(row):
                    raise ArithmeticError(("unresolved reduction", m, a, d))
                count += 1
    if count != 14030:
        raise ArithmeticError("wrong box")
    print(f"{count} monic polynomials squarefree modulo {P}")


if __name__ == "__main__":
    main()
