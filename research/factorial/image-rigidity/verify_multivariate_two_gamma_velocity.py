"""Exact all-order sign certificates for the two-Gamma shift comparison.

See MULTIVARIATE_TWO_GAMMA_VELOCITY.md.  Requires python-flint.
"""
import argparse
from math import comb, isqrt
from multiprocessing import Pool

from flint import fmpz_poly as Poly


X = Poly([0, 1])


def shift_polynomials(n, H, K):
    """Return u,v in the indeterminate lambda, with shift residual v*h-u."""
    a, b = n * H + 1, n * K + 1
    s, p, N = a + b, a * b, n + 1
    L = Poly([1])
    for start, count in ((a, H), (b, K)):
        for i in range(count):
            L *= X + start + i
    value = L(N)
    T, rem = divmod(value - L, N - X)
    if rem != 0:
        raise ArithmeticError("inexact divided difference")

    def residual(h):
        r = [Poly([]), Poly([1]), Poly([h - s])]
        for j in range(H + K - 3):
            lower = sum(comb(j, i) * (-1)**(j - i) * r[i + 1]
                        for i in range(j + 1))
            r.append((n - s) * r[-1] + (n * s - p) * r[-2]
                     + n * p * r[-3] - X * lower)
        return value * h - N * X * sum(T[i] * r[i] for i in range(1, H + K))

    u = -residual(0)
    return u, residual(1) + u


def split(f):
    """Parts f(X+i*y) = A(X,q)+i*y*B(X,q), q=y^2, low q powers first."""
    return [[(-1)**(j // 2) * Poly([comb(i, j) * f[i]
                                    for i in range(j, len(f))])
             for j in range(parity, len(f), 2)] for parity in (0, 1)]


def coefficients(n, H, K):
    d = H + K
    C = (H + 1) * (K + 1)
    margin = (C + d - 2) // (d - 1)
    R = d - H * K + margin
    Y = 1 + isqrt(4 * C * (d + 2) - 1) + margin
    u, v = shift_polynomials(n, H, K)
    u0, u1 = split(u(n * n * (R - X)))
    v0, v1 = split(v(n * n * (R - X)))
    D = d // 2
    q = [Poly([]) for _ in range(D + 1)]
    for left, right, sign in ((u0, v1, 1), (u1, v0, -1)):
        for i, f in enumerate(left):
            for j, g in enumerate(right):
                q[i + j] += sign * f * g
    # q = Y^2*t/(1+t), clearing the denominator (1+t)^D.
    # Encode all X,t powers in fixed disjoint blocks, also at degree drops.
    out = []
    for i in range(D + 1):
        block = sum(q[j] * Y**(2 * j) * comb(D - j, i - j)
                    for j in range(i + 1))
        if block.degree() > d:
            raise ArithmeticError("degree overflow")
        out.extend(block[k] for k in range(d + 1))
    return out


def certify(pair):
    H, K = pair
    d = H + K
    table = [coefficients(n, H, K) for n in range(1, 2 * d + 3)]
    if min(table[0][0], table[0][(d // 2) * (d + 1)]) <= 0:
        raise ArithmeticError(("endpoint", pair))
    total = 0
    for order in range(2 * d + 2):
        if min(table[0]) < 0:
            raise ArithmeticError(("difference", pair, order))
        total += len(table[0])
        table = [[b - a for a, b in zip(left, right, strict=True)]
                 for left, right in zip(table, table[1:])]
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    pairs = [(H, d - H) for d in range(40, 1, -1) for H in range(1, d // 2 + 1)]
    if args.jobs == 1:
        counts = list(map(certify, pairs))
    else:
        with Pool(args.jobs) as pool:
            counts = list(pool.imap_unordered(certify, pairs))
    print(f"{len(counts)} height pairs, {sum(counts)} Newton coefficients, "
          f"{2 * len(counts)} strict endpoints")


if __name__ == "__main__":
    main()
