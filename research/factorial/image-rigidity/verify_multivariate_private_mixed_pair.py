"""Rigorous comparison for MULTIVARIATE_PRIVATE_MIXED_PAIR.md (python-flint 0.9)."""

from argparse import ArgumentParser
from functools import lru_cache
from math import comb

from flint import arb, arb_mat, arb_poly, ctx

FIRST = 256
DEG = 64
BINS = 128


def single_opposed(K, e):
    L = 1 + e
    B = K + 1 + 2 * e
    M = arb(K + 1) / 2
    w = arb_poly([0, M])
    out = []
    for p, r in [(arb_poly([1]), arb_poly()), (arb_poly(), arb_poly([-1]))]:
        d = p * w + L * r  # linear and constant parts of w Y - L
        for i in range(K):
            b = B + i * e
            p, r, d = p - r * (L / b), (w * (p + r) - 2 * d) * (1 / b), d * (1 - L / b)
        out.append(p + r)
    return out


def general(K, J, e):
    L = 1 + e
    A = 1 + 2 * e
    M = arb(K + 1) / (J + 1)
    w = arb_poly([0, M])
    out = []
    for p, r in [(arb_poly([1]), arb_poly()), (arb_poly(), arb_poly([-L]))]:
        B = K + 1 + 2 * e
        C = J + e
        s = L * w * p - r * (w - A - B - C + e)
        for i in range(K + J):
            q = w * L * C * p + (w * (L - C) - A * B) * r + (A + B - w) * s
            if i < K:
                p, r, s = p * B - r, r * B - s, s * B - q
                B += e
            else:
                p, r, s = p * C + r, r * C + s, s * C + q
                C += e
        out.append(p)
    return out


def finite(K, J, e):
    a, b = single_opposed(K, e) if J == 1 else general(K, J, e)
    M = arb(K + 1) / (J + 1)
    # expand via v=R*exp(i theta), u=(1+cos theta)/2
    m = K + 1 + e
    d = max(a.degree(), b.degree())
    T = arb_poly([-1, 2])
    U = [arb_poly(), arb_poly([1])]
    for j in range(1, d + 1):
        U.append(2 * T * U[-1] - U[-2])
    V = [arb_poly() for _ in range(2 * d + 2)]
    for j in range(d + 1):
        V[2 * j] += arb_poly([m * a[j] ** 2])
        for k in range(j):
            V[j + k] += m * a[j] * a[k] * (U[j - k + 1] - U[j - k - 1])
            V[j + k + 1] -= M * (b[j] * a[k] - b[k] * a[j]) * U[j - k]
    R = table(max(40, 2 * d + 1))
    W = table(max(20, d))
    D = arb_mat(R.nrows(), W.nrows())
    for i, q in enumerate(V):
        for j, v in enumerate(q.coeffs()):
            D[i, j] = v
    return all(v > 0 for v in (R * D * W.transpose()).entries())


@lru_cache(None)
def table(m):
    return arb_mat(
        [[arb(comb(i, j)) / comb(m, j) for j in range(m + 1)] for i in range(m + 1)]
    )


def slope(a, b, scale, err):
    lower = (a[0] - sum(abs(v) for v in a[1:]) - err).lower()

    def dn(y):
        return sum(i * abs(x) for i, x in enumerate(y)) + err

    def nn(y):
        return sum(abs(x) for x in y) + err

    return lower > 0 and dn(b) * lower + nn(b) * dn(a) < 2 * scale * lower**2


def hull(x, y):
    return x.union(y)


def enclose(e):
    M, N, D = BINS, FIRST, DEG
    # e closed, M bins in s=i/K, N <= K
    zero = arb(0)
    h = arb(1) / M
    t = arb(1, 1) / (2 * N)
    L = 1 + e
    U = []
    A = []
    G = []
    for j in range(M):
        s = arb(2 * j + 1, 1) / (2 * M)
        # Include i/K and (i-1)/K whenever i=floor(Ks) and i>0.
        r = (s - 2 * t).max(0)
        U.append(L / (1 + t + 2 * t * e + e * r))
        A.append((1 + t) / (2 * (1 + t + 2 * t * e + e * r)))
        lo = (-r * (L / (1 + t + 2 * t * e)) / (1 - L / N)).exp()
        hi = (-r * (L / (1 + t + 2 * t * e + e * r))).exp()
        G.append(hull(lo, hi))
    out = []
    for col in [0, 1]:
        P = [zero] * M
        R = [zero] * M
        vs = []
        for k in range(D + 1):
            last = P
            old = R
            R = []
            P = []
            # Integrate the step function of the regular part of R only.
            start = arb(1 if k == 0 and col == 0 else 0)
            for j in range(M):
                if k == 0:
                    r = 2 * U[j] * G[j] if col else zero
                else:
                    z = last[j] + old[j]
                    if j:
                        z = hull(z, last[j - 1] + old[j - 1])
                    if k == 1 and not col:
                        z -= 2 * G[j]
                    r = A[j] * z
                if not j:
                    r = hull(zero, r)
                R.append(r)
                end = start - U[j] * r * h
                base = hull(start, end)
                impulse = hull(zero, L / 2**k) if col else 0
                P.append(base + impulse)
                start = end
            vs.append(start + impulse + R[-1])
        out.append(vs)
    a, b = out

    return slope(a, b, N, arb(1) / 10**6)


def pieces(size):
    for j in range(size):
        yield arb(2 * j + 1, 1) / (28 * size)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def main():
    require(2 * BINS <= FIRST and FIRST > DEG, "mesh")
    require(
        2000 * (DEG + 1) * 2 ** (DEG + 1) * 10**6 < 3 ** (DEG + 1), "weighted tails"
    )
    tests = [(k, 1) for k in range(2, 7)] + [(2, 2), (2, 3), (2, 4), (3, 2), (4, 2)]
    for K, J in tests:
        require(all(finite(K, J, e) for e in pieces(256)), (K, J))
    print(len(tests), "short pairs, Bernstein sign test", flush=True)
    for K in range(7, FIRST):
        for e in pieces(32 if K < 10 else 4):
            a, b = single_opposed(K, e)
            require(slope(a.coeffs(), b.coeffs(), 1, 0), ("finite", K, e))
    print("Derivative test through", FIRST - 1, flush=True)
    for e in pieces(8):
        require(enclose(e), ("unbounded", e))
    print("PASS for all remaining heights", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--bits", type=int, default=128)
    ctx.prec = parser.parse_args().bits
    main()
