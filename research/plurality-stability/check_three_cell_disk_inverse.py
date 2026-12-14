"""Direct inverse-form check for the degree-160 disk polynomial."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from math import comb, factorial

from flint import arb, arb_mat, ctx

import check_three_cell_sharp_aligned_pair as ap
from check_three_cell_disk_orientation import inertia, jobs, rows, terms
from check_three_cell_disk_polynomial import polynomial, rational
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_sharp_angular_diagonal import width_coefficients


def run(job):
    l, h = job
    assert 0 < l < h < 1
    if h <= Q(".92"):
        N, low, high, den, k, cutoff = 54, 240, 920, 2000, Q(".90"), 10
        delta, lam, goal = map(Q, (".098", ".24", ".108"))
    else:
        N = 69 if h <= Q(".932") else 76 if h <= Q(".942") else 82
        low, high, den, k, cutoff = 800, 1150, 5000, Q(".993"), 16
        delta, lam, goal = map(Q, (".0045", ".05", ".010"))
    ctx.prec = max(1810, N * 30)

    mesh = [Q(i, den) for i in range(low, high + 1)]
    # Reciprocal moments of t^(j/2), including P squared.
    T = [arb(0)] * 641

    def builder(*args):
        R = list(rows(l, h, mesh, cutoff))
        first = R[0][0]
        # origin base plus worst negative correction for the high orders
        alpha = l * l / (1 - l * l)
        beta = h * h / (1 - h * h)
        assert first * beta < Q(cutoff, 2)
        v = (
            arb(11)
            / (4 * arb.pi() ** (arb(3) / 2))
            * (-enclose(first * alpha)).exp()
            * enclose(alpha).sqrt()
        )
        for u, w in zip(terms(first * beta, 50)[cutoff:], width_coefficients()[cutoff:50]):
            v -= u * w / (arb.pi() ** 2 * enclose(first).sqrt())
        R.insert(0, (Q(0), first, v.lower(), True))

        for a, b, w, origin in R:
            assert w > enclose(Q(".5")) * (1 if origin or a >= 1 else enclose(min(1, b)).sqrt()), (
                l,
                h,
                a,
                w,
            )
            mm = moments(arb(1), enclose(a).sqrt(), None if b is None else enclose(b).sqrt(), 641)
            for i in range(len(T)):
                T[i] += mm[i + int(not origin)] / w

        yield from R

    G, cap = ap.gram(l, h, N, 1, "reciprocal", row_builder=builder)
    r = enclose(h)
    err = ap.tail(h, N, 96, cap)
    H = ap.energy(l, h, N, 96)
    u = enclose(k)
    F = arb_mat(
        [
            [
                r**j * arb((-1) ** i * comb(j, i)) / factorial(i) if i <= j else arb(0)
                for i in range(N + 1)
            ]
            for j in range(1, N + 1)
        ]
    )
    O = arb_mat(
        [
            [
                r**j * r.sqrt() * arb((-1) ** i * comb(j + 1, i + 1)) / factorial(i)
                if i <= j
                else arb(0)
                for i in range(N)
            ]
            for j in range(N)
        ]
    )

    coeff = polynomial().coeffs()

    def integral(g, j):
        return sum(enclose(rational(a)) * T[2 * i + j] for i, a in enumerate(g))

    mean = integral(coeff, 0) / T[0]
    m = integral((polynomial() ** 2).coeffs(), 0) - mean**2 * T[0]
    Z = [integral(coeff, j) - mean * T[j] for j in range(2 * N + 1)]
    y = F * arb_mat([[v] for v in Z[::2]])
    z = O * arb_mat([[v] for v in Z[1::2]])
    B = arb_mat(y.tolist() + z.tolist())
    I = arb_mat([[int(i == j) for j in range(2 * N)] for i in range(2 * N)])
    P = u * G - G * H * G
    assert inertia(P) == 1, (l, h)
    assert err < enclose(1 - k - delta)
    V = (u * I - H * G).solve(H * B)
    v = (m + (B.transpose() * V)[0, 0]) / u
    print(l, h, "inverse form", float(v), "tail", float(err), flush=True)
    assert v < -enclose(lam), (l, h, v)
    assert delta * lam / 2 > goal**2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        results = [pool.submit(run, job) for job in reversed(jobs())]
        for f in results:
            f.result()
    print("All polynomial comparisons verified")
