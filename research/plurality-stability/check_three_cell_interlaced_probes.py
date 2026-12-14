"""Directed radial ordering, interlaced Laguerre probes and pair exclusions."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q

from flint import arb, arb_mat, ctx

import check_three_cell_sharp_aligned_pair as ap
from check_three_cell_disk_orientation import terms
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_sharp_angular_diagonal import row_endpoint, width_coefficients

# Interlaced probes on the odd and even Laguerre indices, in thousandths.
ODD = (
    220,
    155,
    221,
    105,
    70,
    70,
    44,
    19,
    22,
    41,
    53,
    52,
    47,
    46,
    51,
    57,
    57,
    52,
    44,
    37,
    33,
    33,
    34,
    34,
    32,
    28,
    24,
)
EVEN = (
    546,
    260,
    192,
    178,
    66,
    34,
    78,
    105,
    92,
    75,
    82,
    103,
    115,
    109,
    89,
    72,
    64,
    64,
    66,
    64,
    55,
    44,
    35,
    31,
    32,
    36,
    40,
)
N = 54
CUTOFF = 6
ORDER = 72


def ordered_rows(l, h):
    cutoff, order = CUTOFF, ORDER
    alpha = l * l / (1 - l * l)
    beta = h * h / (1 - h * h)
    coeff = [v / arb.pi() ** 2 for v in width_coefficients()[:order]]
    pts = [v / alpha for v in sorted(set(ap.FINE_CUTS).union(Q(i, 10) for i in range(120, 400)))]
    assert alpha * pts[-1] > Q(order, 2)
    width = tuple(map(enclose, ap.width_coef(200)))
    peak = [terms(Q(j, 2), j)[j - 1] for j in range(1, order + 1)]
    for a, b in zip(pts, pts[1:] + [None]):
        lo = a * alpha
        hi = None if b is None else b * beta
        u, v = terms(lo, order), terms(hi, order)
        val = row_endpoint(enclose(lo), width)
        s = gamma_survival(None if b is None else enclose(b / (1 - h * h)), cutoff)
        f = gamma_survival(enclose(a / (1 - l * l)), order)
        for j, c in enumerate(coeff, 1):
            w = (2 * s[j - 1] - 1 if j <= cutoff else 1 - 2 * f[j - 1]) * c
            mn = u[j - 1].min(v[j - 1])
            mx = (
                u[j - 1]
                if lo >= Q(j, 2)
                else v[j - 1]
                if hi is not None and hi <= Q(j, 2)
                else peak[j - 1]
            )
            val += (w * mx).min(w * mn)
        yield a, b, val.lower(), False


def run(i):
    l, h = Q(i - 1, 2000), Q(i, 2000)
    assert Q(".9025") <= l < h <= Q(".925")
    ctx.prec = 1810
    k = Q(".997")
    cutoff = CUTOFF

    def builder(*args):
        R = list(ordered_rows(l, h))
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
        for u, w in zip(terms(first * beta, ORDER)[cutoff:], width_coefficients()[cutoff:ORDER]):
            v -= u * w / (arb.pi() ** 2 * enclose(first).sqrt())
        R.insert(0, (Q(0), first, v.lower(), True))

        for a, b, w, origin in R:
            assert w > enclose(Q(".2")) * (1 if origin or a >= 1 else enclose(min(1, b)).sqrt()), (
                l,
                h,
                a,
                w,
            )

        yield from R

    G, cap = ap.gram(l, h, N, 1, "reciprocal", row_builder=builder)
    r = enclose(h)
    err = ap.tail(h, N, 96, cap)
    H = ap.energy(l, h, N, 96)
    standard = h <= Q(".92")
    eps = Q(".0003") if standard else Q(".00014")
    assert err < enclose(1 - k - 5 * eps), (i, float(err))
    # Columns representing ordinary radial moments in the AP7 Gram.
    Z = arb_mat([[G[j, t] / r ** (t + 1) for t in range(N)] for j in range(2 * N)])
    L = Z * Z.transpose()
    K = enclose(k) * G - G * H * G
    probes = arb_mat(
        [
            [arb(x) / 1000, 0] if j % 2 == 0 else [0, arb(x) / 1000]
            for j, x in enumerate(v for pair in zip(ODD, EVEN, strict=True) for v in pair)
        ]
    )
    D = Z * probes
    a = enclose(Q(".20") if standard else Q(".05"))
    reserve = enclose(Q(".004") if standard else Q(".001"))
    pivot = positive_pivots(K + D * arb_mat([[-a, 1], [1, -a]]) * D.transpose() - reserve * L)
    if standard:
        # Downdate by one or two columns. All pairs use a single solve.
        for c, b in [(1, Q(".07")), (16, Q(".002"))]:
            A = K + c * L
            positive_pivots(A)
            S = Z.transpose() * A.solve(Z)
            slack = [1 / enclose(c + b) - S[j, j] for j in range(N)]
            assert all(x > 0 for x in slack), i
            if c == 16:
                for j in range(N):
                    for t in range(j):
                        assert slack[j] * slack[t] > S[j, t] ** 2, (i, t, j)
    print(l, h, "tail", float(err), "pivot", float(pivot), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(run, range(1806, 1851)))
    print("All 45 slabs verified")
