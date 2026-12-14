"""Check the signed radial comparison and the orientation of all disk moments."""

import argparse
import itertools
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from math import comb, factorial

from flint import arb, arb_mat, ctx

import check_three_cell_sharp_aligned_pair as ap
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_sharp_angular_diagonal import row_endpoint, width_coefficients


def terms(x, n):
    if x is None:
        return [arb(0)] * n
    a = enclose(x)
    w = [(-a).exp() * (arb.pi() * a).sqrt(), (-a).exp() * 2 * a]
    for j in range(1, n - 1):
        w.append(w[j - 1] * 2 * a / (j + 1))
    return w


def rows(l, h, mesh, cutoff=10, share=Q(".65"), order=50, refine=1):
    alpha = l * l / (1 - l * l)
    beta = h * h / (1 - h * h)
    cut = [(1 + Q(j, 2)) * (1 - h * h) for j in range(1, order + 1)]
    assert cut[0] > ap.FINE_CUTS[0] / alpha
    # low n favor inside, high n outside
    coeff = width_coefficients()[:order]
    assert len(coeff) == order and 0 < share < 1 and 1 <= cutoff < order
    mass = []
    for j, t in enumerate(cut, 1):
        d = (1 - h * h) if j <= cutoff else (1 - l * l)
        s = gamma_survival(enclose(t / d), j)[-1]
        mass.append((1 - s if j <= cutoff else s) * enclose(share) * coeff[j - 1] / arb.pi() ** 2)
    raw = sorted(set([v / alpha for v in ap.FINE_CUTS] + cut + mesh))
    assert raw[0] == ap.FINE_CUTS[0] / alpha and alpha * raw[-1] > order / 2
    pts = [
        a + (b - a) * Q(j, refine) for a, b in itertools.pairwise(raw) for j in range(refine)
    ] + raw[-1:]
    width = tuple(map(enclose, ap.width_coef(200)))
    peak = [terms(Q(j, 2), j)[j - 1] for j in range(1, order + 1)]
    for a, b in zip(pts, pts[1:] + [None]):
        lo = a * alpha
        hi = None if b is None else b * beta
        u = terms(lo, order)
        v = terms(hi, order)
        val = row_endpoint(enclose(lo), width)
        for j, t in enumerate(cut, 1):
            if (a < t) == (j <= cutoff):
                val += u[j - 1].min(v[j - 1]) * (
                    enclose(share) * coeff[j - 1] / arb.pi() ** 2 - mass[j - 1]
                )
            else:
                mx = (
                    u[j - 1]
                    if lo >= Q(j, 2)
                    else v[j - 1]
                    if hi is not None and hi <= Q(j, 2)
                    else peak[j - 1]
                )
                val -= mx * mass[j - 1]
        yield a, b, val.lower(), False


def inertia(A):
    work = arb_mat(A)
    count = 0
    for i in range(A.nrows()):
        p = work[i, i]
        if p < 0:
            count += 1
        else:
            assert p > 0
        for j in range(i + 1, A.nrows()):
            for k in range(j, A.nrows()):
                work[k, j] -= work[k, i] * work[j, i] / p
    return count


def run(job):
    l, h = job
    assert 0 < l < h < 1
    if h <= Q(".92"):
        N, low, high, den, k, cutoff = 54, 240, 920, 2000, Q(".96"), 10
        delta, lam, minimum, goal = map(Q, (".038", ".039", ".45", ".014"))
    else:
        N = 69 if h <= Q(".932") else 76 if h <= Q(".942") else 82
        low, high, den, k, cutoff = 800, 1150, 5000, Q(".993"), 16
        delta, lam, minimum, goal = map(Q, (".0045", ".08", ".43", ".003"))
    refine = 1
    step = 1
    ctx.prec = N * 30
    mesh = [Q(i, den) for i in range(low, high + 1, step)]
    partial = []

    def builder(*args):
        R = list(rows(l, h, mesh, cutoff, refine=refine))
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
        p = [arb(0)] * (2 * N + 1)
        for a, b, w, origin in R:
            assert w > enclose(Q(".2")) * (1 if origin or a >= 1 else enclose(min(1, b)).sqrt())
            if a in mesh:
                partial.append(p[:])
            if mesh[0] <= a < mesh[-1]:
                assert w > enclose(minimum), (l, h, a, w)
            mm = moments(
                arb(1), enclose(a).sqrt(), None if b is None else enclose(b).sqrt(), 2 * N + 1
            )
            p = [z + mm[i + int(not origin)] / w for i, z in enumerate(p)]
        partial.append(p)
        yield from R

    G, cap = ap.gram(l, h, N, 1, "reciprocal", row_builder=builder)
    r = enclose(h)
    err = ap.tail(h, N, 96, cap)
    H = ap.energy(l, h, N, 96)
    u = enclose(k)
    # One negative eigenvalue on the balanced span.
    P = u * G - G * H * G
    assert err < enclose(1 - k - delta), (l, h, err)
    assert inertia(P) == 1, (l, h, "inertia")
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
    total = partial.pop()
    assert len(partial) == len(mesh)
    m = [p[0] * (1 - p[0] / total[0]) for p in partial]
    b = arb_mat([[p[i] - p[0] * total[i] / total[0] for i in range(2 * N + 1)] for p in partial])
    y = F * arb_mat([v[::2] for v in b.tolist()]).transpose()
    z = O * arb_mat([v[1::2] for v in b.tolist()]).transpose()
    B = arb_mat(y.tolist() + z.tolist())
    I = arb_mat([[int(i == j) for j in range(2 * N)] for i in range(2 * N)])
    V = (u * I - H * G).solve(H) * B
    # Inverse quadratic form evaluated on the disk functionals.
    vals = [(m[j] + sum(B[i, j] * V[i, j] for i in range(2 * N))) / u for j in range(len(m))]
    worst = max(v.upper() for v in vals)
    print(l, h, "tail", float(err), "inverse bound", float(worst), flush=True)
    assert worst < -enclose(lam), (l, h, worst)
    assert enclose(delta * lam).sqrt() - enclose(Q(1, 2 * den) / minimum).sqrt() > enclose(goal)


def jobs():
    steps = [Q(7220 + i * 28, 8000) for i in range(6)]
    steps.extend(Q(v, 1000) for v in (924, 928, 932, 935, 938, 940, 942, 944, 946, 948, 949, 950))
    assert steps[0] == Q(".9025") and steps[5] == Q(".92") and steps[-1] == Q(".95")
    return list(itertools.pairwise(steps))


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
    print("All disk comparisons verified")
