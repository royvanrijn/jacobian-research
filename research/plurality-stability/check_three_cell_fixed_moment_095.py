"""One fixed physical moment through .95 and tests of the odd-weight relaxation."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from math import comb
from pathlib import Path

from flint import arb, arb_mat, ctx

import check_three_cell_sharp_aligned_pair as ap
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_radial_angular_prices import enclose, positive_pivots


EDGES = tuple(map(Q, (
    ".9035", ".912", ".92", ".926", ".932", ".936", ".94", ".943",
    ".945", ".9465", ".9475", ".948", ".9485", ".949", ".94925",
    ".9495", ".94965", ".9498", ".9499", ".95",
)))


def lower_rows(rate, refinement, alpha):
    """Refine the finite constant steps in AP7 once more at the high end."""
    assert refinement in (4, 8) and alpha == 0
    coeff = tuple(map(enclose, ap.width_coef(270)))
    for a, b, w, origin in ap.lower_rows(rate, 4):
        # The weight on the origin panel is w * sqrt(t).
        scale = arb(1) if origin or b is None or b >= 1 else enclose(b).sqrt()
        assert w > enclose(Q(".15")) * scale
        if origin or b is None or refinement == 4:
            yield a, b, w, origin
        else:
            mid = (a + b) / 2
            x = enclose(mid * rate**2 / (1 - rate**2))
            yield a, mid, w, False
            mid_weight = ap.row_endpoint(x, coeff)
            assert mid_weight > enclose(Q(".15")) * scale
            yield mid, b, mid_weight, False


def slab(job):
    left, right = job
    n = 72 if right <= Q(".92") else 90 if right <= Q(".936") else 98 if right <= Q(".945") else 108
    ctx.prec = 2050 if n == 72 else 2600
    refinement = 8 if left >= Q(".949") else 4
    gram, cap = ap.gram(left, right, n, refinement, "reciprocal", row_builder=lower_rows)
    error = ap.tail(right, n, 96, cap)
    energy = ap.energy(left, right, n, 96)
    first, second = directions()
    assert len(first) == len(second) == 64 <= n
    col = [enclose((a - Q(39, 200) * b) / right**j)
           for j, (a, b) in enumerate(zip(first, second, strict=True), 1)]
    response = gram * arb_mat([[x] for x in col + [0] * (2 * n - len(col))])
    reserve = Q(".005") if right <= Q(".932") else Q(".002") if right <= Q(".94") else (
        Q(".001") if right <= Q(".9475") else Q(".0001"))
    test = (enclose(1 - reserve) - error.upper()) * gram - gram * energy * gram
    test += 2 * response * response.transpose()
    try:
        positive_pivots(test)
    except AssertionError:
        print("failed", left, right, flush=True)
        raise
    print("verified", left, right, n, refinement, reserve, flush=True)


def check_slabs(workers):
    assert EDGES[0] == Q(1807, 2000) and EDGES[-1] == Q(19, 20)
    jobs = list(zip(EDGES[:-1], EDGES[1:], strict=True))
    assert all(0 < a < b < 1 for a, b in jobs)
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(slab, reversed(jobs)))
    print("verified all", len(jobs), "slabs")

def endpoint_test():
    path = Path(ap.__file__).with_name("three_cell_d950_rank_two.json")
    probes = json.loads(path.read_text())["probes"]
    assert len(probes) == 2 and all(len(row) == 100 for row in probes)
    b = [Q(comb(2*j, j), 4**j) for j in range(101)]
    bound = 0
    for row in probes:
        a = [0] + [Q(v, 2**24)*Q(".95")**j for j, v in enumerate(row, 1)]
        bound += sum(v*v for v in a)
        for j in range(101):
            coeff = sum(a[i]*b[i-j] for i in range(j, 101))
            bound += Q("1.773") * b[j] * coeff**2
    assert bound < 6
    assert 6 * 20000 * Q("1e-7")**2 / Q(".15") < Q(".0001")**2
    assert (1 - Q(".36"))**2 > Q(".195")**2 * Q(32, 3)
    print("verified endpoint norm bounds")


def moment_test():
    ctx.prec = 256
    cols = directions()
    b = arb_mat([[enclose(Q(v, 10000)) for v in row]
                 for row in ((247, 98, -345), (0, 200, -200))])

    # Exact shell heights are defined by the linear system, not its midpoints.
    def tail(x):
        lag = [arb(1), 1 - x]
        for j in range(1, 64):
            lag.append(((2 * j + 1 - x) * lag[j] - j * lag[j - 1]) / (j + 1))
        mass = (-x).exp()
        return [mass] + [mass * sum(enclose(a) * (lag[j] - lag[j - 1])
                                     for j, a in enumerate(row, 1)) for row in cols]

    ends = [tail(enclose(x)) for x in (Q(0), Q(".30"), Q("1.30"))] + [[0] * 3]
    system = arb_mat([[ends[j][i] - ends[j + 1][i] for j in range(3)] for i in range(3)])
    z = system.solve(arb_mat([[0] * 3] + b.tolist()))
    for row in z.tolist():
        assert sum(x**2 for x in row) < enclose(Q(".012"))
    coeff = arb_mat([[enclose(c) for c in col] for col in cols])
    v = arb_mat([[col[0]] for col in coeff.tolist()])
    weights = (coeff * coeff.transpose()).solve(v)
    assert 1 - (v.transpose() * weights)[0, 0] < enclose(Q(".16")**2)
    assert sum(x**2 for x in (weights.transpose() * b).tolist()[0]) < enclose(Q(".044")**2)
    t = enclose(Q(".005"))
    radial = enclose(Q(".044")) + enclose(Q(".16")) * (arb(1) / 6 + t / 2).sqrt()
    angular = 3 / (4 * arb.pi()) + (arb(3) / 8).sqrt() * t * (1 - t.log())
    assert radial**2 + angular**2 < enclose(Q(".079"))
    print("verified shell system, radial projection and antipodal bound")


def spectral_test():
    ctx.prec = 256
    c, e, h = map(Q, (".9185", ".0235", ".0001"))

    def change(x):
        return e * x * (x - c) * (1 - x**2) - h * x**50 * (1 - x**50)

    def even(j):
        return 3 / (4 * arb.pi()**2) * enclose(
            (1 - Q(1, 4**j)) * Q(2**(2*j - 1), j**2 * comb(2*j, j)))

    first = 9 / (8 * arb.pi())
    assert 0 < first - enclose(c * e) < first * enclose(Q(".95"))
    assert even(1) + enclose(e) > enclose(Q(".080"))
    assert even(2) > enclose(e) and even(25) > enclose(h)
    assert change(Q(".9025")) < -Q(".000062")
    assert h * Q(".999")**98 * 25 > e * (1 - c)
    assert e * c > h
    for i in range(920, 950):
        l, r = Q(i, 1000), Q(i + 1, 1000)
        assert e * l * (l - c) * (1 - r**2) - h * r**50 > Q(".000003")

    # Second angular derivative of centered agreement.
    for i in range(-1024, 1024):
        x = arb((2 * i + 1, -11), (1, -11))
        d = (4 - x*x).sqrt()
        base = 3 / (2 * arb.pi()**2) * (
            1 - (1 - x*x) / d**2 - 3 * x * (x / 2).acos() / d**3)

        def second(n):
            return n * x**(n - 2) * (n * (1 - x*x) - 1)

        u = enclose(c)
        low = (1 - x*x)*(2 + 6*u*x - 12*x*x) - x*(-u + 2*x + 3*u*x*x - 4*x**3)
        assert base + enclose(e) * low - enclose(h) * (second(50) - second(100)) > 0
    print("verified all-correlation spectral test")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--spectral-only", action="store_true")
    args = parser.parse_args()
    endpoint_test()
    moment_test()
    spectral_test()
    if not args.spectral_only:
        check_slabs(args.workers)
