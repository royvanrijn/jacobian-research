"""Directed verification of the annular price band and the ray moment transfer."""

import argparse
import json
from itertools import pairwise
from math import comb
from multiprocessing import Pool
from pathlib import Path

from flint import arb, ctx

import check_three_cell_joint_width_prices as dual
from check_three_cell_joint_width_prices import q

PAYLOAD = Path(__file__).with_name("three_cell_panel_moment_transfer.json")
RATES = {
    8: [
        ".9025",
        ".9054167",
        ".9083333",
        ".91125",
        ".9141667",
        ".9170833",
        ".92",
        ".922",
        ".924",
        ".926",
        ".928",
        ".93",
    ],
    4: [f"0.{i:03}".rstrip("0") for i in range(926, 951, 2)],
}


def price(job):
    ctx.prec = 120
    L, r = job
    base = json.loads(dual.PAYLOAD.read_text())
    if r != ".92":
        base[str(L)] = json.loads(PAYLOAD.read_text())[str(L)][r]
    gap = ".0259" if L == 8 and q(r) > q(".927") else ".0339"
    dual.verify(base, L, r, gap, "1.41", 500)
    print("verified", L, r, flush=True)


def segment(L, rates, gap, budget, margin):
    d = q(rates[-1])
    g = 1 - d * d
    w = (1 + arb(L).log()).sqrt()
    assert q(".5") + arb.pi().sqrt() * d * w / g.sqrt() + q("1.41") < q(budget)
    N, M = dual.N, dual.M
    tail = d ** (N + 1) * (N + 2 - (N + 1) * d) / (1 - d) ** 2
    for n in range(M + 1, N + 1):
        mass = 2 * sum(comb(n, k) for k in range((n - M - 1) // 2 + 1))
        tail += (n + 1) * d**n * mass / 2**n
    assert 2 * L * tail < q(".00001")
    cost = q(".002") + 3 * q("1e-14") * L / (4 * q(".0002") ** 2)
    reserve = q(gap) - (L - 1) * q(".00002") - q(budget) * cost - q(".00001")
    small = q(".2") - q("4/3") * 500 * q(".0002") - q(".00001")
    curvature = w * (q("13.5") * d + 10 / q(".9025")) / g ** q("5/2")
    for a, b in pairwise(map(q, rates)):
        assert a < b
        loss = curvature * (b - a) ** 2 / 8
        assert reserve > loss + q(margin) and small > loss + q(margin)
    print(
        L,
        rates[0],
        rates[-1],
        "knot reserve",
        float(reserve),
        "curvature cap",
        float(curvature),
    )


def transfer(L, top, N, margin, threshold):
    d = q(top)
    g = 1 - d * d
    alpha = (1 - d) / (1 + d)
    C = ((arb.pi() / alpha).sqrt() + 1 / alpha) / g
    assert C < 520
    tail = (
        4
        * (arb.pi() / g).sqrt()
        * d ** (N + 1)
        / (1 - d)
        * (1 + (N + q("1.5") + d / (1 - d)).sqrt())
    )
    assert tail < q("4e-12")
    # Divide by E+V. A near witness has E <= 2.1 V.
    u = q(threshold)
    assert (
        q(".499") * q("2.1") / q("3.1")
        > (1 / q("3.1").sqrt() + (L * (u + tail)).sqrt()) ** 2
    )
    error = (L * C * (u + q("3.1") * tail)).sqrt() * (q("2.1").sqrt() + 3)
    assert q(margin) > error + q(".001") * q("2.1")
    print(L, top, "tail", float(tail), "transfer cost", float(error))


def finite_mesh():
    # A sufficient finite target only. The step price on it remains open.
    d = q(".95")
    g = 1 - d**2
    alpha = (1 - d) / (1 + d)
    a, A, delta = q("1e-18"), 48, q("2e-7")
    C = arb(520)
    b = (2 * a + arb(-(A**2)).exp()).sqrt()
    trace = (2 * a + (-alpha * A**2).exp() / alpha) / g
    second = (arb.pi().sqrt() / (2 * alpha ** q("1.5")) + 1 / alpha**2) / g
    deriv = (2 * A * delta + delta**2).exp() * (
        (2 * d / g + 101 * delta**2) * C + q("1.01") * second
    )
    m = (1 + delta).sqrt() + 6 * b
    sigma = trace.sqrt() + delta * deriv.sqrt() + 6 * b * C.sqrt()
    omega = 9 * d / g.sqrt() * (delta * m + 2 * b + 12 * b * m)
    xi = sigma * C.sqrt() * (1 + m) + omega
    assert (1 / a).log() / (1 + delta).log() + (A - 1) / delta + 4 < 443000000
    assert (
        sigma < q(".00004")
        and xi < q(".0018") < q(".004") * (1 / arb(2).sqrt() - sigma) ** 2
    )
    loss = 49 * (q("13.5") * d + 10 / q(".9025")) / g ** q("2.5") / 8 / 8000**2
    assert loss < q(".5") * q(".002") / q("1.006")
    print("mesh", float(sigma), float(xi), "rate loss", float(loss))


def constants():
    ctx.prec = 120
    assert dual.N == 480 and dual.M == 96
    e = arb(1).exp()
    assert 2 * arb.pi().sqrt() + 2 / (2 * e).sqrt() < q("4.5")
    assert (
        4 * arb.pi().sqrt() + 2 / (2 * e).sqrt() + 4 * (q("1.5") / e) ** q("1.5") < 10
    )
    segment(8, RATES[8][:10], ".0339", "10", ".006")
    segment(8, RATES[8][9:], ".0259", "10", ".0025")
    segment(4, RATES[4], ".0339", "10.3", ".006")
    transfer(8, ".926", 480, ".006", "3e-10")
    transfer(8, ".93", 560, ".0025", "1e-12")
    transfer(4, ".95", 700, ".006", "3e-10")
    assert q(".00028") * 9 < q(".001") / (q(".92") * q(".08"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    constants()
    finite_mesh()
    jobs = [(L, r) for L, rs in RATES.items() for r in rs]
    with Pool(args.workers) as pool:
        pool.map(price, jobs, chunksize=1)
