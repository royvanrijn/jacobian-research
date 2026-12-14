"""Directed bounds for the transfer from a balanced exponential width family."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from math import comb, factorial

from flint import arb, arb_mat, ctx

from check_three_cell_third_harmonic import (
    R,
    c,
    curve,
    head,
    reference,
    tripod,
    weightedE,
)
from check_three_cell_weighted_dv6_local_basin import moments


def consistency():
    N = 160
    m = moments(arb(1), arb(0), arb(1), 4 * N + 1)
    h = [m[2 * j] - m[2 * j + 1] for j in range(2 * N + 1)]
    C = arb_mat([[h[i + j] for i in range(N + 1)] for j in range(N + 1)])
    D = arb_mat(
        [
            [arb((-1) ** k * comb(j, k)) / factorial(k) if k <= j else 0 for k in range(N + 1)]
            for j in range(N + 1)
        ]
    )
    C = D * C * D.transpose() + arb_mat([[int(i == j) for i in range(N + 1)] for j in range(N + 1)])
    v = arb_mat([[arb(0)]] + [[arb(2).sqrt() * c(R) / 5 * c(".8") ** j] for j in range(1, N + 1)])
    res = weightedE() - (v.transpose() * C.solve(v))[0, 0]
    print("residual", float(res))
    assert 0 < res < c(".00105") ** 2


def constants():
    pi = arb.pi()
    r = c(".92")
    q = r / (1 - r * r).sqrt()
    assert q < c("2.35")
    A = pi * c(R) * (arb(4) / 3).sqrt()
    assert A < c(".62")
    Y = c("1.33")
    # theta'(y)y, y theta'^2 and 2theta'+y theta''.
    u = 2 * A * (-arb(1)).exp()
    v = 64 * A * A * (arb(3) / 16) ** (arb(3) / 2) * (-arb(3) / 2).exp()
    w = A * (
        24 * (arb(1) / 8).sqrt() * (-arb(1) / 2).exp()
        + 64 * (arb(3) / 8) ** (arb(3) / 2) * (-arb(3) / 2).exp()
    )

    assert q / pi.sqrt() < Y
    # Second derivative bound using the exact absolute Hermite moment.
    sec = (
        4 * (-arb(1) / 2).exp() / (2 * pi).sqrt() * q * q * (1 + u * u) + Y * (v * v + w * w).sqrt()
    )
    assert sec < c("14")
    alpha = c(".8")
    ytail = 1 / (2 * alpha) - sum(
        c(Q(comb(2 * j, j), 4**j * (2 * j - 1) ** 2)) for j in range(161)
    ) / (pi * alpha)
    assert 0 < ytail < c(".0043") ** 2
    K = (pi / alpha).sqrt().sqrt()
    epsilon = K * arb(3).sqrt() * (Y * ytail.sqrt() + sec / (2 * alpha * arb(321 * 322).sqrt()))
    assert epsilon < c(".08")
    rho = c(".00003")
    diff = rho * rho + c(".00255") ** 2
    bound = (
        2 * arb(3).sqrt() * K * rho
        + 2 * epsilon * diff.sqrt()
        + rho * rho
        + 2 * r**322
        + 2 * q * pi.sqrt() * (5 * diff + arb(52) / 5 * (-arb(25)).exp())
    )
    assert bound < c(".00082")
    print("gradient residual factor and transfer cost", float(epsilon), float(bound))

    # Uniform interpolation allowances for angle and rate.
    amp = arb(2).sqrt() * c(R) * c(".8")
    curvature = 2 * arb(3).sqrt() * amp + 2 * pi.sqrt() * q * amp**2 * pi.sqrt() / 2
    assert curvature < 1
    gap = 1 - r * r
    # In the tripod second derivative the term from acos(r/2)^2
    # has modulus at most 2*(1/3+pi/(3*sqrt(3))) before scaling.
    assert 3 / (4 * pi**2) * 2 * (1 / gap + pi / gap ** (arb(3) / 2) + 1 + pi) < 12
    assert c(".00105") - ((pi / 144) ** 2 + 12 * c(".0025") ** 2) / 8 > c(".00098")
    assert c(".00098") - c(".00082") > c(".000159")


def two_sided():
    # Entire endpoint paths on the Bernstein ellipse of the radius interval.
    length = c("3.4")
    R0 = c("1.26")
    b = length * (R0 - 1 / R0) / 4
    v = 8 * c(".62") * b * (4 * b * b).exp()
    e = arb(1).exp()
    angle = v / (8 * e).sqrt()
    J = v * ((1 / (4 * e)) ** 2 + b * b / (8 * e)).sqrt()
    H = (c("2.35") ** 2 * (b * b + (J * angle.sinh() / angle) ** 2)).exp()
    error = 2 * H / R0**64 / (1 - 1 / R0**2).sqrt()
    assert error < c(".000013")
    assert 2 * (c(".000013") + (-(length**2)).exp()) < c(".00005")
    assert c(".00098") - arb(6).sqrt() * c(".00030") - c(".00005") > c(".00019")
    print("ellipse bound and uniform truncation error", float(H), float(error))


def grid(i):
    ctx.prec = 640
    theta = arb(i) / 144
    amps = [(arb(4) / 3).sqrt() * (theta + arb(2 * j) / 3).cos_pi() for j in range(3)]
    N = 140
    Y, _ = reference(N, 320, amps)
    U = head(Y)
    worst = -1
    for j in range(8):
        r = c(".9025") + c(".0025") * j
        gap = curve(U, r) - tripod(r) + 2 * r ** (N + 1) / 3
        assert gap < -c(".00105"), (i, j, float(gap))
        worst = max(worst, float(gap))
    return worst


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    ctx.prec = 1024
    consistency()
    constants()
    two_sided()
    with ProcessPoolExecutor(args.workers) as pool:
        print("Maximum grid upper", max(pool.map(grid, range(49))))
