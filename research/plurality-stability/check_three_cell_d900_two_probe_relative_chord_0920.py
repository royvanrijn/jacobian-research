"""Directed two-probe adverse budgets, single-probe budgets on the lower slabs, and relative
noise chords on [.892,.920]."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from math import comb, factorial
from flint import arb, arb_mat, ctx
import check_three_cell_d900_relative_noise_chord as UC
from check_three_cell_d900_inner_0888 import probe, PROBE
from check_three_cell_d900_joint_moment_0920 import directions, R as SECOND_RATE
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_radial_angular_probe_transition import probe_vector
from check_three_cell_sharp_angular_diagonal import sharp_rows, sharp_gram

DEGREE = 64
RESERVE = (Q(7, 1000), Q(7, 2000))
EDGES = tuple(map(Q, (".892", ".8955", ".899", ".9025", ".906", ".9095", ".913", ".9165", ".92")))
# (tau_1, tau_2, c, kappa) for each slab [EDGES[k], EDGES[k+1]].
WITNESSES = tuple(tuple(map(Q, row)) for row in (
    (".7", ".5", ".710", ".00140"),
    (".7", ".5", ".725", ".00150"),
    (".8", ".5", ".728", ".00161"),
    (".8", ".5", ".740", ".00173"),
    (".8", ".5", ".755", ".00187"),
    (".8", ".5", ".791", ".00203"),
    (".9", ".5", ".785", ".00222"),
    ("1", ".5", ".799", ".00242"),
))
# Single-probe budgets (tau_1, c) on the first four slabs; tau_2 = 0 (TP4), and the
# resulting caps on b_2/b_1 for single-probe adverse laws (TP5).
SINGLE = tuple(tuple(map(Q, row)) for row in (
    (".7", ".906", "2.72"),
    (".7", ".913", "2.821"),
    (".8", ".922", "3.184"),
    (".9", ".932", "3.612"),
))
# Directed caps on the largest eigenvalue of each angular frequency block, m=1..N.
SPECTRAL_CAPS = tuple(tuple(map(Q, row.split())) for row in (
    "3.467 2.6302 2.3479 2.2355 2.1618 2.0092 1.7888 1.5229 1.2302 .9257 .6207 .3235 .0425 .0001",
    "3.5675 2.705 2.4186 2.2954 2.2338 2.1008 1.8979 1.6461 1.3636 1.0654 .7627 .4644 .177 .0001",
    "3.6718 2.7838 2.4922 2.3599 2.3058 2.1929 2.0088 1.7725 1.5019 1.2115 .9129 .615 .3247 .0496",
    "3.7798 2.8677 2.5688 2.4309 2.3779 2.2854 2.1212 1.9019 1.6448 1.364 1.0712 .7753 .4837 .2018",
    "3.8959 2.9562 2.6488 2.5091 2.4504 2.3779 2.2348 2.0342 1.7922 1.5229 1.2376 .9457 .6544 .3697 .0961 .0001",
    "4.02 3.0497 2.733 2.5935 2.5246 2.4704 2.3495 2.1689 1.9439 1.6879 1.4122 1.126 .837 .5512 .2735 .0157",
    "4.1491 3.1498 2.8223 2.6827 2.6027 2.5625 2.4648 2.3059 2.0996 1.8589 1.5947 1.3164 1.0316 .7466 .4667 .1957",
    "4.2888 3.256 2.9178 2.776 2.6892 2.6544 2.5805 2.4448 2.259 2.0355 1.785 1.5167 1.2383 .9563 .6761 .4019 .1372 .0001",
))


def probes(right):
    """Both physical D900 probes in the radial Gram basis at the right rate."""
    first, second = probe(), directions()[1]
    raw = [q * 2**24 / SECOND_RATE**j for j, q in enumerate(second, 1)]
    assert all(q.denominator == 1 for q in raw)
    p1 = probe_vector(first, DEGREE, right, PROBE)
    p2 = probe_vector(tuple(int(q) for q in raw), DEGREE, right, SECOND_RATE)
    return p1, p2


def two_probe_cap(left, right, tau1, tau2, c):
    """Positive pivots give Q_r <= c J + tau1 b1^2 + tau2 b2^2 on [left,right]."""
    A, e = sharp_gram(sharp_rows(left, True), right, DEGREE)
    p1, p2 = probes(right)
    I = arb_mat([[int(i == j) for j in range(DEGREE)] for i in range(DEGREE)])
    W = I - enclose(tau1) * p1 * p1.transpose() - enclose(tau2) * p2 * p2.transpose()
    positive_pivots(W)
    return positive_pivots((enclose(c) - e) * W.inv() - A)


def configure(left, right):
    ctx.prec = 220
    UC.RIGHT, UC.LEFT = right, left
    UC.ROWS = sharp_rows(left, True)
    UC.lo, UC.hi = UC.noise(right), UC.noise(left)
    UC.u = UC.lo.union(UC.hi)
    UC.pi = arb.pi()
    UC.phi0 = 1 / (2 * UC.pi).sqrt()
    UC.root2 = arb(2).sqrt()


def spectral_charge(caps):
    """Nonradial negative Hermite curvature in units of int D|z|^2, degrees n<=N."""
    N = len(caps)
    assert N * UC.lo**2 > 3
    moments = [arb(0)] * (N + 1)
    for a, b, coef, origin in UC.ROWS:
        left = enclose(a)
        right = None if b is None else enclose(b)
        for k in range(N + 1):
            shape = arb(k + 1) - (arb(1) / 2 if origin else 0)
            m = left.gamma_upper(shape)
            if right is not None:
                m -= right.gamma_upper(shape)
            moments[k] += m / coef
    u = UC.u
    weights = [arb(0)] + [
        max(arb(0), (n * u * (1 + u**2)**(-arb(n) / 2 - 2) * (3 - (n - 1) * u**2)).upper())
        for n in range(1, N + 1)
    ]
    for m, cap in enumerate(caps, 1):
        vectors = [
            [(arb(factorial(j)) / factorial(j + m) * weights[m + 2 * j]).sqrt()
             * enclose(Q((-1)**k * comb(j + m, j - k), factorial(k))) for k in range(j + 1)]
            for j in range((N - m) // 2 + 1)
        ]
        gram = arb_mat([[sum(x * y * moments[m + i + j] for i, x in enumerate(a) for j, y in enumerate(b))
                         for b in vectors] for a in vectors])
        n = len(vectors)
        positive_pivots(arb_mat([[enclose(cap) * int(i == j) for j in range(n)] for i in range(n)]) - gram)
    bound = arb(0)
    panels = 6000
    for i in range(panels):
        z = enclose(Q(i, panels) - Q(1, 3)).union(enclose(Q(i + 1, panels) - Q(1, 3)))
        value = arb(0)
        for m, cap in enumerate(caps, 1):
            argument = m * UC.pi * z / 2
            sinc_square = arb(1)
            if not argument.contains(0):
                sinc_square = min(sinc_square, ((argument.sin() / argument)**2).upper())
            value += enclose(2 * cap) * sinc_square * (m * UC.pi / 3 + argument).cos()**2
        bound = max(bound, value.upper())
    return bound


def verify_slab(k):
    left, right = EDGES[k], EDGES[k + 1]
    tau1, tau2, c, kappa = WITNESSES[k]
    caps = SPECTRAL_CAPS[k]
    ctx.prec = 220
    pivot = two_probe_cap(left, right, tau1, tau2, c)
    configure(left, right)
    N = len(caps)
    radial = max((n * UC.u * (3 - (n - 1) * UC.u**2) / (1 + UC.u**2)**2).upper() for n in range(2, N + 1, 2))
    spectral = spectral_charge(caps)
    spectator = UC.spectator_charge(256, 192)
    total = (arb(radial) + spectral + spectator).upper()
    coefficient = (total * (UC.hi - UC.lo)**2 / 2).upper()
    assert coefficient < enclose(kappa), (k, coefficient)
    b1, b2 = tau1 / (1 - c), tau2 / (1 - c)
    # Equal endpoint reserves e1 b1^2 + e2 b2^2 dominate the debit strictly (TP3).
    spread = (UC.lo.sqrt() + UC.hi.sqrt())**2
    for e, b in zip(RESERVE, (b1, b2), strict=True):
        assert enclose(e) * spread > enclose(kappa * b), (k, e, b)
    single = None
    if k < len(SINGLE):
        tau, cs, ratio = SINGLE[k]
        single_pivot = two_probe_cap(left, right, tau, Q(0), cs)
        # TP5: reciprocal-row Gram of both probes for the same row, U = P^T A P.
        A, _ = sharp_gram(sharp_rows(left, True), right, DEGREE)
        p1, p2 = probes(right)
        u11 = (p1.transpose() * A * p1)[0, 0]
        u12 = (p1.transpose() * A * p2)[0, 0]
        u22 = (p2.transpose() * A * p2)[0, 0]
        assert u11 > 0 and u11 * u22 > u12**2
        excess = (u22 - u12**2 / u11) * (enclose(tau / (1 - cs)) - 1 / u11)
        assert excess > 0
        assert abs(u12 / u11) + excess.sqrt() < enclose(ratio), (k, ratio)
        single = (float(single_pivot), tau, cs, kappa * tau / (1 - cs), ratio)
    return (k, float(pivot), N, float(radial), float(spectral), float(spectator), float(total),
            float(coefficient), b1, b2, kappa * b1, kappa * b2, single)


def control():
    """The cap must reject a radial coefficient below the certified one."""
    tau1, tau2, _, _ = WITNESSES[1]
    for tau_a, tau_b, cap in ((tau1, tau2, Q(".72")), (SINGLE[0][0], Q(0), Q(".9"))):
        try:
            two_probe_cap(EDGES[1] if tau_b else EDGES[0], EDGES[2] if tau_b else EDGES[1], tau_a, tau_b, cap)
        except AssertionError:
            continue
        raise AssertionError("control radial cap accepted")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--slab", type=int, action="append")
    args = parser.parse_args()
    assert len(EDGES) == len(WITNESSES) + 1 == len(SPECTRAL_CAPS) + 1
    slabs = args.slab or range(len(WITNESSES))
    ctx.prec = 220
    control()
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(verify_slab, slabs):
            k, pivot, N, radial, spectral, spectator, total, coefficient, b1, b2, d1, d2, single = row
            print(f"[{EDGES[k]},{EDGES[k+1]}] TP1 least pivot {pivot:.3e}  "
                  f"J <= {float(b1):.4f} b1^2 + {float(b2):.4f} b2^2  "
                  f"TP2 N={N} radial {radial:.3f} spectral {spectral:.3f} spectator {spectator:.3f} "
                  f"sum {total:.3f} chord {coefficient:.6f} < {float(WITNESSES[k][3])}  "
                  f"debit <= {float(d1):.6f} b1^2 + {float(d2):.6f} b2^2", flush=True)
            if single is not None:
                spivot, tau, cs, debit, ratio = single
                print(f"[{EDGES[k]},{EDGES[k+1]}] TP4 single probe tau {tau} c {cs} least pivot {spivot:.3e}  "
                      f"J <= {float(tau / (1 - cs)):.4f} b1^2  debit <= {float(debit):.7f} b1^2  "
                      f"TP5 b2 < {float(ratio)} b1", flush=True)
    print("two-probe adverse budgets and relative noise chords verified on", len(list(slabs)), "slabs;",
          "uniform endpoint reserve", *map(str, RESERVE), flush=True)


if __name__ == "__main__":
    main()
