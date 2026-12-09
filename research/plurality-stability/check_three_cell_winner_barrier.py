#!/usr/bin/env python3
"""Directed scalar checks for the depth conversion (WB2) of the winner barrier.

This checker does not verify the barrier inequality (WB) itself, which is
only sampled by explore_three_cell_winner_barrier.py.
"""

from fractions import Fraction

from flint import arb, ctx

ctx.prec = 200


def exact(value):
    exact_value = Fraction(value)
    return arb(exact_value.numerator) / exact_value.denominator


def cdf(x):
    return 1 - (x / arb(2).sqrt()).erfc() / 2


# band: (low, high, h, Rc, rB, z1, k or None for linear, D0, P)
BANDS = [
    ("[9/10,91/100]", "9/10", "91/100", "1/200", 19, 3, 2, None, "8/10000000", 16),
    ("[9/10,19/20]", "9/10", "19/20", "21/10000", 31, 3, 2, 6, "3/100000000", 26),
]


def shape(r, z1, k):
    r, z1 = exact(r), exact(z1)
    return (r - z1) if k is None else (r - z1) * (1 + r / exact(k))


def check(name, low, high, h, Rc, rB, z1, k, D0, P):
    low, high, h, D0 = exact(low), exact(high), exact(h), exact(D0)
    sigma_low = (1 - low * low).sqrt()
    # Reference gap at depth h for the lowest correlation; G_rho(h) increases with rho.
    G_h = 2 * cdf(low * h / sigma_low) - 1
    # Barrier normalization Lambda(Rc) = (1 - 10^-4) G_h.
    top = (1 - exact("1/10000")) * G_h
    c = top / shape(Rc, z1, k)
    assert shape(rB, z1, k) > 0, "barrier must be positive on the annulus"
    # BW1-BW2 inner bound at r_B, with the largest kernel factor on the band.
    G0_rB = D0 * (P + (exact(rB) ** 2 / 2).exp() / (1 - high * high))
    # Case t <= 1/10 and |x| >= 2: z >= sqrt(4 - 1/100) and U >= Phi(rho z/sigma) G_rho(t).
    z_min = (4 - exact("1/100")).sqrt()
    q0 = cdf(low * z_min / sigma_low)
    shallow_floor = q0 * G_h
    assert shallow_floor > top, "depth-h floor must exceed Lambda(Rc)"
    assert shallow_floor > G0_rB, "depth-h floor must exceed G0(r_B)"
    # Case t >= 1/10: U >= g(t) = [Phi(2 rho t/sigma) - 1/2]/2 from (BW).
    deep_floor = (cdf(2 * low * exact("1/10") / sigma_low) - exact("1/2")) / 2
    assert deep_floor > top and deep_floor > G0_rB
    # BW depth in B_2 at D <= 3/200000 is below 128 D <= h.
    assert 128 * D0 < h and D0 <= exact("3/200000") and D0 <= exact("1/1000")
    print(f"{name}: c={c.mid().str(6, radius=False)}, Lambda(Rc)<{top.upper().str(6, radius=False)}, "
          f"G0(rB)<{G0_rB.upper().str(6, radius=False)}, shallow floor>{shallow_floor.lower().str(8, radius=False)}, "
          f"deep floor>{deep_floor.lower().str(6, radius=False)}")
    return c


def rejected():
    # A floor computed without the tangential factor Phi(rho z/sigma) would be
    # invalid near the junction; with z >= 0 only, q0 drops to 1/2 and fails.
    low, h = exact("9/10"), exact("1/200")
    G_h = 2 * cdf(low * h / (1 - low * low).sqrt()) - 1
    assert not (exact("1/2") * G_h > (1 - exact("1/10000")) * G_h)
    # With the unnormalized slope Lambda(Rc) = G_h the shallow floor fails.
    sigma = (1 - low * low).sqrt()
    q0 = cdf(low * (4 - exact("1/100")).sqrt() / sigma)
    assert not (q0 * G_h > G_h)
    print("Rejected: junction floor 1/2 and the unnormalized slope both fail the depth-h comparison")


def main():
    for band in BANDS:
        check(*band)
    rejected()
    print("WB2 depth conversion verified; the barrier inequality (WB) is not checked here")


if __name__ == "__main__":
    main()
