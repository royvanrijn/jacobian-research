"""Directed exclusion of large common moments by tilted angular Schur rows."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from math import factorial

import numpy as np
from flint import arb, ctx

from check_three_cell_common_moment_axis import AXIS_WEIGHTS, N, angular_weights, radial_range
from check_three_cell_first_tilt_quartic_obstruction import enclose
from check_three_cell_joint_radial_head import A, B, HEAD
from check_three_cell_radial_purity_extension import RADIAL_CAPS, radial_caps, simplex


Q = Fraction
WIDTH_DEN = 96
PANEL_STEP = Q(1, 800)
UEND = Q(7, 2)
SCALE = 2**24
CHANNELS = 18
PRECISION = 120


@dataclass(frozen=True)
class Band:
    left: Fraction
    right: Fraction
    rate_step: Fraction
    first: tuple[Fraction, Fraction]
    other: tuple[Fraction, Fraction]
    price: Fraction
    threshold: Fraction


BANDS = (
    Band(Q(197, 250), Q(4, 5), Q(1, 10000),
         (Q(41, 20), Q(7, 20)), (Q(9, 4), Q(1, 24)), Q(5, 3), Q(377, 1000)),
    Band(Q(4, 5), Q(41, 50), Q(1, 2000),
         (Q(12, 5), Q(5, 12)), (Q(2), Q(1, 18)), Q(7, 4), Q(81, 200)),
    Band(Q(41, 50), Q(17, 20), Q(1, 2000),
         (Q(18, 5), Q(7, 12)), (Q(12, 5), Q(1, 15)), Q(19, 10), Q(56, 125)),
)


def dyad(z):
    """Integer endpoints at scale 2**24, rounded outwards."""
    lower = int((z.lower()*SCALE).floor().unique_fmpz())
    upper = int((z.upper()*SCALE).ceil().unique_fmpz())
    assert max(abs(lower), abs(upper)) < 2**31
    return lower, upper


def width_data():
    response = []
    pi = arb.pi()
    for m in range(1, N+1):
        m_pi = m*pi
        base = (arb(m)/3).sin_pi()/m_pi
        response.append([dyad((arb(m*j)/WIDTH_DEN).sin_pi()/m_pi-base)
                         for j in range(WIDTH_DEN+1)])
    cost = np.asarray([dyad(enclose(Q(j, WIDTH_DEN)**2))
                       for j in range(WIDTH_DEN+1)], dtype=np.int64)
    rows = []
    for i in range(WIDTH_DEN+1):
        for j in range(min(i, WIDTH_DEN-i)+1):
            k = WIDTH_DEN-i-j
            if k <= j:
                rows.append((i, j, k))
    squares = []
    for m in range(1, CHANNELS+1):
        m_pi = m*pi
        squares.append([dyad(2*((arb(m*j)/WIDTH_DEN).sin_pi()/m_pi)**2)
                        for j in range(WIDTH_DEN+1)])
    return (np.asarray(response, dtype=np.int64).transpose(0, 2, 1),
            np.asarray(squares, dtype=np.int64).transpose(0, 2, 1),
            cost.T, np.asarray(rows, dtype=np.int64).T)


def coeff_rows(left, right):
    """CM5 axis coefficients with the radial factors removed."""
    lo, hi = map(enclose, (left, right))
    dl, dh = 1-hi**2, 1-lo**2
    divisor = arb(3*sum(j*j for j in AXIS_WEIGHTS)).sqrt()
    rows = []
    offset = 0
    for n in range(1, N+1):
        for m, q in angular_weights(n):
            fac = arb(AXIS_WEIGHTS[offset])/divisor
            a = fac*(enclose(q)*(2*lo)**n/(dh**(n+1)*factorial(n))).sqrt()
            b = fac*(enclose(q)*(2*hi)**n/(dl**(n+1)*factorial(n))).sqrt()
            rows.append((n, m, a.union(b)))
            offset += 1
    assert offset == len(AXIS_WEIGHTS)
    return rows, lo**2/dh, hi**2/dl


def dot_upper(coeffs, responses):
    ranges = np.asarray([dyad(x) for x in coeffs], dtype=np.int64)
    cl, cu = ranges[:, 0, None], ranges[:, 1, None]
    rl, ru = responses[:, 0, :], responses[:, 1, :]
    # At most 3 * (N + CHANNELS + 1) products enter a triangle score.
    assert int(np.max(np.abs(ranges)))*int(np.max(np.abs(responses))) < 2**53
    return np.sum(np.maximum(np.maximum(cl*rl, cl*ru), np.maximum(cu*rl, cu*ru)), axis=0)


def panel_support(coeffs, tab, penalty, angle):
    response, squares, cost, ij = tab
    plo, phi = dyad(-penalty)
    assert max(abs(plo), abs(phi))*int(np.max(np.abs(cost))) < 2**53
    tail_cost = np.maximum(np.maximum(plo*cost[0], plo*cost[1]),
                           np.maximum(phi*cost[0], phi*cost[1]))
    heights = dot_upper(coeffs, response)+dot_upper(angle, squares)+tail_cost
    best = arb(int(np.max(heights[ij[0]]+heights[ij[1]]+heights[ij[2]])))/SCALE**2
    err = arb(3)/(8*WIDTH_DEN**2)*(arb.pi()*sum(m*abs(c) for m, c in enumerate(coeffs, 1))
                                       +2*abs(penalty)+4*sum(abs(c) for c in angle))
    return best+err+penalty


def radial_gap(left, right):
    """Use JRH1 for the first two squared radial moments."""
    lo, hi = map(enclose, (left, right))
    rho = lo.union(hi)
    rt = rho**8
    coeff2 = rho**2-rt
    coeff4 = rho**4-rt
    scaled = coeff2/enclose(A**2)
    leftover = max(arb(0), (coeff4-scaled*enclose(B**2)).upper())
    joint = scaled*enclose(HEAD)+leftover*enclose(RADIAL_CAPS[1])
    radial = arb(1)/3+2*rt/3+joint+(rho**6-rt)*enclose(RADIAL_CAPS[2])
    return simplex(lo)-radial


def gauge_rows(lo, hi, band):
    """Upper prefactor, lower decay and upper constant of each tilted row."""
    dmin, dmax = 1-hi**2, 1-lo**2
    rows = []
    for m in range(1, CHANNELS+1):
        a, c = map(enclose, band.first if m == 1 else band.other)
        tilted = (hi**m/(1+a*dmin)**(m+1)).upper()
        decay = (a*lo**2/(1+a*dmax)).lower()
        constant = (c*hi**m).upper()
        rows.append((a, c, tilted, decay, constant))
    return rows


def slice_support(rate, tab, band):
    left, right = rate
    rows, klo, khi = coeff_rows(left, right)
    lo, hi = map(enclose, rate)
    floor = (lo**8).lower()
    price = enclose(band.price)
    high_tail = (hi**(CHANNELS+1)).upper()
    low_tail = (lo**(CHANNELS+1)).lower()
    penalty = (price*(high_tail-floor)).upper()
    channels = gauge_rows(lo, hi, band)

    pol = [arb(0)]*N
    pi = arb.pi()
    for n, m, co in rows:
        pol[n-1] += abs(co)*(m*pi/2)
    u = enclose(UEND)
    beta = 1+klo
    tail_mix = (arb(2)/3)*max(arb(0), penalty)
    for m, (_, c, tilted, decay, constant) in enumerate(channels, 1):
        hm = constant/c+tilted*(-decay*u*u).exp()/c
        tail_mix += max(arb(0), (price*(hm-low_tail)).upper())*6/(m*pi)**2
    tail = (arb(2)/3)*sum(
        v*(beta*u*u).gamma_upper(1+arb(n)/2)/beta**(1+arb(n)/2)
        for n, v in enumerate(pol, 1)
    )+tail_mix*(-u*u).exp()

    total = tail
    count = UEND/PANEL_STEP
    assert count.denominator == 1
    for i in range(count.numerator):
        x, y = enclose(i*PANEL_STEP), enclose((i+1)*PANEL_STEP)
        rad = [a.union(b) for n in range(1, N+1)
               for a, b in [(radial_range(n, x, y, khi)[0], radial_range(n, x, y, klo)[1])]]
        coeffs = [arb(0)]*N
        for n, m, w in rows:
            coeffs[m-1] += w*rad[n-1]
        # Both the numerator and denominator of the row ratio decrease in
        # radius. Use the left numerator and right denominator.
        angle = [(price*((constant+tilted*(-decay*x*x).exp())/(c+(-a*y*y).exp())-low_tail)).upper()
                 for a, c, tilted, decay, constant in channels]
        total += ((-x*x).exp()-(-y*y).exp())*panel_support(coeffs, tab, penalty, angle)
    gap = radial_gap(left, right)
    assert gap > 0, (left, right, gap)
    return total-price*gap, gap


def init_worker():
    ctx.prec = PRECISION
    global WIDTH_TABLE
    WIDTH_TABLE = width_data()


def verify_slab(args):
    left, right, band = args
    supp, _ = slice_support((left, right), WIDTH_TABLE, band)
    assert supp < enclose(band.threshold), (left, right, supp)
    # Multiprocessing passes a rational outward upper endpoint, never a float.
    mantissa, exponent = supp.upper().man_exp()
    return Q(int(mantissa))*Q(2)**int(exponent)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--band", type=int, choices=range(len(BANDS)))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    ctx.prec = PRECISION
    for bound, cap in zip(radial_caps(), RADIAL_CAPS, strict=True):
        assert bound < enclose(cap)
    bands = BANDS if args.band is None else (BANDS[args.band],)
    if args.workers == 1:
        init_worker()
    for band in bands:
        tasks = []
        left = band.left
        while left < band.right:
            right = min(left+band.rate_step, band.right)
            tasks.append((left, right, band))
            left = right
        if args.workers == 1:
            worst = max(map(verify_slab, tasks))
        else:
            with ProcessPoolExecutor(max_workers=args.workers, initializer=init_worker) as pool:
                worst = max(pool.map(verify_slab, tasks))
        gap = (band.threshold-worst)/band.price
        print(f"[{band.left},{band.right}] {len(tasks)} slabs: moment bound "
              f"{enclose(worst)}; deficit above threshold {enclose(gap)}", flush=True)


if __name__ == "__main__":
    main()
