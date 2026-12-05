"""Directed joint low-mixing exclusion through correlation 0.955."""

from fractions import Fraction
from itertools import product
from math import ceil, comb, factorial

from flint import arb, ctx
import numpy as np

from check_three_cell_phase_rate_transport import simplex, slope

THRESHOLDS = ((".595", ".099"), (".334", ".463"), (".251", ".449"), (".247", ".404"))
CAPS = (".2164", ".1529", ".1239", ".1073")

SCALE = 64_000_000
BREAKS = np.array([-366205*64+636516*i for i in range(65)], dtype=np.int64)
PRICE_TWICE = range(-12, 13)
CUTOFF_MILLIONTHS = (
    (
        1185417, 1136100, 1086767, 1037396, 987928, 938232, 887994,
        836509, 782250, 722166, 651064, 563349, 463363, 386464,
        403716, 588160, 917799, 1215066, 1512334, 1809601, 2106869,
        2404136, 2701404, 2998671, 3295939,
    ),
    (
        -2076, -51383, -100689, -149995, -199301, -248607, -297913,
        -347219, -396526, -445832, -169199, 84685, 334011, 599703,
        880172, 1169405, 1463051, 1758744, 2055345, 2352334, 2649488,
        2946709, 3243958, 3541218, 3838482,
    ),
)
JOINT_CAP = ".283"
SLABS = ((".88", ".90", ".12"), (".90", ".91", ".11"),
         (".91", ".925", ".087"), (".925", ".94", ".056"),
         (".94", ".95", ".026"), (".95", ".955", ".007"))


def exact(value):
    return arb(str(value))


def polynomial(coefficients, value):
    out = arb(0)
    for coefficient in reversed(coefficients):
        out = out * value + coefficient
    return out


def survival_coefficients(coefficients):
    """Polynomial P with integral_x^infty f(t)e^-t dt=e^-x P(x)."""
    return tuple(sum((coefficients[j] * (factorial(j)//factorial(k))
                      for j in range(k, len(coefficients))), arb(0))
                 for k in range(len(coefficients)))


def positive_part_upper(coefficients):
    end = arb(32)
    full_tail = polynomial(survival_coefficients(tuple(map(abs, coefficients))), end)
    bound = full_tail * (-end).exp()
    primitive = survival_coefficients(coefficients)
    stack = [(arb(0), end, 0)]
    while stack:
        left, right, depth = stack.pop()
        width = right - left
        midpoint = (left + right) / 2
        image = polynomial(coefficients, arb(midpoint, width/2))
        if image <= 0:
            continue
        wl, wr = (-left).exp(), (-right).exp()
        if image >= 0:
            bound += wl*polynomial(primitive, left) - wr*polynomial(primitive, right)
        elif depth >= 27:
            bound += image.upper() * (wl-wr)
        else:
            stack.extend(((left, midpoint, depth+1), (midpoint, right, depth+1)))
    return bound


def verify_caps():
    for degree, (upper_threshold, lower_threshold), cap in zip(
            range(1, 5), THRESHOLDS, CAPS, strict=True):
        coefficients = tuple(arb((-1)**j * comb(degree, j))/factorial(j)
                             for j in range(degree+1))
        sides = []
        for threshold, sign in ((upper_threshold, 1), (lower_threshold, -1)):
            cutoff = exact(threshold)
            shifted = (sign*coefficients[0] - cutoff,
                       *(sign*q for q in coefficients[1:]))
            sides.append((cutoff/3 + positive_part_upper(shifted)).upper())
        upper, neg_lower = sides
        assert upper < 2*neg_lower and neg_lower < 2*upper
        sq = upper**2 + neg_lower**2 + (upper-neg_lower)**2
        assert sq < exact(cap)
        print(f"Laguerre degree {degree}, individual bounds {upper}, {neg_lower}; squared label sum < {cap}")



def directed_conditional_caps():
    """Upward integer enclosure of S times each signed L2 support."""
    for threshold, sign, endpoint in ((".099", -1, -BREAKS[0]),
                                       (".595", 1, BREAKS[-1])):
        cut = exact(threshold)
        support = cut/3+positive_part_upper((sign-cut, arb(-sign)))
        assert SCALE*support < int(endpoint)
    low, high = BREAKS[:-1], BREAKS[1:]
    caps = []
    for sign, thresholds in zip((-1, 1), CUTOFF_MILLIONTHS, strict=True):
        assert len(thresholds) == len(PRICE_TWICE)
        candidates = []
        for numerator, threshold in zip(PRICE_TWICE, thresholds, strict=True):
            eta = arb(numerator)/2
            cut = arb(threshold)/10**6
            coefficients = (eta+sign-cut, -eta-2*sign, arb(sign)/2)
            price = cut/3+positive_part_upper(coefficients)
            scaled = int((2*SCALE*price).upper().ceil().unique_fmpz())
            endpoint = low if numerator >= 0 else high
            candidates.append((scaled-numerator*endpoint+1)//2)
        caps.append(np.min(candidates, axis=0))
    assert np.max(np.abs(caps)) < SCALE
    return np.array(caps).T


def verify_joint_cap():
    low, high = BREAKS[:-1], BREAKS[1:]
    cap4 = directed_conditional_caps()
    cap2_global, cap4_global = (ceil(Fraction(value)*SCALE**2) for value in CAPS[:2])
    maximum = 0
    count = len(low)
    maximum_partial = np.maximum(low**2, high**2)
    for i, j in product(range(count), repeat=2):
        lthird = np.maximum(low, -high[i]-high[j])
        hthird = np.minimum(high, -low[i]-low[j])
        possible = lthird <= hthird
        if not np.any(possible):
            continue
        rad2 = np.minimum(maximum_partial[i]+maximum_partial[j]
                          +np.maximum(lthird**2,hthird**2), cap2_global)
        d1,d2,d3 = cap4[i],cap4[j],cap4
        rad4 = np.zeros(count, dtype=np.int64)
        for u,v,w in ((d1,d2,d3), (d1,d3,d2), (d2,d3,d1)):
            for ui,vi in product(range(2),repeat=2):
                U = (-1 if ui==0 else 1)*u[...,ui]
                V = (-1 if vi==0 else 1)*v[...,vi]
                W = -U-V
                value = np.where((W>=-w[...,0])&(W<=w[...,1]), U*U+V*V+W*W, 0)
                rad4 = np.maximum(rad4, value)
        value = 10*rad2+7*np.minimum(rad4, cap4_global)
        maximum = max(maximum, int(np.max(value[possible])))
    bound = Fraction(maximum,10*SCALE**2)
    assert bound < Fraction(JOINT_CAP)
    print("Joint first-two Laguerre cap", bound, "<", JOINT_CAP, flush=True)


def verify_mixing_slabs():
    joint = exact(JOINT_CAP)
    c2,c3,c4 = map(exact,CAPS[1:])
    for left,right,mixing in SLABS:
        lo,hi,m = map(exact,(left,right,mixing))
        w1 = 16/arb.pi()**2*m**2*(1+(2/(3*m)).log())
        margins = []
        for pay_residual in (False,True):
            # Bound a*(R2+.7*R4)+(b-.7*a)_+*C2 using the maximum
            # of the following two polynomials.
            residual2 = c2 if pay_residual else arb(0)
            q2 = m-w1+joint-7*residual2/10
            q10 = arb(2)/3-(m+joint+c3+c4)-3*residual2/10
            for index in range(8):
                panel_lo = lo+(hi-lo)*index/8
                panel_hi = lo+(hi-lo)*(index+1)/8
                r = panel_lo.union(panel_hi)
                derivative = (w1+2*q2*r+4*residual2*r**3+6*c3*r**5
                              +8*c4*r**7+10*q10*r**9)
                assert derivative > slope(r)
            upper = (arb(1)/3+w1*hi+q2*hi**2+residual2*hi**4+c3*hi**6
                     +c4*hi**8+q10*hi**10)
            margin = simplex(hi)-upper
            assert margin > 0
            margins.append(margin.lower())
        print(f"{left} through {right}, mixing <= {mixing}, directed margin >= {min(margins)}",
              flush=True)


if __name__ == "__main__":
    ctx.prec = 100
    verify_caps()
    verify_joint_cap()
    verify_mixing_slabs()
