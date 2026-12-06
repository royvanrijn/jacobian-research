"""Replay the normalized shell operator for mixed equal-pair widths."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import cache, partial
from math import comb, factorial

from flint import arb, arb_mat, ctx

from check_three_cell_sharp_aligned_pair import assoc_to_radial, gram
from check_three_cell_sharp_angular_diagonal import FINE_CUTS, row_endpoint
from check_three_cell_radial_angular_prices import enclose, positive_pivots


@cache
def coefficients(degree, gap):
    """Positive row power moments, scaled by the squared gap and pi squared."""
    small = (1 - 2*gap) / 3
    large = (1 + gap) / 3
    pi = arb.pi()
    cosine_moments = [arb(0)]
    for m in range(1, degree + 1):
        diagonal = Q(9, 4) if m % 3 else Q(0)
        mean = (pi*enclose(m*small)).sin() + 2*(pi*enclose(m*large)).sin()
        cosine_moments.append((enclose(diagonal) - mean*mean/3) / enclose((m*gap)**2))
    power_moments = []
    for n in range(1, degree + 1):
        value = sum(
            enclose(Q(comb(n, (n-m)//2), 2**(n-1))) * cosine_moments[m]
            for m in range(1 + (n % 2 == 0), n+1, 2)
        )
        assert value > 0, (gap, n, value)
        power_moments.append(value)
    return tuple(power_moments)


def lower_rows(rate, refinement, _unused=Q(0), *, gap):
    """Use the monotone row at the lower rate and largest width gap."""
    scale = rate*rate / (1 - rate*rate)
    values = coefficients(270, gap)
    origin = values[0]/arb.pi()**(arb(3)/2) * (-enclose(FINE_CUTS[0])).exp()
    assert origin > 0
    yield Q(0), FINE_CUTS[0]/scale, origin.lower()*enclose(scale).sqrt(), True
    raw = (*FINE_CUTS, Q(45), Q(50), Q(55), Q(60), Q(65), Q(70))
    cuts = tuple(
        a + (b-a)*Q(j, refinement)
        for a, b in zip(raw, raw[1:])
        for j in range(refinement)
    ) + (raw[-1],)
    for left, right in zip(cuts, (*cuts[1:], None)):
        bound = row_endpoint(enclose(left), values)
        assert bound > 0
        yield left/scale, None if right is None else right/scale, bound, False


def gap_interval(low, high):
    return enclose((low+high)/2) + arb(0, 1)*enclose((high-low)/2)


@cache
def upper_width_weight(m, gap_low, gap_high):
    pi = arb.pi()
    gap = gap_interval(gap_low, gap_high)
    osc = (pi*m*(arb(1)/3 - gap/6)).cos().abs_upper()
    angle = pi*m*gap/2
    assert angle > 0
    angle_low = angle.lower()
    # The sinc is positive decreasing up to its first zero.
    if angle.upper() < pi.lower():
        sinc = (angle_low.sin()/angle_low).upper()
    else:
        sinc = min(arb(1), (angle.sin().abs_upper()/angle_low).upper())
    return (2*osc*osc*sinc*sinc).upper()


@cache
def energy_fixed(rate, degree, gap_low, gap_high):
    """Positive degree head in the common even and odd Laguerre basis."""
    r = enclose(rate)
    terms = [[], []]
    powers = [r**j for j in range(degree + 1)]
    for m in range(1, 2*degree + 1):
        odd = m % 2
        coefficient = upper_width_weight(m, gap_low, gap_high)
        for p in range((2*degree-m)//2 + 1):
            basis = assoc_to_radial(m, p)
            h = m // 2
            weight = (enclose(Q(factorial(p), factorial(p+m)))*coefficient).sqrt()
            coordinates = [weight*powers[p+h-j]*value for j, value in enumerate(basis)]
            if not odd:
                coordinates = coordinates[1:]
            coordinates += [arb(0)] * (degree - len(coordinates))
            assert len(coordinates) == degree
            terms[odd].append(coordinates)
    even_features, odd_features = map(arb_mat, terms)
    even_head = even_features.transpose() * even_features
    for j in range(degree):
        even_head[j, j] += 1
    odd_head = odd_features.transpose() * odd_features
    return arb_mat([
        [
            even_head[i, j] if i < degree and j < degree
            else odd_head[i-degree, j-degree] if i >= degree and j >= degree
            else arb(0)
            for j in range(2*degree)
        ]
        for i in range(2*degree)
    ])


def tail(rate, degree, cap, gap_low, gap_high):
    r = enclose(rate)
    coefficient_sum = 1 + sum(
        upper_width_weight(j, gap_low, gap_high) for j in range(1, 2*degree + 1)
    )
    far = 8 / (arb.pi()*enclose(gap_low)*(2*degree+1))**2
    return cap * r**(2*degree+1) * (coefficient_sum + far/(1-r))


def verify_fixed(args):
    lo, hi, c1, c2, n, ref, finite = args
    alo, ahi = (1-3*c2)/2, (1-3*c1)/2
    ctx.prec = 1800
    gram_matrix, cap = gram(
        lo, hi, n, ref, "reciprocal", row_builder=partial(lower_rows, gap=ahi),
    )
    head = energy_fixed(hi, n, alo, ahi)*arb(2)/3
    error = tail(hi, n, cap, alo, ahi)*arb(2)/3
    total = enclose(finite) + error
    assert total < enclose(Q(".998084")), (args, total)
    pivot = positive_pivots(enclose(finite)*gram_matrix - gram_matrix*head*gram_matrix)
    return args, pivot.lower().str(7), total.upper().str(9)


def deformation_norm(hi, cap, gap_low, gap_high):
    """Weighted energy norm of the varying-shell minus fixed-shell map."""
    r = enclose(hi)
    pi = arb.pi()
    delta = enclose((gap_high-gap_low)/2)
    gap = gap_interval(gap_low, gap_high)
    harmonic_cutoff = 64
    bound = arb(0)
    for m in range(1, harmonic_cutoff + 1):
        angle = pi*m*gap/2
        phase = pi*m*(arb(1)/3 - gap/6)
        sinc = angle.sin()/angle
        sinc_derivative = (angle*angle.cos() - angle.sin())/(angle*angle)
        derivative = (
            (pi*m/6)*phase.sin()*sinc + (pi*m/2)*phase.cos()*sinc_derivative
        )
        bound += r**m * derivative.abs_upper()**2
    # The positive-angle sinc and its derivative have inverse-angle bounds.
    base = enclose(gap_low)
    tail_derivative = (arb(4)/3 + 2/(pi*(harmonic_cutoff+1)*base))/base
    bound += tail_derivative**2 * r**(harmonic_cutoff+1)/(1-r)
    return delta * (arb(4)*cap*bound/3).sqrt()


def verify_variable(args):
    lo, hi, c1, c2, n, ref, finite, goal = args
    alo, ahi = (1-3*c2)/2, (1-3*c1)/2
    center = (alo+ahi)/2
    ctx.prec = 1800
    gram_matrix, cap = gram(
        lo, hi, n, ref, "reciprocal", row_builder=partial(lower_rows, gap=ahi),
    )
    head = energy_fixed(hi, n, center, center)*arb(2)/3
    error = tail(hi, n, cap, center, center)*arb(2)/3
    delta = deformation_norm(hi, cap, alo, ahi)
    total = ((enclose(finite)+error).sqrt()+delta)**2
    assert total < enclose(goal), (args, total)
    pivot = positive_pivots(enclose(finite)*gram_matrix - gram_matrix*head*gram_matrix)
    return args, pivot.lower().str(7), total.upper().str(9)


VARIABLE_INTERVALS = (
    (".892", ".900", ".991", ".997350"),
    (".900", ".906", ".990", ".996658"),
    (".906", ".909", ".987", ".993797"),
    (".909", ".912", ".987", ".993993"),
    (".912", ".914", ".985", ".992115"),
    (".914", ".916", ".987", ".994273"),
    (".916", ".918", ".984", ".991426"),
    (".918", ".920", ".987", ".994616"),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--only", type=int)
    parser.add_argument("--fixed-palette", action="store_true")
    args = parser.parse_args()
    if args.fixed_palette:
        cases = [(Q(".920"), Q(".920"), Q(".220"), Q(".221"), 70, 4, Q(".998"))]
        check = verify_fixed
    else:
        cases = [
            (Q(lo), Q(hi), Q(".24965"), Q(".24985"), 69, 2, Q(cap), Q(goal))
            for lo, hi, cap, goal in VARIABLE_INTERVALS
        ]
        assert cases[0][0] == Q(".892") and cases[-1][1] == Q(".920")
        assert all(left[1] == right[0] for left, right in zip(cases, cases[1:]))
        check = verify_variable
    if args.only is not None:
        cases = [cases[args.only]]
    if args.workers == 1:
        results = map(check, cases)
        for receipt in results:
            print(receipt, flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for receipt in pool.map(check, cases):
                print(receipt, flush=True)


if __name__ == "__main__":
    main()
