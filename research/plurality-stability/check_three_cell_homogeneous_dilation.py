"""Verify a balanced homogeneous-feature obstruction on a correlation band."""
from fractions import Fraction
from functools import lru_cache

from flint import arb, ctx

from check_three_cell_compatible_polar import polar_head, shell_masses, validate_profile, weighted
from check_three_cell_first_tilt_quartic_obstruction import enclose


ORDER = 120
PRECISION = 128
LOWER = Fraction(197, 250)
UPPER = Fraction(17, 20)
SPLIT = Fraction(121, 200)
AMPLITUDES = (
    100000, 68679, 53386, 40600, 30321, 22309, 16205, 11627,
    8217, 5671, 4372, 3481, 2731, 2015, 1393, 1004,
    417, 543, 724, 894, 1060, 1232, 1428, 1704,
)


def witness():
    survival = sorted(
        {Fraction(j, 12) for j in range(13)}
        | {SPLIT, *(1 - Fraction(2)**(-j) for j in range(3, 14))},
        reverse=True,
    )
    inner = [u >= SPLIT for u in survival[1:]]
    measure = [u - v for u, v in zip(survival, survival[1:])]
    raw = [Fraction(value, 100000) for value in AMPLITUDES]
    inner_mass = sum(w*a for w, a, i in zip(measure, raw, inner, strict=True) if i)
    outer_mass = sum(w*a for w, a, i in zip(measure, raw, inner, strict=True) if not i)
    scale = inner_mass / (2 * outer_mass)
    amplitude = [a if i else a*scale for a, i in zip(raw, inner, strict=True)]
    assert all(0 <= a <= 1 for a in amplitude)
    half = Fraction(1, 2)
    reference = Fraction(1, 3)
    widths = [(0, half, half) if i else (1, 0, 0) for i in inner]
    actual = [tuple(reference + a*(u-reference) for u in row)
              for a, row in zip(amplitude, widths, strict=True)]
    validate_profile(survival, actual)
    l1 = [sum(abs(u-reference) for u in row) for row in widths]
    norms = [sum(w*a**k*delta for w, a, delta in zip(measure, amplitude, l1, strict=True))
             for k in (1, 2, 4)]
    return survival, widths, amplitude, actual, norms


def homogeneous_features(widths, amplitude):
    pi = arb.pi()
    amplitude = list(map(enclose, amplitude))
    features = []
    for m in range(ORDER + 1):
        if m == 0:
            reference = arb(1)/3
            departure = [[enclose(u)-reference for u in row] for row in widths]
        else:
            denominator = pi*m
            reference = (arb(m)/3).sin_pi()/denominator
            departure = [[(m*enclose(u)).sin_pi()/denominator-reference for u in row]
                         for row in widths]
        linear = tuple(2*reference*a**2*sum(row)
                       for a, row in zip(amplitude, departure, strict=True))
        quadratic = tuple(zip(*(tuple(a*u for u in row)
                                for a, row in zip(amplitude, departure, strict=True))))
        features.append((linear, quadratic))
    return features


def homogeneous_gain(rate, survival, features):
    rho = enclose(rate)
    d = 1 - rho**2
    degree_weight = d
    parity = [arb(1), arb.pi()/4]
    gain = arb(0)
    for n in range(ORDER + 1):
        masses = shell_masses(survival, n, d)
        seed = n % 2
        coefficient = parity[seed]
        for m in range(seed, n + 1, 2):
            linear, quadratic = features[m]
            pairing = sum(weighted(masses, col)**2 for col in quadratic)
            gain += coefficient*degree_weight*(1 if m == 0 else 2) * (
                weighted(masses, linear) + pairing)
            coefficient *= arb(n-m)/(n+m+2)
        if seed:
            parity[1] *= arb((n+2)**2)/((n+1)*(n+3))
        degree_weight *= rho
    tail = 4*(1 + rho)*rho**(ORDER+1)
    return gain + (-tail).union(tail)


def cover(gain, curvature):
    pending = [(LOWER, UPPER, 0)]
    accepted = []
    while pending:
        a, b, depth = pending.pop()
        chord = enclose(curvature * (b-a)**2 / 8)
        lower = min(gain(a).lower(), gain(b).lower()) - chord
        if lower > 0:
            accepted.append(lower.lower())
        elif depth < 16:
            midpoint = (a + b)/2
            pending.extend(((a, midpoint, depth + 1), (midpoint, b, depth + 1)))
        else:
            raise ArithmeticError(f"Unverified sign on {a} to {b}")
    return len(accepted), min(accepted)


def endpoint_cost_constants():
    x = arb(6)
    pi = arb.pi()
    denominator = (pi*x).sqrt()
    assert 3*(1+1/x)/(pi*denominator) < enclose(Fraction(2567, 10000))
    assert (-x/4).exp()/denominator < enclose(Fraction(514, 10000))
    assert (-x).exp()+denominator*(-3*x/4).exp() < enclose(Fraction(508, 10000))
    root = arb(3).sqrt()
    first_mode = root*(9*root-3*pi)/(2*pi**2)
    assert first_mode*pi.sqrt()*(-arb(16)/9).exp() > enclose(Fraction(58, 10000))
    assert first_mode*denominator*(-x).exp() > enclose(Fraction(58, 10000))
    r = enclose(Fraction(4, 5))
    assert r**30*(1+1/(1-r**2)) < enclose(Fraction(468, 100000))
    print("The explicit radial endpoint bounds in HD3 and HD4 pass.")


def main():
    ctx.prec = PRECISION
    endpoint_cost_constants()
    survival, widths, amplitude, actual, norms = witness()
    features = homogeneous_features(widths, amplitude)
    exact_norm, homogeneous_norm, cross_norm = map(enclose, norms)
    assert (arb(40)/3)**2*(-arb(17)/10).exp() < 33
    assert 33*(homogeneous_norm + 2*cross_norm.sqrt()) < arb(4)/5
    assert 33*(exact_norm + 2*exact_norm.sqrt()) < 11

    @lru_cache(maxsize=None)
    def cone(rate):
        return homogeneous_gain(rate, survival, features)

    @lru_cache(maxsize=None)
    def ordinary_deficit(rate):
        return -polar_head(enclose(rate), ORDER, survival, actual)[0]

    for rate in (LOWER, Fraction(4, 5), Fraction(41, 50), UPPER):
        print(f"rho={rate}  conic gain {cone(rate)}  actual gain {-ordinary_deficit(rate)}")
    n, lower = cover(cone, Fraction(4, 5))
    print(f"Conic gain on [{LOWER},{UPPER}]: {n} intervals, lower bound {lower}")
    n, lower = cover(ordinary_deficit, Fraction(11))
    print(f"Actual deficit on [{LOWER},{UPPER}]: {n} intervals, lower bound {lower}")


if __name__ == "__main__":
    main()
