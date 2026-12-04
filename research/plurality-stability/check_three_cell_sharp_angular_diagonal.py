"""Directed replay of the sharp angular diagonal radial compression (SD3)."""

import json
from fractions import Fraction
from math import comb, factorial
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_radial_angular_prices import (
    DIRECTION_835, FIRST, enclose, moments, positive_pivots, verify_quantile_caps,
)


CUTS = tuple(sorted({
    *(Fraction(k, 100) for k in range(2, 20, 2)),
    *(Fraction(k, 100) for k in range(20, 102, 4)),
    *(Fraction(k, 10) for k in range(10, 52, 2)),
    *(Fraction(k, 2) for k in range(10, 25)),
    *(Fraction(k) for k in range(12, 33, 2)),
    Fraction(36), Fraction(40),
}))
FINE_CUTS = tuple(sorted({
    Fraction(1, 500), Fraction(1, 250),
    *(Fraction(k, 200) for k in range(1, 221)),
    *(Fraction(k, 50) for k in range(56, 201)),
    *(Fraction(k, 20) for k in range(81, 241)),
    *(Fraction(k, 4) for k in range(49, 121)),
    Fraction(35), Fraction(40),
}))
ORIGIN = Fraction(13, 50)
DIAGONAL_TERMS = 200
WITNESSES = Path(__file__).with_name("three_cell_sharp_angular_diagonal.json")


def width_coefficients():
    """Polar width coefficients at (0, 1/2, 1/2), before division by pi squared."""
    coefficients = []
    for n in range(1, DIAGONAL_TERMS + 1):
        coefficients.append(sum(
            Fraction(comb(n, (n - m) // 2), 2**(n - 1) * m**2)
            * (Fraction(27, 2) * (m % 3 != 0) - 12 * (m % 2 == 1))
            for m in range(1 + (n % 2 == 0), n + 1, 2)
        ))
    assert min(coefficients) > 0
    return tuple(map(enclose, coefficients))


def row_endpoint(x, coefficients):
    decay = (-x).exp()
    weights = [decay * (arb.pi() * x).sqrt(), decay * 2 * x]
    for n in range(1, len(coefficients) - 1):
        weights.append(weights[n - 1] * 2 * x / (n + 1))
    return (sum(a * b for a, b in zip(weights, coefficients)) / arb.pi()**2).lower()


def sharp_rows(lower, fine=False):
    """Lower step weight in t at the lower end of a correlation slab."""
    scale = lower**2 / (1 - lower**2)
    cuts = FINE_CUTS if fine else CUTS
    origin = Fraction(267, 1000) if fine else ORIGIN
    prefactor = 3 / (2 * arb.pi()**(arb(3) / 2))
    assert prefactor * (-enclose(cuts[0])).exp() > enclose(origin)
    rows = [(Fraction(0), cuts[0] / scale, enclose(origin) * enclose(scale).sqrt(), True)]
    coefficients = width_coefficients()
    for left, right in zip(cuts, (*cuts[1:], None)):
        value = row_endpoint(enclose(left), coefficients)
        assert value > 0
        rows.append((left / scale, None if right is None else right / scale, value, False))
    return rows


def sharp_gram(rows, upper, degree):
    # powers[k] is the integral of t^(k/2) in the reciprocal-weight measure.
    powers = [arb(0) for _ in range(4 * degree + 1)]
    tail_ratio = arb(0)
    for left, right, coefficient, near_origin in rows:
        a = enclose(left).sqrt()
        b = enclose(right).sqrt() if right is not None else None
        values = moments(arb(1), a, b, 4 * degree + 1)
        shift = int(not near_origin)
        for k in range(len(powers)):
            powers[k] += values[k + shift] / coefficient
        numerator = b if not near_origin and right is not None and right < 1 else arb(1)
        tail_ratio = max(tail_ratio, (numerator / coefficient).upper())

    rate = enclose(upper)
    basis = arb_mat([
        [rate**j * arb((-1)**k * comb(j, k)) / factorial(k) if k <= j else arb(0)
         for k in range(degree + 1)]
        for j in range(1, degree + 1)
    ])
    monomial_gram = arb_mat([
        [powers[2 * (j + k)] for k in range(degree + 1)] for j in range(degree + 1)
    ])
    integrated_probes = basis * arb_mat([[powers[2 * k]] for k in range(degree + 1)])
    gram = basis * monomial_gram * basis.transpose()
    gram -= integrated_probes * integrated_probes.transpose() / powers[0]
    tail = tail_ratio * rate**(2 * degree + 2) * (1 + 1 / (1 - rate**2))
    return gram, tail


def verify_case(entry):
    lower, upper, finite, total, probe_rate = (
        Fraction(entry[key]) for key in ("lower", "upper", "finite", "total", "probe_rate")
    )
    degree = entry["degree"]
    assert 0 < lower < upper < 1 and lower <= probe_rate <= upper
    gram, tail = sharp_gram(sharp_rows(lower), upper, degree)
    matrix = arb_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    for tau_value, direction in entry["probes"]:
        tau = Fraction(tau_value)
        assert 0 < tau < 1 and len(direction) <= degree
        assert all(type(coefficient) is int for coefficient in direction)
        padded = direction + [0] * (degree - len(direction))
        vector = arb_mat([
            [enclose(Fraction(q, 2**24) * (probe_rate / upper)**j)]
            for j, q in enumerate(padded, 1)
        ])
        matrix -= enclose(tau) * vector * vector.transpose()
    first_pivot = positive_pivots(matrix)
    second_pivot = positive_pivots(enclose(finite) * matrix.inv() - gram)
    assert enclose(finite) + tail < enclose(total) < 1
    print(
        f"[{lower}, {upper}] rank {len(entry['probes'])}, c < {total}, "
        f"tail {tail.upper()}, pivots {first_pivot}, {second_pivot}",
        flush=True,
    )


def verify_point_rank_one(entry):
    """Check a sharp diagonal compression at a single rate."""
    rate, tau, finite, total = (
        Fraction(entry[key]) for key in ("rate", "tau", "finite", "total")
    )
    degree = entry["degree"]
    assert 0 < tau < 1 and len(entry["direction"]) == degree
    gram, tail = sharp_gram(sharp_rows(rate, fine=True), rate, degree)
    vector = arb_mat([[enclose(Fraction(q, 2**24))] for q in entry["direction"]])
    matrix = arb_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    matrix -= enclose(tau)*vector*vector.transpose()
    positive_pivots(matrix)
    pivot = positive_pivots(enclose(finite)*matrix.inv() - gram)
    assert enclose(finite) + tail < enclose(total) < 1
    print(f"Sharp point row at {rate}: c < {total}, pivot {pivot}", flush=True)
    verify_quantile_caps(entry["direction"], rate, *map(Fraction, entry["thresholds"] + entry["caps"]))


def verify_annular_example(entry):
    """Check one frozen annular compression against the sharp row."""
    rate = Fraction(entry["rate"])
    degree = entry["degree"]
    assert rate == Fraction(167, 200) and degree == len(DIRECTION_835) == 24
    breaks = tuple(map(Fraction, entry["radial_breaks"]))
    reciprocals = tuple(map(Fraction, entry["reciprocal_coefficients"]))
    assert breaks[0] == 0 and len(breaks) == len(reciprocals) == 13
    assert all(a < b for a, b in zip(breaks, breaks[1:]))
    assert min(reciprocals) > 0
    base = sharp_rows(rate)
    weighted = []
    for left, right, coefficient, near_origin in base:
        for start, stop, reciprocal in zip(breaks, (*breaks[1:], None), reciprocals):
            lo = max(left, start)
            upper_limits = [end for end in (right, stop) if end is not None]
            hi = min(upper_limits) if upper_limits else None
            if hi is None or lo < hi:
                weighted.append((lo, hi, coefficient / enclose(reciprocal), near_origin))
    gram, _ = sharp_gram(weighted, rate, degree)
    vector = arb_mat([[enclose(Fraction(q, 2**24))] for q in DIRECTION_835])
    precision = arb_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    precision -= enclose(Fraction(entry["tau"])) * vector * vector.transpose()
    positive_pivots(precision)
    pivot = positive_pivots(precision.inv() - gram)
    _, tail = sharp_gram(base, rate, degree)
    assert all(1 / enclose(value) + tail < 1 for value in reciprocals)
    print(f"Annular row at {rate}: minimum pivot {pivot}, tail {tail.upper()}", flush=True)


def main():
    ctx.prec = 384
    inputs = json.loads(WITNESSES.read_text())
    annular = inputs["annular"]
    point_rank_one = inputs["point_rank_one"]
    inputs = inputs["uniform"]
    slabs = (
        (".80", ".82"), (".82", ".835"), (".835", ".85"), (".85", ".87"),
        (".87", ".89"), (".89", ".91"), (".91", ".925"), (".925", ".94"),
        (".94", ".95"),
    )
    assert len(inputs) == len(slabs) + 1
    for entry, (lower, upper) in zip(inputs, slabs):
        assert Fraction(entry["lower"]) == Fraction(lower)
        assert Fraction(entry["upper"]) == Fraction(upper)
        assert len(entry["probes"]) == (1 if Fraction(upper) <= Fraction(".91") else 2)
        verify_case(entry)
    fixed = inputs[-1]
    assert tuple(Fraction(fixed[key]) for key in ("lower", "upper", "probe_rate")) == (
        Fraction(".8"), Fraction(".82"), Fraction(".8")
    )
    assert fixed["probes"] == [[".8", list(FIRST)]]
    verify_case(fixed)
    verify_annular_example(annular)
    assert [Fraction(row["rate"]) for row in point_rank_one] == [Fraction(7, 8), Fraction(9, 10)]
    for row in point_rank_one:
        verify_point_rank_one(row)


if __name__ == "__main__":
    main()
