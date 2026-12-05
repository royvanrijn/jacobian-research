"""Verify broad-band radial compression and compression retaining D900."""

from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_d900_inner_0888 import probe, probe_vector

from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows

INPUT = Path(__file__).with_name("three_cell_wide_radial_rank.json")
BANDS = ((".892", ".92", 2), (".892", ".95", 3), (".95", ".98", 7))


def verify(case, expected):
    low, high, rank = expected
    assert (Q(case["lo"]), Q(case["hi"]), len(case["probes"])) == (Q(low), Q(high), rank)
    ctx.prec = case["bits"]
    degree = case["degree"]
    gram, tail = sharp_gram(sharp_rows(Q(low), fine=True), Q(high), degree)
    finite, total = Q(case["finite"]), Q(case["total"])
    assert total == Q(".9") and enclose(finite) + tail < enclose(total)
    precision = arb_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    for value, direction in case["probes"]:
        tau = Q(value)
        assert 0 < tau < 1 and len(direction) == degree
        assert all(type(x) is int for x in direction)
        vector = arb_mat([[arb(x)/(2**24)] for x in direction])
        precision -= enclose(tau)*vector*vector.transpose()
    pivots = (positive_pivots(precision), positive_pivots(enclose(finite)*precision.inv() - gram))
    print("band", low, high, "rank", rank, "c <", total,
          "tail", tail.upper(), "pivots", *pivots, flush=True)


def verify_retained_d900():
    ctx.prec = 620
    degree = 48
    upper = Q(".92")
    vector = probe_vector(probe(), degree, upper, Q(".90"))
    identity = arb_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    # Work in the moment Gram metric, which also allows tau > 1.
    cases = (
        (".910", ".995", "2.3907362"),
        (".915", ".985", "1.7289189"),
        (".918", ".990", "1.052323"),
        (".920", ".980", "1.145707"),
    )
    for low, total, tau in cases:
        gram, tail = sharp_gram(sharp_rows(Q(low), fine=True), upper, degree)
        finite = enclose(Q(total)) - tail.upper()
        assert finite > 0
        pivot = positive_pivots(
            finite * gram.inv() - identity + enclose(Q(tau)) * vector * vector.transpose()
        )
        print("retained D900", low, str(upper), "c", total, "tau", tau,
              "tail", tail.upper(), "pivot", pivot, flush=True)


if __name__ == "__main__":
    for case, expected in zip(json.loads(INPUT.read_text()), BANDS, strict=True):
        verify(case, expected)
    verify_retained_d900()
