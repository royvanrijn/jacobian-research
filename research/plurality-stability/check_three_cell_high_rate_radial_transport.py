"""Replay transported radial compression and first probe overlaps through 9/10."""

import json
from fractions import Fraction
from pathlib import Path

from flint import arb_mat, ctx

import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_radial_angular_prices import (
    DIRECTION_850, enclose, laguerre_gram, positive_pivots, verify,
)
from check_three_cell_radial_angular_probe_transition import (
    overlap, probe_vector, verify_chord,
)
from check_three_cell_sharp_angular_diagonal import WITNESSES, sharp_gram, sharp_rows


DEGREE = 48
# Lower and upper rates, rank-one coefficient, finite coefficient, radial tail cap.
ROWS = (
    (".850", ".855", ".6187", ".8311", ".0000033"),
    (".855", ".860", ".6130", ".8388", ".0000057"),
    (".860", ".865", ".6156", ".8444", ".0000100"),
    (".865", ".870", ".6173", ".8503", ".0000176"),
    (".870", ".875", ".6272", ".8590", ".0000309"),
    (".875", ".880", ".6364", ".8916", ".0000543"),
    (".880", ".885", ".6352", ".8975", ".0000953"),
    (".885", ".890", ".6322", ".9036", ".0001669"),
    (".890", ".895", ".6269", ".9099", ".0002917"),
    (".895", ".900", ".6341", ".9189", ".0005091"),
)
TRANSITIONS = {
    Fraction(".850"): (Fraction(".875"), DIRECTION_850, Fraction(".816")),
    Fraction(".875"): (Fraction(".900"), None, Fraction(".594")),
}


def verify_rows():
    ctx.prec = 384
    records = json.loads(WITNESSES.read_text())["point_rank_one"]
    directions = {Fraction(record["rate"]): record["direction"] for record in records}
    identity = arb_mat([[int(i == j) for j in range(DEGREE)] for i in range(DEGREE)])
    previous = Fraction(".850")
    for row in ROWS:
        lo, hi, tau, finite, tail_cap = map(Fraction, row)
        assert lo == previous and hi - lo == Fraction(1, 200)
        previous = hi
        reference = Fraction(".875") if hi <= Fraction(".875") else Fraction(".900")
        assert len(directions[reference]) == DEGREE
        right = probe_vector(directions[reference], DEGREE, hi, reference)
        gram, tail = sharp_gram(sharp_rows(lo, fine=True), hi, DEGREE)
        coefficient = finite + tail_cap
        assert tail < enclose(tail_cap) and coefficient < 1
        matrix = identity - enclose(tau) * right * right.transpose()
        first = positive_pivots(matrix)
        second = positive_pivots(enclose(finite) * matrix.inv() - gram)
        print(
            f"[{lo}, {hi}] probe {reference}, tau={tau}, k={finite}, "
            f"tail<{tail_cap}, c={coefficient}, pivots {float(first):.6g}, {float(second):.6g}",
            flush=True,
        )
        if lo in TRANSITIONS:
            target_reference, left_direction, lower_bound = TRANSITIONS[lo]
            assert target_reference == reference
            if left_direction is None:
                left_direction = directions[lo]
            left = probe_vector(left_direction, DEGREE, hi, lo)
            ratio = overlap(gram, left, right, coefficient, tau, lower_bound)
            print(f"probe overlap {lo} to {reference} exceeds {lower_bound} ({float(ratio):.8f})")
            if lo == Fraction(".850"):
                # The lower projection bound for the negated left probe
                # is the negative of the upper bound for the original probe.
                ceiling = -overlap(gram, -left, right, coefficient, tau, Fraction("-1.03"))
                print(f"probe overlap upper bound on [{lo}, {hi}]: {float(ceiling):.8f}")
    assert previous == Fraction(".900")




def verify_extended_d875():
    ctx.prec = 384
    source = Fraction(7, 8)
    data = json.loads(WITNESSES.read_text())
    direction, = [rec["direction"] for rec in data["point_rank_one"]
                  if Fraction(rec["rate"]) == source]
    previous = source
    for row in data["d875_extended_slabs"]:
        lo, hi, tau, finite, tail_cap, c = (Fraction(row[k]) for k in
                                            ("lo", "hi", "tau", "finite", "tail", "c"))
        assert lo == previous and hi-lo == Fraction(1, 200) and finite+tail_cap == c < 1
        previous = hi
        gram, tail = sharp_gram(sharp_rows(lo, fine=True), hi, DEGREE)
        assert tail < enclose(tail_cap)
        vector = probe_vector(direction, DEGREE, hi, source)
        precision = arb_mat([[int(i == j) for j in range(DEGREE)] for i in range(DEGREE)])
        precision -= enclose(tau)*vector*vector.transpose()
        first = positive_pivots(precision)
        second = positive_pivots(enclose(finite)*precision.inv()-gram)
        print("D875 retained", lo, hi, "c", c, "pivots", float(first), float(second), flush=True)
    assert previous == Fraction(9, 10)


def verify_two_probes():
    ctx.prec = 384
    data = json.loads(WITNESSES.read_text())
    row = data["point_rank_two"]
    rate = Fraction(row["rate"])
    assert rate == Fraction(9, 10) and row["degree"] == DEGREE
    first, = [rec["direction"] for rec in data["point_rank_one"]
              if Fraction(rec["rate"]) == rate]
    second = row["second_direction"]
    assert len(first) == len(second) == DEGREE
    first_tau, second_tau = map(Fraction, row["tau"])
    finite, cap, coefficient = (Fraction(row[k]) for k in ("finite", "tail", "coefficient"))
    assert first_tau > 0 and second_tau > 0 and 0 < finite < coefficient < 1
    assert finite + cap == coefficient
    gram, tail = sharp_gram(sharp_rows(rate, fine=True), rate, DEGREE)
    assert tail < enclose(cap)
    precision = arb_mat([[int(i == j) for j in range(DEGREE)] for i in range(DEGREE)])
    for tau, direction in [(first_tau, first), (second_tau, second)]:
        vector = probe_vector(direction, DEGREE, rate, rate)
        precision -= enclose(tau) * vector * vector.transpose()
    p = positive_pivots(precision)
    q = positive_pivots(enclose(finite) * precision.inv() - gram)
    print("two-probe", rate, "radial coefficient", coefficient,
          "minimum pivots", float(p), float(q), flush=True)


def verify_conditional_bridge():
    """Check the inner comparison and the exact missing exterior reserve."""
    lo, hi = Fraction(".850"), Fraction(".855")
    previous_lower = Fraction(".835")
    tau, finite, c = map(Fraction, (".68", ".9055", ".906"))
    scale = Fraction(9, 16) * previous_lower**2 / (1 - previous_lower**2)
    ctx.prec = 384
    gram = laguerre_gram(32, lo, scale)
    verify(gram, [(tau, DIRECTION_850)], finite, c, lo, lo)

    ctx.prec = 140
    witness_path = Path(inner.__file__).with_name("three_cell_radial_angular_price_inner_high.json")
    records = json.loads(witness_path.read_text())
    witness, = [
        record for record in records
        if Fraction(record["lower_rate"]) == previous_lower
        and Fraction(record["upper_rate"]) == lo
    ]
    inner.load_case(previous_lower, lo, dict(witness, c=str(c), tau=str(tau)))
    radius, epsilon = Fraction(".008"), Fraction(".168")
    local = inner.run_test(enclose(lo), enclose(lo), enclose(radius), 250)
    assert local < -enclose(epsilon)

    ctx.prec = 384
    c, tau, finite = map(Fraction, (".929", ".74", ".9285"))
    gram = laguerre_gram(40, hi, scale)
    verify(gram, [(tau, DIRECTION_850)], finite, c, hi, lo)
    ctx.prec = 140
    inner.load_case(previous_lower, lo, dict(witness, c=str(c), tau=str(tau)))
    extended_radius = Fraction(".0095")
    for start in range(850, 855):
        a, b = (enclose(Fraction(i, 1000)) for i in (start, start + 1))
        bound = inner.run_test(a, b, enclose(extended_radius), 200)
        assert bound < -enclose(Fraction(".05"))
    new_radius = Fraction(".0092")
    assert Fraction("1.03") * new_radius < extended_radius
    old_moment_floor = TRANSITIONS[lo][2] * new_radius
    reserve = Fraction(".0000094")
    assert old_moment_floor < radius and epsilon * old_moment_floor**2 > reserve
    verify_chord(lo, hi, Fraction(3), reserve, reserve)
    print(
        f"first slab inner radius {new_radius} paid by transferred D850 prices; "
        f"the chord requires exterior reserve {reserve} at .855.",
        flush=True,
    )


if __name__ == "__main__":
    verify_rows()
    verify_extended_d875()
    verify_two_probes()
    verify_conditional_bridge()
