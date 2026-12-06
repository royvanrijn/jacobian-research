"""Verify tighter angular probe prices in the existing finite-row normalization."""
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb_mat, ctx
from check_three_cell_angular_radial_rank_one import cap_gram
from check_three_cell_radial_angular_prices import enclose, positive_pivots


ROWS = {
    (Q(".920"), 1): ((".708", ".12809", ".804"), (".705", ".13109", ".823")),
    (Q(".920"), 2): ((".696", ".13091", ".799"), (".693", ".13391", ".817")),
    (Q(".950"), 1): ((".812", ".08563", ".834"), (".809", ".08863", ".863")),
    (Q(".950"), 2): ((".805", ".08775", ".834"), (".802", ".09075", ".862")),
}


def verify_rank_cap(entry):
    rate, m, degree = Q(entry["rate"]), entry["harmonic"], entry["degree"]
    assert degree >= 64
    key = rate, m
    old_finite, old_increment, old_continuum = (
        Q(entry[name]) for name in ("finite", "increment", "continuum")
    )
    old_beta = old_increment / old_finite
    direction = tuple(Q(a, 2**24) for a in entry["direction"])
    norm = sum(a*a for a in direction)
    v = arb_mat([[enclose(a)] for a in direction])
    I = arb_mat([[int(i == j) for j in range(degree+1)] for i in range(degree+1)])
    G, tail = cap_gram(rate, m, degree)
    for drop, values in zip((Q(0), Q(".003")), ROWS[key], strict=True):
        finite, delta, ratio = map(Q, values)
        assert finite == old_finite - drop
        pivot = positive_pivots(enclose(finite)*I + enclose(delta)*v*v.transpose() - G)
        assert enclose(finite) + tail < enclose(old_continuum - drop)
        assert delta/(finite + delta*norm) < ratio*old_beta
        print(rate, "harmonic", m, "extra variance", drop,
              "rank ratio bound", ratio, "minimum pivot", float(pivot), flush=True)


def main():
    ctx.prec = 900
    data = json.loads(Path(__file__).with_name("three_cell_angular_radial_rank_one.json").read_text())
    assert [(Q(e["rate"]), e["harmonic"]) for e in data] == list(ROWS)
    for entry in data:
        verify_rank_cap(entry)


if __name__ == "__main__":
    main()
