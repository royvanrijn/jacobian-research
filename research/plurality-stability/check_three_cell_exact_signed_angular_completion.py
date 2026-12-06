
"""Certify the full negative complementary angular form at .920 and .950."""

import json
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_signed_angular_gamma_split import amplitude, finite_gram
from three_cell_radial_angular_rank_probe import make_rank_probe


SOURCE = Path(__file__).resolve().parent


def squared(vector):
    return (vector.transpose()*vector)[0, 0].nonnegative_part()


def verify(record):
    rate = Q(record["rate"])
    harmonic, order = record["harmonic"], record["order"]
    assert rate in (Q(".920"), Q(".950")) and harmonic in (1, 2) and order == 186
    raw, constant, error, tail = finite_gram(rate, harmonic, order)
    n = raw.nrows()
    identity = arb_mat([[int(i == j) for j in range(n)] for i in range(n)])
    middle = raw-constant
    lower = (1-error)*raw-constant
    upper = (1+error)*raw+tail*identity-constant
    data = record["direction"][0]
    assert len(data) == n
    vector = arb_mat([[enclose(Q(x, record["direction_den"]))] for x in data])
    b0 = middle*vector
    w = upper*vector
    sq_lo = (vector.transpose()*lower*vector)[0, 0]
    sq_up = (vector.transpose()*w)[0, 0]
    assert 0 < sq_lo <= sq_up
    gram_upper = upper-w*w.transpose()/sq_up

    mass = sum(amplitude(rate, harmonic, order)[0])
    sigma = 1-make_rank_probe(rate, order, harmonic, mass, (Q(1), Q(0))).alpha
    gap = Q(".004") if rate == Q(".920") else Q(".012")
    inverse_argument = enclose(sigma)*identity-gram_upper
    pivot = positive_pivots(inverse_argument-enclose(gap)*identity)

    # The uncentered row-normalized operator is a positive Markov contraction.
    # Thus ||raw|| <= 1/(1-error), giving the following sandwich error.
    assert 0 < error < 1 and tail >= 0
    norm_error = error/(1-error)+tail
    v_norm_sq = squared(vector)
    numerical_rayleigh = (vector.transpose()*b0)[0, 0]/v_norm_sq
    residual_norm = squared(b0-numerical_rayleigh*vector).sqrt()+norm_error*v_norm_sq.sqrt()
    eigen_upper = sq_up/v_norm_sq+residual_norm**2/sq_lo
    coupling_upper = enclose(sigma-gap)*residual_norm**2/sq_lo
    schur_upper = eigen_upper-enclose(sigma)+coupling_upper/enclose(gap)
    schur_lower = sq_lo/v_norm_sq-enclose(sigma)
    assert enclose(Q(".05")) < schur_lower < schur_upper < enclose(Q(".15"))
    print(rate, "harmonic", harmonic, "complement gap", gap, "pivot", float(pivot),
          "positive coefficient interval", float(schur_lower.lower()),
          float(schur_upper.upper()), flush=True)

    return sigma, (schur_upper/sq_lo).upper()


def main():
    ctx.prec = 600
    data = json.loads((SOURCE/"three_cell_signed_angular_gamma_split.json").read_text())
    assert len(data["records"]) == 4
    assert {(Q(r["rate"]), r["harmonic"]) for r in data["records"]} == {
        (r, m) for r in (Q(".920"), Q(".950")) for m in (1, 2)
    }
    for r in data["records"]:
        verify(r)


if __name__ == "__main__":
    main()
