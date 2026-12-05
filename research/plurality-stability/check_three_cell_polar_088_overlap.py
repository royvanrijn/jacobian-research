"""Verify the overlap of the 0.88 endpoint reserves and the fixed-pair basin."""
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows, WITNESSES
from check_three_cell_radial_angular_probe_transition import probe_vector
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_phase_rate_transport import simplex, slope
from check_three_cell_radial_angular_d875_fourth import verify_radial
import check_three_cell_radial_angular_price_inner as inner

HERE = Path(__file__).resolve().parent
LEFT = Q(".88")
RIGHT = Q(".880000035")
ANCHOR_RESERVE = Q(1, 40_000_000)


def verify_basin_projection():
    ctx.prec = 640
    fixed = json.loads((HERE/"three_cell_radial_angular_d950_wide.json").read_text())["wide"]
    degree = fixed["degree"]
    gram, _ = sharp_gram(sharp_rows(LEFT, fine=True), LEFT, degree)
    probes = [probe_vector(v, degree, LEFT, Q(".95")) for v in fixed["probes"]]
    vectors = arb_mat([[v[j, 0] for v in probes] for j in range(degree)])
    moments = vectors.transpose()*gram*vectors
    trace = moments[0, 0]+moments[1, 1]
    assert trace < 6
    print("Fixed-pair reciprocal Gram trace", float(trace.upper()), flush=True)


def verify_endpoint_reserves():
    ctx.prec = 384
    point, = [rec for rec in json.loads(WITNESSES.read_text())["point_rank_one"]
              if Q(rec["rate"]) == Q(".875")]
    direction = tuple(point["direction"])
    records = json.loads((HERE/"three_cell_d875_seventh_angular_inner.json").read_text())
    inner.configure_width_grid(420, Q(7, 200), diagonal_degrees=56)
    slab_left = Q(".8775")
    row = sharp_rows(slab_left, fine=True)
    verify_radial(sharp_rows(LEFT, fine=True), LEFT, direction,
                  Q(".6627"), Q(".868105"), Q(".86816"))
    verify_radial(row, LEFT, direction, Q(".68"), Q(".87094"), Q(".871"))
    inner.load_case(slab_left, LEFT, dict(records["second_band"], c=".871", tau=".68"),
                    probe=(direction, Q(".875")), radial_row=row, signed_remainder=True)
    value = inner.run_test(enclose(Q(".8795")), enclose(LEFT), enclose(Q(".008")), 620)
    assert value < -enclose(Q(".032"))
    print("Seventh-slab small-moment relative reserve", float((-value).lower()), flush=True)

    # Beyond the fixed-pair basin, E > (1/200)^2/6. Combine the two
    # small D875-moment bounds by eliminating its squared amplitude.
    energy, moment, phase = Q(".13184"), Q(".6627"), Q(".032")
    assert Q(1, 200)**2/6 * energy*phase/(moment+phase) > ANCHOR_RESERVE

    # These are downward-rounded relative reserves and left radii
    # for the already checked adjoining D875 annuli at 0.88.
    annuli = ((".008", ".0515"), (".0103", ".0464"), (".0117", ".0442"),
              (".0138", ".0316"), (".0158", ".00019"), (".017", ".00203"),
              (".018", ".00322"), (".019", ".00073"))
    assert all(Q(radius)**2*Q(reserve) > ANCHOR_RESERVE for radius, reserve in annuli)
    assert Q(".0000006") > ANCHOR_RESERVE


def verify_interpolation():
    mass = arb(2)/3
    lo = enclose(LEFT)
    check_until = enclose(Q(".881"))
    centered_anchor = simplex(lo)-arb(1)/3-enclose(ANCHOR_RESERVE)
    alpha = (centered_anchor/mass).log()/lo.log()
    assert 1 < alpha and 0 < centered_anchor < mass
    assert mass*alpha*check_until**(alpha-1)-slope(lo) < enclose(Q(".7"))
    assert Q(".7")*(RIGHT-LEFT) < ANCHOR_RESERVE
    print("Continuous strict comparison through", RIGHT, flush=True)


if __name__ == "__main__":
    verify_basin_projection()
    verify_endpoint_reserves()
    verify_interpolation()
