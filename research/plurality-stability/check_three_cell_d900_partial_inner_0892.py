"""Replay fixed D900 point prices and their continuous inner chord."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import ctx
import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_d900_inner_0890 import INPUT as LEFT_INPUT, verify_scalar
from check_three_cell_d900_inner_0888 import probe, enclose, sharp_rows, probe_vector, verify_annular_gram
from check_three_cell_d900_relative_noise_chord import noise, verify_chord_constants

DATA=Path(__file__).with_name("three_cell_d900_inner_0892_partial.json")
RATE=Q(".892")
RADIUS=Q(".0259")
PROBE=Q(".9")


def evaluate(record):
    ctx.prec = 384
    direction = probe()
    witness = record["witness"]
    lower, upper = map(Q, record["bounds"])
    assert Q(record.get("rate", RATE)) == RATE
    sector = tuple(map(Q, record["sector"])) if record.get("sector") else None
    contrast = record.get("grouped_contrasts", False)
    arcs = record.get("moment_arcs", 0)
    grouped = record.get("grouped_diagonal", contrast or arcs > 0 or sector is not None)
    inner.configure_comparison(group_diagonal=grouped,
                               common_contrasts=contrast, moment_arcs=arcs)
    if sector is not None:
        inner.configure_moment_arc_bounds(*sector)
    inner.configure_width_grid(record["width"], Q(7, 200), diagonal_degrees=56)
    tau = Q(witness["tau"])
    tail = Q(record["tail"])
    if lower == 0:
        floor = Q(record["row_rate"])
        row = verify_scalar(direction, floor, RATE, Q(witness["c"]), tau, tail)
        cap = None
    else:
        floor = RATE
        row = sharp_rows(floor, fine=True)
        schedule = [(Q(u, 100)**2, Q(c)) for u, c in witness["schedule"]]
        verify_annular_gram(RATE, len(direction), probe_vector(direction, len(direction), RATE, PROBE),
                            tau, schedule, tail, True)
        cap = enclose(lower)
    inner.load_case(floor, RATE, witness, probe=(direction, PROBE), radial_row=row,
                    signed_remainder=True)
    if "radial_steps_numerator" in witness:
        assert lower > 0
        inner.configure_radial_residual(witness, RATE, direction, PROBE, tail, row,
                                        physical=record.get("physical_row", False))
    value = inner.run_test(enclose(RATE), enclose(RATE), enclose(upper), record["density"], cap)
    reserve = Q(record["reserve"])
    assert reserve > 0 and value < -enclose(reserve), (lower, upper, sector, value)
    return lower, upper, sector or (Q(0), Q(1)), reserve


def left_reserves(left):
    data = json.loads(LEFT_INPUT.read_text())
    prices = [
        (Q(0), Q(item["radius"]), Q(reserve))
        for item in data["ball"] for a, b, reserve in item["panels"]
        if Q(a) <= left <= Q(b)
    ]
    prices.extend(
        (Q(item["bounds"][0]), Q(item["bounds"][1]), Q(item["reserve"]))
        for item in data["point"]
    )
    return prices



def verify_inner_join(point):
    from flint import arb
    left = Q(".890")
    left_prices = left_reserves(left)
    debit = verify_chord_constants(RATE)
    u_left, u_rate = noise(left), noise(RATE)
    cuts = {Q(0), RADIUS}
    for lo, hi, *_ in [*left_prices, *point]:
        cuts.update(p for p in (lo, hi) if 0 < p < RADIUS)
    cuts = sorted(cuts)
    minimum = arb(1)
    for lower, upper in zip(cuts[:-1], cuts[1:], strict=True):
        a = u_left*enclose(max(v for lo, hi, v in left_prices if lo <= lower < upper <= hi))
        eligible = [(sector, reserve) for lo, hi, sector, reserve in point
                    if lo <= lower < upper <= hi]
        angles = sorted({Q(0), Q(1)} | {p for sector, _ in eligible for p in sector})
        for l_angle, h_angle in zip(angles[:-1], angles[1:], strict=True):
            right = max(reserve for (lo, hi), reserve in eligible if lo <= l_angle < h_angle <= hi)
            b = u_rate*enclose(right)
            slack = ((a.sqrt() + b.sqrt())**2 - debit).lower()
            assert slack > 0, (lower, upper, l_angle, h_angle, slack)
            minimum = min(minimum, slack)
    print("relative u chord joins", left, RATE, "through norm", RADIUS,
          "scaled surplus", minimum, flush=True)


if __name__=="__main__":
    data=json.loads(DATA.read_text())
    assert Q(data["rate"])==RATE and Q(data["radius"])==RADIUS
    with ProcessPoolExecutor(max_workers=4) as pool:
        points=list(pool.map(evaluate,[data["ball"],*data["point"]]))
    verify_inner_join(points)
