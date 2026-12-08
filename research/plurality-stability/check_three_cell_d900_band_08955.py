"""Strict D900 comparison on [.892,.8955]: retuned inner prices joined by the single-probe relative
chord, and the ordered moment tree with retuned exterior price banks at .8955."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, ctx

import check_three_cell_d900_exterior_0890 as anc
import check_three_cell_d900_exterior_0892 as ext
import check_three_cell_d900_full_0888 as old_full
import check_three_cell_d900_partial_inner_0892 as left_inner
import check_three_cell_d900_two_probe_relative_chord_0920 as TP
import check_three_cell_radial_angular_price_inner as inner
from check_three_cell_d900_inner_0888 import probe, sharp_rows, probe_vector, verify_annular_gram
from check_three_cell_d900_inner_0890 import verify_scalar
from check_three_cell_d900_relative_noise_chord import noise
from check_three_cell_radial_angular_d875_seventh_outer import label
from check_three_cell_radial_angular_price_band import energy, subdivide
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_angular_probe_transition import verify_quantile_caps
from check_three_cell_scaled_hermite_chord import verify_curvature, verify_quadratic_cap

LEFT = Q(".892")
RATE = Q(".8955")
RADIUS = Q(".0259")
PROBE = Q(".9")
WEST, NORTH = Q(".138"), Q(".125")
INNER = Path(__file__).with_name("three_cell_d900_band_08955_inner.json")
EXTERIOR = Path(__file__).with_name("three_cell_d900_band_08955_exterior.json.xz")


def relative_debit():
    """Single-probe relative noise-chord debit on [.892,.8955], in units of |beta|^2 (TP4)."""
    assert (TP.EDGES[0], TP.EDGES[1]) == (LEFT, RATE)
    kappa = TP.WITNESSES[0][3]
    tau, c, _ = TP.SINGLE[0]
    return kappa * tau / (1 - c)


def evaluate_inner(record):
    """Directed inner comparison of one cell at .8955; returns its certified relative reserve."""
    lower, upper, sector, value = inner_value(record)
    reserve = Q(record["reserve"])
    assert reserve > 0 and value < -enclose(reserve), (lower, upper, record.get("sector"), value)
    return lower, upper, sector or (Q(0), Q(1)), reserve


def inner_value(record):
    """Upper bound of the relative inner comparison of one cell at .8955."""
    ctx.prec = 384
    direction = probe()
    witness = record["witness"]
    lower, upper = map(Q, record["bounds"])
    assert Q(record["rate"]) == RATE
    sector = tuple(map(Q, record["sector"])) if record.get("sector") else None
    contrast = record.get("grouped_contrasts", False)
    arcs = record.get("moment_arcs", 0)
    grouped = record.get("grouped_diagonal", contrast or arcs > 0 or sector is not None)
    inner.configure_comparison(group_diagonal=grouped, common_contrasts=contrast, moment_arcs=arcs)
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
    inner.load_case(floor, RATE, witness, probe=(direction, PROBE), radial_row=row, signed_remainder=True)
    if "radial_steps_numerator" in witness:
        assert lower > 0
        inner.configure_radial_residual(witness, RATE, direction, PROBE, tail, row,
                                        physical=record.get("physical_row", False))
    value = inner.run_test(enclose(RATE), enclose(RATE), enclose(upper), record["density"], cap)
    return lower, upper, sector, value


def cells(records):
    return [(Q(r["bounds"][0]), Q(r["bounds"][1]),
             tuple(map(Q, r["sector"])) if r.get("sector") else (Q(0), Q(1)), Q(r["reserve"]))
            for r in records]


def verify_inner_join(right):
    """(sqrt(u(.892) A) + sqrt(u(.8955) B))^2 exceeds the debit on every norm-angle piece."""
    left_data = json.loads(left_inner.DATA.read_text())
    assert Q(left_data["rate"]) == LEFT and Q(left_data["radius"]) == RADIUS
    left = cells([left_data["ball"], *left_data["point"]])
    debit = enclose(relative_debit())
    u_left, u_right = noise(LEFT), noise(RATE)
    cuts = {Q(0), RADIUS}
    for lo, hi, *_ in [*left, *right]:
        cuts.update(p for p in (lo, hi) if 0 < p < RADIUS)
    cuts = sorted(cuts)
    minimum, pieces = arb(1), 0
    for lower, upper in zip(cuts[:-1], cuts[1:], strict=True):
        L = [(s, v) for lo, hi, s, v in left if lo <= lower < upper <= hi]
        R = [(s, v) for lo, hi, s, v in right if lo <= lower < upper <= hi]
        angles = sorted({Q(0), Q(1)} | {p for s, _ in L + R for p in s})
        for la, ha in zip(angles[:-1], angles[1:], strict=True):
            a = max(v for (s0, s1), v in L if s0 <= la < ha <= s1)
            b = max(v for (s0, s1), v in R if s0 <= la < ha <= s1)
            slack = ((u_left * enclose(a)).sqrt() + (u_right * enclose(b)).sqrt())**2 - debit
            assert slack.lower() > 0, (lower, upper, la, ha, slack)
            minimum = min(minimum, slack.lower())
            pieces += 1
    print("relative noise chord joins", LEFT, RATE, "through norm", RADIUS, "pieces", pieces,
          "debit", float(relative_debit()), "minimum surplus", minimum, flush=True)


def cost(job):
    return anc.evaluate(job)


def geometry(T):
    rad2 = RADIUS**2
    outside = [(w, energy(w)) for w in T if energy(w) >= rad2]
    if len(outside) == len(T):
        return outside
    for a, b in zip(T, T[1:] + T[:1], strict=True):
        for x0, y0, x1, y1 in old_full.circle_roots(a, b):
            outside.extend(((x, y), rad2) for x in (x0, x1) for y in (y0, y1))
    return outside


def upper(price, pts):
    c, t, eta = price
    assert t > 0
    return max(c + t * e + sum(x * y for x, y in zip(eta, label(w), strict=True)) for w, e in pts)


def verify_exterior(data, workers):
    old = anc.load(ext.INPUT)
    assert (Q(data["left"]), Q(data["rate"]), Q(data["inner_radius"])) == (LEFT, RATE, RADIUS)
    assert Q(old["later"]) == LEFT and Q(old["inner_radius"]) == RADIUS
    assert (Q(data["west"]), Q(data["north"])) == (WEST, NORTH)
    jobs = [(LEFT, r) for r in old["raw"]] + [(RATE, r) for r in data["records"]]
    with ProcessPoolExecutor(workers) as pool:
        values = list(pool.map(cost, jobs))
    n = len(old["raw"])
    ctx.prec = 220
    left_bank = old_full.make_price_bank(LEFT, old["raw"], values[:n], old["recipes"])
    right_bank = old_full.make_price_bank(RATE, data["records"], values[n:], data["recipes"])
    old_full.R2 = RADIUS**2
    verify_quadratic_cap()
    verify_quantile_caps(anc.DIRECTION, anc.REF, *map(Q, [*old_full.E["thresholds"], *old_full.E["caps"]]))
    absolute = (verify_curvature(LEFT, RATE, Q(2)) * enclose((RATE * RATE - LEFT * LEFT)**2 / 2)).upper()
    relative = enclose(relative_debit())
    u_left, u_right = noise(LEFT), noise(RATE)
    local = set(old["inner"])
    outer = {path for path, *_ in old["outer"]}
    leaves = local | outer
    assert local.isdisjoint(outer) and len(outer) == len(old["outer"])
    ancestors = {p[:j] for p in leaves for j in range(1, len(p))}
    assert not ancestors & leaves
    cover = {path: (i, j) for path, i, j in data["cover"]}
    assert len(cover) == len(data["cover"])
    seen, counts = set(), {"inner": 0, "cited": 0, "absolute": 0, "relative": 0, "inside": 0}
    margin = [arb(1)]

    def piece(path, T):
        pts = geometry(T)
        if not pts:
            assert max(map(energy, T)) <= RADIUS**2
            counts["inside"] += 1
            return
        i, j = cover[path]
        U = upper(right_bank[j], pts)
        assert U < 0, (path, U)
        A = max(Q(0), -upper(left_bank[i], pts))
        B = -U
        emax = max(e for _, e in pts)
        s_abs = ((enclose(A / LEFT)).sqrt() + (enclose(B / RATE)).sqrt())**2 - absolute
        s_rel = ((u_left * enclose(A)).sqrt() + (u_right * enclose(B)).sqrt())**2 - relative * enclose(emax)
        if s_abs.lower() > 0:
            counts["absolute"] += 1
            margin[0] = min(margin[0], s_abs.lower())
        else:
            assert s_rel.lower() > 0, (path, A, B, emax)
            counts["relative"] += 1

    def split(path, T):
        if path in cover:
            seen.add(path)
            piece(path, T)
            return
        assert any(p.startswith(path) and p != path for p in cover), path
        for k, V in enumerate(subdivide(T)):
            split(path + str(k), V)

    def visit(path, T):
        if path in ancestors:
            for k, V in enumerate(subdivide(T)):
                visit(path + str(k), V)
            return
        assert path in leaves
        if path in local:
            assert max(map(energy, T)) <= RADIUS**2
            counts["inner"] += 1
            return
        if all(w[0] >= WEST for w in T) or all(w[1] >= NORTH for w in T):
            # Every first head with x_1 >= .138 or y_1 >= .125 is strictly suboptimal on [.892,.920].
            counts["cited"] += 1
            return
        split(path, T)

    U0, V0 = anc.CAPS
    z = (Q(0), Q(0))
    visit("0", (z, (U0, U0 / 2), (U0, V0)))
    visit("1", (z, (U0, V0), (V0 / 2, V0)))
    assert seen == set(cover), "unused cover pieces"
    print("strict D900 exterior", LEFT, RATE, "norm cutoff", RADIUS, "absolute debit", float(absolute),
          "relative debit", float(relative_debit()), "pieces", counts,
          "least absolute slack", margin[0], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--skip-inner", action="store_true")
    parser.add_argument("--skip-exterior", action="store_true")
    args = parser.parse_args()
    if not args.skip_inner:
        data = json.loads(INNER.read_text())
        assert Q(data["rate"]) == RATE and Q(data["radius"]) == RADIUS
        with ProcessPoolExecutor(args.workers) as pool:
            right = list(pool.map(evaluate_inner, [data["ball"], *data["point"]]))
        verify_inner_join(right)
    if not args.skip_exterior:
        verify_exterior(anc.load(EXTERIOR), args.workers)


if __name__ == "__main__":
    main()
