"""Strict D900 comparison on a subinterval [left,rate] of a later single-probe slab: retuned inner prices joined
by the (scaled) TP4 relative chord, and the ordered moment tree with retuned exterior price banks.

usage: check_three_cell_d900_band_slabs.py LEFT RATE [--workers W]
The left endpoint data are the right endpoint data of the previous band, already certified there."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import arb, ctx

import check_three_cell_d900_exterior_0890 as anc
import check_three_cell_d900_exterior_0892 as ext
import check_three_cell_d900_full_0888 as old_full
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

HERE = Path(__file__).parent
RADIUS = Q(".0259")
PROBE = Q(".9")
WEST, NORTH = Q(".138"), Q(".125")
# Root 249 upper, root 250 floor and the high-x root slices: every first head with .124<=x_1<=.138 and
# .0862<=y_1<=.140 is strictly suboptimal on [.892,.920]; with the cited regions above this covers x_1>=.124,
# y_1>=.0862. Receipts that declare this strip cite it.
STRIP = (Q(".124"), Q(".0862"))


def files(rate):
    tag = f"{int(rate * 10000):05d}"
    return HERE / f"three_cell_d900_band_{tag}_inner.json", HERE / f"three_cell_d900_band_{tag}_exterior.json.xz"


def u_rate(r):
    """Directed enclosure of the noise coordinate u(r) = sqrt(1-r^2)/r."""
    return (1 - enclose(r)**2).sqrt() / enclose(r)


def slab(left, rate):
    """TP4 debit (units of b^2) and endpoint data of a subinterval [left,rate] of one single-probe slab I_k.

    On I_k the TP4 budget and the curvature charges hold throughout, so the chord on any J inside I_k pays
    the charge times half the squared u-length of J. This is kappa_k scaled by (|u(J)|/|u(I_k)|)^2."""
    k = max(i for i in range(4) if TP.EDGES[i] <= left)
    lo, hi = TP.EDGES[k], TP.EDGES[k + 1]
    assert lo <= left < rate <= hi and k >= 1
    tau, c, _ = TP.SINGLE[k]
    full = TP.WITNESSES[k][3] * tau / (1 - c)
    if (left, rate) == (lo, hi):
        debit = enclose(full)
    else:
        scale = ((u_rate(left) - u_rate(rate)) / (u_rate(lo) - u_rate(hi)))**2
        debit = enclose(full) * scale
    return debit, files(left), files(rate)


def load_xz(path):
    with lzma.open(path, "rt") as f:
        return json.load(f)


def inner_value(record, rate):
    """Upper bound of the relative inner comparison of one cell at its rate."""
    ctx.prec = 384
    direction = probe()
    witness = record["witness"]
    lower, upper = map(Q, record["bounds"])
    assert Q(record["rate"]) == rate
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
    if lower == 0 and "schedule" not in witness:
        floor = Q(record["row_rate"])
        row = verify_scalar(direction, floor, rate, Q(witness["c"]), tau, tail)
        cap = None
    else:
        # A radial schedule. Without a lower norm cap (a ball) the comparison has no upper bound on the ratio
        # of radial and moment scales, and run_test then requires a positive curvature on every panel.
        floor = rate
        row = sharp_rows(floor, fine=True)
        schedule = [(Q(u, 100)**2, Q(c)) for u, c in witness["schedule"]]
        verify_annular_gram(rate, len(direction), probe_vector(direction, len(direction), rate, PROBE),
                            tau, schedule, tail, True)
        cap = enclose(lower) if lower > 0 else None
    inner.load_case(floor, rate, witness, probe=(direction, PROBE), radial_row=row, signed_remainder=True)
    if "radial_steps_numerator" in witness:
        assert lower > 0
        inner.configure_radial_residual(witness, rate, direction, PROBE, tail, row,
                                        physical=record.get("physical_row", False))
    value = inner.run_test(enclose(rate), enclose(rate), enclose(upper), record["density"], cap)
    return lower, upper, sector, value


def evaluate_inner(job):
    """Directed inner comparison of one cell; returns its certified relative reserve."""
    record, rate = job
    lower, upper, sector, value = inner_value(record, rate)
    reserve = Q(record["reserve"])
    assert reserve > 0 and value < -enclose(reserve), (lower, upper, record.get("sector"), value)
    return lower, upper, sector or (Q(0), Q(1)), reserve


def cells(records):
    return [(Q(r["bounds"][0]), Q(r["bounds"][1]),
             tuple(map(Q, r["sector"])) if r.get("sector") else (Q(0), Q(1)), Q(r["reserve"]))
            for r in records]


def verify_inner_join(left_rate, rate, debit, left_data, right):
    """(sqrt(u_- A) + sqrt(u_+ B))^2 exceeds the TP4 debit on every norm-angle piece."""
    assert Q(left_data["rate"]) == left_rate and Q(left_data["radius"]) == RADIUS
    left = cells([left_data["ball"], *left_data["point"]])
    u_left, u_right = noise(left_rate), noise(rate)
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
    print("relative noise chord joins", left_rate, rate, "through norm", RADIUS, "pieces", pieces,
          "debit", debit.upper(), "minimum surplus", minimum, flush=True)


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


def joint_boxes(rate, data, workers):
    """Two-probe right-endpoint boxes named by the exterior data (see check_three_cell_d900_band_joint)."""
    import check_three_cell_d900_band_joint as joint
    boxes = []
    for name in data.get("joint", []):
        records = joint.load(HERE / name)
        for record in records if isinstance(records, list) else [records]:
            box_rate, T0, least = joint.verify_box(record, workers)
            assert box_rate == rate and least > 0
            boxes.append((tuple(map(Q, record["box"])), least))
    return boxes


def verify_exterior(left_rate, rate, debit, old, data, workers):
    """Every outer leaf of the .892 tree: cited, or split into pieces with a negative right upper and a chord.

    A piece may instead take its right upper from a two-probe box containing it."""
    boxes = joint_boxes(rate, data, workers)
    tree = anc.load(ext.INPUT)
    assert (Q(old["rate"]), Q(data["left"]), Q(data["rate"])) == (left_rate, left_rate, rate)
    assert Q(data["inner_radius"]) == RADIUS == Q(tree["inner_radius"])
    assert (Q(data["west"]), Q(data["north"])) == (WEST, NORTH)
    strip = "strip" in data
    if strip:
        assert tuple(map(Q, data["strip"])) == STRIP
        assert Q(".892") <= left_rate < rate <= Q(".920")

    def cited(T):
        return (all(w[0] >= WEST for w in T) or all(w[1] >= NORTH for w in T)
                or (strip and all(w[0] >= STRIP[0] and w[1] >= STRIP[1] for w in T)))

    jobs =[(left_rate, r) for r in old["records"]] + [(rate, r) for r in data["records"]]
    with ProcessPoolExecutor(workers) as pool:
        values = list(pool.map(cost, jobs))
    n = len(old["records"])
    ctx.prec = 220
    left_bank = old_full.make_price_bank(left_rate, old["records"], values[:n], old["recipes"])
    right_bank = old_full.make_price_bank(rate, data["records"], values[n:], data["recipes"])
    old_full.R2 = RADIUS**2
    verify_quadratic_cap()
    verify_quantile_caps(anc.DIRECTION, anc.REF, *map(Q, [*old_full.E["thresholds"], *old_full.E["caps"]]))
    absolute = (verify_curvature(left_rate, rate, Q(2)) * enclose((rate * rate - left_rate * left_rate)**2 / 2)).upper()
    relative = debit
    u_left, u_right = noise(left_rate), noise(rate)
    local = set(tree["inner"])
    outer = {path for path, *_ in tree["outer"]}
    leaves = local | outer
    assert local.isdisjoint(outer) and len(outer) == len(tree["outer"])
    ancestors = {p[:j] for p in leaves for j in range(1, len(p))}
    assert not ancestors & leaves
    cover = {path: (i, j) for path, i, j in data["cover"]}
    assert len(cover) == len(data["cover"])
    jcover = {path: (i, b) for path, i, b in data.get("joint_cover", [])}
    assert len(jcover) == len(data.get("joint_cover", [])) and not jcover.keys() & cover.keys()
    seen, counts = set(), {"inner": 0, "cited": 0, "absolute": 0, "relative": 0, "inside": 0, "two-probe": 0}
    margin = [arb(1)]

    def piece(path, T):
        pts = geometry(T)
        if not pts:
            assert max(map(energy, T)) <= RADIUS**2
            counts["inside"] += 1
            return
        if path in jcover:
            # Right upper from a two-probe box: T lies in the box, and every tree piece has y >= x/2.
            i, b = jcover[path]
            (x0, x1, y0, y1), B = boxes[b]
            assert all(x0 <= x <= x1 and y0 <= y <= y1 and 2 * y >= x for x, y in T), path
            counts["two-probe"] += 1
        else:
            i, j = cover[path]
            U = upper(right_bank[j], pts)
            assert U < 0, (path, U)
            B = -U
        A = max(Q(0), -upper(left_bank[i], pts))
        emax = max(e for _, e in pts)
        s_abs = ((enclose(A / left_rate)).sqrt() + (enclose(B / rate)).sqrt())**2 - absolute
        s_rel = ((u_left * enclose(A)).sqrt() + (u_right * enclose(B)).sqrt())**2 - relative * enclose(emax)
        if s_abs.lower() > 0:
            counts["absolute"] += 1
            margin[0] = min(margin[0], s_abs.lower())
        else:
            assert s_rel.lower() > 0, (path, A, B, emax)
            counts["relative"] += 1

    def split(path, T):
        if path in cover or path in jcover:
            seen.add(path)
            piece(path, T)
            return
        if cited(T):
            # A piece of a split leaf inside a cited region needs no price either.
            counts["cited pieces"] = counts.get("cited pieces", 0) + 1
            return
        assert any(p.startswith(path) and p != path for p in (*cover, *jcover)), path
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
        if cited(T):
            # Every first head with x_1 >= .138 or y_1 >= .125 (or in the declared strip) is strictly suboptimal
            # on [.892,.920].
            counts["cited"] += 1
            return
        split(path, T)

    U0, V0 = anc.CAPS
    z = (Q(0), Q(0))
    visit("0", (z, (U0, U0 / 2), (U0, V0)))
    visit("1", (z, (U0, V0), (V0 / 2, V0)))
    assert seen == set(cover) | set(jcover), "unused cover pieces"
    print("strict D900 exterior", left_rate, rate, "norm cutoff", RADIUS, "absolute debit", float(absolute),
          "relative debit", debit.upper(), "pieces", counts, "least absolute slack", margin[0], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("left", type=Q)
    parser.add_argument("rate", type=Q)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--skip-inner", action="store_true")
    parser.add_argument("--skip-exterior", action="store_true")
    args = parser.parse_args()
    left_rate, rate = args.left, args.rate
    debit, (left_inner, left_ext), (right_inner, right_ext) = slab(left_rate, rate)
    if not args.skip_inner:
        data = json.loads(right_inner.read_text())
        assert Q(data["rate"]) == rate and Q(data["radius"]) == RADIUS
        with ProcessPoolExecutor(args.workers) as pool:
            right = list(pool.map(evaluate_inner, [(r, rate) for r in [data["ball"], *data["point"]]]))
        verify_inner_join(left_rate, rate, debit, json.loads(left_inner.read_text()), right)
    if not args.skip_exterior:
        verify_exterior(left_rate, rate, debit, load_xz(left_ext), load_xz(right_ext), args.workers)


if __name__ == "__main__":
    main()
