"""Directed three-cell comparison using the first and third radial tilts."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
import inspect
import json
import linecache
from math import factorial
from pathlib import Path
from textwrap import dedent

from flint import arb, ctx

import check_three_cell_central_shift_bootstrap as central
import check_three_cell_higher_order_conditional_shift as cc10
import check_three_cell_higher_order_conditional_shift_extension as extension
import check_three_cell_sharp_variance_bootstrap_anchor as anchor
from check_three_cell_global_scalar_through_half import radial_coefficients
from sharper_hermite_radial_quadrature import HermiteQuadrature


HERE = Path(__file__).parent
RECEIPT = HERE / "three_cell_cubic_tilt_comparison_verification.json"
BAND = replace(cc10.BANDS[-1], mode_order=224, directions=64, amplitude_bins=128)
DOMAIN = Fraction(4329, 6250), Fraction(3503, 5000)
ZERO = Fraction(0)
ROWS = 96
SCALED_RADIUS = 17


def pins():
    paths = (HERE / "check_three_cell_higher_order_conditional_shift_extension.py",
             extension.RECEIPT)
    return extension.pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in paths
    }


def parts(rho, angular, row_order, first_gain, third_gain):
    d, kappa, beta, tilt, row, modes, old_tail = anchor.parts(
        rho, angular, row_order, first_gain
    )
    gain_scale = rho * d / (2 * arb.pi())
    plain_row = row[0] - 2 * d * gain_scale * anchor.enclose(first_gain) * tilt
    normalization3 = 3 * arb.pi().sqrt() * d**2 * d.sqrt() / 4
    correction3 = gain_scale * anchor.enclose(third_gain)
    row[2] += 2 * d * correction3 / normalization3
    modes[3] += correction3 / normalization3**2

    n = len(modes)
    rate = 2 * rho / d
    small_ratio = 4 * rate / (n + 1)
    eta = 1 + arb(199) * kappa / 100
    outer_ratio = rate / eta
    if not (plain_row > 0 and 0 < small_ratio < 1 and 0 < outer_ratio < 1):
        raise ValueError("The sharper tail requires positive row and geometric margins")
    small = 16 * (4 * rate)**n / (plain_row * factorial(n) * (1 - small_ratio))
    large = (16384 * outer_ratio**n / (119 * d * eta * (1 - outer_ratio))
             * (arb(4) / 3) * (2 / (arb.pi() * n)).sqrt())
    return d, kappa, beta, tilt, row, modes, min(old_tail.upper(), (small + large).upper())


def rescale_source(function, filename, replacements):
    source = dedent(inspect.getsource(function))
    for before, after in replacements.items():
        if source.count(before) != 1:
            raise ValueError(f"Unexpected scaled source occurrence: {before}")
        source = source.replace(before, after)
    linecache.cache[filename] = (len(source), None, source.splitlines(keepends=True), filename)
    namespace = dict(function.__globals__)
    exec(compile(source, filename, "exec"), namespace)
    return namespace[function.__name__]


class ScaledQuadrature(HermiteQuadrature):
    radial_moments = rescale_source(
        HermiteQuadrature.radial_moments, "<two-tilt scaled Hermite>",
        {"(beta,arb(1),1-kappa)": "(beta,beta-kappa,beta-2*kappa)"},
    )


scaled_stage = rescale_source(
    central.local_stage, "<two-tilt scaled local stage>", {
        "arb.pi()*d*d.sqrt()/(2*(1-kappa).sqrt())-1":
            "arb.pi()*(1-kappa)**2/(2*(1-2*kappa).sqrt())-1",
        "radius=arb(12)": f"radius=arb({SCALED_RADIUS})",
        "monomial_tail(0,1-kappa)": "monomial_tail(0,1-2*kappa)",
        "(-(1-kappa)*x*x).exp()": "(-(1-2*kappa)*x*x).exp()",
    },
)


def mixed_parts(rho, left, right, angular, row_order, first_gain, third_gain):
    _, _, _, _, _, _, tail = parts(rho, angular, row_order, first_gain, third_gain)
    low, high = map(anchor.enclose, (left, right))
    one = arb(1)
    row, _ = radial_coefficients(one, one, 2 * low, *angular, row_order)
    _, modes = radial_coefficients(one, one, 2 * high, *angular, row_order)
    tilt = 2 / arb.pi().sqrt()
    normalization3 = 3 * arb.pi().sqrt() / 4
    low_gain, high_gain = (x * anchor.enclose(first_gain) / (2 * arb.pi()) for x in (low, high))
    low_gain3, high_gain3 = (x * anchor.enclose(third_gain) / (2 * arb.pi()) for x in (low, high))
    row[0] += 2 * low_gain * tilt
    row[2] += 2 * low_gain3 / normalization3
    modes[1] += high_gain * tilt**2
    modes[3] += high_gain3 / normalization3**2
    return one, rho**2, one, tilt, row, modes, tail


def rounded_gain(bound):
    return Fraction(int((cc10.GAIN_DENOMINATOR * bound.lower()).floor().unique_fmpz()),
                    cc10.GAIN_DENOMINATOR)


def certify_slab(left, right):
    if not DOMAIN[0] <= left <= right <= DOMAIN[1]:
        raise ValueError("The slab must lie within the declared comparison domain")
    ctx.prec = cc10.PRECISION
    rho = anchor.enclose(left).union(anchor.enclose(right))
    first_gain, third_gain = cc10.INITIAL_GAIN, ZERO
    stages = []
    if not (arb(1) / 2 < rho**2 / (1 - rho**2) < 1):
        raise ValueError("The tilted moment bounds require 1/2 < kappa < 1")

    def current_parts(r, angular, row_order, gain):
        return mixed_parts(r, left, right, angular, row_order, gain, third_gain)

    original_parts, original_stage = cc10.proof.spent.parts, central.local_stage
    cc10.proof.spent.parts = current_parts
    central.local_stage = scaled_stage
    try:
        cc10.initialize(BAND)
        cc10.proof.shifted.quad = ScaledQuadrature(
            cc10.RADIAL_PANELS, SCALED_RADIUS, 2 * BAND.mode_order
        )
    finally:
        cc10.proof.spent.parts, central.local_stage = original_parts, original_stage

    for j in range(cc10.MAX_STAGES):
        stage = cc10.proof.shifted.checker(
            rho, first_gain, cc10.proof.shifted.quad, cc10.proof.shifted.angular,
            ROWS, BAND.clip_panels, BAND.raw_panels, anchor.enclose(cc10.NORM_CAP),
        )
        if stage is None:
            raise ValueError((str(left), str(right), j, "profile bounds were inconclusive"))
        if stage["status"] == "negative":
            if not arb(stage["total_upper"]) < anchor.enclose(cc10.NORM_CAP):
                raise ValueError("The centered spectrum was not enclosed below the terminal norm")
            return dict(rho=[str(left), str(right)], stages=stages,
                        first_gain=str(first_gain), third_gain=str(third_gain),
                        total_upper=stage["total_upper"])
        if stage["status"] != "improved":
            raise ValueError("Unexpected conditional stage status")

        _, _, _, _, row, _, _ = current_parts(
            rho, cc10.proof.shifted.angular, ROWS, first_gain
        )
        A = anchor.enclose(Fraction(stage["amplitude_bound"]))
        slope_squared = anchor.enclose(Fraction(stage["squared_ratio_upper"]))
        normalization3 = 3 * arb.pi().sqrt() / 4
        row_floor = row[2] + 2 * (row[0] * row[4]).sqrt() + 2 * (row[1] * row[3]).sqrt()
        density_ratio = 4 / (normalization3 * row_floor)
        raw3 = (density_ratio * A**2 * (1 + slope_squared)).upper()
        third_lower = (7 * rho**2 / 6) * (arb(2) / 3 - raw3)
        new_third = max(third_gain, rounded_gain(third_lower))
        first_lower = stage["gain_lower"]
        new_first = max(first_gain, rounded_gain(first_lower))
        if new_first == first_gain and new_third == third_gain:
            raise ValueError((str(left), str(right), j, "two-tilt gain stalled"))
        if (new_first > first_gain and not anchor.enclose(new_first) <= first_lower
                or new_third > third_gain and not anchor.enclose(new_third) <= third_lower):
            raise ValueError("A rounded increase exceeds the directed gain bound")
        stages.append(dict(first_gain=str(first_gain), next_first=str(new_first),
                           third_gain=str(third_gain), next_third=str(new_third),
                           first_lower=str(first_lower), third_lower=str(third_lower),
                           third_raw_upper=str(raw3), amplitude_bound=stage["amplitude_bound"],
                           squared_ratio_upper=stage["squared_ratio_upper"]))
        first_gain, third_gain = new_first, new_third

    raise ValueError((str(left), str(right), "two-tilt stage limit"))


def replay_slab(interval):
    return certify_slab(*interval)


def parameters():
    return dict(mode_order=BAND.mode_order, directions=BAND.directions,
                amplitude_bins=BAND.amplitude_bins, row_order=ROWS,
                scaled_radius=SCALED_RADIUS, precision_bits=cc10.PRECISION,
                norm_cap=str(cc10.NORM_CAP))


def replay(intervals, workers=1):
    if workers == 1:
        slabs = list(map(replay_slab, intervals))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            slabs = list(pool.map(replay_slab, intervals))
    return dict(source_sha256=pins(), parameters=parameters(), slabs=slabs)


def validate(record, workers=1):
    if record["source_sha256"] != pins() or record["parameters"] != parameters():
        raise ValueError("Pinned two-tilt proof inputs have changed")
    intervals = [tuple(map(Fraction, slab["rho"])) for slab in record["slabs"]]
    if (not intervals or intervals[0][0] != DOMAIN[0]
            or intervals[-1][1] != DOMAIN[1]
            or any(left >= right for left, right in intervals)
            or any(a[1] != b[0] for a, b in zip(intervals, intervals[1:]))):
        raise ValueError("Positive-width directed slabs must tile the full comparison domain")
    checked = replay(intervals, workers)
    if record != checked:
        raise ValueError("The directed two-tilt replay does not match the retained record")
    return dict(interval=[str(intervals[0][0]), str(intervals[-1][1])],
                slabs=len(intervals), maximum_norm=max(s["total_upper"] for s in checked["slabs"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    action.add_argument("--slab", nargs=2, type=Fraction, metavar=("LEFT", "RIGHT"))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    if args.verify:
        print(validate(json.loads(args.verify.read_text(encoding="utf-8")), args.workers))
    else:
        print(json.dumps(replay([tuple(args.slab)]), indent=2))


if __name__ == "__main__":
    main()
