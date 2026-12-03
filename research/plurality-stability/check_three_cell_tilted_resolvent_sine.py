#!/usr/bin/env python3
"""Replay the balanced tilted resolvent and its reduced priced-sine covers."""
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch
import argparse
import json
import lzma

from flint import arb, ctx
import check_three_cell_profile_sine_interval as interval
import check_three_cell_profile_sine_mean_cap as mean_cap
import prove_coupled_sine_floor as floor
from three_cell_sine_tilted_resolvent import tilted_resolvent

proof = interval.proof
ANCHORS = Path(__file__).with_name("three_cell_profile_sine_larger_reserve_verification.json.xz")


def low_branch(stage, price, rate, low_a, q, *, bins=32):
    exact_q = proof.exact(q)
    raw_density, center, variance = tilted_resolvent(rate, stage, price, panels=768)
    if not raw_density > 0:
        raise ValueError("The tilted moment modulus needs a positive enclosure")
    raw = min(arb(stage["mu_raw_profile_upper"]).upper(),
              (raw_density*proof.exact(low_a)**2).upper())
    mean = min(arb(stage["mu_mean_upper"]).upper(),
               (proof.a_row(stage["bank"]["mean_coefficient"])*proof.exact(low_a)).upper())
    if any(raw <= floor.bound(cap) and exact_q <= floor.bound(gain) for cap, gain in floor.GAINS):
        return raw

    # For each possible R, the same amplitude cap bounds the tilted mean.
    amplitude = proof.exact(low_a)
    center_cap = abs(center).upper() * amplitude
    available = (raw_density*amplitude**2).upper()
    for j in range(bins):
        bottom, top = (raw*j/bins).lower(), (raw*(j+1)/bins).upper()
        radius = ((available-bottom).nonnegative_part()*variance.upper()).sqrt().upper()
        tilted_mean = min(mean, (center_cap+radius).upper())
        if not mean_cap.supports(top, tilted_mean, q):
            raise ValueError("The resolvent did not verify the proposed low-amplitude gain")
    return raw


def verify_low(rate, stage, tape, low_raw, low_a):
    if low_raw:
        raise ValueError("The resolvent branch uses a zero analytic raw threshold")
    return low_branch(stage,proof.exact(Fraction(tape["resolvent_price"])),rate,low_a,Fraction(tape['gain']))


_check = proof.phase.base.rescale(interval._check, "<tilted resolvent sine support>", {
    "    row0=proof.a_row": "    if 'resolvent_price' in tape:\n        verify_low(rate, stage, tape, low_raw, low_a)\n"
                            "    row0=proof.a_row",
    '    if not proof.phase.parabolic_gain(low_stage)>=q:\n':
        "    if 'resolvent_price' not in tape and not proof.phase.parabolic_gain(low_stage)>=q:\n",
})
_check.__globals__["verify_low"] = verify_low


def intersect_cover(stage, tape, lower):
    """Intersect the old rational support with a higher physical amplitude cut."""
    original = Fraction(tape["low_a"])
    upper = Fraction(stage["amplitude_bound"])
    if not original <= lower < upper or Fraction(tape["low_raw"]):
        raise ValueError("Invalid intersection with the old zero-threshold support")
    priced, analytic = tape["cover"]["passed"], tape["cover"]["rejected"]
    proof.check_cover_partition(priced, analytic)

    def convert(encoded):
        box = proof.decode_box(encoded)
        low, high = map(lambda t: original+(upper-original)*t, box[3])
        if high <= lower:
            return None
        box[3] = ((max(low, lower)-lower)/(upper-lower), (high-lower)/(upper-lower))
        return [list(map(str, pair)) for pair in box]

    new_priced, new_analytic = [], []
    for encoded, witness in priced:
        reduced = convert(encoded)
        if reduced is not None:
            new_priced.append([reduced, witness])
    for encoded in analytic:
        reduced = convert(encoded)
        if reduced is not None:
            new_analytic.append(reduced)
    proof.check_cover_partition(new_priced, new_analytic)
    return dict(passed=new_priced, rejected=new_analytic)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--covers", action="store_true", help="also replay the reduced price covers")
    args = parser.parse_args()
    ctx.prec = 128
    anchor = json.loads(lzma.decompress(ANCHORS.read_bytes()))["records"][1]
    if anchor["comparison"]["rho"] != ["31/40", "31/40"]:
        raise ValueError("The expected source is the singleton stronger-reserve replay")
    supports = {record["stage_index"]: record for record in anchor["checks"]}
    rate = arb(31)/40
    mean_cap.floor.certify_pointwise()
    mean_cap.floor.certify_gains()
    for index, price, new_lower, bound in (
        (25, "403/100", "9/50", "1267/500"),
        (36, "203/50", "19/100", "431/200"),
    ):
        old = supports[index]
        stage = old["stage"]
        modulus, _, variance = tilted_resolvent(rate, stage, proof.exact(Fraction(price)), panels=768)
        if not modulus < proof.exact(Fraction(bound)):
            raise ValueError(f"The directed raw modulus failed at stage {index}")
        raw = low_branch(stage,proof.exact(Fraction(price)),rate,Fraction(new_lower),Fraction(old["gain"]))
        print(f"Stage {index}, raw modulus {modulus.upper()}, signed-mean radius squared {variance.upper()}, "
              f"low amplitude through {new_lower}, raw moment at most {raw}", flush=True)
        if args.covers:
            source = old["cover"]
            reduced = intersect_cover(stage, old, Fraction(new_lower))
            proof_input = dict(old, low_a=new_lower, cover=reduced, resolvent_price=price)
            with patch.object(interval, "_check", _check):
                result = interval.check_state(rate, stage, proof_input)
            print(f"Replayed reduced cover, {len(source['passed'])} to {result[1]} priced boxes, "
                  f"{len(source['rejected'])} to {result[2]} analytic boxes. Upper bound {result[0]:.10g}.", flush=True)


if __name__ == "__main__":
    main()
