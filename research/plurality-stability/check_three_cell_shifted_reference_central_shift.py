"""Refine the weighted conditional bootstrap with shifted simplex references."""

import inspect
from hashlib import sha256
from pathlib import Path

from flint import arb

import check_three_cell_weighted_conditional_central_shift as weighted

Q = weighted.Q
proof = weighted.proof
central = weighted.central
enclose = weighted.enclose
REFERENCE_SHIFTS = tuple(map(Q, (
    "2/5", "1/5", "3/5", "3/10", "1/2", "3/4", "1", "6/5",
    "1/10", "-1/10", "-1/5", "-3/10", "-2/5",
)))


def shifted_reference(amplitude, lower, direction, tables, central_tables, slope,
                      moments, simplex, raw, mean, incumbent):
    """Bound the tilted moment and central mass using shifted projections."""
    e0 = max(arb(0), (arb(1)/4-2*raw).lower())
    weight = arb(31)*arb.pi()**3/1000
    q1 = (arb(4)/3-2*simplex*mean+2*mean**2-3*raw).lower()
    if mean < simplex/2 and q1 >= incumbent:
        return raw, e0

    lower_amplitude = enclose(lower)
    for eta in REFERENCE_SHIFTS:
        shift = enclose(eta)
        scale = 1+shift
        cost, _ = central.clip_values(scale*lower_amplitude, direction, tables)
        remainder = (slope**2+shift**2-scale**2*cost).upper()
        budget = (max(arb(0), remainder)/scale**2).upper()
        reference_amplitude = (scale*amplitude).upper()
        raw = min(raw, moments.projected_upper(reference_amplitude, budget))
        allowance = (moments.maximum*budget).sqrt().upper()
        shifted_e0 = central.central_lower(
            reference_amplitude, direction, central_tables, budget, allowance, simplex
        )
        e0 = min(arb(1)/4, max(e0, shifted_e0))
        # Under the half-capped Taylor bound the q2 branch alone certifies this
        # lower value. Once it reaches the incumbent, extra witnesses cannot
        # change the stage minimum.
        if (arb(2)/3-raw+(2+2*weight)*e0).lower() >= incumbent:
            break
    return raw, e0


def initialize(directions, amplitude_bins, subdivisions, search):
    source = inspect.getsource(weighted.initialize)
    raw_line = "weighted.projected_upper(A,available))"
    assert source.count(raw_line) == 1
    old = (
        '            "            upper_raw=min(upper_raw,weighted.projected_upper(A,available))\\n"\n'
        '            "            mu_bound=min("'
    )
    new = (
        '            "            upper_raw=min(upper_raw,weighted.projected_upper(A,available))\\n"\n'
        '            "            reference_mean=min((A*mean_coefficient).upper(),"\n'
        '            "(chi*upper_raw/(1+chi)).sqrt().upper())\\n"\n'
        '            "            upper_raw,shifted_e0=shifted_reference(A,lower,direction,signed,central,"\n'
        '            "h,weighted,simplex,upper_raw,reference_mean,result)\\n"\n'
        '            "            mu_bound=min("'
    )
    assert source.count(old) == 1
    source = source.replace(old, new)
    clamp = '        "            mu_bound=min(": ('
    assert source.count(clamp) == 1
    source = source.replace(
        clamp,
        '        "            e0=min(e0,arb(1)/4)": "            e0=min(max(e0,shifted_e0),arb(1)/4)",\n'
        + clamp,
    )
    helpers = "shifted_clip=shifted_clip)"
    assert source.count(helpers) == 1
    source = source.replace(helpers, "shifted_clip=shifted_clip,shifted_reference=shifted_reference)")
    env = dict(vars(weighted), shifted_reference=shifted_reference)
    exec(compile(source, "<shifted-reference-weighted-initialize>", "exec"), env)
    env["initialize"](directions, amplitude_bins, subdivisions, search)


def source_hashes():
    result = weighted.source_hashes()
    path = Path(__file__)
    result[path.name] = sha256(path.read_bytes()).hexdigest()
    return result


def main():
    source = inspect.getsource(weighted.main)
    key = "        signed_shifts=shift_config,"
    assert source.count(key) == 1
    source = source.replace(key, key + "\n        shifted_references=list(map(str, REFERENCE_SHIFTS)),")
    env = dict(vars(weighted), initialize=initialize, source_hashes=source_hashes,
               REFERENCE_SHIFTS=REFERENCE_SHIFTS)
    exec(compile(source, "<shifted-reference-weighted-main>", "exec"), env)
    env["main"]()


if __name__ == "__main__":
    main()
