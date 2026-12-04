"""Replay the exact .7824 endpoint and join it to the checked .781 reserve."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from math import inf, nextafter
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_finite_repaired_78 as high
import check_three_cell_profile_reflected_join_781 as earlier
import check_three_cell_joint_signed_sine_pricing as joint
import check_three_cell_profile_sine_larger_reserve as reserve
import check_three_cell_sharp_reflected_curvature as curvature

LEFT = Q(781, 1000)
RIGHT = Q(489, 625)
LEFT_RESERVE = Q(1, 500000)
RESERVE = Q(1, 8000)
FIELD_RESERVE = Q(1, 8000)
RADIAL_BOUNDS = tuple(map(Q, ("1.78", "1.42", "1.29", "1.07", ".75", ".33")))
ANGULAR_BOUND = Q(61, 10)
RECEIPT = Path(__file__).with_name("three_cell_profile_reflected_join_7824_verification.json.xz")
EXPECTED_SUPPORTS = [(4,"33/20"),(9,"11/5"),(16,"119/50"),(23,"53/20"),
                     (29,"14/5"),(40,"31/10"),(52,"33/10")]

REPLAY = high.proof.phase.base.rescale(high.interval.replay_slab, "<fixed .7824 radial history>", {
    "            captured[\x22bank\x22]=dict(":
        "            captured[\x22spectrum\x22]=dict(mode_weights=[ep(r*r) for r in roots],tail=ep(tail),\n"
        "                       tt=list(map(ep,tt)),uu=list(map(ep,uu)),ww=ep(ww),\n"
        "                       image=[ep(image[j,0]) for j in range(len(roots))])\n"
        "            captured[\x22bank\x22]=dict(",
    '            if list(actual)!=support["result"]:':
        '            if list(actual)[1:]!=support["result"][1:] or not actual[0]<2.25:',
    '            if state!=support["stage"]:':
        "            if 'witness' in support:\n"
        "                state['spectrum']=captured['spectrum']\n"
        '            if state!=support["stage"]:',
})


def proof_pins():
    sources = (Path(__file__), Path(curvature.__file__), Path(curvature.head.__file__),
               Path(earlier.__file__), earlier.RECEIPT)
    return joint.proof_pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in sources
    }


def verify_left():
    tape = json.loads(lzma.decompress(earlier.RECEIPT.read_bytes()))
    record = tape["record"]["comparison"]
    if (tape["source_sha256"] != earlier.proof_pins()
            or tape["scope"] != [str(LEFT),str(LEFT_RESERVE)]
            or tuple(map(Q, record["rho"])) != (LEFT, LEFT)
            or record["angular_budget_lower"] is not None
            or not arb(record["total_upper"]) < curvature.enclose(2-LEFT_RESERVE)):
        raise ValueError("The checked .781 singleton reserve differs")
    print("Previously checked left reserve", LEFT_RESERVE, "norm", record["total_upper"], flush=True)


def verify_curvature():
    r, s = map(curvature.enclose, (LEFT, RIGHT))
    u, v = r/(1-r*r).sqrt(), s/(1-s*s).sqrt()
    if not (10*r > 7 and 3*v*v < 5
            and curvature.flat.flat_row_lower(arb(7))
            > curvature.enclose(curvature.flat.EXTERIOR_FLOOR)):
        raise ValueError("The flat exterior or the nonnegative high-degree curvature failed")
    loss = arb(0)
    with (patch.object(curvature, "RADIAL_BOUNDS", RADIAL_BOUNDS),
          patch.object(curvature, "JOINED_HEAD_BOUND", ANGULAR_BOUND)):
        for endpoint in (LEFT, RIGHT):
            row = curvature.head.initial_row_data(endpoint, endpoint)
            curvature.certify_blocks(row, u, v, 10_000)
            for j in range(8):
                subinterval = (u+j*(v-u)/8).union(u+(j+1)*(v-u)/8)
                loss = max(loss, curvature.row_loss_cap(row, subinterval, 3000, Q(9,32)))
        curvature.check_joint_ratio()
    constant = loss+curvature.enclose(ANGULAR_BOUND)
    charge = constant*(v-u)**2/2
    allowance = (curvature.enclose(LEFT_RESERVE).sqrt()+curvature.enclose(RESERVE).sqrt())**2
    if not (constant < arb("8.973176963") and charge < arb(".000149455605")
            and allowance-charge > arb(".0000091671718")):
        raise ValueError("The two ordinary relative reserves do not close this chord")
    print("Directed reflected curvature", constant, "full chord charge", charge,
          "strict margin", allowance-charge, flush=True)


def checked_field_chunk(job):
    stage, tape, group = job
    ctx.prec = 128
    metric = joint.verified_metric(stage, tape["witness"], 12)
    high_point = high.proof.exact(RIGHT)
    gain, cut = Q(tape["gain"]), Q(tape["low_a"])
    upper = arb(0)
    missed = []
    for offset, (encoded, dyadic, coefficients) in group:
        if (len(dyadic) != 12 or dyadic[7] != 1 << 27
                or any(type(a) is not int for a in dyadic)):
            raise ValueError("Invalid signed dictionary field price")
        if coefficients is None:
            raise ValueError("Missing dyadic dictionary field")
        cell = high.proof.decode_box(encoded)
        field = joint.make_field(metric, coefficients)
        prices = [arb(a)/(1<<27) for a in dyadic]
        with patch.multiple(high.signed, GAIN=gain, CUT=cut):
            for panels, grid in ((380,54),(760,95),(1500,190)):
                oracle = high.signed.SignedFieldOracle(stage, high_point, panels, grid, field)
                cap = high.signed.box_upper(oracle, stage, cell, prices)
                if cap < arb(9)/4:
                    upper = max(upper, cap)
                    break
            else:
                missed.append(offset)
    if missed:
        raise ValueError(f"Unverified signed leaves {missed}")
    return float(upper)


def checked_dictionary(pool, workers, stage, tape):
    rate = high.proof.exact(RIGHT)
    gain, cut = Q(tape["gain"]), Q(tape["low_a"])
    if not 0 < cut < Q(stage["amplitude_bound"]):
        raise ValueError("Invalid low-amplitude cutoff")
    if tape["stage_index"] == 40:
        expected_gain, expected_cut, expected = Q(31,10), Q(3,20), 130
    elif tape["stage_index"] == 52:
        expected_gain, expected_cut, expected = Q(33,10), Q(13,125), 154
    else:
        raise ValueError("Unexpected dictionary activation")
    settings = {"price":"3", "panels":1400, "bins":128, "reserve":"1/8000"}
    if tape.get("full_metric_low") != settings or (gain,cut)!=(expected_gain,expected_cut):
        raise ValueError("The full-metric low branch changed")
    ellipse = high.full_resolvent(rate, stage, high.proof.exact(Q(3)),
                                 reserve=high.proof.exact(FIELD_RESERVE), panels=1400)
    high.verify_low_amplitude(stage,high.proof.exact(cut),gain,*ellipse[:3],bins=128)
    rows, analytic = tape["cover"]["passed"], tape["cover"]["rejected"]
    if not tape["full_cover"] or len(rows) != expected or analytic or tape["result"][-1]:
        raise ValueError("The fixed dictionary recipe requires its complete signed cover")
    high.proof.check_cover_partition([(a,b) for a,b,_ in rows],analytic)
    step = (len(rows)+workers-1)//workers
    indexed = list(enumerate(rows))
    chunks = [(stage,tape,indexed[i:i+step]) for i in range(0,len(rows),step)]
    maxima = list(pool.map(checked_field_chunk,chunks))
    return max(maxima),0,len(rows),0,[]


def ordinary_chunks(pool, workers, at, stage, support):
    if support.get("oracle") != "multiresolution":
        return high.singleton.check_parallel(pool,workers,at,stage,support)
    priced, analytic = support["cover"]["passed"],support["cover"]["rejected"]
    high.proof.check_cover_partition(priced,analytic)
    cut, gain = Q(support["low_a"]),Q(support["gain"])
    high.singleton.resolvent.low_branch(
        stage,high.proof.exact(Q(support["resolvent_price"])),at,cut,gain)
    with patch.multiple(high.signed, GAIN=gain, CUT=cut):
        high.signed.check_analytic(stage,analytic)
    step = (len(priced)+workers-1)//workers
    results = list(pool.map(high.high_chunk,[
        (stage,support,priced[i:i+step],i) for i in range(0,len(priced),step)
    ]))
    return max(u for u,_ in results),len(priced),len(analytic),[
        i for _,indices in results for i in indices
    ]


def verify_right(tape, workers):
    if tape["source_sha256"] != proof_pins():
        raise ValueError("Changed right endpoint input source or corrected left receipt")
    if tape["scope"] != [str(RIGHT),str(RESERVE)]:
        raise ValueError("The right endpoint must use the declared relative reserve")
    record = tape["record"]
    comparison = record["comparison"]
    if (tuple(map(Q,comparison["rho"])) != (RIGHT,RIGHT)
            or compared_supports(record) != EXPECTED_SUPPORTS
            or len(comparison["stages"]) != 101
            or comparison["angular_budget_lower"] is not None):
        raise ValueError("Changed endpoint support sequence or terminal route")
    point = high.proof.exact(RIGHT)

    def verify_current(at,stage,support):
        if not at.overlaps(point):
            raise ValueError("The support used another rate")
        precision = ctx.prec
        try:
            ctx.prec = 128
            if "witness" in support:
                result = checked_dictionary(pool,workers,stage,support)
            else:
                result = ordinary_chunks(pool,workers,at,stage,support)
            if not result[0] < 2.25:
                raise ValueError("Fixed support missed 9/4")
            print("Checked live support",support["stage_index"],support["gain"],result[0],flush=True)
            return result
        finally:
            ctx.prec = precision

    REPLAY.__globals__["check_state"] = verify_current
    trials = tuple(Q(n,50) for n in range(169,59,-1))
    with (patch.object(high,"RATE",RIGHT),patch.object(high.singleton,"RATE",RIGHT),
          patch.object(reserve,"RESERVE",RESERVE),reserve.relative_reserve(),
          patch.object(high.signed,"RESERVE",FIELD_RESERVE),
          patch.object(high.mean_cap,"TRIAL_GAINS",trials),
          patch.object(high.interval,"replay_slab",REPLAY),
          high.singleton.stage_limit(len(comparison["stages"])+1),
          ProcessPoolExecutor(max_workers=workers) as pool):
        high.mean_cap.floor.certify_pointwise()
        high.mean_cap.floor.certify_gains()
        high.interval.polynomial.polynomial.main()
        result = high.mean_cap.replay_slab(record)
    if not arb(comparison["total_upper"]) < curvature.enclose(2-RESERVE):
        raise ValueError("The full replay missed the relative terminal norm")
    print("Directed right singleton",RIGHT,"terminal norm",comparison["total_upper"],flush=True)
    return result


def compared_supports(record):
    return [(s["stage_index"], s["gain"]) for s in record["checks"]]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipt",type=Path,default=RECEIPT)
    parser.add_argument("--workers",type=int,default=3)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one support worker")
    ctx.prec = 128
    tape = json.loads(lzma.decompress(args.receipt.read_bytes()))
    verify_left()
    verify_curvature()
    result = verify_right(tape,args.workers)
    print("Complete directed chord",LEFT,RIGHT,"endpoint comparison",result,flush=True)


if __name__ == "__main__":
    main()
