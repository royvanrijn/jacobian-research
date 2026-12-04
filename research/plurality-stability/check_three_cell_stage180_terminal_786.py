
"""Replay the reserved direct terminal covering at .786 and its two-ended join."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_live_directional_786 as prefix
import check_three_cell_stage100_directional_786 as ellipse
import check_three_cell_stage150_raw_conditional_terminal as prior
import check_three_cell_reflected_chord_to_786 as chord
import check_three_cell_stage88_directional_786 as base

RATE, RESERVE = Q(393, 500), Q(1, 4000)
INDEX, CUT = 180, Q(1, 10)
EXPECTED_COVER = 238
FIRST, DELTA = Q(286531, 100000), Q(113, 125)
SET = {"GAIN": Q(7, 2), "CUT": CUT, "F1": FIRST, "DELTA": DELTA}
SCOPE = [str(RATE), str(RESERVE), INDEX, str(CUT)]
RAW_CEILING = Q(29, 20)
GAP = Q(23, 5000)
RECEIPT = Path(__file__).with_name("three_cell_stage180_terminal_786_verification.json.xz")
proof, signed = base.proof, base.signed
exact = proof.exact
compiler = proof.phase.base.rescale


def proof_pins():
    sources = (Path(__file__), Path(prefix.__file__), Path(chord.__file__),
               prefix.stage150.RECEIPT)
    return prefix.stage150.proof_pins() | prior.proof_pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in sources
    }


def correction(state):
    modulus, _, _, margin = prior.tilt.verify(state, arb(3))
    if not (modulus < arb(3)/4 and margin > arb(997)/1000):
        raise ValueError("The fixed second-tilt budget failed")
    return (exact(RATE)**2 * (arb(3)/4) / (32*arb.pi()**2)).upper()


def low_bin(job):
    state, interval = job
    ctx.prec = 128
    previous = prior.previous
    validate = compiler(previous.validate_shape, "<stage180 shape floor>", {
        "floor=arb(6)": "floor=arb(61)/10",
    })
    compare = compiler(previous.replay, "<stage180 raw-ratio interval>", {
        "    raw,*_=full_resolvent(rate,stage,arb(3),reserve=exact(RESERVE),panels=1400)":
            "    raw,*_=full_resolvent(rate,stage,arb(7)/2,reserve=exact(RESERVE),panels=1400)",
        "    total_cost=RAW+C*raw.upper()*TARGET**2":
            "    if not raw<RAW_CEILING:\n"
            "        raise ValueError('The first tilted modulus exceeds its covering range')\n"
            "    total_cost=RAW+C*BIN_UPPER*TARGET**2+PRICE",
        "    assert U<charge,(U,charge)":
            "    charge+=rate*PRICE*(BIN_LOWER if PRICE>=0 else BIN_UPPER)/(2*PI)\n"
            "    if not charge-U>GAP:\n"
            "        raise ValueError(f'The raw interval missed the claimed margin: {charge-U}')\n"
            "    return (charge-U).lower()",
    })
    theta, xi = previous.theta, previous.xi
    raw = exact(FIRST)+11*theta/4+2*(1-theta)+27*xi/16
    mean = exact(FIRST)+5*theta/4+2*(1-theta)-27*xi/16
    coefficient = arb(1143)/50
    validate.__globals__.update(C=coefficient, MEAN=mean)
    lo, hi, price = [exact(Q(value)) for value in interval]
    compare.__globals__.update(F1=FIRST, RAW=raw, C=coefficient, TARGET=exact(CUT),
        DELTA=exact(DELTA), validate_shape=validate, shared_slack_charge=correction,
        RAW_CEILING=exact(RAW_CEILING), BIN_LOWER=lo, BIN_UPPER=hi, PRICE=price,
        GAP=exact(GAP))
    with patch.object(signed, "RESERVE", RESERVE):
        return proof.endpoints(compare(state))


def high_chunk(job):
    state, triads, rows = job
    ctx.prec = 128
    metrics = {price: tuple(map(proof.a_row, data)) for price, data in triads.items()}
    worst = arb(-100)
    with (patch.object(signed, "RESERVE", RESERVE), patch.multiple(base, **SET),
          patch.dict(ellipse.bound.__globals__, SET)):
        shared = base.prerequisites(state)
        for tag, box, dyadic, floor, direction, ellipse_price, price, panels, grid in rows:
            if (len(dyadic)!=11 or any(type(value) is not int for value in dyadic)
                    or not Q(107, 100)<=Q(floor)<=2 or price not in metrics
                    or (panels, grid) not in ((380,54),(760,95),(1500,190),(2400,290))):
                raise ValueError(f"Invalid fixed high-amplitude data on parent {tag}")
            raw, center, variance = metrics[price]
            cap = ellipse.bound(state, box, dyadic, panels, grid, shared, Q(0), Q(floor),
                                direction, raw.upper(), True, Q(ellipse_price), center, variance)
            if not (cap.is_finite() and cap<0):
                raise ValueError(f"The directed terminal price misses zero on parent {tag}: {cap}")
            worst = max(worst, cap.upper())
    return proof.endpoints(worst)


def verify_joint_angular(pool):
    angular = prior.angular
    tasks = [(Q(j,100),Q(j+1,100)) for j in range(1100)]
    rows = [row for part in pool.map(angular.check_range,tasks,chunksize=8) for row in part]
    tape = {"alpha":str(angular.ALPHA), "chi":str(angular.CHI), "beta":str(angular.BETA),
            "cover":rows, "source_sha256":angular.pins()}
    encoded = json.dumps(tape,separators=(",",":"))+chr(10)
    if encoded!=angular.RECEIPT.read_text():
        raise ValueError("Directed joint angular replay differs from the checked input")
    if not (Q(59,78)>2*angular.BETA and 11*(Q(59,78)-2*angular.BETA)>angular.ALPHA+4*angular.CHI):
        raise ValueError("The joint angular tail bound failed")


def replay(tape, state, pool, workers):
    if tape["scope"] != SCOPE or tape["stage"] != state:
        raise ValueError("The terminal covering does not match the live radial state")
    print("Matched exact .786 stage180 fixture",flush=True)
    intervals, cover = tape["bins"], tape["high_cover"]
    endpoints = [tuple(map(Q, row[:2])) for row in intervals]
    if (len(endpoints)!=15 or endpoints[0][0]!=0 or endpoints[-1][1]!=RAW_CEILING
            or any(a>=b or (i>0 and a!=endpoints[i-1][1]) for i,(a,b) in enumerate(endpoints))):
        raise ValueError("Incomplete rational first-tilt covering")
    if len(cover)!=EXPECTED_COVER:
        raise ValueError("Changed exact terminal cover")
    proof.check_cover_partition([[row[1],None] for row in cover], [])
    verify_joint_angular(pool)
    prior.tilt.verify_ap_cap()
    low = min(proof.a_row(x) for x in pool.map(low_bin, ((state,row) for row in intervals)))
    triads = {}
    for p in (Q(3), Q(7, 2)):
        g = base.full_resolvent(exact(RATE), state, exact(p), reserve=exact(RESERVE), panels=1400)
        triads[str(p)] = list(map(proof.endpoints, g[:3]))
    jobs = [(state, triads, rows) for rows in base.stage47.later.partition(cover, min(len(cover),workers*3))]
    high = max(proof.a_row(x) for x in pool.map(high_chunk, jobs))
    if not (low>exact(GAP) and high<0):
        raise ValueError("Incomplete reserved terminal comparison")
    print("Fixed .786 reserved direct terminal", len(intervals), "low bins, margin", low,
          len(cover), "high cells, upper cap", high, flush=True)


authenticate = compiler(prefix.early.verify, "<live .786 terminal>", {
    "        stage_index+=1":
        "        stage_index+=1\n"
        "        if stage_index==INDEX:\n"
        "            state={key:stage[key] for key in interval.STATE_FIELDS}\n"
        "            state.update(bank=captured['bank'], spectrum=captured['spectrum'])\n"
        "            replay(TERMINAL,state,pool,workers)\n"
        "            raise CheckpointReached",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "if stage_index==26:\n                    hybrid(state,tape,pool,workers)":
        "if stage_index>=26:\n                    dispatch(state,tape,pool,workers)",
    "        if stage_index==26:\n            raise CheckpointReached": "",
    "high.singleton.stage_limit(28)": "high.singleton.stage_limit(INDEX+2)",
    "if consumed!=[record[0] for record in SCOPES]:": "if tuple(consumed)!=STAGES:",
    "Complete directed .786 prefix through stage26": "Complete directed .786 reserved terminal",
})
authenticate.__globals__.update(dispatch=prefix.dispatch, STAGES=prefix.STAGES, INDEX=INDEX,
                                replay=replay)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--fixed-only", action="store_true")
    args = parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one directed worker")
    tape = json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if tape["source_sha256"]!=proof_pins():
        raise ValueError("The terminal proof source pins changed")
    ctx.prec = 128
    if args.fixed_only:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            replay(tape, tape["stage"], pool, args.workers)
        return
    records = prefix.read_receipt(prefix.early)["records"] + prefix.read_receipt(prefix.later)["records"]
    checkers = (prefix.stage47, prefix.stage57, prefix.stage64, prefix.stage72,
                prefix.stage80, prefix.stage88, prefix.stage100, prefix.stage112,
                prefix.stage125, prefix.stage150)
    records.extend(prefix.read_receipt(checker)["record"] for checker in checkers)
    if tuple((row["stage_index"],row["gain"]) for row in records)!=tuple(zip(prefix.STAGES,prefix.EXPECTED_GAINS)):
        raise ValueError("The predecessor gain sequence changed")
    authenticate.__globals__["TERMINAL"] = tape
    authenticate(records, args.workers)
    chord.check_left_anchor()
    chord.check_curvature()
    print("Authenticated reserved .786 endpoint and reflected join from .784",flush=True)


if __name__=="__main__":
    main()
