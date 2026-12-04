"""Replay the zero-reserve wide-cube comparison on the live stage-74 state."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_stage66_directional_788 as gain
import check_three_cell_stage66_raw_binned_angular as prior

RATE, RESERVE = gain.RATE, gain.RESERVE
STAGE = 74
AMPLITUDE = (Q(3, 40), Q(2, 25))
CEILING = Q(71, 40)
FIRST, DELTA = Q(269001, 100000), Q(879, 1000)
CUBE, TRADEOFF = Q(7, 100), Q(21, 10)
MARGIN, PANELS = Q(3, 1000), 8000
SCOPE = [str(RATE), str(RESERVE), STAGE, "0", *map(str, AMPLITUDE)]
RECEIPT = Path(__file__).with_name("three_cell_stage74_wide_angular_verification.json.xz")
compiler = gain.earlier.compiler

prepare = compiler(prior.prepare, "<zero-reserve stage74 budget>", {
    "delta=arb(7)/8": "delta=ex(DELTA)",
    "C=arb(25)": "C=arb(24)",
    "assert raw<ex(Q(47,25))": (
        "if not raw<ex(CEILING):\n"
        "        raise ValueError(f'The raw-ratio ceiling missed the stage-74 resolvent: {raw}')"
    ),
})
prepare.__globals__.update(DELTA=DELTA, CEILING=CEILING)

wide_angular = compiler(prior.c.angular_bonus, "<stage74 GAC25 angular coefficient>", {
    "K=ex(Q(1531,1000))": "K=ex(TRADEOFF)",
    "epsilon=ex(Q(1,20))": "epsilon=ex(CUBE)",
    "    gamma=arb.pi()*r/(20*zeta**3)*(rminus/r)*(d/dminus)**2": (
        "    a=arb.pi()*(arb(1)/3-epsilon)\n"
        "    b=arb.pi()*(arb(1)/3+epsilon)\n"
        "    if not 4-5*a.cos()+3*a.sin()*b.cos()/b.sin()>0:\n"
        "        raise ValueError('The mass cube does not meet GAC24')\n"
        "    loss=(a.sin()**2*(1-(2*arb.pi()*epsilon).cos())/(12*arb.pi()**2*epsilon**2)).lower()\n"
        "    gamma=arb.pi()*r*loss/(2*zeta**3)*(rminus/r)*(d/dminus)**2"
    ),
    "    v=ex(Q(3,16))\n"
    "    def angular_coefficient(a):\n"
    "        if a*(1+v)<1:\n"
    "            return a*(a*v).exp()/10\n"
    "        if a*(1+v)>1:\n"
    "            return (1+v)*a*a*(1-a).exp()/10\n"
    "        return (a*(a*v).exp()/10).union((1+v)*a*a*(1-a).exp()/10)\n\n": "",
    "        first = (gamma*(distance_coefficient*separation**2).exp()).lower()\n"
    "        aleft = (2*rminus*d*a*a1/dminus).lower()\n"
    "        aright = (2*r*b*b1).upper()\n"
    "        joint = min(angular_coefficient(aleft).lower(),angular_coefficient(aright).lower())\n"
    "        density = (arb.pi()*d/(4*dminus*zeta**3*b*b1)\n"
    "                   *((zeta-1)*(a*a+a1*a1)).exp()).lower()\n"
    "        return max(first,(joint*density).lower())":
        "        return (gamma*(distance_coefficient*separation**2).exp()).lower()",
})
wide_angular.__globals__.update(CUBE=CUBE, TRADEOFF=TRADEOFF)


def proof_pins():
    sources = (Path(__file__), prior.RECEIPT, gain.RECEIPT)
    return gain.proof_pins() | prior.c.proof_pins() | prior.proof_pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in sources
    }


def read_receipt():
    tape = json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if tape["scope"] != SCOPE or tape["pins"] != proof_pins():
        raise ValueError("Changed stage-74 receipt or proof sources")
    bins = [tuple(map(Q, row)) for row in tape["bins"]]
    edge = Q(0)
    if len(bins) != 16:
        raise ValueError("Changed raw-ratio cover count")
    for lo, hi, *_ in bins:
        if lo != edge or hi <= lo:
            raise ValueError("Incomplete closed raw-ratio cover")
        edge = hi
    if edge != CEILING:
        raise ValueError("Changed raw-ratio cover endpoint")
    return tape["stage"], bins


def replay(stage, bins):
    ctx.prec = 128
    with patch.object(prior.c, "F1", FIRST):
        data = prepare(stage)
    with (patch.object(prior.c, "angular_bonus", wide_angular),
          patch.object(prior, "MARGIN", MARGIN)):
        margin = prior.compare(data, *AMPLITUDE, PANELS, bins)
    print("Fixed .788 stage74 wide-angular comparison", *AMPLITUDE,
          "raw bins", len(bins), "directed minimum margin", margin, flush=True)


authenticate = compiler(gain.predecessor.verify, "<live .788 wide-angular stage74>", {
    gain.earlier.block: (
        "                if not REUSE_PREFIX:\n"
        "                    gain.dispatch(state,tape,pool,workers)"
    ),
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "        if stage_index==26:\n            raise CheckpointReached": "",
    "        stage_index+=1": (
        "        stage_index+=1\n"
        "        if stage_index==STAGE:\n"
        '            state={key:stage[key] for key in interval.STATE_FIELDS} | {"bank":captured["bank"],'
        '"spectrum":captured["spectrum"]}\n'
        "            if state!=FIXTURE:\n"
        "                raise ValueError('The live stage74 state differs from the terminal fixture')\n"
        "            if not REUSE_PREFIX:\n"
        "                angular_replay.verify_joint_angular(pool)\n"
        "            replay(state,BINS)\n"
        "            raise CheckpointReached"
    ),
    "if consumed!=[record[0] for record in SCOPES]:": "if tuple(consumed)!=gain.STAGES:",
    "        mean_cap.floor.certify_pointwise()\n"
    "        mean_cap.floor.certify_gains()\n"
    "        interval.polynomial.polynomial.main()": (
        "        if not REUSE_PREFIX:\n"
        "            mean_cap.floor.certify_pointwise()\n"
        "            mean_cap.floor.certify_gains()\n"
        "            interval.polynomial.polynomial.main()"
    ),
    "high.singleton.stage_limit(28)": "high.singleton.stage_limit(STAGE+2)",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Authenticated live .788 stage74 wide-angular comparison",
})
authenticate.__globals__.update(RATE=RATE, RESERVE=RESERVE, STAGE=STAGE, gain=gain, replay=replay,
                                angular_replay=prior.c.angular_replay)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--fixed-only", action="store_true",
                      help="replay only the pinned terminal estimate")
    mode.add_argument("--reuse-proved-prefix", action="store_true",
                      help="rebuild and match live states using the pinned upstream proofs")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one support worker")
    fixture, bins = read_receipt()
    if args.fixed_only:
        replay(fixture, bins)
        return
    receipt = json.loads(lzma.decompress(gain.RECEIPT.read_bytes()))
    records = receipt["records"]
    if (receipt["source_sha256"] != gain.proof_pins()
            or tuple(row["stage_index"] for row in records) != gain.STAGES
            or tuple(Q(row["gain"]) for row in records) != gain.GAINS):
        raise ValueError("Changed canonical .788 eleven-gain prefix")
    with patch.dict(authenticate.__globals__, FIXTURE=fixture, BINS=bins,
                    REUSE_PREFIX=args.reuse_proved_prefix):
        authenticate(records, args.workers)


if __name__ == "__main__":
    main()
