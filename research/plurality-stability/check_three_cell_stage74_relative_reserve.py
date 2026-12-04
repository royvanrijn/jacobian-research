"""Verify the complete relative reserve at the pinned Stage 74 endpoint.

The default combines the established zero-reserve terminal bounds with
reserved tilted resolvents. Replay modes recompute terminal quadratures.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
import json
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_stage74_feature_cover as feature
import check_three_cell_stage74_modal_transfer as transfer
import check_three_cell_stage74_c16_contiguous as contiguous
import check_three_cell_stage74_wide_angular_extension as extension
import check_three_cell_two_anchor_curvature as flat


stage74 = transfer.stage74
raw66 = transfer.raw
stage66 = transfer.stage66
EPSILON = Q(1, 200000)


@dataclass
class Reserved:
    state: dict
    data: tuple
    norm: arb
    raw_old: arb
    raw_new: arb
    extra_fee: arb
    charge: arb


def forward(state, zero_prepare, first_gain, ceiling, original, reserve):
    with patch.object(stage66, "F1", first_gain):
        data = zero_prepare(state)
    ex,sq,r=data[:3]
    eps=ex(reserve)
    row0=original.coeffs()
    row=list(map(stage66.mode.proof.a_row,state["bank"]["row"]))
    lb=[(c-b).lower() for c,b in zip(row,row0,strict=True)]
    row_floor=(lb[0]+sum(10**i*min(arb(0),j) for i,j in enumerate(lb[1:],1))).lower()
    if not row_floor>0:
        raise ValueError(f"Live row does not enclose the initial flat row: {row_floor}")
    cap=1+ex(Q(state["squared_ratio_upper"]))
    raw=[]
    fees=[]
    for e in (arb(0),eps):
        x,*_,gap=stage66.full_resolvent(r,state,arb(7)/2,reserve=e,panels=1400)
        s,*_,gap2=stage66.tilt_two_resolvent(r,state,arb(3),reserve=e,panels=1400)
        if not (x>0 and s>0 and gap>0 and gap2>0):
            raise ValueError("No directed reserved tilt resolvent")
        raw.append(x.upper())
        fees.append((sq(r)*s.upper()/(32*arb.pi()**2)).upper())
    if not raw[1] < ex(ceiling):
        raise ValueError("Previously priced raw cover insufficient at positive reserve")
    extra_fee=max(arb(0),(fees[1]-fees[0]).upper())
    overhead=(eps*cap+extra_fee).upper()
    print("Forward low branch", first_gain, "row difference", row_floor,
          "norm ratio", cap, "reserve raw", raw[1], "tilt fee increase",extra_fee,
          "normalized reserve charge",overhead,flush=True)
    return Reserved(state,data,cap,raw[0],raw[1],extra_fee,overhead)


def transfer_modes(older, newer):
    with patch.object(stage66.mode.signed,"RESERVE",Q(0)):
        _, (phi66,_), _, _ = stage66.mode.metric(older.state)
    ex,sq,_,delta,raw_cost,g74,_,phi74,_,growth,C,floor,*_=newer.data
    if not raw_cost+C*sq(ex(stage74.AMPLITUDE[0]))*ex(stage74.CEILING)<floor:
        raise ValueError("First-tilt positivity at modal transfer")
    charge=delta*sq(ex(Q(41,100)))-growth-newer.charge
    if not charge>0:
        raise ValueError("Reserved modal transfer residual ceiling")
    P=stage66.mode.proof
    tt=list(map(P.a_row,newer.state["spectrum"]["tt"]))
    uu=list(map(P.a_row,newer.state["spectrum"]["uu"]))
    ww=P.a_row(newer.state["spectrum"]["ww"])
    difference=phi66-phi74
    norm=transfer.inner(difference,difference,tt,uu,ww)
    cross=1+transfer.inner(difference,g74,tt,uu,ww)
    if not norm>0:
        raise ValueError("No verified nonzero modal difference")
    ratio=(abs(cross)+ex(Q(41,100))*norm.sqrt()).upper()
    if not ratio<ex(Q(997,1000)):
        raise ValueError("Modal transfer misses Stage 66 upper amplitude")
    print("Reserved modal transfer margin",charge,"A66/A74 <=",ratio,flush=True)
    return charge, ratio


def replays(older,newer,receipt_bins,raw_tape):
    # These are the previously recorded zero-reserve terminal comparisons.
    # Deductions from their proven margins pay all new positive-reserve charges.
    stage66.replay(older.state)
    raw66.replay(older.state,raw_tape)
    stage74.replay(newer.state,receipt_bins)
    extension.main()
    contiguous.improvement.centered_remainder_bound()
    contiguous.replay(newer.state,receipt_bins)


def verify_endpoint(reserve, *, replay_low=False, replay_high=False):
    if not 0 < reserve <= EPSILON:
        raise ValueError("The live fixtures retain at most 1/200000 reserve")
    p66,p74=transfer.read_states()
    _,receipt_bins=stage74.read_receipt()
    tape=json.loads(raw66.RECEIPT.read_text())
    if tape["scope"]!=raw66.SCOPE or tape["pins"]!=raw66.proof_pins():
        raise ValueError("Changed original Stage 66 raw-bin receipt")
    _,_,row=flat.initial_row_data(stage74.RATE,stage74.RATE)
    if not (10*stage74.RATE>=7 and flat.flat.flat_row_lower(arb(7))>arb(11)/25):
        raise ValueError("The exterior normalizations do not agree")
    older=forward(p66,raw66.prepare,stage66.F1,raw66.RAW_MAX,row,reserve)
    newer=forward(p74,stage74.prepare,stage74.FIRST,stage74.CEILING,row,reserve)
    ex,sq,r=older.data[:3]
    alpha=r/(2*arb.pi())
    extra_raw=alpha*older.data[10]*sq(ex(stage66.TARGET))*older.raw_new*max(
        arb(0),(older.raw_new-older.raw_old).upper())
    ledger=[
        ("Stage 66 unbinned",stage66.GAP,older.charge+extra_raw),
        ("Stage 66 raw bins",raw66.MARGIN,older.charge),
        ("Stage 74 base",stage74.MARGIN,newer.charge),
        ("Stage 74 extension",extension.MARGIN,newer.charge),
        ("Stage 74 contiguous",contiguous.MINIMUM_MARGIN,newer.charge),
    ]
    if not (stage66.TARGET==Q(raw66.SCOPE[-2]) and Q(raw66.SCOPE[-1])==stage74.AMPLITUDE[0]
            and stage74.AMPLITUDE[1]==extension.AMPLITUDE[0]
            and extension.AMPLITUDE[1]==contiguous.AMPLITUDE_EDGES[0]
            and contiguous.AMPLITUDE_EDGES[-1]==Q(12,125)):
        raise ValueError("Unjoined low amplitude scopes")
    print("Extra old continuum raw cap charge",extra_raw,flush=True)
    for name,old,penalty in ledger:
        margin=(ex(old)-penalty).lower()
        if not margin>ex(Q(7,2000000)):
            raise ValueError(f"No residual margin for {name}: {margin}")
        print(name,"old margin >",old,"reserved residual margin >",margin,flush=True)
    transfer_modes(older, newer)
    if replay_low:
        replays(older, newer, receipt_bins, tape)

    maxi = Q(newer.state["amplitude_bound"])
    if maxi != Q(2552619, 10000000):
        raise ValueError("Unexpected Stage 74 amplitude cap")
    original_upper = -ex(Q(139, 10**7))
    cap = (original_upper+newer.charge*sq(ex(maxi))).upper()
    if not cap < 0:
        raise ValueError("The high comparison did not retain the reserve")
    print("High reserve bound from the established cover", cap, flush=True)

    if replay_high:
        data = list(newer.data)
        data[9] += newer.extra_fee
        with patch.object(stage74, "prepare", return_value=tuple(data)):
            oracle = feature.Oracle(120, 600)
        receipts = feature.read_receipts(feature.RECEIPT)["cover"]
        scopes = []
        maximum = arb(-1)
        for spec in receipts:
            scope, upper = oracle.verify(spec)
            cap = (upper+ex(reserve)*newer.norm*sq(ex(scope[1]))).upper()
            if not cap < 0:
                raise ValueError(f"Unverified high reserve in {scope}: {cap}")
            maximum = max(maximum, cap)
            scopes.append(scope)
        if feature.uncovered_cells(scopes, maxi):
            raise ValueError("Incomplete high-amplitude reserve cover")
        print("High reserve replay", len(scopes), "cells, largest upper", maximum, flush=True)

    print("Complete Stage 74 relative reserve", reserve, flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay-low", action="store_true",
                        help="rerun the established fixed-state low terminal comparisons")
    parser.add_argument("--replay-high", action="store_true",
                        help="recompute the signed-feature cover with the reserved tilt budget")
    args = parser.parse_args()
    ctx.prec = 128
    verify_endpoint(EPSILON, replay_low=args.replay_low, replay_high=args.replay_high)


if __name__ == "__main__":
    main()
