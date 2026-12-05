"""Replay the directed .892 D900 point comparison through norm .020."""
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
RADIUS=Q(".020")
PROBE=Q(".9")


def evaluate(record):
    ctx.prec=384
    direction=probe()
    witness=record["witness"]
    lower,upper=map(Q,record["bounds"])
    contrast=record.get("grouped_contrasts",False)
    arcs=record.get("moment_arcs",0)
    inner.configure_comparison(group_diagonal=contrast or arcs>0,
                               common_contrasts=contrast,moment_arcs=arcs)
    inner.configure_width_grid(record["width"],Q(7,200),diagonal_degrees=56)
    tau=Q(witness["tau"])
    tail=Q(record["tail"])
    if lower==0:
        floor=Q(record["row_rate"])
        row=verify_scalar(direction,floor,RATE,Q(witness["c"]),tau,tail)
        cap=None
    else:
        floor=RATE
        row=sharp_rows(floor,fine=True)
        schedule=[(Q(u,100)**2,Q(c)) for u,c in witness["schedule"]]
        verify_annular_gram(RATE,len(direction),probe_vector(direction,len(direction),RATE,PROBE),
                            tau,schedule,tail,True)
        cap=enclose(lower)
    inner.load_case(floor,RATE,witness,probe=(direction,PROBE),radial_row=row,signed_remainder=True)
    value=inner.run_test(enclose(RATE),enclose(RATE),enclose(upper),record["density"],cap)
    assert value < -enclose(Q(record["reserve"])),(lower,upper,value)
    return lower,upper,Q(record["reserve"])


def verify_inner_join(point):
    from flint import arb
    left=Q(".890")
    data=json.loads(LEFT_INPUT.read_text())
    left_prices=[
        (Q(0), Q(item["radius"]), Q(reserve))
        for item in data["ball"] for a,b,reserve in item["panels"]
        if Q(a)<=left<=Q(b)
    ]
    left_prices.extend(
        (Q(item["bounds"][0]),Q(item["bounds"][1]),Q(item["reserve"]))
        for item in data["point"]
    )
    debit=verify_chord_constants(RATE)
    u_left,u_right=noise(left),noise(RATE)
    end=RADIUS
    cuts=sorted({Q(0),end}|{p for a,b,_ in left_prices+point for p in (a,b) if Q(0)<p<end})
    minimum=arb(1)
    for lower,upper in zip(cuts[:-1],cuts[1:],strict=True):
        a=max(reserve for lo,hi,reserve in left_prices if lo<=lower<upper<=hi)
        b=max(reserve for lo,hi,reserve in point if lo<=lower<upper<=hi)
        paid=((u_left*enclose(a)).sqrt()+(u_right*enclose(b)).sqrt())**2
        surplus=(paid-debit).lower()
        assert surplus>0,(lower,upper,surplus)
        minimum=min(minimum,surplus)
    print("relative u chord joins .890–.892 through norm .020",
          "scaled surplus",minimum,flush=True)
    verify_larger_norm_targets(left_prices,debit,u_left,u_right)


def verify_larger_norm_targets(left_prices,debit,u_left,u_right):
    """Check sufficient right reserves for extending the inner radius."""
    begin,end=RADIUS,Q(".0259")
    exceptional=(Q(".02425"),Q(".02505"))
    edges=sorted({begin,end,*exceptional}|
                 {x for lo,hi,_ in left_prices for x in (lo,hi) if begin<x<end})
    for lower,upper in zip(edges[:-1],edges[1:],strict=True):
        left=max(v for lo,hi,v in left_prices if lo<=lower<upper<=hi)
        right=Q(".0001") if exceptional[0]<=lower<upper<=exceptional[1] else Q(0)
        paid=((u_left*enclose(left)).sqrt()+(u_right*enclose(right)).sqrt())**2
        assert paid>debit,(lower,upper,paid,debit)
    print("Any strict .892 point reserve suffices from .020 to .0259",
          "except [.02425,.02505] where .0001 relative reserve suffices",flush=True)


if __name__=="__main__":
    data=json.loads(DATA.read_text())
    assert Q(data["rate"])==RATE and Q(data["radius"])==RADIUS
    with ProcessPoolExecutor(max_workers=4) as pool:
        points=list(pool.map(evaluate,[data["ball"],*data["point"]]))
    verify_inner_join(points)
