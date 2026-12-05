"""Verify the continuous D900 inner comparison from .888 to .890."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb,arb_mat,ctx
from check_three_cell_d900_inner_0888 import INPUT as LEFT_INPUT, probe, enclose, sharp_rows, sharp_gram, probe_vector, positive_pivots, verify_annular_gram
from check_three_cell_scaled_hermite_chord import simplex_terms

INPUT = Path(__file__).with_name("three_cell_d900_inner_0890.json")
L = Q(".888")
R = Q(".890")
BALL = Q(".006")
PROBE = Q(".9")


def verify_scalar(direction,lower,upper,c,tau,tail=None):
    assert 0<lower<=upper<1 and 0<c<1 and 0<tau<1
    row=sharp_rows(lower,fine=True)
    gram,error=sharp_gram(row,upper,len(direction))
    budget=error.upper() if tail is None else enclose(tail)
    assert error <= budget < enclose(c)
    v=probe_vector(direction,len(direction),upper,PROBE)
    precision=arb_mat([[int(i==j) for j in range(len(direction))]
                        for i in range(len(direction))])-enclose(tau)*v*v.transpose()
    positive_pivots(precision)
    positive_pivots((enclose(c)-budget)*precision.inv()-gram)
    return row


def verify_ball(job):
    import check_three_cell_radial_angular_price_inner as inner

    direction,data=job
    inner.configure_comparison(group_diagonal=True,common_contrasts=True)
    ctx.prec=300
    lo,hi,tail=map(Q,(data["row_rate"],data["upper_rate"],data["tail"]))
    c,tau=map(Q,(data["witness"]["c"],data["witness"]["tau"]))
    row=verify_scalar(direction,lo,hi,c,tau,tail)
    assert Q(data["radius"])==BALL and L<=lo<hi<=R
    inner.configure_width_grid(data["width"],Q(7,200),diagonal_degrees=56)
    inner.load_case(lo,hi,data["witness"],probe=(direction,PROBE),radial_row=row,signed_remainder=True)
    intervals=[]
    for a,b,reserve in (tuple(map(Q, panel)) for panel in data["panels"]):
        assert lo<=a<b<=hi and reserve>0
        value=inner.run_test(enclose(a),enclose(b),enclose(BALL),data["density"])
        assert value < -enclose(reserve),(a,b,value)
        intervals.append((a,b))
    return intervals


def verify_point(job):
    import check_three_cell_radial_angular_price_inner as inner

    direction,data=job
    inner.configure_comparison(group_diagonal=True,moment_arcs=data.get("moment_arcs",0))
    ctx.prec=384
    witness=data["witness"]
    schedule=[(Q(u,100)**2,Q(c)) for u,c in witness["schedule"]]
    tau=Q(witness["tau"])
    vector=probe_vector(direction,len(direction),R,PROBE)
    verify_annular_gram(R,len(direction),vector,tau,schedule,Q(data["tail"]),True)
    inner.configure_width_grid(data["width"],Q(7,200),diagonal_degrees=56)
    row=sharp_rows(R,fine=True)
    inner.load_case(R,R,witness,probe=(direction,PROBE),radial_row=row,signed_remainder=True)
    a,b=map(Q,data["bounds"])
    reserve=Q(data["reserve"])
    assert BALL<=a<b and reserve>0
    value=inner.run_test(enclose(R),enclose(R),enclose(b),data["density"],enclose(a))
    assert value < -enclose(reserve),(a,b,value)
    return a,b,reserve


def curvature(r, radius, c, tau, row, cut=Q("7.25")):
    pi=arb.pi()
    weights=(9/(8*pi),9/(16*pi*pi),9/(64*pi))
    loss=((3*pi/8).sqrt(),arb(3).sqrt()/2,(3*pi).sqrt()/8)
    t=enclose(cut)
    rtail=2*arb(2).sqrt()/3*t.gamma_upper(enclose(Q(3,2)))
    ttail=2*(1+t)*(-t).exp()/3
    budget=enclose(tau/(1-c)*radius**2)
    result=arb(0)
    for j in range(64):
        rate=enclose(L+(r-L)*j/64).union(enclose(L+(r-L)*(j+1)/64))
        powers=(9*rate,4*rate**2,rate**3)
        f1,f2,f3=(x*y for x,y in zip(powers,loss,strict=True))
        ratio=arb(0)
        for lower,upper,diag,origin in row:
            if lower>=cut: break
            cap=cut if upper is None else min(upper,cut)
            core=enclose(max(Q(0),4-2*lower))
            if origin:
                v=arb(2).sqrt()*(f1+f2*enclose(cap/2).sqrt()+f3*core)/diag
            else:
                R=enclose(2*cap).sqrt()
                v=(f1*R+f2*enclose(cap)+f3*core*R)/diag
            ratio=max(ratio,v.upper())
        delta=ratio*budget+f1*rtail+f2*ttail
        value,slope,second=simplex_terms(rate)
        Q0=(rate**2*second-7*rate*slope+16*value-sum(x*y for x,y in zip(powers,weights,strict=True))+delta)/rate**4
        result=max(result,Q0.upper())
    return result



def covered(lo,hi,intervals):
    reached=lo
    for a,b in sorted(intervals):
        if a<=reached<b:
            reached=b
    assert reached>=hi,(lo,hi,reached)


def verify_chord(point,data,direction):
    ctx.prec=300
    c,tau=map(Q,(data["radial"]["c"],data["radial"]["tau"]))
    row=verify_scalar(direction,L,R,c,tau)
    width=(enclose(R)/enclose(L)).log()
    reference=json.loads(LEFT_INPUT.read_text())
    assert [".88775",".888",".0228"] in reference["ball"]["panels"]
    left_inputs=[[".006",".008",".0228"]]+[
        p["bounds"]+[p["reserve"]] for p in reference["endpoint"]["cells"]
    ]
    assert left_inputs==data["left_reserves"]
    old=[tuple(map(Q,p)) for p in left_inputs]
    end=Q(data["radius"])
    def paid(prices,a,b):
        return max(s*a*a for lo,hi,s in prices if lo<=a<b<=hi)
    cuts=sorted({BALL,end}|{p for u,v,_ in old+point for p in (u,v) if BALL<p<end})
    surplus=arb(1)
    for a,b in zip(cuts[:-1],cuts[1:],strict=True):
        debit=curvature(R,b,c,tau,row)*width**2/2
        reserve=(enclose(paid(old,a,b)/L**4).sqrt()+enclose(paid(point,a,b)/R**4).sqrt())**2
        gap=(reserve-debit).lower()
        assert gap>0,(a,b,gap)
        surplus=min(surplus,gap)
    print("D900 continuous",L,R,end,"logarithmic chord reserve",surplus,flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=5)
    args=parser.parse_args()
    data=json.loads(INPUT.read_text())
    direction=probe()
    assert tuple(map(Q,data["rate_interval"]))==(L,R)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        balls=list(pool.map(verify_ball,[(direction,item) for item in data["ball"]]))
        covered(L,R,[ab for block in balls for ab in block])
        print("D900 .006 ball",L,R,"rate panels",sum(map(len,balls)),flush=True)
        points=list(pool.map(verify_point,[(direction,item) for item in data["point"]]))
    verify_chord(points,data,direction)

if __name__=="__main__":
    main()
