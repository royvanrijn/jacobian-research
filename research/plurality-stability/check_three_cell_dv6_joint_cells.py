"""Verify the wider DV6 amplitude cells from exact projected halfspaces."""
import argparse
import json
from fractions import Fraction
from functools import partial
from multiprocessing import Pool
from pathlib import Path

from flint import arb

from check_three_cell_dv6_projected_net import run
from three_cell_dv6_projection_polytope import DIRECTIONS, ceil_ball, projected_norm2

HERE = Path(__file__).parent
LOW_PRICES = HERE / "three_cell_dv6_low_amplitude_prices.json"
PROJECTION = HERE / "three_cell_dv6_projected_net_inputs.json"
RATES = ("197/250", "797/1000", "4/5", "801/1000")
LEVELS = tuple(Fraction(s) for s in ("193/200", "99/100", "39/40", "99/100"))
CENTER = Fraction(3,10)
M_SECOND = Fraction(2071,10)
C_SECOND = Fraction(1443,25)
LOW_RATE = ("31999/40000", "32001/40000")
LOW_CELLS = (
    ("17/100", "3/20", "23/125"),
    ("1/5", "23/125", "21/100"),
    ("11/50", "21/100", "47/200"),
    ("1/4", "47/200", "27/100"),
)


def rat(value):
    v=Fraction(value)
    return arb(v.numerator)/v.denominator


def relative_matrix(q2):
    return Fraction(7,10)+Fraction(3,10)*Fraction(251,250)**2*q2


def convex_amplitude_bound(penalty, integral, center, left, right):
    assert integral >= 0 and penalty >= 0
    return max(penalty*a/center+integral*center/a for a in (left,right))


def chord_max(low, high, coefficient, left, right):
    """Max of the endpoint chord plus coefficient*t*(1-t) on a subinterval."""
    assert coefficient>0 and 0<=left<=right<=1
    t=max(left,min(right,(high-low+coefficient)/(2*coefficient)))
    return low+(high-low)*t+coefficient*t*(1-t)


def verify_wide(rec, directions, physical_caps):
    """Check all r in [.788,.801] and actual moment amplitude in [.255,.345]."""
    den=rec["den"]
    assert {(d["theta"],d["phi"]) for d in directions}==DIRECTIONS
    cap={k:Fraction(m)*Fraction(2)**e for k,(m,e) in physical_caps.items()}
    worst=Fraction(0)
    count=0
    for i,(l,r) in enumerate(zip(RATES[:-1],RATES[1:],strict=True)):
        h=Fraction(r)-Fraction(l)
        for rate_part in range(4):
            tlo,thi=Fraction(rate_part,4),Fraction(rate_part+1,4)
            # Four fractional panels include 1/2 as a boundary.
            k=h*h/2*max(tlo*(1-tlo),thi*(1-thi))
            for a_part in range(9):
                alo=Fraction(51+2*a_part,200)
                ahi=alo+Fraction(1,100)
                bounds={}
                for direction in directions:
                    theta,phi=direction["theta"],direction["phi"]
                    lm=Fraction(direction["lambda_num"],den)
                    # ||Pv|| < 6/5 on the projected unit sphere; K=48
                    # has the same positive second-derivative budget.
                    cproj=(Fraction(6,5)*M_SECOND/CENTER+
                           lm*C_SECOND/CENTER**2)
                    I=chord_max(cap[l,theta,phi],cap[r,theta,phi],
                                cproj*h*h/2,tlo,thi)
                    bounds[theta,phi]=rat(convex_amplitude_bound(lm,I,CENTER,alo,ahi))
                q2,_=projected_norm2(rec,bounds)
                mid=(alo+ahi)/2
                E=Fraction(2,125)
                # The test amplitude may be any number up to CENTER.
                assert mid > M_SECOND*k
                a0=min(CENTER,(mid**2+E*CENTER**2+C_SECOND*k)/(mid-M_SECOND*k))
                amplitude_charge=max((a/a0-1)**2 for a in (alo,ahi))
                matrix_level=max(LEVELS[i]+t*(LEVELS[i+1]-LEVELS[i]) for t in (tlo,thi))
                upper=(matrix_level*relative_matrix(q2)+amplitude_charge+
                       E*((CENTER/a0)**2-1)+k*(2*M_SECOND/a0+C_SECOND/a0**2))
                worst=max(worst,upper)
                assert upper < Fraction(999,1000), (
                    l,r,tlo,thi,alo,ahi,float(upper)
                )
                count+=1
    print("wider cells",count,"matrix bound",rat(worst).upper(),flush=True)
    return worst


def lower_support(row, base):
    a=row["alpha"]
    upper=run({**base,**row},LOW_RATE,(a,a),288,2400,48,False)
    return a,row["theta"],row["phi"],ceil_ball(upper*2**42)


def check_lower_support(projection, rows, workers):
    assert len(rows)==len(LOW_CELLS)*len(DIRECTIONS)
    assert {(d["alpha"],d["theta"],d["phi"]) for d in rows}=={
        (a,*direction) for a,_,_ in LOW_CELLS for direction in DIRECTIONS
    }
    assert all(type(d["lambda_num"]) is int and d["lambda_num"]>=0 and
               len(d["xi"])==3 and all(type(x) is int for x in d["xi"])
               for d in rows)
    picked={(row["alpha"],row["theta"],row["phi"]):row for row in rows}
    upper={}
    with Pool(workers) as pool:
        for i,(a,th,ph,u) in enumerate(
            pool.imap_unordered(partial(lower_support,base=projection),rows),1
        ):
            upper[a,th,ph]=Fraction(u,2**42)
            if i%47==0:
                print("low-amplitude supports",i,flush=True)
    worst=Fraction(0)
    for ac,a0,a1 in LOW_CELLS:
        center,lo,hi=map(Fraction,(ac,a0,a1))
        caps={}
        for d in DIRECTIONS:
            key=(ac,*d)
            lm=Fraction(picked[key]["lambda_num"],projection["den"])
            caps[d]=rat(convex_amplitude_bound(lm,upper[key]-lm,center,lo,hi))
        q2,vertices=projected_norm2(projection,caps)
        # Test amplitude is actual amplitude plus the fixed offset.
        amin=lo+Fraction(11,1000)
        charge=(lo/amin-1)**2
        inflation=Fraction(11213,10**6)*((CENTER/amin)**2-1)
        rate_charge=(2*Fraction(661,50)/amin+Fraction(22,5)/amin**2)/40000
        cost=Fraction(39,40)*relative_matrix(q2)+charge+inflation+rate_charge
        assert cost < Fraction(998,1000)
        worst=max(worst,cost)
        print("low amplitude",lo,hi,"vertices",vertices,
              "projection",rat(q2).sqrt().upper(),"bound",rat(cost).upper(),flush=True)
    return worst


def replay_wide(workers):
    from check_three_cell_dv6_matched_psd import ROWS, verify
    from check_three_cell_dv6_rate_chord import evaluate, replay_anchor_prices

    moment,cost_up,_=evaluate(RATES[0],RATES[-1])
    assert moment<rat(M_SECOND) and cost_up<rat(C_SECOND)
    for rate,level in zip(RATES,LEVELS,strict=True):
        rows=(HERE / "three_cell_dv6_matched_psd_788_rows.json.xz"
              if rate == RATES[0] else ROWS)
        result=verify(rows=rows,workers=workers,exact_rate=rate,norm=str(level))
        assert result["rate"]==rate and result["interpolation"]<rat("2/125")
    projection,directions,prices=replay_anchor_prices(workers)
    return verify_wide(projection,directions,prices)



def replay_at_082(workers):
    from check_three_cell_dv6_matched_psd import verify
    from check_three_cell_dv6_matrix_transport import derivative_components
    from check_three_cell_dv6_rate_chord import anchor_price

    rate="41/50"
    M,C=Fraction("15.21"),Fraction("4.85")
    window=Fraction(1,20000)
    rate_box=rat(Fraction(rate)-window).union(rat(Fraction(rate)+window))
    moment,positive,negative=derivative_components(rate_box,224)
    assert moment<rat(M) and positive<rat(C) and negative<rat(C)

    comparison=verify(rows=HERE/"three_cell_dv6_matched_psd_82_rows.json.xz",
                      exact_rate=rate,kappa="94/125",gamma_trivial="0",
                      gamma_standard="249/1000",workers=workers)
    assert comparison["rate"]==rate and comparison["count"]==912
    rec=json.loads(PROJECTION.read_text())
    directions=rec.pop("supports")
    assert len(directions)==len(DIRECTIONS)
    assert {(d["theta"],d["phi"]) for d in directions}==DIRECTIONS
    tasks=[(rate,{**rec,**d}) for d in directions]
    with Pool(workers) as pool:
        caps={(theta,phi):Fraction(m)*Fraction(2)**e for _,theta,phi,m,e in
              pool.imap_unordered(anchor_price,tasks)}

    for h,radial_window in ((Fraction(3,100),Fraction(0)),(Fraction(1,50),window)):
        bounds={}
        for d in directions:
            i=d["theta"],d["phi"]
            penalty=Fraction(d["lambda_num"],rec["den"])
            cost_extra=radial_window*(Fraction(6,5)*M/CENTER+penalty*C/CENTER**2)
            bounds[i]=rat(convex_amplitude_bound(penalty,caps[i]+cost_extra,
                                                 CENTER,CENTER-h,CENTER+h))
        # The label-common sector needs no projected square in this matrix proof.
        q2,vertices=projected_norm2(rec,bounds,(0,1,1))
        value=(Fraction(94,125)+Fraction(249,1000)*q2+
               radial_window*(2*M/CENTER+C/CENTER**2))
        gap=1-(h/CENTER)**2-value
        assert gap>Fraction(7,100000)
        print("0.82 window",radial_window,"amplitude radius",h,
              "vertices",vertices,"support upper",rat(value).upper(),
              "gap",rat(gap).lower(),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--scope",choices=("all","wide","low","anchor82"),default="all")
    args=parser.parse_args()
    if args.scope in ("all","wide"):
        replay_wide(args.workers)
    if args.scope in ("all","anchor82"):
        replay_at_082(args.workers)
    if args.scope in ("all","low"):
        from check_three_cell_dv6_matrix_transport import derivative_components
        m,up,down=derivative_components()
        assert m<rat("661/50") and up<rat("22/5") and down<rat("22/5")
        check_lower_support(json.loads(PROJECTION.read_text()),
                            json.loads(LOW_PRICES.read_text()),args.workers)


if __name__=="__main__":
    main()
