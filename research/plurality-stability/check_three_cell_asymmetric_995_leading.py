
"""Directed extension of the .995 tail comparison to three leading-width directions."""
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, ctx

from check_three_cell_aligned_gain_upper_995 import aligned_head
from check_three_cell_asymmetric_995_tail import interval, tiered_tail_charge

GROUPS = ((105, 111), (111, 120), (120, 147))
LO, CENTRE, HI = map(Q, (".994988", ".995", ".9950016"))
MAX_AMP = Q(".000586")


def split_profile(survival, widths, groups):
    h_max = Q(0)
    distance = Q(0)
    boundaries = [survival[0]]
    leading = []
    for j, (left,right,width) in enumerate(zip(survival[:-1], survival[1:], widths, strict=True)):
        if not any(start <= j < stop for start, stop in groups):
            boundaries.append(right)
            leading.append(width)
            continue
        step = (left-right)/4
        direction = (widths[j+1]-widths[j-1])/16
        moves = tuple(k*direction for k in (-3,-1,1,3))
        assert sum(moves)==0
        boundaries.extend(left-k*step for k in range(1,5))
        leading.extend(width+move for move in moves)
        distance += 2*step*sum(map(abs,moves))
        h_max = max(h_max, *map(abs,moves))
    assert h_max < MAX_AMP
    assert len(leading)==len(boundaries)-1
    assert all(0 <= width <= Q(".356") for width in leading)
    assert sum((a-b)*width for a,b,width in zip(boundaries[:-1],boundaries[1:],leading,strict=True))==Q(1,3)
    return tuple(boundaries),tuple(leading),distance


def tail_exp(c, tilt):
    """The integrated upper weight when one specified endpoint is in the tail."""
    u=interval(HI); dl=interval(1-LO**2)
    a=interval(tilt); cap=interval(c)
    A=(1-a)/dl; B=(1-u*u*cap*cap/a)/dl
    radial_cut=(arb(4)/3).log()
    assert A>0 and B>0
    return (-(1-a)*radial_cut/dl).exp()/(dl*A*B)


def main():
    ctx.prec=120
    data=json.loads(Path(__file__).with_name("three_cell_signed_two_mode_no_go_995.json").read_text())
    survival=tuple(map(Q,data["survival"]))
    widths=tuple(map(Q,data["single_label_mass"]))
    assert len(widths)==158 and len(survival)==159
    assert survival[0]==1 and survival[-1]==0
    assert all(a>b for a,b in zip(survival,survival[1:]))
    assert sum((a-b)*width for a,b,width in zip(survival[:-1],survival[1:],widths,strict=True))==Q(1,3)
    assert all(0 <= width <= Q(".356") for width in widths)
    assert all(width >= Q(".330") for width in widths[105:147])
    assert survival[105]==Q(3,4)
    assert -interval(survival[147]).log() < 2

    pi=arb.pi()
    u=interval(HI); du=1-u*u
    score_derivative=2*(2/pi).sqrt()/du.sqrt()+4*u/(arb(1).exp()*du)
    assert score_derivative<170
    span=interval(max(CENTRE-LO,HI-CENTRE))

    radial_factor=tail_exp(Q(".52"), Q(".36"))
    assert ((interval(Q(".330")-MAX_AMP))*pi).cos()<interval(Q(".52"))
    assert ((interval(1-Q(".356")-MAX_AMP))*pi).cos()<interval(Q(".52"))
    directional_curvature=3*interval(MAX_AMP**2)*radial_factor
    assert directional_curvature < interval(Q("1e-14"))

    centre=interval(CENTRE)
    base,base_tail=aligned_head(centre,4100,240,survival,widths)
    base_upper=(base+base_tail).upper()
    for block in GROUPS:
        bounds,values,mass=split_profile(survival,widths,(block,))
        head,_=aligned_head(centre,4100,240,bounds,values)
        variation=(head.lower()-base_upper)-170*span*interval(mass)-directional_curvature/2
        assert variation > interval(Q("3.5e-8"))
        print("rows",block,"signed derivative lower",variation.lower(),flush=True)

    # The forward perturbation surpasses the lower bound certified in the core replay.
    bounds,values,_=split_profile(survival,widths,GROUPS)
    head,tail=aligned_head(centre,4100,240,bounds,values)
    assert head>interval(Q("7.6575e-5"))
    assert head+tail<interval(Q("7.6579e-5"))
    print("positive leading perturbation aligned excess",head.lower(),(head+tail).upper(),flush=True)

    # Absorb the positive curvature term for the opposite leading perturbation.
    assert 30*MAX_AMP<Q(".018")
    assert ((interval(Q(".330")-Q(".018")))*pi).cos()<interval(Q(".57"))
    leading_quadratic=interval(MAX_AMP**2)*tail_exp(Q(".57"),Q(".45"))
    assert 30*leading_quadratic < interval(Q("3.5e-8"))
    print("leading quadratic coefficient",leading_quadratic.upper(),flush=True)
    # This is the unchanged spectator term used by the earlier comparison.
    tiered_tail_charge(interval(LO),interval(HI),survival)


def check_wide():
    ctx.prec=120
    data=json.loads(Path(__file__).with_name("three_cell_signed_two_mode_no_go_995.json").read_text())
    survival=tuple(map(Q,data["survival"]))
    widths=tuple(map(Q,data["single_label_mass"]))
    lo,hi=Q(".99488"),Q(".995016")
    l,u=interval(lo),interval(hi)
    centre=interval(CENTRE)
    dl,du=1-l*l,1-u*u
    d=1-centre*centre
    pi=arb.pi()
    second=8/du+8*u*(2/pi).sqrt()/du**(arb(3)/2)+(8*u*u+4*(1+u*u)/arb(1).exp())/(du*du)
    assert second<125000
    simplex_curvature=3/(2*pi*pi)*(1/du+pi*u/(du*du.sqrt())
                                  +pi*u/(8*(1-u*u/4)**(arb(3)/2)))
    assert simplex_curvature<500
    R=-interval(survival[105]).log()

    def tail_exp(c,a):
        c,a=interval(Q(c)),interval(Q(a))
        A=(1-a)/dl;B=(1-u*u*c*c/a)/dl
        assert A>0 and B>0
        return (-A*R).exp()/(dl*A*B)
    curvature=3*interval(MAX_AMP**2)*tail_exp(".52",".36")
    lead_cost=interval(MAX_AMP**2)*tail_exp(".57",".45")
    assert lead_cost<interval(Q("4.186e-15"))
    total=arb(0)
    endpoint_records=[]
    for r in (l,u):
        base,tail=aligned_head(r,4100,240,survival,widths)
        total_base=(base+tail).upper()
        data=[]
        for block in GROUPS:
            a,b,m=split_profile(survival,widths,(block,))
            head,_=aligned_head(r,4100,240,a,b)
            diff=head.lower()-total_base
            data.append((diff,m))
        endpoint_records.append((total_base,data))
    base_l, data_l=endpoint_records[0]
    base_u, data_u=endpoint_records[1]
    margins=[]
    for (left,m),(right,n) in zip(data_l,data_u,strict=True):
        assert m==n
        low=min(left.lower(),right.lower())-125000*interval(m*(hi-lo)**2)/8-curvature/2
        print("direction full band",low.lower(),flush=True)
        assert low>30*lead_cost
        margins.append(low-30*lead_cost)
    credit=10*sum(margins)
    base_995, tail_995=aligned_head(centre,4100,240,survival,widths)
    base_995=(base_995+tail_995).upper()
    base_l=max(base_l,base_995)+interval(Q(500,8)*(CENTRE-lo)**2)
    base_u=max(base_u,base_995)+interval(Q(500,8)*(hi-CENTRE)**2)
    # Copy of the unchanged tier integral, now on the wider band.
    bounds=(arb(0),-interval(survival[105]).log(),-interval(survival[147]).log(),None)
    wf=tuple(map(interval,map(Q,(".335",".3225",".322"))))
    amp=tuple(map(interval,map(Q,("0",".212",".278"))))
    spec=arb(0)
    def integ(i,c):
        lo,hi=bounds[i:i+2]
        return ((-c*lo).exp() - ((-c*hi).exp() if hi is not None else arb(0)))/c
    for (i,j),raw in zip(((1,0),(1,1),(2,0),(2,1),(2,2)), (".049",".765",".137",".775",".957"), strict=True):
        a=interval(Q(raw))
        c=(pi*(wf[i]+wf[j]-amp[i]-amp[j])).cos()
        A=(1-a)/dl;B=(1-u*u*c*c/a)/dl
        assert A>0 and B>0
        spec += (1 if i==j else 2)*(amp[i]+amp[j])**2*integ(i,A)*integ(j,B)/(2*du)
    assert spec<interval(Q("8.30e-8"))
    assert credit>interval(Q("4.799e-6"))
    print("spec bound",spec.upper(),"credit",credit.lower(),flush=True)
    J=interval(Q(76523,10**9))
    left=l/centre*(d/dl)**2*(-2*R*(1/(1+l)-1/(1+centre))).exp()*J
    E=15+8*centre*R**3*arb(-15).exp()/(9*d*d*J)
    right=(-E*d/centre*(u/du-centre/d)).exp()*J
    print("left margin",(left-base_l-spec+credit).lower(),"right margin",(right-base_u-spec+credit).lower(),flush=True)
    assert min((left-base_l-spec+credit).lower(),(right-base_u-spec+credit).lower())>interval(Q("5e-7"))

    def reverse_ten():
        p=[survival[0]];x=[]
        for j,(s,t,q) in enumerate(zip(survival[:-1],survival[1:],widths,strict=True)):
            if not any(a<=j<b for a,b in GROUPS):
                p.append(t); x.append(q); continue
            h = -10*(widths[j+1]-widths[j-1])/16
            p.extend(s-k*(s-t)/4 for k in range(1,5))
            x.extend(q+k*h for k in (-3,-1,1,3))
        assert sum((a-b)*z for a,b,z in zip(p[:-1],p[1:],x,strict=True))==Q(1,3)
        return tuple(p),tuple(x)
    p,x=reverse_ten()
    rate_points=(lo,(lo+CENTRE)/2,CENTRE,hi)
    heads=[]
    for rr in rate_points:
        hh,_=aligned_head(interval(rr),4100,240,p,x)
        heads.append(hh.lower())
    assert (2/(arb(1).exp()*u*(1-u)))**2<25000
    margin=min((min(a,b)-interval(3125*(rr-r0)**2)).lower()
                 for rr,r0,a,b in zip(rate_points[1:],rate_points[:-1],heads[1:],heads[:-1],strict=True))
    print("reverse ten uniform aligned excess",margin,flush=True)
    assert margin>interval(Q("7.35e-6"))

if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wide", action="store_true", help="Replay the wider band with leading coefficients at least ten.")
    args = parser.parse_args()
    if args.wide:
        check_wide()
    else:
        main()
