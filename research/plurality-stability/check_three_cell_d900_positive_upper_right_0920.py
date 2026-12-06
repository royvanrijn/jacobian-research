"""Verify the positive-low ellipsoids around the upper-right reference head."""
import argparse
import json
import lzma
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path

from flint import arb,arb_mat,ctx
from check_three_cell_d900_angular_rank_one_0920 import angular_row_mass,price_intercept
from check_three_cell_d900_joint_moment_0920 import N,R,affine,directions
from check_three_cell_d900_positive_corner_0920 import phases
from check_three_cell_d900_single_price_obstruction_0920 import head,head_edges
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_prices import enclose,positive_pivots
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from check_three_cell_sharp_angular_diagonal import sharp_gram,sharp_rows
from three_cell_radial_angular_rank_probe import make_rank_probe

SCOPES={
    "full": ((".208",".229",".106",".125"),".000607",".000300"),
    "upper right": ((".227",".229",".124",".125"),".001030",".000100"),
}


@cache
def verified_radial_row(c,tail_cap,theta):
    # The radial price integral sets 350-bit precision. Use that exact
    # lower row in the positive operator. Its template's constant cost
    # was computed at 780 bits and dominates the lower-row cost.
    with ctx.workprec(350):
        integration_row=tuple(sharp_rows(R,True))
    with ctx.workprec(780):
        template_row=sharp_rows(R,True)
        for low,high in zip(integration_row,template_row,strict=True):
            left,right,d,origin=low
            assert (left,right,origin)==(high[0],high[1],high[3])
            if not origin:
                assert d<=high[2]
        G,tail=sharp_gram(integration_row,R,N)
        assert tail<enclose(tail_cap)<enclose(c)
        probes=arb_mat([[enclose(col[j]/R**(j+1)) for col in directions()] for j in range(N)])
        T=arb_mat([[enclose(q) for q in row] for row in theta])
        positive_pivots(T)
        identity=arb_mat([[int(i==j) for j in range(N)] for i in range(N)])
        positive_pivots(enclose(c-tail_cap)*G.inv()-identity+probes*T*probes.transpose())
    return integration_row


def law_head(data):
    edges=tuple(map(Q,data["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    width=data["denominator"]
    rings=tuple(tuple((Q(w),tuple(Q(x,width)for x in p))for w,p in ring)
                for ring in data["law"])
    assert width==48 and len(rings)==len(edges)-1
    assert all(sum(w for w,_ in ring)==1 for ring in rings)
    assert all(w>0 and len(p)==3 and min(p)>=0 and sum(p)==1 for ring in rings for w,p in ring)
    mu=tuple(tuple(sum(w*p[i]for w,p in ring)for i in range(3))for ring in rings)
    masses=[a-b for a,b in zip(edges,edges[1:])]
    assert all(sum(a*b for a,b in zip(masses,col,strict=True))==Q(1,3)
               for col in zip(*mu,strict=True))
    physical=head(mu,head_edges(edges))

    angular,ranked=[],[]
    d=enclose(1-R*R)
    t=[-enclose(e).log()/d for e in edges[:-1]]
    for m in (1,2):
        weights=[arb(0)for _ in t]
        s=2*d/(m*arb.pi())**2
        for n in range(m,187,2):
            a=1+arb(n)/2
            g=a.gamma()
            coefficient=s*enclose(R**n)*g**2/(factorial((n-m)//2)*factorial((n+m)//2))
            terms=[u.gamma_upper(a)/g for u in t]+[arb(0)]
            weights=[v+coefficient*(a-b)for v,a,b in zip(weights,terms[:-1],terms[1:],strict=True)]
        mass=sum(weights)
        assert mass.overlaps(angular_row_mass(R,186,m))
        probe=make_rank_probe(R,186,m,mass,edges)
        base=(arb(m)/3).sin_pi()
        chi=[a-probe.center_coefficient*b for a,b in zip(probe.masses,weights,strict=True)]
        for i in range(3):
            values=tuple(sum(enclose(w)*((m*enclose(p[i])).sin_pi()-base)for w,p in ring)
                         for ring in rings)
            angular.append(sum(a*b for a,b in zip(weights,values,strict=True))/mass.sqrt())
            ranked.append(sum(a*b for a,b in zip(chi,values,strict=True)))
    return (*physical,*angular,*ranked)


def tail_ellipsoid_upper(packet, domain, radius2, phase_data=None):
    center=tuple(map(Q,packet["head_center"]))
    theta=tuple(tuple(map(Q,x))for x in packet["theta"])
    x,y=center[2:4]
    beta=(x,y-x,-y)
    diagonal,linear,const=phases(packet) if phase_data is None else phase_data
    eta=tuple(Q(q,SCALE)for q in packet["price"]["eta"][1])
    gradient=tuple(g+2*enclose(a*c)for a,g,c in zip(diagonal,linear,center[4:],strict=True))
    phase_base=const+sum(enclose(a*c*c)+g*enclose(c)
                         for a,g,c in zip(diagonal,linear,center[4:],strict=True))
    ang_metric=sum(g*g/enclose(a)for a,g in zip(diagonal,gradient,strict=True))
    bounds=[]
    for u,v in product(domain[:2],domain[2:]):
        z=(u,v-u,-v)
        a,b=tuple(eta[i]-eta[i+1]+2*theta[0][1]*(z[i]-z[i+1])
                  +2*theta[1][1]*(beta[i]-beta[i+1])for i in range(2))
        rad_metric=(a*a+b*b+(a+b)**2)/(3*theta[1][1])
        radial=affine(((z,beta),),packet["price"],theta)
        base=(phase_base+enclose(Q(packet["intercept"])+radial)).upper()
        factor=(ang_metric+enclose(rad_metric)).sqrt().upper()
        bounds.append((base,factor))
    q=enclose(radius2)
    upper=max((base+q+q.sqrt()*factor).upper()for base,factor in bounds)
    return upper

def check(packet,reference=None):
    ctx.prec=500
    assert Q(packet["rate"])==R and packet["resolution"][3]==186
    terms,left,right=SCOPES[packet["first_scope_name"]]
    domain=tuple(map(Q,terms))
    assert domain==tuple(map(Q,packet["first_scope"]))
    assert domain[0]>Q(".0259")
    center=tuple(map(Q,packet["head_center"]))
    radius2=Q(packet["ellipsoid"])
    assert radius2>0 and len(center)==16
    x,y=center[2:4]
    beta=(x,y-x,-y)
    theta=tuple(tuple(map(Q,u))for u in packet["theta"])
    assert theta[0][1]==theta[1][0] and theta[0][0]>0
    assert theta[0][0]*theta[1][1]>theta[0][1]**2
    verified_radial_row(Q(packet["c"]),Q(packet["tail"]),theta)

    phase_data=phases(packet)
    diagonal,_,_=phase_data
    if reference is not None:
        for i,(l,u) in enumerate((domain[:2],domain[2:])):
            assert enclose(l)<reference[i]<enclose(u)
        assert reference[2]>0 and reference[3]<enclose(Q(".14"))
        assert enclose(Q(5,9))*reference[2]-reference[3]<enclose(Q(".230"))
        a,b=tuple(p-enclose(c)for p,c in zip(reference[2:4],center[2:4],strict=True))
        err=enclose(2*theta[1][1])*(a*a-a*b+b*b)
        err+=sum(enclose(w)*(p-enclose(c))**2 for w,p,c in zip(diagonal,reference[4:],center[4:],strict=True))
        assert err<enclose(Q("1e-14"))<enclose(radius2)
        print("exact finite-law squared radius upper",float(err.upper()),flush=True)
    upper=tail_ellipsoid_upper(packet,domain,radius2,phase_data)
    print(packet["first_scope_name"],"tail radius squared",str(radius2),
          "right gain upper",float(upper),flush=True)
    assert upper<enclose(-Q(right))
    assert upper<enclose(Q(packet["comparison_cap"]))
    surplus=verify_d900_piecewise_chord(Q(left),Q(right))
    print("scaled same-profile join surplus",float(surplus),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=Path(__file__).resolve().parent
    parser.add_argument("--input",type=Path,default=source/"three_cell_d900_positive_upper_right_0920.json.xz")
    parser.add_argument("--full-price",action="store_true")
    args=parser.parse_args()
    with lzma.open(args.input,"rt")as stream:
        packet=json.load(stream)
    ctx.prec=500
    reference=law_head(packet["law"])
    for row in packet["prices"]:
        if args.full_price:
            price_intercept(row,tuple(row["resolution"]))
        check(row,reference)

if __name__=="__main__":
    main()
