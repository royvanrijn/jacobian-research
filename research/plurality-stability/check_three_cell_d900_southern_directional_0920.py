"""Directional half-ellipsoid comparisons using the frozen price bank."""
import argparse
import json
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from flint import ctx
from check_three_cell_d900_angular_rank_one_0920 import ROOT,angular_row_mass,price_intercept
from check_three_cell_angular_radial_rank_cap import verify_rank_cap
from check_three_cell_d900_joint_moment_0920 import R
from check_three_cell_d900_positive_corridor_0920 import (
    angular_difference,angular_features,angular_metric,beta,diff,qvalue,radial_difference,rational_up,
)
from check_three_cell_d900_rank_ray_0920 import template_centers
from check_three_cell_d900_positive_radial_residual_0920 import means
from check_three_cell_d900_positive_ray_high_0920 import load_xz
from check_three_cell_d900_positive_upper_right_0920 import law_head
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from check_three_cell_d900_shared_price_residual import high_price_inputs
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_prices import enclose
from three_cell_radial_angular_rank_probe import make_rank_probe

DELTA=Q("1e-7")
SCOPES={
 "south":(".208",".229",".106",".114"),
 "east":(".227",".229",".106",".114"),
 "full":(".208",".229",".106",".125"),
 "top":(".227",".229",".124",".125"),
}


def phase_head(price,diagonal,centers,perm=(0,1,2)):
    phase=tuple(Q(q[j],SCALE)for q in price["phase_price"]for j in perm)
    ratios=diagonal[6:]
    centers=tuple(centers[3*i+j]for i in range(2)for j in perm)
    refined=tuple(enclose(s)+2*enclose(1-b)*x for s,b,x in zip(phase[6:],ratios,centers,strict=True))
    constant=-sum(enclose(1-b)*x*x for b,x in zip(ratios,centers,strict=True))
    eta=tuple(tuple(Q(row[j],SCALE)for j in perm)for row in price["price"]["eta"])
    slope=tuple(enclose(row[i]-row[i+1])for row in eta for i in range(2))
    theta=tuple(tuple(map(Q,u))for u in price["theta"])
    return theta,diagonal,(*slope,*map(enclose,phase[:6]),*refined),enclose(Q(price["intercept"]))+constant


def oriented(price,perm):
    p=dict(price)
    p["template"]=[list(row[j]for j in perm)for row in price["template"]]
    p["phase_price"]=[list(row[j]for j in perm)for row in price["phase_price"]]
    d=dict(price["price"])
    for k in ("eta",):
        d[k]=[list(row[j]for j in perm)for row in d[k]]
    d["balance"]=list(d["balance"][j]for j in perm)
    d["probes"]=[[list(row[j]for j in perm)for row in table]for table in d["probes"]]
    p["price"]=d
    return p


def local(price,head):
    theta,diag,slope,c=price
    f=c+sum(enclose(a)*b for a,b in zip(head,slope,strict=True))+qvalue(head,theta,diag)
    other,current=(beta(head[j:j+2])for j in (0,2))
    a=tuple(slope[i+2]+2*enclose(theta[0][1]*(other[i]-other[i+1])
                                  +theta[1][1]*(current[i]-current[i+1]))for i in range(2))
    directional=(*a,*(g+2*enclose(w*x)for g,w,x in zip(slope[4:],diag,head[4:],strict=True)))
    return f,directional


def inner_inverse(a,b,params):
    theta,diag=params[:2]
    u,v=a[:2]; x,y=b[:2]
    value=(u*x+v*y+(u+v)*(x+y))/enclose(3*theta[1][1])
    return value+sum(g*h/enclose(w)for g,h,w in zip(a[2:],b[2:],diag,strict=True))



def at_corner(params,h,normal,mu):
    assert mu>=0
    f,g=local(params,h)
    n=tuple(map(enclose,normal))
    residual=tuple(a-enclose(mu)*b for a,b in zip(g,n,strict=True))
    dual=inner_inverse(residual,residual,params).sqrt().upper()
    return (f+enclose(mu*DELTA)).upper(),dual


def single_bound(params,scope,center,normal,multipliers,r2):
    ax,bx,ay,by=map(Q,scope)
    rows=[at_corner(params,(x,y,*center),normal,mu)
          for (x,y),mu in zip(product((ax,bx),(ay,by)),multipliers,strict=True)]
    q=enclose(r2)
    return max((f+q+q.sqrt()*g).upper()for f,g in rows)


def corridor(p,q,P,Q1,c0,c1,z0,z1,normal,mult):
    for k in ("rate","c","tail","theta","edges","resolution"):
        if k=="resolution":
            assert tuple(p[k][2:])==tuple(q[k][2:])==(198,186,18)
        else:
            assert p[k]==q[k]
    theta,diag=P[:2]
    assert (theta,diag)==Q1[:2]
    gram=(radial_difference(p,q)+sum(angular_difference(p,q))).lower()
    assert gram>=0
    e0=tuple(map(Q,z0));e1=tuple(map(Q,z1))
    result=[]
    dl=tuple(b-a for a,b in zip(P[2],Q1[2],strict=True))
    for (k,l),(u,v) in zip(product((0,1),(2,3)),mult,strict=True):
        A=(e0[k],e0[l],*c0)
        B=(e1[k],e1[l],*c1)
        f0,g0=at_corner(P,A,normal,u)
        f1,g1=at_corner(Q1,B,normal,v)
        dx=tuple(b-a for a,b in zip(A,B,strict=True))
        K=(-qvalue(dx,theta,diag)-sum(g*enclose(x)for g,x in zip(dl,dx,strict=True))-gram).upper()
        result.append((f0,f1,g0,g1,K))
    return result,gram

def piecewise(rows,schedule):
    result=None
    for f0,f1,g0,g1,K in rows:
        a,b,c,d,k=map(rational_up,(f0,f1,g0,g1,K))
        for (x,r),(y,s)in zip(schedule[:-1],schedule[1:],strict=True):
            slope=(s-r)/(y-x)
            intercept=r-slope*x
            coeff0=a+intercept**2+intercept*c
            coeff1=b-a+k+2*intercept*slope+intercept*(d-c)+slope*c
            coeff2=-k+slope*slope+slope*(d-c)
            points=[x,y]
            if coeff2<0 and x<-coeff1/(2*coeff2)<y:
                points.append(-coeff1/(2*coeff2))
            candidate=max(coeff0+coeff1*z+coeff2*z*z for z in points)
            result=candidate if result is None else max(result,candidate)
    return result

def qtail(v,theta,diag):
    u,w=v[:2]
    return enclose(2*theta[1][1])*(u*u+w*w-u*w)+sum(enclose(q)*x*x for q,x in zip(diag,v[2:],strict=True))


def attained_witness(left,right,c,truth,diagonal):
    # Reuse the reference-moment verifier with exactly rescaled numerators.
    den=left["denominator"]
    substitute={**left,"denominator":48,
        "law":[[[w,[Q(48*k,den)for k in u]]for w,u in panel]for panel in left["law"]]}
    h0,h1=law_head(substitute),law_head(right)
    assert left["edges"]==right["edges"]==c["edges"]
    edges=tuple(map(Q,right["edges"]))
    s0,s1=means(left),means(right)
    g=tuple(tuple(map(Q,u))for u in c["template"])
    radial=[radial_difference(dict(c,template=x),dict(c,template=y))
            for x,y in ((s1,g),(s0,g),(s0,s1))]
    total=radial.copy()
    for m in (1,2):
        x0=angular_features(left,m)
        x1=angular_features(right,m)
        g1=tuple(tuple(enclose(Q(x,SCALE))for x in row)for row in c["price"]["probes"][m-1])
        for i,(x,y) in enumerate(((x1,g1),(x0,g1),(x0,x1))):
            total[i]+=angular_metric(edges,diff(x,y),m)

    theta=tuple(tuple(map(Q,line))for line in c["theta"])
    center=tuple(map(Q,truth["center"]))
    right_center=tuple(map(Q,c["head_center"][2:]))
    normal=tuple(map(Q,truth["normal"]))
    packet=json.loads((ROOT/"three_cell_d900_observer_head_gate_0920.json").read_text())
    plane=[Q(0)]*16
    for k,j in packet["query"]["ineq_multipliers"]:
        assert 0<=k<32 and j>0
        plane[k%16]+=Q(-j if k<16 else j,2**34)
    cap=Q(packet["support_cap"])+Q(packet["threshold"])
    corner=tuple(map(Q,load_xz("three_cell_d900_positive_corner_prices_0920.json.xz")[0]["head_center"][2:]))

    t=Q(1,32)
    h=tuple(enclose(1-t)*a+enclose(t)*b for a,b in zip(h0,h1,strict=True))
    assert enclose(Q(".208"))<h[0]<enclose(Q(".229"))
    assert enclose(Q(".106"))<h[1]<enclose(Q(".114")+t*Q(".011"))
    assert enclose(Q(".209"))<h[0] and h[1]<enclose(Q(".124"))
    assert h[2]>0 and h[3]<enclose(Q(".14")) and enclose(Q(5,9))*h[2]-h[3]<enclose(Q(".230"))
    current=tuple((1-t)*a+t*b for a,b in zip(center,right_center,strict=True))
    shift=tuple(a-enclose(b)for a,b in zip(h[2:],current,strict=True))
    r2=(Q(".030")*(1-t)+Q(".067")*t)**2
    distance=qtail(shift,theta,diagonal)
    guard=sum(enclose(a)*b for a,b in zip(normal,shift,strict=True))
    assert distance<enclose(Q("2e-15"))<enclose(r2)
    assert guard<0 and guard<enclose(DELTA)
    plane_margin=sum(enclose(a)*b for a,b in zip(plane,h,strict=True))-enclose(cap)
    assert plane_margin<enclose(Q("-.23"))
    for name,triples in (("radial",radial),("joint",total)):
        B0,B1,L=triples
        assert B0>0
        fraction=(enclose(t)*B0+enclose(1-t)*(B0+B1-L)/2)/B0
        assert fraction<0
        print(name,"exact mixture old projection fraction",float(fraction.upper()),flush=True)
    old_dist=qtail(tuple(a-enclose(b)for a,b in zip(h[2:],right_center,strict=True)),theta,diagonal)
    assert old_dist>enclose(Q(".00547"))>enclose(Q(".00459"))
    legacy_s=(-h[1]+enclose(Q(".124")))/enclose(Q(".018"))
    u=tuple(a-enclose(b)for a,b in zip(h[2:],corner,strict=True))
    d=tuple(enclose(b-a)for a,b in zip(corner,right_center,strict=True))
    coef=(qtail(u,theta,diagonal),
          qtail(tuple(a-b for a,b in zip(u,d,strict=True)),theta,diagonal)-qtail(u,theta,diagonal)-qtail(d,theta,diagonal),
          qtail(d,theta,diagonal))
    a,b,d=[-rational_up(-x)for x in coef]
    lower=max(Q(0),-rational_up(-legacy_s))
    assert d>0 and lower<=1
    arg=max(lower,min(Q(1),-b/(2*d)))
    prev=a+b*arg+d*arg**2
    assert prev>Q(".00515")>Q(".0029")
    print("attained width-law test", "distance²",float(distance.upper()),"guard",float(guard.upper()),
          "older right distance²",float(old_dist.lower()),"old broad corridor lower",float(prev),
          "old observer gate margin",float(plane_margin.upper()),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=Path(__file__).resolve().parent
    parser.add_argument("--full-prices",action="store_true")
    args=parser.parse_args()
    packet=json.loads((source/"three_cell_d900_southern_directional_0920.json").read_text())
    prices=high_price_inputs()
    assert all(Q(p["rate"])==R and tuple(p["resolution"][2:])==(198,186,18)for p in prices)
    ctx.prec=500
    entries=json.loads((ROOT/"three_cell_angular_radial_rank_one.json").read_text())
    with ctx.workprec(900):
        for row in entries:
            if Q(row["rate"])==R:
                verify_rank_cap(row)
    co=[]
    edges=tuple(map(Q,prices[0]["edges"]))
    assert all(tuple(map(Q,p["edges"]))==edges for p in prices)
    for m in (1,2):
        x=make_rank_probe(R,186,m,angular_row_mass(R,186,m),edges)
        co.extend((x.alpha,)*3)
    diagonal=tuple(co)+tuple(map(Q,(".804",".804",".804",".799",".799",".799")))
    replayed=set()
    target_specs=(("south","full",4,(0,1,2),8,".00100",((0,".030"),(1,".067")),
                   ".0007500008","-.0004063"),
                  ("east","top",6,(0,2,1),9,".00230",((0,".046"),("1/2",".038"),(1,".072")),
                   ".0026483899","-.0003053"))
    for name,final,i,perm,j,r2,schedule,floor,cap in target_specs:
        low=packet[name];data=packet[name+"-"+final]
        assert i==low["price"] and list(perm)==low["perm"] and j==data["other_price"]
        for index in (i,j):
            if args.full_prices and index not in replayed:
                p=prices[index]
                price_intercept(p,tuple(p["resolution"]))
                replayed.add(index)
        c0=tuple(map(Q,low["center"]))
        p=oriented(prices[i],perm);q=prices[j]
        P=phase_head(prices[i],diagonal,template_centers(prices[i]),perm)
        Q1=phase_head(q,diagonal,template_centers(q))
        n=tuple(map(Q,low["normal"]))
        mu=tuple(tuple(map(Q,row))for row in data["multipliers"])
        assert len(c0)==len(n)==14 and len(mu)==4 and all(len(row)==2 for row in mu)
        initial=single_bound(P,SCOPES[name],c0,n,[a for a,_ in mu],Q(r2))
        assert initial<enclose(Q("-.000200"))
        first_surplus=verify_d900_piecewise_chord(Q(".0010090"),Q(".000200"))
        print(name,"static half-ellipsoid r²",r2,".920 upper",float(initial),
              "chord surplus",float(first_surplus),flush=True)
        c1=tuple(map(Q,q["head_center"][2:]))
        values,gram=corridor(p,q,P,Q1,c0,c1,SCOPES[name],SCOPES[final],n,mu)
        upper=piecewise(values,tuple((Q(z),Q(r))for z,r in schedule))
        assert gram>enclose(Q(floor))
        assert upper<Q(cap)<Q("-.000300")
        surplus=verify_d900_piecewise_chord(Q(".000607"),Q(".000300"))
        print(name,"to",final,"radius schedule",schedule,"Gram lower",float(gram),
              "directed .920 upper",float(upper),"strict chord surplus",float(surplus),flush=True)
    attained_witness(packet["law"],load_xz("three_cell_d900_positive_upper_right_0920.json.xz")["law"],
                     prices[8],packet["south"],diagonal)

if __name__=="__main__":
    main()
