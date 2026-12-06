"""Directed interpolation of two matched radial-angular prices."""
import argparse
import json
import lzma
import sys
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from math import factorial

if sys.path[0]=="/dev/shm":
    sys.path.pop(0)
from flint import arb,arb_mat,ctx
from check_three_cell_d900_joint_moment_0920 import N,R,directions
from check_three_cell_d900_positive_corner_0920 import phases
from check_three_cell_d900_angular_rank_one_0920 import ROOT,price_intercept
from check_three_cell_d900_positive_radial_residual_0920 import common_steps,means,weighted_mass
from check_three_cell_d900_positive_upper_right_0920 import law_head,verified_radial_row
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from three_cell_radial_angular_rank_probe import make_rank_probe

F=ROOT


def read(path):
    with lzma.open(F/path,"rt") as f:
        return json.load(f)


def radial_difference(p,q):
    ce=Q(p["c"])-Q(p["tail"])
    theta=tuple(tuple(map(Q,u))for u in p["theta"])
    rows=verified_radial_row(Q(p["c"]),Q(p["tail"]),theta)
    epochs=[tuple(map(Q,d["edges"]))for d in (p,q)]
    templates=[tuple(tuple(map(Q,u))for u in d["template"])for d in (p,q)]
    edges,u=common_steps(*epochs,*templates)
    masses=[a-b for a,b in zip(edges,edges[1:])]
    assert all(sum(x)==0 for x in u)
    assert all(sum(m*x[i] for m,x in zip(masses,u,strict=True))==0 for i in range(3))
    knots=[-enclose(e).log()for e in edges[:-1]]
    weighted=arb(0)
    for (a,b),v in zip(zip(knots,knots[1:]+[None],strict=True),u,strict=True):
        norm=sum(x*x for x in v)
        if norm:
            for lo,hi,d,origin in rows:
                w=weighted_mass(a,b,enclose(lo),None if hi is None else enclose(hi),origin)
                weighted+=w*d*enclose(norm)
    ends=[]
    for e,t in zip(edges[:-1],knots,strict=True):
        z=laguerre_values(t,N)
        ends.append(tuple(enclose(e)*(z[j-1]-z[j])for j in range(1,N+1)))
    ends.append((arb(0),)*N)
    moments=arb_mat([[sum(enclose(v[i])*(b[j]-a[j])
                     for a,b,v in zip(ends[:-1],ends[1:],u,strict=True))
                     for j in range(N)]for i in range(3)])
    ordinary=sum(enclose(R**(2*(j+1)))*moments[i,j]**2 for i in range(3)for j in range(N))
    probes=moments*arb_mat([[enclose(col[j])for col in directions()]for j in range(N)])
    T=arb_mat([[enclose(a)for a in row]for row in theta])
    cross=probes*T*probes.transpose()
    return enclose(ce)*weighted-ordinary+sum(cross[i,i]for i in range(3))


def angular_difference(p,q,limit=186,degrees=18):
    edges0,edges1=(tuple(map(Q,d["edges"]))for d in (p,q))
    edges=tuple(sorted(set(edges0+edges1),reverse=True))
    d=1-R*R
    times=[-enclose(e).log()/enclose(d)for e in edges[:-1]]
    moments=[]
    for n in range(1,limit+1):
        a=1+arb(n)/2
        g=a.gamma()
        endpoints=[t.gamma_upper(a)/g for t in times]+[arb(0)]
        weights=[x-y for x,y in zip(endpoints[:-1],endpoints[1:],strict=True)]
        moments.append((weights,2*enclose(d*R**n)*g*g))
    totals=[]
    for m in range(1,degrees+1):
        a0,a1=(tuple(tuple(Q(x,SCALE)for x in row)for row in d["price"]["probes"][m-1])for d in (p,q))
        e,u=common_steps(edges0,edges1,a0,a1)
        assert e==edges
        sq=[enclose(sum(q*q for q in v))for v in u]
        u=tuple(tuple(map(enclose,v))for v in u)
        col=tuple(zip(*u,strict=True))
        row_mass=[arb(0)for _ in u]
        energy=arb(0)
        scale=1/(m*arb.pi())**2
        for n in range(m,limit+1,2):
            weights,lead=moments[n-1]
            coefficient=scale*lead/(factorial((n-m)//2)*factorial((n+m)//2))
            row_mass=[a+coefficient*b for a,b in zip(row_mass,weights,strict=True)]
            energy-=coefficient*sum(sum(a*b for a,b in zip(weights,v,strict=True))**2 for v in col)
        mass=sum(row_mass)
        second=sum(a*b for a,b in zip(row_mass,sq,strict=True))
        energy+=second
        if m<=2:
            assert limit==186
            rank=make_rank_probe(R,limit,m,mass,edges)
            variance=second-sum(sum(a*b for a,b in zip(row_mass,v,strict=True))**2 for v in col)/mass
            probe=[a-rank.center_coefficient*b for a,b in zip(rank.masses,row_mass,strict=True)]
            squares=sum(sum(a*b for a,b in zip(probe,v,strict=True))**2 for v in col)
            energy-=enclose(rank.alpha)*variance
            energy+=enclose(Q(".804") if m==1 else Q(".799"))*squares
        totals.append(max(arb(0),energy.lower()))
    return totals


def params(price,rec):
    diag,linear,k=rec
    theta=tuple(tuple(map(Q,u))for u in price["theta"])
    eta=tuple(tuple(Q(x,SCALE)for x in row)for row in price["price"]["eta"])
    slope=tuple(enclose(row[i]-row[i+1])for row in eta for i in range(2))+linear
    return theta,diag,slope,enclose(Q(price["intercept"]))+k


def beta(h):
    x,y=h
    return x,y-x,-y


def qvalue(h,theta,diag):
    a=tuple(beta(h[j:j+2])for j in (0,2))
    return sum(enclose(t*sum(b*c for b,c in zip(x,y,strict=True)))
               for x,ts in zip(a,theta,strict=True)for t,y in zip(ts,a,strict=True)) + sum(
                    enclose(d*x*x)for d,x in zip(diag,h[4:],strict=True))


def endpoint(h,price):
    theta,diag,slope,const=price
    f=const+sum(enclose(x)*g for x,g in zip(h,slope,strict=True))+qvalue(h,theta,diag)
    other,current=(beta(h[j:j+2])for j in (0,2))
    a,b=tuple(slope[i+2]+2*enclose(theta[0][1]*(other[i]-other[i+1])
                                  +theta[1][1]*(current[i]-current[i+1]))for i in range(2))
    t=(a*a+b*b+(a+b)**2)/enclose(3*theta[1][1])
    t+=sum((g+2*enclose(w*x))**2/enclose(w)for g,w,x in zip(slope[4:],diag,h[4:],strict=True))
    return f.upper(),t.sqrt().upper()


def rational_up(x):
    return Q(int((x*10**12).upper().ceil().unique_fmpz())+1,10**12)


def uniform(data,r2):
    r=enclose(r2).sqrt().upper()
    result=None
    for f0,f1,g0,g1,k in data:
        a0,a1=(rational_up(f+r*g)+r2 for f,g in ((f0,g0),(f1,g1)))
        k=rational_up(k)
        opt=max(a0,a1)
        if k>0:
            s=min(Q(1),max(Q(0),(a1-a0+k)/(2*k)))
            opt=max(opt,(1-s)*a0+s*a1+s*(1-s)*k)
        result=opt if result is None else max(opt,result)
    return result


def couples(p,q,intervals0,intervals1):
    for d in (p,q):
        assert Q(d["rate"])==R and tuple(d["resolution"][2:])==(198,186,18)
    for k in ("rate","c","tail","theta","edges"):
        assert p[k]==q[k]
    phase0,phase1=phases(p),phases(q)
    par0,par1=params(p,phase0),params(q,phase1)
    theta,diag,l0,_=par0
    assert (theta,diag)==par1[:2]
    dl=tuple(b-a for a,b in zip(l0,par1[2],strict=True))
    c0,c1=(tuple(map(Q,d["head_center"][2:]))for d in (p,q))
    rad=radial_difference(p,q).lower()
    angles=angular_difference(p,q)
    gain=(rad+sum(angles)).lower()
    assert gain>=0
    total=tuple(tuple(map(Q,u))for u in (intervals0,intervals1))
    records=[]
    for i,j in product((0,1),(2,3)):
        a,b=((domain[i],domain[j],*c)for domain,c in zip(total,(c0,c1),strict=True))
        dx=tuple(v-u for u,v in zip(a,b,strict=True))
        f0,g0=endpoint(a,par0)
        f1,g1=endpoint(b,par1)
        curv=(-qvalue(dx,theta,diag)-sum(g*enclose(x)for g,x in zip(dl,dx,strict=True))-gain).upper()
        records.append((f0,f1,g0,g1,curv))
    return records,par0,par1,rad,angles,gain


def geometric_witness(par, p, q):
    theta,diag=par[:2]
    lower,upper=(tuple(map(Q,d["head_center"][2:]))for d in (p,q))
    diff=tuple(b-a for a,b in zip(lower,upper,strict=True))
    t=Q(1,4)
    moved=tuple(a+(t-Q(7,10))*b for a,b in zip(lower,diff,strict=True))
    phase=(Q(".213"),Q(".1245"),*moved)
    transverse=qvalue((Q(0),Q(0),*(Q(7,10)*d for d in diff)),theta,diag)
    from_right=qvalue((Q(0),Q(0),*((1-t+Q(7,10))*d for d in diff)),theta,diag)
    assert transverse<enclose(Q(".0034"))
    assert from_right>enclose(Q(".0143"))>enclose(Q(".0129"))
    assert Q(".208")+t*Q(".019")<phase[0]<Q(".209")+t*Q(".020")
    assert Q(".209")<phase[0]<Q(".227") and Q(".124")<phase[1]<Q(".125")
    x2,y2=phase[2:4]
    assert x2>0 and y2<Q(".14") and Q(5,9)*x2-y2<Q(".230")
    print("geometric witness at interpolation fraction 1/4",
          "transverse norm squared",float(transverse.upper()),
          "distance squared from upper-right center",float(from_right.lower()),flush=True)


def angular_features(law,m):
    r=arb(m)
    base=(r/3).sin_pi()
    width=law["denominator"]
    return tuple(tuple(
        sum(enclose(Q(weight))*((r*enclose(Q(p[i],width))).sin_pi()-base)
            for weight,p in panel) for i in range(3)) for panel in law["law"])


def angular_metric(edges,u,m,polar=186):
    d=1-R*R
    times=[-enclose(e).log()/enclose(d)for e in edges[:-1]]
    col=tuple(zip(*u,strict=True))
    second=[sum(a*a for a in v)for v in u]
    tail=2*enclose((1+R)*R**(polar+1))/(m*arb.pi())**2
    tail*=sum(max(abs(a).upper()**2 for a in v)for v in col)
    mass=[arb(0)for _ in u]
    energy=arb(0)
    coeff=2*enclose(d)/(m*arb.pi())**2
    for n in range(m,polar+1,2):
        shape=1+arb(n)/2
        g=shape.gamma()
        endpoints=[z.gamma_upper(shape)/g for z in times]+[arb(0)]
        weights=[a-b for a,b in zip(endpoints[:-1],endpoints[1:],strict=True)]
        leading=coeff*enclose(R**n)*g*g/(factorial((n-m)//2)*factorial((n+m)//2))
        mass=[a+leading*b for a,b in zip(mass,weights,strict=True)]
        energy-=leading*sum(sum(a*b for a,b in zip(v,weights,strict=True))**2 for v in col)
    T=sum(mass)
    probe=make_rank_probe(R,polar,m,T,edges)
    weighted=[a-probe.center_coefficient*b for a,b in zip(probe.masses,mass,strict=True)]
    D=sum(a*b for a,b in zip(mass,second,strict=True))
    variance=D-sum(sum(a*b for a,b in zip(mass,v,strict=True))**2 for v in col)/T
    rank=sum(sum(a*b for a,b in zip(weighted,v,strict=True))**2 for v in col)
    n=energy+D-enclose(probe.alpha)*variance+enclose(Q(".804") if m==1 else Q(".799"))*rank
    return n+arb(0).union(tail)


def diff(a,b):
    return tuple(tuple(p-q for p,q in zip(u,v,strict=True))for u,v in zip(a,b,strict=True))


def attained_witness(left,right,p,q):
    # Reuse the reference-moment verifier with exactly rescaled numerators.
    den=left["denominator"]
    substitute={**left,"denominator":48,
        "law":[[[w,[Q(48*k,den)for k in u]]for w,u in panel]for panel in left["law"]]}
    h0,h1=law_head(substitute),law_head(right)
    assert left["edges"]==right["edges"]==q["edges"]
    edges=tuple(map(Q,right["edges"]))
    s0,s1=means(left),means(right)
    g=tuple(tuple(map(Q,u))for u in q["template"])
    radial=[radial_difference(dict(q,template=x),dict(q,template=y))
            for x,y in ((s1,g),(s0,g),(s0,s1))]
    total=radial.copy()
    for m in (1,2):
        x0=angular_features(left,m)
        x1=angular_features(right,m)
        gm=tuple(tuple(enclose(Q(x,SCALE))for x in row)for row in q["price"]["probes"][m-1])
        for i,(x,y) in enumerate(((x1,gm),(x0,gm),(x0,x1))):
            total[i]+=angular_metric(edges,diff(x,y),m)

    t=Q(1,8)
    for name,row in (("radial",radial),("joint",total)):
        C,B,L=row
        assert C>0
        value=(enclose(t)*C+enclose(1-t)*(C+B-L)/2)/C
        assert value<0 and value<enclose(Q(3,4))
        print(name,"exact mixture projection fraction",str(value),flush=True)
    h=tuple(enclose(1-t)*a+enclose(t)*b for a,b in zip(h0,h1,strict=True))
    assert enclose(Q(".208")+t*Q(".019"))<h[0]<enclose(Q(".209")+t*Q(".020"))
    assert enclose(Q(".124"))<h[1]<enclose(Q(".125"))
    assert enclose(Q(".209"))<h[0]<enclose(Q(".227"))
    x2,y2=h[2:4]
    assert x2>0 and y2<enclose(Q(".14")) and enclose(Q(5,9))*x2-y2<enclose(Q(".230"))
    before,after=(tuple(map(Q,pack["head_center"]))for pack in (p,q))
    theta,diag,*_=params(q,phases(q))
    def qdistance(a):
        u,v=a[2:4]
        r=enclose(2*theta[1][1])*(u*u+v*v-u*v)
        return r+sum(enclose(q)*x*x for q,x in zip(diag,a[4:],strict=True))
    mid=tuple((1-t)*a+t*b for a,b in zip(before,after,strict=True))
    verify=lambda d:qdistance(tuple(a-enclose(b)for a,b in zip(h,d,strict=True)))
    tube,origin=verify(mid),verify(after)
    assert tube<enclose(Q("4.193e-15"))<enclose(Q(".0034"))
    assert origin>enclose(Q(".00521602"))>enclose(Q(".00459"))
    print("balanced mixture outside prior gates",
          "transverse norm squared",float(tube.upper()),
          "distance squared from upper-right center",float(origin.lower()),flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-prices",action="store_true")
    parser.add_argument("--skip-attained-example",action="store_true")
    args=parser.parse_args()
    p=read("three_cell_d900_positive_corner_prices_0920.json.xz")[0]
    right_data=read("three_cell_d900_positive_upper_right_0920.json.xz")
    rights={r["first_scope_name"]:r for r in right_data["prices"]}
    if not args.skip_attained_example:
        source=Path(__file__).with_name("three_cell_d900_positive_corridor_left_law_0920.json")
        ctx.prec=500
        attained_witness(json.loads(source.read_text()),right_data["law"],p,rights["full"])
    if args.full_prices:
        for record in (p,*rights.values()):
            price_intercept(record,tuple(record["resolution"]))
    start=(".208",".209",".124",".125")
    regions=(
        ("upper right",(".227",".229",".124",".125"),".0034",".00184439904","-.000370"),
        ("full",(".208",".229",".106",".125"),".0029",".00193284862","-.000395"),
    )
    for name,e1,r2,discount_floor,cap in regions:
        ctx.prec=500
        q=rights[name]
        data,par0,_,rad,angles,discount=couples(p,q,start,e1)
        assert discount>enclose(Q(discount_floor))
        assert tuple(map(Q,q["first_scope"]))==tuple(map(Q,e1))
        assert tuple(tuple(map(Q,u))for u in p["head_box"][:2])==(
            (Q(".208"),Q(".209")),(Q(".124"),Q(".125")))
        assert all(g>0 for g in (rad,*angles))
        bound=uniform(data,Q(r2))
        assert bound<Q(cap)<Q("-.000300")
        surplus=verify_d900_piecewise_chord(Q(".000607"),Q(".000300"))
        print(name,"common angular/radial Gram discount",float(discount),
              "transverse squared radius",r2,"right gain upper",float(bound),
              "normalized scaled chord surplus",float(surplus),flush=True)
        if name=="upper right":
            geometric_witness(par0,p,q)

if __name__=="__main__":
    main()
