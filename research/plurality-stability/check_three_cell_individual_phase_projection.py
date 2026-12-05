"""Directed .95 shared-label projection support with a spectral angular cap."""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
from itertools import combinations
import json

from flint import arb, arb_poly, ctx
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_sharp_aligned_pair import WITNESSES, SCALE

DATA=Path(__file__).with_name("three_cell_individual_phase_projection.json")
R=Q(19,20)
DLOW=Q(16563,100000)
QCAP=Q(9031,10000)
N=340
EXTENT=5
CAPS = tuple(map(Q, (
    ".20795", ".19653", ".18510", ".17368", ".16226", ".15102",
    ".14004", ".12949", ".12014",
)))


def probe_polynomial(entry):
    n = entry["N"]
    r = enclose(Q(entry["upper"]))
    v = [enclose(Q(a,SCALE)) for a in entry["probes"][0]]
    out = [arb(0) for _ in range(2*n+1)]
    norm_e, norm_o = arb(0),arb(0)
    for j in range(1,n+1):
        a = v[j-1]*r**j
        norm_e += a*a
        for k in range(j+1):
            out[2*k] += a*(-1)**k*comb(j,k)/factorial(k)
    for j in range(n):
        a = v[j+n]*r**j*r.sqrt()
        norm_o += (j+1)*a*a
        for k in range(j+1):
            out[2*k+1] += a*(-1)**k*comb(j+1,k+1)/factorial(k)
    return arb_poly(out),(2*(norm_e+norm_o)).sqrt()



def scalar(l,a):
    # l is a dyadic point. Use a parabola cap on uncertain endpoint tests.
    if a==0:
        return max(-l/3,2*l/3)
    if l<=-2*a/3:
        return -l/3-a/9
    if l>=4*a/3:
        return 2*l/3-4*a/9
    return l*l/(4*a)


def support(L,a):
    l=[v.mid() for v in L]
    radius=max((v-w).abs_upper() for v,w in zip(L,l))
    # This floating-point search only proposes a valid multiplier.
    lf=[float(v) for v in l]
    af=[float(v) for v in a]
    lo=min(lf)-max(af)*2-1
    hi=max(lf)+max(af)*2+1
    for _ in range(40):
        g=(lo+hi)/2
        total=sum(max(-1/3,min(2/3,(v-g)/(2*w))) if w else
                  (2/3 if v>g else -1/3) for v,w in zip(lf,af))
        if total>0:
            lo=g
        else:
            hi=g
    gamma=enclose(Q(round((lo+hi)*2**29),2**30))
    return sum(scalar(v-gamma,w) for v,w in zip(l,a))+4*radius/3


def proposal(data):
    scale=data["scale"]
    assert isinstance(scale,int) and scale>0
    u=data["u"]
    assert len(u)==48 and all(len(row)==2 and all(type(x) is int for x in row) for row in u)
    means=[Q(sum(row[j] for row in u),48) for j in range(2)]
    ref=[[(row[j]-means[j])/scale for j in range(2)] for row in u]
    ref=[[*row,-sum(row)] for row in ref]
    assert all(sum(row)==0 for row in ref)
    assert all(sum(row[i] for row in ref)==0 for i in range(3))
    lam=[Q(x,scale) for x in data["lam"]]
    xi=[Q(x,scale) for x in data["price"]]
    assert len(lam)==len(xi)==3 and min(lam)>=0
    theta=Q(data["theta"])
    assert 0<=theta<=1
    z=[1,theta,0]
    directions=[x-sum(z,Q(0))/3 for x in z]
    return tuple(tuple(map(enclose,row)) for row in ref),tuple(map(enclose,lam)),tuple(map(enclose,xi)),tuple(map(enclose,directions))


def laguerre_rows(ref):
    # Conditional radial law: Poisson(κt) mixture of Gamma(n+1,d).
    r=enclose(R)
    d=1-r*r
    edges=[Q(i,48) for i in range(48,-1,-1)]
    logs=[None if not x else -enclose(x).log() for x in edges]
    gam=[]
    for x in logs:
        if x is None:
            gam.append([arb(0)]*(N+1))
        else:
            z=x/d
            gam.append([(-z).exp(),*gamma_survival(z,2*N)[1::2]])
    coeff=[]
    for n in range(N+1):
        m=[a[n]-b[n] for a,b in zip(gam,gam[1:])]
        coeff.append(tuple(sum(row[i]*w for row,w in zip(ref,m)) for i in range(3)))
    quad=[]
    for i in range(3):
        q=d*sum(r**(2*n)*coeff[n][i]**2 for n in range(N+1))
        quad.append(r*r*sum(row[i]**2 for row in ref)/48-q)
    return coeff,quad,logs


def certify(data,poly,norm,parts):
    ref,lam,xi,dirs=proposal(data)
    r=enclose(R)
    d=1-r*r
    kap=r*r/d
    coeff,quad,logs=laguerre_rows(ref)
    mx=max(v.abs_upper() for row in ref for v in row)
    dif=max((b-a).abs_upper() for left,right in zip(coeff,coeff[1:]) for a,b in zip(left,right))
    dif2=max((c-2*b+a).abs_upper() for left,mid,right in zip(coeff,coeff[1:],coeff[2:])
             for a,b,c in zip(left,mid,right))
    xmax=kap*EXTENT**2
    assert xmax<N-1
    # Uniform tail control includes the two derivatives of the Poisson series.
    poiss_tail=(-xmax).exp()*xmax**(N-1)/factorial(N-1)/(1-xmax/N)
    curv0=2*kap*(dif+2*mx*poiss_tail)
    curv2=4*kap*kap*(dif2+4*mx*poiss_tail)
    qc=tuple(l*(enclose(QCAP)-r*r) for l in lam)
    poly2=poly.derivative().derivative()
    base=tuple(2*l*r*r for l in lam)
    trial=arb(0)
    physical_cuts=[x.sqrt() for x in logs[:-1]]
    cuts=sorted([*physical_cuts,*(arb(j)/parts for j in range(1,EXTENT*parts+1))])
    assert cuts[0].is_zero() and cuts[-1]==EXTENT
    assert all(a<b for a,b in zip(cuts,cuts[1:]))
    poly_cache={}
    def no_step(x):
        y=x
        t=kap*y*y
        b=(-t).exp()
        vals=[arb(0)]*3
        for n in range(N+1):
            for i in range(3):
                if lam[i]:
                    vals[i]+=b*coeff[n][i]
            b*=t/(n+1)
        p=poly(y)
        return tuple(v*p-price_i+2*l*(g+arb(0,(mx*poiss_tail).upper()))
                     for v,price_i,l,g in zip(dirs,xi,lam,vals))
    panel=0
    vertex0=no_step(cuts[0])
    for lo,hi in zip(cuts,cuts[1:]):
        mid=(lo+hi)/2
        while panel+1<len(physical_cuts) and mid>physical_cuts[panel+1]:
            panel+=1
        correction=[a*u for a,u in zip(base,ref[panel])]
        vertex1=no_step(hi)
        h0=support([x-y for x,y in zip(vertex0,correction)],qc)
        h1=support([x-y for x,y in zip(vertex1,correction)],qc)
        vertex0=vertex1
        k=int(float(mid)*4)
        center=arb(2*k+1)/8
        if k not in poly_cache:
            poly_cache[k]=poly2(arb_poly([center,1]))
        local=lo.union(hi)-center
        p2=poly_cache[k](local).abs_upper()
        other=curv0+curv2*hi**2
        curv=max((v.abs_upper()*p2+2*l*other).upper() for v,l in zip(dirs,lam))
        w=hi-lo
        seq=moments(arb(1),lo,hi,2)
        wt=(seq[2]-lo*seq[1])/w
        assert 0<wt<seq[1]
        trial+=(seq[1]-wt)*h0+wt*h1+seq[1]*curv*w*w/6
    tail_mass=arb(-EXTENT*EXTENT).exp()
    tail=arb(2)/3*(sum(v.abs_upper() for v in dirs)*norm*tail_mass.sqrt()
                    +tail_mass*sum(price.abs_upper()+2*l*(r*r+1)*mx
                                   for price,l in zip(xi,lam)))
    upper=trial+tail+sum(l*(2*enclose(QCAP)/9-enclose(DLOW)+q) for l,q in zip(lam,quad))
    return upper


def outer_radius(caps):
    # Sort label moments β1≥β2≥β3=−β1−β2.
    halfplanes=[(Q(1),Q(j,8),cap) for j,cap in enumerate(caps)]
    halfplanes += [(Q(-1),Q(0),Q(0)),(Q(-1),Q(1),Q(0)),(Q(-1,2),Q(-1),Q(0))]
    vertices = []
    for (a,b,c),(d,e,f) in combinations(halfplanes,2):
        det=a*e-b*d
        if not det:
            continue
        x,y=(c*e-b*f)/det,(a*f-c*d)/det
        if all(a*x+b*y<=c for a,b,c in halfplanes):
            vertices.append((x,y))
    assert vertices
    return max(x*x+y*y+(x+y)**2 for x,y in vertices)


def main():
    from check_three_cell_radial_flux_impurity import label_energy_at_nineteen_twentieths
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parts",type=int,default=320)
    parser.add_argument("--only",type=Q)
    parser.add_argument("--input",type=Path,default=DATA)
    args=parser.parse_args()
    ctx.prec=640
    label_energy_at_nineteen_twentieths()
    r=enclose(R)
    head=200
    a=8/arb.pi()**2*(sum(r**j/j**2 for j in range(1,head+1,2))
                      +r**(head+1)/((head+1)**2*(1-r)))
    assert a < enclose(QCAP)
    assert r*r < enclose(QCAP)
    print("phase coefficient upper",float(a.upper()),"cap",QCAP,flush=True)
    bank=json.loads(WITNESSES.read_text())
    e=next(x for x in bank["checks"] if Q(x["lower"])==Q(x["upper"])==R)
    pol,norm=probe_polynomial(e)
    prices=json.loads(args.input.read_text())
    assert [Q(v["theta"]) for v in prices]==[Q(j,8) for j in range(9)]
    for v,cap in zip(prices,CAPS):
        theta=Q(v["theta"])
        if args.only is not None and theta!=args.only:
            continue
        answer=certify(v,pol,norm,args.parts)
        assert answer<enclose(cap),(theta,answer,cap)
        print(theta,"phase-aware upper support",float(answer.upper()),"cap",cap,flush=True)
    if args.only is None:
        squared=outer_radius(CAPS)
        assert squared < Q(25531,100000)**2
        print("outer polygon squared radius",squared,
              "and radius strictly below",Q(25531,100000))


if __name__=="__main__":
    main()
