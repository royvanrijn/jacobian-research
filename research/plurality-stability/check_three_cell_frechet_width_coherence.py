"""Directed continuum radial Fréchet bound for the covariance witness."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
import argparse
import json

from flint import arb, ctx
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose

DATA=Path(__file__).with_name("three_cell_frechet_local_width_laws.json")
PRICES=Path(__file__).with_name("three_cell_frechet_row_prices.json")
RATE=Q(19,20)
HEAD=250
EXTENT=10


def local_laws():
    src=json.loads(DATA.read_text())
    q,w=([Q(x) for x in src[k]] for k in ("q","w"))
    assert len(q)==len(w)==48 and min(q)>0 and max(q)<1
    assert sum(q)==16 and sum(w)==0
    assert all(v*v <= p*(1-p) for p,v in zip(q,w,strict=True))
    theta=[v*v/(p*(1-p)) for p,v in zip(q,w,strict=True)]
    return q,w,theta


def quantile_covariance(q,theta,i,j,reverse):
    p,t=q[i],theta[i]
    left=(t*(1-p),1-t)
    x=(0,p,1)
    p,t=q[j],theta[j]
    right=(t*(1-p),1-t)
    y=(0,p,1)
    if reverse:
        right=(1-sum(right),right[1])
        y=y[::-1]
    cuts=sorted(set((0,1,left[0],sum(left),right[0],sum(right))))
    total=0
    for a,b in zip(cuts,cuts[1:]):
        z=(a+b)/2
        k=int(z>left[0])+int(z>sum(left))
        l=int(z>right[0])+int(z>sum(right))
        total+=(b-a)*x[k]*y[l]
    return total-q[i]*q[j]


def bernoulli_covariance(q,theta,i,j,reverse):
    a,b=q[i],q[j]
    return (max(0,a+b-1) if reverse else min(a,b))-a*b


def radial_bounds(q,w,theta,price,depth,rate,covariance=quantile_covariance):
    r=enclose(rate)
    d=1-r*r
    k=r*r/d
    g=2*r/d
    panels=len(q)
    edges=[-enclose(Q(i,panels)).log() for i in range(panels,0,-1)]
    trunc=[*edges,arb(EXTENT)]
    assert trunc[-2] < trunc[-1]
    amax=2*max(abs(v) for v in price)

    gam_cache={}
    def gamma_vector(x):
        if x is None:
            return [arb(0)]*(HEAD+1)
        key=id(x)
        if key not in gam_cache:
            arg=x/d
            vals=[(-arg).exp(),*gamma_survival(arg,2*HEAD)[1::2]]
            # Keep the endpoint alive so object identity cannot be reused.
            gam_cache[key]=(x,vals)
        return gam_cache[key][1]

    mass_cache={}
    def m_gamma(l,u):
        key=(id(l),id(u))
        if key not in mass_cache:
            vals=[a-b for a,b in zip(gamma_vector(l),gamma_vector(u))]
            mass_cache[key]=(l,u,vals)
        return mass_cache[key][2]

    weights=[d*r**(2*n) for n in range(HEAD+1)]
    gamma_panels=[m_gamma(a,b) for a,b in zip(edges,[*edges[1:],None])]
    fake=arb(0)
    for n,wn in enumerate(weights):
        fake+=wn*sum(enclose(v)*gm[n] for v,gm in zip(w,gamma_panels))**2

    radial_mean=arb(0)
    for n,wn in enumerate(weights):
        radial_mean+=wn*sum(enclose(v)*gm[n] for v,gm in zip(q,gamma_panels))**2
    radial_mean+=r**(2*HEAD+2)-arb(1)/9

    def kernel_head(l,u,a,b):
        x=m_gamma(l,u)
        y=m_gamma(a,b)
        return sum(wn*cx*cy for wn,cx,cy in zip(weights,x,y))

    def kernel_interval(l,u,a,b):
        al=g*(l*a).sqrt()
        ah=g*(u*b).sqrt()
        lo=((-(u+b)*k).exp()*al.bessel_i(0)/d).lower()
        hi=((-(l+a)*k).exp()*ah.bessel_i(0)/d).upper()
        assert 0<lo<hi
        return lo,hi

    total_cells=0
    def boxbound(l,u,a,b,alpha,L,U,level):
        nonlocal total_cells
        lo,hi=kernel_interval(l,u,a,b)
        panel_mass=(((-l).exp()-(-u).exp())*((-a).exp()-(-b).exp()))
        if lo>=alpha:
            z=U
            const=-U*alpha
        elif hi<=alpha:
            z=L
            const=-L*alpha
        else:
            assert lo<alpha<hi
            weight=(hi-alpha)/(hi-lo)
            # Supremum gap of the secant above the positive part,
            # attained at the clipping threshold.
            err=panel_mass*(U-L)*weight*(alpha-lo)
            if level<depth and err>enclose(Q(1,10**7)):
                if u-l>=b-a:
                    m=(l+u)/2
                    return (boxbound(l,m,a,b,alpha,L,U,level+1)
                            +boxbound(m,u,a,b,alpha,L,U,level+1))
                m=(a+b)/2
                return (boxbound(l,u,a,m,alpha,L,U,level+1)
                        +boxbound(l,u,m,b,alpha,L,U,level+1))
            z=L+(U-L)*weight
            const=-L*alpha-(U-L)*weight*lo
        total_cells+=1
        assert z.abs_upper()<enclose(Q(1,4))
        return z*kernel_head(l,u,a,b)+const*panel_mass

    upper=arb(0)
    for i,(l,u) in enumerate(zip(trunc,trunc[1:])):
        for j in range(i,panels):
            a,b=trunc[j:j+2]
            L=enclose(covariance(q,theta,i,j,True))
            U=enclose(covariance(q,theta,i,j,False))
            alpha=enclose(price[i]+price[j])
            upper+=(1 if i==j else 2)*boxbound(l,u,a,b,alpha,L,U,0)
    # All coefficient bounds are ≤ 1/4. The total high gamma tail
    # of the Markov kernel is r^(2HEAD+2). The far radial region
    # has kernel mass and product mass at most 2 e^(−EXTENT).
    upper+=r**(2*HEAD+2)/4+(1+enclose(amax))*arb(-EXTENT).exp()/2
    return fake.lower(),upper.upper(),radial_mean.upper(),total_cells,amax


def lower_label_threshold(r):
    # Plackett's formula and a monotone upper Riemann sum for the halfspace.
    q=enclose(Q(4307,10000))
    assert (1+(q/arb(2).sqrt()).erf())/2 < arb(2)/3
    x=enclose(r)
    pi=arb.pi()
    n=256
    h=x.asin()/n
    H=h*sum((-q*q/(1+(j*h).sin())).exp() for j in range(1,n+1))/(2*pi)
    return 3*((-x).acos()**2-(x/2).acos()**2)/(4*pi*pi)-2*H


def verify_slab(q,w,theta,price,lower,upper,radius,depth):
    f,u,mean,cells,amax=radial_bounds(q,w,theta,price,depth,upper)
    if upper==RATE:
        assert f>enclose(Q("0.10994850")) and u<enclose(Q("0.08177336"))
        assert f-u>enclose(Q("0.02817514"))
    d0=sum(p*(1-p)-v*v for p,v in zip(q,w,strict=True))/len(q)
    assert d0>Q("0.0080096")
    press_max=max(abs(x) for x in price)
    press_average=sum(abs(x) for x in price)/len(price)
    coefficient=1+upper+2*(1+press_max+press_average)
    total=mean+u+enclose(upper*d0)
    repaired=total+enclose(radius*coefficient)
    threshold=lower_label_threshold(lower)
    assert repaired < threshold, (repaired,threshold)
    print("band",lower,upper,"aperture",radius,
          "cap",float(repaired.upper()),"floor",float(threshold.lower()),
          "margin",float((threshold-repaired).lower()),flush=True)
    if lower==upper==RATE:
        assert total<enclose(Q("0.14266323"))
        if radius<=Q(3,1000):
            assert repaired<enclose(Q("0.16443964"))
        print("reference mean radial excess cap",float(mean),"expected angular norm squared",float(d0))
        print("reference coherent excess cap",float(total.upper()),"covariance cells",cells)
        print("fake radial",float(f),"coherent radial cap",float(u),
              "loss",float((f-u).lower()),"largest row price sum",float(amax))


def verify_mean_slab(q,w,theta,price,lower,upper,radius,impurity_cap,depth):
    f,u,mean,cells,amax=radial_bounds(q,w,theta,price,depth,upper,bernoulli_covariance)
    if upper==RATE:
        assert f>enclose(Q("0.10994850"))
    d0=sum(p*(1-p)-v*v for p,v in zip(q,w,strict=True))/len(q)
    assert d0>Q("0.0080096")
    press_max=max(abs(x) for x in price)
    press_average=sum(abs(x) for x in price)/len(price)
    coefficient=Q(2,3)*press_max+2*(1+press_max+press_average)
    total=mean+u
    repaired=total+enclose(radius*coefficient+upper*impurity_cap)
    threshold=lower_label_threshold(lower)
    assert repaired < threshold, (repaired,threshold)
    print("band",lower,upper,"aperture",radius,
          "impurity cap",impurity_cap,"cap",float(repaired.upper()),"floor",float(threshold.lower()),
          "margin",float((threshold-repaired).lower()),flush=True)
    if lower==upper==RATE:
        print("coefficient",float(coefficient),flush=True)
        print("reference mean radial excess cap",float(mean),"expected angular norm squared",float(d0))
        print("reference coherent excess cap",float(total.upper()),"covariance cells",cells)
        print("fake radial",float(f),"coherent radial cap",float(u),
              "loss",float((f-u).lower()),"largest row price sum",float(amax))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth",type=int,default=5)
    parser.add_argument("--lower",type=Q,default=RATE)
    parser.add_argument("--upper",type=Q,default=RATE)
    parser.add_argument("--radius",type=Q,default=Q(3,1000))
    parser.add_argument("--band",action="store_true")
    parser.add_argument("--mean",action="store_true",help="Use only the width means and impurity caps.")
    args=parser.parse_args()
    assert 0<args.lower<=args.upper<1 and args.radius>=0
    ctx.prec=200
    q,w,theta=local_laws()
    price=list(map(Q,json.loads(PRICES.read_text())["price"]))
    assert len(price)==len(q)
    upper_viol=max((w[i]*w[j]-quantile_covariance(q,theta,i,j,False),i,j)
                for i,j in combinations(range(len(q)),2))
    lower_viol=max((quantile_covariance(q,theta,i,j,True)-w[i]*w[j],i,j)
                for i,j in combinations(range(len(q)),2))
    assert upper_viol[0]>Q(1146,10000) and lower_viol[0]>Q(1146,10000)
    print("upper violation",float(upper_viol[0]),upper_viol[1:],
          "lower violation",float(lower_viol[0]),lower_viol[1:])
    if args.mean:
        edges=tuple(map(Q,(".88",".92",".94",".95",".96",".965",".97")))
        slabs=[(a,b,Q(1,1000),Q(12,1000)) for a,b in zip(edges,edges[1:])] if args.band else []
        slabs.append((RATE,RATE,Q(2,1000),Q(18,1000)))
        for lo,hi,delta,impurity_cap in slabs:
            verify_mean_slab(q,w,theta,price,lo,hi,delta,impurity_cap,args.depth)
        return
    if args.band:
        edges=tuple(map(Q,(".88",".92",".94",".95",".96",".965",".97",".9725")))
        slabs=[(a,b,Q(3,2000)) for a,b in zip(edges,edges[1:])]
        slabs.append((RATE,RATE,Q(3,1000)))
    else:
        slabs=[(args.lower,args.upper,args.radius)]
    for lo,hi,delta in slabs:
        verify_slab(q,w,theta,price,lo,hi,delta,args.depth)


if __name__=="__main__":
    main()
