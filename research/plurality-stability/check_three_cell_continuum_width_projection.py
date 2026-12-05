
"""Directed continuum transport of a conditioned width-pair certificate."""
from fractions import Fraction as Q
import json
from pathlib import Path
from itertools import combinations
from math import factorial
from flint import arb, ctx
from check_three_cell_individual_phase_projection import (
    CAPS as PHASE_CAPS, DATA as PHASE_DATA, probe_polynomial,
)
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_sharp_aligned_pair import WITNESSES

DATA = Path(__file__).with_name("three_cell_continuum_width_projection.json")
from check_three_cell_radial_flux_impurity import label_energy_at_nineteen_twentieths
RATE=Q(19,20)
HARM=44

def integrate(poly,mom):
    return sum(c*m for c,m in zip(poly.coeffs(),mom))

def mass_lerp(x):
    p=[arb(0) for _ in x]
    for i,(l,u) in enumerate(zip(x,x[1:])):
        q=[v/2 for v in moments(arb(1)/2,l,u,2)]
        p[i]+=(u*q[1]-q[2])/(u-l)
        p[i+1]+=(q[2]-l*q[1])/(u-l)
    tail=(-x[-1]**2/2).exp()
    p[-1]+=tail
    assert min(p)>0 and sum(p).contains(1)
    return p,tail

def projected_pressure(x,poly,p,tail):
    root=arb(2).sqrt()
    y=[v/root for v in x]
    vals=[poly(v) for v in y]
    deriv=poly.derivative().derivative()
    error=arb(0)
    for a,b in zip(y,y[1:]):
        mid=(a+b)/2
        shift=deriv(type(poly)([mid,1]))
        local=max(shift(arb((2*j+1-8)*(b-a)/16,(b-a)/16)).abs_upper()
                  for j in range(8))
        _,p1,p2,p3 = moments(arb(1),a,b,3)
        integral=((a+b)*p2-p3-a*b*p1)/2
        assert integral>0
        error+=local*integral
    sq=poly*poly
    local_tail=integrate(sq,moments(arb(1),y[-1],None,sq.degree()+1)[1:])
    assert local_tail>0, (local_tail,sq.degree())
    error+=(tail*local_tail).sqrt()+vals[-1].abs_upper()*tail
    return [v*w for v,w in zip(vals,p)],2*error/3

def price_errors(x):
    r=enclose(RATE);d=1-r*r;a=r*r/d
    e1=[arb(0) for _ in x]
    for i,(l,u) in enumerate(zip(x,x[1:])):
       h=u-l
       m=(a*(-arb(1)/2).exp()/(2*arb.pi()).sqrt()*h*h/4).upper()
       e1[i]=max(e1[i],m)
       e1[i+1]=max(e1[i+1],m)
    subdivisions=12
    endpoints=[]
    peano=[]
    for l,u in zip(x,x[1:]):
       h=u-l
       ends=[l+h*j/subdivisions for j in range(subdivisions+1)]
       endpoints.extend(ends[:-1])
       exp_fac=((u*u-l*l)/2).exp()
       for j,(left,right) in enumerate(zip(ends,ends[1:])):
          if l==0:
             cap=(u*u-left*left)/6
          else:
             t=right if j<subdivisions//2 else left
             cap=(t-l)*(u-t)*(1+(l+u)/left)/6
          peano.append((a*exp_fac*cap).upper())
    endpoints.append(x[-1])
    N=310
    survival=[]
    for z in endpoints:
       t=z*z/(2*d)
       survival.append([(-t).exp(),*gamma_survival(t,N)])
    weights=[sum((u[n]-v[n])*alpha for u,v,alpha in zip(survival,survival[1:],peano))
             for n in range(N+1)]
    e2=[]
    for a0 in x:
       lam=a*a0*a0/2
       pref=(-lam).exp()
       val=sum(weights[k]*pref*lam**k/fact for k,fact in enumerate(FACT))
       if lam!=0:
          next_prob=pref*lam**(N+1)/(FACT[-1]*(N+1))
          assert lam/(N+2)<1
          val+=next_prob/(1-lam/(N+2))*max(peano)
       e2.append(val.upper())
    return e1,e2

FACT=[factorial(i) for i in range(311)]

def head_values(x,w,n,grid):
    r=enclose(RATE);d=1-r*r
    vv=[[arb.sin_pi(m*z) for z in grid] for m in range(1,HARM+1)]
    table={};ze={};tail=arb(0)
    for i in range(n):
      for j in range(i,n):
        alpha=r*x[i]*x[j]/d
        pref=w[i]*w[j]*(-r*r*(x[i]**2+x[j]**2)/(2*d)).exp()/d
        ze[i,j]=pref*alpha.exp()
        if alpha==0:
            head=[pref]+[arb(0)]*HARM
            omission=arb(0)
        else:
            I=[alpha.bessel_i(m) for m in range(HARM+1)]
            mass=alpha.exp()-I[0]-2*sum(I[1:])
            assert mass.upper()>=0
            omission=pref*mass.upper()/((HARM+1)*arb.pi())**2
            head=[pref*I[0]]+[2*pref*I[m]/(m*arb.pi())**2 for m in range(1,HARM+1)]
        tail+=(1 if i==j else 2)*omission
        table[i,j]=[[a*b*head[0]+sum(c*v[s]*v[t] for c,v in zip(head[1:],vv))
                     for t,b in enumerate(grid)] for s,a in enumerate(grid)]
    return table,ze,tail

def certificate(record):
    r=enclose(RATE)
    assert all(type(v) is int for v in record["nodes"])
    raw=[Q(v,2**18) for v in record["nodes"]]
    n=len(raw);g=record["grid"]
    assert n==record["panels"] and raw[0]==0 and all(a<b for a,b in zip(raw,raw[1:]))
    x=list(map(enclose,raw))
    state=[arb(i)/g for i in range(g+1)]
    witness=next(item for item in json.loads(WITNESSES.read_text())["checks"]
                 if Q(item["lower"])==Q(item["upper"])==RATE)
    poly,_=probe_polynomial(witness)
    p,tail=mass_lerp(x)
    B,projecterr=projected_pressure(x,poly,p,tail)
    e1,e2=price_errors(x)
    penalty=[(a+b).upper() for a,b in zip(e1,e2)]
    beta=Q(record["beta"])
    orient=record.get("sign",1)
    assert orient in (-1,1)
    B=[orient*b for b in B]
    print('projection error',projecterr,flush=True)
    table,ze,headtail=head_values(x,p,n,state)
    print('head tail',headtail,flush=True)
    scale=record["scale"]
    assert isinstance(scale,int) and scale>0
    assert all(isinstance(v,int) for v in record["eq"]+record["iq"])
    eq=iter(-arb(v)/scale for v in record["eq"])
    iq=iter(-arb(v)/scale for v in record["iq"])
    normal=[next(eq) for i in range(n)]
    pairs=list(combinations(range(n),2))
    row={};col={}
    for i,j in pairs:
        row[i,j]=[next(eq) for s in state]
        col[i,j]=[next(eq) for s in state]
    at=[];balance=[];pr=[];var=[]
    for i in range(n):
        el=[(next(eq),next(eq)) for s in state]
        at.append([a for a,b in el]);balance.append([b for a,b in el])
        pr.append([next(iq) for s in state]);var.append(next(iq))
    assert next(eq,None) is None and next(iq,None) is None
    assert min(a for rr in pr for a in rr)>=0 and min(var)>=0
    const=sum(normal)+sum(var)/4
    residual=arb(0)
    target=enclose(beta)+sum(B)/3
    for i in range(n):
        root=[];same=[]
        for j,s in enumerate(state):
            dual=normal[i]-at[i][j]-balance[i][j]/3+pr[i][j]*target
            dual-=sum(col[a,i][j] for a in range(i))+sum(row[i,a][j] for a in range(i+1,n))
            root.append((p[i]*penalty[i]*s-dual).upper())
            price=balance[i][j]*p[i]-pr[i][j]*B[i]
            same.append((table[i,i][j][j]-at[i][j]-price*s).upper())
            if j<g:
                tp=balance[i][j+1]*p[i]-pr[i][j+1]*B[i]
                dual=at[i][j]+at[i][j+1]+var[i]+price*state[j+1]+tp*s
                row_peak=sum(ze[min(i,k),max(i,k)] for k in range(n))
                true=2*table[i,i][j][j+1]+row_peak*(state[j+1]-s)**2/2
                same.append(((true-dual)/2).upper())
        residual+=max(arb(0),*root)+max(arb(0),*same)
    for i,j in pairs:
        group=[]
        for a,s in enumerate(state):
            for b,t in enumerate(state):
                dual=row[i,j][a]+col[i,j][b]
                dual+=(balance[i][a]*p[j]-pr[i][a]*B[j])*t
                dual+=(balance[j][b]*p[i]-pr[j][b]*B[i])*s
                group.append((2*table[i,j][a][b]-dual).upper())
        residual+=max(arb(0),*group)
    finite=const+residual+headtail
    # Propagate the dual to weaker projection thresholds while charging the
    # corresponding loss to the same width law as the transported kernel.
    root_two=arb(2).sqrt()
    quantile_low=enclose(Q(4307,10000))
    quantile_high=enclose(Q(4308,10000))
    assert (1+(quantile_low/root_two).erf())/2<arb(2)/3
    assert (1+(quantile_high/root_two).erf())/2>arb(2)/3
    quantile=quantile_low.lower().union(quantile_high.upper())
    simplex_slope=3*((-r).acos()/(1-r*r).sqrt()
                    -(r/2).acos()/(2*(1-r*r/4).sqrt()))/(2*arb.pi()**2)
    doubled_halfspace_slope=(-quantile**2/(1+r)).exp()/(arb.pi()*(1-r*r).sqrt())
    d_slope=simplex_slope-doubled_halfspace_slope
    assert d_slope > enclose(Q(354,1000)) and d_slope<enclose(Q(355,1000))
    negative_row=next(row for row in json.loads(PHASE_DATA.read_text())
                      if Q(row["theta"])==1)
    assert all(type(v) is int and v>=0 for v in negative_row["lam"])
    lambda_sum=Q(sum(negative_row["lam"]),negative_row["scale"])
    for band in record["bands"]:
        b=Q(band["finite_projection"])
        assert 0<=b<=1
        lam=enclose(Q(band["balance_price"]))
        zeta=enclose(Q(band["projection_price"]))
        assert zeta>=0
        target_b=enclose(b)+sum(B)/3
        pbound=lam/3-zeta*target_b
        for weight,e,Ba,theta in zip(p,penalty,B,pr):
            pbound+=max(((-weight*lam+zeta*Ba)*s
                          +enclose(beta-b)*h).upper() for s,h in zip(state,theta))
        total=finite+pbound+2*tail
        choice=Q(band["projection_cap"])
        assert enclose(choice)>enclose(b)+projecterr
        point_margin=arb(1)/9+enclose(Q(16563,100000))-total
        left,right=Q(band["left"]),Q(band["right"])
        assert Q(1,2)<=left<=RATE<=right<1
        maximum_derivative=1/(arb(1).exp()*enclose(right)*(1-enclose(right)))
        lower_side=enclose(Q(355,1000)*(RATE-left))
        upper_side=(2*maximum_derivative/9-enclose(Q(354,1000)))*enclose(right-RATE)
        lost_margin=max(lower_side.upper(),upper_side.upper())
        assert point_margin>lost_margin+enclose(Q(band["margin"]))
        negative_cap=Q(band["negative_cap"])
        assert enclose(PHASE_CAPS[-1])+enclose(lambda_sum)*lost_margin<enclose(negative_cap)
        assert negative_cap<2*choice and choice<2*negative_cap
        norm_square=choice**2+negative_cap**2+(choice-negative_cap)**2
        norm_cap=Q(band["norm_cap"])
        assert norm_square<norm_cap**2
        print("Physical projection cap",choice,"on",left,right,
              "norm <",norm_cap,"transport <",float(pbound.upper()),
              "point margin >",float(point_margin.lower()),
              "band margin >",float((point_margin-lost_margin).lower()),flush=True)

if __name__=="__main__":
    ctx.prec=512
    label_energy_at_nineteen_twentieths()
    certificate(json.loads(DATA.read_text()))
