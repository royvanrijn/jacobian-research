"""Directed exclusion of the common-wedge equality laws."""
import argparse
import json
import lzma
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_phase_rate_transport import simplex
from check_three_cell_radial_angular_prices import enclose


def gaussian_integrals(a, b):
    """First three Rayleigh moments on one radial cell."""
    ga, gb = (-a*a/2).exp(), (-b*b/2).exp()
    first = (arb.pi()/2).sqrt()*((b/arb(2).sqrt()).erf()-(a/arb(2).sqrt()).erf())
    return ga-gb, a*ga-b*gb+first, (a*a+2)*ga-(b*b+2)*gb


def weights(nodes):
    mass = [arb(0)]*(2*len(nodes))
    for j,(a,b) in enumerate(zip(nodes,nodes[1:])):
        u0,u1,u2 = gaussian_integrals(a,b)
        h = b-a
        mass[2*j] += (b*b*u0-2*b*u1+u2)/(h*h)
        mass[2*j+1] += 2*((a+b)*u1-a*b*u0-u2)/(h*h)
        mass[2*j+2] += (u2-2*a*u1+a*a*u0)/(h*h)
    mass[-1] = 1-sum(mass[:-1])
    assert min(mass)>0
    return mass


def support_rows(count):
    pairs = list(combinations_with_replacement(range(count),2))
    index = {x:j for j,x in enumerate(pairs)}
    size = len(pairs)
    def f(a,b):
        return count+index[min(a,b),max(a,b)]
    def g(a,b):
        return size+f(a,b)
    rows = []
    for a,b in pairs:
        i,j=f(a,b),g(a,b)
        rows.extend([(((i,1),(j,-1)),0),
                     (((j,1),(a,-1)),0),(((j,1),(b,-1)),0),
                     (((j,-1),(a,1),(b,1)),1)])
        if a==b:
            rows.append((((j,1),(i,-2)),0))
    return size,pairs,f,g,rows


def exact_features(r,nodes):
    a=1-r*r
    rows=[]
    square=[(-(r*r)*x*x/(2*a)).exp()/a.sqrt() for x in nodes]
    for k in range(461):
        rows.append(square)
        square=[z*x*(r/(a*(k+1))).sqrt() for z,x in zip(square,nodes)]
    return rows


def controls(r,nodes,features,width):
    head=len(features)-1
    max_a=r*nodes[-1]**2/(1-r*r)
    # After factoring the leading exponential, the angular series tail
    # is bounded by the positive Poisson tail with terms a^j/j!.
    n=head+1
    tail=max_a**n/arb.fac_ui(n)/(1-max_a/(n+1))
    tail*=(-max_a).exp()/(1-r*r)*(r*nodes[-1]**2/(1+r)).exp()
    # a^n exp(-a) increases on the whole a range here.
    assert max_a<n
    assert tail < enclose(Fraction(1,10**18))
    trig=[width*width]+[2*( (width*m).sin_pi()/(arb.pi()*m))**2 for m in range(1,head+1)]
    c=[]
    for k in range(head+1):
        c.append(sum(comb(k,(k-m)//2)*trig[m] for m in range(k%2,k+1,2))/2**k)
    v=arb_mat(features)
    w=arb_mat([[c[i]*x for x in row] for i,row in enumerate(features)])
    gram=v.transpose()*w
    t=[]
    for i in range(len(nodes)):
        t.append([(i,1)] if i%2==0 else [(i-1,Fraction(-1,2)),(i,2),(i+1,Fraction(-1,2))])
    t.append([])
    # Each signed stencil has l1 norm at most three.
    err=(9*tail.upper()).union(-9*tail.upper())
    return [[sum((gram[ix,jx]*enclose(Fraction(u)*v)
                  for ix,u in m for jx,v in n),arb(0))+(err if m and n else 0)
             for n in t] for m in t]


def error_enclosure(r,panels):
    a=1-r*r
    kap=r*r/a
    phi0=1/(2*arb.pi()).sqrt()
    g=max(((b-a)**3*b/a*(b*(b-a)).exp()/96).upper() for a,b in zip(panels,panels[1:]))
    v=kap**enclose(Fraction(3,2))*phi0*(8*arb(-3).exp().sqrt()+2)
    return 4*(1-(-panels[0]**2/2).exp()+(-panels[-1]**2/2).exp())+4*g*v+12*g*g*(kap+r/a)**3


def certify(path):
    datum=json.loads(lzma.open(path, 'rt').read())
    scale=datum["scale"]
    assert isinstance(scale,int) and scale>0
    rate, left=map(Fraction,(datum["rate"],datum["lower"]))
    assert 0<left<=rate<1
    panels=list(map(Fraction,datum["panels"]))
    assert sorted(set(panels))==panels and panels[0]>0
    r=enclose(rate)
    bs=list(map(enclose,panels))
    error=error_enclosure(r,bs)
    nodes=[x for a,b in zip(panels,panels[1:]) for x in (a,(a+b)/2)]+[panels[-1]]
    cols=list(map(enclose,nodes))
    p=weights(bs)
    n=len(p)
    features=exact_features(r,cols)
    size,pairs,f,g,rows=support_rows(n)
    threshold=simplex(enclose(left))
    current=Fraction(2,3)
    worst=None
    for start,stop,eq_raw,base,tri in datum["parts"]:
        a,b=map(Fraction,(start,stop))
        assert a==current<b<=1
        current=b
        assert len(eq_raw)==1+2*n and all(isinstance(v,int) for v in eq_raw)
        eq=[enclose(Fraction(k,scale)) for k in eq_raw]
        K=controls(r,cols,features,enclose(b))
        residual=[arb(0)]*(n+2*size)
        for i,j in pairs:
            co=p[i]*p[j]*K[i][j]*(1 if i==j else 2)
            residual[f(i,j)]=residual[g(i,j)]=co
        con=arb(0)
        for j,k in base:
            assert 0<=j<len(rows) and isinstance(k,int) and k>=0
            row,y=rows[j]
            lam=enclose(Fraction(k,scale))
            con+=lam*y
            for i,v in row:
                residual[i]-=lam*v
        for block,i,j,k,l in tri:
            assert block in (0,1) and len({i,j,k})==3 and min(i,j,k)>=0 and max(i,j,k)<n
            assert isinstance(l,int) and l>=0
            idx=f if block==0 else g
            lam=enclose(Fraction(l,scale))
            residual[idx(i,j)]-=lam
            residual[idx(j,k)]-=lam
            residual[idx(i,k)]+=lam
            residual[j]+=lam
        for i in range(n):
            residual[i]-=eq[0]*p[i]
            for j in range(n):
                residual[f(i,j)]-=eq[2*i+1]*p[j]
                residual[g(i,j)]-=eq[2*i+2]*p[j]
        for s in (a,b):
            m=enclose(Fraction(2,3)/s)
            upper=con+m*eq[0]+sum((residual[i]+m*(eq[2*i+1]/2+eq[2*i+2])).nonnegative_part()
                                  for i in range(n))
            upper+=sum(u.nonnegative_part() for u in residual[n:])
            excess=upper+error-threshold-arb(1)/3
            assert excess < enclose(-Fraction(1,125)), (rate,a,b,s,excess)
            worst=excess.upper() if worst is None else max(worst,excess.upper())
    assert current==Fraction(681,1000)
    print(str(left),str(rate),len(datum["parts"]),"worst upper",float(worst),flush=True)


if __name__=="__main__":
    ctx.prec=192
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path,nargs="?",
                        default=Path(__file__).with_name("three_cell_common_wedge.json.xz"))
    certify(parser.parse_args().data)
