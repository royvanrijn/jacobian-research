"""Directed witness against D900-null AP1 absorption at .95."""
import json
from fractions import Fraction as Q
from math import comb
from pathlib import Path

from flint import arb,ctx
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_sharp_angular_diagonal import WITNESSES

INPUT=Path(__file__).with_name("three_cell_ap4_d900_null_095.json")
R=Q("19/20")


def primitive(t,s,phi):
    if s==0:
        return arb(0)
    L=laguerre_values(t,len(phi))
    return enclose(s)*sum(c*(L[j-1]-L[j]) for j,c in enumerate(phi,1))


def width_amplitudes(inp):
    edges=tuple(map(Q,inp["edges"]))
    assert len(edges)==len(inp["amplitudes"])+1 and edges[0]==1 and edges[-1]==0
    assert all(l>h for l,h in zip(edges,edges[1:]))
    t=[-enclose(s).log() if s else None for s in edges]
    direction,=[p["direction"]for p in json.loads(
        WITNESSES.read_text())["point_rank_one"]
        if Q(p["rate"])==Q(".90")]
    phi=[enclose(Q(v,2**24)*Q(".90")**j)for j,v in enumerate(direction,1)]
    f=[primitive(q,s,phi)for q,s in zip(t,edges,strict=True)]
    p=[b-a for a,b in zip(f,f[1:])]
    m=[enclose(a-b)for a,b in zip(edges,edges[1:])]
    x=[enclose(Q(v,inp["scale"]))for v in inp["amplitudes"]]
    i,j=inp["repair"]
    assert i!=j
    # Define the two replacement values by the displayed exact linear system.
    x[i]=x[j]=arb(0)
    b=-sum(a*c for a,c in zip(x,m,strict=True))
    c=-sum(a*d for a,d in zip(x,p,strict=True))
    det=m[i]*p[j]-m[j]*p[i]
    assert not det.contains(0)
    x[i]=(b*p[j]-m[j]*c)/det
    x[j]=(m[i]*c-b*p[i])/det
    assert sum(a*c for a,c in zip(x,m,strict=True)).contains(0)
    assert sum(a*d for a,d in zip(x,p,strict=True)).contains(0)
    assert max(abs(y).upper()for y in x)<=arb(2)
    return t,x


def table(t,jmax):
    # Q(1+n/2,a) with a=t/(1-r²).  Even and odd chains use exact recurrences.
    a=t/enclose(1-R*R)
    e=(-a).exp()
    A=a.sqrt()
    s=[e,A.erfc()+2/arb.pi().sqrt()*A*e]
    shift=[e*a,4/(3*arb.pi().sqrt())*A*a*e]
    for k in range(jmax-1):
        s.append(s[k]+shift[k])
        shift.append(shift[k]*a/enclose(Q(k+4,2)))
    return s


def coefficients(n):
    k0=Q(comb(n,n//2),2**n) if n%2==0 else Q(0)
    pos,diag=Q(0),Q(0)
    for m in range(1+(n%2==0),n+1,2):
        u=Q(comb(n,(n-m)//2),2**(n-1)*m*m)
        if m%2:
            pos+=8*u
            diag-=4*u
        if m%3:
            pos-=Q(27,4)*u
            diag+=Q(27,4)*u
    return enclose(k0)+enclose(pos)/arb.pi()**2,enclose(diag)/arb.pi()**2


def main():
    ctx.prec=220
    data=json.loads(INPUT.read_text())
    assert Q(data["rate"])==R
    t,x=width_amplitudes(data)
    N=564
    gamma=[table(a,N) if a is not None else [arb(0)]*(N+1) for a in t]
    d=1-R*R
    b=[enclose(d),enclose(d*R)*arb.pi()/2]
    for n in range(N-1):
        b.append(b[n]*enclose(R*R*Q(n+2,n+1)))
    answer=arb(0)
    for n in range(N+1):
        mass=[a[n]-b[n] for a,b in zip(gamma,gamma[1:])]
        mean=sum(v*m for v,m in zip(x,mass,strict=True))
        second=sum(v*v*m for v,m in zip(x,mass,strict=True))
        k,w=coefficients(n)
        answer+=b[n]*(k*mean*mean-w*second)
    # |k_n|+|d_n|<4 since the binomial mass is one, |w_m|<=8 and
    # |d_m|<=27/4. The b_n factor is at most d*r^n*(n+1).
    tail=enclose(4*d*R**(N+1)*(Q(N+2)/(1-R)+R/(1-R)**2))*(max(abs(v).upper()for v in x)**2)
    print("AP4 scalar gain at .95 with exact balance and D900 zero, head",answer,
          "tail",tail,"lower",(answer-tail).lower(),flush=True)
    assert (answer-tail).lower()>enclose(Q("1.45e-7")), (answer,tail)


if __name__=="__main__":
    main()
