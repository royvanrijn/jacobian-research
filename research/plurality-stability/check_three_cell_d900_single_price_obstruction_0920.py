"""Directed positive obstruction to a single price on the remaining .920 ray box."""

import argparse
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import json

from flint import arb,arb_mat,ctx
from check_three_cell_d900_joint_moment_0920 import DATA as JOINT_DATA, N, R, directions
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows

DATA=Path(__file__).with_name("three_cell_d900_single_price_obstruction_0920.json")

def head_edges(edges):
    coeff=directions()
    ends=[]
    for e in edges[:-1]:
        t=-enclose(e).log()
        L=laguerre_values(t,len(coeff[0]))
        x=tuple(enclose(e)*(L[j]-L[j+1])for j in range(len(coeff[0])))
        ends.append(tuple(sum(enclose(c)*z for c,z in zip(col,x,strict=True))for col in coeff))
    ends.append((arb(0),arb(0)))
    return tuple(tuple(b-a for a,b in zip(left,right,strict=True))
                 for left,right in zip(ends,ends[1:]))

def parse_width(data,edges):
    rows=tuple(tuple(map(Q,u))for u in data)
    assert len(rows)==len(edges)-1
    assert all(len(u)==3 and min(u)>0 and sum(u)==1 for u in rows)
    mass=tuple(a-b for a,b in zip(edges,edges[1:]))
    assert all(sum(a*b for a,b in zip(col,mass,strict=True))==Q(1,3)
               for col in zip(*rows,strict=True))
    return rows

def head(rows,pairs):
    return tuple(sign*sum(enclose(p[i])*q[a] for p,q in zip(rows,pairs,strict=True))
                 for a in range(2) for i,sign in ((0,1),(2,-1)))

def head_norm(z,theta):
    v=tuple((a,b-a,-b) for a,b in (z[:2],z[2:]))
    return sum(enclose(t)*sum(a*b for a,b in zip(v[i],v[j],strict=True))
               for i,row in enumerate(theta)for j,t in enumerate(row))

def aligned_head_gain(edges,widths,n_max):
    # Positive polar series: omitting degrees greater than n_max loses only
    # positive terms in the lower envelope for the aligned stability.
    rate=enclose(R)
    d=1-rate**2
    angles=[tuple(enclose(p) for p in row)for row in widths]
    pi=arb.pi()
    phases=[[tuple(arb.sin_pi(m*p)/(m*pi)for p in row)for row in angles]
            for m in range(1,n_max+1)]
    phases=[angles,*phases]
    kt=[-enclose(e).log()/d for e in edges[1:-1]]
    total=arb(0)
    for n in range(n_max+1):
        alpha=1+arb(n)/2
        g=alpha.gamma()
        T=[arb(1),*(t.gamma_upper(alpha)/g for t in kt),arb(0)]
        p=[a-b for a,b in zip(T,T[1:])]
        co=d*rate**n*g*g
        for m in range(n%2,n+1,2):
            a,b=(n-m)//2,(n+m)//2
            normalization=co*(2 if m else 1)/(factorial(a)*factorial(b))
            moments=[sum(q*z for q,z in zip(p,u,strict=True))for u in zip(*phases[m],strict=True)]
            total+=normalization*sum(z*z for z in moments)
    stable=arb(1)/3+3*((-rate).acos()**2-(rate/2).acos()**2)/(4*pi*pi)
    return total-stable

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=DATA)
    args=parser.parse_args()
    data=json.loads(args.input.read_text())
    assert Q(data["rate"])==R
    ctx.prec=260
    ref=json.loads(JOINT_DATA.read_text())
    theta=tuple(tuple(map(Q,row)) for row in data["theta"])
    assert theta==tuple(tuple(map(Q,row))for row in ref["theta"])
    assert theta[0][0]>0 and theta[0][0]*theta[1][1]>theta[0][1]**2
    edges=tuple(map(Q,data["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    base=parse_width(data["base"],edges)
    atoms=tuple(parse_width(u,edges)for u in data["atoms"])
    assert len(atoms)==5
    response=head_edges(edges)
    goal=head(base,response)
    heads=[head(a,response) for a in atoms]
    for x1,y1,x2,y2 in (goal,*heads):
        assert enclose(Q(".208"))<x1<enclose(Q(".229"))
        assert enclose(Q(".106"))<y1<enclose(Q(".125"))
        assert y2-enclose(Q(5,9))*x2>enclose(Q("-.230"))
    # The matrix consists of exact real head moments. Arb verifies that its
    # exact determinant is nonzero and encloses the exact solution weights.
    M=arb_mat(5,5,[a for row in ((arb(1),)*5,*zip(*heads,strict=True))for a in row])
    assert abs(M.det())>enclose(Q("1e-8"))
    lambdas=tuple(row[0]for row in M.solve(arb_mat(5,1,[arb(1),*goal])).tolist())
    assert all(a>0 for a in lambdas)
    inflation=sum(a*head_norm(b,theta)for a,b in zip(lambdas,heads,strict=True))-head_norm(goal,theta)
    assert inflation>enclose(Q(".02088")),inflation
    assert data["order"]==180
    arc=aligned_head_gain(edges,base,data["order"])
    assert arc>enclose(Q("-.01925")),arc
    lower=arc+inflation
    assert lower>enclose(Q(".00163")),lower
    print("exact solution weights intervals",lambdas,flush=True)
    print("head variance lower",inflation.lower().str(12),
          "aligned gain lower",arc.lower().str(12),
          "single price obstruction greater than .00163",lower.lower().str(12),flush=True)

    # Reduce the quadratic charge by spending a larger share of the same
    # radial diagonal. Verify the continuum Gram and retest this witness.
    ctx.prec=780
    coeff=directions()
    G,tail=sharp_gram(sharp_rows(R,True),R,N)
    cap=Q(ref["tail"])
    assert tail<enclose(cap)
    inverse=G.inv()
    B=arb_mat([[enclose(col[j]/R**(j+1)) for col in coeff] for j in range(N)])
    I=arb_mat([[int(i==j) for j in range(N)] for i in range(N)])
    polar_tail=enclose((1+R)*R**(data["order"]+1))
    for row in data["alternative_rows"]:
        c=Q(row["c"])
        change=tuple(tuple(map(Q,u)) for u in row["theta"])
        assert cap<c<1 and change[0][1]==change[1][0]
        penalty=arb_mat([[enclose(t) for t in u] for u in change])
        positive_pivots(penalty)
        pivot=positive_pivots(enclose(c-cap)*inverse-I+B*penalty*B.transpose())
        variance=sum(u*head_norm(b,change) for u,b in zip(lambdas,heads,strict=True))-head_norm(goal,change)
        assert variance<enclose(Q(row["variance_upper"]))
        assert arc+polar_tail+variance<0
        print("alternative row",c,"min pivot",float(pivot),
              "witness variance upper",variance.upper().str(12),flush=True)


if __name__=="__main__":
    main()
