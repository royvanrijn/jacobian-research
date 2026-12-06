"""Exact priced support of a physical two-probe head over the far D900 triangle."""
import argparse,json
from functools import cache
from pathlib import Path
from fractions import Fraction as Q
from math import comb,factorial
from flint import arb,arb_poly,ctx
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_radial_angular_prices import enclose

S=Path(__file__).resolve().parent
T=tuple(tuple(map(Q,u))for u in ((".27280625",".205665625"),
                                (".28241875",".2123"),(".2761234375",".2123")))
CAP=Q(".21175")
SUPPORT=S/"three_cell_d900_corner_head_support.json"


def clip(vertices,normal,threshold):
    def f(v):
        return sum(a*b for a,b in zip(v,normal,strict=True))-threshold
    region=[]
    for a,b in zip(vertices,vertices[1:]+vertices[:1],strict=True):
        fa,fb=f(a),f(b)
        if fa<=0:
            region.append(a)
        if fa*fb<0:
            theta=fa/(fa-fb)
            region.append(tuple(x+theta*(y-x)for x,y in zip(a,b,strict=True)))
    return tuple(region)


@cache
def power_basis(m):
    return tuple(Q((-1)**k*comb(m,k),factorial(k))for k in range(m+1))


@cache
def physical():
    return directions()


@cache
def polynomial(coeff):
    ans=[Q(0)]*65
    for j,a in enumerate(coeff,1):
        for k,r in enumerate(power_basis(j)):
            ans[k]+=a*r
    return tuple(ans)


@cache
def tvalue(q):
    aa,bb=map(Q,q)
    coeff=tuple(aa*x+bb*y for x,y in zip(*physical(),strict=True))
    return polynomial(coeff),sum(map(abs,coeff))


def label_support_tail(norms, prices):
    # The label achieving the pointwise maximum may vary over the tail.
    polynomial = enclose(sum(norms)) * arb(-20).exp()
    balance = enclose(max(map(abs, prices))) * arb(-40).exp()
    return (polynomial + balance).upper()


def price_poly(v,eta,xi):
    cols=[(-eta[0],v[0]),(Q(0),Q(0)),(eta[1],-v[1])]
    polys=[]
    norms=[]
    for (a,b),c in zip(cols,xi,strict=True):
        values,nm=tvalue((a,b))
        P=list(values)
        P[0]-=c
        polys.append(P)
        norms.append(nm)
    return polys,label_support_tail(norms,xi)


def integral_upper(P):
    ps=[arb_poly(list(map(enclose,p))) for p in P]
    ds={(i,j):arb_poly([enclose(x-y)for x,y in zip(P[i],P[j],strict=True)])
        for i in range(3)for j in range(3)if i!=j}
    primitive=[arb_poly([enclose(sum(poly[j]* (factorial(j)//factorial(i))
                             for j in range(i,len(poly))))for i in range(len(poly))])
                 for poly in P]
    cells=[(Q(0),Q(40),0)]
    U=arb(0)
    near=0
    while cells:
        a,b,d=cells.pop()
        mid=(a+b)/2
        sc=enclose(mid)
        rad=enclose((b-a)/2)
        shift=arb_poly([sc,1])
        rr=(-rad).union(rad)
        i=max(range(3),key=lambda j:float(ps[j](sc).mid()))
        if all(ds[i,j](shift)(rr)>=0 for j in range(3)if i!=j):
            L,R=enclose(a),enclose(b)
            U+=primitive[i](L)*(-L).exp()-primitive[i](R)*(-R).exp()
        elif d==21:
            L,R=enclose(a),enclose(b)
            U+=max(p(shift)(rr).upper()for p in ps)*((-L).exp()-(-R).exp())
            near+=1
        else:
            cells.extend(((a,mid,d+1),(mid,b,d+1)))
    return U,near


def bound(v,eta,xi,T0):
    pp,tail=price_poly(v,eta,xi)
    I,n=integral_upper(pp)
    base=max(sum(a*b for a,b in zip(eta,x,strict=True))for x in T0)
    return (enclose(base+sum(xi)/3)+I+tail).upper(),n


def candidates(T0,queries):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.special import eval_laguerre
    # Conditional coarse width LP only proposes multipliers. No approximation
    # in this solver enters the exact bound unless checked in Arb below.
    e=np.r_[np.linspace(1.,0.,321)]
    t=-np.log(e[:-1])
    W=-np.diff(e)
    ph=np.stack([
        np.diff(np.r_[sum(float(q)*np.exp(-t)*(eval_laguerre(n-1,t)-eval_laguerre(n,t))
                   for n,q in enumerate(col,1)),0.])
        for col in physical()])
    n,m=len(W),len(T0)
    C=np.vstack((np.kron(np.eye(n),np.ones((1,3))),
      np.kron(W[None,:],np.eye(3)[:2]),
      np.kron(ph[:1],[[1,0,0],[0,0,-1]])))
    mu=np.zeros((len(C),m))
    mu[-2:]=-np.asarray(T0,dtype=float).T
    mat=np.column_stack((C,mu))
    mat=np.vstack((mat,np.r_[np.zeros(3*n),np.ones(m)]))
    mg=np.r_[np.ones(n),1/3,1/3,0.,0.,1.]
    ph2=np.kron(ph[1:2],[[1,0,0],[0,0,-1]])
    si=2**24
    for code,v in queries:
        score=np.asarray(v,dtype=float)@ph2
        res=linprog(-np.r_[score,np.zeros(m)],A_eq=mat,b_eq=mg,bounds=(0,1),method="highs")
        assert res.success,res.message
        d=res.eqlin.marginals
        xi=[-d[n],-d[n+1],0.]
        eta=-d[n+2:n+4]
        P=score-eta@C[-2:]-np.tile(xi,n)*np.repeat(W,3)
        check=max(np.asarray(T0,dtype=float)@eta)+sum(xi)/3+np.max(P.reshape(n,3),axis=1).sum()
        assert abs(check+res.fun)<1e-8,(v,check,res.fun)
        yield code,v,tuple(Q(int(round(e*si)),si)for e in eta),tuple(Q(int(round(e*si)),si)for e in xi),float(-res.fun)


def replay(data):
    ctx.prec=300
    T0=clip(T,(Q(0),Q(1)),CAP)
    assert data["T"]==[list(map(str,q))for q in T0]
    for rec in data["rows"]:
        v,eta,xi=[tuple(map(Q,rec[k]))for k in ("v","eta","xi")]
        U,n=bound(v,eta,xi,T0)
        assert U<enclose(Q(rec["directed"]))
        print(rec["name"],"support",float(U),"exact cap",rec["directed"],
              "ambiguous short radial intervals",n,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay",type=Path)
    parser.add_argument("--axis-only",action="store_true")
    args=parser.parse_args()
    if args.replay:
        replay(json.loads(args.replay.read_text()))
        return
    T0=clip(T,(Q(0),Q(1)),CAP)
    quer=[("xmax",(Q(1),Q(0))),("xmin",(Q(-1),Q(0))),
          ("ymax",(Q(0),Q(1))),("ymin",(Q(0),Q(-1)))]
    for j in (() if args.axis_only else range(-5,6)):
        if j==0:continue
        slope=Q(j,4)
        quer.extend(((f"top{j}",(slope,Q(1))),(f"bottom{j}",(slope,Q(-1)))))
    data={"T":[list(map(str,q))for q in T0],"rows":[]}
    ctx.prec=300
    for code,v,eta,xi,u in candidates(T0,quer):
        U,n=bound(v,eta,xi,T0)
        cap=Q(int((U*10**8).ceil().unique_fmpz())+1,10**8)
        row=dict(name=code,v=list(map(str,v)),eta=list(map(str,eta)),xi=list(map(str,xi)),
           numeric=u,directed=str(cap))
        data["rows"].append(row)
        print(code,"numerical",u,"directed",float(U),"leaf count",n,flush=True)
        SUPPORT.write_text(json.dumps(data,separators=(",",":")))


if __name__=="__main__":
    main()
