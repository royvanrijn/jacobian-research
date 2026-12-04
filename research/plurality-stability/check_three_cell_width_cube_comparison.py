"""Directed comparison with circular masses in [1/4,1/2]."""
import argparse
import numpy as np
from flint import arb, ctx

ctx.prec = 100
PI = arb.pi()
SQ2 = arb(2).sqrt()
RAY = (PI/2).sqrt()
ALPHA = 1 - PI**2/192
SLABS = (
    ('.8985', '.8991'),
    ('.8991', '.8997'),
    ('.8997', '.9003'),
    ('.9003', '.9007'),
    ('.9007', '.9011'),
    ('.9011', '.9015'),
    ('.9015', '.9019'),
    ('.9019', '.9022'),
    ('.9022', '.9024'),
    ('.9024', '.9026'),
    ('.9026', '.9028'),
)

def verify(low, high, panels, tail):
    lo, hi = arb(low), arb(high)
    assert 0 < lo and lo.upper() <= hi.upper() and hi < 1
    assert panels > 0 and tail > 0
    mid = (lo+hi)/2
    a, ahi, c = ALPHA*lo, ALPHA*hi, lo/2
    A = 1+a*a
    L = arb(tail)
    delta = L/panels
    coef = 1/(a*RAY)
    q = A/2 - 2*ahi*ahi/A
    qb = A/2-hi*hi
    assert q > 0 and qb > 0
    ktail = (8*coef**2*(2*PI/A).sqrt()*(-q*L*L).exp()/(2*q*L)).sqrt()
    btail = (coef*(-qb*L*L).exp()/(2*qb*L)).sqrt()

    nodes = [j*delta for j in range(panels+1)]
    weights = [arb(0) for _ in nodes]
    edges, mass = [], []
    x2 = [x*x for x in nodes]
    exp = [(-A*s/2).exp() for s in x2]
    inv_sd = A.sqrt()
    erfc = [(inv_sd*x/SQ2).erfc() for x in nodes]
    b_error2, br_error2, second_moment = arb(0), arb(0), arb(0)
    for i, (l,u) in enumerate(zip(nodes[:-1],nodes[1:])):
        p = a*RAY*(1+(a*l/SQ2).erf())
        m = p + arb(7)/9*c*RAY*(-(a*a-c*c)*u*u/2).exp()*(c*u/SQ2).erfc()
        assert m > 0
        mu = RAY*(erfc[i]-erfc[i+1])/(inv_sd*m)
        t1 = (exp[i]-exp[i+1])/(A*m)
        t2 = (mu+(l*exp[i]-u*exp[i+1])/m)/A
        weights[i] += (u*u*mu-2*u*t1+t2)/delta**2
        weights[i+1] += (l*l*mu-2*l*t1+t2)/delta**2
        edges.append(((u+l)*t1-l*u*mu-t2)/delta**2)
        mass.append(mu)
        b_error2 += mu*((mid**2+mid**4*u*u)*(mid**2*u*u/2).exp())**2
        br_error2 += mu*(hi*u*u*(hi**2*u*u/2).exp())**2
        second_moment += t2
    br_error2 += coef*hi**2*(-qb*L*L).exp()*(L**3/(2*qb)+3*L/(4*qb**2)+3/(8*qb**3*L))
    bt=btail + delta**2/8*b_error2.sqrt()+(hi-lo)/2*br_error2.sqrt()
    variance_tail=coef*(-A*L*L/2).exp()*(L/A+1/(A*A*L))
    kt=ktail+arb(7)/18*(hi-lo)*(second_moment+variance_tail)
    print("truncation and rate errors", str(kt), str(bt), flush=True)

    d = [v.sqrt() for v in weights]
    gd, gl = [arb(1)], []
    for i, e in enumerate(edges):
        gl.append(e/(d[i]*d[i+1]*gd[i]))
        gd.append((1-gl[-1]**2).sqrt())
    b_hat = [s*(mid**2*x*x/2).exp() for s,x in zip(d,nodes)]
    b_box = [gd[i]*b_hat[i] + (gl[i]*b_hat[i+1] if i<panels else 0)
             for i in range(panels+1)]
    b = np.array([float(w) for w in b_box])
    b_round = sum((v-arb(float(w))).abs_upper()**2 for v,w in zip(b_box,b)).sqrt()
    n=panels+1
    kcenter=np.empty((n,n))
    kround2,kinterpolation2=arb(0),arb(0)
    previous=None
    for i in range(n-1,-1,-1):
        radius=nodes[i]
        vals=[]
        for j in range(i,n):
            x=radius*nodes[j]
            X=(ahi*x).exp()
            Y=(-c*x).exp()
            vals.append((X+arb(2)/9+arb(7)/9*Y)*d[i]*d[j])
            if i>0 and j>0:
                error=((ahi*ahi)*X+(arb(7)/9)*c*c)*(x2[i]+x2[j])
                kinterpolation2+=(1 if i==j else 2)*mass[i-1]*mass[j-1]*error**2
        for j in range(i,n):
            k1 = gd[i]*(gd[j]*vals[j-i]+(gl[j]*vals[j+1-i] if j<panels else 0))
            if i<panels:
                mixed=vals[1] if j==i else previous[j-i-1]
                k1 += gl[i]*(gd[j]*mixed+(gl[j]*previous[j-i] if j<panels else 0))
            val = float(k1)
            kcenter[i,j]=kcenter[j,i]=val
            kround2+=(1 if i==j else 2)*(k1-arb(val)).abs_upper()**2
        previous=vals
    error = kt + delta**2/8*kinterpolation2.sqrt()+kround2.sqrt()
    print("total kernel enclosure", str(error), flush=True)

    bnorm2=b@b
    col=kcenter@b
    v=col/bnorm2-(b@col)/(2*bnorm2*bnorm2)*b
    sym=kcenter-np.outer(b,v)-np.outer(v,b)
    sym=(sym+sym.T)/2
    assert all(np.max(np.abs(w))<10 for w in (kcenter,b,v,sym))
    rank_error=arb(2000*n)/2**52
    vnorm=sum(arb(float(w))**2 for w in v).sqrt()
    final_error=rank_error+error+2*vnorm*(bt+b_round)
    print("rank corrected enclosure", str(final_error), "correction norm",str(vnorm),flush=True)
    level=float(arb(1)-final_error.upper()-arb("0.0007"))
    head=level*np.eye(n)-sym
    try:
        factor=np.linalg.cholesky(head)
    except np.linalg.LinAlgError:
        from scipy.linalg import eigh
        print("diagnostic numerical upper eigenvalue",eigh(sym,subset_by_index=(n-1,n-1),eigvals_only=True), "test level", level)
        raise
    assert np.max(np.abs(factor))<3
    residual=np.max(np.abs(head-factor@factor.T))
    certified=arb(level)+n*arb(float(residual))+arb(100*n**3)/2**52+final_error
    assert certified < arb(3999)/4000, (certified, final_error)
    assert vnorm < 1
    print("directed upper bound", certified, flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--low")
    p.add_argument("--high")
    p.add_argument("--panels",type=int,default=2200)
    p.add_argument("--tail",type=int,default=32)
    a=p.parse_args()
    if (a.low is None) != (a.high is None):
        p.error("--low and --high must be given together")
    slabs = SLABS if a.low is None else [(a.low, a.high)]
    for low, high in slabs:
        print("correlation slab", low, high, flush=True)
        verify(low, high, a.panels, a.tail)
