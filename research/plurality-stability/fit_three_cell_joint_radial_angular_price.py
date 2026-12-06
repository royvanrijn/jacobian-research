"""Fit full angular blocks and a balanced radial residual for a chosen moment region.

The output proposes a price packet for directed replay. It contains no certified
intercept. Vertices have shape (number of vertices, two probes, three labels).
"""
import argparse
from fractions import Fraction as Q
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, null_space
from scipy.optimize import minimize
from scipy.special import eval_laguerre, logsumexp

from check_three_cell_d900_corner_complete_0920 import X, Y, centered, clip_triangle
from check_three_cell_d900_joint_moment_0920 import directions
from scan_three_cell_aligned_arc_objective import matrices

SCALE = 2**24
LABEL_PLANE = np.array([[1.,-1.,0.],[1.,1.,-2.]])/np.sqrt([[2.],[6.]])


def width_grid():
    divisions=44
    half=20
    # Include finer coverage near the equal widths.
    small=np.arange(-half,half+1)*.12/half+1/3
    coarse=np.arange(divisions+1)/divisions
    first=[(i,j,divisions-i-j) for i in range(divisions+1)
           for j in range(divisions+1-i)]
    second=[(i,j,3*half-i-j) for i in range(2*half+1)
            for j in range(max(0,half-i),min(2*half,3*half-i)+1)]
    indices=np.vstack((first,np.array(second)+divisions+1)).T
    return np.r_[coarse,small],indices


def probe_panels(edges):
    t=-np.log(edges[:-1])
    out=[]
    for coefficients in directions():
        primitive=np.zeros(len(edges))
        for j,c in enumerate(coefficients,1):
            primitive[:-1]+=float(c)*np.exp(-t)*(eval_laguerre(j-1,t)-eval_laguerre(j,t))
        out.append(np.diff(primitive))
    return np.asarray(out)


def balanced_packet(template,edges):
    masses=[left-right for left,right in zip(edges,edges[1:])]
    rows=[]
    for values in template:
        x,y=(Q(round(SCALE*v),SCALE) for v in values[:2])
        rows.append([x,y,-x-y])
    rows[-1]=[Q(0)]*3
    patch=max(range(len(rows)-1),key=masses.__getitem__)
    for label in range(3):
        moment=sum(mass*row[label] for mass,row in zip(masses,rows,strict=True))
        rows[patch][label]-=moment/masses[patch]
    assert all(sum(row)==0 for row in rows)
    return [[str(v) for v in row] for row in rows]


def fit(packet,corners,rate,iters,full,steps):
    edges=list(map(Q,packet["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    e=np.asarray([float(v) for v in edges])
    K,tail=matrices(rate,e)
    w=-np.diff(e)
    P=probe_panels(e)
    c=float(Q(packet["c"]))
    Theta=np.asarray([[float(Q(x)) for x in row] for row in packet["theta"]])
    G=np.asarray([[float(Q(x)) for x in row] for row in packet["template"]])
    price=packet["price"]
    E=LABEL_PLANE
    n=len(w)
    k=len(K)-1
    m=np.arange(1,k+1)
    freq=np.pi*m
    hm=K[1:].sum(axis=2)
    D=6*(2.25*(m%3!=0)-2*(m%2==1))@hm
    Q0=K[0]
    H=np.diag(c*D)-Q0+P.T@Theta@P
    # Orthonormalize the three moment price functions in L²(dnu).
    M=np.column_stack((w,P.T))
    orthogonal,triangular=np.linalg.qr(M/np.sqrt(w)[:,None])
    L=orthogonal*np.sqrt(w)[:,None]
    targets=np.array([np.linalg.solve(triangular.T,np.vstack((np.zeros((1,3)),x)))@E.T for x in corners])
    fixes=np.einsum("ab,kai,kbi->k",Theta,corners,corners)
    startprice=np.vstack((np.asarray(price["balance"]),np.asarray(price["eta"])))
    p0=(triangular@startprice/2**24)@E.T

    # Whiten admissible residual templates in the positive balanced H metric.
    dz=np.sqrt(D)
    U=null_space((w/dz)[None,:])/dz[:,None]
    vals,vec=eigh(U.T@H@U)
    assert np.min(vals)>2e-6
    U=(U@vec)/np.sqrt(vals)[None,:]
    J=H@U
    G0=(J.T@G)@E.T

    # Keep compatible signed angular variance on the chosen radial modes.
    angles=len(price["probes"])
    phi=np.asarray(price["probes"],dtype=float)/2**24
    tests=[]
    fixtures=[]
    step0=[]
    for j in range(angles):
        A=np.diag(hm[j])-K[j+1]
        lam,V=eigh(A)
        good=np.flatnonzero(lam>max(lam)*1e-11)
        if j>=full:
            good=good[-30:]
        U0=V[:,good]
        sigma=np.sqrt(lam[good])
        W=U0*sigma[None,:]
        tests.append(W)
        fixtures.append(U0/sigma[None,:])
        step0.extend((W.T@phi[j]).ravel())
    widths,idx=width_grid()
    h=np.sin(freq[:,None]*widths[None,:])
    z=widths-1/3
    costm=hm.T@(h*h-(.75*(m%3!=0))[:,None])+(c*D[:,None])*z[None,:]**2
    cost=costm[:,idx[0]]+costm[:,idx[1]]+costm[:,idx[2]]

    resize=6+G0.size
    init=np.r_[p0.ravel(),G0.ravel(),step0]
    ix=range(n)
    offsets=np.arange(n)[:,None]*len(z)
    def val(par,temp=0.):
        a=par[:6].reshape(3,2)
        costs=(targets*a).sum(axis=(1,2))+fixes
        if temp:
            tot=logsumexp(costs/temp)
            loss=tot*temp
            target=np.einsum("k,kij->ij",np.exp(costs/temp-tot),targets)
        else:
            p=costs.argmax()
            loss=costs[p]
            target=targets[p]
        linear=L@a@E
        gg=par[6:resize].reshape(-1,2)
        linear+=2*J@gg@E
        loss+=np.sum(gg*gg)
        pos=resize
        loss+=np.sum(par[pos:]**2)
        response=-linear[:,:,None]*z[None,None,:]
        for j,W in enumerate(tests):
            r=3*W.shape[1]
            response-=2*(W@par[pos:pos+r].reshape(-1,3))[:,:,None]*h[j,None,None,:]
            pos+=r
        A=cost+response[:,0,idx[0]]+response[:,1,idx[1]]+response[:,2,idx[2]]
        if temp:
            weight=w*temp
            B=A/weight[:,None]
            log=logsumexp(B,axis=1)
            p=np.exp(B-log[:,None])
            val=np.dot(weight,log)
            marg=np.stack([
                np.bincount((offsets+codes[None,:]).ravel(),weights=p.ravel(),minlength=n*len(z)).reshape(n,len(z))
                for codes in idx],axis=1)
            zz=marg@z
            vv=np.moveaxis(marg@h[:angles].T.copy(),-1,0)
        else:
            index=A.argmax(axis=1)
            q=idx[:,index].T
            val=A[ix,index].sum()
            zz=z[q]
            vv=h[:angles,q]
        gradients=[(target-L.T@zz@E.T).ravel(),
                 (2*gg-2*J.T@zz@E.T).ravel()]
        pos=resize
        for j,W in enumerate(tests):
            r=3*W.shape[1]
            gradients.append(2*par[pos:pos+r]-2*(W.T@vv[j]).ravel())
            pos+=r
        return float(val+loss),np.concatenate(gradients)

    print("warm price",val(init)[0], "sampled omitted tail",tail,flush=True)
    for temp in steps:
        result=minimize(val,init,args=(temp,),jac=True,method="L-BFGS-B",
                    options=dict(maxiter=iters,ftol=3e-13,gtol=4e-9,maxcor=30,maxls=40))
        init=result.x
        print("temperature",temp,"sampled upper",val(init)[0],"iterations",result.nit,flush=True)

    def dyadic(values):
        return np.rint(values*SCALE).astype(np.int64).tolist()

    eta=np.linalg.solve(triangular,init[:6].reshape(3,2))@E
    g=U@init[6:resize].reshape(-1,2)@E
    probes=[]
    j=resize
    for A in fixtures:
        off=3*A.shape[1]
        probes.append(dyadic(A@init[j:j+off].reshape(-1,3)))
        j+=off
    return {
        "rate":str(rate), "c":packet["c"], "theta":packet["theta"], "edges":packet["edges"],
        "template":balanced_packet(g,edges), "tail":packet["tail"],
        "resolution":packet["resolution"],
        "price":{"balance":dyadic(eta[0]),"eta":dyadic(eta[1:]),"probes":probes},
        "sampled_upper":float(val(init)[0]),
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warm",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--vertices",type=Path,help="Joint moment vertices. Defaults to the full former corner.")
    parser.add_argument("--iters",type=int,default=48)
    parser.add_argument("--full-modes",type=int,default=2)
    parser.add_argument("--temps",default=".01,.002,.0004,.00005,.000006")
    args=parser.parse_args()
    packet=json.loads(args.warm.read_text())
    vertices=json.loads(args.vertices.read_text()) if args.vertices else [
        [centered(*u),centered(x,y)] for u,(x,y) in product(clip_triangle(),product(X,Y))]
    corners=np.asarray([[[float(Q(x)) for x in row] for row in item] for item in vertices])
    assert corners.ndim==3 and corners.shape[1:]==(2,3) and np.allclose(corners.sum(axis=2),0)
    candidate=fit(packet,corners,float(Q(packet["rate"])),args.iters,args.full_modes,
                  [float(q) for q in args.temps.split(",")])
    args.output.write_text(json.dumps(candidate,indent=2)+"\n")


if __name__=="__main__":
    main()
