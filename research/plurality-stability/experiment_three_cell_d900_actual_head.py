"""Bounded exact-head aligned-arc scout at .920 and .950."""
import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy.linalg import eigh,null_space
from scipy.optimize import LinearConstraint,minimize
from scipy.special import eval_laguerre, gammaln

from scan_three_cell_aligned_arc_objective import (
    CENTER, Objective, make_feasible, matrices, optimize,
)

ROOT = Path(__file__).resolve().parent
D900=next(x["direction"] for x in json.loads(
    (ROOT/"three_cell_sharp_angular_diagonal.json").read_text())["point_rank_one"]
    if Q(x["rate"])==Q(".90"))
CONTROL=json.loads((ROOT/"three_cell_equal_pair_aligned_refined_inputs.json").read_text())


def probe(edges):
    t=-np.log(edges[:-1])
    val=np.zeros(len(edges))
    for j,d in enumerate(D900,1):
        val[:-1]+=float(Q(d,2**24)*Q(".9")**j)*np.exp(-t)*(eval_laguerre(j-1,t)-eval_laguerre(j,t))
    return np.diff(val)


def project_control(edges):
    cuts=np.array(list(map(lambda q:float(Q(q)),CONTROL["survival"])))
    p=np.asarray(list(map(lambda q:float(Q(q)),CONTROL["single_label_mass"])))
    # Overlaps in survival coordinate carry ordinary radial mass.
    overlaps=np.maximum(0.,np.minimum(edges[:-1,None],cuts[None,:-1])
                        -np.maximum(edges[1:,None],cuts[None,1:]))
    v=(overlaps@p)/(-np.diff(edges))
    return make_feasible(np.column_stack((v,(1-v)/2,(1-v)/2))-CENTER,-np.diff(edges))


def modes(K,weights,phi):
    row=K[1:].sum(axis=2)
    m=np.arange(1,len(K))
    dh=2*(m%2==1).astype(float)
    db=2.25*(m%3!=0).astype(float)
    dsharp=6*(db-dh)@row
    Kxi=np.einsum("m,mst->st",4*dh-3*db,K[1:])
    Apair=K[0]+Kxi
    dpair=dsharp+Kxi.sum(axis=1)
    H=K[0]+np.einsum("m,mst->st",(m*np.pi*np.cos(m*np.pi/3))**2,K[1:])
    H-=np.diag(((m*np.pi*np.sin(m*np.pi/3))**2)@row)
    result={}
    V=[]
    for name,F,d in (("diagonal",K[0],dsharp),("paired",Apair,dpair),("hessian",H,dpair)):
        assert np.min(d)>0
        std=np.sqrt(d)
        X=F/std[:,None]/std[None,:]
        mass=weights/std
        rawphi=phi/std
        P=null_space(mass[None,:])
        u=P.T@rawphi
        Q0=null_space(np.stack((mass,rawphi)))
        vals,eig=eigh(P.T@X@P)
        v=eig[:,-1]
        free=np.linalg.norm(P@v)
        angle=abs(u@v)/np.linalg.norm(u)/free
        qvals=eigh(Q0.T@X@Q0,eigvals_only=True)
        mode=P@v/std
        V.append(mode)
        result[name]={"leading_eigenvalues":vals[-5:][::-1].tolist(),
                      "D900_null_eigenvalues":qvals[-3:][::-1].tolist(),
                      "probe_alignment":float(angle),
                      "top_mode":mode.tolist()}
    return result,V


def optimize_fixed(obj,weights,phi,x,y,initial=None,iters=80):
    root=np.sqrt(weights)
    N=len(root)
    mat=np.vstack((np.kron(root[None,:],np.eye(2)),np.kron((phi/root)[None,:],np.eye(2))))
    b=np.array([0.,0.,x,y-x])
    cons=[LinearConstraint(mat,b,b),LinearConstraint(np.repeat(np.eye(N),2,axis=1),-np.inf,CENTER*root)]
    bounds=[(-CENTER*w,2*CENTER*w)for w in np.repeat(root,2)]
    def f(v):
        q=v.reshape(N,2)/root[:,None]
        z=np.column_stack((q,-q.sum(axis=1)))
        g,grad=obj.gain_and_gradient(z)
        return -100*g,(-100*(grad[:,:2]-grad[:,2,None])/root[:,None]).ravel()
    v0=np.zeros(2*N) if initial is None else (initial[:,:2]*root[:,None]).ravel()
    fit=minimize(lambda v:(float(v@v),2*v),v0,jac=True,method="SLSQP",
                 constraints=cons,bounds=bounds,options={"ftol":5e-14,"maxiter":120})
    assert np.max(np.abs(mat@fit.x-b))<1e-8, (x,y,fit.message,np.max(np.abs(mat@fit.x-b)))
    result=minimize(f,fit.x,jac=True,method="SLSQP",constraints=cons,bounds=bounds,
                    options={"ftol":3e-13,"maxiter":iters})
    q=result.x.reshape(N,2)/root[:,None]
    z=np.column_stack((q,-q.sum(axis=1)))
    s=CENTER+z
    return {"target":[x,y],"moment_norm":float(np.linalg.norm([x,y-x,-y])),
            "gain":obj.gain_and_gradient(z)[0],"success":bool(result.success),"iterations":int(result.nit),
            "balance_error":float(np.max(np.abs(weights@z))),
            "probe_error":float(np.max(np.abs(phi@z-np.asarray([x,y-x,-y])))),
            "minimum_width":float(s.min()),"maximum_width":float(s.max()),
            "mixing":float(1-weights@np.sum(s*s,axis=1)),
            "profile":s.tolist()}


def scan(rate, output):
    # Near-origin panels detect the obstruction known at .9613.
    panel_cuts={Q(k,56)for k in range(57)}|{1-Q(2)**(-k)for k in range(6,19)}
    panel_cuts|={Q(2)**(-k)for k in range(7,15)}
    edges=np.asarray(list(map(float,sorted(panel_cuts,reverse=True))))
    w=-np.diff(edges)
    phi=probe(edges)
    assert abs(phi.sum())<1e-14
    K,tail=matrices(rate,edges)
    objective=Objective(K,w)
    exact=CENTER+3*(np.arccos(-rate)**2-np.arccos(rate/2)**2)/(4*np.pi**2)
    error=exact-objective.simplex_head()
    assert -3e-13<=error<=tail+3e-13
    diagnostic,axes=modes(K,w,phi)
    print(rate,"panels",len(w),"tail",tail,"simplex head error",error,flush=True)
    for name,diag in diagnostic.items():
        print(rate,name,"eigen",diag["leading_eigenvalues"][:3],"D900 null",
              diag["D900_null_eigenvalues"][:2],"alignment",diag["probe_alignment"],flush=True)
    start={ "control9613":project_control(edges),
       "angle_rank1":make_feasible(axes[1][:,None]*np.array([[1.,-.5,-.5]]),w)*.65,
       "local_exact":make_feasible(axes[2][:,None]*np.array([[1.,-.5,-.5]]),w)*.45 }
    unrestricted=[]
    for name,z in start.items():
        vr,trial,success,nit=optimize(objective,z,65)
        unrestricted.append(dict(name=name,initial=objective.gain_and_gradient(z)[0],
                                 gain=vr,success=success,iterations=nit,
                                 moment_norm=float(np.linalg.norm(phi@trial)),
                                 profile=(CENTER+trial).tolist()))
        print(rate,"global",name,"initial",unrestricted[-1]["initial"],
              "gain",vr,"success",success,"nit",nit,flush=True)
    spec=((.005,.00255),(.020,.026),(.050,.035),(.090,.135),(.16,.080),
          (.218,.110),(.19,.1843),(.28,.182))
    fixed=[]
    for x,y in spec:
        f=optimize_fixed(objective,w,phi,x,y,iters=68)
        fixed.append(f)
        print(rate,"fixed",x,y,"norm",f["moment_norm"],"gain",f["gain"],
              "success",f["success"],"err",max(f["balance_error"],f["probe_error"]),
              "mix",f["mixing"],flush=True)
    result = dict(rate=rate, edges=edges.tolist(), tail=tail,
        nmax=int(np.ceil(np.log(2e-12/(1+rate))/np.log(rate))),mmax=len(K)-1,
        simplex_head_error=error, diagnostic=diagnostic, unrestricted=unrestricted, cases=fixed)
    if output is not None:
        output.write_text(json.dumps(result, separators=(",", ":")) + "\n")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rate", type=float, choices=(.920, .950))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    scan(args.rate, args.output)
