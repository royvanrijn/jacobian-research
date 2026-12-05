"""Numerical fixed-reference test of the per-label convex screen at rate .95."""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import json

from flint import ctx
import numpy as np
from scipy.linalg import eigh, null_space
from scipy.optimize import minimize, LinearConstraint
from scipy.special import comb, eval_genlaguerre, eval_laguerre, roots_legendre
from scipy.stats import norm

from check_three_cell_sharp_aligned_pair import lower_rows, WITNESSES
from scan_three_cell_aligned_arc_objective import Objective, make_feasible, matrices

INPUT = Path(__file__).with_name("three_cell_radial_flux_95_numerical.json")


def setup(r):
    n_p=48
    edges=np.linspace(1.,0.,n_p+1)
    t=np.r_[-np.log(edges[:-1]),np.inf]
    K,polar_tail=matrices(r,edges)
    m=np.arange(1,len(K))
    h=8*(m%2==1)-27/4*(m%3!=0)
    aug=K[0]+np.einsum("m,mij->ij",h,K[1:])
    bank=json.loads(WITNESSES.read_text())
    rc=next(j for j in bank["checks"] if Q(j["lower"])==Q(j["upper"])==Q(str(r)))
    N=rc["N"]
    v=np.asarray(rc["probes"][0])/2**24
    c=float(Q(rc["c"]))
    tau=float(Q(rc["tau"][0]))
    ctx.prec=120
    W=np.zeros(n_p)
    j=0
    q65,w65=roots_legendre(64)
    tt=np.minimum(t,70)
    for a,b,w,origin in lower_rows(Q(str(r)),rc["refinement"]):
        a,b=float(a),float(b) if b is not None else np.inf
        for j in range(n_p):
            l,u=max(t[j],a),min(t[j+1],b)
            if u<=l:
                continue
            if origin:
                assert np.isfinite(u)
                qr=(l+u)/2+(u-l)*q65/2
                W[j]+=float(w)*np.sum(np.sqrt(qr)*np.exp(-qr)*w65)*(u-l)/2
            else:
                W[j]+=float(w)*(np.exp(-l)-np.exp(-u))
    B=np.zeros(n_p)
    for j in range(n_p):
        a,b=tt[j],tt[j+1]
        qr=(a+b)/2+(b-a)*q65/2
        qf=np.array([r**k*eval_laguerre(k,qr) for k in range(1,N+1)])
        qo=np.array([r**(k+.5)*np.sqrt(qr)*eval_genlaguerre(k,1,qr) for k in range(N)])
        B[j]=np.sum((v@np.concatenate((qf,qo),axis=0))*np.exp(-qr)*w65)*(b-a)/2
    P=tau*np.outer(B,B) + np.diag(c*W) - aug
    return K,edges,P,B,polar_tail

class New(Objective):
    def __init__(self,kernels,weights,correction):
        super().__init__(kernels,weights)
        self.correction=correction

    def gain_and_gradient(self,z):
        g,grad=super().gain_and_gradient(z)
        return g+(z*(self.correction@z)).sum(),grad+2*self.correction@z

def tangent(O):
    root=np.sqrt(O.weights)
    b=null_space(root[None,:])/root[:,None]
    squares=O.frequency[:,0,0]**2
    H=O.kernels[0]+np.einsum("m,mij->ij",squares*O.cosine[:,0,0]**2,O.kernels[1:])
    H-=np.diag(squares*O.sine[:,0,0]**2@O.row_sums[1:])
    H+=O.correction
    e,V=eigh(b.T@H@b)
    q=b@V[:,-1]
    return e[-5:],q/np.max(np.abs(q))


r=.95
K,edges,P,B,polar_tail=setup(r)
mass=-np.diff(edges)
root=np.sqrt(mass)
N=len(mass)
base=Objective(K,mass)
data=json.loads(INPUT.read_text())
assert len(data["shape"])==N
scale=data["scale"]
bank=[np.column_stack((q,-q.sum(axis=1)))/scale
      for q in map(np.asarray,data["seeds"])]
u0=np.asarray(data["shape"])/scale
u0-=u0.mean()
p=norm.pdf(norm.ppf(1/3))
A=(np.sqrt(2/np.pi)/p/np.sqrt(1-r*r)-r)/(1-r)
L=A-1
allowed=2/9-.0072
axis1=np.array([1.,-1.,0.])/np.sqrt(2)
axis2=np.array([1.,1.,-2.])/np.sqrt(6)
t=np.linspace(0,np.pi,19,endpoint=False)
directions=np.cos(t)[:,None]*axis1+np.sin(t)[:,None]*axis2
J=48
radial_t=-np.log(edges[:-1])
ls=[]
for j in range(1,J+1):
    tail=edges[:-1]*(eval_laguerre(j,radial_t)-eval_laguerre(j-1,radial_t))
    ls.append(-np.diff(np.r_[tail,0.]))
ls=np.array(ls)
def q_matrix(lam):
    c=[]
    for j in range(1,J+1):
        m=np.arange(j+1)
        w=comb(2*m,m)*comb(2*j-2*m,j-m)/float(4**j)
        c.append(1/np.sum(w/(lam+2*m*r**(2*j-1)))-lam)
    return np.diag(mass)+(ls.T*np.array(c))@ls/lam

M=q_matrix(L)
Mt=q_matrix(L/2)
Rgap=K[0]-r*np.diag(mass)
dlower=.1498
rho=np.ones(N)
quota=np.kron(root[None,:],np.eye(2))
sums=np.repeat(np.eye(N),2,axis=1)
linear=[LinearConstraint(quota,0,0), LinearConstraint(sums,-np.inf,root/3)]
bounds=[(-r0/3,2*r0/3) for r0 in np.repeat(root,2)]

def lift(y):
    left=y.reshape(N,2)/root[:,None]
    return np.column_stack((left,-left.sum(axis=1)))

def drop(g):
    return ((g[...,:2]-g[...,2,None])/root[...,None]).reshape(-1,2*N)

def label_excess_and_slope(f):
    y=f+1/3
    frequency=np.pi*np.arange(1,len(K))[:,None,None]
    angles=frequency*y[None,:,:]
    sine=np.sin(angles)
    actions=K[1:]@sine
    radial=K[0]@y
    excess=np.sum(y*radial,axis=0)+np.sum(sine*actions,axis=(0,1))-1/9
    slope=2*(radial+np.sum(frequency*np.cos(angles)*actions,axis=0))
    return excess,slope


def constraints(y,mode):
    f=lift(y)
    variances=np.sum(mass[:,None]*f*f,axis=0)
    q0=np.r_[allowed-variances,2/3-.026-sum(variances)]
    if mode == "convex":
        q0=np.r_[q0,2*r/9-dlower+np.sum(f*(Rgap@f),axis=0)]
    elif mode == "aligned":
        q0=np.r_[q0,label_excess_and_slope(f)[0]+polar_tail-.16563]
    q1=1/3-np.sum((f@directions.T)*(M@f@directions.T),axis=0)
    q2=2/3-np.sum(f*(Mt@f))
    return np.r_[q0,q1,q2]

def jac_constraints(y,mode):
    f=lift(y)
    j0=-2*np.einsum("ic,cj->cij",mass[:,None]*f,np.eye(3))
    j0=np.concatenate((j0,j0.sum(axis=0,keepdims=True)))
    if mode == "convex":
        j0=np.concatenate((j0,2*np.einsum("ic,cj->cij",Rgap@f,np.eye(3))))
    elif mode == "aligned":
        j0=np.concatenate((j0,np.einsum("ic,cj->cij",label_excess_and_slope(f)[1],np.eye(3))))
    j1=-2*np.einsum("ic,cj->cij",M@f@directions.T,directions)
    j2=-2*(Mt@f)[None,:,:]
    return drop(np.concatenate((j0,j1,j2),axis=0))

def optimize(obj,z0,mode):
    u=constraints((z0[:,:2]*root[:,None]).ravel(),mode)
    if np.min(u)<0:
        z0=z0*.92
    def target(y):
        a,b=obj.gain_and_gradient(lift(y))
        return -a,-drop(b).ravel()
    c=linear[:]
    c.append(dict(type="ineq",fun=lambda y: constraints(y,mode),
                  jac=lambda y:jac_constraints(y,mode)))
    res=minimize(target,(z0[:,:2]*root[:,None]).ravel(),jac=True,method="SLSQP",
                 constraints=c,bounds=bounds,options={"ftol":2e-13,"maxiter":120})
    z=lift(res.x)
    feasibility_margin = min(
        float(np.min(z+1/3)),
        1e-8-float(np.max(np.abs(mass@z))),
        float(np.min(constraints(res.x,mode))),
    )
    return float(-res.fun),z,bool(res.success),feasibility_margin

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact-aligned", action="store_true",
                        help="also test the exact single-label aligned cut")
    args = parser.parse_args()
    rng=np.random.default_rng(4118)
    complement=np.eye(N)-np.outer(u0,B)
    obj=New(K,mass,complement.T@P@complement)
    eig,f=tangent(obj)
    seeds=[make_feasible(a*f[:,None]*np.array(v),mass)
           for a in (.07,.17,.3,.5,.75,1.) for v in ([1.,-.5,-.5],[1.,-1.,0.])]
    seeds.extend(make_feasible(rng.dirichlet([.25]*3,N)-1/3,mass) for _ in range(4))
    seeds.extend(bank)
    print("r=.95 floating point on 48 equal-mass panels")
    print("fixed-reference top local curvature",eig[-1])
    for mode in ("control","convex","aligned") if args.exact_aligned else ("control","convex"):
        res=[optimize(obj,q,mode) for q in seeds]
        feasible=[a for a in res if a[3] >= -1e-8]
        assert feasible
        gain,p,success,slack=max(feasible,key=lambda h:h[0])
        print("individual stability cut",mode,"starts",len(res),
              "numerically admissible",len(feasible),"best compressed gain",gain,
              "aligned gain",base.gain_and_gradient(p)[0],"solver success",success)
        y=p+1/3
        print("probe",B@p,"label excess",label_excess_and_slope(p)[0])
        if mode != "control":
            print("remaining individual impurities",np.sum(mass[:,None]*y*(1-y),axis=0))


if __name__=="__main__":
    main()
