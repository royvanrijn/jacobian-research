"""Hermite cut probes for oblique slices of the disk-with-sign-split-exterior partition."""
import argparse
import numpy as np
from scipy.special import ndtr, roots_legendre
from scipy.linalg import eigh

RADIUS=np.sqrt(2*np.log(3/2))

def jump_vector(u,slope):
    cut=-slope*u
    if abs(u)>=RADIUS:
        return np.array([cut]),np.array([[-1.,1.,0.]])
    b=np.sqrt(RADIUS*RADIUS-u*u)
    pts=np.array(sorted({-b,b,cut}))
    labels=[]
    for a,c in zip(np.r_[-np.inf,pts],np.r_[pts,np.inf]):
        m=(a+c)/2 if np.isfinite(a+c) else a+c
        labels.append(2 if abs(m)<b else int(m>cut))
    return pts,np.diff(np.eye(3)[labels],axis=0)

def nodes(angle,n):
    x,w=roots_legendre(n)
    x0=RADIUS*np.cos(angle)
    breaks=[-8.,-3.,-RADIUS,-x0,0.,x0,RADIUS,3.,8.]
    nodes=[]; mass=[]
    for a,b in zip(breaks,breaks[1:]):
        if b-a<1e-14:
            continue
        u=a+(b-a)*(x+1)/2
        nodes.extend(u)
        mass.extend(np.exp(-u*u/2)/np.sqrt(2*np.pi)*w*(b-a)/2)
    return np.array(nodes),np.array(mass)

def hermite_heads(u,angle,N):
    A=np.zeros((N,3,len(u)))
    for i,x in enumerate(u):
        t,j=jump_vector(x,np.tan(angle))
        d=np.exp(-t*t/2)/np.sqrt(2*np.pi)
        h=d
        prev=np.zeros_like(t)
        for k in range(N):
            A[k,:,i]=(h/np.sqrt(k+1))@j
            h,prev=(t*h-np.sqrt(k)*prev)/np.sqrt(k+1),h
    assert np.max(np.sum(A*A,axis=(0,1)))<=1+1e-9
    return A

def joint(u,masses,rho):
    da=1-rho*rho
    uu=u[:,None]*u[None,:]
    U=u[:,None]**2+u[None,:]**2
    return np.exp((2*rho*uu-rho*rho*U)/(2*da))*(masses[:,None]*masses[None,:])/np.sqrt(da)

def signed_cut_search(W,rng,tries=80):
    """Spectral directions and randomized single-flip descent give feasible cuts."""
    # Rescale rows to make small tail panels visible in the eigenvalue diagnostic.
    degree=-W.sum(axis=1)
    L=W+np.diag(degree)
    mag=np.sqrt(np.maximum(np.sum(np.abs(W),axis=1),1e-30))
    normalized=L/mag[:,None]/mag[None,:]
    val,V=eigh(normalized,subset_by_index=[0,5])
    n=len(mag)
    best=(0.,[0.]*n)
    for k in range(tries):
        v=V[:,k%len(val)]/mag if k<len(val) else rng.normal(size=n)
        z=np.where(v>0,1.,-1.)
        for _ in range(3*n):
            row=W@z
            gradient=z*row
            gradient[np.abs(row)<1e-30]=0
            idx=np.argmax(gradient)
            if gradient[idx]<1e-20:
                break
            z[idx]*=-1
        score=.25*(W.sum()-z@W@z)
        if score>best[0]+1e-18:
            best=(score,z.copy())
    return float(val[0]),best[0]

def probe(angle_deg,rho,n,N):
    angle=np.pi*angle_deg/180
    u,mass=nodes(angle,n)
    A=hermite_heads(u,angle,N)
    G=(A.transpose(0,2,1)@A).reshape(N,-1)
    co=np.arange(1,N+1)
    J=joint(u,mass,rho)
    # First comparison also probes the infinitesimal rotation kernel.
    rng=np.random.default_rng(433)
    progress=[]
    for c in [.999,.9,.5,0.,-.5,-.9,-1.]:
        W=(((rho*c)**co-rho**co)@G).reshape(len(u),len(u))
        # Measure pair violations in the central square; cut score uses all nodes.
        mask=np.abs(u)<=2
        peak=W[np.ix_(mask,mask)].max()
        W*=J
        np.fill_diagonal(W,0.)
        worst,best=signed_cut_search(W,rng)
        progress.append((c,float(peak),worst,best))
    print(angle_deg,rho,progress,flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--angles",type=float,nargs="+",default=[2,10,20,30,40,50,60,70,80,85,88])
    p.add_argument("--rates",type=float,nargs="+",default=[.6,.786,.9,.95])
    p.add_argument("--panels",type=int,default=10)
    p.add_argument("--orders",type=int,default=420)
    a=p.parse_args()
    for r in a.rates:
        for angle in a.angles:
            probe(angle,r,a.panels,a.orders)
