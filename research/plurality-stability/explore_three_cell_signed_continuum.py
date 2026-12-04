"""Numerical joint radial and angular fit for neutral-label slices."""
from argparse import ArgumentParser

import numpy as np
from scipy.optimize import minimize
from scipy.special import ive, roots_legendre


def make_fit(rate, points, degree):
    nodes, gauss_weights = roots_legendre(points)
    radius = 3.5*(1+nodes)
    mass = 3.5*gauss_weights*radius*np.exp(-radius**2/2)
    d = 1-rate**2
    r2 = radius[:,None]**2+radius[None,:]**2
    kappa = rate*radius[:,None]*radius[None,:]/d
    m = np.arange(1,degree+1)[:,None,None]
    envelope = mass[:,None]*mass[None,:]*np.exp(-rate**2*r2/(2*d)+kappa)/d
    kernels = envelope*ive(np.arange(degree+1)[:,None,None],kappa)
    base_centers = np.array([0,2*np.pi/3,4*np.pi/3])
    slopes = np.array([1.,-1.,0.])
    center_slopes = np.array([0.,0.,-np.pi])
    def moments(v, phi=None):
        p = 1/3+v[:,None]*slopes
        caps = np.sin(np.pi*m*p)/(np.pi*m)
        dcaps = np.cos(np.pi*m*p)*slopes
        if phi is None:
            return p, caps, dcaps, None
        angle = phi[:,None]+base_centers+v[:,None]*center_slopes
        unit = np.exp(-1j*m*angle)
        c = caps*unit
        cv = (dcaps-1j*m*center_slopes*caps)*unit
        return p,c,cv,-1j*m*c
    ref = []
    for on in (False,True):
        p, c, _, _ = moments(np.zeros(points),np.zeros(points) if on else None)
        ref.append(np.sum(p*(kernels[0]@p))+2*np.sum((c.conj()*(kernels[1:]@c)).real))
    def fun(z, on):
        v = z[:points]
        p,c,cv,cp=moments(v,z[points:] if on else None)
        k0p=kernels[0]@p
        kc=kernels[1:]@c
        value = np.sum(p*k0p)+2*np.sum((c.conj()*kc).real)-ref[on]
        grad_v = 2*np.sum(k0p*slopes,axis=1)+4*np.sum((cv.conj()*kc).real,axis=(0,2))
        if on:
            grad_phi=4*np.sum((cp.conj()*kc).real,axis=(0,2))
            return -value,-np.r_[grad_v,grad_phi]
        return -value,-grad_v
    return radius,mass,fun


def search(rate, points, degree, reserve, starts, phase):
    R,mass,fun=make_fit(rate,points,degree)
    n=len(mass)
    rng=np.random.default_rng(74631)
    def energy(x): return np.dot(mass,x[:n]**2)-reserve
    def balance(x): return mass@x[:n]
    zeros=np.zeros(n if phase else 0)
    cons=(
        dict(type="eq",fun=balance,jac=lambda x:np.r_[mass,zeros]),
        dict(type="ineq",fun=energy,jac=lambda x:np.r_[2*mass*x[:n],zeros]),
    )
    limits=[(-1/3,1/3)]*n+([(-np.pi,np.pi)]*n if phase else [])
    best=None
    for j in range(starts):
        w=np.tanh(3*(R-1.177)) if j==0 else np.cos(rng.uniform(.25,7)*R+rng.uniform(-np.pi,np.pi))
        w-=np.dot(w,mass)/np.sum(mass)
        w*=.32/max(abs(w))
        x=np.r_[w,zeros]
        out=minimize(fun,x,args=(phase,),jac=True,constraints=cons,bounds=limits,
            method="SLSQP",options=dict(maxiter=120,ftol=2e-10))
        if abs(balance(out.x))<2e-8 and energy(out.x)>-2e-8:
            value=(-out.fun,float(energy(out.x)+reserve),bool(out.success))
            best=max(best,value) if best is not None else value
        print(rate,reserve,phase,j,"gap",-out.fun,"energy",energy(out.x)+reserve,
              "balance",balance(out.x),out.status,flush=True)
    return best


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--rates",type=float,nargs="+",default=[.90,.95])
    p.add_argument("--energies",type=float,nargs="+",default=[.02,.04])
    p.add_argument("--points",type=int,default=80)
    p.add_argument("--degree",type=int,default=36)
    p.add_argument("--starts",type=int,default=4)
    a=p.parse_args()
    for r in a.rates:
        for e in a.energies:
            for phase in (False,True):
                print("Best",r,e,phase,search(r,a.points,a.degree,e,a.starts,phase),flush=True)
