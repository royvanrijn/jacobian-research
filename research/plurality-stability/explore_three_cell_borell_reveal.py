"""Floating-point test of the single-posterior Borell dissipation."""
from argparse import ArgumentParser

import numpy as np
from scipy.special import ive, ndtr, ndtri, roots_hermitenorm, roots_legendre


def moments(time, sources, targets, degree):
    x, w = sources
    R = targets
    d = 1-time
    kappa = np.sqrt(time)*R[:,None]*x[None,:]/d
    weight = w*x/d*np.exp(-(x[None,:]-np.sqrt(time)*R[:,None])**2/(2*d))
    bessel = ive(np.arange(degree+2)[:,None,None],kappa)
    base = weight*bessel[:-1]
    deriv_kappa = np.concatenate((bessel[1:2],(bessel[:-2]+bessel[2:])/2),axis=0)
    radial = weight*(-time*R[None,:,None]/d*bessel[:-1]
                     +np.sqrt(time)*x[None,None,:]/d*deriv_kappa)
    return base, radial


def evaluate(time, rho, nodes=140, angles=96, degree=76, extent=7):
    points, weights = roots_legendre(nodes)
    R = (points+1)*extent/2
    w = weights*extent/2
    mass = w*R*np.exp(-R**2/2)
    m = np.arange(1,degree+1)
    phi = (np.arange(angles)+.5)*2*np.pi/angles
    oscillation = np.exp(1j*m[:,None]*phi)
    amplitude = np.sin(np.pi*m/3)/(np.pi*m)
    base, radial=moments(time,(R,w),R,degree)
    t = R**2/2
    phases={
        "simplex":np.zeros(nodes),
        "small_twist":.03*(t*t-4.5*t+3),
        "broad_twist":.20*(t*t-4.5*t+3),
        "log_twist":.6*np.log1p(t),
        "flipped_disk":np.where(t<.5,np.pi,0),
    }
    inner = (rho-time)/(1-time)
    values={}
    for name,phase in phases.items():
        factor = np.exp(-1j*m[:,None]*phase)*amplitude[:,None]
        pm = (base[1:]*factor[:,None,:]).sum(axis=2)
        dm = (radial[1:]*factor[:,None,:]).sum(axis=2)
        prob=base[0].sum(axis=1)[:,None]/3+2*(pm.T@oscillation).real
        dr=radial[0].sum(axis=1)[:,None]/3+2*(dm.T@oscillation).real
        dphi=2*((1j*m[:,None]*pm).T@oscillation).real/R[:,None]
        bnorm2=(1-time)/time*(dr**2+dphi**2)
        q=ndtri(np.clip(prob,1e-14,1-1e-14))
        i2=np.exp(-q*q)/(2*np.pi)
        raw=(i2-bnorm2)*np.exp(inner/(1+inner)*q*q)
        normalization=3/np.sqrt(1-inner**2)
        score=normalization*np.sum(mass*raw.mean(axis=1))
        negative=normalization*np.sum(mass*np.minimum(raw,0).mean(axis=1))
        if negative < -max(1e-9,1e-3*abs(score)):
            raise ValueError(f"Unresolved polar quadrature for {name} at t={time}")
        values[name]=score
    # Outer slab labels are exact halfspaces in every conditional window.
    x, w = roots_hermitenorm(2*nodes)
    edge = ndtri(2/3)
    lower = (-edge-np.sqrt(time)*x)/np.sqrt(1-time)
    upper = (edge-np.sqrt(time)*x)/np.sqrt(1-time)
    p = ndtr(upper)-ndtr(lower)
    b = (np.exp(-lower**2/2)-np.exp(-upper**2/2))/np.sqrt(2*np.pi)
    v = ndtri(np.clip(p,1e-14,1-1e-14))
    integral = ((np.exp(-v*v)/(2*np.pi)-b*b)*np.exp(inner/(1+inner)*v*v))
    values["slabs"] = (w@integral)/np.sqrt(2*np.pi*(1-inner**2))
    return values


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--rho",type=float,default=.9)
    p.add_argument("--times",type=float,nargs="+",default=[.005,.03,.10,.25,.50,.70,.85,.90])
    p.add_argument("--nodes",type=int,default=140)
    p.add_argument("--angles",type=int,default=96)
    p.add_argument("--degree",type=int,default=76)
    a=p.parse_args()
    for t in a.times:
        values=evaluate(t,a.rho,a.nodes,a.angles,a.degree)
        ref=values.pop("simplex")
        print(t,ref,{k:round(v-ref,10) for k,v in values.items()},flush=True)
