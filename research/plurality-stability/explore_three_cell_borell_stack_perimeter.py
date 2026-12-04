"""Floating-point smoothed graph perimeter for equal-width twists."""

import argparse
import numpy as np
from scipy.special import ive, ndtri, roots_laguerre, roots_legendre


def graph_area(s, twist, radial_nodes, angle_nodes, modes, source_nodes):
    h = np.exp(-s)
    d = 1-h*h
    base, bw = roots_laguerre(radial_nodes)
    radius = np.sqrt(2*base)
    theta = 2*np.pi*np.arange(angle_nodes)/angle_nodes
    n, w = roots_legendre(source_nodes)
    R = 5*(n+1)
    source_weight = 5*w*R/d
    argument = h*radius[:,None]*R[None,:]/d
    prefactor = np.exp(-(R[None,:]-h*radius[:,None])**2/(2*d))*source_weight
    source_grad = h*R[None,:]/d
    base_grad = h*h*radius[:,None]/d
    time = R*R/2
    phase = twist*(time*time-4.5*time+3)
    p = np.full((len(radius),angle_nodes),1/3)
    pr = np.zeros_like(p)
    pa = np.zeros_like(p)
    for m in range(1,modes+1):
        if m % 3 == 0:
            continue
        bessel = ive(m,argument)
        radial = prefactor*bessel
        radial_derivative = prefactor*(source_grad*(ive(m-1,argument)+ive(m+1,argument))/2
                                       -base_grad*bessel)
        basis = np.exp(-1j*m*phase)
        weight = 2*np.sin(m*np.pi/3)/(m*np.pi)
        state = (radial@basis)[:,None]*np.exp(1j*m*theta[None,:])
        p += weight*state.real
        pr += weight*((radial_derivative@basis)[:,None]*np.exp(1j*m*theta[None,:])).real
        pa += weight*(1j*m*state).real
    v = ndtri(np.clip(p,1e-15,1-1e-15))
    phi = np.exp(-v*v/2)/np.sqrt(2*np.pi)
    return 2*np.sum(bw*np.mean(np.sqrt(phi*phi+pr*pr+(pa/radius[:,None])**2),axis=1))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--times",nargs="+",type=float,default=(.2,.35,.5,.75,1,1.25,1.5,2))
    parser.add_argument("--twist",type=float,default=.035)
    parser.add_argument("--radial",type=int,default=64)
    parser.add_argument("--angle",type=int,default=144)
    parser.add_argument("--modes",type=int,default=72)
    parser.add_argument("--source",type=int,default=260)
    args=parser.parse_args()
    for s in args.times:
        p = graph_area(s,0,args.radial,args.angle,args.modes,args.source)
        a = graph_area(s,args.twist,args.radial,args.angle,args.modes,args.source)
        print(s,"simplex",p,"twist",a,"difference",a-p,flush=True)
