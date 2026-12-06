"""Floating-point winner ascent on one joint D900 moment fibre."""

import json
from pathlib import Path
import numpy as np
from scipy.special import ive, eval_laguerre
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, kron, eye
from check_three_cell_d900_joint_moment_0920 import directions

rate = 0.920
d = 1-rate**2
nangle = 48
nh = 30
h = 0.04
fit = json.loads(Path(__file__).with_name(
    "three_cell_joint_polar_interpolation_pilot.json"
).read_text())
knots = np.array(fit["survival_edges"])
ref = np.array(fit["widths"])
end = np.unique(np.r_[np.arange(151)*h, np.sqrt(-2*np.log(knots[knots>0])), 6.5])
end = end[end <= 6.5]
nr = end.size - 1
ng = nr * nangle
print("Radial cells", nr, "angular cells", nangle, flush=True)
x, q = np.polynomial.legendre.leggauss(12)
radii = (end[1:, None]+end[:-1, None])/2+x[None,:]*(end[1:,None]-end[:-1,None])/2
wv = q[None,:]*(end[1:,None]-end[:-1,None])/2*radii*np.exp(-radii**2/2)
rm = np.sum(wv,axis=1)
phi = np.array([sum(float(coef)*eval_laguerre(j,radii**2/2)
                      for j,coef in enumerate(row,1)) for row in directions()])
pp = np.einsum('br,ibr->ib',wv,phi)
nodes = np.arange(301)*h/2
carrier = np.zeros((nodes.size,nr))
for j in range(nr):
    c = int(radii[j,0]/h)
    if c>=150:
        continue
    u = radii[j]/h - c
    s0,s1,s2 = np.array([(1-u)**2,2*u*(1-u),u*u])@wv[j]
    carrier[2*c:2*c+3,j] += [s0-s1/2,2*s1,s2-s1/2]
arg = rate / d * nodes[:,None]*nodes[None,:]
pref = np.exp(arg-rate**2/d*(nodes[:,None]**2+nodes[None,:]**2)/2)/d
kernels = [carrier.T @ (pref*ive(m,arg)) @ carrier for m in range(nh+1)]
theta = (np.arange(nangle)+.5)/nangle
k = np.arange(nh+1)
probe = np.sinc(k/nangle)[None,:]*np.exp(-2j*np.pi*theta[:,None]*k)/nangle
norm = np.ones(nh+1)
norm[1:] = 2

def smooth(a):
    ah=np.einsum('jki,km->jmi',a,probe)
    ka=np.einsum('mjk,kmi->jmi',kernels,ah)
    energy=np.sum(np.real(ah.conj()*ka)*norm[None,:,None])
    grad=2*np.real(np.einsum('jmi,km,m->jki',ka,probe.conj(),norm))
    return energy,grad

ang_bins=np.arange(nangle+1)/nangle
r_survival = np.exp(-((end[1:]+end[:-1])/2)**2/2)
p = ref[np.clip(np.searchsorted(-knots,-r_survival,side='right')-1,0,ref.shape[0]-1)]
edges = np.c_[np.zeros(nr), np.cumsum(p,axis=1)]
simplex = 1/3+3*(np.arccos(-rate)**2-np.arccos(rate/2)**2)/(4*np.pi**2)
Aeq_top = kron(eye(ng),np.ones((1,3)),format='csr')
geometric = []
for density in (rm, *pp):
    row = np.repeat(density/nangle,nangle)
    geom = np.zeros((2,ng,3))
    geom[0,:,0],geom[1,:,2] = row,row
    geometric.extend(geom.reshape(2,-1))
# Numerical search imposes common physical probes and exact finite-cell quotas.
from scipy.sparse import vstack
Aeq = vstack((Aeq_top,csr_matrix(geometric)),format='csr')
for mode in ('consecutive','twisted','reversed'):
    if mode=='consecutive':
        phase = np.zeros((nr,1))
        order = np.arange(3)
    elif mode=='twisted':
        phase = ((np.arange(nr)%9)/17)[:,None]
        order = np.arange(3)
    else:
        phase = ((np.arange(nr)%6)/10)[:,None]
        order = np.array([2,1,0])
    edges = np.c_[np.zeros(nr),np.cumsum(p[:,order],axis=1)]+phase
    init = np.zeros((nr,nangle,3))
    for m in (-1,0,1):
        for j,i in enumerate(order):
            init[:,:,i] += nangle*np.maximum(0,np.minimum(ang_bins[1:],edges[:,[j+1]]-m)
                                             -np.maximum(ang_bins[:-1],edges[:,[j]]-m))
    a=init
    exact = Aeq@init.ravel()
    target=np.r_[np.ones(ng),[1/3,1/3],exact[ng+2:]]
    print(mode, "head",
          [target[ng+2],-target[ng+3],target[ng+4],-target[ng+5]],
          'mass discrepancy',max(abs(exact[ng:ng+2]-1/3)),flush=True)
    for it in range(25):
        energy,grad=smooth(a)
        res=linprog(-grad.ravel(),A_eq=Aeq,b_eq=target,bounds=(0,1),
                    method='highs-ds', options={'dual_feasibility_tolerance':1e-8,
                                               'primal_feasibility_tolerance':1e-8})
        if not res.success:
            print(it,res.message,flush=True)
            break
        new=res.x.reshape(a.shape)
        margin=np.sum(grad*(new-a))
        print(mode,it,energy-simplex,margin,np.count_nonzero((new>1e-7)&(new<1-1e-7)),flush=True)
        a=new
        if it>0 and margin<1e-9:
            break
    print(mode, 'final gain', smooth(a)[0]-simplex, flush=True)
