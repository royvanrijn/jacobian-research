"""Floating-point PG10 and orbit-posterior CPQ comparison on the .15 ring pilot."""

from math import pi

import numpy as np
from scipy.special import ive, roots_legendre

r = .905
d = 1-r*r
M, N, Q = 64, 26, 3
edges = np.r_[-np.log1p(-np.arange(Q)/Q), 32.]
nodes, node_weights = roots_legendre(N)
t = np.concatenate([a+(nodes+1)*(b-a)/2 for a,b in zip(edges,edges[1:])])
weights = np.concatenate([node_weights*(b-a)/2 for a,b in zip(edges,edges[1:])])
T,S = t[:,None],t[None,:]
root = 2*np.sqrt(T*S)
radial_sum = 2*(T+S)
alpha = r*root/d
mode = np.arange(M+1)
I = ive(np.arange(M+3)[:,None,None],alpha)*np.exp(-(T+S)/d+alpha)/d
G0 = I[:M+1]
G1 = (I[1:M+2]+I[np.abs(mode-1)])*root/2
G2 = (I[2:M+3]+2*I[:M+1]+I[np.abs(mode-2)])*root**2/4
P = 4*(T*T+S*S)*G0+2*G2-2*radial_sum*G1
mult = np.r_[1,2*np.ones(M)]


def arc_coefficients(widths):
    start = 2*pi*np.array([-widths[0]/2,widths[0]/2,widths[0]/2+widths[1]])
    end = start+2*pi*widths
    harm = np.arange(1,M+1)[:,None]
    return np.r_[widths[None,:],
                 (np.exp(-1j*harm*start)-np.exp(-1j*harm*end))/(2j*pi*harm)]


def profile(amplitudes):
    widths = [np.array([1/3+a,1/3-a/2,1/3-a/2]) for a in amplitudes]
    return np.repeat(np.stack([arc_coefficients(w) for w in widths],axis=1),N,axis=1)


amplitude = np.array([.15,-.075,-.075])
f = profile(amplitude)[:M+1]
# Multiplication by exp(t) removes the receiving radial marginal.
u = np.einsum("mts,msi,s,t->mti", G0, f, weights, np.exp(t))
v = np.einsum("mts,msi,s,t->mti", P, f, weights, np.exp(t))
radial_weight = weights*np.exp(-t)
width = np.vstack((1/3+amplitude,1/3-amplitude/2,1/3-amplitude/2)).T
period = 2*pi/3
starts = -pi*width[:,0]
cuts = starts[:,None]+2*pi*np.c_[np.zeros(3), np.cumsum(width,axis=1)[:,:2]]
breaks = np.unique(np.r_[0, period, np.mod(cuts,period).reshape(-1),pi/3])
x,w = roots_legendre(32)
angles = np.concatenate([(b+a)/2+x*(b-a)/2 for a,b in zip(breaks[:-1],breaks[1:])])
angular_weight = np.concatenate([w*(b-a)/2/period for a,b in zip(breaks[:-1],breaks[1:])])


def psi(p, shell_cap):
    p = np.clip(p, 0, 1-1e-14)
    L = -np.log1p(-p)
    return 2*(2-(1-p)*(L*L+2*L+2))+p**3/(6*shell_cap**2)


def noncentral_shell_cap(center):
    bounds = [max(np.exp(-(1-z)**2*center**2/2),
                  np.sqrt(pi/(8*z))/center) for z in (1/3, 1/2, 2/3)]
    return min(1., *bounds)


def divide(a,b):
    return np.divide(a,b,out=np.zeros_like(a),where=b>1e-9)


columns = (
    "B", "int max score - F score", "int positive PG10 violation",
    "exact CPQ debit", "constant floor incoming benchmark",
    "actual orbit-Jensen debit", "least trace-matched transport debit",
    "binary spectator-only debit", "radial orbit-Jensen debit",
    "radial trace-matched transport debit", "radial binary spectator-only debit",
)
values = np.zeros(len(columns))
b_range = [np.inf,-np.inf]
for k,R0 in enumerate(t):
    shell = k//(Q//3*N)
    points = angles[:,None]+period*np.arange(3)[None,:]
    relative = np.mod(points-starts[shell],2*pi)
    label = np.sum(relative[:,:,None]>=2*pi*np.cumsum(width[shell])[:2],axis=2)
    transported = (label-np.arange(3)[None,:])%3
    onehot = np.eye(3)[transported]
    F = np.mean(onehot,axis=1)
    transports = (np.arange(3)[:,None]+np.arange(3)[None,:])%3
    E = np.exp(1j*points[:,:,None]*np.arange(M+1)[None,None,:])
    us = np.einsum("m,ajm,mi->aji",mult,E,u[:,k,:]).real
    vs = np.einsum("m,ajm,mi->aji",mult,E,v[:,k,:]).real
    us = np.take_along_axis(us,transports[None,:,:],axis=2)
    vs = np.take_along_axis(vs,transports[None,:,:],axis=2)
    W = np.mean(us,axis=1)
    Y = np.einsum("aji,ajk->aik",onehot,us)/3
    diag = np.diagonal(Y,axis1=1,axis2=2)
    K = diag.sum(axis=1)
    b = K-np.sum(F*W,axis=1)
    b_range[0] = min(b_range[0], float(b.min()))
    b_range[1] = max(b_range[1], float(b.max()))
    loss = W.max(axis=-1)-np.sum(F*W,axis=1)
    jref = (angles>pi/3).astype(int)
    ref = np.eye(3)[jref]
    a = 1-2*np.cos(angles[:,None]-period*np.arange(3)[None,:])
    regret = a[:,None,:]*(onehot-ref[:,None,:])
    exact = r*r/(2*d*d)*np.mean(np.sum(regret*vs,axis=2),axis=1)
    old = r*r/100*np.sum(a*(1-ref)*F,axis=1)
    m_mask = np.count_nonzero(F>1e-9,axis=1)==2
    idx = np.nonzero(m_mask)[0]
    j = np.argmax((1-ref)*F,axis=1)[idx]
    i = jref[idx]
    p = F[idx,i]
    m = F[idx,j]
    assert np.min(p)>0
    spec = W[idx,3-i-j]
    xmax = np.minimum.reduce([W[idx,i],K[idx],(p-W[idx,j]+K[idx])/2])

    moments = [b,loss,np.maximum(loss-b,0),exact,old]
    for cap in (1., noncentral_shell_cap(r*np.sqrt(2*R0/d))):
        incoming = a*(1-ref)*F*psi(divide(diag,F),cap)
        outgoing = -a*ref*(1-F)*psi(divide(W-diag,1-F),cap)
        jensen = r*r/2*np.sum(incoming+outgoing,axis=1)
        transport = np.zeros_like(angles)
        transport[idx] = r*r/2*m*(a[idx,j]*psi((K[idx]-xmax)/m,cap)
                                  -a[idx,i]*psi((W[idx,i]-xmax)/m,cap))
        binary = np.zeros_like(angles)
        binary[idx] = (r*r*m*np.minimum(a[idx,j],-a[idx,i])
                       *psi(np.maximum(1-spec/m,0)/2,cap))
        moments.extend((jensen,transport,binary))
    values += radial_weight[k]*np.stack(moments)@angular_weight
for key,val in zip(columns,values,strict=True):
    print(key, f"{val:.12g}")
print("pointwise b range at beta=0",b_range)
