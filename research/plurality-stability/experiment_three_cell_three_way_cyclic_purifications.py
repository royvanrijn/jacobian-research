'''Floating matched cyclic purification experiment on a balanced ordinary F_delta realization.'''
import argparse
import numpy as np
from scipy.special import ive

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--rings', type=int, default=72)
parser.add_argument('--angles', type=int, default=432)
parser.add_argument('--modes', type=int, default=40)
parser.add_argument('--phases', type=int, default=24)
parser.add_argument('--r', type=float, default=.905)
args = parser.parse_args()
r, nr, nt, mmax = args.r, args.rings, args.angles, args.modes
assert nr % 3 == nt % 3 == 0
assert 3*mmax < nt
om = np.exp(2j*np.pi/3)
theta = 2*np.pi*(np.arange(nt)+.5)/nt
radius = np.sqrt(-2*np.log1p(-(np.arange(nr)+.5)/nr))
d = 1-r*r
arg = r*radius[:, None]*radius[None, :]/d
exp = np.exp(arg-r*r*(radius[:, None]**2+radius[None, :]**2)/(2*d))/(d*nr**2)
K = exp[None,:,:]*ive(np.arange(mmax+1)[:,None,None],arg)
ms = np.arange(-mmax,mmax+1)
Ks = K[np.abs(ms)]
bins = ms % nt
def energies(z):
    cs = np.fft.fft(z,axis=-1)[..., bins]/nt
    return (2/3)*np.einsum('...rm,mrs,...sm->...',cs.conj(),Ks,cs,optimize=True).real
def cross(z,w):
    cs = np.fft.fft(z,axis=-1)[..., bins]/nt
    ds = np.fft.fft(w,axis=-1)[..., bins]/nt
    return (2/3)*np.einsum('...rm,mrs,...sm->...',cs.conj(),Ks,ds,optimize=True).real
def roots(angle):
    return om**(np.floor(angle*3/(2*np.pi)+.5).astype(int) % 3)
T = np.broadcast_to(roots(theta),(nr,nt))
t_value = energies(T)
def palette(delta):
    a = np.array([roots(theta-delta), roots(theta), roots(theta+delta)])
    return a, np.broadcast_to(a.mean(axis=0), (nr, nt))

lo,hi=0.1,.52
for _ in range(24):
    delta=(lo+hi)/2
    A,F=palette(delta)
    if t_value-energies(F)<.06:
        lo=delta
    else:
        hi=delta
# Resolve a target mixture on this angular grid explicitly.
delta=(lo+hi)/2
A,F=palette(delta)
t_value, f_value = t_value+1/3, energies(F)+1/3
L = t_value-f_value
i = np.repeat(np.arange(3),nr//3)
slot = np.floor((theta+np.pi/3)*3/(2*np.pi)).astype(int) % 3
z = A[(i[:,None]+slot[None,:])%3,np.arange(nt)]
mean = np.mean(z)
h = z-F
B = energies(h)
all_distinct = np.abs(F[0]) < 1e-6
mixed = np.any(np.abs(A-F[None,0,:]) > 1e-6, axis=0)
D2 = np.mean(mixed & ~all_distinct)
D3 = np.mean(all_distinct)
M = 2*np.mean(np.abs(h)**2)/3
trace_value = lambda c: c*sum(np.sum(K[abs(m)])*M*M/(m*m) for m in ms if m%6==1)
print(f'r={r} grid=({nr},{nt},|m|≤{mmax}) delta={delta:.9g} mean={abs(mean):.3g}')
print(f'S(T)≈{t_value:.10f} L≈{L:.10f} B≈{B:.10f} M≈{M:.8g} D2≈{D2:.8g} D3≈{D3:.8g}')
print(f'CG2≈{trace_value(9/(2*np.pi**2)):.10g} PG4≈{trace_value(243/(32*np.pi**2)):.10g}')
gs=[]; dg=[]; gauges={k:[] for k in (-5,-2,1,4,7)}
GA = np.array([om**j*np.roll(z,j*(nt//3),axis=-1) for j in range(3)])
assert np.max(np.abs(GA.mean(axis=0)-F))<1e-12
angles=np.arange(nt)
for ph in .001234+2*np.pi*(np.arange(args.phases)+.5)/args.phases:
    ordering = np.argsort((A*np.exp(-1j*(theta+ph))).real,axis=0,kind='stable')
    gs.append(np.broadcast_to(np.take_along_axis(A,ordering,axis=0)[:,None,:],(3,nr,nt)))
    v = np.stack([np.take_along_axis(A,np.roll(np.arange(3),k)[:,None],axis=0) for k in range(3)])
    # For type 2+1 each cyclic permutation gives one minority slot.
    # This example has D3=0, so no opposite-chirality constraint is needed.
    vh = (om**(-np.arange(3))[None,:,None]*v).mean(axis=1)
    vi = np.argmax((vh*np.exp(-1j*(theta+ph))).real,axis=0)
    dg.append(np.broadcast_to(v[vi,:,angles].T[:,None,:],(3,nr,nt)))
    for k in gauges:
        et=np.floor(3*(k*theta+ph)/(2*np.pi)).astype(int)%3
        gauges[k].append(np.array([GA[(j+et)%3,:,angles].T for j in range(3)]))
for name,g in [('sort',gs),('slot DFT',dg),*(('gauge '+str(k),v) for k,v in gauges.items())]:
    g=np.asarray(g)
    a=g-F
    assert np.max(np.abs(a.mean(axis=1)))<1e-10
    assert np.max(np.abs(g-om*np.roll(g,nt//3,axis=-1)))<1e-10
    q=energies(a)
    c=2*cross(a,F)
    v=q+c
    p,j=np.unravel_index(np.argmax(v),v.shape)
    print(f'{name:>9}: avg perturbation {q.mean():.9g} max gain {v[p,j]:.9g} slot gains {v[p]} cross {c[p]}')
