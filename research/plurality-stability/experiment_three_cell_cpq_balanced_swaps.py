"""Floating-point CPQ diagnostics for exactly balanced polar swaps."""

import os
from math import pi
from itertools import permutations
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.special import ive, roots_legendre

r=.905;d=1-r*r
M=int(os.getenv('PISCAL_FOURIER','64'))
N=int(os.getenv('PISCAL_RADIAL','26'))
Q=int(os.getenv('PISCAL_RADIAL_PANELS','3'))
if Q < 3 or Q % 3:
    raise ValueError('Number of equal-mass radial panels must be divisible by 3.')
edges=np.r_[-np.log1p(-np.arange(Q)/Q),32.]
shells=np.repeat(np.arange(3),Q//3)
gl,gw=roots_legendre(N)
t=np.concatenate([a+(gl+1)*(b-a)/2 for a,b in zip(edges,edges[1:])])
weights=np.concatenate([gw*(b-a)/2 for a,b in zip(edges,edges[1:])])
T,S=t[:,None],t[None,:]
root=2*np.sqrt(T*S); s=2*(T+S)
a=2*T;b=2*S
alpha=r*root/d
m=np.arange(M+3)
I=ive(m[:,None,None],alpha)*np.exp(-(T+S)/d+alpha)/d
G0=I[:M+1]
G1=(I[1:M+2]+I[np.abs(np.arange(M+1)-1)])/2*root
G2=(I[2:M+3]+2*I[:M+1]+I[np.abs(np.arange(M+1)-2)])/4*root**2
W=s*G0
J=s*G1
P=(a*a+b*b)*G0+2*G2-2*s*G1
S1=(2*r*d*G0+(1+r*r)*G1-r*W)/d**2
Lam=4*G0-(W-2*r*G1)/d
coefW=weights[:,None]*weights[None,:]
mult=np.r_[1,2*np.ones(M)]
data=np.stack([m[:,None,None]*k*coefW for m,k in
    [(mult,G0),(mult,S1),(mult,Lam),(mult,J),(mult,P)]])
Pdata=data[4]

def coef(p,alpha=0):
    a=alpha+2*pi*np.array([-p[0]/2,p[0]/2,p[0]/2+p[1]])
    b=a+2*pi*np.array(p)
    mm=np.arange(1,M+2)
    F=(np.exp(-1j*mm[:,None]*a)-np.exp(-1j*mm[:,None]*b))/(2j*pi*mm[:,None])
    return np.r_[np.array(p)[None,:],F]
pT=(1/3,1/3,1/3)
Tcoef=coef(pT)

def bilinear(A,B,K):
    return np.einsum("mij,mil,mjl->",K,A,B.conjugate()).real

def profile(x,alpha=None,sign=(1,1,1)):
    if alpha is None:alpha=np.zeros(3)
    p=[(1/3+v,1/3-v/2,1/3-v/2) for v in x]
    a=np.stack([coef(pp,ang*direction) if direction==1 else coef(pp,ang*direction).conjugate()
                for pp,ang,direction in zip(p,alpha,sign)],axis=1)
    return np.repeat(a[:,shells,:],N,axis=1)

def orbit_counts(v,theta0=0,sign=1):
    pp=np.array([1/3+v,1/3-v/2,1/3-v/2])
    cuts=theta0+2*pi*np.array([-pp[0]/2,pp[0]/2,pp[0]/2+pp[1]])
    cut=np.sort(np.r_[0,np.mod(sign*cuts,2*pi/3),2*pi/3])
    lo=cut[:-1];hi=cut[1:]
    ang=(lo+hi)/2
    pts=sign*(ang[:,None]+2*pi*np.arange(3)[None,:]/3)
    labels=((np.mod(pts-cuts[0],2*pi)>=2*pi*pp[0]).astype(int)+
            (np.mod(pts-cuts[0],2*pi)>=2*pi*(pp[0]+pp[1])).astype(int))
    op=(labels-np.roll(labels,1,axis=1))%3
    n0=np.all(op==0,axis=1)
    n1=np.all(op==1,axis=1)
    n2=np.all(op==2,axis=1)
    wt=(hi-lo)/(2*pi/3)
    return wt@(~(n0|n1|n2)),wt@(n0|n2)

def envelope(x,alpha=None,sign=(1,1,1)):
    if alpha is None:alpha=np.zeros(3)
    mn=np.array([orbit_counts(v,z*direction,direction) for v,z,direction in zip(x,alpha,sign)])
    xx=pi*mn[:,0]/3
    yy=pi*mn.sum(axis=1)/3
    val=(2*yy+np.sin(yy)+np.sqrt(3)*(1-np.cos(yy))-xx-2*np.sin(xx))/pi
    return np.mean(val),mn

ref=np.repeat(Tcoef[:,None,:],len(t),axis=1)
dref=np.array([bilinear(ref[:M+1],ref[:M+1],k) for k in data])
def actual_incoming(x,angs,sign=(1,1,1)):
    if angs is None:angs=np.zeros(3)
    val=0.
    for p0,phi,direction in zip(x,angs,sign):
        p=np.array([1/3+p0,1/3-p0/2,1/3-p0/2])
        edges=phi*direction+2*pi*np.r_[0,np.cumsum(p)]-pi*p[0]
        for j in range(3):
            bj=2*pi*j/3
            L,H=edges[j:j+2]
            if direction==-1:
                L,H=-H,-L
            primitive=lambda t:(t-2*np.sin(t-bj))/(2*pi)
            z=primitive(H)-primitive(L)
            for k in (-1,0,1):
                a=bj-pi/3+k*2*pi
                b=a+2*pi/3
                if max(a,L)<min(b,H):
                    z-=primitive(min(b,H))-primitive(max(a,L))
            val+=z
    return val/3

def evaluate(x,alpha=None,sign=(1,1,1)):
    F=profile(x,alpha,sign);e=F-ref
    c=np.exp(2j*pi*np.arange(3)/3)
    ang=(e[:M+1] - np.r_[e[1:2].conjugate(),e[:M]]*c.conjugate()
                    -e[1:M+2]*c)
    dval=np.array([bilinear(F[:M+1],F[:M+1],k) for k in data])
    R=bilinear(F[:M+1],ang,Pdata)
    dd=dval-dref
    # At each radius true cost is computed from actual label sector membership.
    # The soft bound is conditional on posterior≥41/150, not asserted for these shapes.
    ec,mn=envelope(x,alpha,sign)
    H=-r*r*(2*r*r-1)/d*dd[2]+r/(2*(1+r)**2)*dd[3]-r*r/(2*d*d)*(dd[4]-R)
    Ab=H-r*r/(2*d*d)*R+2*r*r/d*dd[0]+r*(4*r*r-3)*dd[1]
    PC=sum(np.roll(F[:M+1],-j,axis=2)*np.exp(2j*pi*np.arange(M+1)*j/3)[:,None,None] for j in range(3))/3
    Z=F[:M+1]-PC
    B=bilinear(Z,Z,data[0])
    c_exact=actual_incoming(x,alpha,sign)
    return dict(SminusT=dd[0],slopeMinusT=dd[1],Lambda=dd[2],H=H,Aformal=Ab,
        exact_penalty=r*r/(2*d*d)*R,orbit_penalty=r*r/100*ec,
        incoming_penalty=r*r/100*c_exact,B=B),mn


def angle_selective_swaps(x,alpha=None,sign=(1,1,1)):
    if alpha is None:alpha=np.zeros(3)
    sign=np.asarray(sign)
    p=np.array([(1/3+v,1/3-v/2,1/3-v/2) for v in x])
    fs=profile(x,alpha,sign)[:M+1]
    obs=np.einsum("mij,mjl->mil",G0*coefW,fs).reshape(M+1,Q,N,3).sum(axis=2)
    mm=np.arange(1,M+1)
    cuts=(alpha*sign)[:,None]+2*pi*np.c_[np.zeros(3),np.cumsum(p,axis=1)[:,:-1]]-pi*p[:,0,None]
    bounds=np.sort(np.r_[np.linspace(0,2*pi,144+1),np.mod(sign[:,None]*cuts,2*pi).ravel()])
    gain=0.; moved=0.
    new=np.zeros((M+1,Q,3),dtype=complex)
    for a0,b0 in zip(bounds[:-1],bounds[1:]):
        if b0-a0<1e-14:
            continue
        angle=(a0+b0)/2
        lab=np.sum(np.mod(sign*angle-cuts[:,0],2*pi)[:,None]>=2*pi*np.cumsum(p,axis=1)[:,:-1],axis=1)[shells]
        v=np.r_[(b0-a0)/(2*pi),(np.exp(1j*mm*b0)-np.exp(1j*mm*a0))/(2j*pi*mm)]
        scores=np.einsum("m,m,mji->ji",mult,v,obs).real
        rows,cols=linear_sum_assignment(scores[:,lab],maximize=True)
        best=lab[cols]
        benefit=np.sum(scores[rows,best]-scores[rows,lab])
        if benefit <= 1e-14:
            best=lab
        else:
            gain+=benefit
        moved+=(b0-a0)/(2*pi*Q)*np.count_nonzero(best!=lab)
        for j,i in enumerate(best):
            new[:,j,i]+=v.conjugate()
    new=np.repeat(new,N,axis=1)
    Sdiff=bilinear(new,new,data[0])-bilinear(fs,fs,data[0])
    return {"first_order_gain_twice":2*gain,"net_gain":Sdiff,"moved":moved}

def two_rectangle_swap(x,sign=(1,1,1)):
    """Find a same-mass spatial swap across different angles and/or radii."""
    sign=np.asarray(sign)
    p=np.array([(1/3+v,1/3-v/2,1/3-v/2) for v in x])
    fs=profile(x,sign=sign)[:M+1]
    obs=np.einsum("mij,mjl->mil",G0*coefW,fs).reshape(M+1,Q,N,3).sum(axis=2)
    mm=np.arange(1,M+1)
    cuts=2*pi*np.c_[np.zeros(3),np.cumsum(p,axis=1)[:,:-1]]-pi*p[:,0,None]
    angular_panels=int(os.getenv('PISCAL_ANGULAR_PANELS','144'))
    bounds=np.linspace(0,2*pi,angular_panels+1)
    eligible=[[],[],[]]
    for a0,b0 in zip(bounds[:-1],bounds[1:]):
        mid=(a0+b0)/2
        lab=np.sum(np.mod(sign*mid-cuts[:,0],2*pi)[:,None]>=2*pi*np.cumsum(p,axis=1)[:,:-1],axis=1)
        pure=~np.any((a0+1e-14<np.mod(sign[:,None]*cuts,2*pi))&
                     (np.mod(sign[:,None]*cuts,2*pi)<b0-1e-14),axis=1)
        v=np.r_[(b0-a0)/(2*pi),(np.exp(1j*mm*b0)-np.exp(1j*mm*a0))/(2j*pi*mm)]
        scores=np.einsum("m,m,mji->ji",mult,v,obs).real
        for j,k in enumerate(shells):
            if pure[k]:
                eligible[lab[k]].append((j,mid,v,scores[j]))
    benefit=0.
    panels=None
    for i,j in [(0,1),(0,2),(1,2)]:
        contrast=lambda c: c[3][i]-c[3][j]
        ca=min(eligible[i],key=contrast)
        cb=max(eligible[j],key=contrast)
        if contrast(cb)-contrast(ca)>benefit:
            benefit=contrast(cb)-contrast(ca)
            panels=ca,cb,i,j
    if panels is None:
        return {"first_order_gain_twice":0.,"net_gain":0.}
    ca,cb,i,j=panels
    new=fs.copy()
    for c,l,k in [(ca,i,j),(cb,j,i)]:
        ix=slice(c[0]*N,(c[0]+1)*N)
        new[:,ix,l]-=c[2].conjugate()[:,None]
        new[:,ix,k]+=c[2].conjugate()[:,None]
    Sdiff=bilinear(new,new,data[0])-bilinear(fs,fs,data[0])
    return {"first_order_gain_twice":2*benefit,"net_gain":Sdiff,
            "panels":((ca[0],ca[1],i),(cb[0],cb[1],j))}

print("Reference",dref,"panels",Q,"Gauss nodes per panel",N,"Fourier",M,flush=True)
for amp in (.01,.04,.15):
    arr=[]
    for p in set(permutations((amp,-amp/2,-amp/2))):
        vals,mn=evaluate(p)
        arr.append((vals["SminusT"],p,vals,mn))
    print("amplitude",amp)
    for score,p,vals,mn in sorted(arr,key=lambda row:-row[0]):
        swap=angle_selective_swaps(p)
        print(p,vals,"mixed/other",mn.tolist(),"conditional swapped",swap,"best two-rectangle swap",two_rectangle_swap(p))

control_x=(.15,-.075,-.075)
control_sign=(1,-1,1)
vals,mn=evaluate(control_x,sign=control_sign)
swap=angle_selective_swaps(control_x,sign=control_sign)
print("middle reflected",control_x,vals,"mixed/other",mn.tolist(),"conditional swapped",swap,"best two-rectangle swap",two_rectangle_swap(control_x,control_sign))
