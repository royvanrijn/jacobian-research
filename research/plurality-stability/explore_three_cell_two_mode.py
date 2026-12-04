import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import eigh
from scipy.optimize import linprog
import sys

r=float(sys.argv[1]) if len(sys.argv)>1 else .9
n=220
L=12.
nodes, weights=roots_legendre(n)
ang,wa=roots_legendre(64)
x=(nodes+1)*L/2
w=weights*L/2
nu=w*x*np.exp(-x*x/2)
d=1-r*r
a=r*x[:,None]*x[None,:]/d
xy2=x[:,None]**2+x[None,:]**2
base=np.sqrt((w*x)[:,None]*(w*x)[None,:])/d*np.exp((-r*r/(2*d)-.25)*xy2+a)
def primitive(p):
 v=(ang+1)*np.pi*p/2
 out=np.zeros_like(base)
 for vv,ww in zip(v,wa):
  out+=p/2*ww*(np.pi*p-vv)/(2*np.pi)*np.exp((np.cos(vv)-1)*a)
 return base*out
def C(p,q):
 return primitive(p+q)-primitive(abs(p-q))
A=1/3
CA=C(A,A)
for B in [1/3]:
 P=A+B;M=A-B
 ppa=C(P,P);pmm=C(M,M);ppm=C(P,M);p0=C(P,A);m0=C(M,A)
 G=(ppa+pmm+2*ppm)/2-2*(p0+m0)+2*CA
 H=(ppa+pmm-2*ppm)/2
 N=4*CA-2*(p0+m0)
 D=N-G
 row=D@np.sqrt(nu)/np.sqrt(nu)
 grow=G@np.sqrt(nu)/np.sqrt(nu)
 bn=np.sqrt(nu/row)
 c=bn/np.linalg.norm(bn)
 K=H/np.sqrt(row[:,None]*row[None,:])
 proj=np.eye(len(c))-np.outer(c,c)
 e,v=np.linalg.eigh(proj@K@proj)
 top=v[:,-1]
 print("b",B,"Dlo",min(row),"Gshare",grow@nu/(row@nu),"center spectrum",e[-4:],flush=True)

 vals,vecs=np.linalg.eigh(proj@K@proj)
 c=.366
 q1=vecs[:,-1]*np.sqrt(row/nu)*np.sqrt(vals[-1]-(1-c))
 q2=vecs[:,-2]*np.sqrt(row/nu)*np.sqrt(vals[-2]-(1-c))
 best=(-1,None)
 worst=(-1,None)
 for ang in np.linspace(0,np.pi,80):
  F=np.cos(ang)*q1+np.sin(ang)*q2
  for lam in np.linspace(.035,.65,140):
   lo,hi=np.min(F),np.max(F)
   for _ in range(34):
    p=(lo+hi)/2
    t=2*lam*(F-p)
    v=(t>c*row)*1.-(t < -c*row)*1.
    if v@nu>0:lo=p
    else:hi=p
   p=(lo+hi)/2
   t=2*lam*(F-p)
   v=(t>c*row)*1.-(t < -c*row)*1.
   E=nu@(np.maximum(0,np.abs(t)-c*row))
   R=E/lam**2
   frac=((F*nu)@v)**2/((row*nu)@np.abs(v)) if (row*nu)@np.abs(v)>0 else 0
   if frac>best[0]:best=(frac,(ang,lam,v@nu))
   if R>worst[0]:
    I=np.abs(v);fI=I*np.sqrt(nu)
    G_pen=(I*(G@np.sqrt(nu)*np.sqrt(nu))).sum()-fI@G@fI
    u=x*np.exp(-r*r*x*x/(2*(1-r*r)))
    su=(u*nu)@I;tu=u@nu
    cse=(3/(4*np.pi*np.pi))*r/(2*(1-r*r)**2)
    worst=(R,(ang,lam,p,frac,v@nu,nu@I,(nu*row)@I,G_pen,su,tu,cse*su*(tu-su)))
 print("two-mode projection",best,"worst relative LP",worst)
