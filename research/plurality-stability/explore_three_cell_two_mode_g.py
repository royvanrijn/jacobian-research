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

 a0=3/(4*np.pi*np.pi)
 u=x*np.exp(-r*r*x*x/(2*(1-r*r)))
 U=u@nu
 cse=a0*r/(2*(1-r*r)**2)
 worst=(-1,None)
 bad=0
 for ang in np.linspace(0,np.pi,45):
  F=np.cos(ang)*q1+np.sin(ang)*q2
  for lam in np.linspace(.035,.57,95):
   for t in np.linspace(0,1,13):
    support_cost=c*row+cse*(1-2*t)*U*u
    lo,hi=np.min(F),np.max(F)
    for _ in range(25):
     p=(lo+hi)/2
     v=(2*lam*(F-p)>np.maximum(-2*lam*(F-p),support_cost))*1.-(-2*lam*(F-p)>np.maximum(2*lam*(F-p),support_cost))*1.
     if v@nu>0:lo=p
     else:hi=p
    p=(lo+hi)/2
    E=nu@(np.maximum(0,2*lam*np.abs(F-p)-support_cost))
    R=E/(lam**2+cse*t*t*U*U)
    if R>1:bad+=1
    if R>worst[0]:worst=(R,(ang,lam,t,p))
 print("two-mode + separable G cut, worst relative LP",worst,"violations",bad)
