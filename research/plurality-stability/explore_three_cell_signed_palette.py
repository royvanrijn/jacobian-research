import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import eigh
from scipy.optimize import linprog
import sys

r=float(sys.argv[1]) if len(sys.argv)>1 else .9
n=240
L=15.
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
for B in [.10,.15,.18,.20,.25,1/3]:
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
 f=top/np.sqrt(nu*row)
 # Scalar signed direction quotient with exact balance of sign sets.
 val=(-1,None)
 for lam in np.linspace(.035,.55,65):
  L = np.concatenate((f*nu*row,-f*nu*row))
  E = np.tile(nu*row,2)
  cap=.75
  p=linprog(cap*E-2*lam*L, A_ub=np.hstack((np.eye(n),np.eye(n))),b_ub=np.ones(n),
            A_eq=np.array([np.concatenate((nu,-nu))]),b_eq=np.array([0.]),bounds=(0,None),method="highs")
  Z=p.x
  norm=E@Z
  score=(L@Z)**2/norm if norm>1e-10 else 0
  val=max(val,(score,lam))
 print("proxy projection observed",val,flush=True)
