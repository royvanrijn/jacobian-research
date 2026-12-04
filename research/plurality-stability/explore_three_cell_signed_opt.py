import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import eigh
from scipy.optimize import linprog
import sys

r=float(sys.argv[1]) if len(sys.argv)>1 else .9
n=220
L=8.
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
for B in [.18,.25,1/3]:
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

 H0=H*np.sqrt(nu[:,None]*nu[None,:])
 G0=G*np.sqrt(nu[:,None]*nu[None,:])
 ncost=N@np.sqrt(nu)*np.sqrt(nu)
 dcost=row*nu
 def arg(p,s,t):
  a,b=s-p,t+p
  return ((a>=b)&(a>0))*1. - ((b>a)&(b>0))*1.
 def assign(s,t):
  lo,hi=-3000.,3000.
  sl=arg(lo,s,t);su=arg(hi,s,t)
  for _ in range(45):
   p=(lo+hi)/2
   z=arg(p,s,t)
   if z@nu>0:
    lo=p;sl=z
   else:
    hi=p;su=z
  u=sl@nu;v=su@nu
  if abs(u-v)<1e-14: return sl,np.abs(sl)
  a=-v/(u-v)
  return a*sl+(1-a)*su,a*np.abs(sl)+(1-a)*np.abs(su)
 def calc(z,i):
  mu=dcost@i
  raw=z@H0@z+i@G0@i-ncost@i
  return raw/mu if mu>1e-14 else -1,mu,raw
 rng=np.random.default_rng(42)
 for eps in [.05,.1,.15,.2,.3]:
  best=(-1,None)
  nonzero=0
  for s in range(48):
   if s<32:
    c,dk=divmod(s,8)
    q=top/np.sqrt(nu*row)
    low=(-1)**dk*(q+(.1*dk-0.4))
    t=np.ones(n)*(-.4+.2*c)
    v,i=assign(2*low+t,-2*low+t)
   else:
    k=(np.cos(rng.uniform(.25,7)*x+rng.uniform(-np.pi,np.pi)))
    q=top/np.sqrt(nu*row)
    low=(-1)**s*q+rng.uniform(.1,2.0)*k
    t=np.cos(rng.uniform(.25,7)*x+rng.uniform(-np.pi,np.pi))
    v,i=assign(2*low+t,-2*low+t)
   for kk in range(35):
    sgrad=2*(H0@v)/nu
    igrad=(2*(G0@i)-ncost+eps*dcost)/nu
    nv,ni=assign(sgrad+igrad,-sgrad+igrad)
    if np.linalg.norm(v-nv)+np.linalg.norm(i-ni)<1e-7: break
    v,i=nv,ni
   ratio,mu,raw=calc(v,i)
   if mu>1e-10:
    nonzero+=1
    best=max(best,(ratio,(mu,raw)))
  print("tested reserve",eps, "best found",best,"number",nonzero,flush=True)
