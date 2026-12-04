"""Verify a priced perpendicular ray bound for the aligned-arc comparison.

Run each rate slab with rational endpoints, for example
python check_three_cell_scalar_slice_ray.py 394/500 395/500.
The budget and price shapes are exact integer step values, normalized
by their Gaussian radial integrals in the checker.
"""
from fractions import Fraction
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
from flint import arb, arb_poly, ctx

from check_three_cell_common_moment_axis import AXIS_WEIGHTS, J, N

ctx.prec=220
DORD=50
NGRID=200
YMAX=2.5
NPANEL=int(384*YMAX)
SCALE=2**24

pr = json.loads(Path(__file__).with_name("three_cell_scalar_slice_ray_input.json").read_text())
assert pr["axis"] == [0] * J + list(AXIS_WEIGHTS)
if len(sys.argv) == 1:
 for i in range(394, 400):
  subprocess.run([sys.executable, '-B', __file__, f'{i}/500', f'{i+1}/500'], check=True)
 sys.exit(0)
assert len(sys.argv) == 3
rlo,rhi=map(Fraction,sys.argv[1:])
assert Fraction(197,250)<=rlo<=rhi<=Fraction(4,5)
def enclose(v):return arb(v.numerator)/v.denominator
r=enclose(rlo).union(enclose(rhi))
d=1-r*r
kappa=r*r/d
lo=arb(39)/100
hi=arb(41)/100
eps=r**(2*J+2)*(1+1/d)
pi=arb.pi()
def exactvec(x):
 return [arb(y)/2**24 for y in x]
axis=[arb(i)/arb(3*sum(j*j for j in pr["axis"])).sqrt() for i in pr["axis"]]
v=np.asarray([exactvec(col) for col in pr["theta"]],dtype=object)
rproj=sum(raw*sum(row) for raw,row in zip(axis,v))
v=np.asarray([[a-e*rproj for a in row] for row,e in zip(v,axis)],dtype=object)
vnorm=sum(x*x for x in v.flatten()).sqrt()
v=np.asarray([[x/vnorm for x in row] for row in v],dtype=object)
zprice=exactvec(pr["balance_price"])
xprice=arb(pr["axis_price"])/2**24
price_side=(xprice*lo).union(xprice*hi).upper()

lag_y=[]
lag_t=[]
for j in range(J+1):
 co=[arb((-1)**k*math.comb(j,k))/math.factorial(k) for k in range(j+1)]
 lag_t.append(arb_poly(co))
 c2=[arb(0)]*(2*j+1)
 for k,c in enumerate(co):
  c2[2*k]=c
 lag_y.append(arb_poly(c2))
beta=[[-zprice[i]]+[v[j-1,i]*r**j for j in range(1,J+1)] for i in range(3)]
costcoeff=lo+hi
numer=[]
diag=[]
vardiag=[]
axisf=[]
for m in range(1,DORD+1):
 pol=[arb(0)]*(DORD+1)
 var=pol.copy(); fax=pol.copy()
 nu=[pol.copy() for i in range(3)]
 for n in range(m,DORD+1,2):
  # c_nm w_mu(t) without exp(-kappa*t), with real ±m normalization ×2.
  cc=(arb(n)/2+1).gamma()*2*r**n /(d**(arb(n)/2)*math.factorial((n-m)//2)*math.factorial((n+m)//2))
  pol[n]=cc
  if n<=N:
   var[n]=cc
   # (sqrt(b_n q)*w_mu) real ±m channel.
   force=(1/d)**(arb(n)/2)*arb(2).sqrt()/((d*math.factorial((n-m)//2)*math.factorial((n+m)//2)).sqrt())*r**(arb(n)/2)
   col=J+sum((j+1)//2 for j in range(1,n))+(m-1)//2 if n%2 else J+sum((j+1)//2 for j in range(1,n))+m//2-1
   fax[n]=force*axis[col]
   for i in range(3):
    nu[i][n]=force*(v[col,i]-xprice*axis[col])
 diag.append(arb_poly(pol))
 vardiag.append(arb_poly(var))
 numer.append([arb_poly(pp) for pp in nu])
 axisf.append(arb_poly(fax))

ks=list(map(arb,pr["budget"][:NPANEL]))
f0s=list(map(arb,pr["base"][:NPANEL]))
assert len(ks)==len(f0s)==NPANEL and all(x>0 for x in ks+f0s)
ww=[]
for a,b in zip(range(NPANEL),range(1,NPANEL+1)):
 l=arb(a)/384
 h=arb(b)/384
 ww.append((-(l*l)).exp()-(-(h*h)).exp())
knorm=sum(u*w for u,w in zip(ks,ww,strict=True))
ks=[u*lo*hi/knorm for u in ks]
fnorm=sum(u*w for u,w in zip(f0s,ww,strict=True))
f0s=[u/fnorm for u in f0s]
uu=[arb(h)/NGRID for h in range(NGRID+1)]
z=[h-arb(1)/3 for h in uu]
aa=[]
dd=[]
vd=[]
modecaps=[]
for m in range(1,DORD+1):
 fref=(arb(m)/3).sin_pi()/(pi*m)
 out=[(m*u).sin_pi()/(pi*m) for u in uu]
 delt=[y-fref for y in out]
 aa.append(delt)
 dd.append([fref*fref-y*y for y in out])
 vd.append([y*y for y in delt])
 modecaps.append(2/(pi*m))
def dyad(z):
 bounds = [int((z.lower()*SCALE).floor().unique_fmpz()),
           int((z.upper()*SCALE).ceil().unique_fmpz())]
 assert max(map(abs,bounds)) < 2**62
 return bounds
DZ=np.asarray([dyad(zz) for zz in z],np.int64).T
DZ2=np.asarray([dyad(zz*zz) for zz in z],np.int64).T
DA=np.asarray([[dyad(a) for a in row] for row in aa],np.int64).transpose(0,2,1)
DD=np.asarray([[dyad(a) for a in row] for row in dd],np.int64).transpose(0,2,1)
DV=np.asarray([[dyad(a) for a in row] for row in vd],np.int64).transpose(0,2,1)
def mprod(coeff,samples,sign):
 assert int(np.max(np.abs(coeff))) * int(np.max(np.abs(samples))) < 2**54
 a=coeff[...,0,None]
 b=coeff[...,1,None]
 l=samples[...,0,:]
 h=samples[...,1,:]
 vals=np.stack([a*l,a*h,b*l,b*h])
 if sign>0:
  return np.max(vals,axis=0)
 return np.min(vals,axis=0)
i,j=np.triu_indices(NGRID+1)
i,j=i,j-i
k=NGRID-i-j
def angle_value(y,errR,errC,budget,pf0):
 # One endpoint at y, width mesh and radial interpolation errors already included.
 t=y*y
 e=(-kappa*t).exp()
 ww=y if y<=1 else arb(1)
 diag_val=[pp(y)*e for pp in diag]
 var_val=[pp(y)*e for pp in vardiag[:N]]
 fax_val=[pp(y)*e for pp in axisf[:N]]
 nval=[[pp(y)*e for pp in row] for row in numer[:N]]
 origin=[l(y) for l in lag_y]
 yp=[sum(a*b for a,b in zip(row,origin)) for row in beta]
 C2=2*sum(diag_val)+4*sum(var_val)+2*eps*ww+abs(costcoeff)*sum(abs(h)*pi*m for m,h in enumerate(fax_val,1))
 Y2=sum(abs(h)*pi*m for m,row in enumerate(nval,1) for h in row)
 cconst=dyad(budget-errC-3*C2.upper()/(8*NGRID**2))[0]*SCALE
 yconst=dyad(price_side*pf0+errR+Y2.upper()/(8*NGRID**2))[1]*SCALE
 cc=mprod(np.asarray([dyad(h) for h in diag_val],np.int64),DD,-1).sum(axis=0)
 cc+=mprod(np.asarray([dyad(h) for h in var_val],np.int64),DV[:N],-1).sum(axis=0)
 cc+=mprod(np.asarray([dyad(-costcoeff*h) for h in fax_val],np.int64),DA[:N],-1).sum(axis=0)
 cc+=mprod(np.asarray(dyad(-eps*ww),np.int64),DZ2,-1)
 # Each feature product is strictly below 2**54 in magnitude, and the
 # denominator uses at most 225 such products, plus this constant.
 assert abs(cconst)<2**58 and abs(yconst)<2**58
 cl=cc[i]+cc[j]+cc[k]+cconst
 if np.min(cl)<=0: return None,float(np.min(cl)/SCALE**2)
 ytab=mprod(np.asarray([dyad(h) for h in yp],np.int64),DZ,+1)
 for ii in range(3):
  ytab[ii,:]+=mprod(np.asarray([dyad(row[ii]) for row in nval],np.int64),DA[:N],+1).sum(axis=0)
 yh=ytab[0,i]+ytab[1,j]+ytab[2,k]+yconst

 ysmall=(np.maximum(yh,0)+(SCALE-1))//SCALE
 csmall=cl//SCALE
 assert np.min(csmall)>0
 assert np.max(csmall)<2**60
 assert np.max(ysmall)<2**30
 outer=(ysmall*ysmall+(SCALE-1))//SCALE
 ratio=(outer*SCALE+csmall-1)//csmall
 return arb(int(np.max(ratio)))/SCALE,float(np.min(cl)/SCALE**2)

def es2(poly):
 mono=arb_poly([0,2*kappa])
 pp=poly.derivative()-mono*poly
 return pp.derivative()-mono*pp
zero=arb_poly([arb(0)])
lg2=[zero,zero]+[l.derivative().derivative() for l in lag_y[2:]]
lg2[1]=lag_y[1].derivative().derivative()
betacaps=[sum(abs(row[j]) for row in beta)*arb(2)/3 for j in range(J+1)]
di2=list(map(es2,diag))
vu2=list(map(es2,vardiag[:N]))
fu2=list(map(es2,axisf[:N]))
nu2=[list(map(es2,row)) for row in numer[:N]]
def shifted_bound(p,mid,rad):
 # Evaluate the translated Taylor jet at the exact midpoint. No root checks.
 out=abs(p(mid)).upper()
 step=rad
 for j in range(1,len(p)):
  p=p.derivative()
  out+=abs(p(mid)).upper()*step
  step*=rad/(j+1)
 return out.upper()
def errors(a,b):
 y=a.union(b).nonnegative_part()
 e=(-kappa*a*a).exp()
 m=(a+b)/2; rad=(b-a)/2
 lhan=sum(shifted_bound(pp,m,rad)*w for pp,w in zip(lg2,betacaps))
 nhan=e*sum(abs(pp(y)).upper()*mc for row,mc in zip(nu2,modecaps) for pp in row)
 dh=e*sum(abs(pp(y)).upper()*3/(pi*j)**2 for j,pp in enumerate(di2,1))
 vh=e*sum(abs(pp(y)).upper()*12/(pi*j)**2 for j,pp in enumerate(vu2,1))
 ah=e*abs(costcoeff)*sum(abs(pp(y)).upper()*3*mc for pp,mc in zip(fu2,modecaps))
 return ((b-a)**2*(lhan+nhan)/8).upper(),((b-a)**2*(dh+vh+ah)/8).upper()
def tail_bound(T):
 # For t>=T, HD3, eps <=0.005, and f bounded by the maximum angular-variance
 # coefficient times |z|². Use |delta_m| <= |z| and the sum of widths.
 YY=arb(T).sqrt()
 e=(-kappa*arb(T)).exp()
 A0=sum(pi*m/2*sum(abs(c)*YY**j for j,c in enumerate(pp.coeffs())) for m,pp in enumerate(axisf[:N],1))*e
 Dlow=arb(641)/1000-eps-abs(costcoeff)*A0
 assert arb(T)>arb(N)/(2*kappa)
 assert Dlow>0
 Ang0=sum(sum(abs(c)*YY**j for j,c in enumerate(p.coeffs())) for row in numer[:N] for p in row)*e

 shape=arb(T)
 gamma=[shape.gamma_upper(j+1) for j in range(2*J+1)]
 L2=arb(0)
 for j in range(J+1):
  for k in range(j,J+1):
   gram=sum(c*gamma[ell] for ell,c in enumerate((lag_t[j]*lag_t[k]).coeffs()))
   L2+=(1 if j==k else 2)*gram*sum(row[j]*row[k] for row in beta)
 return ((L2.sqrt()+Ang0*(-shape/2).exp())**2/Dlow).upper()
ans=arb(0); tails=tail_bound(YMAX**2)
print("rate",rlo,rhi,"tail",tails,"radial panels",NPANEL,"triangle grid",NGRID,flush=True)
for jj in range(NPANEL):
 a=arb(jj)/384
 b=arb(jj+1)/384
 R,C=errors(a,b)
 out1,lower1=angle_value(a,R,C,ks[jj],f0s[jj])
 out2,ll=angle_value(b,R,C,ks[jj],f0s[jj])
 if out1 is None or out2 is None:
  raise ArithmeticError(f'Denominator sign failed at {jj}, {lower1}, {ll}')
 top=max(out1,out2)
 ans+=arb(top)*ww[jj]
 if jj%384==191:
  print(jj,"head",float(ans.upper()),"endmax",top,flush=True)
else:
 assert ans+tails<arb('.925')
 print("bound",ans+tails,flush=True)
