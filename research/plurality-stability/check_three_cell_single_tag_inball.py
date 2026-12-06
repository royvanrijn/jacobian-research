from flint import arb,ctx
from fractions import Fraction
ctx.prec=128
def a(x):
 x=Fraction(x)
 return arb(x.numerator)/x.denominator

def gammacdf(r,t,n):
 x=t/(1-r*r)
 term=(-x).exp()
 surv=term
 out=[1-surv]
 for k in range(1,n+1):
  term*=x/k
  surv+=term
  out.append(1-surv)
 return out

def radial_shell(lo,hi,t0,t1,n):
 d0=1-hi*hi; d1=1-lo*lo
 e0=gammacdf(lo,t0,n);e1=gammacdf(hi,t0,n)
 a0=gammacdf(lo,t1,n);a1=gammacdf(hi,t1,n)
 val=arb(0)
 for k,(b0,b1,c0,c1) in enumerate(zip(e0,e1,a0,a1)):
  b=b0.union(b1); c=c0.union(c1)
  weight=d0.union(d1)*(lo.union(hi)**(2*k))
  val+=weight*b*(2*c-b)
 return val.upper()+(hi**(2*(n+1))).upper()

def borell(hi,p,N=4096):
 z2=2*((2*p-1).erfinv()**2)
 upper=hi.asin()
 res=arb(0)
 for j in range(1,N+1):
  s=(upper*j/N).sin()
  res+=(-z2/(1+s)).exp()
 return (p*p+upper/(2*arb.pi()*N)*res).upper()

def simplex(lo):
 return (a(Fraction(1,3))+3*((-lo).acos()**2-(lo/2).acos()**2)/(4*arb.pi()**2)).lower()

def main():
 t0=a(Fraction(21,25))**2/2
 t1=-a(Fraction(2,3)).log()
 p=(-t0).exp()-a(Fraction(2,3))
 r0=Fraction(223,250);r1=Fraction(23,25); nsl=112
 worst=-1
 for n in range(nsl):
  lo=a(r0+(r1-r0)*Fraction(n,nsl))
  hi=a(r0+(r1-r0)*Fraction(n+1,nsl))
  u=radial_shell(lo,hi,t0,t1,155)+borell(hi,p)+2*borell(hi,a(Fraction(1,3)))-simplex(lo)
  assert u<a(Fraction(-1,1000)),(n,u)
  worst=max(worst,float(u.upper()))
 print(nsl,"slabs, max relative core upper",worst)
if __name__=="__main__":main()
