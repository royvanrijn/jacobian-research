"""Directed exclusion of the reflected odd three-wall trial profile."""
from flint import arb,ctx
ctx.prec=80
pi=arb.pi()
sq2=arb(2).sqrt()
def q(n,d=1):return arb(n)/d
Phi=lambda x:(-x/sq2).erfc()/2
def qinterval(lo,hi):return arb((lo+hi)/2,(hi-lo)/2)
zlo=q(67448,100000); zhi=q(67450,100000)
assert Phi(zlo)<q(3,4)<Phi(zhi)
z=qinterval(zlo,zhi);z2=z*z
def S(r):
 return q(1,3)+3*((-r).acos()**2-(r/2).acos()**2)/(4*pi*pi)
def d_O(r):
 return (2*(-z2/(1+r)).exp()+1+2*(-z2/(1-r)).exp()
        -4*(-z2/(2*(1-r*r))).exp())/pi
def d_T(r):
 return 3/(2*pi)-3*r.acos()/(2*pi*pi)+(
 3*(1-r*r).sqrt()*(q(1,4)-(r/2).asin()/(2*pi))/
 (2*pi*(1-r*r/4).sqrt()))
N=512
for k in range(N):
 low=q(78,100)+q(15*k,100*N)
 high=low+q(15,100*N)
 ymax=high.asin()
 integral=arb(0)
 for j in range(512):
    u=qinterval(ymax*j/512,ymax*(j+1)/512).sin()
    integral+=d_O(u)
 upper=q(1,2)+ymax*integral/512
 assert q(3,2)*S(low)-upper-q(1,2)+(1-high)/3>q(1,1000), (k,low,S(low),upper)
for k in range(1024):
 low=q(93,100)+q(6*k,100*1024)
 high=low+q(6,100*1024)
 r=qinterval(low,high)
 assert d_O(r)-q(3,2)*d_T(r)+(1-r*r).sqrt()/3>0, (k,r)
assert (2*(-zhi*zhi/q(199,100)).exp()+1-
 4*(-zlo*zlo/(2*(1-q(99,100)**2))).exp())/pi > q(3,2)*(
 3/(2*pi)+3*(1-q(99,100)**2).sqrt()/(4*pi*arb(3).sqrt())
)
print("All directed comparisons for [39/50,1) passed.")
