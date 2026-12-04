"""Directed signed comparison: balanced centered binary interval vs simplex."""
from flint import arb,ctx
ctx.prec=80
pi=arb.pi()
sq2=arb(2).sqrt()
def q(n,d=1):return arb(n)/d
Phi=lambda x:(-x/sq2).erfc()/2
def qinterval(lo,hi):
 return arb((lo+hi)/2,(hi-lo)/2)
zlo=q(67448,100000); zhi=q(67450,100000)
assert Phi(zlo)<q(3,4)<Phi(zhi)
z=qinterval(zlo,zhi)
z2=z*z
def S(r):
 return q(1,3)+3*((-r).acos()**2-(r/2).acos()**2)/(4*pi*pi)
def d_B(r):
 return 2/pi*((-z2/(1+r)).exp()-(-z2/(1-r)).exp())
def d_T(r):
 return 3/(2*pi)-3*r.acos()/(2*pi*pi)+(
 3*(1-r*r).sqrt()*(q(1,4)-(r/2).asin()/(2*pi))/
 (2*pi*(1-r*r/4).sqrt()))
N=512
for k in range(N):
 low=q(75,100)+q(8*k,100*N)
 high=low+q(8,100*N)
 ymax=high.asin()
 integral=arb(0)
 for j in range(1,257):
    u=(ymax*j/256).sin()
    integral+=(-z2/(1+u)).exp()-(-z2/(1-u)).exp()
 upper=q(1,2)+2*ymax*integral/(pi*256)
 assert S(low)-upper>q(1,100), (k,S(low),upper)
for k in range(2048):
 low=q(83,100)+q(16*k,100*2048)
 high=low+q(16,100*2048)
 r=qinterval(low,high)
 assert d_B(r)-d_T(r)>0, (k,r,d_B(r),d_T(r))
# For r>=.99 bound the binary derivative below and the simplex above.
assert 2/pi*((-zhi*zhi/q(199,100)).exp()-(-100*zlo*zlo).exp()) > (
 3/(2*pi)+3*(1-q(99,100)**2).sqrt()/(4*pi*arb(3).sqrt())
)
print("All directed comparisons for [3/4,1) passed.")
