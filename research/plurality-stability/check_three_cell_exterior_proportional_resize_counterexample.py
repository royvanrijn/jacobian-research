"""A directed obstruction to unrestricted proportional quantile convexity."""
from flint import arb, ctx

ctx.prec = 100
r=arb(49)/50
a=[arb(t)/8000 for t in (-2320,-1,1,2320)]
d=((1,-1,0),(0,1,-1),(0,-1,1),(-1,1,0))
v=[arb(t)/2 for t in (-5,-1,1,5)]
s=1-r**2
E=arb(0)
for j in range(4):
    for k in range(4):
        x,y=a[j],a[k]
        M=((2*r*x*y-r*r*(x*x+y*y))/(2*s)).exp()/s.sqrt()
        c=sum(p*q for p,q in zip(d[j],d[k]))
        E+=c*M*(v[j]*v[k]-r*v[j]**2*((x*x-y*y)/2).exp())
assert E < -arb(1)
print("Proportional half-Hessian direction =",E)
