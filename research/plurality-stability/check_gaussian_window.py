"""Independent numerical sanity checks for the Gaussian note, not a proof."""
from math import exp, sqrt, pi
from statistics import NormalDist
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ndtr

def phi(x): return exp(-x*x/2)/sqrt(2*pi)
h = NormalDist().inv_cdf(2/3)
H, U = phi(h)**2, 3/(8*pi)
cross = brentq(lambda c: 2*exp(c*(H-U))+exp(-c*U)-3,20,40)
print("h, H, u*, exp(2h^2)",h,H,U,exp(2*h*h))
print("slab vs tripod equality (only an upper bound on c*)",cross)
assert 30<cross<31
assert 2.5/2*(1+sqrt(2))**2*U*exp(2.5*(H-U))<1

# Plackett coefficient for equicorrelated observations from the posterior
# of the common latent after conditioning two different observations.
def coeff(m,r,a,b):
    s=sqrt(r)
    sig=sqrt(1-r)
    mu=s*(a+b)/(1+r)
    sd=sqrt((1-r)/(1+r))
    def density(x):
        val=s*(mu+sd*x)
        return phi(x)*(ndtr((b-val)/sig)-ndtr((a-val)/sig))**(m-2)
    cond=quad(density,-12,12,epsabs=1e-22)[0]
    pdf=exp(-(a*a+b*b-2*r*a*b)/(2-2*r*r))/(2*pi*sqrt(1-r*r))
    return m*(m-1)*r*pdf*cond

for m in [2,3,7,20]:
    print("C, rho=.5, m",m,coeff(m,.5,-h,h))
    assert coeff(m,.5,-h,h)>0

# Cross-check for m=2 via the convergent Hermite series for a symmetric strip
# with one tilted normal, ignoring the exponentially small crossing. With
# outside left/right disjoint formally, the middle indicator is 1-L-R.
# In the two-copy score only 2 E[L_1 R_2] depends on the tilt.
def hermite(t,r=.5):
    q=-r*(1-t)
    a0,a1=1.,h
    total=0.
    for j in range(1,90):
        total += a0*a0*q**j/j
        a0,a1=a1,(h*a1-sqrt(j)*a0)/sqrt(j+1)
    return 2*H*total
t=1e-6
slope=(hermite(t)-hermite(0))/t
print("m=2 Hermite finite difference",slope)
assert abs(slope-coeff(2,.5,-h,h))<1e-6

# Symmetric two-cell replacement in the four-label example by quadrature.
for m,r in [(2,.5),(5,.25),(7,.7)]:
    cut=NormalDist().inv_cdf(.75)
    s=sqrt(r); sig=sqrt(1-r)
    def integ(f):return quad(lambda x:phi(x)*f(x),-12,12,epsabs=1e-16)[0]
    old=2*integ(lambda x:(ndtr((cut-s*x)/sig)-ndtr(-s*x/sig))**m)
    inside=integ(lambda x:(ndtr((cut-s*x)/sig)-ndtr((-cut-s*x)/sig))**m)
    new=inside*2*integ(lambda x:ndtr(s*x/sig)**m)
    print("perpendicular pair gain",m,r,new-old)
    assert new>old
print("PASS")
