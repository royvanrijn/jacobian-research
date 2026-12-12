"""Agreement probabilities by direct 1D Gaussian integration, with no Monte Carlo.
log10 sample sizes as high as 120 are asymptotic diagnostics only."""
import math
from math import exp,log,sqrt,pi,gamma
from scipy.special import ndtr, ndtri, log_ndtr, ndtri_exp
from scipy.integrate import quad
def pdf(x):
    return exp(-x*x/2)/sqrt(2*pi)
def intv(f,lo,hi):
    return quad(f,lo,hi,epsabs=2e-11,epsrel=2e-10,limit=250)[0]
def case(rho,n,C=1,k=3):
    s=sqrt(rho); sig=sqrt(1-rho); a=(sig/s)**2
    m=10.**n
    h=-ndtri(1/k); u=-ndtri_exp(-log(m)); b=(h+sig*u)/s; r=h+2*sig*u
    if rho<=.5:
        logmass=log(C)+log_ndtr(-r)
        cut=-ndtri_exp(logmass)
    else:
        logmass=log(C*sig)-b*b/2-log(m)
        start=b/s
        # The interval starts at the most damaging coordinate.
        z=exp(logmass-log_ndtr(-start))
        assert z<1
        finish=-ndtri_exp(log_ndtr(-start)+math.log1p(-z))
        # If both endpoints round to the same float, integrate its likelihood in probability coordinates.
    def value(t,damaged):
        x=b+t/b
        left=ndtr((h-s*x)/sig)
        v=left
        if damaged:
            # Added strip has Gaussian mass exp(logmass) just below h.
            if logmass > -29:
                low=ndtri(ndtr(h)-exp(logmass))
                v=ndtr((low-s*x)/sig)
            else:
                v-=exp(logmass)*pdf((h-s*x)/sig)/(sig*pdf(h))
            if rho<=.5:
                v+=ndtr((s*x-cut)/sig)
            elif finish-start>1.e-6:
                v+=ndtr((s*x-start)/sig)-ndtr((s*x-finish)/sig)
            else:
                v+=exp(logmass+x*x/2-rho*(start-x/s)**2/(2*sig*sig))/sig
        if v>=1 or m*v>745:return 0
        return exp(m*math.log1p(-v)-t-t*t/(2*b*b))
    p=intv(lambda t:value(t,False),-40,46)
    q=intv(lambda t:value(t,True),-40,46)
    power=1 if rho<=.5 else a
    amp=C**(1/(2*sig*sig)) if rho<=.5 else C
    # Integrate the limiting law with w=exp(v).
    theory=intv(lambda v:exp(a*v-exp(v)-amp*exp(-power*v)),-55,12)/gamma(a)
    return q/p,theory
if __name__=='__main__':
    for rho in [.25,.4,.5,.6,.75]:
        vals=[case(rho,n) for n in [8,20,50,120]]
        print('rho',rho,'ratios at m = 10^(8,20,50,120)',*[round(x,7) for x,y in vals],'limit',round(vals[-1][1],7))
        assert abs(vals[-1][0]-vals[-1][1])<.055
    # Middle-strip comparison at k=4. The identical two outer terms cancel from the comparison.
    for rho in [.25,.5,.75]:
        h=ndtri(.75);s=sqrt(rho);sig=sqrt(1-rho)
        def band(a,b,m):
            def f(x):return pdf(x)*(ndtr((b-s*x)/sig)-ndtr((a-s*x)/sig))**m
            return quad(f,-13,13,epsabs=1e-100,epsrel=1e-9,limit=300)[0]
        for m in [4,8,16,32]:
            old=2*band(0,h,m)
            new=2*band(-h,h,m)*band(0,math.inf,m)
            print('k=4',rho,m,'middle terms',old,new,'ratio',new/old)
        assert new>old
