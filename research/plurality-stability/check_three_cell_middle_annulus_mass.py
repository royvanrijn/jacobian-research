"""Directed minimum label mass on a middle Gaussian annulus."""
from fractions import Fraction as Q
from flint import arb, ctx
from check_three_cell_radial_angular_prices import enclose

def gamma_cdf_poisson(lam,a):
    n=135
    prob=(-lam).exp()
    S=(-a).exp()
    am=S
    total=prob*(1-S)
    for k in range(1,n+1):
        prob*=lam/k
        am*=a/k
        S+=am
        total+=prob*(1-S)
    tail=prob*lam/(n+1)/(1-lam/(n+2))
    assert lam<n
    return total.lower(),(total+tail).upper()

def cdf(rlo,rhi,t,s,lower):
    if lower:
        lam=rhi*rhi*t/(1-rhi*rhi)
        a=s/(1-rlo*rlo)
    else:
        lam=rlo*rlo*t/(1-rlo*rlo)
        a=s/(1-rhi*rhi)
    return gamma_cdf_poisson(lam,a)[0 if lower else 1]

def disk_union_stability(r,l,u):
    d=1-r*r
    v=l/d
    w=u/d
    L=(-v).exp()
    U=(-w).exp()
    v0,u0=L,U
    Pr=(1-L+U)**2
    for j in range(1,201):
        v0*=v/j
        u0*=w/j
        L+=v0
        U+=u0
        Pr+=r**(2*j)*(1-L+U)**2
    return d*Pr+r**402

def lower_floor(lo,hi):
    pi=arb.pi()
    q=enclose(Q(4307,10000))
    assert (1+(q/arb(2).sqrt()).erf())/2<arb(2)/3
    steps=384
    h=hi.asin()/steps
    half=h*sum((-q*q/(1+(j*h).sin())).exp() for j in range(1,steps+1))/(2*pi)
    return arb(1)/9+3*((-lo).acos()**2-(lo/2).acos()**2)/(4*pi*pi)-2*half

def verify():
    ctx.prec=120
    lo,hi=Q(9,10),Q(97,100)
    a,b=arb(1)/4,arb(2)
    qout,qin=enclose(Q(35,100)),arb(1)/2
    delta=arb(2)/3-(-a).exp()+(-b).exp()
    least=arb(1)
    w0,w1=arb(1),arb(0)
    N=140
    for k in range(N):
        l,u=map(enclose,(lo+(hi-lo)*k/N,lo+(hi-lo)*(k+1)/N))
        # P(t)=F_a(t)+1-F_b(t) has at most a single minimum.
        nin=max((cdf(l,u,a,a,False)+1-cdf(l,u,a,b,True)).upper(),
                (cdf(l,u,b,a,False)+1-cdf(l,u,b,b,True)).upper())
        nout=min(cdf(l,u,a,a,True),(1-cdf(l,u,b,b,False)).lower())
        assert nin<qin and nout>qout,(l,u,nin,nout)
        w0=min(w0,nout)
        w1=max(w1,nin)
        L=lower_floor(l,u)
        S=disk_union_stability(u,a,b)
        gain=(L-S+qout*delta)/(1+qin-qout)
        least=min(least,gain.lower())
    assert least>enclose(Q(3,200)),least
    print("Conditional outside >",float(w0),"inside <",float(w1))
    print("Minimum mass of each maximizing label in annulus >",float(least))
if __name__=="__main__":
    verify()
