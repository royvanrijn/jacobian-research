
"""A directed universal one-dimensional near-balanced stability exclusion."""
from fractions import Fraction as Q
from flint import arb, ctx

ctx.prec=80
pi=arb.pi()
sqrt2=arb(2).sqrt()
phi0=(2*pi).rsqrt()
one_third=arb(1)/3

def exact(x):
    return arb(x.numerator)/x.denominator

def cdf(x):
    return (1+(x/sqrt2).erf())/2

def quantile(p):
    return sqrt2*(2*p-1).erfinv()

def iso(p):
    return phi0*(-quantile(p)**2/2).exp()

def conditional_mass_floor(t,x,mass):
    center=x/t.sqrt()
    shift=t.sqrt()*x
    sigma=(1-t).sqrt()
    low,high=arb(0),(center+10).upper()
    for _ in range(34):
        h=(low+high)/2
        tail=cdf(center-h)+cdf(-center-h)
        if tail<mass:
            high=h.upper()
        elif tail>mass:
            low=h.lower()
        else:
            break
    assert cdf(center-high)+cdf(-center-high)<mass
    return (cdf((center-high-shift)/sigma)+cdf((shift-center-high)/sigma)).lower()

def midpoint_envelope(ell,upper,count):
    m0=max(ell,(1-2*upper).lower())
    m1=min(upper,(1-2*ell).upper())
    pp=[m0+(m1-m0)*j/count for j in range(count+1)]
    I1=[iso(p) for p in pp]
    data=[]
    for j in range(count):
        a=max(ell,(1-pp[j+1]-upper).lower())
        base=iso(a)
        I2_l,I2_r=iso(pp[j]+a),iso(pp[j+1]+a)
        A=I1[j]+base-I2_l
        Bleft=I1[j]+I2_l-base
        Bright=I1[j+1]+I2_r-base
        ab=max(arb(0),(A*min(Bleft.lower(),Bright.lower())).lower())
        if pp[j+1]<arb(1)/2:
            q2=(quantile(pp[j+1])**2).lower()
        elif pp[j]>arb(1)/2:
            q2=(quantile(pp[j])**2).lower()
        else:
            q2=arb(0)
        data.append((ab,q2))
    return data

def simplex(r):
    return arb(1)/3+3*((-r).acos()**2-(r/2).acos()**2)/(4*pi**2)

def gap_upper(lo,hi,quota):
    angle=hi.asin()
    q2=quantile(one_third)**2
    count=192
    # Plackett integral, on which the summands increase with the angle.
    borell=arb(1)/9+angle/(2*pi*count)*sum(
        (-q2/(1+(angle*j/count).sin())).exp() for j in range(1,count+1)
    )
    gap=3*borell-simplex(lo)
    neg_price_upper=max(arb(0),(1-simplex(lo)-hi.acos()/pi-(1-hi)/6).upper())
    return (gap+3*(one_third-quota)**2+2*(1-3*quota)*neg_price_upper).upper()

def prepare(nt,nz,nq,quota,tmax):
    a=exact(tmax)
    xs=[arb(5*j)/(2*nz) for j in range(nz+1)]
    probs=[2*(cdf(xs[j+1])-cdf(xs[j])) for j in range(nz)]
    mesh=[]
    for i in range(nt):
        t0,t1=a*i/nt,a*(i+1)/nt
        row=[midpoint_envelope(conditional_mass_floor(t1,xs[j+1],quota),(1-conditional_mass_floor(t1,xs[j+1],2*quota)).upper(),nq) for j in range(nz)]
        mesh.append((t0,t1,row))
    return probs,mesh

def verify(splits, minimum_quota, tmax):
    assert Q(3,4)<=splits[0]<splits[-1]<=Q(947,1000)
    assert all(l<u for l,u in zip(splits,splits[1:])) and tmax<=splits[0]
    quota=exact(minimum_quota)
    assert cdf(-arb(1)/2)<quota and 1-2*quota<cdf(arb(1)/2)
    assert 2*(arb(1)/7).sqrt()*(arb(1)/8).exp()<1
    probs,mesh=prepare(112,64,48,quota,tmax)
    for lq,uq in zip(splits,splits[1:]):
        lo,hi=exact(lq),exact(uq)
        total=arb(0)
        for t0,t1,row in mesh:
            weight=(1-hi).sqrt()/((1-t0)*(1+hi-2*t0).sqrt())
            c=(lo-t1)/(1+lo-2*t1)
            lower=sum(p*min((ab*(c*q2).exp()).lower() for ab,q2 in data) for p,data in zip(probs,row))
            total+=weight*lower*(t1-t0)
        needed=max(gap_upper(exact(lq+(uq-lq)*j/64),exact(lq+(uq-lq)*(j+1)/64),quota) for j in range(64))
        assert total-needed>arb(1)/2500, (lq,uq,total,needed)
        print(lq,uq, "deficit",total.lower(),"required",needed,"margin",(total-needed).lower(),flush=True)

if __name__=="__main__":
    verify([Q(j,100) for j in range(75,79)],Q(31,100),Q(3,4))
    verify([Q(j,100) for j in range(78,85)],Q(31,100),Q(39,50))
    verify([Q(j,100) for j in range(84,91)],Q(63,200),Q(39,50))
    verify([Q(j,100) for j in range(90,95)]+[Q(947,1000)],Q(8,25),Q(39,50))
