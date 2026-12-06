'''Directed calibration of the angular box-cut width condition.'''
from fractions import Fraction as Q

from flint import arb, ctx

from check_three_cell_radial_angular_prices import enclose


R = Q(199,200)
PANELS = ((Q(39,50),Q(77,100)),(Q(19,25),Q(3,4)))
WIDTH = (Q(19,40), Q(11,40), Q(1,4))
SHIFT = Q("2e-12")


def minimum(a,b):
    return min(a.lower(),b.lower()).union(min(a.upper(),b.upper()))


def new_bound(low,high,m):
    pi = arb.pi()
    vlo = 1 - (-2*low*enclose(m).sin_pi()**2).exp()
    Lhi = 2*pi*(high/arb(1).exp()).sqrt()
    Llo = 2*pi*(low/arb(1).exp()).sqrt()
    b = minimum(enclose(m/4),vlo/(8*Lhi))
    slo = vlo*b/2368
    shi = 1/(8*Llo*2368)
    return (pi*low/40).sqrt()*slo*slo*(-4*pi*pi*high*shi*shi).exp()


def old_bound(low):
    # ND3's minimum is at most v h/(8J). All its factors bound in
    # the stated direction by taking the smallest A and largest m.
    pi=arb.pi()
    s=enclose(Q(1,3)).sin_pi()
    b=s/pi
    H=(2*low).exp()*(1+low)*pi*pi/(6*b)
    eta=pi*(2*H*b).sqrt()/b
    E=4*(H/(pi*s)).sqrt()+1+((20*H).sqrt()/b+eta)/pi
    J=(4+6*pi)*E
    v=s*s/(pi*(1+2*low*s*s))
    h=minimum(pi/12,pi*v/4)
    return v*h/(8*J)


def main():
    ctx.prec=300
    pi=arb.pi()
    m=Q(1,5)
    e=enclose(R)
    d=enclose(1-R*R)
    low,high=arb(52),arb(55)
    p=WIDTH
    q=tuple(x+SHIFT*y for x,y in zip(p,(1,1,-2),strict=True))
    assert min(p)>=m and min(q)>=m and sum(p)==sum(q)==1
    masses=tuple(a-b for a,b in PANELS)
    complement=tuple((Q(1,3)-masses[0]*x-masses[1]*y)/(1-sum(masses))
                     for x,y in zip(p,q,strict=True))
    assert min(complement)>0 and sum(complement)==1
    t0,t1 = (tuple(-enclose(x).log() for x in pair) for pair in PANELS)
    a0,a1=tuple(2*e*(t0[k]*t1[k]).sqrt()/d for k in range(2))
    assert low<enclose(Q("52.0943"))<a0<a1<enclose(Q("54.7042"))<high
    delta2=sum((x-y)**2 for x,y in zip(p,q,strict=True))
    delta=enclose(delta2).sqrt()
    new=new_bound(low,high,m)
    old=old_bound(low)
    assert new>enclose(Q("7.0497e-12"))>delta
    assert old<enclose(Q("5.601e-33"))<delta
    v=1-(-2*low*enclose(m).sin_pi()**2).exp()
    # c_i/e^a >= [v-aπ²δ²/2]/(2π²) > 1/(4π²).
    assert v-high*pi*pi*enclose(delta2)/2>arb(1)/2
    # The sum of c_i/e^a is at most 3/(2π²), hence Q/e^a≥δ²/48.
    # After (BC2)'s quartic debit retain δ²/49.
    assert arb(1)/48-(1+2/arb(1).exp())*pi*pi*high*enclose(delta2)/8>arb(1)/49
    # With positive width patch radii, the combined raw angular and radial
    # exponential is exp[-R(√t-√s)²/d + R(1−R)(t+s)/d].
    separation=t1[1].sqrt()-t0[0].sqrt()
    assert t1[0]>t0[1] and separation>0
    pair_weight=(-e*separation*separation/d).exp()/d
    gain=2*enclose(masses[0]*masses[1]*delta2/49)*pair_weight
    assert gain>enclose(Q("8e-27"))
    print("angular concentration",float(a0.lower()),float(a1.upper()))
    print("exact width separation",float(delta))
    print("box condition lower",float(new.lower()),"old condition upper",float(old.upper()))
    print("two ordered patch products, additional loss lower",float(gain.lower()))


if __name__=="__main__":
    main()
