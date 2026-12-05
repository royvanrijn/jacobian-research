"""Directed same-measure upper-anchor and dilation bound for right contacts."""
from fractions import Fraction

from flint import arb, ctx

ctx.prec = 100
rlo,rhi=arb(9)/10,arb(91)/100
ratio=arb(129)/125
ql,qh=ratio*rlo,ratio*rhi
d=lambda r:1-r*r
ap=(qh-rhi)/(1+qh)
dm=(ql-rlo)/(1-ql)
k=ratio*(d(rhi)/d(qh))**2
c=4*rhi/(1+rhi)
c_dil=2+rlo+1/rlo
curv=rhi*rhi/d(rhi)+d(rhi)/4
linx=(1+5*rlo*rlo-5*rlo)/(1-rlo)
liny=(1+5*rlo*rlo+5*rlo)/(1+rlo)
xy=4*rhi*rhi/d(rhi)
alpha=-680
gamma=660
ee=c_dil*k*gamma
cutoff_low=27
cutoff_high=37
split=Fraction(1,25)
bound=5170

def ball(a,b):
    return (arb(a.numerator)/a.denominator).union(arb(b.numerator)/b.denominator)

def spectrum():
    for n in range(1,111):
        assert alpha+gamma*ratio**n>n*n,n
    assert 110*ratio.log()>2
    # (alpha+gamma*ratio^n)/n² is increasing from degree 110.

def verify_patch(cutoff,p0,p1):
    stack=[(Fraction(0),Fraction(cutoff),p0,p1,0)]
    accepted=0
    while stack:
        z0,z1,p0,p1,depth=stack.pop()
        z,p=ball(z0,z1),ball(p0,p1)
        x,y=z*(1-p),z*p
        poly=3-linx*x-liny*y+rhi*y*y-rlo*x*x+xy*x*y
        if poly+c_dil*alpha+ee*(ap*x-dm*y).exp()<bound:
            accepted+=1
            continue
        assert depth<38, (z0,z1,p0,p1,poly)
        if (z1-z0)/cutoff >= p1-p0:
            zc=(z0+z1)/2
            stack.extend([(z0,zc,p0,p1,depth+1),(zc,z1,p0,p1,depth+1)])
        else:
            pc=(p0+p1)/2
            stack.extend([(z0,z1,p0,pc,depth+1),(z0,z1,pc,p1,depth+1)])
    return accepted

def main():
    spectrum()
    p=arb(split.numerator)/split.denominator
    assert 2*p-1+4*rhi/d(rhi)*p*(1-p)<0
    assert (1-ql)/2<p
    print("Low-displacement cells:",verify_patch(cutoff_low,Fraction(0),split))
    print("High-displacement cells:",verify_patch(cutoff_high,split,Fraction(1)))
    L=arb(cutoff_high)
    poly_tail=curv*(-L).exp()*(2*L**3+10*L**2+24*L+24)
    L=arb(cutoff_low)
    t=1-ap
    exp_tail=ee*c*p*p/2*ap*(-t*L).exp()*(L*L/t**2+4*L/t**3+6/t**4)
    b=arb(218)/10**8
    whole=bound*b*b+poly_tail+exp_tail
    assert whole<arb(1)/40_000_000,whole
    print("Actual right-contact dilation cap, b <= 2.18e-6:",whole)

    # Endpoint signs for the exact-mass moderate-defect construction.
    B = arb(6) / 100
    a = arb(1) / 20
    d0 = arb(7) / 2
    coefficient = d0 * (d0 * a).exp() * (1 - a)**4
    assert d0 * (1 + a) < 4
    assert 2 * coefficient > 6
    assert coefficient * (2 * rlo + 1) > 6 * rlo + 4 + 2 * a
    assert 2 * rlo**2 > 1
    assert 6 * rlo + 4 < d0 * (2 * rlo + 1)
    assert B * (1 + (2 + 1 / rlo) / d0 * (d0.exp() - 1)) < 4 * rlo / (1 + rlo)
    assert B / rlo**2 < arb(2) / 3
    print("Moderate-B obstruction endpoints checked at B = .06.")


if __name__=="__main__":
    main()
