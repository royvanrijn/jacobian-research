"""Directed finite lower-anchor dilation cap for a localized cyclic residual."""
from flint import arb, ctx

ctx.prec=100
rlo,rhi=arb(9)/10,arb(91)/100
s=arb(22)/25
k0=arb(59)/1000


def verify_lower_laplace():
    lower=arb(1)
    for j in range(256):
        r=(rlo+(rhi-rlo)*arb(j)/256).union(rlo+(rhi-rlo)*arb(j+1)/256)
        d=1-r*r
        a=s*d/(r*(1-s*s))
        q=1-(1-s)*a
        v0=(a-(1-r))/r
        C=r*r*(1-s*s)/(s*s*d)
        k=(r/s-1)/(2*d)
        assert 0<v0<1 and r<q<1 and k>k0
        # Keeping only the order-zero conditional jet; stronger jets are optional.
        gain=((-(1-v0)/v0).exp()/v0-(arb(8)/3).sqrt()/200)/C
        assert gain>arb(33)/50,(j,gain)
        lower=min(lower,gain.lower())
    print("Normalized lower Laplace requirement >",lower)


def tail_moment_dual(B,c):
    # For U with base r<=rhi, convex order bounds the positive-part
    # expectation by its value at rhi.
    A0,B0=2*(1+rhi),2*(1-rhi)
    eta=c*c/(1-(-k0*c).exp())
    def exponential_term(scale):
        tilted=k0+1/scale
        return (scale*(-c/scale).exp()*(c*c+2*scale*c+2*scale*scale-eta)
                +eta*(-c*tilted).exp()/tilted)
    return eta*arb(17)/50*B+(exponential_term(A0)-exponential_term(B0))/(A0-B0)


def volume_cap(B,c,second_spectral):
    return 3*B+rhi/(4*(1-rhi)**2)*tail_moment_dual(B,c)+(2+rlo+1/rlo)*second_spectral


def interior_first_moment():
    # Conditional lower jet L >= 189/200; use B_min condition.
    c=arb(21)
    eta=c/(1-(-k0*c).exp())
    A0,B0=2*(1+rhi),2*(1-rhi)
    def tail_term(scale):
        rate=k0+1/scale
        return scale*(-c/scale).exp()*(c+scale-eta)+eta*(-c*rate).exp()/rate
    upper=eta*arb(11)/200+20*(tail_term(A0)-tail_term(B0))/(A0-B0)
    assert upper<arb(91)/50
    # AM1 lower bound at r=9/10 equals 19/10; rational rates
    # make both normalized positive contributions monotone decreasing.
    assert 4-8*(1-rlo)**2/rlo-(1+rlo*rlo)/rlo>arb(189)/100
    print("Interior conditional upper bound on E[Ug]/B:",upper)


def run():
    verify_lower_laplace()
    interior_first_moment()
    cap=arb(1)/40_000_000
    b=arb(21)/10**8
    B=b*b
    second_spectral=B*((arb(2)/3/B).log()/(-rhi.log()))**2
    bound=volume_cap(B,arb(122),second_spectral)
    assert bound<cap
    print("Finite-anchor cap at b <= 2.1e-7:",bound)
    b=arb(42)/10**8
    B=b*b
    bound=volume_cap(B,arb(117),16*B)
    assert bound<cap
    print("Finite-anchor cap with Y <= 16 b², at b <= 4.2e-7:",bound)

if __name__=="__main__":
    run()
