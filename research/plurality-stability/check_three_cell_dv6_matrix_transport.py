"""Verify the one-sided rate transport of the frozen clipped polar matrix."""

from math import comb, factorial

from flint import arb, ctx


def derivative_components(r=None, order=144):
    ctx.prec=100
    if r is None:
        r=(arb(3199)/4000).union(arb(3201)/4000)
    d=1-r*r
    costs=[arb(0),arb(0)]
    angular=arb(0)
    for n in range(1,order+1):
        shape = 1+arb(n)/2
        weight=d*(2*r)**n*shape.gamma()**2/factorial(n)
        scale=2*r/d
        x=arb(n)/(2*r*r)
        # a_n' = a_n*(2*r/d)*(x - T/d).
        mu=x-shape
        l2=(mu*mu+shape).sqrt()
        below=(l2+mu)/2
        above=(l2-mu)/2
        coeff=arb(0)
        for m in range(1 if n%2 else 2,n+1,2):
            ab=abs((arb(m)/3).sin_pi())/(m*arb.pi())
            q=arb(2*comb(n,(n-m)//2))*arb(2)**(-n)
            if n<=12:
                bound=6*ab*(ab+1/(m*arb.pi())) if m!=1 else 6*ab*ab
            else:
                bound=3*ab*ab
            coeff+=q*bound
        coeff=min(coeff.upper(),arb(2)/3)
        costs[0]+=weight*scale*below*coeff
        costs[1]+=weight*scale*above*coeff
        if n<=12:
            mean=arb(n)/(2*r)-r/d
            angular+=weight*(mean*mean+scale*scale*shape)*2/3
    radial=2*max((j*r**(j-1)).upper() for j in range(1,15))**2/3
    epsd=30*r**29*(1+1/d)+2*r**31/d**2
    moment=(radial+angular).sqrt()

    return moment,costs[0],costs[1]+epsd*2/3


def verify():
    moment,cost_up,cost_down=derivative_components()
    amplitude = arb(3)/10
    left_bound = 2*moment/amplitude+cost_up/amplitude**2
    right_bound = 2*moment/amplitude+cost_down/amplitude**2
    assert left_bound < 138 and right_bound < 124

    # PN1 and the centered-matrix replay supply these two input constants.
    projected_norm = arb(995703547514)/10**12
    projected_multiplier = arb(251)/250
    kappa = arb(7)/10
    matrix_level = arb(39)/40
    upper = matrix_level*(
        kappa+(1-kappa)*(projected_multiplier*projected_norm)**2
    )
    amplitude_radius = arb(3)/100
    left_lower = 1-(amplitude_radius/amplitude)**2-138*arb(1)/10000
    right_lower = 1-(amplitude_radius/amplitude)**2-124*arb(3)/25000
    lower = min(left_lower.lower(), right_lower.lower())
    assert lower-upper > arb(3)/10000
    for endpoint in (arb(53)/200, arb(67)/200):
        cap = projected_norm*max(
            arb(1), (arb(27)/100/endpoint).upper(), (100*endpoint/33).upper()
        )
        upper_at_endpoint = matrix_level*(
            kappa+(1-kappa)*(projected_multiplier*cap)**2
        )
        assert 1-((endpoint-amplitude)/amplitude)**2 > upper_at_endpoint

    print("moment derivative", moment.upper())
    print("left rate charge", left_bound.upper())
    print("right rate charge", right_bound.upper())
    print("lower minus upper", (lower-upper).lower())


if __name__ == "__main__":
    verify()
