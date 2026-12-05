"""Directed constants for the consecutive-arc two-harmonic comparison."""

from fractions import Fraction
from flint import arb, ctx
from check_three_cell_radial_angular_prices import enclose

def q(a):
    return enclose(Fraction(a))

def certify():
    ctx.prec = 192
    pi = arb.pi()
    center = arb(1)/3
    delta = q(".01")
    a0 = arb(3).sqrt()/(2*pi)
    b0 = a0/2
    low, high = center-delta, center+delta
    amin, amax = (pi*low).sin()/pi, (pi*high).sin()/pi
    bmin, bmax = (2*pi*high).sin()/(2*pi), (2*pi*low).sin()/(2*pi)
    cmin, cmax = (pi*high).cos(), (pi*low).cos()
    trade = (cmax/cmin)*(1-cmin*cmin)
    norm_sq = 8*delta*delta
    first_deficit = (amax*amax+2*bmax*bmax)*pi*pi*norm_sq/(6*(1-trade/2))
    cap_error = first_deficit/amin
    alow, ahigh = amin-cap_error, amax
    ref_error = max((a0-alow).upper(),(ahigh-a0).upper())
    assert alow > 0 and ahigh**2<2*alow**2
    phi0=2*pi/3
    phase_low = (ahigh**2/(2*alow**2)-1).acos()
    phase_high = (alow**2/(2*ahigh**2)-1).acos()
    phase_error = max((phi0-phase_low).upper(), (phase_high-phi0).upper())
    first_error = ref_error+a0*phase_error
    second_error = (max((b0-bmin).upper(),(bmax-b0).upper())+2*b0*phase_error
                    +2*(1+cmax)*cap_error)
    e0, e1, e2 = (2*first_error+k*second_error for k in (1,2,4))
    A=arb(3).sqrt()*a0
    print("first deficit",first_deficit,"phase error",phase_error)
    print("score errors",list(map(float,(e0.upper(),e1.upper(),e2.upper()))))
    assert trade < q(".87")
    assert e0<q(".064") and e1<q(".09") and e2<q(".134")
    # Two critical points of each price-free score contrast.
    assert A/4 > e1
    assert A*(q(".65")+(2*q(".65")**2-1)/2) > e1
    assert A*(1-q(".65")**2).sqrt()/2 > e2
    # Position of the winning interval of a largest-price label, and price range.
    h=q(".14")
    assert A*h.sin()>e0
    assert A*arb(3).sqrt()*q(".75")/2>e0
    price_cap = e0+A*q("1.5")*(h+2*pi*delta)
    assert h+2*pi*delta<pi/3
    assert price_cap+e0 < A*arb(3).sqrt()*q(".75")/2
    print("price spread upper",float(price_cap.upper()))
    # Exact phase cost once the optimizers are consecutive.
    angle_bound=q(".1")
    assert first_deficit < amin**2*(1-angle_bound.cos())
    gains = amin**2*pi*pi/3
    assert gains*(arb(1)/2-angle_bound**2/24) > q(".12")
    assert gains*cmin**2*(2-(2*angle_bound)**2/6) > q(".107")
    print("phase lower bound terms",float((gains*(arb(1)/2-angle_bound**2/24)).lower()),
          float((gains*cmin**2*(2-(2*angle_bound)**2/6)).lower()))


def modal_control():
    """Evaluate the tangent lower bound on the four exponential control."""
    rate = q(".95")
    scale = 1 - rate**2
    exponents = [Fraction(1,4), Fraction(4), Fraction(32), Fraction(384)]
    amplitudes = [Fraction(1,24), Fraction(1,12), Fraction(1,5), Fraction(1)]
    center = sum(c/(1+a) for a,c in zip(exponents,amplitudes))
    exponents.append(Fraction(0))
    amplitudes.append(-center)
    assert sum(map(abs,amplitudes)) < Fraction(3,2)
    order = 560
    weight = [scale, scale*rate*arb.pi()/2]
    for n in range(2,order+1):
        weight.append(weight[n-2]*rate**2*n/(n-1))
    value = arb(0)
    full = arb(0)
    for n in range(1,order+1):
        def mgf(a):
            return (1 + enclose(a)*scale)**(-1-arb(n)/2)
        m1 = sum(enclose(c)*mgf(a) for a,c in zip(exponents,amplitudes))
        m2 = sum(enclose(c*d)*mgf(a+b)
                 for a,c in zip(exponents,amplitudes)
                 for b,d in zip(exponents,amplitudes))
        # a exp(-a/2)(.12 + .08675 a).
        coeff = q(".12") * n * (-arb(1)/2)**(n-1)
        if n >= 2:
            coeff += q(".08675")*n*(n-1)*(-arb(1)/2)**(n-2)
        variance = m2 - m1**2
        value += 2*weight[n]*coeff*variance
        full += weight[n]*(1-(-arb(1)/2)**n)*variance/6
    # |coeff| <= 1 since n/2^(n-1) <= 1 and n(n-1)/2^(n-2) <= 3.
    # Var <= 9/4, and weight[n] <= (n+1)*scale*rate^n.
    tail = 5*scale*rate**(order+1)*((order+2)/(1-rate)+rate/(1-rate)**2)
    value += arb(0,tail.upper())
    assert value > q(".00021233")
    print("four-exponential control angular reserve", value.str(14))
    full += arb(0,tail.upper())
    assert full > q(".0004094")
    print("exact full angular quadratic reserve on the control", full.str(14))


if __name__ == "__main__":
    certify()
    modal_control()
