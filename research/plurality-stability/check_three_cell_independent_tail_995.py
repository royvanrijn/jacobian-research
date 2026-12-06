"""Directed wide-band comparison for independent balanced tail means."""
import json
from fractions import Fraction as Q

from flint import arb, arb_mat, ctx

from check_three_cell_aligned_gain_upper_995 import aligned_head
from check_three_cell_asymmetric_995_tail import interval as A
from check_three_cell_signed_two_mode_no_go_995 import INPUT, gamma_half_tail

LEFT, CENTRE, RIGHT = map(Q, (".99488", ".995", ".995016"))
TAIL = 105
PIVOT = 154
POSITIVE = (
    105, 106, 107, 108, 112, 113, 114, 122, 123, 124, 126, 127,
    128, 130, 131, 134, 135, 137, 139, 141, 142, 143, 146, 147,
    150, 151, 152, 156,
)
CENTER_AMPLITUDE = Q(".0012")
RADIUS = Q(".0002")
SPECTATOR_RADIUS = Q(".0001")
PANEL = Q("1e-5")
BALANCE_PRICE = Q("-.0044")
ORDER = 4100
HARMONICS = 240


def tail_prices(r, survival, widths):
    """Enclose every integrated annular leading score, with no radial cutoff."""
    d = 1-r*r
    pi = arb.pi()
    ends = [-A(s).log()/d for s in survival[1:-1]]
    exponential = [(-x).exp() for x in ends]
    tails = [exponential.copy(), [gamma_half_tail(x) for x in ends]]
    step = [
        [x*v for x,v in zip(ends,exponential,strict=True)],
        [4*x*x.sqrt()*v/(3*pi.sqrt()) for x,v in zip(ends,exponential,strict=True)],
    ]
    table = arb_mat([
        [f for m in range(HARMONICS+1) for f in (
            (x,(1-x)/2) if m==0 else
            ((m*x).sin_pi()/(m*pi),(m*(1-x)/2).sin_pi()/(m*pi))
        )]
        for x in map(A,widths)
    ])
    tail_widths = list(map(A,widths[TAIL:]))
    cosine = arb_mat([
        [(m*x).cos_pi() if j==0 else -(m*(1-x)/2).cos_pi() for x in tail_widths]
        for m in range(HARMONICS+1) for j in range(2)
    ])
    prices = [arb(0) for _ in tail_widths]
    rate = d
    parity = [arb(1),pi/4]
    angular_error = arb(0)
    stability = arb(0)
    stability_tail = arb(0)
    for n in range(ORDER+1):
        seed = n%2
        tail = [arb(1),*tails[seed],arb(0)]
        shell = [a-b for a,b in zip(tail[:-1],tail[1:],strict=True)]
        moment = arb_mat(1,len(shell),shell)*table
        coefficient = parity[seed]
        weighted = [arb(0) for _ in range(2*(HARMONICS+1))]
        for m in range(seed,min(n,HARMONICS)+1,2):
            weight = rate*coefficient*(1 if m==0 else 2)
            a,b = moment[0,2*m],moment[0,2*m+1]
            weighted[2*m] = 2*weight*a
            weighted[2*m+1] = 2*weight*b
            stability += weight*(a*a+2*b*b)
            coefficient *= arb(n-m)/(n+m+2)
        projected = arb_mat(1,len(weighted),weighted)*cosine
        prices = [value+shell[TAIL+i]*projected[0,i] for i,value in enumerate(prices)]
        if n>HARMONICS:
            first = HARMONICS+2-seed
            assert first <= n
            ratio = arb(n-first)/(n+first+2)
            angular_error += 8*rate*coefficient/(pi*first*(1-ratio))
            stability_tail += rate*coefficient
        if seed:
            parity[1] *= arb((n+2)**2)/((n+1)*(n+3))
        rate *= r
        tails[seed] = [old+add for old,add in zip(tails[seed],step[seed],strict=True)]
        scale = 2/arb(n+4)
        step[seed] = [value*x*scale for x,value in zip(ends,step[seed],strict=True)]

    start = ORDER+1
    degree_error = 4*rate*((2+arb(start+1).log())/(1-r)
                           +r/((start+1)*(1-r)**2))
    error = angular_error+degree_error
    assert error < A(Q("2e-7")), error
    stability_tail += (1+r)*r**start
    simplex = arb(1)/3+3*((-r).acos()**2-(r/2).acos()**2)/(4*pi*pi)
    return tuple(value+arb(0,error.upper()) for value in prices), stability+stability_tail-simplex


def main():
    ctx.prec = 130
    fixture = json.loads(INPUT.read_text())
    widths = tuple(map(Q,fixture["single_label_mass"]))
    survival = tuple(map(Q,fixture["survival"]))
    assert len(widths)==158 and survival[TAIL]==Q(3,4)
    assert all(0<=w<=Q(".356") for w in widths)
    assert min(widths[TAIL:])>=Q(".330")
    assert all(a>b for a,b in zip(survival,survival[1:]))
    assert sum((a-b)*w for a,b,w in zip(survival[:-1],survival[1:],widths,strict=True))==Q(1,3)
    mass = tuple(survival[i]-survival[i+1] for i in range(TAIL,len(widths)))

    sign = [Q(0) if i==PIVOT else Q(1) if i in POSITIVE else Q(-1)
            for i in range(TAIL,len(widths))]
    j = PIVOT-TAIL
    sign[j] = -sum(a*b for a,b in zip(sign,mass,strict=True))/mass[j]
    assert max(map(abs,sign))<=1
    assert sum(a*b for a,b in zip(sign,mass,strict=True))==0
    nominal = (*widths[:TAIL],*(w+CENTER_AMPLITUDE*v
               for w,v in zip(widths[TAIL:],sign,strict=True)))

    l,r0,u = map(A,(LEFT,CENTRE,RIGHT))
    dl,du = 1-l*l,1-u*u
    L = -A(survival[TAIL]).log()
    pi = arb.pi()
    e = arb(1).exp()
    maximum = CENTER_AMPLITUDE+RADIUS
    weight = A(sum(mass))
    endpoint = []
    base_ends = []
    for r in (l,u):
        price,base = tail_prices(r,survival,widths)
        base_ends.append(base.upper())
        centre_price = sum(A(CENTER_AMPLITUDE*v)*p for v,p in zip(sign,price,strict=True))
        residual = A(RADIUS)*sum(abs(p-A(BALANCE_PRICE*m))
                                for p,m in zip(price,mass,strict=True))
        endpoint.append((centre_price+residual).upper())
    # Polar reference prices use variable physical radius on the unbounded tail.
    second = 2*weight*(
        4*(L+1)/du+4*u*(2/pi).sqrt()*(L+2)/du**(arb(3)/2)
        +(8*u*u+4*(1+u*u)/e)/(du*du))
    chord = A(maximum*(RIGHT-LEFT)**2/8)*second
    assert u/(2*pi*du).sqrt()<4
    panel_debit = 8*A(PANEL*maximum)*weight
    cosine,tilt = map(A,map(Q,(".52",".36")))
    assert (pi*A(Q(".330")-maximum)).cos()<cosine
    assert 2*(max(widths)+maximum)<1
    p,q = (1-tilt)/dl,(1-u*u*cosine*cosine/tilt)/dl
    assert p>0 and q>0
    leading = A(maximum**2)*(-p*L).exp()/(du*p*q)
    credit = -max(endpoint)-chord-panel_debit-leading
    assert credit>A(Q("5.0e-6")), credit
    print("Independent tail uniform leading credit",credit.lower(),flush=True)

    # Reuse the certified core angular and spectator bounds from TA12.
    d = 1-r0*r0
    base,base_tail = aligned_head(r0,ORDER,HARMONICS,survival,widths)
    base_centre = (base+base_tail).upper()
    simplex_curvature = 3/(2*pi*pi)*(1/du+pi*u/(du*du.sqrt())
                                   +pi*u/(8*(1-u*u/4)**(arb(3)/2)))
    assert simplex_curvature<500
    left_base = max(base_ends[0],base_centre)+A(Q(500,8)*(CENTRE-LEFT)**2)
    right_base = max(base_ends[1],base_centre)+A(Q(500,8)*(RIGHT-CENTRE)**2)
    J = A(Q(76523,10**9))
    left_loss = l/r0*(d/dl)**2*(-2*L*(1/(1+l)-1/(1+r0))).exp()*J
    exponent = 15+8*r0*L**3*arb(-15).exp()/(9*d*d*J)
    right_loss = (-exponent*d/r0*(u/du-r0/d)).exp()*J
    fixed_core_reserve = (min((left_loss-left_base).lower(),(right_loss-right_base).lower())
                          -A(Q("8.30e-8")))
    assert fixed_core_reserve>A(Q("-4.24e-6")), fixed_core_reserve
    print("Fixed core reserve before leading credit",fixed_core_reserve.lower(),flush=True)
    actual_deficit = fixed_core_reserve+credit
    assert actual_deficit>A(Q("1.4e-6")), actual_deficit
    print("Independent tail uniform ordinary deficit",actual_deficit.lower(),flush=True)

    # A full subfamily still beats the simplex in the aligned relaxation.
    rates = (LEFT,(LEFT+CENTRE)/2,CENTRE,RIGHT)
    heads = [aligned_head(A(r),ORDER,HARMONICS,survival,nominal)[0].lower() for r in rates]
    nrate = (2/(e*u*(1-u)))**2
    assert nrate<25000
    nominal_lower = min((min(a,b)-A(Q(25000,8)*(right-left)**2)).lower()
                        for left,right,a,b in zip(rates[:-1],rates[1:],heads[:-1],heads[1:],strict=True))
    nominal_price,_ = tail_prices(r0,survival,nominal)
    drift = 2*weight*((2/pi).sqrt()*(L+2)/du.sqrt()+4*u/(e*du))
    span = max(CENTRE-LEFT,RIGHT-CENTRE)
    linear = A(RADIUS)*(sum(map(abs,nominal_price))+A(span)*drift+8*A(PANEL)*weight)
    row = weight*(2+u*(pi/du).sqrt()*(L+2))
    negative = A(Q(3,2)*RADIUS**2+2*SPECTATOR_RADIUS**2)*row
    aligned_lower = nominal_lower-linear-negative
    assert aligned_lower>A(Q("1.2e-5")), aligned_lower
    print("Independent tail uniform aligned excess",aligned_lower.lower(),flush=True)


if __name__=="__main__":
    main()
