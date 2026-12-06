"""Replay the two-observation winner basin and the enlarged dilation entry."""

from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO

from flint import arb, ctx

import check_three_cell_larger_winner_basin_lens as lens
import check_three_cell_upper_anchor_dilation as upper_anchor
from check_three_cell_dilation_conical_entry import check_angular_row

a = arb(".90")
b = arb(".91")
sa = (1 - a*a).sqrt()
sb = (1 - b*b).sqrt()
D0 = arb(6) / 10000
pi = arb.pi()
angle = arb(13) / 40
P = arb("15.61")
spectator = 40
Smax = arb(1) / 20
C = arb(71) / 5

def cdf(x):
    return (1 + (x / arb(2).sqrt()).erf()) / 2

def pdf(x):
    return (-x*x/2).exp() / (2*pi).sqrt()



def set_cone_parameters():
    lens.D = D0
    lens.PRICE = 16 * D0
    lens.LAUNCH = 13 * lens.S // 4
    lens.posterior.cache_clear()


def check_cones():
    weights, cumulative = lens.gaussian_weights()
    with redirect_stdout(StringIO()):
        radii, depths = lens.seed_table()
    print("Compact posterior at radius", arb(lens.LAUNCH) / lens.S,
          lens.posterior(lens.LAUNCH), flush=True)
    assert (depths[1:] >= depths[:-1]).all()
    stages = [
        ((28, 45, 53), 1150000), ((1040, 1431, 1769), 1000000),
        ((88, 105, 137), 875000), ((4060, 4059, 5741), 600000),
    ]
    first, last = 9 * lens.RHO // 10, 91 * lens.RHO // 100
    panels = [(j, lens.noise_limits(j)) for j in range(first, last)]
    required = arb(505) / 1000
    assert 2 * required - 1 > lens.PRICE
    scale = lens.P * lens.P
    for stage, (cone, shift) in enumerate(stages):
        tail = lens.tails(cone, shift, required)
        prior = stages[:stage]

        def covering_mass(lo, hi, j, proxy, depth=0):
            xy = lens.observed(lo, hi, shift, cone)
            mass = lens.box_probability(
                j, xy, proxy, lo, shift, cone, radii, depths,
                weights, cumulative, prior,
            )
            if 1000 * mass > 505 * scale:
                return mass
            assert depth < 3, (stage, lo, hi, j, mass)
            mid = (lo + hi) // 2
            return min(covering_mass(lo, mid, j, proxy, depth + 1),
                       covering_mass(mid, hi, j, proxy, depth + 1))

        step = lens.S // lens.RGRID
        least = scale
        for lo in range(lens.LAUNCH, 12 * lens.S, step):
            hi = min(lo + step, 12 * lens.S)
            for j, proxy in panels:
                least = min(least, covering_mass(lo, hi, j, proxy))
        print("Pure cone", stage + 1, "compact lower numerator", least,
              "tail", tail, flush=True)


def check_scores():
    Z0=arb(".84")
    h=arb("4.185")
    assert h*pdf(h*D0)*(cdf(Z0)-arb(".5"))>arb(".5")

    def price(u):
        s=(1-u*u).sqrt()
        return h*(2/pi).sqrt()*u/s+((Z0*Z0+(h*D0)**2)/2).exp()/(s*s)
    assert price(b)<P
    print("price upper",price(b))

    floor = arb(1)/3 - 2*P*D0/3
    reference_drop = (
        spectator*a/sa * pdf(spectator*b*D0/sb + 1/arb(3).sqrt())
        * (2*cdf(arb(1))-1)
    )
    assert reference_drop > arb("0.5").exp()/(2*sb*sb) + arb(2*P)/3
    print("compact spectator coefficient", reference_drop-arb("0.5").exp()/(2*sb*sb)-arb(2*P)/3)

    launch = arb(13)/4
    mid_low = floor-cdf(-a/(2*sa))-D0*arb(2).exp()/(2*sb*sb)
    posterior = lens.posterior(lens.LAUNCH)
    assert posterior < arb(".24833")
    mid_high = floor-cdf(-a/sa)-posterior
    assert mid_low > arb(".16") and mid_high > arb(".05")
    print("compact spectator seed",mid_low,mid_high)

    start = arb("3.1")
    assert start/launch < (pi/12).cos()
    delta_z = arb(1)/100
    slab = (
        floor - cdf((spectator*D0-a*start)/sa)
        - cdf(-((1-b)*start-b*delta_z)/sb)
    )
    assert (1-b)*start > b*delta_z
    assert slab > arb(".069")
    print("slab propagation", slab)

    physical_min = sb/20
    assert physical_min > arb(".0207")
    assert Smax/2 > spectator*D0
    assert b*Smax/sb<1
    forward_lb = 3*a*angle.sin()/(40*(2*pi).sqrt()) * (-(b*angle.sin()/20)**2/2).exp()
    assert forward_lb - C*D0 > arb(".0000776")
    print("inner forward transfer endpoint margin", forward_lb-C*D0)
    back_depth = physical_min*arb(3).sqrt()/2
    back_lb = (cdf(2*a*back_depth/sa)-arb(".5"))/2
    back_margin=back_lb-D0*(P+(Smax*Smax/2).exp()/(sb*sb))
    assert back_margin > arb(".0019")
    print("inner backward transfer margin",back_margin)

    def forward(R):
        return cdf(a*R/(2*sa)) * (2*cdf(a*R*angle.sin()/sa)-1)

    for j in range(1,65):
        lo = arb(j)/20
        hi = arb(j+1)/20
        crude = D0*(hi*hi/2).exp()/(sb*sb)
        exact = 2*lens.posterior(50000*(j+1)) if j>=57 else crude
        err=exact if exact<crude else crude
        assert forward(lo) - P*D0 - err > arb(".0001"),(j,forward(lo)-P*D0-err)
    delta = arb(".022")
    assert sa/20 < delta
    mirror = (
        3*a/(2*(2*pi).sqrt()*sa)*(pi/3+angle).cos()
        - b*b/(sb*sb)*delta
        - 2*D0*(delta*delta/2).exp()/(sb*sb)*(delta+arb("-.5").exp()/sb)
    )
    assert mirror > arb(".127")
    print("central reflection margin", mirror)

    rotation=2*pi*D0/(3*(-delta*delta/2).exp())
    assert rotation<arb(13)/10000 and angle+rotation<pi/6
    print("common rotation",rotation)

    assert angle > pi/12 and angle < pi/6
    assert 4*angle < 2*pi/3
    assert 3*angle < pi/3


def check_anchor_strip():
    cap = arb(3) / 500
    unit=arb(1)/1000
    mass=arb(0)
    ss=[unit*j for j in range(5001)]
    lows=[(-s*s/2).exp() for s in ss]
    for j in range(5,160):
        lo, hi=arb(j)/100,arb(j+1)/100
        assert lo>=Smax/2 and lo>arb(3).sqrt()*cap and arb(3).sqrt()*lo>cap
        d=(hi*hi+Smax*Smax).sqrt()/sb
        xhi=(Smax*Smax/2).exp()
        ylo=(lo*lo/2).exp()
        yhi=((hi*hi+cap*cap)/2).exp()
        plus=(xhi*lows[-1]).upper()
        minus=(yhi*lows[-1]).upper()
        for u,low in zip(ss[1:],lows[:-1]):
            right=(-((u+d)**2)/2).exp()
            # Take the positive Gaussian at the left endpoint.
            a1=(xhi*low-ylo*right).upper()
            a2=(yhi*low-right).upper()
            plus=max(plus,a1)
            minus=max(minus,a2)
        osc=(plus+minus)/(sb*sb)
        rate=a/sa
        k=b/sb*(2*pdf(arb(0))*cdf(b*hi/sb)+
            pdf(rate*(arb(3).sqrt()*lo-cap)/2)*cdf(rate*(-lo+arb(3).sqrt()*cap)/2))
        if osc<C:
            depth=((C-osc)/k).lower()
            assert depth>0 and depth*D0<cap
            mass+=depth*pdf(cap)*(cdf(hi)-cdf(lo))
    assert mass > arb(".52086")
    print("anchor strip mass/D",mass)


def check_trace():
    pi = arb.pi()
    a, b = arb(9)/10, arb(91)/100
    sa, sb = (1-a*a).sqrt(), (1-b*b).sqrt()
    k = arb(295)/10**6
    cap = arb(3)/20000000
    radius = arb(117)/100
    normal = arb(33)/100
    tangent=(1-normal*normal).sqrt()
    c0, c1 = a*radius/sa, b*radius/sb
    q0 = arb(1)/3
    assert (cap/a).sqrt()/(2*arb(2).log()) < k
    assert 2*(cap/a).sqrt()/radius**2 < arb(".000596462")

    check_angular_row(pi, k, arb(2)/5)
    U = (2*k+arb(".38")*k*k)/arb(".4")
    q = (pi*(q0-k)).sin()/pi
    assert (q*pi)**2 * (1-(pi*(q0+k))**2/12) > arb(".67")
    bound=(U/arb(".67")).sqrt()*pi
    assert 2*(q*pi)**2*(1-bound**2/2)*(1-bound**2/12)>arb("1.47")
    bound=(U/arb("1.47")).sqrt()*pi
    assert 2*(q*pi)**2*(1-bound**2/2)*(1-bound**2/12)>arb("1.488")
    S=(3*U/arb("1.488")).sqrt()
    assert 2*(q0-k)-2*S>arb(1)/2
    assert q0+k<arb(1)/2
    E=2*pi*S
    lower_sine=(pi*(q0-k)-E/2).sin()
    assert pi*(q0+k)+E/2<pi/2 and lower_sine>0
    delta=arb(1)/4
    V=2*pi*(q0+k)
    assert pi*k+E+V/2<pi/2
    slope=4*lower_sine*(pi*k+E+delta/2).cos()*(delta/2).sin()/delta
    assert 4*lower_sine*(pi*k+E+V/2).cos()*(V/2).sin()>slope*delta
    assert q*q>U
    regret=U/(q+(q*q-U).sqrt())
    assert regret<slope*3*delta*delta/(2*pi)
    d = k + (6*regret/(pi*slope)).sqrt()
    print("first-harmonic gain and conical mismatch",slope,d,flush=True)
    assert d < arb(".061623")

    peak = (-c1*c1/2).exp() + (2*pi).sqrt()*c1*cdf(c1)
    num=4096
    slabs=128
    angles=[(pi*j/(2*num)).union(pi*(j+1)/(2*num)) for j in range(num)]
    peak_grad=arb(0)
    for i in range(slabs):
        lo=c0+(c1-c0)*i/slabs
        hi=c0+(c1-c0)*(i+1)/slabs
        c=lo.union(hi)
        coeff=c*(-c*c/2).exp()
        for angle in angles:
            u=c*angle.cos()
            h=angle.sin()*coeff*(u+(2*pi).sqrt()*(1+u*u)*(u*u/2).exp()*cdf(u))
            peak_grad=max(peak_grad,h.upper())
    err=(radius*radius/2).exp()/sb**2*k+peak*(d+k)/2
    grad_err=2*radius*((radius*radius-1)/2).exp()/sb**3*k+2*peak_grad*d
    price_bound=5*a.acos()/(4*pi)-(1-b)/2
    m1=arb(1)/4-cdf(-c0*tangent)-err
    m2=2*cdf(c0*normal)+cdf(c0*arb(3).sqrt()/2)-2-price_bound-2*err
    assert c1*normal<1
    m3=2*tangent*c0*pdf(c0*normal)*cdf(c0*tangent)-normal*c1*pdf(c0*tangent)-grad_err
    print("pivot margins",m1,m2,m3,flush=True)
    assert m1 > arb(".0359") and m2 > arb(".01637") and m3 > arb(".00876")
    print("final mismatch upper", 2*(cap/a).sqrt()/radius**2,flush=True)

def check_upper_anchor():
    # Replay the integer spectral bound and two bounded ray ranges of UA4.
    upper_anchor.spectrum()
    lo = upper_anchor.cutoff_low
    hi = upper_anchor.cutoff_high
    split = upper_anchor.split
    low_cells = upper_anchor.verify_patch(lo, Fraction(0), split)
    high_cells = upper_anchor.verify_patch(hi, split, Fraction(1))
    p = arb(split.numerator) / split.denominator
    assert 2*p-1+4*upper_anchor.rhi/upper_anchor.d(upper_anchor.rhi)*p*(1-p)<0
    assert (1-upper_anchor.ql)/2<p
    L = arb(hi)
    poly_tail = upper_anchor.curv*(-L).exp()*(2*L**3+10*L**2+24*L+24)
    L = arb(lo)
    ap = upper_anchor.ap
    t = 1-ap
    exp_tail = (upper_anchor.ee * upper_anchor.c * p*p/2 * ap
                * (-t*L).exp() * (L*L/t**2+4*L/t**3+6/t**4))
    b = arb(537) / 10**8
    whole = upper_anchor.bound*b*b + poly_tail + exp_tail
    assert whole < arb(3) / 20000000, whole
    print("Upper-anchor cells", low_cells, high_cells,
          "dilation upper bound", whole, flush=True)


if __name__ == "__main__":
    ctx.prec = 120
    set_cone_parameters()
    check_anchor_strip()
    check_scores()
    check_trace()
    check_upper_anchor()
    check_cones()
