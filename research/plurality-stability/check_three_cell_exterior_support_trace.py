"""Directed constants for exterior support and exact-line rigidity."""
from flint import arb, ctx

ctx.prec = 100

a, b = arb(9)/10, arb(91)/100
da, db = 1-a*a, 1-b*b
sa, sb = da.sqrt(), db.sqrt()
r0 = arb(39)/10
step = arb(1)/100
D = arb(3)/200000
pressure = 16*D
pi = arb.pi()
h = arb(1)/4
short = arb(7)/20
long = arb(6)/5
tail_cap = arb(59)/250
tangent_cap = arb(203)/1000
mean = arb(913)/1000


def phi(x):
    return (-x*x/2).exp()/(2*pi).sqrt()


def tail(x):
    return (x/arb(2).sqrt()).erfc()/2


def dt1(x):
    return (arb(1)/2-tail(2*a*x/sa))/2


def posterior_bounds(panels=2048):
    mass, tangent = arb(0), arb(0)
    for k in range(panels):
        lo, hi = arb(6*k)/panels, arb(6*(k+1))/panels
        cut = (r0*r0-da*hi*hi).sqrt()
        cap = tail((cut-mean*r0)/sa)+tail((cut+mean*r0)/sa)
        mass += 2*(tail(lo)-tail(hi))*cap
        tangent += 2*(phi(lo)-phi(hi))*cap
    return mass+2*tail(arb(6)), tangent+2*phi(arb(6))


def verify():
    mp, mq = posterior_bounds()
    assert mp < arb(235864)/10**6 and mq < arb(202907)/10**6
    assert mp < tail_cap and mq < tangent_cap
    assert b*(1+step/r0) < mean
    kernel = (r0*r0/2).exp()/db
    core_loss = kernel*D+pressure
    flat_h = arb(1)/2-tail(a*h/sa)
    large_negative_ray = arb(1)/2-2*tail(a/sa)
    near_negative_ray = (arb(2)/3).exp()*D/db+pressure
    core_derivative = 2*D*kernel*(h+(-arb(1)/2).exp()/sb)
    assert core_loss < flat_h and core_loss < large_negative_ray
    assert near_negative_ray < dt1(h)
    assert core_derivative+arb(1)/11 < dt1(h)/h
    assert core_loss < arb(175477)/10**6
    assert flat_h > arb(1971375)/10**7
    assert large_negative_ray > arb(46)/100
    assert core_derivative < arb(600326)/10**6
    assert dt1(h)/h > arb(6981015)/10**7
    z_mid = (r0*r0-long*long).sqrt()
    z_short = (r0*r0-short*short).sqrt()
    mid_gap = (1-tail(a*z_mid/sa))*(1-2*tail(a*short/sa))
    far_gap = arb(1)/2-2*tail(a*long/sa)
    norm_lower = (1-tail(a*z_short/sa))*phi(b*short/sb)
    norm_upper = tangent_cap+short/z_short*tail_cap.sqrt()
    assert norm_upper < norm_lower
    assert mid_gap > 2*tail_cap+pressure
    assert far_gap > 2*tail_cap+pressure
    assert mid_gap > arb(5301109)/10**7
    assert far_gap > arb(4867763)/10**7
    assert 66*phi(arb(0)) < 27
    assert (-arb(128)).exp() < arb(1)/10**55
    core_kernel = ((4*a*r0-a*a*(r0*r0+4))/(2*da)).exp()/db
    assert core_kernel < arb(1)/8
    for gap, gain, height in ((mid_gap,arb(57)/1000,arb(49)/10000),
                              (far_gap,arb(7)/500,arb(3)/2500)):
        assert gap-2*tail_cap-pressure-D/8 > gain
        assert 12*phi(arb(0))*height/sb < gain

    own_far_gain = arb(1)/3-2*pressure/3-tail(a*long/sa)-tail_cap-D/16
    assert own_far_gain > arb(9)/100
    assert 2*phi(arb(0))*arb(23)/500/sb < arb(9)/100
    source_peak = (b*((r0+step)**2+r0**2)/(2*(1+b))).exp()/db
    assert source_peak < 8500
    assert arb(9)/(100*8500) > arb(7)/10*D
    assert arb(57)/(1000*8500) > arb(2)/5*D

    # Uniform source projection from B2 treats sign and ray direction separately.
    assert 1/r0 < a*(a*r0-2)/da
    core_height = 75*D
    projection = 2*D*core_height*(b*r0+b*b*core_height)/(8*db)
    assert projection < arb(9)/10**8

    # Derivative on the normal segment from a shallow shell transfer to its ray.
    core_on_segment = ((4*a*z_short-a*a*(z_short*z_short+4))/(2*da)).exp()/db
    assert core_on_segment < arb(1)/7
    depth = arb(3)/2500
    strip = (phi(arb(1))**2+(2/pi)*phi(arb(0))**2).sqrt()
    unit_normal_core = (2+b*short)/sb * (2*D/7)
    unit_normal_annulus = 12*depth/sb * strip
    unit_normal_reference = 2*phi(b*short/sb)-(2/pi).sqrt()*tail(a*z_short/sa)
    full_derivative = a/sa*(unit_normal_reference-2*norm_upper
                           -unit_normal_core-unit_normal_annulus)
    assert full_derivative > arb(1)/6
    for name,value in (
        ("conditional exterior mass upper",mp),
        ("conditional tangential moment upper",mq),
        ("bounded initial gap upper",core_loss),
        ("bounded initial gap lower at h",flat_h),
        ("bounded initial derivative upper",core_derivative),
        ("bounded reference linear gap lower",dt1(h)/h),
        ("outer normalized derivative upper",norm_upper),
        ("outer normalized reference gap lower",norm_lower),
        ("middle-depth lower",mid_gap),("far-depth lower",far_gap),
        ("restricted B2 kernel upper",core_kernel),
        ("signed B2 projection error upper",projection),
        ("normal slope lower with shallow inward annulus",full_derivative),
    ):
        print(name, value.str(12, radius=False))


if __name__ == "__main__":
    verify()
