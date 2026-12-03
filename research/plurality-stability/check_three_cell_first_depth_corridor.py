"""Directed tail corridor contraction and single-point crossing obstruction."""
from flint import arb, ctx

ctx.prec = 100
a, b = arb(9)/10, arb(91)/100
da, db = 1-a*a, 1-b*b
sa, sb = da.sqrt(), db.sqrt()
pi = arb.pi()
h = arb(21)/10000


def phi(x):
    return (-x*x/2).exp()/(2*pi).sqrt()


def Phi(x):
    return (x/arb(2).sqrt()).erf()/2+arb(1)/2


def tail(x):
    return (x/arb(2).sqrt()).erfc()/2


def schur(s0, cap, a=a, b=b, panels=2048):
    da, db = 1-a*a, 1-b*b
    sa = da.sqrt()
    decay = db/(4*(1+b*b))
    speed = ((1+b*b)/(2*db)).sqrt()
    prefactor = (2/(1+a*a)).sqrt()
    raw = (-decay*(s0+4)**2).exp().upper()
    for i in range(panels):
        lo, hi = arb(4*i)/panels, arb(4*(i+1))/panels
        ub = ((-decay*(s0+lo)**2).exp()*Phi(speed*hi)).upper()
        if ub > raw:
            raw = ub
    operator = prefactor*raw
    factor = (cap*cap/2).exp()/(a*Phi(a*s0/sa)*(1-b*b*cap*cap/(6*db)))
    return operator, operator*factor


def test_signed_first_shell(h, b, pressure_coefficient, radial_limit,
                            same_pair_limit, source_radius):
    db = 1-b*b
    sb = db.sqrt()
    D = arb(3)/200000
    pressure = pressure_coefficient*D
    H = arb(1)/50
    near_ray = (4-H*H).sqrt()
    sh_cross_z = 2*h/arb(3).sqrt()
    sh_cross = 2*D/(3*db)*((near_ray*near_ray+H*H)/2
                          -(near_ray-b*sh_cross_z)**2/(2*da)).exp()
    assert a*a*near_ray > b*sh_cross_z
    norm_floor = a*Phi(a*near_ray/sa)*(1-b*b*H*H/(6*db))

    def band_margin(R):
        radial = R*((1-a)/(1+a)).sqrt()+b*H*H/(sb*(2+near_ray))
        return 2*phi(arb(0))*h/sa*(norm_floor-Phi(radial))-pressure-sh_cross

    small_depth_margin = band_margin(radial_limit)
    pre_all = 12*phi(arb(0))*h/sb
    z_mid, t_mid = arb(8)/5, arb(6)/5
    assert a*a*z_mid > b*sh_cross_z
    mid_cross = 2*D/(3*db)*((z_mid*z_mid+t_mid*t_mid)/2
                           -(z_mid-b*sh_cross_z)**2/(2*da)).exp()
    modest_gap = Phi(a*z_mid/sa)*(2*Phi(a*H/sa)-1)
    modest_margin = modest_gap-2*phi(arb(0))*h/sb-mid_cross-pressure
    far_gap = arb(1)/2-2*tail(a*t_mid/sa)
    assert far_gap-pre_all-pressure > modest_margin

    # A distant cross-pair transfer close to the test tangent must be deep.
    source_z = arb(7)/5
    source_threshold = arb(3).sqrt()*source_z/2
    source_gap = arb(1)/2-2*tail(a*source_threshold/sa)
    assert source_gap > pressure+D*(source_radius**2/2).exp()/db
    source_peak = same_pair_limit+arb(1)/100
    assert source_radius > source_peak/a
    bound_low = ((near_ray*near_ray+H*H)/2
                 -(near_ray-b*source_z)**2/(2*da)).exp()/db
    assert a*a*near_ray > b*source_z
    bound_far = (source_peak**2/2
                 -a*a*(source_radius-source_peak/a)**2/(2*da)).exp()/db
    cross_cap = max(bound_low.upper(),bound_far.upper())
    same_pair_margin = band_margin(same_pair_limit)-2*D/3*cross_cap
    return small_depth_margin, modest_margin, same_pair_margin


def test_crossing(h):
    h_plus = 22*h/21
    start, seam, finish = arb(25)/4, arb(8), arb(801)/100
    reverse_left, reverse_right = arb(1)/2, arb(1)
    reverse_mass = ((Phi(h)-arb(1)/2)*(phi(start)-phi(seam))
                   +(Phi(h_plus)-arb(1)/2)*(phi(seam)-phi(finish)))
    reverse_mass /= phi(reverse_left)-phi(reverse_right)
    assert reverse_mass > 0
    assert reverse_mass < Phi(arb(1)/10**9)-arb(1)/2
    distance = 3*((Phi(h)-arb(1)/2)*(Phi(seam)-Phi(start))
                 +(Phi(h_plus)-arb(1)/2)*(Phi(finish)-Phi(seam))
                 +reverse_mass*(Phi(reverse_right)-Phi(reverse_left)))
    assert distance > arb(1)/10**13
    assert distance < arb(1)/10**10
    assert reverse_mass < Phi(75*distance)-arb(1)/2

    z, t = arb(8001)/1000, 43*h/42
    plus = 2*(Phi((seam-a*z)/sa)-Phi((start-a*z)/sa))
    plus *= Phi((h-a*t)/sa)-Phi(-a*t/sa)
    adverse = 2*tail((a*z-1)/sa)
    reference = 2*Phi(a*t/sa)-1
    margin = plus-adverse-reference
    assert margin > arb(1)/10000
    assert tail(a*z/sa) < arb(1)/10

    # Much of the same crossing's predecessor is not itself a winner.
    zbad, tbad = arb(6251)/1000, 19*h/21
    pos = 2*tail((start-a*zbad)/sa)*(Phi((h_plus-a*tbad)/sa)-Phi(-a*tbad/sa))
    pos += 2*tail((a*zbad-1)/sa)
    ref = Phi(a*zbad/sa)*(2*Phi(a*tbad/sa)-1)
    assert ref-pos > arb(1)/500
    return distance, margin, ref-pos


def main():
    for s0, cap, limit in ((arb(2),h,arb(942)/1000),
                           (arb(12)/5,arb(3)/20,arb(917)/1000),
                           (arb(3),arb(7)/20,arb(951)/1000),
                           (arb(7)/2,arb(7)/20,arb(866)/1000),
                           (arb(2),arb(1)/200,arb(942)/1000)):
        operator, contraction = schur(s0, cap)
        assert contraction < limit
        print("corridor", s0.str(5, radius=False), cap.str(5, radius=False),
              operator.str(12, radius=False), contraction.str(12, radius=False))
    wide_rows = ((arb(2), h, arb(979)/1000),
                 (arb(14)/5, arb(3)/20, arb(962)/1000),
                 (arb(3), h, arb(902)/1000),
                 (arb(5), arb(7)/20, arb(930)/1000))
    for start, depth, limit in wide_rows:
        worst = arb(0)
        for i in range(180,190):
            _, bound = schur(start, depth, arb(i)/200, arb(i+1)/200)
            worst = max(worst,bound.upper())
        assert worst < limit
        print("wide corridor",start.str(5,radius=False),depth.str(5,radius=False),
              worst.str(12,radius=False))
    tests = (
        (h, b, 16, arb(21)/5, arb(14)/5, arb(83)/20,
         (arb(18)/10**6, arb(28)/1000, arb(5)/10**5)),
        (arb(1)/200, b, 16, arb(99)/20, arb(59)/20, arb(83)/20,
         (arb(13)/10**6, arb(23)/1000, arb(16)/10**5)),
        (h, arb(19)/20, 26, arb(361)/100, arb(13)/5, arb(4),
         (arb(6)/10**6, arb(27)/1000, arb(47)/10**6)),
    )
    for *spec, limits in tests:
        values = test_signed_first_shell(*spec)
        for value, limit in zip(values, limits, strict=True):
            assert value > limit
        print("first-shell signed margins",*(v.str(12,radius=False) for v in values))
    for depth in (h, arb(1)/200):
        distance,margin,ref_loss = test_crossing(depth)
        for label,value in (("crossing mismatch",distance),
                            ("test winner margin",margin),
                            ("preceding test failure",ref_loss)):
            print(label, value.str(12,radius=False))


if __name__ == "__main__":
    main()
