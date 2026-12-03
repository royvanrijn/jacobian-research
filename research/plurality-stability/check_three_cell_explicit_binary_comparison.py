"""Directed scalar budget for the radius-nine binary relative comparison."""

import json

from flint import arb, ctx

from check_three_cell_wide_chart import constants, maximum_monomial, normal_pdf


def core_constants(e, delta):
    radius = arb(27)
    pi = arb.pi()
    one = arb(1)
    rho = one - e**2/2
    a = ((one+rho)/2).sqrt()
    phi0 = normal_pdf(arb(0))
    assert rho > arb(".9999") and a > arb(".9999")
    assert rho/a <= 1
    assert 1/(one+rho) < arb(".501")
    assert 1/(8*(one+rho)**2) < arb(".032")
    assert 2*radius/(one+rho) < arb("27.1")
    assert one/(2*(one+rho)) < arb(".251")
    assert 2/radius > delta
    assert arb(".251") + arb(".064")*e**4*2 < 1

    # In the rectangle exponent, b is bounded by 2*delta^2 + 2*e*delta.
    b_per_delta = 2*delta + 2*e
    ratio_loss = (arb(".501")*28**2*delta + arb("27.1")
                  + arb(".501")*delta + arb(".251")*e
                  + arb(".26")*e**2*b_per_delta*radius**2
                  + arb("1.5")*b_per_delta)
    assert ratio_loss < arb("27.2") + 400*delta
    assert arb(".32")*ratio_loss < 9
    assert one/(pi*a) < arb(".32")

    # The shifted density and its integrated constant tail cost the same.
    assert 29*(29*delta).exp() < 30
    assert phi0**2/a < arb(".16")
    assert (2*phi0**2/a)*(one/2 + e**2/(24*a**2)) < arb(".161")
    trace_factor = one/phi0 + (3/(2*phi0)).sqrt()
    normal_main = arb("4.8")*trace_factor
    normal_fourth = (arb(".161")*28**2*delta*(one+30*delta)
                     *trace_factor/2)
    assert normal_main + normal_fourth < 23

    # Conditional score and the weighted strip integrals.
    assert (arb(".999")**2)/8 > one/9
    assert (arb(1)/4000000).exp() < arb("1.001")
    assert arb("1.001")*6**(one/2)/6 < arb(".41")
    assert arb("1.001")*arb(".501") < arb(".502")
    width = arb(23)/144
    assert (3*(pi/width).sqrt()/2).sqrt() < 4
    assert (3*pi.sqrt()/(4*width**(arb(3)/2))).sqrt() < 6
    assert maximum_monomial(1,arb(7)/144) < 2
    assert maximum_monomial(2,arb(7)/144) < 8
    # Terms linear in |h| use sqrt(e)*P <= sqrt(G) and 2sqrt(GZ)<=G+Z.
    spec_e = (arb(".081")+arb(".321") + arb(".32")*arb(".252")*2
              +arb(".32")*arb(".207")*2
              +arb(".321")*arb(".501")*3)
    spec_q = (arb(".32")*arb(".41")*8+arb("64.2")
              +arb(".321")*arb(".501")*800)
    assert spec_e < 3 and spec_q < 200

    # The ordered cross-strip sum has absolute label factor one.
    assert one/(4*pi**2*a**2) < arb(".026")
    assert (one-2**(one/2)*delta)**2/2 > arb(".49")
    assert (3**(one/2)+2*delta)+e**2/2 < arb("1.734")
    assert maximum_monomial(1,arb(".24")) < arb(".88")
    assert maximum_monomial(2,arb(".24")) < arb("1.54")
    assert arb("1.734")*maximum_monomial(2,arb(".24")) < arb("2.7")
    ordered = 2*arb(".026")*(pi/(arb(7)/16)).sqrt()/2
    assert ordered*(arb("2.7")+e+2*delta) < arb(".19")

    # Third derivative of the translated midpoint over the union of three strips.
    assert (maximum_monomial(3,one/4)
            +3*maximum_monomial(1,one/4)) < 6
    assert 12/(a**3)*3*2**(one/2)/(2*pi.sqrt()*a*6) < 3
    assert 23+3+3*e+200*delta < 27
    assert arb(".19")+3*e+200*delta < one/4


def anchor_bounds(radius, e, delta):
    one = arb(1)
    # e^{-k} exp(-b/e^2) <= 720 e^{12-k}/b^6 uniformly for e<=the endpoint.
    def tail(b,k):
        return 720*e**(12-k)/b**6

    tau = normal_pdf(radius)*(radius+2+2/radius)/radius**2
    assert tau < arb("1.5e-19")
    A = max((1200*(10**6*e*(e**2+delta**2)+e**3)
             +21600*tail(arb(2)/3,3)).upper(),
            (38400*(delta**4+e**2*delta**2)).upper())
    B = 1200*10**6*tau+55296000*tail(arb(2)/3,4)/radius**2
    C = 7*tail(one/32,2)
    assert A < 1
    core = 700000*(one+C)/(one-A)
    exterior = B*(one+C)/(one-A)
    assert core < 700900 and exterior < arb("2e-10")

    # The displacement estimate by itself uses a much smaller coefficient.
    phi0=normal_pdf(arb(0))
    translation_factor=(1+3*phi0/2)*arb(4)/3
    assert 24*600*translation_factor < 31000
    assert 44*translation_factor+2 < 31000 and translation_factor < 3
    mean_core = (100*(10**6*e*(e**2+delta**2)+e**3)
                 +1800*tail(arb(2)/3,3))
    mean_junction = 3200*(delta**4+e**2*delta**2)
    mean_exterior = 100*10**6*tau+4608000*tail(arb(2)/3,4)/radius**2
    displacement_denominator = one-3*e*mean_core
    assert displacement_denominator > 0
    assert (31000+3*e*mean_junction*core)/displacement_denominator < 31001
    assert (3*e*(mean_exterior+mean_junction*exterior)
            /displacement_denominator < arb("1e-14"))
    return A, tau.upper()


def comparison(radius, e, delta, height):
    one = arb(1)
    anchor_loss, tau = anchor_bounds(radius,e,arb("1e-8"))
    joined_core,joined_outer = arb(700900),arb("2e-10")
    displacement_core,displacement_outer = arb(31001),arb("1e-14")

    # Keep the separate coefficients of the full-line to sector conversion.
    pi=arb.pi()
    phi0=normal_pdf(arb(0))
    rho=one-e**2/2
    a=((one+rho)/2).sqrt()
    assert (rho/a)**2/2 > one/16
    assert phi0**3/(2*a) < arb(".032")
    assert phi0/(2*a) < arb(".2")
    assert 4*pi/3 < arb("4.19")
    assert 2*pi*arb(".2") < arb("1.26")
    assert 2*pi*arb(".032") < arb(".202")
    row_junction=9*arb(".202")+one/4
    row_displacement=27+9*arb("1.26")-row_junction
    tangent=9*arb("4.19")+row_junction*joined_core+row_displacement*displacement_core
    taylor_core=delta*tangent
    taylor_outer=delta*(row_junction*joined_outer+row_displacement*displacement_outer)

    off_window = 15*720*(12/radius**2)**6*e**10
    common = 4800*height**2+arb(".9")*height**2+off_window
    separated = 50000*720*(2000/radius**2)**6*e**10
    core_before_chart = ((one-e**2/2)/32-arb("1.03")/radius**2
                         -common-25*separated*displacement_core)
    core = core_before_chart-taylor_core-1250*delta**2*displacement_core
    outer_pre = min(arb(".05065")-arb("2.6")/radius**2,arb(".00245"),
                    arb(".9799"),one/450)
    outer = (outer_pre-common-taylor_outer-1250*delta**2*displacement_outer
             -840*normal_pdf(radius)/radius-separated*(25*displacement_outer+5/radius**2))
    assert core>one/512 and outer>one/512

    # Positive solution for the chart cutoff in this quadratic budget.
    bonus=core_before_chart-one/512
    second=1250*displacement_core
    budget_limit=2*bonus/(tangent+(tangent**2+4*second*bonus).sqrt())
    return {
        "relative_core_lower":str(core.lower()),
        "relative_exterior_lower":str(outer.lower()),
        "taylor_core_upper":str(taylor_core.upper()),
        "budget_root":str(budget_limit),
        "anchor_absorption_upper":str(anchor_loss),
        "exterior_pressure_tail_upper":str(tau),
    }


def main():
    ctx.prec = 130
    radius,e,delta,height = arb(9),arb("1e-4"),arb(64)/10**10,arb("1e-4")
    constants(radius,e)
    core_constants(e,arb("1e-8"))
    assert (-(height**2)/2).exp() > arb(".9999")
    assert (6*radius*delta).exp() < arb("1.0001")
    data = comparison(radius,e,delta,height)
    print(json.dumps(data,sort_keys=True))


if __name__=="__main__":
    main()
