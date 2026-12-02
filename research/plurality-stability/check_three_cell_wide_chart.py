"""Directed scalar checks for the wide radius-nine comparison."""

import json
from math import comb

from flint import arb, ctx

from check_three_cell_quantitative_junction import normal_cdf, normal_pdf


def maximum_monomial(power, rate):
    if power == 0:
        return arb(1)
    return (arb(power)/(2*rate*arb(1).exp()))**(arb(power)/2)


def weighted_sum(power, offset, scale):
    terms = [arb(j+offset)**power*(-arb(j*j)/scale).exp() for j in range(1,21)]
    # For j >= 21 the ratio of successive terms is bounded by the first ratio.
    ratio = (arb(22+offset)/(21+offset))**power*(-arb(43)/scale).exp()
    return sum(terms) + arb(21+offset)**power*(-arb(441)/scale).exp()/(1-ratio)


def constants(radius, e):
    one = arb(1)
    pi = arb.pi()
    for k,bound in ((1,3),(2,13),(3,80)):
        assert sum(comb(k,j)*arb(".001")**(k-j)*maximum_monomial(j,arb(".03"))
                   for j in range(k+1))<bound
    assert maximum_monomial(2,arb(".14"))<3
    assert maximum_monomial(4,arb(".14"))<30
    polynomial = (12*80+arb(".078")*3*3+arb(".258")*3+arb(".252")*13*3
                  +arb(".001638")*30+arb(".005418")*3+26+arb(".039")+arb(".043"))
    assert polynomial<1000
    assert arb(".017").exp()/(4*pi**2*(arb(7)/8))<arb(".03")
    assert (pi/arb(".34"))**(arb(3)/2)<29
    assert arb(".45").exp()*(1+one/(9*radius**2))/(1-arb(".1")/radius**2)<arb("1.6")
    assert 2*29*arb("1.6")*2*pi<800
    assert 3*13*arb(".722").exp()*8<650
    assert 8*pi/arb(".35")*maximum_monomial(1,arb(".0075"))<400
    assert 6*(40*pi).sqrt()<70
    assert arb(32)*800/6<5000
    assert normal_pdf(arb(0))**2/(2*(arb(7)/8).sqrt())<arb(".086")

    assert weighted_sum(1,0,17)<10
    assert weighted_sum(1,0,3)<2
    assert weighted_sum(2,1,17)<60
    assert 2*(125+4*29)<500 and 2*20*29<1200
    assert pi.sqrt()*16**(arb(3)/2)/4<29
    assert 2*pi.sqrt()<4
    v = arb(15)/16
    assert ((pi/v).sqrt()/2+1/v+3*pi.sqrt()/(4*v**(arb(3)/2))
            +1/v**2+3*pi.sqrt()/(8*v**(arb(5)/2)))<10

    rho = 1-e**2/2
    a = ((1+rho)/2).sqrt()
    assert (-one/2).exp()*(1-(-one).exp())**2>arb(6)/25
    assert normal_cdf(one)-one/2>arb(6)/25
    assert (1+10*e)/(1+rho)<arb(".503")
    assert (1-(-arb(10)).exp())*(normal_cdf(arb("1.503"))-normal_cdf(arb(".503")))>arb(6)/25
    assert normal_pdf(arb(".005"))>arb(".39")
    assert 4/(pi*a)<arb("1.28")
    assert arb(".235")*(arb(".78")*radius-1)-arb("1.28")>arb(".13")
    assert (1-one/80000)*(one/8-1/(4*rho*radius**2))>one/9
    assert 18000*2*12**2*10000*e**2<radius**4
    assert 2*(12*pi+46/radius**2)<80
    assert 160+48/radius**2<161 and 18+72/radius**2<19
    assert pi/(2*arb(".99"))<arb("1.6")
    ims_factor = (arb(8)/5)**2*arb("1.001")/(2*pi*arb(".9999"))
    assert ims_factor*arb("1.0001")/normal_pdf(arb(0))<arb("1.03")
    assert ims_factor/(arb(".9999")*normal_pdf(arb(0)))**2<arb("2.6")
    assert one+9*(e*radius)**2<arb("1.001")
    assert arb("1e-21")*(3+one/(2*pi))+12*(-arb(121)/2).exp()<arb("4e-21")


def comparison_budget(radius, e, delta, height, anchored_core, outer_scale):
    one = arb(1)
    anchored_outer = outer_scale*6*32**3*e**6
    factor = 5000*delta*radius**4
    taylor_core = factor*(5+6*anchored_core)
    taylor_outer = factor*6*anchored_outer
    common = 4800*height**2+arb(".9")*height**2+90*(12/radius**2)**3*e**4
    separated = 300000*(2000/radius**2)**3*e**4
    core = ((1-e**2/2)/32-taylor_core-arb("1.03")/radius**2
            -common-1250*delta**2*anchored_core-25*separated*anchored_core)
    outer_pre = min(arb(".05065")-arb("2.6")/radius**2,arb(".00245"),
                    arb(".9799"),one/450)
    outer = (outer_pre-common-taylor_outer-1250*delta**2*anchored_outer
             -840*normal_pdf(radius)/radius-separated*(25*anchored_outer+5/radius**2))
    assert core>one/512 and outer>one/512
    return {"core_taylor":taylor_core.str(18),"core_margin":core.str(18),"outer_margin":outer.str(18)}


def main():
    ctx.prec = 130
    radius,e = arb(9),arb("1e-18")
    constants(radius,e)
    step = 12*(4*arb(10)**16*e+100*e**3+3200*(arb("1e-20")+e**2*arb("1e-10")))
    assert step<arb(".481")
    assert 7*arb(10)**5/(1-step)<arb("1.35e6")
    assert 12*3*arb(10)**16/(1-step)<arb("7e17")
    assert 2*arb("1.35e6")/arb(".999")<arb("2.8e6")
    assert 2*arb("7e17")*20000/(arb(".999")*radius**2)<arb("4e22")
    faster = comparison_budget(radius,e,arb("2e-17"),arb("1e-14"),arb("2.8e6"),arb("4e22"))
    slower = comparison_budget(radius,arb("1e-19"),arb("4e-17"),arb("1e-13"),arb("2e6"),arb("2e22"))
    large_radius = arb(500)
    assert arb("2e-24")<arb("2e-17")*(radius/large_radius)**4
    fallback = comparison_budget(large_radius,e,arb("2e-24"),arb("1e-14"),arb("2.8e6"),arb("4e22"))
    print(json.dumps({"radius":9,"noise_length_1e-18":faster,"noise_length_1e-19":slower,
                      "radius_500_at_noise_length_1e-18":fallback},sort_keys=True))


if __name__ == "__main__":
    main()
