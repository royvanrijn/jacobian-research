"""Directed scalar checks for QJ1--QJ5 in the quantitative junction note."""

import json

from flint import arb, ctx


def normal_pdf(x):
    return (-x*x/2).exp()/(2*arb.pi()).sqrt()


def normal_cdf(x):
    return (1+(x/arb(2).sqrt()).erf())/2


def main():
    ctx.prec = 112
    pi = arb.pi()
    one = arb(1)
    radius = arb(500)
    ctip = (1-(-one).exp())*(-arb(25)/32).exp()/32
    assert ctip > one/200
    assert normal_cdf(arb(3)/5)-normal_cdf(one/8) > one/6
    assert normal_pdf(arb(3)/5) > arb(33)/100
    assert 4*normal_pdf(one) < one
    assert arb(33)/100-one/8 > one/5
    assert arb(2)/5-1/pi > arb(8)/100
    small_radius = one/100
    lower_parameter, upper_parameter = arb(9)/10, arb(21)/20
    assert normal_pdf(arb(0))*(2*normal_cdf(lower_parameter)-1)>arb(6)/25
    assert 2*(1-normal_cdf(lower_parameter))-small_radius**2/2>one/3
    assert 2*(1-normal_cdf(upper_parameter))+small_radius**2/2<one/3
    assert 3*lower_parameter*normal_pdf(upper_parameter)>one/2
    assert 1/(60*small_radius)>1/pi

    singular = 3/(4*pi.sqrt())-arb(2).sqrt()*(one/20+one/100)
    assert singular > one/3
    assert 3001*arb(10)**(-37)*arb(10).sqrt() < arb(10)**(-33)
    assert 3*(one/400 + 2*arb(2).sqrt()/10000) < one/100
    tail = (-arb(25)/2).exp()
    assert one/(4000*pi)+tail+one/100000 < one/10000
    assert 2*(one/(4000*pi)+6*tail)<one/100
    assert (1+arb(3).sqrt())**2+(arb(21)/10)**2<12
    assert 3*(arb(6)/5)**2+(arb(21)/10)**2<12
    assert 22424*3200<80000000
    assert 3*arb(10)**(-11) < (-arb(6)).exp()/80000000

    assert 100*pi*(-arb(200)).exp() < 5*arb(10)**(-85)
    assert 26*arb(10)**(-79)+5*arb(10)**(-85)<(-arb(150)).exp()/(160000*pi*2000**2)

    minimum_a = (arb(7)/8).sqrt()
    assert 5*normal_pdf(arb(0))/2 < one
    assert one/(2*(arb(3)/4)*minimum_a) < arb(3)/4
    assert (3*normal_pdf(arb(0))/2)*(arb(5)/9)/2 > arb(4)/25
    assert arb(9)/10*arb(4)/25-one/10*arb(3)/4 > one/16
    assert one/(2*pi*minimum_a) < one/5
    assert 2/normal_pdf(arb(0))<6 and normal_pdf(one/2)>one/3

    ct1_far = (-one/2).exp()*(1-(-one).exp())**2/4
    ct1_mid = (1-(-arb(2)).exp())*(normal_cdf(arb(11)/5)-normal_cdf(arb(6)/5))/2
    assert (-one/2).exp()/4 > one/25
    assert ct1_far > one/25 and ct1_mid > one/25
    assert one/(2*minimum_a**2)+one/(2*minimum_a)<arb(6)/5
    assert normal_pdf(one)>one/5 and 4/(pi*minimum_a)<arb(3)/2
    assert (arb(2)/5)*(arb(7)/8)>one/3
    assert (arb(7)/8)*(1-arb(2).sqrt()/16)**2/2>one/3
    assert normal_pdf(arb(0))*(-arb(3)/2).exp()>one/12
    moment = (12*pi).sqrt()/2+12+3*(12*pi).sqrt()
    assert moment<35 and 240*420/(2*pi)+4<18000
    assert 18000*2*12**2*100/(4*radius**4)<1
    assert radius/(5*50)-arb(3)/2>=one/2
    assert 15/radius**2<one/(4*256)

    print(json.dumps({
        "rank_two_margin": singular.str(16),
        "bounded_defect_cutoff_at_R_1": "1-1.5e-11",
        "binary_interval_constant": "1/25",
        "inner_energy_constant": "1/32",
        "outer_energy_constant": "1/256",
        "annular_radius": 500,
        "quadratic_cutoff_coefficient": (15/radius**2).str(12),
    },sort_keys=True))


if __name__=="__main__":
    main()
