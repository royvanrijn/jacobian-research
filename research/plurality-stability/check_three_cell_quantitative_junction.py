"""Directed scalar checks for QJ1--QJ16 in the quantitative junction note."""

import json

from flint import arb, ctx


def normal_pdf(x):
    return (-x*x/2).exp()/(2*arb.pi()).sqrt()


def normal_cdf(x):
    return (1+(x/arb(2).sqrt()).erf())/2


def relative_error_budget(radius):
    # Bound inverse-power tail terms by exp(-x) <= 6/x^3 first.
    # Their resulting bounds are increasing in the noise length.
    e = arb(10)**(-20)
    delta = arb(10)**(-43)
    height = arb(10)**(-38)
    slope = height
    anchored_core = arb(4)*10**14
    anchored_outer = 6*arb(10)**42*e**6
    factor = arb(10)**15*delta*radius**4
    taylor_core = factor*(5+6*anchored_core)
    taylor_outer = factor*6*anchored_outer
    common = 15/radius**2+2400*(height**2+slope**2)+arb(9)/10*height**2
    common += 90*(12/radius**2)**3*e**4
    separated = 300000*(2000/radius**2)**3*e**4
    core = common+taylor_core+1250*delta**2*anchored_core+25*separated*anchored_core
    outer = common+taylor_outer+1250*delta**2*anchored_outer
    outer += 840*normal_pdf(radius)/radius+separated*(25*anchored_outer+5/radius**2)
    assert taylor_core<arb(1)/64
    assert core-taylor_core<arb(1)/1024 and outer<arb(1)/1024
    anchored_absorption = 804*(4*arb(10)**16*e+100*e**3+3200*(arb(10)**(-20)+e**2*arb(10)**(-10)))
    assert anchored_absorption<arb(322)/1000
    assert 4*arb(10)**13/(1-anchored_absorption)<10**14
    assert 804*3*arb(10)**16/(1-anchored_absorption)<10**20
    assert (1-e**2/2)/32-core>arb(1)/512
    assert arb(1)/256-outer>arb(1)/512

    a = (arb(7)/8).sqrt()
    assert 3*(normal_pdf(arb(0))/2+1/(2*arb.pi()))<arb(1076)/1000
    assert 2*arb(590)/1000>arb(1076)/1000
    assert 9*(arb(8)/7)**2<12
    assert 19*(arb(4)/3)**2*2<70 and 19*(arb(4)/3)**2*4*9<1250
    exponential = lambda x: arb(x).exp()
    first_bands = 2+16*exponential("0.08")+320*exponential("-1.42")+8704*exponential("-7.34")+1
    assert first_bands<110
    assert arb(2)*(12*arb.pi()+46/radius**2)<80
    assert 161*110*(arb(4)/7)/5<2400
    assert arb(8)*9/5<15
    assert (1-exponential("-0.75"))*exponential("-0.78125")/32>arb(1)/200
    assert 1/(2*a**2*(a**2/2-arb(1)/5))<3
    assert (arb.pi()/(a**2/2-arb(1)/5)).sqrt()/(2*arb.pi()*a**2)<1
    assert 6*7200<50000
    assert 19*arb(25000).sqrt()*exponential("-0.5")<3000
    assert 64*3*arb.pi().sqrt()/(2*arb("0.00098").sqrt())<6000
    assert 3*13*8<2500
    assert 4*arb.pi()**2*exponential(arb(4)/7+2)<600
    assert 4*arb.pi()**2*exponential(arb(4)/7+2)/(1-exponential(-1))<1000
    assert arb.pi().sqrt()*arb(50000)**(arb(3)/2)/4<5000000
    assert normal_pdf(arb(0))-502*arb(10)**(-6)>arb(39)/100
    assert 502/(arb(39)/100)<1300
    assert arb(10)**(-48)*(3+1/(2*arb.pi()))+17*exponential(-128)<4*arb(10)**(-48)
    return core,outer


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

    k = (-arb(13)/8).exp()/(2*pi)
    tan = normal_pdf(one/2)
    assert k>one/32
    assert tan*normal_pdf(arb(5).sqrt())>one/90
    assert 3*k*(1/arb(3).sqrt()-one/4)>one/34
    assert tan**2*arb(3)/4>one/90
    assert tan*normal_pdf(arb(13).sqrt()/2)/8>one/300
    assert (1/arb(3).sqrt()-one/3)*arb(3)/2>arb(9)/25
    assert 6*k*arb(9)/25*(1/arb(3).sqrt()-one/3)>one/62
    assert tan*normal_pdf(arb(9)/4)/4>one/400
    assert tan*normal_pdf(one/4)/8>one/100
    assert 1/(3*k)<11
    assert 60+2*arb(90).sqrt()+2*arb(33).sqrt()<91
    assert 861*(800+91**2)<8000000
    assert 1540*(800+91**2)<14000000
    assert 22424*8000000/(2*pi)<30000000000
    assert 2*arb(10)**(-15)<one/(30000000000*5**6)
    b = 4*arb(10)**(-13)/(2*pi)+(-arb(81)/2).exp()
    assert arb(10)**(-16)+4*b/2000<arb(10)**(-9)/2000**2

    assert normal_pdf(one/1000)/1000>one/10000
    assert 2*normal_pdf(one/1000)-one/100>arb(3)/4

    assert ((arb(4)*10**5)*9*10**6)*arb(2).sqrt()<6*10**12
    assert (arb(6)*10**12*5**2+140*5**4)*6*arb(10)**(-31)<arb(10)**(-16)
    variance_factor = one-arb(1)/100
    assert (arb(1)/40).exp()*(4/variance_factor+(arb(5)/2)/variance_factor**2)<20
    a_fit = arb(10)**(-6)
    assert one/(4000*pi)+tail+one/100000+a_fit/2+5*a_fit**2/7<one/10000
    assert 2*(one/(4000*pi)+6*tail+3*a_fit/2+(arb(8)/7+one/2)*a_fit**2)<one/100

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

    core_error,outer_error = relative_error_budget(radius)
    print(json.dumps({
        "rank_two_margin": singular.str(16),
        "relative_core_error": core_error.str(12),
        "relative_outer_error": outer_error.str(12),
        "conditional_r14_cutoff": "1-5e-41",
        "bounded_defect_cutoff_at_R_1": "1-1.5e-11",
        "bounded_defect_cutoff_at_R_5": "1-1e-15",
        "polynomial_coercivity": "1/(8000000 R^3)",
        "annular_mismatch_at_R_5_L_9": "4e-13",
        "binary_interval_constant": "1/25",
        "inner_energy_constant": "1/32",
        "outer_energy_constant": "1/256",
        "annular_radius": 500,
        "quadratic_cutoff_coefficient": (15/radius**2).str(12),
    },sort_keys=True))


if __name__=="__main__":
    main()
