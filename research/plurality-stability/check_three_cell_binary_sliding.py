"""Directed scalar margins for the binary sliding and collar estimate."""

import json

from flint import arb, ctx


def verify():
    ctx.prec = 128
    pi = arb.pi()
    gaussian_first_radius = (pi/2).sqrt()
    assert gaussian_first_radius*arb("0.25").exp()/arb("0.98")**(arb(3)/2) < 2
    assert 4*40*2+3*pi*arb(3).sqrt()*arb("-0.5").exp() < 340

    assert 8*220*256*arb("-1.875").exp()*arb("0.001").exp() < 80000
    assert 80000*680+120*arb("2.56e-3") < 7*10**7
    assert 34*pi < 120

    assert (-(arb("1.99")**2)/2).exp() < arb("0.14")
    assert 1/(2*pi*arb("0.81")) < arb("0.20")
    assert 320*pi*arb(8).exp() < 4*10**6
    assert 16*36*128 < 10**5
    assert 16*100*4*10**6*128 < 10**12

    phi0 = 1/(2*pi).sqrt()
    lip = arb("0.01")
    k_star = phi0**2*(-arb(1)/8-lip**2/8).exp()
    assert k_star > arb(1)/8
    assert (1-lip**2)/(1+lip**2).sqrt() > arb("0.999")
    assert arb(19)*(arb(1000)/999)**2 < 20
    assert 1600*phi0*40 < 26000
    assert 18*phi0**2 < 3
    assert 26*gaussian_first_radius < 33
    assert 21*gaussian_first_radius < arb("26.5")
    assert 3*gaussian_first_radius < 4

    radius = arb("1e50")
    length = arb(3)
    noise = arb("1e-70")
    grad = arb("9e-10")
    assert 2*noise*3*radius < arb("1e-12")
    area_coefficient = min(10**10*radius**4, 10**24*radius**2)
    product = pi*(2*length**2).exp()*(4*10**7/radius+2*10**23*noise**3*area_coefficient/grad**2)
    angle = (65536*product/grad**2).sqrt().sqrt()
    assert angle < arb("0.002")
    return {"working_noise_length": str(noise), "supporting_noise_radius": str(radius),
            "normal_difference_upper_bound": str(angle)}


if __name__ == "__main__":
    print(json.dumps(verify(), sort_keys=True))
