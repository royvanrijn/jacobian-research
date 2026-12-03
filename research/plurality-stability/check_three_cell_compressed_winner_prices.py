#!/usr/bin/env python3
"""Directed Gaussian score truncation and balance-price bounds."""

from math import factorial

from flint import arb, ctx


def verify(rate, degree, p, R, quantile_bound, bound, polynomial=False):
    rate, p, R, upper = map(arb, (rate,p,R,bound))
    q2 = rate**2 if polynomial else rate
    scale = (arb(2)/3).sqrt() if polynomial else arb("0.01")
    tail = (-R*R/2).exp()
    # Directed control of each quantile increment from its endpoint.
    shift = arb(quantile_bound)
    width = arb("0.430728")
    phi = (2*arb.pi()).rsqrt()
    assert ((width/arb(2).sqrt()).erf()+1)/2 > arb(2)/3
    assert (1-(width/arb(2).sqrt()).erf())/2 < arb(1)/3
    assert shift*phi*(-(width+shift)**2/2).exp() > tail
    trace = (2*p/(1-p*p)).asinh()/(2*p*(1-q2/p))
    eta = (scale*(q2/p)**(arb(degree+1)/2)
           * (p*R**2/(2*(1+p))).exp()*trace.sqrt())
    L = rate/(2*arb.pi()*(1-rate*rate)).sqrt()
    assert 3*arb(2).sqrt()*eta + 4*L*shift < upper
    print("verified polynomial" if polynomial else "verified compressed", rate, "degree", degree, "tilt", p, "core", R,
          "uniform joint margin error <=", upper, flush=True)


def verify_feature_band(lower, upper, depth, hermite, tangent, normal):
    lower, upper, depth = map(arb,(lower, upper, depth))
    margin = (2*lower*depth/(2*(1-lower**2)).sqrt()).erf()/4
    var = 1-upper**2
    param = upper*depth**2/var
    assert param < normal+2
    E = param**(normal+1)/(factorial(normal+1)*var.sqrt()*(1-param/(normal+2)))
    U = (upper*depth**2/(1+upper)).exp()/var.sqrt()
    I = (U*upper**(tangent+1)+E)/(1-upper)
    charge = (24*(2*arb.pi()).rsqrt()*depth*I+2*upper**(hermite+1))/margin
    assert charge < arb("0.0001")
    count = (hermite+1)*(hermite+2)//2+3*(tangent+1)*(normal+1)
    print("verified residual on band", lower, upper, "feature count", count, "charge <=", charge.upper())


def main():
    ctx.prec = 256
    verify_feature_band("0.775","0.80","0.12",100,80,4)
    verify_feature_band("0.775","0.85","0.12",120,108,4)
    verify("0.8",100,"0.99864","4.527","0.000101","0.00064")
    verify("0.85",120,"0.99892","4.315","0.000253","0.00195")
    verify("0.9",133,"0.99907","3.869","0.00155","0.0154")
    verify("0.91",133,"0.99908","3.741","0.00253","0.0266")
    verify("0.95",240,"0.99954","3.715","0.00279","0.0405")


    verify("0.8",70,"0.99787","4.599","0.000071","0.00046",polynomial=True)
    verify("0.85",90,"0.99844","4.450","0.000139","0.00109",polynomial=True)
    verify("0.9",110,"0.99880","3.966","0.00106","0.01055",polynomial=True)
    verify("0.91",115,"0.99887","3.838","0.00175","0.01850",polynomial=True)
    verify("0.95",215,"0.99945","3.863","0.00159","0.02330",polynomial=True)


if __name__ == "__main__":
    main()
