"""Directed data for the broad unrestricted-width secant obstruction."""

from fractions import Fraction as Q
import json

from flint import arb, ctx

from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_individual_phase_projection import probe_polynomial
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_phase_rate_transport import simplex
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_sharp_aligned_pair import WITNESSES

RATE = Q(19,20)


def verify_exact_label_floors(r, radius_squared):
    """Check all step widths 1/3+a*(1_D-1/3), |a|<=.16."""
    d = 1-r**2
    n_max,m_max = 180,36
    u = radius_squared/d
    survival = [(-u).exp(),*gamma_survival(u,n_max)]
    weights = [d,d*r*arb.pi()/2]
    for n in range(2,n_max+1):
        weights.append(weights[n-2]*r**2*n/(n-1))
    matrices = [[arb(0)]*3 for _ in range(m_max+1)]
    for n in range(n_max+1):
        right = survival[n]
        left = 1-right
        for m,coefficient in cosine_weights(n):
            if m > m_max:
                break
            value = weights[n]*enclose(coefficient)
            if m:
                value /= (m*arb.pi())**2
            matrices[m] = [a+value*b for a,b in zip(matrices[m],
                          (left*left,2*left*right,right*right),strict=True)]

    values = []
    for j in range(-160,161):
        a = arb(j)/1000
        left,right = (1+2*a)/3,(1-a)/3
        answer = arb(0)
        for m,(ll,lr,rr) in enumerate(matrices):
            x,y = ((m*left).sin_pi(),(m*right).sin_pi()) if m else (left,right)
            answer += ll*x*x+lr*x*y+rr*y*y
        values.append(answer.lower())
    # Balanced arc sets at fixed orientation have stability Lipschitz
    # constant one in their Gaussian symmetric-difference mass.
    minimum = min(values)-arb(4)/9/2000
    q_h = arb(4308)/10000
    assert (1+(q_h/arb(2).sqrt()).erf())/2 > arb(2)/3
    h = r.asin()/512
    lower_halfspace = arb(1)/9+h*sum((-q_h*q_h/(1+(j*h).sin())).exp()
                                    for j in range(512))/(2*arb.pi())
    threshold = simplex(r)-2*lower_halfspace
    assert minimum > threshold
    print("True exact aligned label stability lower",minimum.lower(),flush=True)
    print("Exact floor upper",threshold.upper(),flush=True)


def verify():
    ctx.prec = 600
    r = enclose(RATE)
    entry = next(item for item in json.loads(WITNESSES.read_text())["checks"]
                 if Q(item["lower"]) == RATE == Q(item["upper"]))
    polynomial,_ = probe_polynomial(entry)
    radius_squared = (arb(3)/2).log()
    cap = radius_squared.sqrt()
    n = polynomial.degree()
    inner = moments(arb(1),arb(0),cap,n+1)
    whole = moments(arb(1),arb(0),None,n+1)
    probe = sum(polynomial[k]*(inner[k+1]-whole[k+1]/3)
                for k in range(n+1))
    assert probe > enclose(Q(208,1000))

    size = 180
    d = 1-r**2
    x = radius_squared/d
    survival = [(-x).exp(),*gamma_survival(x,2*size)[1::2]]
    pair = d*sum(r**(2*j)*s*(1-s) for j,s in enumerate(survival))
    pair += r**(2*(size+1))/4
    assert pair < enclose(Q(76,1000))
    assert simplex(r) < enclose(Q(852,1000))

    # Every amplitude of at most .12 is obtained by the exact balanced step.
    alpha = arb(2)**(arb(1)/2)/arb(3).sqrt()*enclose(Q(12,100))/probe
    assert alpha < enclose(Q(48,100))
    error = enclose(Q(1,1000))
    label = arb(1)/3-error-(pair+error)*enclose(Q(48,100))
    total = 1-error-(pair+error)*enclose(Q(96,100))
    assert label > enclose(Q(295,1000))
    assert total > enclose(Q(925,1000))
    exact_alpha = arb(2)**(arb(1)/2)/arb(3).sqrt()*enclose(Q(4,100))/probe
    assert exact_alpha < enclose(Q(16,100))
    verify_exact_label_floors(r,radius_squared)
    print("Centered AP7 disk probe",probe,flush=True)
    print("Radial cross probability upper",pair.upper(),flush=True)
    print("Each secant label lower",label.lower(),flush=True)
    print("Total secant stability lower",total.lower(),flush=True)


if __name__ == "__main__":
    verify()
