"""Directed scalar replay for the positive-rate spectator barrier."""
from flint import arb, ctx

ctx.prec = 100
a, b = arb(9)/10, arb(19)/20
sigma_a, sigma_b = (1-a*a).sqrt(), (1-b*b).sqrt()
D = arb(3)/200000
pressure = 26*D
floor = arb(1)/3 - 2*pressure/3
ball = arb(21)/20
b2 = ball*ball


def tail(x):
    return (x/arb(2).sqrt()).erfc()/2


def reference_gap(radius_min, depth_min):
    return 1-2*tail(a*depth_min/sigma_a)-tail(
        a*arb(3).sqrt()*radius_min/(2*sigma_a)
    )


def perturbation(radius_max):
    return pressure+D*(radius_max**2/2).exp()/(sigma_b**2)


def ball_retention():
    # The noncentral chi-square mixture is increasing in the radial cutoff
    # and decreasing in the Poisson mean. Every omitted term is nonnegative.
    lower = []
    for i in range(4500, 4750):
        left, right = arb(i)/5000, arb(i+1)/5000
        cutoff = b2/(2*(1-left*left))
        mean = b2*right**2/(2*(1-right*right))
        poisson = (-mean).exp()
        gamma_term = (-cutoff).exp()
        gamma_prefix = gamma_term
        mass = arb(0)
        for j in range(26):
            mass += poisson*(1-gamma_prefix)
            poisson *= mean/(j+1)
            gamma_term *= cutoff/(j+1)
            gamma_prefix += gamma_term
        assert mass > arb(".5025")
        lower.append(mass.lower())
    assert arb(".5025") > (1+pressure)/2
    print("minimum directed ball retention", min(lower))


def seed_and_advance():
    slab_start, slab_end = 60*D, arb(31)/10
    radius = arb(18)/5
    start, end = arb(27)/10, arb(3)
    assert (a*end-start).contains(0)  # .90 times 3 is exactly 2.7.
    assert slab_end/radius < arb(3).sqrt()/2
    # Close to the origin a direct wedge derivative keeps the bound
    # proportional to the actual mismatch rather than its cap.
    normal_cdf_slope = (-(b*slab_start/sigma_b + 1/arb(3).sqrt())**2/2).exp()
    normal_cdf_slope /= (2*arb.pi()).sqrt()
    central_drop_per_D = 60*a*normal_cdf_slope/sigma_a*(1-2*tail(arb(1)))
    central_charge_per_D = arb(2)*26/3+arb(1).exp().sqrt()/(2*sigma_b**2)
    assert central_drop_per_D > central_charge_per_D
    print("score margin per D in unit disk", central_drop_per_D-central_charge_per_D)

    inside = tail(a/(2*sigma_a))+D*(radius**2/2).exp()/(2*sigma_b**2)
    assert inside < floor
    print("spectator score bound on compact seed shell", inside)

    split = arb(79)/20
    depth_min = start/2-ball
    assert reference_gap(start-ball, depth_min) > perturbation(split)
    tangent_lo = (split**2-end**2-b2)/(2*end)
    assert 0 < tangent_lo < ball
    improved = start/2+tangent_lo/2-(arb(3).sqrt()/2)*(b2-tangent_lo**2).sqrt()
    assert reference_gap(split, improved) > perturbation(end+ball)
    print("pure seed gap before split", reference_gap(start-ball, depth_min)-perturbation(split))
    print("pure seed gap after split", reference_gap(split, improved)-perturbation(end+ball))

    increment = arb(1)/100
    slab_probability = tail((a*slab_end-slab_start)/sigma_a)
    slab_probability += tail(((1-b)*slab_end-b*increment)/sigma_b)
    assert slab_probability < floor
    print("spectator score bound during slab advance", slab_probability)

def triple_rank():
    chart = arb(1)/100
    j0_lower = 3*a/(4*arb.pi().sqrt()*sigma_a)
    reference_hessian = 2*b**2/sigma_b**2
    signed_error = 2*arb(2).sqrt()*D*(chart**2/2).exp()/sigma_b**2
    signed_error *= chart + (-arb(1)/2).exp()/sigma_b
    derivative = (reference_hessian*chart+signed_error)/j0_lower
    displacement = arb(2).sqrt()*D*(26+1/sigma_b**2)/j0_lower
    assert 120*D < chart
    assert derivative < arb(".22")
    assert displacement < arb(".00089")
    assert derivative*chart+displacement < chart
    print("triple rank derivative error", derivative)
    print("triple contraction displacement", displacement)



if __name__ == "__main__":
    ball_retention()
    seed_and_advance()
    triple_rank()
