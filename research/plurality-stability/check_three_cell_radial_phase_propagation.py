'''Directed panel-flow bounds for radial phase propagation.'''

import json
from pathlib import Path

from flint import arb, ctx


def main():
    ctx.prec = 120
    data = json.loads(Path(__file__).with_name("three_cell_radial_phase_flow.json").read_text())
    r_low, r_high = arb(".90"), arb(".91")
    d_max, d_min = 1 - r_low**2, 1 - r_high**2
    sigma_low = d_min / (1 + 3 * r_high / 16)
    sigma_high = d_max / (1 + 3 * r_low / 16)
    pi = arb.pi()
    k = arb(".05")
    assert pi * r_low * d_min / (6 * (1 + 3 * r_high / 16)**3) > k
    assert (arb(5)/6 - pi/3*arb(6).sqrt()*(-arb(3)).exp())/pi > arb(".22")

    step = arb(".26")
    endpoints = [arb(".44") + j * step for j in range(24)]
    n = len(endpoints) - 1
    source_panels = 5
    fraction = arb(".25")
    assert r_low * endpoints[3]**2 / d_max > 6

    def anchor_density_floor(x):
        return ((2/pi).sqrt() * x*x * (-x*x/(2*sigma_low)).exp()
                / (sigma_high * sigma_high.sqrt()))

    def edge_weight(i, j):
        corners = [(x-y)**2/(2*d_min) + x*y/(1+r_low)
                   for x in endpoints[i:i+2] for y in endpoints[j:j+2]]
        exponent = arb(max(value.upper() for value in corners))
        product = endpoints[i] * endpoints[j]
        return 2 * step**2 * r_low * (product / d_max)**2 * (-exponent).exp()

    low_cut = endpoints[3]
    low_step = low_cut / 100
    rate = 1/(2*sigma_low) - 1
    low_integral = (pi/2).sqrt() * sigma_high * sigma_high.sqrt() * low_step
    low_integral *= sum((rate*(j*low_step)**2).exp() for j in range(1,101))
    low_linear = low_integral.sqrt()/(k.sqrt()*3*arb(3).sqrt()/(2*pi))

    linear_demands = [arb(0)] * n
    quadratic_demands = [arb(0)] * n
    for j in range(3, n):
        lo, hi = endpoints[j:j+2]
        radial_density = lo * (-lo*lo/2).exp()
        radial_mass = (-lo*lo/2).exp() - (-hi*hi/2).exp()
        a_max = r_high*hi*hi/d_min
        a_min = r_low*lo*lo/d_max
        small_angle = (1 - fraction**2/6 - (-a_min/2).exp())/pi
        linear_demands[j] = (6*step*radial_density*radial_mass*a_max/(pi*small_angle)).sqrt()
        quadratic_demands[j] = 2*step*radial_density*a_max*a_max.sqrt()/(arb(".22")*fraction)

    denominator = data["denominator"]
    assert isinstance(denominator, int) and denominator > 0
    flow_energy = arb(0)
    supply = linear_demands.copy()
    for j in range(n-1, 0, -1):
        weights = data["weights"][str(j)]
        assert len(weights) == j and all(isinstance(value, int) and value >= 0 for value in weights)
        assert sum(weights) <= denominator
        if j >= source_panels:
            assert sum(weights) == denominator
        for i, weight in enumerate(weights):
            if weight:
                edge_flow = supply[j] * weight/denominator
                supply[i] += edge_flow
                flow_energy += edge_flow**2/edge_weight(i,j)
        supply[j] *= (denominator - sum(weights))/arb(denominator)

    anchor_energy = arb(0)
    for j in range(source_panels):
        endpoints_density = [anchor_density_floor(x) for x in endpoints[j:j+2]]
        floor = arb(min(value.lower() for value in endpoints_density))
        assert floor > 0
        anchor_energy += supply[j]**2/(3*k*step*floor)
    linear = low_linear + anchor_energy.sqrt() + flow_energy.sqrt()

    floor_first = arb(min(anchor_density_floor(x).lower() for x in endpoints[:2]))
    first_q = 1 / (3*k*step*floor_first).sqrt()
    accumulated = arb(0)
    quadratic = arb(0)
    for j in range(n):
        if j:
            accumulated += 1/edge_weight(j-1,j)
        q_upper = first_q + accumulated.sqrt()
        quadratic += quadratic_demands[j]*q_upper**2

    tail = (-endpoints[-1]**2/2).exp()
    assert linear < 35
    assert quadratic < 170000
    assert tail < arb("1.2e-9")
    b = arb("1.08e-5")
    assert 35*b + 170000*b*b + arb("1.2e-9") < arb(".0004")
    print("linear", linear, "quadratic", quadratic, "tail", tail)
    print("at b =", b, "total", linear*b + quadratic*b*b + tail)


if __name__ == "__main__":
    main()
