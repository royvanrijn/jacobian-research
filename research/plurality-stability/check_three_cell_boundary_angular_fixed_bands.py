"""Continue the two fixed ordinary width profiles over a full high-rate band."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from flint import arb, ctx
from check_three_cell_equal_pair_aligned import INPUT, REFINED_INPUT, first_mode_loss, shared_first_mode_loss
from check_three_cell_compatible_polar import polar_head, validate_profile
from check_three_cell_radial_angular_prices import enclose


def noise(rate):
    rate = enclose(rate)
    return (1-rate**2).sqrt()/rate


def curvature_bound(left,right,survival,singled):
    lo,hi = noise(right),noise(left)
    # (u*r^n) second derivative has negative sign exactly if (n-1)u^2 < 3.
    maximum_degree = 60
    assert maximum_degree*lo**2 > 3
    adverse = arb(0)
    count = 32
    for k in range(count):
        u=(lo+(hi-lo)*k/count).union(lo+(hi-lo)*(k+1)/count)
        for n in range(1,maximum_degree+1):
            value = n*u*(1+u**2)**(-arb(n)/2-2)*(3-(n-1)*u**2)
            adverse = max(adverse, value.upper())
    l1 = sum(2*abs(p-Q(1,3))*(a-b) for p,a,b in zip(singled,survival,survival[1:]))
    l2 = sum(Q(3,2)*(p-Q(1,3))**2*(a-b) for p,a,b in zip(singled,survival,survival[1:]))
    pi=arb.pi()
    phi0=1/(2*pi).sqrt()
    def monomial_cap(n,exponent):
        return (n/(2*arb(1).exp()*exponent))**(arb(n)/2)
    # Absolute spectator bound including both boundary rays and the full radial axis.
    spectator=(pi*arb(3).sqrt()/lo*(
        phi0*(monomial_cap(5,arb(3)/8)+3*monomial_cap(3,arb(3)/8))
        +2*phi0**2*(monomial_cap(2,arb(1)/2)+monomial_cap(4,arb(1)/2))
    )).upper()
    return (adverse*enclose(l1)+spectator*enclose(l2)).upper()


def rate_excess(args):
    rate,order,survival,widths=args
    ctx.prec=120
    upper=polar_head(enclose(rate),order,survival,widths)[0].upper()
    assert upper.is_exact()
    return rate,tuple(map(int,upper.man_exp()))


def grouped(path):
    ctx.prec=120
    rec=json.loads(path.read_text())
    survival=tuple(map(Q,rec["survival"]))
    singled=tuple(map(Q,rec["single_label_mass"]))
    widths=tuple((x,(1-x)/2,(1-x)/2) for x in singled)
    validate_profile(survival,widths)
    cuts=(Q(".95"),Q(".96"),Q(".97"))
    steps=8
    tiles=[tuple(a+(b-a)*j/steps for j in range(steps+1)) for a,b in zip(cuts,cuts[1:])]
    nodes=sorted(set(x for row in tiles for x in row))
    inputs=[(r,rec["order"],survival,widths) for r in nodes]
    with ProcessPoolExecutor(max_workers=4) as pool:
        excess={rate:arb(upper) for rate,upper in pool.map(rate_excess,inputs)}
    for nodes in tiles:
        left,right=nodes[0],nodes[-1]
        rate=enclose(right)
        scale=(1-rate**2)/(1+2*rate/3)
        _,allocated=shared_first_mode_loss(rate,survival,singled,scale=scale)
        pair=first_mode_loss(rate,survival,singled,boundary_safe=True,allocated_scale=scale)
        # Fix both exponentials at the upper rate and use the smallest prefactor.
        loss=(enclose(left/right*((1-right**2)/(1-left**2))**2)*(allocated+pair)).lower()
        curvature=curvature_bound(left,right,survival,singled)
        smallest=arb(1)
        for a,b in zip(nodes,nodes[1:]):
            ua,ub=noise(a),noise(b)
            chord=(min((ua*(loss-excess[a])).lower(),(ub*(loss-excess[b])).lower())
                 -curvature*(ua-ub)**2/8).lower()
            smallest=min(smallest,chord)
            assert chord > 0,(a,b,loss,curvature,chord)
        ordinary_deficit = (smallest / noise(cuts[0])).lower()
        assert ordinary_deficit > arb("6.1e-7")
        print(path.name, left, right, "angular floor", loss, "curvature", curvature,
              "ordinary deficit", ordinary_deficit, flush=True)


if __name__ == "__main__":
    grouped(REFINED_INPUT)
    grouped(INPUT)
