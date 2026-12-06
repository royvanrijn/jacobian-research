"""Directed first-phase radial spectator comparison."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from flint import arb,arb_poly,ctx
from check_three_cell_d900_binary_cap import simplex,probe_poly
from check_three_cell_d900_binary_annulus_wider_band import curvature
from check_three_cell_moderate_radial_moment_tube import integrate_poly
from check_three_cell_radial_angular_price_secants import angular_row_mass
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_spectator_concentration import radial_upper,halfspace_upper,RATES

REFERENCE=Q(".920")
ORDER=186
RHO_MAX=Q(".975")
BANDS=((Q(".892"),Q(".920"),Q(".020")),
       (Q(".920"),Q(".950"),Q(".0105")),
       (Q(".950"),Q(".975"),Q(".0043")))
RESERVE=Q(".0003")


def endpoint_gap(rate):
    ctx.prec=120
    radial,_=radial_upper(rate)
    gap=simplex(rate)-2*halfspace_upper(rate)-radial
    # Return a dyadic lower bound to pass between processes.
    v=Q(int((gap.lower()*2**48).floor().unique_fmpz())-1,2**48)
    assert gap>enclose(v)
    print("radial/halfspace gap",str(rate),float(v),flush=True)
    return rate,v


def phase_cost(rate,phase):
    kappa=lambda r:r*r/(1-r*r)
    ratio=arb(1).max(enclose(kappa(rate)/kappa(REFERENCE)).sqrt())
    mass=angular_row_mass(REFERENCE,ORDER,1)
    tail=enclose((1+REFERENCE)*REFERENCE**(ORDER+1))
    w=mass*arb.pi()/2
    return ratio*(w*enclose(phase)+tail/arb.pi())


def verify_bands(gaps):
    ctx.prec=160
    cap=curvature(RHO_MAX)
    for lower,upper,phase in BANDS:
        rates=[r for r in RATES if lower<=r<=upper]
        assert rates[0]==lower and rates[-1]==upper
        reserve=None
        for a,b in zip(rates[:-1],rates[1:],strict=True):
            left= simplex(a)-enclose(gaps[a])+phase_cost(a,phase)
            right=simplex(b)-enclose(gaps[b])+phase_cost(b,phase)
            pieces=16
            cost=enclose(cap*((b-a)/pieces)**2/8)
            lo=min((simplex(a+(b-a)*t)-left*enclose(1-t)-right*enclose(t)).lower()
                 for t in (Q(j,pieces)for j in range(pieces+1)))-cost
            assert lo>enclose(RESERVE), (a,b,phase,lo)
            reserve=lo if reserve is None else min(reserve,lo)
            print("phase slab",a,b,"incoming cutoff",phase,"deficit lower",float(lo.lower()),flush=True)
        print("whole band",lower,upper,"incoming cutoff",phase,"reserve",float(reserve.lower()),flush=True)


def verify_attainment():
    ctx.prec=300
    core_survival=Q(".984")
    tail_mass=Q(1,3)-(1-core_survival)/2
    assert 0<tail_mass<core_survival<1
    impurity=(1-core_survival)/4
    other_impurity=Q(3,16)*(1-core_survival)+(core_survival-tail_mass)/4
    assert impurity==Q(".004")>Q(".0035")
    assert other_impurity>Q(".16")
    core=-enclose(core_survival).log()
    tail=-enclose(tail_mass).log()
    kappa=enclose(REFERENCE**2/(1-REFERENCE**2))
    w_mass=angular_row_mass(REFERENCE,ORDER,1)*arb.pi()**2/2
    sine=kappa.sqrt()*arb.pi().sqrt()*core**(arb(3)/2)/3/w_mass
    assert sine<enclose(Q(".0043"))
    d900=probe_poly()(arb_poly([arb(0),arb(0),arb(1)]))
    beta=integrate_poly(d900,arb(0),core.sqrt(),arb(1))/2+integrate_poly(d900,tail.sqrt(),None,arb(1))
    y=-beta
    assert enclose(Q(".19207"))<y<enclose(Q(".19208"))
    print("Attained balanced core/tail profile impurities",float(impurity),float(other_impurity),"incoming phase upper",
          float(sine.upper()),"D900 y",float(y.mid()),flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=5)
    args=parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        gaps=dict(pool.map(endpoint_gap,RATES))
    verify_bands(gaps)
    verify_attainment()

if __name__=="__main__":
    main()
