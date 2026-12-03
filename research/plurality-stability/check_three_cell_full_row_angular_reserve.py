"""Directed full-row bootstrap with the optimized pairwise angular reserve."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_poly

import check_three_cell_balanced_modal_tilts as balanced
import check_three_cell_balanced_triangle_tilts as combined
import check_three_cell_full_row_tilts as base
import check_three_cell_full_row_triangle_support as triangle
import check_three_cell_optimized_angular as angular


RECEIPT = Path(__file__).with_name("three_cell_full_row_angular_reserve_verification.json.xz")


def angular_budget(row, coefficients, center, norm, kappa, amplitude, slope, rho,
          left=arb(1)/4, right=arb(4), panels=4096):
    trial,pol=arb_poly(coefficients),arb_poly(row)
    if not (0<left<right and right<=17 and all(x>=0 for x in row)):
        raise ValueError("The pair reserve requires a positive monotone interior row")
    eps=arb(1)/20
    eta=arb(1)/10
    k0=arb(765273)/500000
    zeta=1+k0*rho/4
    prefactor=2*zeta*zeta.sqrt()/(arb.pi().sqrt()/2)
    width=(right-left)/panels
    second,mean,maximum=arb(0),arb(0),arb(0)
    for i in range(panels):
        lo=left+i*width
        y=lo.union(lo+width)
        phi=4*(trial(y)-center*(kappa*y*y).exp())/(norm.sqrt()*pol(y)*y)
        density=prefactor*y*y*(-zeta*y*y).exp()
        second+=width*density*phi**2
        mean+=width*density*phi
        maximum=max(maximum,abs(phi).upper())
    mass=((zeta*left**2).gamma_upper(arb(3)/2,regularized=1)
          -(zeta*right**2).gamma_upper(arb(3)/2,regularized=1))
    ratio=(2*prefactor*(-(zeta-1)*left**2).exp()/pol(left)).upper()
    gap=(eps-amplitude*maximum).lower()
    if not gap>0:
        return arb(0)
    missing=(ratio*(amplitude*slope/gap)**2).upper()
    v=((second-mean**2/mass).lower()-4*maximum**2*missing).lower()
    if not v>0 or not mass>missing:
        return arb(0)
    error=(slope*ratio.sqrt()).upper()
    sd=(v.sqrt()-error).lower()
    if not sd>0:
        return arb(0)
    return (arb.pi()*rho*(1-rho*rho)/zeta**3*eta*(mass-missing)*sd**2/(1+slope**2)).lower()


def angular_terminal(row, coefficients, center, norm, kappa, amplitude, slope, rho, excess):
    if amplitude > Fraction(1, 10):
        return None
    budget = angular_budget(row, coefficients, center, norm, kappa,
                            base.enclose(amplitude), slope, rho, right=arb(3))
    total = arb(2)+excess-budget
    if not total < base.enclose(base.cc10.NORM_CAP):
        return None
    return dict(status="negative", total_upper=base.central.upper_float(total),
                angular_budget_lower=str(budget.lower()))


ANGULAR_STAGE = base.rescale(balanced.AMPLITUDE_STAGE, "<optimized angular modal stage>", {
    '    return dict(status="improved",': (
        '    terminal=angular_terminal(row,coefficients,center,norm,kappa,max_amplitude,h,rho,excess)\n'
        '    if terminal is not None:\n'
        '        return terminal\n'
        '    return dict(status="improved",'
    ),
})
ANGULAR_STAGE.__globals__["angular_terminal"] = angular_terminal

CERTIFY_ANGULAR = base.rescale(base.certify_slab, "<optimized angular modal comparison>", {
    'total_upper=stage["total_upper"])': (
        'total_upper=stage["total_upper"],angular_budget_lower=stage.get("angular_budget_lower"))'
    ),
})


def certify_slab(left, right, declared_stages=None):
    base.ctx.prec = base.cc10.PRECISION
    if not arb(765273)/500000 > arb(angular.cube_constants(Fraction(1, 20))["K_upper"]):
        raise ValueError("The chosen angular weight needs a larger two-mode tradeoff bound")

    def current_certificate(left, right):
        CERTIFY_ANGULAR.__globals__["initialise"] = base.initialise
        return CERTIFY_ANGULAR(left, right)

    with patch.object(base, "full_stage", ANGULAR_STAGE), \
         patch.object(base.central, "angular_terminal", angular_terminal, create=True), \
         patch.object(base.central, "projected_component_cap",
                      balanced.projected_component_cap, create=True), \
         patch.object(base.central, "direction_amplitude_cap", combined.direction_amplitude_cap,
                      create=True), \
         patch.object(base.cc10, "MAX_STAGES", balanced.MAX_STAGES), \
         patch.object(base, "certify_slab", current_certificate):
        return triangle.certify_slab(left, right, declared_stages)


def pins():
    paths = (Path(__file__), Path(combined.__file__), Path(angular.__file__))
    return balanced.pins() | triangle.pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in paths
    }


def replay_one(record):
    left, right = map(Fraction, record["rho"])
    check = certify_slab(left, right, record["stages"])
    if check != record:
        raise ValueError("The optimized angular slab differs from the retained receipt")
    return check


verify = base.rescale(base.verify, "<optimized angular modal verify>", {})
verify.__globals__.update(pins=pins, replay_one=replay_one)
main = base.rescale(base.main, "<optimized angular modal command>", {})
main.__globals__.update(RECEIPT=RECEIPT, certify_slab=certify_slab, verify=verify, pins=pins)


if __name__ == "__main__":
    main()
