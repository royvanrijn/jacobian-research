"""Directed full-row comparison with joint clipping and odd and even phase gains."""

from fractions import Fraction
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
from unittest.mock import patch

from flint import arb
import numpy as np
from scipy.optimize import minimize

import check_three_cell_balanced_triangle_tilts as balanced
import check_three_cell_full_row_angular_reserve as angular
import check_three_cell_full_row_tilts as base
import check_three_cell_full_row_triangle_support as triangle


EVEN_ORDERS = (2, 4, 6, 8)
ODD_FACTORS = {3: Fraction(1), 5: Fraction(1), 7: Fraction(963, 1000), 9: Fraction(187, 200)}
CLIP_PANELS = 512
CLIP_RADIUS = 5
CLIP_DENOMINATOR = 2**20
AMPLITUDE_TARGETS = tuple(map(Fraction, (
    "29/100", "57/200", "7/25", "11/40", "27/100", "53/200",
    "13/50", "51/200", "1/4", "23/100", "21/100",
)))
RECEIPT = Path(__file__).with_name("three_cell_joint_shifted_phase_tilts_verification.json.xz")


def verify_odd_factors():
    """Verify the scalar odd-degree quartic factors, including both endpoints."""
    pi = arb.pi()
    lo = arb(1)/20
    hi = 1-arb(1)/100
    panels = 32000
    for degree, factor in ODD_FACTORS.items():
        harmonics = [(degree-2*j, arb(comb(degree,j))/(degree-2*j)**2)
                     for j in range((degree+1)//2)]
        total = sum(weight for _,weight in harmonics)
        second = sum(weight*m**2 for m,weight in harmonics)
        fourth = sum(weight*m**4 for m,weight in harmonics)
        factor = base.enclose(factor)
        near_zero = pi**2*second/2-2*total-pi**4*lo**2*fourth/24-2*factor*total
        near_one = (2*total*(1+hi)**2-pi**2*second/2).lower()
        tail = 2*total*(1-factor)*hi**2*(1+hi)+min(arb(0),near_one)*(1-hi)
        if not (near_zero > 0 and tail >= 0):
            raise ValueError(f"Unverified odd scalar endpoint for degree {degree}")
        step = (hi-lo)/panels
        for index in range(panels):
            x = (lo+index*step).union(lo+(index+1)*step)
            if index < panels//2:
                phase = sum(2*weight*(pi*m*x/2).sin()**2 for m,weight in harmonics)
                ratio = (phase/x**2-2*total)/(2*total*(1-x**2))
            else:
                phase = sum(weight*(pi*m*(1-x)/2).sin()**2 for m,weight in harmonics)
                ratio = (1-phase/(total*(1-x**2)))/x**2
            if not ratio >= factor:
                raise ValueError(f"Unverified odd scalar panel for degree {degree}")


def project_simplex(points):
    """Floating-point projection used only to propose rational support normals."""
    values = np.sort(points,axis=1)[:,::-1]
    penalties = (np.cumsum(values,axis=1)-1)/np.arange(1,4)
    indices = (values>penalties).sum(axis=1)-1
    return np.maximum(points-penalties[np.arange(len(points)),indices][:,None],0)


def clip_panel_data(row, coefficients, center, norm, kappa, balance_norm):
    """Directed integrals of the row and its projected modal coefficient."""
    width = arb(CLIP_RADIUS)/CLIP_PANELS
    order = max(len(row)+1,len(coefficients))
    rates = (1-kappa.upper(),1-kappa.lower())
    panels = []
    previous = None
    scale = norm.sqrt()
    for j in range(CLIP_PANELS+1):
        x = j*width
        square = x*x
        exponential = (-square).exp()
        moments = [exponential, arb.pi().sqrt()*x.erfc()/2+x*exponential]
        for i in range(2,order):
            moments.append(arb(i)/2*moments[i-2]+x**i*exponential)
        total_modal = sum(coefficient*moment for coefficient,moment in zip(coefficients,moments))
        total_row = sum(coefficient*moment for coefficient,moment in zip(row,moments[1:]))/4
        if previous is not None:
            last_square,last_row,last_modal = previous
            # At fixed endpoints this panel mass decreases in the exponent.
            masses = [((-rate*last_square).exp()-(-rate*square).exp())/rate for rate in rates]
            mass = masses[0].union(masses[1])
            row_mass = last_row-total_row
            overlap = (last_modal-total_modal-center*mass)/scale
            if row_mass > 0 and mass > 0:
                panels.append((row_mass,overlap,mass))
        previous = square,total_row,total_modal
    row_mid, overlap_mid, weights_mid = np.array([
        [float(value.mid()) for value in panel] for panel in panels
    ]).T
    return panels,balance_norm,row_mid/weights_mid,overlap_mid/weights_mid,weights_mid


def shifted_reference(amplitude, direction, row, overlap, prices):
    shift,xi_0,xi_1 = prices
    xi = np.array([xi_0,xi_1,-xi_0-xi_1])
    target = amplitude*((1+shift)*(overlap/row)[:,None]*direction+xi/row[:,None])
    return xi,target+1/3


def propose_shift(amplitude, direction, row, overlap, mass, balance_norm):
    """Propose a shift in the modal and ordinary-balance directions."""
    def objective(prices):
        shift,xi_0,xi_1 = prices
        xi,target = shifted_reference(amplitude,direction,row,overlap,prices)
        normal = target-project_simplex(target)
        cost = shift**2+balance_norm*(xi@xi)-(mass*row)@np.sum(normal**2,axis=1)/amplitude**2
        gradient = np.array([
            2*shift-2*(mass*overlap)@(normal@direction)/amplitude,
            2*balance_norm*(xi_0-xi[2])-2*mass@(normal[:,0]-normal[:,2])/amplitude,
            2*balance_norm*(xi_1-xi[2])-2*mass@(normal[:,1]-normal[:,2])/amplitude,
        ])
        return cost,gradient
    return minimize(objective,[.5,-.05,0.],jac=True,method="L-BFGS-B",
                    bounds=[(-1,16),(-1,1),(-1,1)])


def clip_lower_bound(data, index, angle_bins, target, prices):
    """Lower bound the joint clipping energy for one angle bin."""
    panels,balance_norm,row,overlap,_ = data
    left = arb.pi()*index/(3*angle_bins)
    right = arb.pi()*(index+1)/(3*angle_bins)
    angle = left.union(right)
    midpoint = float(angle.mid())
    cosine = np.cos(midpoint)/np.sqrt(6)
    sine = np.sin(midpoint)/np.sqrt(2)
    direction = np.array([2*cosine,-cosine+sine,-cosine-sine])

    values = np.asarray(prices,dtype=float)/CLIP_DENOMINATOR
    _,reference = shifted_reference(float(target),direction,row,overlap,values)
    normals = np.rint((reference-project_simplex(reference))*CLIP_DENOMINATOR).astype(np.int64)
    shift,xi_0,xi_1 = [arb(price)/CLIP_DENOMINATOR for price in prices]
    xi = (xi_0,xi_1,-xi_0-xi_1)
    amplitude = base.enclose(target)

    constant = arb(0)
    linear = [arb(0) for _ in range(3)]
    for normal,(row_mass,modal_overlap,mass) in zip(normals,panels,strict=True):
        if not np.any(normal):
            continue
        vector = [arb(int(coordinate))/CLIP_DENOMINATOR for coordinate in normal]
        support = max(vector)-sum(vector)/3
        balance_term = sum(x*y for x,y in zip(vector,xi,strict=True))
        constant += 2*amplitude*balance_term*mass-(2*support+sum(x*x for x in vector))*row_mass
        for coordinate in range(3):
            linear[coordinate] += vector[coordinate]*modal_overlap

    a = (2*linear[0]-linear[1]-linear[2])/arb(6).sqrt()
    b = (linear[1]-linear[2])/arb(2).sqrt()
    modal = a*angle.cos()+b*angle.sin()
    if modal > 0 and shift >= -1:
        modal = min((a*left.cos()+b*left.sin()).lower(),(a*right.cos()+b*right.sin()).lower())
    integral = 2*amplitude*(1+shift)*modal+constant
    return integral/amplitude**2-shift**2-sum(x*x for x in xi)*balance_norm


def clipping_cap(data, index, angle_bins, slope, incumbent):
    _,balance_norm,row,overlap,mass = data
    angle = (index+.5)*np.pi/(3*angle_bins)
    cosine = np.cos(angle)/np.sqrt(6)
    sine = np.sin(angle)/np.sqrt(2)
    direction = np.array([2*cosine,-cosine+sine,-cosine-sine])
    for target in AMPLITUDE_TARGETS:
        if target >= incumbent:
            continue
        proposal = propose_shift(float(target),direction,row,overlap,mass,float(balance_norm.mid()))
        if -proposal.fun < float(slope.mid())**2+.005:
            break
        prices = tuple(int(value) for value in np.rint(proposal.x*CLIP_DENOMINATOR))
        if not clip_lower_bound(data,index,angle_bins,target,prices) > slope**2:
            break
        incumbent = target
    return incumbent


def quartic_ratio(raw):
    """Lower bound the first quartic shape factor under any tilted law."""
    return max(arb(0),(1-3*raw).lower(),(arb(2)/3-raw).lower())


def even_gains_bound(bounds, raw_first, rho):
    raw = {1: arb(raw_first).upper()} | {j: value.upper() for j,value in bounds.items()}
    gains = {}
    for degree in EVEN_ORDERS:
        normalization = base.normalization(degree)
        interpolation = (base.normalization(degree-1)*base.normalization(degree+1)).sqrt()/normalization
        upper = (interpolation*(raw[degree-1]*raw[degree+1]).sqrt()).upper()
        q = quartic_ratio(upper)
        s = (1-q/2).upper()
        if not 0 < s <= 1:
            raise ValueError("The even phase test requires a unit-interval argument")
        frequency_two = (rho**(degree-1)*normalization**2*comb(degree,(degree-2)//2)
                         /(2*arb.pi()*factorial(degree)))
        gains[degree] = 4*frequency_two*(arb.pi()*s.sqrt()).sin()**2/s
    return gains


STAGE = base.rescale(balanced.balanced.AMPLITUDE_STAGE, "<joint shifted phase modal stage>", {
    "    direction_index=-1":
        "    direction_index=-1\n    joint_clip_data=clip_panel_data(row,coefficients,center,norm,kappa,ww)",
    "        clip_endpoint=clip(enclose(right))>h*h":
        "        right=clipping_cap(joint_clip_data,direction_index,angle_bins,h,right)\n"
        "        clip_endpoint=clip(enclose(right))>h*h",
    '    return dict(status="improved",': (
        '    terminal=angular_terminal(row,coefficients,center,norm,kappa,max_amplitude,h,rho,excess)\n'
        '    if terminal is not None:\n'
        '        return terminal\n'
        '    return dict(status="improved",'
    ),
})

CERTIFY = base.rescale(base.certify_slab, "<joint shifted phase modal comparison>", {
    "    gains={k:Fraction(0) for k in TILTS}":
        "    gains={k:Fraction(0) for k in TILTS}\n    even={k:Fraction(0) for k in EVEN_ORDERS}",
    "for order,coef in gains.items():":
        "for order,coef in (*gains.items(),*even.items()):",
    'gains={str(k):str(v) for k,v in gains.items()},\n                        total_upper':
        'gains={str(k):str(v) for k,v in gains.items()},even={str(k):str(v) for k,v in even.items()},\n'
        '                        angular_budget_lower=stage.get("angular_budget_lower"),total_upper',
    "gain_scale(rho,order)*(arb(2)/3-bounds[order])":
        "gain_scale(rho,order)*quartic_ratio(bounds[order])*enclose(ODD_FACTORS[order])",
    "        if new_first==first_gain and nxt==gains:":
        "        propose_even=even_gains_bound(bounds,stage['mu_raw_profile_upper'],rho)\n"
        "        next_even={j:max(even[j],cubic.rounded_gain(propose_even[j])) for j in EVEN_ORDERS}\n"
        "        if new_first==first_gain and nxt==gains and next_even==even:",
    "        stages.append(dict(first_gain":
        "        for j in EVEN_ORDERS:\n"
        "            if next_even[j]>even[j] and not enclose(next_even[j])<=propose_even[j]:\n"
        "                raise ValueError('An even gain exceeds its directed lower bound')\n"
        "        stages.append(dict(even={str(k):str(v) for k,v in even.items()},first_gain",
    "        first_gain,gains=new_first,nxt":
        "        first_gain,gains,even=new_first,nxt,next_even",
})
CERTIFY.__globals__.update(even_gains_bound=even_gains_bound,quartic_ratio=quartic_ratio,
                            EVEN_ORDERS=EVEN_ORDERS,ODD_FACTORS=ODD_FACTORS)


def certify_slab(left, right, declared_stages=None):
    base.ctx.prec = base.cc10.PRECISION
    verify_odd_factors()
    if not arb(765273)/500000 > arb(angular.angular.cube_constants(Fraction(1,20))["K_upper"]):
        raise ValueError("The angular radial tilt requires a larger tradeoff bound")

    def current_certificate(lo, hi):
        CERTIFY.__globals__["initialise"] = base.initialise
        return CERTIFY(lo,hi)

    with patch.object(base.central,"clip_panel_data",clip_panel_data,create=True), \
         patch.object(base.central,"clipping_cap",clipping_cap,create=True), \
         patch.object(base.central,"projected_component_cap",
                      balanced.balanced.projected_component_cap,create=True), \
         patch.object(base.central,"direction_amplitude_cap",balanced.direction_amplitude_cap,create=True), \
         patch.object(base.central,"angular_terminal",angular.angular_terminal,create=True), \
         patch.object(base.cc10,"MAX_STAGES",120), \
         patch.object(base,"full_stage",STAGE), \
         patch.object(base,"certify_slab",current_certificate):
        return triangle.certify_slab(left,right,declared_stages)


def pins():
    path = Path(__file__)
    return angular.pins() | {path.name:sha256(path.read_bytes()).hexdigest()}


def replay_one(record):
    left,right = map(Fraction,record["rho"])
    check = certify_slab(left,right,record["stages"])
    if check != record:
        raise ValueError("The shifted phase slab differs from the retained receipt")
    return check


verify = base.rescale(base.verify,"<shifted phase modal verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
main = base.rescale(base.main,"<shifted phase modal command>",{})
main.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)


if __name__=="__main__":
    main()
