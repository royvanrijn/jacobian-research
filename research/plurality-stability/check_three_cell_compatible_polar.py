"""Replay the exact polar comparison for specified balanced annular profiles."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, arb_mat, ctx

import check_three_cell_first_tilt_quartic_obstruction as original


INPUT = Path(__file__).with_name("three_cell_compatible_polar_inputs.json")
RATES = tuple(map(Fraction, ("0.72", "0.75", "0.80", "0.85", "0.90", "0.95")))
MODES = (1, 2, 4, 8, 16)
PRECISION = 100


def shell_masses(survival, n, scale):
    shape = 1 + arb(n) / 2
    tails = [arb(1)]
    for endpoint in survival[1:-1]:
        t = -original.enclose(endpoint).log()
        tails.append((t / scale).gamma_upper(shape, regularized=1))
    tails.append(arb(0))
    return [a - b for a, b in zip(tails, tails[1:])]


def validate_profile(survival, p):
    if (survival[0] != 1 or survival[-1] != 0
            or len(survival) != len(p) + 1
            or any(a <= b for a, b in zip(survival, survival[1:]))):
        raise ValueError("The exact survival coordinates must tile the radial axis")
    if any(len(row) != 3 or min(row) < 0 or sum(row) != 1 for row in p):
        raise ValueError("Each row must be a simplex-valued mass vector")
    if any(sum((a-b)*row[i] for a, b, row in zip(survival, survival[1:], p))
           != Fraction(1, 3) for i in range(3)):
        raise ValueError("The profile is not exactly balanced")


def weighted(row, tests):
    return sum((a * b for a, b in zip(row, tests, strict=True)), arb(0))


def polar_head(rho, order, survival, widths, compare_phases=False):
    d = 1 - rho**2
    pi = arb.pi()
    p = tuple(tuple(map(original.enclose, row)) for row in widths)
    # Work with units of pi for angular arguments.
    phase = tuple((row[0]-arb(1)/3)/3 for row in p)
    reference = []
    profiles = []
    realized = [None]
    for m in range(order+1):
        m_pi = pi * m
        if not m:
            reference.append(arb(1)/3)
            profiles.append(tuple(zip(*p, strict=True)))
        else:
            reference.append((arb(m)/3).sin_pi()/m_pi)
            profiles.append(tuple(tuple((m*x).sin_pi()/m_pi for x in col)
                                  for col in zip(*p, strict=True)))
            if compare_phases and m <= MODES[-1]:
                realized.append(tuple(
                    tuple(acb(0, m_pi*f*angle).exp()*a for a, angle in zip(col, phase, strict=True))
                    for f, col in zip((1,1,-2), profiles[-1], strict=True)))
    rate = d
    parity = [arb(1), pi/4]
    delta = arb(0)
    losses = [arb(0)] * (MODES[-1]+1)
    for n in range(order+1):
        mass = shell_masses(survival, n, d)
        # b[n, n mod 2]; moving two modes right multiplies by (n-m)/(n+m+2).
        seed = n % 2
        coeff = parity[seed]
        for m in range(seed, n+1, 2):
            cap = reference[m]
            arc = [weighted(mass, column) for column in profiles[m]]
            entry = sum((x-cap)*(x+cap) for x in arc)
            weight = coeff * rate * (1 if m == 0 else 2)
            delta += weight*entry
            if compare_phases and 0 < m <= MODES[-1]:
                ordinary = [abs(weighted(mass, column))**2 for column in realized[m]]
                losses[m] += weight*sum(a**2-b for a, b in zip(arc, ordinary, strict=True))
            coeff *= arb(n-m)/(n+m+2)
        if seed:
            parity[1] *= arb((n+2)**2)/((n+1)*(n+3))
        rate *= rho
    tail = (1+rho)*rho**(order+1)
    return delta + (-tail).union(tail), {
        k: sum(losses[:k+1])+(-tail).union(tail) for k in MODES
    } if compare_phases else {}


def gram(a):
    rows = [[arb(0) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        rows[i][i] = a[i]**2
    for i,j,k in ((0,1,2),(0,2,1),(1,2,0)):
        rows[i][j] = rows[j][i] = (a[k]**2-a[i]**2-a[j]**2)/2
    return arb_mat(rows)


def sharp_pair_penalty(a, b, basis, A, B):
    mixed = (A.det()*B.det()).sqrt()
    product = A*B
    energy = (product[0,0]+product[1,1]+2*mixed).sqrt()
    X = (B+mixed*A.inv())/energy

    def quadratic_bound(X, cap):
        LX = basis*X*basis.transpose()
        weights = (max(arb(0),(2*LX[i,i]+LX[j,k]).upper())
                   for i,j,k in ((0,1,2),(1,0,2),(2,0,1)))
        return sum(w*c**2 for w,c in zip(weights,cap,strict=True))
    return (weighted(a,b)-(quadratic_bound(X,a)+quadratic_bound(X.inv(),b))/2).lower()


def pair_penalty(a, b):
    def one_direction(cap, other):
        r = [y/x for x,y in zip(cap, other, strict=True)]
        square = sum((r[i]*cap[i])**2 for i in range(3))
        for i,j,k in ((0,1,2),(0,2,1),(1,2,0)):
            square += (cap[k]**2-cap[i]**2-cap[j]**2)*r[i]*r[j]
        maximum = max([arb(0)] + [((r[i]-r[j])*(r[i]-r[k])/r[i]).upper()
                                  for i,j,k in ((0,1,2),(1,0,2),(2,0,1))])
        return (square/(2*(sum(r)+maximum))).lower()
    return max(arb(0), one_direction(a,b), one_direction(b,a))


def shared_first_loss(rho, survival, widths):
    """Lower bounds from the linear and quadratic shifted Taylor terms."""
    pi = arb.pi()
    p = tuple(tuple(map(original.enclose, row)) for row in widths)
    caps = tuple(tuple(x.sin_pi()/pi for x in row) for row in p)
    weights = shell_masses(survival, 1, 1-rho)
    total_caps = [weighted(weights, col) for col in zip(*caps, strict=True)]
    average = [(a+b)/2 for a,b,_ in caps]
    contrast = [(a-b)/2 for a,b,_ in caps]
    base = caps[0][2]
    c = 4*weighted(weights, average)**2
    u = weighted(weights, [b*b-a*a for a,b in zip(average,contrast,strict=True)])
    v = weighted(weights, contrast)**2-c/4
    q = base*v/u
    if not q > 0:
        raise ValueError("The supporting square-root tangent must be positive")
    bound = 4*weighted(weights, [a*a for a in average])+base**2-base*(q+c/q)
    affine_min = min(bound.lower(), (bound+4*(u-base*v/q)).lower())
    threshold = min((value**2/100).lower() for value in total_caps)
    strength = [value+(value**2-threshold).sqrt() for value in total_caps]
    factor = 2*sum(max(a.upper() for a in column)/integral
                   for column,integral in zip(zip(*caps,strict=True),strength,strict=True))
    shared = min(threshold,max(arb(0),(affine_min/factor).lower()))
    root = [(-original.enclose(a).log()).nonnegative_part().sqrt() for a in survival[:-1]]
    residual = arb(0)
    second = arb(0)
    cosines = tuple(tuple((pi*x).cos() for x in row) for row in p)
    second_weights = shell_masses(survival, 2, 1-rho)
    u2,u6 = 1/arb(2).sqrt(),1/arb(6).sqrt()
    basis = arb_mat([[u2,u6],[-u2,u6],[0,-2*u6]])
    gram_head = [basis.transpose()*gram(a)*basis for a in caps]
    for i, wi in enumerate(weights):
        for j in range(i+1,len(weights)):
            penalty = max(pair_penalty(caps[i],caps[j]),
                          sharp_pair_penalty(caps[i],caps[j],basis,gram_head[i],gram_head[j]))
            if j > i+1:
                dd = (root[j]-root[i+1]).nonnegative_part()
                residual += 2*wi*weights[j]*(rho/(1-rho**2)*dd**2).expm1()*penalty
            if min(cosines[i]) > 0 and min(cosines[j]) > 0:
                ratios = []
                for a,b in zip(cosines[i],cosines[j],strict=True):
                    ratios.extend(((1-a*a)*b/a,(1-b*b)*a/b))
                coefficient = max(arb(0),(2-max(v.upper() for v in ratios)/2).lower())
                second += 2*second_weights[i]*second_weights[j]*coefficient*penalty
    common = pi*rho*(1-rho)/(2*(1+rho)**2)
    quadratic = 2*rho**2*(1-rho)/(1+rho)**3
    return (common*shared).lower(), (common*residual).lower(), (quadratic*second).lower()


def parse_witness(record):
    survival = tuple(map(Fraction,record["survival"]))
    shifts = tuple(map(Fraction,record["displacement"]))
    p = tuple((Fraction(1,3)+x,Fraction(1,3)-x,Fraction(1,3)) for x in shifts)
    return survival,p


def evaluate():
    ctx.prec = PRECISION
    input_data = json.loads(INPUT.read_text(encoding="utf-8"))
    third = [Fraction(x, original.DENOMINATOR) for x in original.THIRD_LABEL_NUMERATORS]
    old = tuple(((1-x)/2,(1-x)/2,x) for x in third)
    n = len(old)
    survival = tuple(Fraction(n-j,n) for j in range(n+1))
    validate_profile(survival,old)
    bounds = []
    for r in RATES:
        delta,_ = polar_head(original.enclose(r), 240, survival,old)
        if not delta < 0:
            raise ValueError(f"Inconclusive aligned-arc value on the earlier profile at {r}")
        bounds.append({"rate":str(r),"aligned_excess":str(delta)})
    witnesses = []
    for record in input_data["witnesses"]:
        r = Fraction(record["rate"])
        survival,p = parse_witness(record)
        validate_profile(survival,p)
        rho = original.enclose(r)
        delta,realized = polar_head(rho,record["order"],survival,p,True)
        shared,pairs,second = shared_first_loss(rho,survival,p)
        if not delta > 0:
            raise ValueError(f"Unverified excess in the aligned relaxation at {r}")
        first_upper = (delta-shared-pairs).upper()
        if record["first_excludes"] and not first_upper < 0:
            raise ValueError(f"First angular test did not exclude the profile at {r}")
        two_upper = (first_upper-second).upper()
        if not two_upper < 0:
            raise ValueError(f"Two angular modes did not exclude the profile at {r}")
        witnesses.append({"rate":str(r),"aligned_excess":str(delta),
                          "shared_first_loss_lower":str(shared),"cross_panel_loss_lower":str(pairs),
                          "first_mode_excess_upper":str(first_upper),
                          "quadratic_taylor_loss_lower":str(second),
                          "two_mode_excess_upper":str(two_upper),
                          "consecutive_arc_partial_losses":{str(k):str(v) for k,v in realized.items()}})
    return {"input_sha256":sha256(INPUT.read_bytes()).hexdigest(),
            "old_upper_envelope_profile":bounds,"witnesses":witnesses}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", type=Path, const=INPUT.with_name(
        "three_cell_compatible_polar_verification.json"))
    args = parser.parse_args()
    observed = evaluate()
    if args.verify and observed != json.loads(args.verify.read_text(encoding="utf-8")):
        raise ValueError("Directed polar replay differs from the retained receipt")
    print(json.dumps(observed,indent=2))


if __name__ == "__main__":
    main()
