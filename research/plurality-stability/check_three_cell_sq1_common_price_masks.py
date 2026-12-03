'''Verify two balanced polar-panel mask exclusions on a connected rate band.'''

from collections import defaultdict
from fractions import Fraction

from flint import arb, arb_poly, ctx

from check_three_cell_joint_winner_cycles import directed_panel_head


DEGREE = 140
LOWER_RATE = Fraction(44_999, 50_000)
UPPER_RATE = Fraction(19, 20)
MASKS = (
    (2, 3, 5, 6, 7, 8, 9, 11),
    (0, 2, 3, 5, 6, 8, 9, 10, 11),
)
MARGIN_FLOORS = (Fraction(2, 125), Fraction(3, 1000))
DISTANCE_RADII = (Fraction(1, 125), Fraction(3, 2000))
REPORTED_GAPS = (Fraction(160_305, 10**7), Fraction(324_175, 10**8))
ROUND_DENOMINATOR = 10**12
MAX_DEPTH = 15


def enclosure(value):
    value = Fraction(value)
    return arb(value.numerator)/value.denominator


def panel_grams():
    terms, head = directed_panel_head(DEGREE)
    p = arb(1)/12
    tails = []
    for row in head:
        residual = p-sum(x*x for x in row)
        if not residual.is_finite() or residual.upper() < 0:
            raise ValueError("Invalid projected panel residual.")
        tails.append(max(arb(0), residual.upper()).sqrt().upper())
    gram = [[None for _ in range(12)] for _ in range(12)]
    for i, first in enumerate(head):
        for j in range(i+1):
            values = [arb(0) for _ in range(DEGREE+1)]
            for (a,b),x,y in zip(terms,first,head[j],strict=True):
                values[a+b] += x*y
            gram[i][j] = gram[j][i] = tuple(values)
    return gram,tails


def linear_form(weights, gram, tails):
    form = [arb(0) for _ in range(DEGREE+1)]
    tail = arb(0)
    for (i,j),weight in weights.items():
        if not weight:
            continue
        form = [total+weight*a for total,a in zip(form,gram[i][j],strict=True)]
        tail += abs(weight)*tails[i]*tails[j]
    return arb_poly(form),tail.upper()


def rounded(value, upward):
    bound = value.upper() if upward else value.lower()
    integer = bound*ROUND_DENOMINATOR
    integer = integer.upper().ceil() if upward else integer.lower().floor()
    return Fraction(int(integer.unique_fmpz()), ROUND_DENOMINATOR)


def linear_maximum(coefficients, labels):
    # For equal cyclic transfer totals, fill highest coefficients first
    # in each group. The resulting common-total function is piecewise affine.
    groups = [sorted((value for value,label in zip(coefficients,labels,strict=True)
                      if label == color), reverse=True) for color in range(3)]
    gain = best = Fraction(0)
    for entries in zip(*groups):
        gain += sum(entries)
        best = max(best, gain)
    return best


def base_form():
    base = tuple(i%3 for i in range(12))
    simplex = tuple(i%6//2 for i in range(12))
    return {(i,j):(simplex[i]==simplex[j])-(base[i]==base[j])
            for i in range(12) for j in range(12)}


def candidate_forms(panels, retain_labels):
    vals = []
    for i in panels:
        original = i%3
        target = (i+1)%3
        weights = defaultdict(int)
        for j in range(12):
            weights[i,j] += 2*((j%3==target)-(j%3==original))
        for j in panels:
            weights[i,j] += 2 if j%3==original or not retain_labels else 1
        vals.append(weights)
    return vals


def evaluate(witness, rate, omitted_rate):
    polynomial,tail = witness
    retained = polynomial(rate)
    omitted = omitted_rate*tail
    bound = (retained-omitted).lower().union((retained+omitted).upper())
    if not bound.is_finite():
        raise ValueError("Nonfinite integrated Mehler form.")
    return bound


def evaluate_band(left,right,base,mask_data):
    lo,hi = map(enclosure,(left,right))
    rate = lo.union(hi)
    omitted = hi**(DEGREE+1)
    gap = evaluate(base,rate,omitted)
    outputs = []
    for labels,aware,scalar in mask_data:
        upper = linear_maximum(
            [rounded(evaluate(c,rate,omitted),True) for c in aware], labels)
        lower = linear_maximum(
            [rounded(evaluate(c,rate,omitted),False) for c in scalar], labels)
        outputs.append((gap-enclosure(upper),gap-enclosure(lower)))
    return outputs


def validate(left,right,base,mask_data,depth=0):
    bounds = evaluate_band(left,right,base,mask_data)
    if all(value>enclosure(floor) and control<0
           for (value,control),floor in zip(bounds,MARGIN_FLOORS,strict=True)):
        return [(left,right,bounds)]
    if depth==MAX_DEPTH:
        raise ValueError(f"Unresolved slab: {left} {right}, bounds {bounds}")
    mid = (left+right)/2
    return (validate(left,mid,base,mask_data,depth+1)
            +validate(mid,right,base,mask_data,depth+1))


def check_stationary_strips():
    """Scalar bounds for the winner price and pair-depth estimates in SQ2."""
    normalizer = (2*arb.pi()).sqrt()
    sqrt_two = arb(2).sqrt()
    tangent_mass = ((1/sqrt_two).erf()-(1/(2*sqrt_two)).erf())/2
    depth = enclosure("24/1000")
    normal_floor = (-depth*depth/2).exp()/normalizer
    mehler_gap = 1-enclosure(UPPER_RATE)**2
    if not (tangent_mass > enclosure("3/25") and normal_floor > enclosure("39/100")
            and 24*enclosure("3/25")*enclosure("39/100") > 1
            and 2*((1+depth*depth)/2).exp()/mehler_gap < 34):
        raise ValueError("The fixed winner-price patches do not verify.")
    z = 2*enclosure("9/10")*enclosure("1/10")/(1-enclosure("9/10")**2).sqrt()
    score_floor = (z/sqrt_two).erf()/(4*enclosure("1/10"))
    if not (score_floor > enclosure("7/10") and 94+2*arb(2).exp()/mehler_gap < 246
            and 246*enclosure("15/1000000") < enclosure("7/100")
            and 246 < 352*enclosure("7/10")):
        raise ValueError("The fixed compact-core depth bound does not verify.")


def main():
    ctx.prec = 384
    check_stationary_strips()
    gram,tails = panel_grams()
    base = linear_form(base_form(),gram,tails)
    cases = []
    for panels,floor,radius in zip(MASKS,MARGIN_FLOORS,DISTANCE_RADII,strict=True):
        if 2*radius > floor:
            raise ValueError("The radius exceeds the proved perturbation budget.")
        cases.append((
            tuple(i%3 for i in panels),
            tuple(linear_form(form,gram,tails) for form in candidate_forms(panels,True)),
            tuple(linear_form(form,gram,tails) for form in candidate_forms(panels,False)),
        ))
    tiles = validate(LOWER_RATE,UPPER_RATE,base,cases)
    assert tiles[0][0]==LOWER_RATE and tiles[-1][1]==UPPER_RATE
    assert all(first[1]==second[0] for first,second in zip(tiles,tiles[1:]))
    print("Band", LOWER_RATE, UPPER_RATE, "degree", DEGREE,
          "complete adaptive cover", len(tiles), "slabs", flush=True)
    for i,(mask,radius) in enumerate(zip(MASKS,DISTANCE_RADII,strict=True)):
        value = min(tile[2][i][0].lower() for tile in tiles)
        control = max(tile[2][i][1].upper() for tile in tiles)
        if not value > enclosure(REPORTED_GAPS[i]):
            raise ValueError(f"The reported gap no longer follows for mask {mask}.")
        print("Ambiguous panels", mask, "dimension", len(mask)-2,
              "directed value gap >", value,
              "scalar-only lower-bound margin <", control,
              "continuous distance radius", radius, flush=True)


if __name__ == "__main__":
    main()
