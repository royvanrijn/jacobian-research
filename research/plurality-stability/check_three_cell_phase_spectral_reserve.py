"""Directed finite gamma spectral reserves for the first angular harmonic."""
from fractions import Fraction
from math import factorial
from flint import arb, arb_mat, ctx
from check_three_cell_phase_price_obstruction import (
    FIXTURE, THREE_MODES, read_fixture, verify_fixture,
)
from check_three_cell_radial_angular_prices import enclose, positive_pivots

ONE_GROUP = (0, 6, Fraction(1, 2))
TWO_GROUPS = ((0, 4, Fraction(16, 25)), (4, 8, Fraction(3, 5)))

def gamma_survival_head(x, size):
    """Survival at x for Gamma shapes 3/2, 5/2, ... and unit scale."""
    if x is None:
        return [arb(0)]*size
    if x.is_zero():
        return [arb(1)]*size
    step = 2*x.sqrt()*(-x).exp()/arb.pi().sqrt()
    tail = x.sqrt().erfc()+step
    out = [tail]
    for j in range(1,size):
        step *= x/(arb(j)+arb(1)/2)
        tail += step
        out.append(tail)
    return out


def weights(rate, first, count):
    gammas=[(arb(j)+arb(3)/2).gamma() for j in range(first, first+count)]
    coeffs=[enclose(rate**(2*j))*ga**2/(factorial(j)*factorial(j+1))
            for j,ga in enumerate(gammas, first)]
    return gammas,coeffs


def gram(rate, first, count, gap, density):
    """Verify the weighted gamma Gram bound on the centered space."""
    gammas, coeffs = weights(rate, first, count)
    terms = [v/g for v,g in zip(coeffs,gammas,strict=True)]
    degree = 2*count-1
    moments = [arb(0)] * degree

    def poly(t):
        return sum(c*t**j for j,c in enumerate(terms))
    # Integrate the positive numerator on each panel, enclosing only
    # the monotone polynomial denominator by its endpoint values.
    prev=gamma_survival_head(arb(0), first+degree)[first:]
    prev_poly=poly(arb(0))
    for j in range(1,32*density+1):
        t = arb(j)/density
        nxt=gamma_survival_head(t, first+degree)[first:]
        nxt_poly=poly(t)
        for k in range(degree):
            moment=prev[k]-nxt[k]
            moments[k] += (moment/nxt_poly).union(moment/prev_poly)
        prev,prev_poly=nxt,nxt_poly
    for k in range(degree):
        moments[k]+=arb(0).union(prev[k]/prev_poly)
        moments[k]*=(arb(first+k)+arb(3)/2).gamma()
    root = [q.sqrt() for q in coeffs]
    G=arb_mat(count,count,[root[j]*root[k]*moments[j+k]/(gammas[j]*gammas[k])
                         for j in range(count) for k in range(count)])
    total=sum(coeffs)
    centered=G-arb_mat(count,count,[root[j]*root[k]/total
                                    for j in range(count) for k in range(count)])
    cap=arb_mat(count,count,[enclose(1-gap) if j==k else arb(0)
                              for j in range(count) for k in range(count)])
    print("Gamma row anchor",rate,"terms", (first,first+count-1),"gap",gap,
          "positive pivot",positive_pivots(cap-centered).lower(),
          flush=True)


def obstruction_deduction(path, phase_upper, groups, target):
    raw, panel_edges, widths, _ = read_fixture(path)
    r = Fraction(raw["rate"])
    assert r == Fraction(19,20)
    d = enclose(1-r*r)
    factor = 2*enclose(r)*d/arb.pi()**2
    row_terms = [arb(0)]*12
    for first,count,gap in groups:
        _,coefficients = weights(r, first, count)
        for j,c in enumerate(coefficients,first):
            row_terms[j] += enclose(gap)*c
    endpoints = [-enclose(edge).log()/d if edge else None for edge in panel_edges]
    prev = gamma_survival_head(endpoints[0],len(row_terms))
    loss = arb(0)
    for endpoint,panel in zip(endpoints[1:],widths,strict=True):
        next_ = gamma_survival_head(endpoint,len(row_terms))
        means = [arb(0)]*3
        squares = arb(0)
        for probability,p in panel:
            value = [enclose(x).sin_pi() for x in p]
            squares += enclose(probability)*sum(x*x for x in value)
            for i in range(3):
                means[i] += enclose(probability)*value[i]
        within = squares-sum(x*x for x in means)
        mass = sum(c*(p-q) for c,p,q in zip(row_terms,prev,next_,strict=True))
        loss += max(arb(0),within.lower())*max(arb(0),mass.lower())
        prev = next_
    margin = phase_upper-factor*loss
    print(len(groups),"offset fixture residual upper",margin.upper(),flush=True)
    assert margin < enclose(target)


if __name__=="__main__":
    ctx.prec = 256
    for anchor in (Fraction(22,25),Fraction(19,20)):
        for group in (ONE_GROUP,*TWO_GROUPS):
            gram(anchor,*group,256)
    for path, order, one_target, two_target in (
        (FIXTURE, 300, -Fraction(94,10000), -Fraction(189,10000)),
        (THREE_MODES, 410, -Fraction(39,10000), -Fraction(98,10000)),
    ):
        _, ceiling, *_ = verify_fixture(path, order)
        obstruction_deduction(path, ceiling, (ONE_GROUP,), one_target)
        obstruction_deduction(path, ceiling, TWO_GROUPS, two_target)
