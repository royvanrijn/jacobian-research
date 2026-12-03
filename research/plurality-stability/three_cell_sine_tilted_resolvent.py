"""Directed weighted moment resolvent for the first tilted width law."""
from flint import arb, arb_poly
from check_three_cell_profile_sine import a_row


def _tail_moment(degree, decay):
    order = arb(degree + 2) / 2
    return (100 * decay).gamma_upper(order) / decay**order


def _core_integrals(polynomial, denominator, rho_sq, panels):
    """Integrate the six polynomial-exponential numerators over the positive row."""
    y = arb_poly([0, 1])
    linear = (2 / arb.pi().sqrt()) * y
    beta, radial_decay = 1 - 2*rho_sq, 1 - rho_sq
    numerators = (
        (arb_poly([1]), beta), (polynomial, radial_decay), (polynomial**2, arb(1)),
        (linear, radial_decay), (linear*polynomial, arb(1)), (linear**2, arb(1)),
    )
    jets = []
    for p, decay in numerators:
        first = p.derivative() - 2*decay*y*p
        second = first.derivative() - 2*decay*y*first
        jets.append((p, first, second, decay))
    denominator_first = denominator.derivative()
    denominator_second = denominator_first.derivative()
    midpoint_sum = [arb(0) for _ in jets]
    error = [arb(0) for _ in jets]
    step = arb(10) / panels
    for j in range(panels):
        lo, hi = j*step, (j+1)*step
        point = (lo+hi)/2
        whole = lo.union(hi).nonnegative_part()
        divisor = denominator(whole)
        if not divisor > 0:
            raise ValueError("The tilted resolvent has a nonpositive row floor")
        midpoint_divisor = denominator(point)
        d1, d2 = denominator_first(whole), denominator_second(whole)
        inv = 1 / divisor
        drift = -2*d1*inv**2
        d2inv = 2*d1*d1*inv**3 - d2*inv**2
        for i, (p, first, second, decay) in enumerate(jets):
            weight = (-decay*whole**2).exp()
            midpoint_sum[i] += p(point)*(-decay*point**2).exp()/midpoint_divisor
            curvature = (second(whole)*inv + first(whole)*drift + p(whole)*d2inv)*weight
            error[i] += abs(curvature).upper()
    result = []
    for m, e in zip(midpoint_sum, error, strict=True):
        radius = (2*step**3*e/24).upper()
        result.append(2*step*m + (-radius).union(radius))
    return result


def tilted_resolvent(rate, stage, price, *, panels=1536):
    """Return a raw cap and enclosures for the signed mean ellipse."""
    bank = stage["bank"]
    rho_sq = rate**2
    radial_decay = 1-rho_sq
    norm = a_row(bank["norm"])
    center = a_row(bank["center"])
    row = list(map(a_row, bank["row"]))
    polynomial = arb_poly(list(map(a_row, bank["coefficients"])))
    if not (norm>0 and radial_decay>0 and all(c>0 for c in row)):
        raise ValueError("The tilted resolvent requires the current positive row")
    denominator = (price/4)*arb_poly(row) - 2/arb.pi().sqrt()
    exterior = price*arb(11)/25
    tail_first = 20 * (-100*rho_sq).exp()/arb.pi().sqrt()
    if not (denominator[0]>0 and exterior>tail_first and 200*rho_sq>1):
        raise ValueError("The trial price must be greater than the tilted density ratio")
    core_bb, core_pb, core_pp, core_wb, core_pw, core_ww = _core_integrals(
        polynomial, denominator, rho_sq, panels
    )
    bb = core_bb
    pb = core_pb - center*core_bb
    pp = core_pp - 2*center*core_pb + center**2*core_bb
    wb = core_wb
    pw = core_pw - center*core_wb
    ww = core_ww

    # On the flat exterior, keep a separate denominator range. Bound the
    # uncertain sign of the trial with the integral of each absolute monomial.
    divisor = (exterior-tail_first).union(exterior)
    tail_bb = _tail_moment(0, radial_decay)
    tail_pb = sum(abs(c)*_tail_moment(j, arb(1))
                  for j,c in enumerate(polynomial.coeffs()))
    tail_pp = sum(abs(c)*_tail_moment(j, 1+rho_sq)
                  for j,c in enumerate((polynomial**2).coeffs()))
    tail_wb = 2/arb.pi().sqrt()*_tail_moment(1, arb(1))
    tail_pw = 2/arb.pi().sqrt()*sum(abs(c)*_tail_moment(j+1, 1+rho_sq)
                                  for j,c in enumerate(polynomial.coeffs()))
    tail_ww = 4/arb.pi()*_tail_moment(2, 1+rho_sq)
    pb_error = (tail_pb/divisor).upper()
    pp_error = ((tail_pp + 2*abs(center)*tail_pb + center**2*tail_bb)/divisor).upper()
    pw_error = (tail_pw/divisor).upper()
    bb += tail_bb/divisor
    pb += (-pb_error).union(pb_error)-center*tail_bb/divisor
    pp += arb(0).union(pp_error)
    wb += tail_wb/divisor
    pw += (-pw_error).union(pw_error)-center*tail_wb/divisor
    ww += tail_ww/divisor
    pb /= norm.sqrt()
    pp /= norm
    pw /= norm.sqrt()
    c0 = pp - pb**2/bb
    c1 = pw - pb*wb/bb
    c2 = ww - wb**2/bb
    if not (bb>0 and c0>0):
        raise ValueError("The projected tilted resolvent lacks a positive Gram entry")
    radius = c2 - c1**2/c0
    modulus = price*(1+arb(stage["squared_ratio_upper"])) - 1/c0
    if not radius > 0:
        raise ValueError("The signed mean ellipse needs a positive Schur complement")
    return modulus, c1/c0, radius
