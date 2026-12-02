"""Directed centroid and projected-moment tests for balanced three-cell boxes.

The centroid gauge is m_i=B v_i, with B=[[a,b],[b,d]] positive
semidefinite and v_i the three unit simplex vectors. The degree-two head
uses x,y,(x^2-1)/sqrt(2),xy,(y^2-1)/sqrt(2), in that order.
"""

from functools import lru_cache
from itertools import product
from math import gcd

from flint import arb, ctx


_SUPPORT_BITS = 40


def _floor_scaled(point):
    mantissa, exponent = point.man_exp()
    shift = int(exponent) + _SUPPORT_BITS
    return int(mantissa) << shift if shift >= 0 else int(mantissa) >> -shift


def _ceil_scaled(point):
    return -_floor_scaled(-point)


def _normal_pdf(x):
    return (-x*x/2).exp() / (2*arb.pi()).sqrt()


@lru_cache(maxsize=1)
def _centroid_cap():
    # For Gaussian Z and an event of probability 1/3,
    # E[Z 1_event] <= E[(Z-c)_+] + c/3.
    c = arb(3)/7
    tail = (1 - (c/arb(2).sqrt()).erf())/2
    return (_normal_pdf(c) + c*(arb(1)/3 - tail)).upper()


def _square(value):
    return (value.abs_lower()**2).union(value.abs_upper()**2).nonnegative_part()


def _centroid_support(x, y, z, sqrt3, phi0, cap):
    """Enclose tr(BV) for a balanced Gaussian partition."""
    pts = (
        (arb(x), arb(y)),
        ((-x + sqrt3*y)/2, (-y + sqrt3*z)/2),
        ((-x - sqrt3*y)/2, (-y - sqrt3*z)/2),
    )
    pairs = ((0, 1), (0, 2), (1, 2))
    squared = {pair: sum(_square(u-v) for u, v in zip(pts[pair[0]], pts[pair[1]]))
               for pair in pairs}
    lengths = {pair: value.sqrt() for pair, value in squared.items()}
    # Unpriced Gaussian support of a triangle: phi(0) times perimeter / 2.
    # Conversion from the three label moments to tr(BV) contributes 2/3.
    bound = phi0*sum(lengths.values())/3
    if x*z == y*y:
        if x:
            m = (arb(x), (-x + sqrt3*y)/2, (-x - sqrt3*y)/2)
            spread = max(t.upper() for t in m) - min(t.lower() for t in m)
            rank_one = 2*cap*arb(x*x+y*y).sqrt()*spread/(3*abs(x))
        else:
            rank_one = 2*cap*sqrt3*abs(z)/3
        bound = min(bound.upper(), rank_one.upper())
    elif all(value > 0 for value in lengths.values()):
        # Balance lets us translate the argument in H(h) = E max_i v_i·(X+h).
        # The directional second derivative of H is at most phi(0) diam(v_i),
        # by Gaussian integration by parts on the bounded slope. At h=0
        # its gradient is the exterior-angle weighted mean g of the vertices.
        # The translation h=-g/(phi(0) diam) reduces H by at least |g|²/(2L).
        weights = []
        for i in range(3):
            j, k = (label for label in range(3) if label != i)
            ij, ik, jk = tuple(sorted((i, j))), tuple(sorted((i, k))), (j, k)
            cosine = (squared[ij]+squared[ik]-squared[jk])/(2*lengths[ij]*lengths[ik])
            angle = cosine.intersection(arb(0, 1)).acos()
            weights.append(arb(1)/2 - angle/(2*arb.pi()))
        grad = [sum(w*point[j] for w, point in zip(weights, pts)) for j in range(2)]
        if all(g.is_finite() for g in grad):
            diam = max(length.upper() for length in lengths.values())
            discounted = bound - sum(_square(g) for g in grad)/(3*phi0*diam)
            bound = min(bound.upper(), discounted.upper())
    return _ceil_scaled(bound.upper())


@lru_cache(maxsize=1)
def _centroid_bank():
    with ctx.workprec(96):
        sqrt3 = arb(3).sqrt()
        phi0 = _normal_pdf(arb(0))
        cap = _centroid_cap()
        directions = ((x, y, z) for x, y, z in product(range(-3,4), repeat=3)
                      if gcd(x, y, z) == 1)
        return tuple((x, 2*y, z, _centroid_support(x, y, z, sqrt3, phi0, cap))
                     for x, y, z in directions)


@lru_cache(maxsize=65536)
def _perimeter_reason(box):
    alo, ahi, blo, bhi, dlo, dhi = box
    for x, y, z, bound in _centroid_bank():
        lower = (x*(alo if x >= 0 else ahi) +
                 y*(blo if y >= 0 else bhi) +
                 z*(dlo if z >= 0 else dhi))
        if lower > bound:
            return "centroid-perimeter"
    return None


def centroid_reason(a, b, d):
    """Test joint PSD, first-moment and perimeter supports on an Arb box."""
    if a < 0 or d < 0:
        return "gauge-psd"
    ahi, dhi = a.nonnegative_part().upper(), d.nonnegative_part().upper()
    bmin, bmax = b.abs_lower(), b.abs_upper()
    if bmin*bmin > ahi*dhi:
        return "gauge-psd"
    # Enclose b^2 by ad as required by PSD. Using w1 <= 3 trace(B)^2/2
    # alone would lose the smaller b cap on some boxes.
    w1_hi = 3*(ahi*ahi + dhi*dhi + 2*min((bmax*bmax).upper(), (ahi*dhi).upper()))/2
    if w1_hi < arb(2473)/10000:
        return "centroid-contact-psd"
    alo, dlo = max(arb(0), a.lower()), max(arb(0), d.lower())
    if 3*(alo*alo + dlo*dlo + 2*bmin*bmin)/2 > 9/(8*arb.pi()):
        return "first-moment-maximum"
    cap2 = _centroid_cap()**2
    if alo*alo + bmin*bmin > cap2:
        return "centroid-label-support"
    # The larger squared centroid of labels 1,2 contains the positive
    # contribution 2 sqrt(3)|b|(a+d).
    if (alo*alo + 4*bmin*bmin + 3*dlo*dlo
            + 2*arb(3).sqrt()*bmin*(alo+dlo))/4 > cap2:
        return "centroid-label-support"
    box = tuple(bound(x) for x in (a, b, d)
                for bound in (lambda x: _floor_scaled(x.lower()),
                              lambda x: _ceil_scaled(x.upper())))
    return _perimeter_reason(box)


def wedge_reason(a, b, d):
    """Reject boxes outside the opt-in simultaneous D3 representative wedge."""
    if a < d or b < 0 or 2*b > arb(3).sqrt()*(a-d):
        return "centroid-d3-wedge"
    return None


def _matrix_impossible(d00, d01, d11):
    if d00 < 0 or d11 < 0:
        return True
    return d00.nonnegative_part().upper()*d11.nonnegative_part().upper() < _square(d01).lower()


@lru_cache(maxsize=1)
def _projected_variance_floors():
    with ctx.workprec(96):
        floors = []
        for p, q in ((arb(1)/3, arb(3)/7), (arb(2)/3, arb(1))):
            central_mass = (q/arb(2).sqrt()).erf()
            floor = p*q*q - (q*q-1)*central_mass - 2*q*_normal_pdf(q)
            floors.append(floor.lower())
        return tuple(floors)


def projected_geometry_reason(head):
    """Enclose the conditional covariance of each label and its complement."""
    p = arb(1)/3
    sqrt2 = arb(2).sqrt()
    floor, complement_floor = _projected_variance_floors()
    for x, y, xx, xy, yy in head:
        # E[XX^T 1_A] - E[X 1_A] E[X^T 1_A] / gamma(A) is PSD.
        mxx, myy, mxy = _square(x), _square(y), x*y
        hxx, hyy = sqrt2*xx, sqrt2*yy
        if _matrix_impossible(p+hxx-3*mxx-floor, xy-3*mxy, p+hyy-3*myy-floor):
            return "projected-label-covariance"
        if _matrix_impossible(2*p-hxx-3*mxx/2-complement_floor, -xy-3*mxy/2,
                              2*p-hyy-3*myy/2-complement_floor):
            return "projected-complement-covariance"
    return None


@lru_cache(maxsize=1)
def _quadratic_bounds():
    sqrt2 = arb(2).sqrt()
    phi0 = 1 / (2 * arb.pi()).sqrt()
    q = arb(3) / 7
    central = (q / sqrt2).erf()
    lower = ((q*q-1)*(arb(1)/3-central) - 2*q*phi0*(-q*q/2).exp()) / sqrt2
    upper = sqrt2 * phi0 * (-arb(1)/2).exp()
    product_cap = 1 / arb.pi()
    return ((lower.lower(), upper.upper()), ((-product_cap).lower(), product_cap.upper()),
            (lower.lower(), upper.upper()))


def quadratic_geometry_reason(head):
    head = [list(row) for row in head]
    caps = _quadratic_bounds()
    for row in head:
        for j, (lo, hi) in enumerate(caps, 2):
            lo = max(lo, row[j].lower())
            hi = min(hi, row[j].upper())
            if lo > hi:
                return "quadratic-coordinate-support"
            row[j] = lo.union(hi)
    # The three indicators sum to one, so each nonconstant coefficient
    # is exactly minus the sum of the other two labels' coefficients.
    for j in range(2, 5):
        for i in range(3):
            opposite = -sum(head[k][j] for k in range(3) if k != i)
            lo = max(head[i][j].lower(), opposite.lower())
            hi = min(head[i][j].upper(), opposite.upper())
            if lo > hi:
                return "quadratic-coordinate-support"
            head[i][j] = lo.union(hi)
    return projected_geometry_reason(head)
