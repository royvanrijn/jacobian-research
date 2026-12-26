"""Rigorous bounds for one private side of total degree three, using python-flint 0.9.0."""

from functools import lru_cache
from math import comb, factorial

from flint import arb, arb_poly, arb_series, ctx

from verify_multivariate_weighted_curvature_ten import (
    correction, geometric, head, phase, stirling,
)


def absolute(poly):
    return arb_poly([abs(t) for t in poly])


def euler(poly):
    return poly.derivative().left_shift(1)


@lru_cache(None)
def core(m, private, exceptional, light):
    rows = [(p, 0) for p in private]
    if exceptional:
        rows.append(exceptional)
    if light:
        rows = [(b, a) for a, b in rows]
    coefficients = []
    for k in range(m//2+1):
        v = arb(comb(m, k))
        for a, b in rows:
            scale = arb(factorial(m*a))**(m-k) * factorial(m*b)**k
            v *= factorial((m-k)*a+k*b) / scale.root(m)
        coefficients.append(v/2 if 2*k == m else v)
    return coefficients


def weight_bounds(degree, m, x, y):
    """Center the second difference and majorize the higher differences."""
    plus = y.min(arb(1))
    minus = y.min(arb(3)/4)
    lower = x/(m+plus+3*plus/5)
    upper = y/m*(1+minus/(m-2*minus))
    u = [arb(0), arb(0), (upper-lower)/2]
    for j in range(3, degree+1):
        inc = (plus/m)**(j-2)
        dec = (minus/(m-j*minus))**(j-2)*m/(m-j*minus)
        u.append(factorial(j-2)*y/m*inc.max(dec))
    values = [sum((comb(k, j)*u[j] for j in range(2, k+1)), arb(0)).exp()
              for k in range(degree+1)]
    weights = []
    while values:
        weights.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]
    return (lower+upper)/2, weights


def approximate(n, m, private, exceptional, light, x, y, radius):
    c = core(m, private, exceptional, light)
    degree = len(c)-1
    if light:
        center, uncertainty = [], []
        for k, ck in enumerate(c):
            z = arb(k*(m-k))/(2*m)
            hi = (-z*x/(1+x.min(arb(1)))).exp()
            lo = (-z*y/(1-y.min(arb(3)/4))).exp()
            center.append(ck*radius**k*(hi+lo)/2)
            uncertainty.append(ck*radius**k*(hi-lo)/2)
    else:
        plus = y.min(arb(1))
        q = (-(1-arb(1)/n)*x/2*(1-plus/(2*n))/(1+(1+arb(1)/n)*plus/3)).exp()
        beta, weights = weight_bounds(degree, m, x, y)
        center = [ck*(radius*q)**k*(beta*comb(k, 2)).exp()
                  for k, ck in enumerate(c)]

    poly = arb_poly(center)
    inverse = arb_poly(list(1/arb_series(poly)))
    defect = absolute(poly*inverse-1)
    g = euler(poly)*inverse
    error = defect
    if light:
        error += absolute(inverse)*arb_poly(uncertainty)
    else:
        divided = poly
        for j in range(1, degree+1):
            divided = divided.derivative()*(arb(1)/j)
            if j >= 2:
                error += weights[j]*absolute(divided*inverse).left_shift(j)

    assert defect(1) < 1 and error(1) < 1
    delta = (absolute(g)(1)*defect(1) + defect.derivative()(1))/(1-defect(1))
    delta += error.derivative()(1)/(1-error(1))
    return g, delta


def short_box(n, private, exceptional, x, y):
    base = 114 if n < 16 else 113 if n < 22 else 111
    radius = (base-2*x.min(arb(3)))/100
    bound = arb(4).max(arb(n)/5)
    clip = (n+bound)/arb.pi()
    mass = slope = second = change = angular = arb(0)
    for light in (False, True):
        pair = [approximate(n, m, private, exceptional, light, x, y, radius)
                for m in (n, n+1)]
        (g, eg), (b, eb) = pair
        moments = []
        for poly, err in pair:
            ab = absolute(poly)
            moments.append([sum((ab[k]/k for k in range(1, len(ab))), arb(0))+err,
                            ab(1)+err,
                            sum((ab[k]*clip.min(arb(k)) for k in range(1, len(ab))),
                                arb(0)) + clip*err])
        mass += moments[0][0].max(moments[1][0])
        slope += moments[0][1].max(moments[1][1])
        second += moments[0][2].max(moments[1][2])
        diff = absolute(b-g)
        if not light:
            diff += arb(11)*y/(10*n*n)*euler(absolute(b))
        change += eg+eb
        angular += eg+eb
        for k in range(1, len(diff)):
            change += diff[k]/k
            angular += diff[k]*clip.min(arb(k))/k
    assert mass < n*radius.log() and slope < bound < n
    assert angular + second*(radius.log()+change)/(n-slope) < arb(999)/1000


def short_piece(n, private, exceptional, x, y, depth=0):
    try:
        short_box(n, private, exceptional, x, y)
        return 1
    except AssertionError as error:
        if depth >= 7:
            raise AssertionError((n, private, exceptional, x, y)) from error
        middle = (x+y)/2
        return (short_piece(n, private, exceptional, x, middle, depth+1)
                + short_piece(n, private, exceptional, middle, y, depth+1))


def short_range():
    ctx.prec = 256
    ctx.cap = 64
    count = 0
    for private in ((1, 1, 1), (2, 1), (3,)):
        # Upper bounds on twice the remaining shared curvature, in quarters.
        for exceptional, end in [(None, 20), ((1, 3), 10), ((1, 4), 2), ((2, 5), 6), ((3, 7), 2)]:
            for n in range(14, 80):
                for i in range(end):
                    count += short_piece(n, private, exceptional, arb(i)/4, arb(i+1)/4)
    print("Short range passed", count, "boxes", flush=True)


def first(a, b, x):
    w = arb(1)/a
    penalty = (1-w)*x/2*(1-w/2)/(1+(1+w)*x.sqrt()/3)
    return (b+1)*(3*(stirling(a)-1)-penalty).exp()


def light_bounds(radius):
    # For all m>=80 the largest envelope at index k uses m=max(80,2k).
    q = radius*(1+2*stirling(40)-arb(1)/4+arb(1)/160).exp()/4
    values = list(geometric(q, 41))
    for k in range(1, 41):
        term = factorial(k)**2 * (radius*(3-arb(k-1)/160).exp()/80**2)**k
        for j in range(3):
            values[j] += k**j*term
    return correction(values)


def quantitative_phase(n, radius, norms, adjacent):
    phase(n, radius, norms, adjacent)
    mass, slope, second = norms
    change, first_change = adjacent
    assert slope < arb(3)*n/10
    assert first_change+second*(radius.log()+change)/(n-slope) < arb(999)/1000


def middle_box(a, b, x, y, radius, light):
    eta = a-arb(3)/2
    d = first(a, b, x)
    h = (2+y)/(2*eta)
    # Round the adaptive cutoff only for the choice, then certify it.
    cutoff = min(int((arb(9)/(20*h)).mid().floor().unique_fmpz()),
                 11+int((8*d).mid().floor().unique_fmpz()))
    k = cutoff+1
    assert 2*k < a and 1 <= cutoff and h*cutoff < arb(1)/2
    t, v, w, residual = head(radius*d, h, cutoff)
    change = v/a+3*(v-t)/eta
    euler_change = w/a+3*(w-v)/eta

    product = arb(1)
    for j in range(k):
        product *= (1-j*h)**2
    start = arb(1).exp()*d/(k*product.root(k))
    mid = (2*stirling(arb(a)/2)-x/(4*(1+x.sqrt()))).exp()/2
    tail = geometric(radius*start.max(mid), k)
    t0, t1, t2 = [f+g/arb(6*k).sqrt() for f, g in zip(residual, tail)]
    log_error = correction([t.exp()*v0 for v0 in
                            (t0, t1+v*t0, t2+2*v*t1+(w+v**2)*t0)])
    e0, e1, e2 = [i+j for i, j in zip(log_error, light)]
    quantitative_phase(a, radius, [t+e0, v+e1, w+e2], [change+2*e0, euler_change+2*e1])


def middle_range():
    a, count = 80, 0
    while a < 3500:
        b = a if a < 110 else min(3499, a+a//16)
        ctx.prec = 320+2*b
        radius = arb(109)/100
        light = light_bounds(radius)
        scale = 8 if a < 200 else 4
        for j in range(10*scale):
            try:
                middle_box(a, b, arb(j)/scale, arb(j+1)/scale, radius, light)
            except AssertionError as error:
                raise AssertionError((a, b, j, scale)) from error
            count += 1
        a = b+1
    print("Middle range passed", count, "boxes", flush=True)


def large_range():
    ctx.prec = 192
    n = 3500
    q, d = arb(53)/1000, arb(51)/1000
    hmax = arb(1)/500
    assert 12/(2*n-arb(3)) < hmax
    for j in range(1000):
        x, y = arb(j)/100, arb(j+1)/100
        upper = first(n, n, x)
        assert upper/n < d and (2+y)*upper/(2*n-3) < q
    radius, r = arb(109)/100, arb(111)/100
    y = arb(155)/1000
    phi = (1+2*y/3)/(1-y)**2
    assert q*r*5/3*phi < y
    elasticity = 2*y/(3+2*y)+2*y/(1-y)
    t, v, w = arb(142)/100, arb(172)/100, arb(32)/10
    assert r*phi < v and (r+v)/2 < t
    assert elasticity < 1 and r*phi/(1-elasticity) < w
    assert 1+arb(7)/3*n/(n-arb(3)/2) < arb(34)/10

    u = arb(2)/5+hmax
    average = 1+(1-u)*(1-u).log()/u
    scale = q*5/2
    ratio = arb(65)/100
    assert r*scale*(1+2*average).exp() < ratio
    assert r*(2*stirling(n//2)).exp()/2 < ratio
    assert arb(1)/2/(1-arb(1)/5)**2 < arb(4)/5
    assert r*q < (arb(4)/5)*((arb(1)/5)*(1-arb(1)/5)**2).min(u*(1-u)**2)
    assert v*scale < 1
    first_ratio = ratio*(2*t*scale).exp()
    second_ratio = ratio*(t*scale).exp()
    assert first_ratio < 1 and second_ratio < 1
    error = 5*first_ratio**200/(1-v*scale) + second_ratio**200/(1-ratio)
    assert error < 1 and error/(1-error) < arb(1)/5000
    gap = (r/radius).log()
    assert 1/(arb(1).exp()*gap) < 21
    assert 4/(arb(1).exp()*gap)**2 < 1700
    e0, e1, e2 = [f+arb(g)/5000 for f, g in zip(light_bounds(radius), (1, 21, 1700))]
    adj = arb(34)/10*w*d
    quantitative_phase(1, radius, [t*d+e0/n, v*d+e1/n, w*d+e2/n], [adj+2*e0, adj+2*e1])
    print("Uniform estimates for n >= 3500 passed", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    large_range()
    middle_range()
    short_range()
