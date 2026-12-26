"""Uniform factorial phase comparison. Use python-flint 0.9.0, without -O."""

from math import comb, factorial

from flint import arb, arb_series, ctx


def stirling(n):
    return (1 + arb(n).log()/2) / n


def loss(p, x, k, n):
    """Lower bound on the shared log loss per index, from X >= x."""
    s = arb(20 - 5*p)/2
    w = arb(k)/n
    return (1-w)/2 * (s + (x-s)*(2-w-arb(3)/n)/(3+(1+w)*x.sqrt()))


def first(p, x, a, b):
    return (b+1) * (p*(stirling(a)-1) - loss(p, x, 1, a)).exp()


def geometric(q, k):
    assert 0 < q < 1
    mass = q**k / (1-q)
    shift = q / (1-q)
    return [mass, mass*(k+shift), mass*((k+shift)**2 + shift*(1+shift))]


def moments(values):
    return [sum((k**j * v for k, v in enumerate(values)), arb(0))
            for j in range(3)]


def correction(values):
    mass, slope, second = values
    h = 1-mass
    assert h > 0
    return [mass/h, slope/h, second/h + (slope/h)**2]


def phase(n, radius, norms, adjacent):
    mass, slope, second = norms
    change, euler = adjacent
    assert mass < n*radius.log() and slope < n
    drift = (radius.log()+change)/(1-slope/n)
    assert euler + second*drift/n < 1


def direct(p, x, a, start, light, radius):
    def one(m):
        mean = arb(factorial(m)).root(m)
        terms = [arb(0)]*start
        for k in range(start, m//2+1):
            i = k if light else m-k
            shared = loss(p, x, k, m)
            private = (factorial(i)/mean**i)**p
            t = comb(m, k) * private * (radius*(-shared).exp())**k
            terms.append(t/2 if 2*k == m else t)
        return moments(terms)

    return [u.max(v) for u, v in zip(one(a), one(a+1))]


def light_tail(p, a, radius):
    s = arb(20 - 5*p)/2
    if not p:
        return [arb(0)]*3
    if a < 60:
        return direct(p, s, a, 1, True, radius)
    e = arb(1).exp()
    mid = radius*e*(stirling(arb(a)/2).exp()/2)**(p-1)*(-s/4).exp()
    tail = geometric(mid, 7)
    for k in range(1, 7):
        term = (radius*(1-s*(1-arb(k)/a)/2).exp())**k
        term *= (factorial(k)*(e/a)**k)**(p-1)
        for j in range(3):
            tail[j] += k**j*term
    return tail


def active_tail(p, x, a, b, cutoff, radius):
    if a < 60:
        assert a == b
        return direct(p, x, a, cutoff+1, False, radius)

    def root(k):
        return (b+1)*(p*(stirling(a)-1) - loss(p, x, k, a)
                      + arb(abs(p-1)*(k-1))/(2*(a-k))).exp()

    start = max(10, cutoff+1)
    assert 2*start <= a
    s = arb(20 - 5*p)/2
    mid = 2*arb(1).exp() if not p else (
        arb(2)**(2-p)*(max(1, p-1)*stirling(arb(a)/2)).exp())
    ratio = (arb(1).exp()*root(start)/start).max(mid*(-s/4).exp())
    tail = geometric(radius*ratio, start)
    for k in range(cutoff+1, start):
        term = (radius*root(k))**k / factorial(k)
        for j in range(3):
            tail[j] += k**j*term
    return tail


def head(x, h, cutoff):
    """Evaluate log M at the radius already included in x."""
    ctx.cap = cutoff+1
    model = [arb(1)]
    for j in range(cutoff):
        model.append(model[-1]*x/((j+1)*(1-j*h)**2))
    series = arb_series(model)
    logs = series.log()
    assert series.prec == logs.prec == cutoff+1
    assert logs[0] == 0 and logs[1].contains(x)
    if cutoff >= 2:
        assert logs[2].overlaps(x*x*((1-h)**(-2)-1)/2)
    mass, slope, second = moments([logs[k] for k in range(cutoff+1)])
    complete = [mass.exp()*v for v in (1, slope, second+slope**2)]
    tail = [u-v for u, v in zip(complete, moments(model))]
    return mass, slope, second, tail


def box(p, lo, hi, a, b):
    radius = arb(213)/200
    x, y = arb(lo)/4, arb(hi)/4
    eta = a-arb(3)/2
    h = (abs(p-1)+y)/(2*eta)
    first_bound = first(p, x, a, b)
    # This is just an integer choice. All cutoff hypotheses are tested.
    cutoff = min((a-1)//2, 1+(4*a-6)//(4*abs(p-1)+hi),
                 5+int((7*first_bound).mid().floor().unique_fmpz()))
    assert 1 <= cutoff and 2*cutoff < a and (cutoff-1)*(4*abs(p-1)+hi) <= 4*a-6
    loss_bound = (arb(11)*y/10 + p*(1+arb(a).log()/2)
                  + arb(max(0, p-1))*a/(2*(a-1)))
    rate = arb(1).max(loss_bound/a-1)/a
    mass, slope, second, remainder = head(radius*first_bound, h, cutoff)
    change = rate*slope + 3*(slope-mass)/eta
    euler = rate*second + 3*(second-slope)/eta

    tail = active_tail(p, x, a, b, cutoff, radius)
    t, u, v = [k+j for k, j in zip(tail, remainder)]
    residual = correction([mass.exp()*q for q in
                           (t, u+slope*t, v+2*slope*u+(second+slope**2)*t)])
    other = correction(light_tail(p, a, radius))
    r0, r1, r2 = [i+j for i, j in zip(residual, other)]
    # For p=0 each test is a half budget. The two X boxes may differ.
    count = 1 if p else 2
    norms = [count*t for t in (mass+r0, slope+r1, second+r2)]
    adjacent = [count*t for t in (change+2*r0, euler+2*r1)]
    return norms, adjacent


def finite(p):
    a, count = 14, 0
    while a < 5000:
        b = a if a < 60 else min(4999, a+a//10)
        ctx.prec = 256 + b//2
        lo = 40 - 10*p
        # Maximize each norm independently to allow unrelated orientations.
        bounds = [arb(0)]*5
        while lo < 672:
            hi = min(672, lo+max(1, lo//10))
            try:
                norms, adjacent = box(p, lo, hi, a, b)
                bounds = [v.max(w) for v, w in zip(bounds, norms+adjacent)]
                phase(a, arb(213)/200, bounds[:3], bounds[3:])
            except AssertionError as error:
                raise AssertionError((p, a, b, lo, hi)) from error
            lo = hi
            count += 1
        a = b+1
    return count


def long_range():
    ctx.prec = 192
    n = 5000
    q = arb(77)/1000
    radius, inner, outer = arb(213)/200, arb(28)/25, arb(11)/5
    light = [arb(0)]*3
    for p in range(5):
        # The two scalar factors are monotone in opposite directions.
        for j in range(100-25*p, 1680):
            x = arb(j)/10
            width = abs(p-1)+arb(j+1)/10
            d = first(p, x, n, n)
            assert d/n < arb(19)/1000
            assert width*d/(n-arb(3)/2) < q
            if j+10*abs(p-1) >= 180:
                assert width*d/(n-arb(3)/2) < arb(1)/20
        light = [u.max(v) for u, v in zip(light, correction(light_tail(p, n, radius)))]
        s = arb(20 - 5*p)/2
        mid = 2*arb(1).exp() if not p else (
            arb(2)**(2-p)*(max(1, p-1)*stirling(n//2)).exp())
        assert mid*(-s/4).exp() < arb(13)/25
    assert (arb(11)*168/10 + 4*(1+arb(n).log()/2) + arb(3)*n/(2*(n-1))) < 2*n
    assert arb(3)/5*(n-arb(3)/2)/171 > 17
    assert arb(3)/5*(n-arb(3)/2)/18 > 159
    assert (arb(1)+arb(3)/8).exp()*q*5/3 < arb(13)/25

    for r, y, cap in ((inner, arb(2)/25, arb(5)/4),
                      (outer, arb(11)/50, arb(77)/25)):
        phi = (1+3*y/7)/(1-y)**2
        assert r*q*5/7*phi < y
        assert r*(1+phi)/2 < cap
        if r == inner:
            elasticity = 3*y/(7+3*y)+2*y/(1-y)
            assert elasticity < 1 and r*phi/(1-elasticity) < arb(9)/5

    for limit, start in ((q, 160), (arb(1)/20, 18)):
        d = 5*limit/3
        t = inner/outer
        g = inner*13/25
        first_ratio = t*(arb(433)/100*d).exp()
        second_ratio = g*(arb(5)/4*d).exp()
        assert first_ratio < 1 and second_ratio < 1
        error = t*first_ratio**start + g*second_ratio**start/(1-g)
        assert error < 1 and error/(1-error) < arb(3)/1000
    gap = (inner/radius).log()
    assert (arb(1).exp()*gap)**(-1) < 8
    assert 4*(arb(1).exp()*gap)**(-2) < 230
    assert 1 + arb(13)/7*n/(n-arb(3)/2) < 3
    total = arb(38)/1000
    r0, r1, r2 = [u+arb(6)*v/1000 for u, v in zip(light, (1, 8, 230))]
    # Norms here are divided by n. Adjacent differences are unscaled.
    norms = [total*arb(5)/4+r0/n, total*arb(9)/5+r1/n, total*arb(9)/5+r2/n]
    adjacent = [3*total*arb(9)/5+2*t for t in (r0, r1)]
    phase(1, radius, norms, adjacent)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    long_range()
    print("Uniform bounds for n >= 5000 passed", flush=True)
    for p in range(5):
        print(f"P={p} passed {finite(p)} boxes", flush=True)
