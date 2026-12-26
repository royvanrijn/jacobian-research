"""One private unit. Run with python-flint 0.9.0, without -O."""

from concurrent.futures import ProcessPoolExecutor
from math import factorial

from flint import arb, arb_series, ctx

from verify_multivariate_private_two_middle import region
from verify_multivariate_weighted_curvature_ten import correction, geometric, moments, stirling


def low(a, J, x, y, s):
    """The log model without the extra private denominator."""
    h = arb(1)/a
    assert (J+1)*h < 1 and x >= s
    ctx.cap = J+1
    loss = (1-h)/2*(s+(x-s)*(2-4*h)/(3+(1+h)*x.sqrt()))
    U = (stirling(a)-1-loss).exp()
    model, derivative = [arb(1)], [arb(0)]
    change = arb(0)
    for j in range(J):
        change += y*((j+1)*h/(1-(j+1)*h)-h/(1-h))
        factor = ((1-h)/(1-(j+1)*h))**y
        model.append(model[-1]*U*a*factor/(j+1))
        derivative.append(change*model[-1])
    series = arb_series(model)
    log = series.log()
    diff = arb_series(derivative)/series
    assert log.prec == diff.prec == J+1
    rate = (3+arb(a+1).log()+11*y/10)*h
    assert rate*a > 8
    t = [h*log[j] for j in range(J+1)]
    dt = [h*diff[j]+(rate*j-(j-1))*t[j] for j in range(J+1)]
    return t, dt


def raw(m, s):
    u = arb(factorial(m)).root(m)
    return [u**j/factorial(j)*(-s*j*(m-j)/(2*m)).exp() for j in range(m+1)]


def finite(n):
    ctx.prec = 320+2*n
    s = 6 if n < 100 else 5
    k = 54*n//100
    a, d = raw(n, arb(s)), raw(n+1, arb(s))
    light = [arb(0)]+[a[-1-j].max(d[-1-j]) for j in range(1, n-k)]+[d[k+1]]
    T, D = [arb(0)]*(k+1), [arb(0)]*(k+1)
    lo, count = 4*s, 0
    while lo < 288:
        hi = min(288, lo+max(1, lo//12))
        t, dt = low(n, k, arb(lo)/4, arb(hi)/4, arb(s))
        for j in range(1, k+1):
            z = (a[j]/n).max(d[j]/(n+1))
            T[j] = T[j].max(t[j].min(z))
            D[j] = D[j].max(dt[j].min((n+1)*z))
        count += 1
        lo = hi
    assert region(n, T, D, light, True) and region(n, T, D, light, False), n
    return count


def high(a, J, s, w, i, beta, R):
    h = arb(1)/a
    z = w*(i+arb(1)/J)
    assert w+z < 1
    pos = (1-w-z)**2/(2*(1-w))
    neg = z*z/(2*(1-w))
    loss = pos/(1+h)-9*neg-3*h
    assert loss > 0
    eta = stirling(a)-w.log()-(1+i)*(1+i).log()+i*i.log()-s*loss
    v, d, _ = geometric(R*eta.exp(), J+1)
    return v/J, v, d


def endpoint(a, s, beta, L, r):
    h = arb(1)/a
    q = (1-s*(1-h)/2).exp()/r
    assert q < 1 and L+1 < a*(1-beta)
    common = [-(1-q).log(), q/(1-q), q/(1-q)**2]
    # The first L coefficients after removing the geometric factor.
    terms = [arb(0)]
    for j in range(1, L+1):
        exponent = 1-s/2+h/2+(s-1)*j*h/2
        terms.append((j*exponent).exp()/r**j*(100*h*h+s*(s+2)*h*(j-1)))
    out = moments(terms)

    def rate(v):
        return (1-s/2+h/2+(s-1)*v/2-(v-h)**2/6).exp()/r

    for ratio, start in [(rate(arb(1)/4), L), (rate(1-beta+h), a//4)]:
        u, v, w = geometric(ratio, start)
        out = [x+y for x, y in zip(out, (2*u, 2*v+u, 2*w+2*v+u))]
    return common, out


def uniform(s, a, J, L, width, shift, split):
    ctx.prec = 256+5*J
    h = arb(1)/a
    R, r = arb(1135)/1000, arb(9)/10
    assert 20*width >= 21*split
    w, i, beta = arb(width)/100, arb(shift)/1000, arb(split)/100
    tail = high(a, J, arb(s), w, i, beta, R)
    common, light = endpoint(a, arb(s), beta, L, r)
    assert beta*a >= J+1
    for j in range(10*s, 720):
        t, dt = low(a, J, arb(j)/10, arb(j+1)/10, arb(s))
        head = moments([v*R**k for k, v in enumerate(t)])
        H, F, G = [v+d for v, d in zip(head, tail)]
        inner = sum(v*r**k for k, v in enumerate(t))+tail[0]
        slope = moments([v*R**k for k, v in enumerate(dt)])
        rate = (3+arb(a+1).log()+11*arb(j+1)/100)*h
        adj = [slope[k]+10*tail[k]+rate*tail[k+1] for k in (0, 1)]
        gap = R.log()-H
        assert a*gap > 2
        spill = 2*(R/r)**L*(-a*gap).exp()
        error = [v+spill*d for v, d in zip(light, (1, a*(1+F)+1, a*G+(a*(1+F)+1)**2))]
        e = correction(error)
        f = F+(e[1]+common[1])/a
        g = G+(e[2]+common[2])/a
        A, B = [u+v/a+(2+h)*d for u, v, d in zip(adj, common, e)]
        assert inner+(common[0]+e[0])*h < -r.log()
        assert H+(common[0]+e[0])*h < R.log()
        assert f < 1 and f+B+g*A/(1-f) < 1, (a, j)
    print("Uniform comparison passed", a, 720-10*s, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    uniform(4, 500, 60, 25, 58, 22, 55)
    uniform(3, 5000, 400, 150, 63, 45, 60)
    with ProcessPoolExecutor(max_workers=8) as pool:
        count = sum(pool.map(finite, range(14, 500)))
    print("Finite intervals passed", count)
