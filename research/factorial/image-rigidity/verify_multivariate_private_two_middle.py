"""Private degree two, starting orders 14 through 99. Run without -O."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial

from flint import acb_poly, arb, arb_mat, arb_poly, arb_series, ctx

from verify_multivariate_private_two import moments, rouche, spill, transform


PREC = 256


def ball(q):
    return arb(q.numerator)/q.denominator


@lru_cache(None)
def private(m, p):
    root = arb(factorial(p*m)).root(m)
    return [comb(m, k)*(factorial(p*(m-k))/root**(m-k))**(2//p)
            for k in range(m+1)]


def bounds(n, top, x, y, b, q):
    """Coefficientwise bounds for the normalized log and N times its change."""
    h = arb(1)/n
    U = private(n, 1)[1]/n * (-(1-h)*(1-h/2)*x/(2*(1+(1+h)*b/3))).exp()
    assert q*(top+1)*h < 1 and (top+1)*h < 1
    ctx.cap = top+1
    model, derivative = [arb(1)], [arb(0)]
    change = arb(0)
    for j in range(top):
        change += (2*j+1)*h/(2-(2*j+1)*h)-h/(2-h)
        change += y/q*((j+1)*q*h/(1-(j+1)*q*h)-q*h/(1-q*h))
        factor = (2-h)/(2-(2*j+1)*h)*((1-q*h)/(1-(j+1)*q*h))**(y/q)
        model.append(model[-1]*n*U*factor/(j+1))
        derivative.append(change*model[-1])
    series = arb_series(model)
    log = series.log()
    diff = arb_series(derivative)/series
    assert log.prec == diff.prec == top+1
    rate = (3+arb(n+1).log()+11*y/10)*h
    assert rate*n > b
    t = [h*log[j] for j in range(top+1)]
    dt = [h*diff[j]+(rate*j-(j-1))*t[j] for j in range(top+1)]
    return t, dt


def chord(m, x, b, w):
    return (1-arb(1)/(2*m))*x*m*w*(1-w)/(2*(1+b*(1+w)/3))


def ratio(m, x, b, j, i):
    w, a = arb(j)/m, arb(i)/m
    v, c = w+a, a/(1-w)
    pos = w*(1-v)**2/(2*(1-w))
    neg = w*a*a/(2*(1-w))
    diff = pos*(1-arb(1)/(2*m))/(1+b*(1+v+c)/3)-neg/(1-c)
    if not diff > 0:
        assert i > 0
        return ratio(m, x, b, j, 0)
    u, r = private(m, 1), private(m, 2)
    return (u[i+j]/u[i]).max(r[i+j]/r[i])*v/j*(-x*m*diff).exp()


def profile(m, top, x, b):
    # The trial shifts are just integers. The ratio at each is certified.
    ratios = [arb(0)]
    for j in range(1, top+1):
        gap = m-j
        best = ratio(m, x, b, j, 0)
        for i in sorted({gap//8, gap//5, gap//4, gap//3} - {0}):
            candidate = ratio(m, x, b, j, i)
            best = best.min(candidate)
        ratios.append(best)
    lights = [private(m, 1)[k]*(-chord(m, x, b, arb(k)/m)).exp()
              for k in reversed(range(m+1))]
    lights[0] = arb(0)
    return ratios, lights


def region(n, t, dt, light, near):
    # Use the same positive and negative majorants for both orders.
    R, r = arb(1), arb(1)
    for _ in range(14):
        mass, slope, second = moments([v*R**j for j, v in enumerate(t)])
        inner = sum(v*r**j for j, v in enumerate(t))
        outer = mass
        if near:
            inner -= t[1]*r
        else:
            outer -= t[1]*R/2
        e = moments([v/r**j for j, v in enumerate(light)])
        e = [v+a+b for v, a, b in zip(e, spill(n, t, R), spill(n+1, t, R))]
        if not e[0] < 1:
            return False
        u = 1/(1-e[0])
        g0, g1 = u.log(), u*e[1]
        if outer+g0/n < R.log() and inner+g0/n < -r.log():
            break
        R = (outer+g0/n+arb(1)/2000).exp().upper()
        r = (-inner-g0/n-arb(1)/2000).exp().lower()
        if not (1 < R < 2 and arb(1)/2 < r < 1):
            return False
    else:
        return False

    f = slope+g1/n
    if not f < 1:
        return False
    a, d, _ = moments([v*R**j for j, v in enumerate(dt)])
    a += g0/n+u*e[0]
    drift = a/(1-f)
    if not near:
        return mass+g0/n+a+f*drift < arb.pi()/3
    d += g1/n+u*(e[1]+g1*e[0])
    g = second+(e[2]*u+g1*g1)/n
    return f+d+g*drift < 1


def box(n, lo, hi, cap):
    x, y = ball(lo), ball(hi)
    top = 3*n//4
    b = ball(cap).min(y)
    q = (ball(F(1, 2)) if cap == F(1, 2) else ball(F(5, 6))).min(y)
    t, dt = bounds(n, top, x, y, b, q)
    (u, a), (v, d) = [profile(m, top, x, b) for m in (n, n+1)]
    for j in range(1, top+1):
        z = u[j].max(v[j])
        t[j] = t[j].min(z)
        dt[j] = dt[j].min((n+1)*z)
    start = int(n*(F(47, 100)+F(49, 200)/(1+lo*F(4, 5))))
    for k in sorted(range(n//3, top+1), key=lambda k: abs(k-start)):
        light = [a[j].max(d[j]) for j in range(n-k)] + [d[n-k]]
        if (region(n, t[:k+1], dt[:k+1], light, True)
                and region(n, t[:k+1], dt[:k+1], light, False)):
            return True
    return False


def cutoffs(n):
    ctx.prec = PREC
    hits = 0
    limits = []
    end = F(30)
    # Each new cap is used only below the preceding certified interval.
    for cap, bottom in [(F(5), F(16)), (F(3), F(9)), (F(2), F(4)),
                        (F(1), F(1)), (F(1, 2), F(1, 12))]:
        hi = end
        while hi > bottom:
            step = F(max(3, int(hi*6)), 80)
            for scale in [1, 2, 4]:
                lo = max(bottom, hi-step/scale)
                if box(n, lo, hi, cap):
                    hits += 1
                    hi = lo
                    break
            else:
                break
        limits.append(hi if hi > bottom else F(0))
        end = hi
    return hits, limits


def rows(limit):
    entries = []
    for a in range(1, int(4*limit)+1):
        for d in range(1-a, int(2*limit)+1):
            if 2*abs(d) > a and F(d*d, a) <= limit:
                entries.append((a, d, F(d*d, a)))
    entries.sort(key=lambda t: -t[2])

    def extend(core, remains, i):
        yield core, remains
        for j in range(i, len(entries)):
            a, d, cost = entries[j]
            if cost < remains:
                yield from extend(core+((a, d),), remains-cost, j)
    yield from extend((), limit, 0)


def cases(limits):
    high, middle, large, small, tiny = limits
    assert high == middle == 0
    if tiny:
        yield (), tiny
    if small:
        for core, left in rows(small):
            if core and all(d <= a for a, d in core):
                yield core, left
    if large:
        for core, left in rows(large):
            if any(d > a for a, d in core):
                yield core, left


@lru_cache(None)
def matrices(m):
    t = arb_mat(m+1, m+1)
    eye = arb_mat(m+1, m+1)
    for k in range(m+1):
        t[k, k] = arb(k)/m
        eye[k, k] = 1
        if k:
            t[k, k-1] = t[k, k]
    # Multiplication by k(1-k/m) in the Newton basis.
    v = m*(t-t*t)
    b = arb_mat(m+1, m+1, [abs(x) for x in v.entries()])
    A = 2-2*arb(2).log()
    tail = []
    for j in range(7):
        tail.append(A)
        A -= arb(1)/(2**j*(j+1)*(j+2))
    t2 = t*t
    r = t2*(tail[2]/2)
    for j in range(3, 7):
        r += t**j*(tail[j]/(1 if j%2 else 2))
    r += t**7*(eye-t/2).inv()*A
    return eye, t, b, r, tail


@lru_cache(1024)
def weights(m, v0, v1, bound):
    eye, t, b, r, _ = matrices(m)
    g = eye*ball(v0)+t*ball(v1)+r*ball(bound)
    y = g*b
    z = arb_mat(m+1, 1, [g[j, 0] for j in range(m+1)])
    total = z
    # Bound (exp(y)-1)/y through index six, then by a geometric tail.
    for j in range(2, 8):
        z = y*z/j
        total += z
    assert all(y[j, j] < 9 for j in range(m+1))
    total += (eye-y/9).solve(y*z/8, algorithm='lu')
    return total.entries()


@lru_cache(4096)
def shared(m, a, d):
    start, end = factorial(m*a), factorial(m*(a+d))
    scale = (arb(end)/start).root(m)
    return [arb(factorial(m*a+k*d))/start/scale**k for k in range(m+1)]


def center(m, p, core, c0, c1, bound):
    coeff = list(private(m, p))
    for a, d in core:
        coeff = [u*v for u, v in zip(coeff, shared(m, a, d))]
    tail = matrices(m)[-1]
    a, d, x = ball(c0), ball(c1), ball(bound)
    for k in range(m+1):
        w = arb(k)/m
        h = a+w*d+x/2*sum(tail[j]*w**j for j in (2, 4, 6))
        coeff[k] *= (-k*(1-w)*h).exp()
    poly = arb_poly(coeff)
    points = [((-z.mid()).arg()+arb.pi(), z.mid()) for z in poly.complex_roots(tol=1e-14)
              if z.imag > 0]
    assert len(points) == m//2
    return acb_poly(poly), sorted(points, key=lambda pair: pair[0])


def disk(n, p, core, c0, c1, width0, width1, bound):
    move = bound/(4*n*(n+1))
    w = [weights(m, width0+move, width1+move, bound) for m in (n, n+1)]
    pair = [center(m, p, core, c0, c1, bound) for m in (n, n+1)]
    angles = [arb(0)] + [pair[1-j%2][1][j//2][0] for j in range(n)] + [arb.pi()]
    assert all(b > a for a, b in zip(angles, angles[1:]))
    for m, (poly, points), terms in zip((n, n+1), pair, w):
        cap = arb(57)/(100*m)
        limit = transform(m, terms, cap)
        for j, (theta, z) in enumerate(points):
            index = 2*j+1+(m == n)
            gap = (theta-angles[index-1]).min(angles[index+1]-theta)
            rho = (gap*49/100).sin()
            if rho > cap:
                rouche(m, poly, z, cap, limit)
            else:
                rouche(m, poly, z, rho, transform(m, terms, rho))


def cover(n, core, left, p):
    def tile(a, b, c, d, depth):
        if c > b/4 or d < -b/4 or a-d > left/2:
            return 0
        u, v = (a+b)/2, (c+d)/2
        bound = min(left, 2*(b-c)/(1-F(1, 4*n)))
        assert bound > 0
        try:
            disk(n, p, core, u, v, (b-a)/2, (d-c)/2, bound)
        except (AssertionError, ValueError) as err:
            if depth >= 18:
                raise RuntimeError((n, p, core, left, a, b, c, d, bound)) from err
            if (b-a)*4 > d-c:
                return tile(a, u, c, d, depth+1)+tile(u, b, c, d, depth+1)
            return tile(a, b, c, v, depth+1)+tile(a, b, v, d, depth+1)
        return 1
    count, a = 0, F(0)
    while a < left*F(5, 8):
        step = F(7, n*n)*(1+int(2*a+sum(F(d*d, 2*j) for j, d in core)))
        b = min(a+step, left*F(5, 8))
        count += tile(a, b, -b/4, b/4, 0)
        a = b
    return count


def verify(n):
    hits, limits = cutoffs(n)
    cores = list(cases(limits))
    total = sum(cover(n, core, left, p) for core, left in cores for p in (1, 2))
    print(n, hits, len(cores), total, flush=True)
    return hits, len(cores), total


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    with ProcessPoolExecutor(max_workers=12) as pool:
        result = list(pool.map(verify, sorted(range(14, 100), key=lambda n: abs(n-44))))
    print("Annular boxes, retained lists, disk boxes:", *map(sum, zip(*result)))
