"""Private degree two, s<=5 from n=100 and s<=1/12 below. Use python-flint 0.9.0."""

from concurrent.futures import ProcessPoolExecutor
from math import comb, factorial

from flint import acb_poly, arb, arb_poly, arb_series, ctx

from verify_multivariate_weighted_curvature_ten import correction, geometric, moments


def centers(m, p, center):
    a = arb(factorial(p*m)).root(m)
    coeff = [comb(m, k)*(factorial(p*(m-k))/a**(m-k))**(2//p)
             * (-center*k*(m-k)/(2*m)).exp() for k in range(m+1)]
    poly = arb_poly(coeff)
    # Only the midpoints are used. The Rouché test certifies them separately.
    roots = poly.complex_roots(tol=1e-14)
    points = [((-z.mid()).arg()+arb.pi(), z.mid()) for z in roots if z.imag > 0]
    assert len(points) == m//2
    return acb_poly(poly), sorted(points, key=lambda p: p[0])


def differences(m, width):
    x = arb(1)/11
    values = []
    for k in range(m+1):
        w = arb(k)/m
        g = width/2+x*x/(4*m)+x*x/(6*(1-x))*w/(1-x*w)
        y = g*m*w*(1+w)
        values.append(g*(y.expm1()/y if k else 1))
    weights = []
    while values:
        weights.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]
    return weights


def transform(m, weights, rho):
    a = arb_poly([v*(1+rho)**j/factorial(j) for j, v in enumerate(weights)])
    b = arb_poly([rho**j/factorial(j) for j in range(m+1)])
    prod = a*b
    return [prod[j]*factorial(j) for j in range(m+1)]


def rouche(m, poly, z, rho, bound):
    a = list(poly(acb_poly([z, z]))) + [0, 0]
    assert len(a) == m+3
    total = arb(0)
    for j in range(m+1):
        b = ((m-j)*j*a[j]+(m-1-2*j)*(j+1)*a[j+1]-(j+2)*(j+1)*a[j+2])/m
        total += abs(b)*bound[j]
        if j != 1:
            total += abs(a[j])*rho**j
    assert total < abs(a[1])*rho


def disks(args):
    n, p = args
    ctx.prec = 256+2*n
    N = n+1
    count = (N*N+175)//176
    width = arb(1)/(22*count)
    for i in range(count):
        m = j = None
        try:
            pair = [centers(m, p, (2*i+1)*width) for m in (n, N)]
            angles = [arb(0)]
            for j in range(n):
                angles.append(pair[1-j%2][1][j//2][0])
            angles.append(arb.pi())
            assert all(b > a for a, b in zip(angles, angles[1:]))
            for m, (poly, points) in zip((n, N), pair):
                weights = differences(m, width)
                cap = arb(9)/(20*m)
                limit = transform(m, weights, cap)
                for j, (theta, z) in enumerate(points):
                    index = 2*j+1+(m == n)
                    gap = (theta-angles[index-1]).min(angles[index+1]-theta)
                    rho = (gap*49/100).sin()
                    if rho > cap:
                        rouche(m, poly, z, cap, limit)
                    else:
                        rouche(m, poly, z, rho, transform(m, weights, rho))
        except AssertionError as error:
            raise AssertionError((n, p, i, count, m, j)) from error
    return count


def short_range():
    tasks = [(n, p) for n in range(99, 13, -1) for p in (1, 2)]
    with ProcessPoolExecutor(max_workers=10) as pool:
        count = sum(pool.map(disks, tasks))
    print("Short range passed", count, "closed intervals", flush=True)


def majorant(m, K, x, y):
    # Return T/m and h d_h(T/m) for h=1/m and U held fixed.
    h = arb(1)/m
    U = (arb(factorial(m)).root(m)/m)**2
    d = y.min(arb(1))
    u = y.sqrt().max(arb(1))
    U *= (-(1-h)*x/2*(1-h/2)/(1+(1+h)*x.sqrt()/3)).exp()
    ctx.cap = K+1
    assert K >= 2 and (d*K+u)*h < 1 and (K+1)*h < 1
    model, derivative = [arb(1)], [arb(0)]
    change = arb(0)
    for j in range(K):
        change += (2*j+1)*h/(2-(2*j+1)*h)-h/(2-h)
        change += y/d*((d*j+u)*h/(1-(d*j+u)*h)-u*h/(1-u*h))
        factor = (2-h)/(2-(2*j+1)*h)*((1-u*h)/(1-(d*j+u)*h))**(y/d)
        model.append(model[-1]*m*U*factor/(j+1))
        derivative.append(change*model[-1])
    series = arb_series(model)
    log = series.log()
    diff = arb_series(derivative)/series
    assert log.prec == diff.prec == K+1
    assert log[1].contains(m*U) and log[2] > 0
    return [h*log[j] for j in range(K+1)], [
        h*(diff[j]-(j-1)*log[j]) for j in range(K+1)]


def light(m, K, r, S):
    # Envelope for the actual terms at negative Laurent degrees.
    u = (arb(factorial(m)).root(m)/m)**2
    return moments([arb(0)] + [factorial(j)**2*comb(m, j)*(m*m*u*r)**(-j)*(-S*j*(m-j)/(2*m)).exp()
                              for j in range(1, m-K)])


def spill(m, t, R):
    # Positive degrees and the constant term from the exponential.
    ctx.cap = m+1
    poly = arb_series([m*c*R**j for j, c in enumerate(t)])
    q, v, w = moments(list(poly))
    total = [q.exp()*s for s in [1, v-m, w+(v-m)**2]]
    values = poly.exp()
    assert values.prec == m+1
    return [(u-sum((j-m)**i*values[j] for j in range(m)))/R**m
            for i, u in enumerate(total)]


def tests(n, R, r, inside, triple, adjacent, error):
    t, v, w = triple
    e0, e1, e2 = correction(error)
    f = v+e1/n
    g = w+e2/n
    a = adjacent[0]+(2+arb(1)/n)*e0
    b = adjacent[1]+(2+arb(1)/n)*e1
    assert t+e0/n < R.log() and inside+e0/n < -r.log()
    assert f < 1 and b+g*a/(1-f) < 1-f


def decay_table():
    # Bound averaged log G on intervals with grid length between lo and hi.
    def primitive(t):
        return (1+5*t)*((1+5*t).log()-1)/5

    def entropy(t):
        return (1-t)*(1-t).log()-t*t.log()

    avg = primitive(arb(99)/100)-primitive(-arb(1)/100)
    center = arb(410)/1000
    table = []
    for i in range(1, 150):
        lo, hi = arb(i-1)/200, arb(i)/200

        def test(c):
            if i == 1:
                return (1+5*c).log()
            return (primitive(c+lo/2)-primitive(c-lo/2))/lo
        while test(center+arb(1)/1000) < avg:
            center += arb(1)/1000
        assert test(center) < avg
        c = center-arb(105)/10000
        assert c-hi/2 > 0 and center < arb(49)/100
        table.append((entropy(c-hi/2)-entropy(c+hi/2))/hi)
    for i in range(1, len(table)):
        table[i] = table[i].min(table[i-1])
    return table


def rate(table, n, j):
    i = (210*j+n-1)//n
    assert 1 <= i <= len(table)
    return -table[i-1]+2*((arb(factorial(n)).log()/n)-arb(n).log()+1)


def parameters(n, x):
    if x < arb(2)/5:
        return 73*n//100, 73*n//100, arb(249)/200, arb(433)/500
    K = 68*n//100
    J = 32 if x < 1 else 22 if x < 2 else 18 if x < 4 else 16
    return K, J, 1+arb(249)/(1000+530*x), 1-arb(138)/(1000+340*x)


def finite_case(n, x, y, table):
    K, J, R, r = parameters(n, x)
    S = x/(1+x.min(x.sqrt()))
    t, dt = majorant(n, J, x, y)
    for j in range(J+1, K+1):
        t.append((rate(table, n, j)*j).exp()/j)
        dt.append((8+6*arb(j)/n)*t[-1])
    head = moments([v*R**j for j, v in enumerate(t)])
    inner = sum(v*r**j for j, v in enumerate(t))
    slope = moments([v*R**j for j, v in enumerate(dt)])
    adjacent = [slope[i]+(3+arb(n+1).log()+11*y/10)*head[i+1]/n for i in range(2)]
    errors = [[a+b for a, b in zip(light(m, K, r, S), spill(m, t, R))] for m in (n, n+1)]
    tests(n, R, r, inner, head, adjacent, [a.max(b) for a, b in zip(*errors)])


def grid():
    for start, end, den in [(0, 40, 20), (20, 50, 10), (20, 40, 4), (10, 30, 1)]:
        for i in range(start, end):
            yield arb(i)/den, arb(i+1)/den


def single_order(n):
    ctx.prec = 320+3*n
    table = decay_table()
    count = 0
    for x, y in grid():
        try:
            finite_case(n, x, y, table)
        except AssertionError as error:
            raise AssertionError((n, x, y)) from error
        count += 1
    return count


def medium_range():
    with ProcessPoolExecutor(max_workers=10) as pool:
        count = sum(pool.map(single_order, range(100, 300)))
    print("Middle range passed", count, "closed intervals", flush=True)


def uniform_range():
    ctx.prec = 1000
    n, J = 300, 32
    R, r = arb(249)/200, arb(433)/500
    table = decay_table()
    last = 204
    tail = [arb(0)]*3
    for j in range(J+1, last):
        value = (j*rate(table, n, j)).exp()*R**j
        tail = [v+value*arb(j)**(i-1) for i, v in enumerate(tail)]
    ratio = rate(table, n, last).exp()*R
    mass, first, _ = geometric(ratio, last)
    tail = [tail[0]+mass/last, tail[1]+mass, tail[2]+first]
    l = 98
    light_first = moments([arb(0)]+[factorial(j)*(arb(2).exp()/n/r)**j
                                    * (-arb(j*(j-1))/(2*n)).exp() for j in range(1, l)])
    z = arb(324)/1000
    assert arb(32)/100+arb(1)/n < z
    ratio = z*(1+(1+arb(l).log()/2)/l-z/2+arb(1)/(2*n)).exp()/r
    light_last = geometric(ratio, l)
    for x, y in grid():
        t, dt = majorant(n, J, x, y)
        head = [q+d for q, d in zip(moments([v*R**j for j, v in enumerate(t)]), tail)]
        inner = sum(v*r**j for j, v in enumerate(t))+tail[0]
        slope = moments([v*R**j for j, v in enumerate(dt)])
        adjacent = [slope[i]+8*tail[i]+6*tail[i+1]/n+
                    (3+arb(n+1).log()+11*y/10)*head[i+1]/n for i in range(2)]
        gap = R.log()-head[0]
        assert n*gap > 2
        spill_bound = [(-n*gap).exp()*v for v in
                       (1, n*head[1], n*head[2]+(n*head[1])**2)]
        tests(n, R, r, inner, head, adjacent,
              [a+b+c for a, b, c in zip(spill_bound, light_first, light_last)])
    print("Uniform bounds for n >= 300 passed", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    uniform_range()
    medium_range()
    short_range()
