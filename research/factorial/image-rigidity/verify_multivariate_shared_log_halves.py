"""Shared supports. Use python-flint 0.9.0, without -O."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from math import comb

from flint import arb, arb_series, ctx

from verify_multivariate_weighted_curvature_ten import correction, geometric, moments


def low(a, J, x, y, s):
    """Model for the logarithm of either half and its adjacent change."""
    h = arb(1)/a
    assert (J+1)*h < 1 and x >= s
    ctx.cap = J+1
    loss = (1-h)/2*(s+(x-s)*(2-4*h)/(3+(1+h)*x.sqrt()))
    U = (-loss).exp()
    model, derivative = [arb(1)], [arb(0)]
    change = arb(0)
    for j in range(J):
        change += y*((j+1)*h/(1-(j+1)*h)-h/(1-h))+j*h/(1+j*h)
        factor = (1+j*h)*((1-h)/(1-(j+1)*h))**y
        model.append(model[-1]*U*a*factor/(j+1))
        derivative.append(change*model[-1])
    series = arb_series(model)
    log = series.log()
    diff = arb_series(derivative)/series
    assert log.prec == diff.prec == J+1
    rate = (11*y/10)*h
    t = [h*log[j] for j in range(J+1)]
    dt = [h*diff[j]+(rate*j-(j-1))*t[j] for j in range(J+1)]
    return t, dt


def directed(a, x, s):
    return s+(x-s)*(arb(3)/2-arb(3)/a)/(3+arb(3)/2*x.sqrt())


def finite_box(n, s, x, y, R):
    # This heuristic selects only an integer. The proof checks its range.
    k = max(1, int(float(arb('.22')*n*(s/x)**arb('.55'))))
    assert 2*k < n
    N = n+1
    t, dt = low(n, k, x, y, s)
    tr = [v*R**j for j, v in enumerate(t)]
    H, F, G = moments(tr)
    A, D, _ = moments([v*R**j for j, v in enumerate(dt)])
    series = arb_series([N*v for v in tr]).exp()
    assert series.prec == k+1
    sub = moments([series[j] for j in range(k+1)])
    complete = [(N*H).exp()*v for v in (1, N*F, N*G+(N*F)**2)]
    spill = [v-w for v, w in zip(complete, sub)]
    L = directed(n, x, s)

    def raw(m):
        return moments([0]*(k+1)+[
            comb(m, j)*(R*(-L*(1-arb(j)/m)/2).exp())**j/(2 if 2*j == m else 1)
            for j in range(k+1, m//2+1)])

    p, q, r = [a+b.max(c) for a, b, c in zip(spill, raw(n), raw(N))]
    err = [(N*H).exp()*v for v in (p, q+N*F*p, r+2*N*F*q+(N*G+(N*F)**2)*p)]
    e, f, g = correction(err)
    return [H-tr[1]+e/n, F+f/n, G+g/n, A+(2+arb(1)/n)*e, D+(2+arb(1)/n)*f]


def uniform_box(a, s, x, y, R):
    h = arb(1)/a
    R1, P = arb('1.038'), arb('1.47')
    beta = arb(round(float(210*(s/x)**arb('.58'))))/1000
    i = arb('.15')
    w = beta*arb('1.001')
    J = min(100, int(float(a*beta)*.95))
    assert 1 <= J <= beta*a and beta < arb(1)/2
    t, dt = low(a, J, x, y, s)
    L = directed(a, x, s)

    def raw(v):
        return 1-v.log()-v/2-L*(1-v)/2

    r = R1*raw(beta/(1+h)).max(raw(arb('.5'))).exp()
    offset = i+arb(1)/J
    den = 1-w/J
    assert w*(1+offset) < den
    z = w/den

    def prim(t):
        u = 1-z*t
        return u*(u.log()-1)/z

    eta = 1-w.log()-(1+i)*(1+i).log()+i*i.log()+t[1].log()
    eta += w*(offset+arb('.5'))+y*(prim(1+offset)-prim(offset))
    q = eta.exp()
    assert r < 1 and q*P < 1

    def high(radius):
        mass, slope, _ = geometric(q*radius, J+1)
        return [v*w*(1+offset) for v in (mass/J, mass, slope)]

    def val(radius):
        return sum(v*radius**j for j, v in enumerate(t))+high(radius)[0]

    h1, h2 = val(R1), val(P)
    ratio1 = (1+h)*h1+beta*r.log()
    ratio2 = (1+h)*(h1+h2)+beta*(R1/P).log()
    err = (a*ratio1).exp()/(1-r)+(a*ratio2).exp()
    assert ratio1 < 0 and ratio2 < 0 and err < 1
    ep = err/(1-err)
    C = 1/(arb(1).exp()*(R1/R).log())
    e, f, g = ep, C*ep, 4*C*C*ep
    tail = high(R)
    head = moments([v*R**j for j, v in enumerate(t)])
    H, F, G = [v+d for v, d in zip(head, tail)]
    rate = 11*y*h/10
    change = moments([v*R**j for j, v in enumerate(dt)])
    A, D = [v+1000*tail[j]+rate*tail[j+1] for j, v in enumerate(change[:2])]
    return [H-t[1]*R+h*e, F+h*f, G+h*g, A+(2+h)*e, D+(2+h)*f]


def verify(pair):
    a, extra = pair
    uniform = a == 700
    ctx.prec = extra+(1024 if uniform else 300+2*a)
    s = arb('9' if a < 20 else '8.5' if a < 50 else '8' if a < 200 else '7.75')
    R = arb('1.033' if uniform else '1.04')
    check = uniform_box if uniform else finite_box
    bound = [arb(0)]*5
    x, count = s, 0
    while x < 120:
        if uniform and x < 9:
            y = x+arb(1)/16
        else:
            y = x+arb(1)/4 if x < 14 else x*arb(17)/16
        try:
            values = check(a, s, x, y, R)
        except AssertionError as error:
            raise AssertionError((a, x, y)) from error
        bound = [v.max(w) for v, w in zip(bound, values)]
        count += 1
        x = y
    assert x >= 120
    H, F, G, A, D = [2*v for v in bound]
    first = R*(-s*(1-arb(1)/a)/2).exp()
    assert first+H < R.log() and F < 1 and F+D+G*A/(1-F) < 1, (a, first+H, F, D)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser = ArgumentParser()
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    assert args.extra_bits >= 0
    print("Uniform boxes from 700:", verify((700, args.extra_bits)), flush=True)
    with ProcessPoolExecutor(max_workers=8) as pool:
        count = sum(pool.map(verify, [(n, args.extra_bits) for n in range(14, 700)]))
    print("Finite boxes passed:", count)
