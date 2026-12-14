"""Exact finite checks for COLLATZ_LONG_DELAYS.md. Python 3, no dependencies."""
from itertools import product


def run(x, steps):
    bits = []
    for _ in range(steps):
        bits.append(x % 2)
        x = (3*x+1)//2 if bits[-1] else x//2
    return x, tuple(bits)


def offset(bits):
    a = 0
    for i, odd in enumerate(bits):
        a = 3*a if odd else a+(1 << i)
    return a


def arrivals(q, bound, cap):
    # Independent exhaustive inverse search with just a growth bound.
    # A source <= bound can reach x within t only if
    # (x+1)*2^t <= (bound+1)*3^t.
    stack = [(q, 0, (bound+1)*3**cap)]
    while stack:
        x, d, limit = stack.pop()
        t = cap-d
        if ((x+1) << t) > limit:
            continue
        if x <= bound:
            yield x, d
        if t:
            stack.append((2*x, d+1, limit//3))
            if x % 3 == 2:
                stack.append(((2*x-1)//3, d+1, limit//3))


def exponent(a, length):
    t = (3*a+3)//4
    p, s = 3**(a+t-1), 2**length
    v = (1-3**a*pow(4, -a, 3*p)) % (3*p)
    i = next(i for i in range(p) if pow(4, i, 3*p) == v)
    j = next(j for j in range(s) if (pow(9, j+1, 8*s)+7) % (8*s) == 0)
    k = i if s == 1 else i + p*((j-i)*pow(p, -1, s) % s)
    n = 2*k+1
    while n < max(240, 6*(3+length), 20*(2*a+t)):
        n += 2*p*s
    assert (pow(2, n, 3*p)-2*v) % (3*p) == 0
    assert (pow(3, n+1, 8*s)+7) % (8*s) == 0
    return n, t


def check_mersenne():
    for a in range(1, 7):
        for length in range(6):
            n, t = exponent(a, length)
            if n > 6000:
                continue
            b = 2**n-1
            v = (b-1)//3**a
            y = ((2+4**a*v) << t)//3**t-1
            assert 0 < y < b and run(y, 2*a+t)[0] == b
            h = n+3+length
            q, tail = run(3**n-1, length+3)
            assert tail == (0, 1, 0)+(1,)*length
            assert run(b, h)[0] == q
            if length == 0 and a <= 4:
                lag = min(d for _, d in arrivals(q, b-1, h+2*a+t))-h
                assert 3**a < 2**lag and lag <= 2*a+t
                print("a, exponent, minimum delay at n+3", a, n, lag)


def check_windows():
    # Small scales exercise the cut and the interval selection. Their
    # outcome does not establish how many parameters survive asymptotically.
    total = retained = shortened = changed = 0
    for m in range(3, 8):
        n, r, cap = 12*m, 2*m, 3*m//5
        maxima = {}
        for bits in product((0, 1), repeat=r):
            a = offset(bits)
            maxima[a] = max(maxima.get(a, 0), sum(bits))
        for u in range(2**(m-1)+1, 2**m, 2):
            q, word = run(3**n*u-1, r)
            p, a = sum(word), offset(word)
            assert ((q+1) << r)//3**(n+p) == u
            best = maxima[a]
            origin = n+p-best
            x, h = (u << origin)-1, origin+r
            shortened += origin < n
            visits = list(arrivals(q, x, h+cap))
            assert (x, h) in visits
            for y, d in visits:
                end, path = run(y, d)
                assert end == q and d >= h and offset(path[-r:]) == a
                sigma = best-sum(path[-r:])
                k = origin+sigma
                assert run(y, d-r)[0] == 3**k*u-1
                w = d-r
                left = k
                while left:
                    assert w > 0
                    w -= 1
                    left -= path[w]
                f = d-r-w-k
                v = run(y, w)[0]
                ref = ((x+1) << (sigma+f))-v
                assert 1 <= ref <= 2**f and ref % 2 == 1
                assert d-h == sigma+f+w
                total += 1
            # Also test a shorter protected window so that these small
            # examples exercise the change to a strictly smaller minimum.
            if all(d-h <= cap-max(1, m//4) for _, d in visits):
                b, date = min(visits)
                assert not list(arrivals(q, b-1, date+max(1, m//4)))
                changed += b < x
            if all(10*(d-h) < m for _, d in visits):
                b, date = min(visits)
                assert date >= b.bit_length()+m and 2**(10*m) <= b < 2**(13*m)
                assert not list(arrivals(q, b-1, date+m//2))
                retained += 1
    assert shortened and retained and changed
    print("cuts, shortened rises, retained windows, changed minima in shorter test",
          total, shortened, retained, changed)


if __name__ == "__main__":
    assert 3**46*2**130 < 3**130
    assert 3**9*2**26 < 3**26
    check_mersenne()
    check_windows()
