"""Directed scalar confinement and slope checks for EF1-EF2."""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 128
pi = A.pi()
one = A(1)
root2 = A(2).sqrt()
mid = A(".83")
far = A("1.35")


def cdf(x):
    return (-x/root2).erfc()/2


def phi(x):
    return (-x*x/2).exp()/(2*pi).sqrt()


def rate(k):
    return (1-k*k)/(1+k*k)


def noise(r):
    return 2*one/3-3*((-r).acos()**2-(r/2).acos()**2)/(4*pi*pi)


def verify(lo, hi):
    r, upper = rate(hi), rate(lo)
    span = 3*(noise(r)-upper.acos()/pi*(-A(".431")**2/(1+r)).exp())/2-(1-upper)/3
    cap = 3*noise(r)-2*upper.acos()/pi-(1-upper)/3
    assert span < A(".14")

    def length(x):
        p = 3*one/2 + span/2 - cdf(x)
        assert one/2 < p < 1
        return x+root2*(2*p-1).erfinv()

    d = length(A("1.1")*lo).max(length(5*hi))
    assert 2*hi*d < 1
    a = upper*d/2
    low, c = A(0), A(6)
    for _ in range(24):
        m = (low+c)/2
        if cdf(m-a)+cdf(m+a) > 3*one/2:
            c = m
        else:
            low = m
    assert cdf(c-a)+cdf(c+a) > 3*one/2
    cost = 2*cdf(-c)
    core = cost*(2*cdf(mid)-1)
    if core > cap:
        return core-cap
    lam, big = 2*lo/(1-lo*lo), 2*hi/(1-hi*hi)
    assert cost > big*far*phi(A(0)) + big**2/4
    outer = cost*(2*cdf(far)-1)
    # Right endpoint sums, with the smaller lambda in the prefactor.
    tail = sum(cdf(-u)*phi(mid+big*u) for u in grid)*lam/100
    return (core+2*tail).min(outer)-cap


grid = [A(i)/100 for i in range(1, 401)]
assert rate(A(".186")) < A(".9335")
assert 4-4*A(".186")**2 > A("2.76")**2/2
j, n, margin = 20, 0, A(1)
while j < 18600:
    end = min(18600, j+max(1, j//250))
    diff = verify(A(j)/100000, A(end)/100000)
    assert diff > 0, (j, end, diff)
    margin = margin.min(diff)
    j, n = end, n+1
print(n, "switch confinement slabs, lower margin", margin)
