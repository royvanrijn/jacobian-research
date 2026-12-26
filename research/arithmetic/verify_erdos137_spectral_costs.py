"""Rational bounds for the spectral part of ERDOS_137_LARGE_SIMPLE_PRIMES.md."""
from fractions import Fraction as Q
from functools import lru_cache
from math import prod

# If 1 <= t <= 2, log(t) = 2 atanh(z), 0 <= z <= 1/3.
def unit(t):
    assert 1 <= t <= 2
    z = (t-1)/(t+1)
    lo = 2*sum(z**i/i for i in range(1, 24, 2))
    return lo, lo + 2*z**25/(25*(1-z*z))

@lru_cache(None)
def log(x):
    t = Q(x)
    assert t > 0
    if t < 1:
        a, b = log(1/t)
        return -b, -a
    j = 0
    while t > 2:
        t /= 2
        j += 1
    a, b = unit(t)
    c, d = unit(Q(2))
    return a+j*c, b+j*d

def lo(x):
    return log(x)[0]

def hi(x):
    return log(x)[1]

def width_thirteen():
    q, r = Q(88,1000), Q(12,5)
    ell = 1-q
    ws = [132,136,148,163,181,198,206]
    ws = [Q(t,1000) for t in ws+ws[-2::-1]]
    lower, upper = [], []
    for i, w in enumerate(ws):
        assert 3*q/2 <= w <= Q(1,2)
        y = 3*q/(4*w*w)
        z = r+(i-6)**2/r
        lower.append(2*w-2*q + w*(lo(y)-hi(z)/2))
        upper.append(2*w-2*q + w*(hi(y)-lo(z)/2))
    assert min(lower) > Q(75,1000) and max(upper) < Q(237,1000)
    slope = sum(lower) - 2*ell
    assert slope > Q(108,1000)
    loss = max(upper)*(Q(1,1000) + 10*hi(2) + 5*hi(3))
    for p in (5,7,11,13):
        loss += hi(p)*max(sum(upper[j::p]) for j in range(p))
    assert loss < Q(539,100)
    contact = Q(0)
    for p in (2,3,5,7,11):
        u = p
        while u*q < 1:
            contact += 2*hi(p)*(Q(1,u)-q)
            u *= p
    arch = (-Q(12,5)*ell-q*lo(q)-ell*lo(ell)
            -lo(2)-q*lo(2*q)+(1+q)*hi(1+q))
    cost = contact+arch-ell*lo(r)
    assert cost < -Q(11,10)
    assert 43*slope-loss-cost > Q(35,100)
    print("k=13 slope > .108, loss < 5.39, net margin at H=43 > .35")

def other_constants():
    assert sum(Q(1,j) for j in range(1,101))-hi(101)+lo(Q(628,100)) > Q(12,5)
    assert 19*lo(10) > 43 and hi(4) < Q(14,10)
    q = Q(1,16)
    assert -Q(12,5)*(1-q)-q*lo(q)-(1-q)*lo(1-q) < -2
    assert hi(64) < Q('4.16') and hi(Q(9,4)) < Q('.82')
    assert lo(Q(9,20)) > -1
    for k in (17,19):
        m = k-1
        z = prod(Q(9*m*m,4*(m*m+4*(2*i-m)**2)) for i in range(k))
        assert lo(z) > (Q('.67') if k == 17 else Q('.86'))
        q0 = Q(1,16) if k == 17 else Q(1,17)
        assert 16*m*q0*q0 <= 1
        slope = (2*k+lo(z)+2)*q0-2
        assert slope > (Q('.29') if k == 17 else Q('.4'))
        assert Q('2.82')/16*(k*(hi(k)+Q('.4'))+2)+Q('2.3') < 43*slope
    assert 2+lo(Q(9,4)/(Q(7,3)+Q(8,3*22))) > Q('1.91')
    for k, last, cap, lim in [(23,40,Q('1.55'),Q('3.7')),(41,511,Q('1.25'),Q('6.24'))]:
        assert 64*(k-1) < (cap*k+2)**2 and hi(last) < lim
        assert 43*(Q('1.91')-cap) > Q('2.82')*(lim+Q('.4')+Q(2,k))+Q('2.3')
    assert 512**2 > 16*511*Q('5.6')**2
    assert Q('1.91')-2/Q('5.6') > Q('2.82')*Q('.51')+Q('2.3')/(43*Q('5.6'))
    print("rational order-two comparison for k>=17 passed")

def triple_constants():
    A = Q('.0429')
    y = Q('.21')/A
    d = Q(70,79)/A
    assert Q('.4066')/(A*lo(2)) < Q('13.7')
    assert y < Q('4.9') and d < Q('20.7') and y+d/2 < Q('15.3')
    for u, t in zip((y,y+d/2,d/2,d), (78,243,165,329)):
        assert 10*u*hi(3) < t*lo(2)
    for p, a, b in ((5,114,242),(7,138,292),(11,170,360)):
        assert p**49 < 2**a and p**104 < 2**b
    assert 2310**10 < 2**(3*63)
    print("weighted triple bit ceilings passed")

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    width_thirteen()
    other_constants()
    triple_constants()
