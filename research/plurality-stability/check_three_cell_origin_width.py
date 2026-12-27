"""Directed scalar checks for THREE_CELL_ORIGIN_WIDTH.md, using python-flint."""
from math import comb, factorial
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec = 180
pi = A.pi()
lam = A(3)/100
k = A(23)/20
c = [A(2)/5, A(54)/100, A(68)/100]
r = A(9335)/10000

for ci, d in zip(c, [1, A(5)/6, A(1)/2]):
    assert 2*(1-(pi*d).cos())/(pi*d)**2 > ci

# Moments of cos(pi*(a+b*u)) with triangular density 2*(1-u).
def moment(n, b, a=A(2)/3):
    def harmonic(j):
        if not j:
            return A(1)
        t, s = pi*a*j, pi*b*j
        return 2*((t.cos()-(t+s).cos())/s**2-t.sin()/s)
    return sum(comb(n, i)*harmonic(n-2*i) for i in range(n+1))/2**n

def positive(n):
    e = (-A(1)/2)**n
    # max(-1/2, cos(pi*(2/3+u))) departs from -1/2 at u=2/3.
    upper = (8*e+moment(n, A(1)/3, A(4)/3))/9
    return [(2*moment(n, -A(2)/3)+moment(n, A(1)/3))/3,
            (2*moment(n, -A(1)/2)+upper)/3,
            (2*moment(n, -A(1)/3)+e)/3]

N = 30
P = [positive(n) for n in range(N+1)]
assert all(u+v > 0 for u,v in zip(P[1], c))
# Full and truncated Rayleigh moments.
e = (-A(1)/2).exp()
U = [A(1), (pi/2).sqrt()]
V = [1-e, U[1]*(1/A(2).sqrt()).erf()-e]
for n in range(2, N+5):
    U.append(n*U[n-2])
    V.append(n*V[n-2]-e)
    assert 0 < V[n] < 1

for i, f in enumerate([k, A(1)]):
    a, b = [A(0)], [A(0)]
    for n in range(1, N+1):
        m, p = c[i]**n, P[n][i]
        j, q = c[i+1]**n, P[n][i+1]
        a.append(((m-p)*V[n]+(j-q)*(U[n]-V[n]))/factorial(n))
        b.append(((m+p)*k*(V[n]+lam*V[n+2])
                  +(j+q)*(U[n]-V[n]+lam*(U[n+2]-V[n+2])))/factorial(n))
    # Coefficients in ascending powers after dividing by t.
    poly = [f*(a[n]+(lam*a[n-2] if n>=3 else 0))-b[n]
            for n in range(1, N+1)]
    poly[0] -= f*A(".08")
    poly[2] -= f*A(".08")*lam
    if i == 0:
        tail = 0
        for n in (N+1, N+2):
            tail += (k*(4+2*lam*(n+2)+2*lam*(n-1))*U[n]/factorial(n))
        assert 2*tail < A("1e-12")
        poly[0] -= A("1e-12")
    else:
        assert all(v > 0 for v in poly[6:])
        poly = poly[:15]
    # Check [0,1] or [0,8] by Horner, then [8,infinity) by shifting.
    for j in range(1024 if i == 0 else 8192):
        t = A(2*j+1, 1)/2048
        val = A(0)
        for coeff in reversed(poly):
            val = val*t+coeff
        assert val > 0, (i,j,val)
    if i:
        for j in range(len(poly)):
            assert sum(v*comb(n,j)*8**(n-j) for n,v in enumerate(poly) if n>=j) > 0
    print("OWC2 row", i, "passed")
# Outer tail after division by lambda*n*c^(n-2)*U_n.
n = N+1
assert (1-1/A(n))-(1+2/A(n))*c[2]**2 > A(".4")
assert ((2/lam+n+2)/n + 1)*(A(".5")/c[2])**(n-2) < A(".01")
assert (10+4*lam*(n+2)+4*lam*n*(n-1))/(lam*n*c[2]**(n-2)*U[n]) < A(".01")
# Comparable and noncomparable pairs meeting the tail.
x = 16/A(".36")
assert 1-r**2 < A(".36")**2
assert A(".1")*A(".58")*(A(".32")*1100).exp() > 2*A(1100).sqrt()
assert 8*x*(-(A(".27")*x)**2/2).exp() < A(".001")/900
print("OWC2 tail and OWC3 far comparison passed")
