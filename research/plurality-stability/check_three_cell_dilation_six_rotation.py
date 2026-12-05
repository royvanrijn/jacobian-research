"""Enclose the six-rotation Gram test for the balanced DC6 pair witness."""

from flint import arb, ctx
from numpy.polynomial.legendre import leggauss

ctx.prec = 100
n = 40
node_estimates, _ = leggauss(n)


def bracket_node(estimate):
    node = arb(str(estimate))
    offset = arb("1e-14")
    lower = node - offset
    upper = node + offset
    assert (lower.legendre_p(n) * upper.legendre_p(n)) < 0
    return lower.union(upper)


nodes = [bracket_node(estimate) for estimate in node_estimates]
for left, right in zip(nodes, nodes[1:]):
    assert left < right
weights = []
for t in nodes:
    t2 = t*t
    derivative = n*(t.legendre_p(n-1) - t*t.legendre_p(n))/(1-t2)
    assert not derivative.contains(0)
    weights.append(2/((1-t2) * derivative**2))

# P(t)=(1-t²)^4 and its derivatives on [-1,1].
p1 = [-8*t*(1-t*t)**3 for t in nodes]
p2 = [-8*(1-t*t)**3+48*t*t*(1-t*t)**2 for t in nodes]
p3 = [(144*t-336*t**3)*(1-t*t) for t in nodes]
a = [2+t for t in nodes]
c = [(1+t)*arb(9)/20 for t in nodes]
terms = []
cosine = arb(3).sqrt()/2
for i in range(n):
    for j in range(i,n):
        lij = weights[i]*weights[j]*(p3[i]*p1[j]+p1[i]*p3[j]-2*p2[i]*p2[j])
        if i != j:
            lij *= 2
        for k in range(n):
            normal = (a[i]*a[j]-c[k]**2).sqrt()*cosine
            terms.append((lij*weights[k]*p1[k], a[i]+a[j], c[k], c[k]/2+normal, c[k]/2-normal))

# Cauchy disk radius 2 around the center of each variable independently.
# e^{-alpha(a+b)} has modulus at most 1; |c|<=1.35 and |ab-c²|<=16+1.35².
# exp(k*|c|+k*sqrt(16+1.35²))<exp(31) for k<=.91/(1-.91²).
assert (arb("0.91")/(1-arb("0.91")**2)) * (arb("1.35")+(16+arb("1.35")**2).sqrt()) < 31
# Degree <=7 for each weighted polynomial. The single-variable Taylor
# remainder is <=exp(31)/2**(2*n-8). Tensor telescoping costs 48.
# The fixed factors L[P(a-2)P(b-2)]*P'(z) are bounded by 1200.
assert 2*(2*2*118+2*8**2) <= 1200
error = arb("1e-6")/(4*arb.pi()*(1-arb("0.91")**2)) * 48*1200*arb(31).exp()/2**(2*n-8)
print("quadrature error bound", error, flush=True)


def evaluate(r, derivative=False):
    d = 1-r*r
    k = r/d
    gain = arb(0)
    for weight, radii, dot, dot1, dot2 in terms:
        a0 = -r*r*radii/(2*d)
        # 2sinh(k*c) - 4sinh(k*c/2)cosh(k*n), times exp(a0).
        # Group into real exponents so no unnecessary growth is incurred.
        if derivative:
            def exp_derivative(u):
                return (a0+k*u).exp()*(((1+r*r)*u-r*radii)/(d*d)+2*r/d)
            kernel = exp_derivative(dot)-exp_derivative(-dot)
            kernel -= exp_derivative(dot1)-exp_derivative(-dot1)
            kernel -= exp_derivative(dot2)-exp_derivative(-dot2)
        else:
            kernel = (a0+k*dot).exp()-(a0-k*dot).exp()
            kernel -= (a0+k*dot1).exp()-(a0-k*dot1).exp()
            kernel -= (a0+k*dot2).exp()-(a0-k*dot2).exp()
        gain += weight*kernel
    amplification = 700 if derivative else 1
    return gain*arb("1e-6")/(24*arb.pi()*d) + arb(0,(error*amplification).upper())


# On the same Cauchy disk, each exponential-dot projection U has
# abs(U) <= .675 + sqrt(.75)*sqrt(16+1.35²), and abs(a+b) <= 8.
rmax = arb("0.91")
dmin = 1-rmax**2
umax = arb(".675")+(arb("0.75")*(16+arb("1.35")**2)).sqrt()
assert ((1+rmax**2)*umax+rmax*8)/dmin**2+2*rmax/dmin < 700

def main():
    lower, upper = arb("0.90"), arb("0.91")
    slabs = 32
    worst = None
    for index in range(slabs):
        start = lower + (upper - lower) * index / slabs
        end = lower + (upper - lower) * (index + 1) / slabs
        window = start.union(end)
        midpoint = (start + end) / 2
        result = evaluate(midpoint) + (window - midpoint) * evaluate(window, derivative=True)
        assert result < 0, (index, result)
        worst = result.upper() if worst is None else max(worst, result.upper())
    print("Six-rotation Gram test over", slabs, "slabs; worst upper bound", worst)


if __name__ == "__main__":
    main()
