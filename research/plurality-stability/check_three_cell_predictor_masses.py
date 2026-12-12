"""Directed comparison with a prescribed mass at the actual noise scale."""
from functools import lru_cache

from flint import acb, arb
import numpy as np
from scipy.optimize import minimize
from scipy.special import roots_legendre

from check_three_cell_balanced_centers import one, phi0, quantile, cdf


@lru_cache(None)
def terms(mill, cent):
    t, l = arb(mill)/1000, arb(cent)/100
    r = ((one/3-t)/(1-t)).sqrt()
    level = quantile(l)
    twice_k = ((1-r*r).sqrt()/r * (level**2/(2-4*r*r)).exp())
    D = (twice_k*t**2-one/9).max(0)
    E = (twice_k*t**3+one/27).max(D)
    B = twice_k*t+one/3-E
    assert t < one/3 and B > 0
    assert twice_k*t*t < one/9 or D > twice_k*t**4
    # The log of L'' is concave in the normal quantile.
    for p in (arb(22)/100, arb(49)/100):
        z = quantile(p)
        curvature = ((1-r*r).sqrt()/r *
                     ((z*z-(((1-r*r).sqrt()*z-level)/r)**2)/2).exp())
        assert curvature > 1+D
    return r, l, level, D, E, B, 2*(twice_k-1)


@lru_cache(None)
def constant(mill, cent, units):
    r, l, level, D, E, _, _ = terms(mill, cent)
    p = arb(units)/2000
    assert arb(22)/100 <= p <= arb(49)/100
    z = quantile(p)
    w = (z-(1-r*r).sqrt()*level)/r

    def derivative(u, analytic):
        d = 1-u*u
        return (-(z*z+w*w-2*z*w*u)/(2*d)).exp() / (
            2*arb.pi()*d.sqrt(analytic=analytic))

    joint = acb.integral(derivative, 0, r)
    assert joint.real.is_finite() and joint.imag.contains(0)
    L = (p-l)*cdf(w)+joint.real
    return 2*L-p*p+D*(p/2-p*p)+E*p/2


# Only the proposal step uses floating point.
nodes, weights = roots_legendre(320)
nodes = -np.log((nodes+1)/2)
weights = weights/2


def propose(mid, bd, k):
    L = 1.5*np.exp(-nodes/2)
    G = 2.7*np.exp(-1.7*nodes)
    v = bd*np.sqrt(2*nodes)

    def cost(pair):
        z, h = pair
        q = z+h*L-k*G
        if bd > 0:
            angle = np.arcsin(np.clip(q/v, 0, 1))
            pos = (q*angle-v*(1-np.cos(angle)))*2/np.pi
        else:
            pos = np.maximum(0, q)
        return weights@pos-z*mid-h/3

    res = minimize(cost, [.05, .2], method="L-BFGS-B", bounds=[(-3, 3)]*2)
    return [arb(round(x*10000))/10000 for x in res.x]


@lru_cache(None)
def nodes_for(rate):
    # Linear hat weights for r exp(-r^2/2) dr.
    R = arb(rate)/1000
    out = []
    step = one/25
    for j in range(151):
        x = j*step
        mass = arb(0)
        if j > 0:
            mass += (cdf(x)-cdf(x-step))/(phi0*step)-(-x*x/2).exp()
        if j < 150:
            mass += (-x*x/2).exp()-(cdf(x+step)-cdf(x))/(phi0*step)
        assert mass > 0
        out.append((mass, x, 3*(-x*x/4).exp()/2, R*((1-R)*x*x/2).exp()))
    return out


def circle(q, v):
    if q <= -v:
        return arb(0)
    if q >= v:
        return q
    if q > -v and q < v:
        return (q*(-q/v).acos()+(v*v-q*q).sqrt())/arb.pi()
    return q.max(0)+v


def support(z, h, k, bd, ge, rate):
    R = arb(rate)/1000
    assert abs(z) <= 3 and abs(h) <= 3
    total = arb(0)
    for mass, rad, L, G in nodes_for(rate):
        q = (z+h*L-k*G).max(0)
        b = ge*(1-4*L/5)
        v = bd*rad
        total += mass*(q+circle(b-q, v)+circle(-b-q, v))
    error = (k*R*(R-1)+(abs(h)+ge)*3/4)/(8*25**2)
    return total+error+20*arb(-18).exp()


def test(lo, hi, outer, middle):
    B, G = terms(*outer)[-2:]
    H = terms(*middle)[-2]
    assert 0 < G < 2 and (H+B/2)/2 < arb(65)/100
    k = arb(outer[1]-middle[1])/50
    assert k > 0 and B < 1

    def head(j):
        return (constant(*middle, 2*j)+2*constant(*outer, 1000-j)+arb(outer[1])/50)

    worst = arb(-10)
    for i in range(9):
        d = arb(i)/10
        z, h = propose((lo+hi)/2000, float(B*d), float(k))
        m = (head(lo)-z*lo/1000).max(head(hi)-z*hi/1000)
        for j in range(6):
            e = arb(j)/40
            sup = arb(-10)
            for rate in range(2420, 3001, 58):
                sup = sup.max(support(z, h, k, B*d, G*e, rate))
            val = (m-h/3+abs(h)/10000+sup-B*d*d/2
                   -G*e*e+G*e/5000)
            worst = worst.max(val)
    # Interpolation in d and R, then translation of the receiver.
    worst += G/6400 + B/800 + k*4/(arb(242)/100)**2*(arb(58)/1000)**2/8
    worst += k*arb(66)/10000
    return (1-worst)/2


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    r = arb(899)/1000
    assert 3*r*r > arb(242)/100
    assert phi0*(2*(1-r)/(1+r)).sqrt()/20 < arb(66)/10000
    assert 1-(2*one/3+one/10000)**(2*one/3) > arb(235)/1000
    assert (one/3+one/10000)**(2*one/3) < arb(485)/1000
    assert arb(636)/10000 - arb(65)/100*(arb(69)/1000)**2 > arb(605)/10000
    for lo in range(235, 485, 10):
        params = ((80, 43), (252, 36)) if lo < 355 else ((110, 42), (252, 37))
        charge = test(lo, lo+10, *params)
        print(f"{lo}..{lo+10}  {charge}", flush=True)
        assert charge > arb(636)/10000


if __name__ == "__main__":
    main()
