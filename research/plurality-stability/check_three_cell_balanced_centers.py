"""Directed three-center exclusion. Run with the repository .venv and no -O."""
from functools import lru_cache

import numpy as np
from flint import acb, arb, ctx
from scipy.optimize import minimize
from scipy.special import ndtr, ndtri

ctx.prec = 112
one = arb(1)
root2 = arb(2).sqrt()
phi0 = 1 / (2 * arb.pi()).sqrt()
price = arb(41) / 100
scale = 100000  # horizontal coordinates
weight = 10**7  # costs and their slopes
radius = 36361  # I(1/3) rounded up in horizontal units
budget = arb(605) / 10000


def phi(x):
    return phi0 * (-x*x/2).exp()


def cdf(x):
    return (1 + (x/root2).erf())/2


def quantile(p):
    return root2 * (2*p-1).erfinv()


def up(x):
    return int(x.upper().ceil().unique_fmpz())


def prediction(r):
    # J_r(p,q) - price*q at the maximizing q, by Gaussian differentiation.
    z = quantile(one/3)
    level = quantile(price)
    w = (z - (1-r*r).sqrt()*level)/r
    q = cdf(w)

    def integrand(u, analytic):
        d = 1-u*u
        return (-(z*z+w*w-2*z*w*u)/(2*d)).exp() / (
            2*arb.pi()*d.sqrt(analytic=analytic))

    joint = acb.integral(integrand, 0, r)
    assert joint.real.is_finite() and joint.imag.contains(0)
    return (one/3-price)*q + joint.real


def lines():
    # Per-label costs A + B |m|^2, rounded upwards.
    out = []
    for mill in (0, 110, 140, 160, 190, 220, 256):
        t = arb(mill)/1000
        r = ((one*3/8-t)/(1-t)).sqrt()
        k = ((1-r*r).sqrt()/(2*r)
             * (quantile(price)**2/(2-4*r*r)).exp())
        c1 = 2*k*t+one/4
        c2 = (2*k*t**2-one/16).max(0)
        c3 = 2*k*t**3+one/64
        # Even j>=4 if the coefficient at j=2 is nonpositive.
        if mill <= 160:
            assert 2*k*t*t < one/16
        else:
            assert c2 > 2*k*t**4
        c3 = c3.max(c2)
        a = 2*prediction(r) + c2/18 + c3/6
        b = c1-c3
        aa, bb = up(weight*a), up(weight*b)
        assert 0 < aa < weight and 0 < bb < weight
        out.append((aa, bb))
    return out


def proposal(D, B, count):
    # Floating point only proposes a pair of rational prices.
    x = np.arange(-7, 7, .02)
    a = np.exp(D*x-D*D/2)-1
    w = .02*np.exp(-x*x/2)/np.sqrt(2*np.pi)
    p = count/3

    def obj(v):
        eta, h = v
        z = x-eta*a-h
        t = z/B
        prob = w*ndtr(t)
        return (prob@z + w@np.exp(-t*t/2)*B/np.sqrt(2*np.pi) + h*p,
                np.array([-prob@a, p-prob.sum()]))

    res = minimize(obj, [.4/D, ndtri(1-p)*B], method="BFGS", jac=True)
    return [arb(round(val*10000))/10000 for val in res.x]


@lru_cache(None)
def panels():
    # Exact masses and linear interpolation weights on [-9,9].
    out = []
    for j in range(-180, 180):
        x, y = arb(j)/20, arb(j+1)/20
        mass = cdf(y)-cdf(x)
        right = (phi(x)-phi(y)-x*mass)*20
        assert right > 0 and mass > right
        out.append(((x+y)/2, mass-right, right))
    return out


def support(hundred, tenth, count):
    D, B = arb(hundred)/100, arb(tenth)/10
    eta, h = proposal(hundred/100, tenth/10, count)
    assert 0 < eta < 4 and abs(h) < 4 and 0 < B < 4

    def positive_part(z):
        return z*cdf(z/B)+B*phi(z/B)

    # Outside the panels use |X| + 8 + 4 |Y|.
    total = h*count/3 + 2*phi(arb(9)) + 24*cdf(arb(-9))
    for x, left, right in panels():
        e = eta*(D*x-D*D/2).exp()
        base = x+eta-h-e
        disp = (1-D*e)/40
        total += left*positive_part(base-disp)+right*positive_part(base+disp)
    result = up(scale*total)
    assert 0 < result < scale
    return result


@lru_cache(None)
def circle():
    return np.array([up(arb(radius**2-y**2).sqrt())
                     for y in range(radius+1)], dtype=np.int64)


def caps(hi, y):
    if hi == 0:
        horizontal = np.full_like(y, 1600)
        return horizontal, horizontal
    if hi <= 65:
        # Cauchy with X projected off the centered likelihood ratio.
        t = (arb(hi)/100)**2
        gamma = up(scale*2*phi0*(1-t/t.expm1()))
        assert 0 < gamma < scale
        table = np.array([up(arb(gamma*(radius-j)).sqrt())
                          for j in range(radius+1)], dtype=np.int64)
        cap = np.minimum(circle()[y], table[y])
        return (cap, cap)
    result = []
    for count in (1, 2):
        cap = circle()[y]
        for tenth in (1, 4, 7, 10, 15, 20):
            val = support(hi, tenth, count)
            cap = np.minimum(cap, val-(tenth*y)//10)
        assert np.min(cap) >= 0
        result.append(cap)
    return result


def charges(hi, prices):
    # Magnitudes of vertical components are u+v, u, v by label closure.
    # Work in units of 1/100000. All cost numerators fit in int64.
    step = 100
    j, k = np.tril_indices(radius//step+1)
    take = step*(j+k) <= radius
    j, k = j[take], k[take]
    y = step*np.array([j+k, j, k], dtype=np.int64)
    yy = np.minimum(radius, y+np.array([[2], [1], [1]])*step)**2
    table = caps(hi, y)
    worst = 0
    for i in range(3):
        for sign in range(1 if hi <= 65 else 2):
            x = table[sign].copy()
            x[i] = table[1-sign][i]
            # One horizontal magnitude equals the sum of the others.
            u = np.minimum(x[i], x.sum(axis=0)-x[i])
            v = np.minimum(u, np.maximum(x[(i+1) % 3], x[(i+2) % 3]))
            squares = yy + np.minimum(x, u)**2
            total = yy.sum(axis=0)+u*u+v*v+(u-v)**2
            sep = np.full_like(squares, weight*scale**2)
            joint = np.full_like(total, 3*weight*scale**2)
            for a, b in prices:
                sep = np.minimum(sep, a*scale**2+b*squares)
                joint = np.minimum(joint, 3*a*scale**2+b*total)
            cost = np.minimum(joint, sep.sum(axis=0))
            worst = max(worst, int(cost.max()))
    return (one*4/3-2*price-arb(worst)/(weight*scale**2))*3/5


def packing(lo, n):
    d = arb(lo)/100
    # z/d in [0,1/2], or use the last right endpoint if z/d > 1/2.
    return arb(max(up(weight*((-4*(d*j/2000)**2/3).exp() +
                              (n-1)*(-4*(d*(1999-j)/2000)**2/3).exp()))
                   for j in range(1000)))/weight


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    assert phi(quantile(one/3)) < arb(radius)/scale
    assert (arb(601)/10000*(one/200/(1-(one*1000**2/899**2-1)*3/5)).exp()
            < budget)
    prices = lines()
    print("Cost coefficients in units of 1e-7", prices)
    worst_cost = min(3*a+b*9/(8*arb.pi()) for a, b in prices)
    universal = (one*4/3-2*price-worst_cost/weight)*3/5
    print("Single center", universal)
    singular = charges(0, prices)
    print("Small directional centroids", singular)
    assert singular > arb(607)/10000
    lo = 0
    for hi in (50, 65, 75, 85, 100, 115, 125, 135, 140, 145, 150,
               155, 160, 165, 170, 175, 180, 185, 190):
        q = charges(hi, prices)
        m2 = 2*q-budget*packing(lo, 2)
        m3 = 2*q+universal-budget*packing(lo, 3)
        print(f"{lo:3}..{hi:3}  charge {float(q):.7f}  "
              f"pair {float(m2):+.7f}  triple {float(m3):+.7f}", flush=True)
        if hi <= 155:
            assert m2 > one/1500
        else:
            assert m3 > one/1500
        lo = hi
    margin = 3*universal-budget*packing(lo, 3)
    assert margin > one/1500 and universal > arb(2081)/100000
    print("Separated triple margin", margin)


if __name__ == "__main__":
    verify()
