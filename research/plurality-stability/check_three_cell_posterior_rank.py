"""Directed exclusion of a common posterior null direction, PM8–PM12.

Default replay uses only integer witnesses and recomputed Arb bounds.
With --generate, numerical solvers propose prices, multipliers and splits.
"""
import argparse
from fractions import Fraction as f
from functools import lru_cache
import json
from pathlib import Path

from flint import acb, arb
import numpy as np
from scipy.optimize import linprog
from scipy.special import roots_legendre

from check_three_cell_balanced_centers import one, phi0, quantile, cdf
from check_three_cell_predictor_masses import circle


# Prices in fifths for the ordinary and predictor masses.
RECEIPT = Path(__file__).with_name('three_cell_posterior_rank.json')
PROBES = [(-4,-4), (-40,-4), (-20,-1), (10,0),
          (-4,1), (-3,1), (-1,1), (-10,1),
          (-4,2), (-3,2), (-2,2), (-1,2), (0,2), (1,2), (-10,2),
          (4,3), (5,3), (10,3), (10,4), (20,5), (40,10)]
WIDTHS, RATES, PANELS = 15, 6, 180
PRICES = tuple((t, l) for t in (0,105,190,235,252,270)
               for l in range(31,50,3))
p, u, y, z, A, q = np.arange(18).reshape(6,3).tolist()


def density(rate, t):
    return rate*((1-rate)*t).exp()


@lru_cache(None)
def mesh():
    # Integrate linear chords against r exp(-r^2/2) dr.
    step = arb(6)/PANELS
    data = []
    for j in range(PANELS+1):
        x = j*step
        mass = arb(0)
        if j > 0:
            mass += (cdf(x)-cdf(x-step))/(phi0*step)-(-x*x/2).exp()
        if j < PANELS:
            mass += (-x*x/2).exp()-(cdf(x+step)-cdf(x))/(phi0*step)
        assert mass > 0
        data.append((x, mass))
    return data


@lru_cache(None)
def slopes(which, j):
    if which == 'nu':
        v = (15*one/16 + 9*one*j/(16*WIDTHS))
    else:
        v = (arb(242)+arb(58)*j/RATES)/100
    return v, [density(v, x*x/2) for x, _ in mesh()]


def proposed_prices(nu, rate):
    t, w = roots_legendre(120)
    w = w/2
    t = -np.log((1+t)/2)
    L = nu*np.exp(-(nu-1)*t)
    P = rate*np.exp(-(rate-1)*t)
    r = np.sqrt(2*t)
    a, b = np.array(PROBES).T/5
    prices = a[:, None]+b[:, None]*P
    lo = np.full(len(a), -60.)
    hi = -lo
    for _ in range(23):
        h = (lo+hi)/2
        fractions = np.arccos(np.clip(-(prices+h[:, None]*L)/r, -1, 1))/np.pi
        big = fractions @ (w*L) > 1/3
        hi = np.where(big, h, hi)
        lo = np.where(big, lo, h)
    return [int(round(v*10000)) for v in h]


def supports(prices, generate):
    # Both endpoints of each width panel use the same h at a rate vertex.
    bounds = [arb(-1000) for _ in PROBES]
    for j in range(RATES+1):
        rate, P = slopes('J', j)
        for i in range(WIDTHS):
            v0, L0 = slopes('nu', i)
            v1, L1 = slopes('nu', i+1)
            if generate:
                prices.append(proposed_prices(float((v0+v1)/2), float(rate)))
            values = prices[j*WIDTHS+i]
            assert len(values) == len(PROBES) and all(type(v) is int for v in values)
            hs = [arb(v)/10000 for v in values]
            for idx, ((a0,b0), h) in enumerate(zip(PROBES, hs)):
                a, b = arb(a0)/5, arb(b0)/5
                assert abs(h) <= 61
                integral = arb(0)
                for L in (L0,L1):
                    val = sum(mass*circle(a+b*pj+h*lv, x)
                              for (x,mass), pj, lv in zip(mesh(),P,L))
                    integral = integral.max(val)
                # Radial second derivatives on [0,6], then the radial tail.
                radial = (abs(b)*rate*(rate-1)+abs(h)*arb(3)/4)
                error = radial*(arb(6)/PANELS)**2/8
                error += (abs(a)+7)*arb(-18).exp()
                error += abs(b)*(-18*rate).exp()+abs(h)*(-18*v0).exp()
                # Interpolate the original mass expression, before pricing.
                error += abs(h)*((v1-v0)/v0)**2/2
                error += abs(b)*(arb(58)/(242*RATES))**2/2
                upper = integral+error-h/3+abs(h)/10000
                bounds[idx] = bounds[idx].max(upper)
    return [(arb(a)/5, arb(b)/5, cap) for (a,b), cap in zip(PROBES,bounds)]


@lru_cache(None)
def terms(t0, l0):
    t, l = arb(t0)/1000, arb(l0)/100
    assert 0 <= t < one/3 and arb(249)/1000 < l < arb(581)/1000
    r = ((one/3-t)/(1-t)).sqrt()
    level = quantile(l)
    twice_k = ((1-r*r).sqrt()/r * (level**2/(2-4*r*r)).exp())
    D = (twice_k*t**2-one/9).max(0)
    E = (twice_k*t**3+one/27).max(D)
    B = twice_k*t+one/3-E
    assert 0 < B < 2 and E < 1 and twice_k-1-D > 0
    return r, l, level, D, E, B, twice_k-1-D


@lru_cache(None)
def jet(t0, l0, idx):
    r, l, level, D, E, B, C = terms(t0,l0)
    center = arb(idx)/200
    zn = quantile(center)
    w = (zn-(1-r*r).sqrt()*level)/r

    def derivative(v, analytic):
        d = 1-v*v
        return (-(zn*zn+w*w-2*zn*w*v)/(2*d)).exp() / (
            2*arb.pi()*d.sqrt(analytic=analytic))

    joint = acb.integral(derivative, 0, r)
    assert joint.real.is_finite() and joint.imag.contains(0)
    L = (center-l)*cdf(w)+joint.real
    F = 2*L-(1+D)*center**2+(D+E)*center/2
    Fp = 2*cdf(((1-r*r).sqrt()*zn-level)/r)-2*(1+D)*center+(D+E)/2
    return center, F, Fp


def common_rows(caps):
    k = arb(6461)/100000
    for nu in (arb(15)/16, arb(3)/2):
        assert phi0*(1-(2*nu-1)**(3*one/2)/nu**3) < k
    for i in range(3):
        for a,b,cap in caps:
            yield {p[i]:a,u[i]:b,A[i]:one},cap
        for v in (one/5,one/2,one,2*one,5*one):
            yield {z[i]:one,z[(i+1)%3]:-1-v,z[(i+2)%3]:-1-1/v},arb(0)
        for j in range(11):
            v = arb(j)/10
            yield {z[i]:one,y[i]:2*v*k,A[i]:-k*(1+v*v)},arb(0)
        yield {y[i]:one,A[i]:-one}, arb(0)
    yield {y[2]:one,y[1]:-one}, arb(0)
    for sign in (-one,one):
        for group in (p,u):
            yield {i:sign for i in group},sign
        yield {y[0]:sign,y[1]:-sign,y[2]:-sign},arb(0)


@lru_cache(None)
def cost_lines(lo, hi):
    target = round((lo+hi)*100)
    low, high = arb(lo.numerator)/lo.denominator, arb(hi.numerator)/hi.denominator
    out = []
    for t0,l0 in PRICES:
        *_, B,C = terms(t0,l0)
        center,F,Fp = jet(t0,l0,target)
        slope = Fp+C*(low+high-2*center)
        intercept = F-Fp*center+C*(center**2-low*high)
        out.append((slope,arb(l0)/50,B,intercept))
    return out


def rows_for(box, approximate):
    # The exact null test uses PM7. For near-null reserve the Young error.
    mult, extra, cut = (11*one/10, 11*one/10000, 8760) if approximate else (one, arb(0), 8746)
    yield {i:-one for i in q}, -arb(cut)/10000
    for i in range(3):
        low, high = [arb(x.numerator)/x.denominator for x in box[y[i]]]
        for slope, price, B, intercept in cost_lines(*box[p[i]]):
            yield {q[i]:one,p[i]:-slope,u[i]:-price,y[i]:-B*(low+high),
                   z[i]:-mult*B}, intercept-B*low*high+extra*B


def propose_ray(box, rows):
    M = np.zeros((len(rows),19))
    rhs = np.zeros(len(rows))
    for j,(row,r) in enumerate(rows):
        rhs[j] = float(r)
        for i,c in row.items():
            M[j,i] = float(c)
    M[:,-1] = -1
    bounds = [(float(a),float(b)) for a,b in box]+[(None,None)]
    solution = linprog(np.r_[np.zeros(18),1], M, rhs, bounds=bounds, method='highs')
    if not solution.success:
        return None, None
    ray = [[j, int(round(m*2**40))] for j,m in enumerate(-solution.ineqlin.marginals)
           if m > 0 and round(m*2**40) > 0]
    return ray, solution.x


def separation(box, rows, ray):
    gap = arb(0)
    v = [arb(0) for _ in box]
    for j,num in ray:
        assert type(j) is int and 0 <= j < len(rows)
        assert type(num) is int and num > 0
        row,r = rows[j]
        w = arb(num)/2**40
        gap -= w*r
        for i,c in row.items():
            v[i] += w*c
    for c,(lo,hi) in zip(v,box):
        gap += (c*lo.numerator/lo.denominator).min(c*hi.numerator/hi.denominator)
    return gap


def propose_step(box, rows):
    ray, x = propose_ray(box, rows)
    if ray and separation(box, rows, ray) > 0:
        return ray

    def error(i):
        lo,hi = map(float,box[i])
        if i in p or x is None:
            return (hi-lo)**2
        return 2.4*(x[i]-lo)*(hi-x[i])

    return max(p+y,key=error)


def verify_tree(base, steps, approximate, generate):
    root = [(f(235,1000),f(485,1000))]*3+[(f(0),f(1))]*3
    root += [(f(0),f(2,5))]*2+[(f(0),f(1,5))]
    root += [(f(0),f(1))]*6+[(f(-10),f(10))]*3
    stack = [root]
    leaves = idx = 0
    margin = one
    while stack:
        box = stack.pop()
        rows = base+list(rows_for(box, approximate))
        if generate:
            if idx >= 4000:
                raise RuntimeError("Incomplete search")
            steps.append(propose_step(box, rows))
        step = steps[idx]
        idx += 1
        if type(step) is list:
            gap = separation(box, rows, step)
            assert gap > 0, (idx, gap)
            leaves += 1
            margin = margin.min(gap)
            continue
        assert type(step) is int and step in p+y
        lo,hi = box[step]
        mid = (lo+hi)/2
        for pair in ((lo,mid),(mid,hi)):
            child = box.copy()
            child[step] = pair
            stack.append(child)
    assert idx == len(steps) == 2*leaves-1
    print("PM12" if approximate else "PM7", "terminal boxes", leaves,
          "minimum directed separation", margin)


def verify(generate=False):
    if not __debug__:
        raise RuntimeError("Run without -O")
    data = {"prices": [], "PM7": [], "PM12": []} if generate else json.loads(RECEIPT.read_text())
    caps = supports(data["prices"], generate)
    assert len(data["prices"]) == WIDTHS*(RATES+1)
    base = list(common_rows(caps))
    verify_tree(base, data["PM7"], False, generate)
    verify_tree(base, data["PM12"], True, generate)
    if generate:
        RECEIPT.write_text(json.dumps(data, separators=(",",":"))+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true", help="replace the integer receipt after verification")
    verify(parser.parse_args().generate)
