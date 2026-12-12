"""Directed priced triple test. Run with the repository .venv and no -O.

With --generate HiGHS proposes interval splits and nonnegative rays.
Replay rebuilds all coefficients and checks the full rate and moment cover.
"""
import argparse
from fractions import Fraction as f
from functools import lru_cache
import json
from pathlib import Path

from flint import arb
import numpy as np
from scipy.optimize import linprog
from scipy.special import roots_legendre

from check_three_cell_balanced_centers import one, cdf, phi0
from check_three_cell_posterior_rank import (
    PROBES, common_rows, jet, p, q, y, z, A, u, terms, separation,
)
from check_three_cell_predictor_masses import circle


RECEIPT = Path(__file__).with_name('three_cell_priced_junction_rank.json')
RADIUS = one/20
SCALE = 2**40
N = 480
d = [18, 19, 20]
PROBE_PAIRS = PROBES + [(0,0), (-5,0), (-10,0), (0,1), (3,2), (-2,-2),
                        (-5,1), (-6,1), (-5,2), (-6,2), (-7,2), (-8,2),
                        (-4,-2), (-3,-1), (-1,0), (-2,0), (-3,0)]
PRICES = tuple((t,l) for t in (0,75,105,135,180,210,239,248,252,257,270)
               for l in range(31,50,2) if (t,l) != (210,35))
pi = arb.pi()


def number(x):
    return arb(x.numerator)/x.denominator


def upward(x):
    return f(int((x.upper()*10**7).ceil().unique_fmpz()), 10**7)


def parameters(left, right):
    assert f(899,1000) <= left < right <= 1

    def g(t):
        return ((1-t)/2).acos()**2

    def G(t):
        return (g(t)-g(arb(0)))/t if t > 0 else 2*pi/(3*arb(3).sqrt())

    l, h = number(left), number(right)
    # Work in t=1-r and remove the simple zero of the two-step slack.
    w, floor_cost, span = arb(0), arb(0), arb(0)
    for i in range(512):
        v = (1-h)+(h-l)*i/512
        t = (1-h)+(h-l)*(i+1)/512
        theta = (1-t).acos()
        sub = 2*theta**2/t+2*G(t)-2*(2-t)*G(2*v*(2-v))
        w = w.max(3*(1-v)**2*sub/(4*pi**2*(2-t)))
        # N_T at left rate (monotone). Lower bound the binary penalty.
        nt = 2*one/3-3*((pi-theta)**2-g(t))/(4*pi**2)
        phi = arb(0) if right == 1 and i == 0 else (1-v).acos()
        floor_cost = floor_cost.max(nt-phi/pi-v/6)
        span = span.max(3*(nt-phi/pi*(-arb(".431")**2/(2-t)).exp())/2-v/3)

    assert 1-cdf(arb(".431")) < one/3
    assert span < one/10 and floor_cost < one/20
    # Simultaneous predictor-mass shift and localization.
    slack = w*(RADIUS**2/(2-(1/l**2-1))).exp()
    tv = phi0*(2*(1-l)/(1+l)).sqrt()*RADIUS
    threshold = 1-2*(slack+18*one/100*tv)
    return (1-2*upward((1-threshold)/2), upward(floor_cost)+f(1,2500),
            upward(span)+f(1,1250))


@lru_cache(None)
def mesh():
    step = arb(6)/N
    out = []
    for j in range(N+1):
        x = j*step
        mass = arb(0)
        if j > 0:
            mass += (cdf(x)-cdf(x-step))/(phi0*step)-(-x*x/2).exp()
        if j < N:
            mass += (cdf(x)-cdf(x+step))/(phi0*step)+(-x*x/2).exp()
        assert mass > 0
        out.append((x, mass, 3*one/2*(-x*x/4).exp()))
    return out


def prices(left, right, floor, span):
    t, w = roots_legendre(240)
    t = -np.log((1+t)/2)
    L = 1.5*np.exp(-.5*t)
    R = np.sqrt(2*t)
    rate = 3*float((left+right)/2)**2
    P = rate*np.exp(-(rate-1)*t)
    a, b = np.repeat(np.array(PROBE_PAIRS), 3, axis=0).T/5
    targets = np.tile([1/3-float(floor), 1/3, 1/3+2*float(span)/3], len(a)//3)
    amt = a[:,None]+b[:,None]*P
    lo = np.full(len(a), -90.)
    hi = -lo
    for _ in range(26):
        h = (lo+hi)/2
        fractions = np.arccos(np.clip(-(amt+h[:,None]*L)/R,-1,1))/np.pi
        big = fractions @ (w*L/2) > targets
        hi = np.where(big, h, hi)
        lo = np.where(big, lo, h)
    return [int(round(v*100000)) for v in h]


def base_rows(left, right, span, hs):
    yield from common_rows([])
    assert len(hs) == 3*len(PROBE_PAIRS)
    lo, hi = 3*number(left)**2, 3*number(right)**2
    assert lo > 2 and hi <= 3
    grid = []
    for rate in (lo, hi):
        grid.append((rate, [rate*((1-rate)*x*x/2).exp() for x,_,_ in mesh()]))
    for j, num in enumerate(hs):
        assert type(num) is int and abs(num) <= 100*100000
        a, b = [arb(v)/5 for v in PROBE_PAIRS[j//3]]
        h = arb(num)/100000
        bound = arb(0)
        for rate, P in grid:
            val = sum(mass*circle(a+b*pj+h*lv, x)
                      for (x,mass,lv),pj in zip(mesh(),P))
            bound = bound.max(val)
        bound += (abs(b)*hi*(hi-1)+abs(h)*arb(3)/4)*(arb(6)/N)**2/8
        bound += (abs(a)+7)*arb(-18).exp()
        bound += abs(b)*(-18*lo).exp()+abs(h)*arb(-27).exp()
        bound += abs(b)*((hi-lo)/lo)**2/2
        for i in range(3):
            yield {p[i]:a,u[i]:b,A[i]:one,d[i]:h},bound
    for i in d:
        for j in d:
            if i != j:
                yield {i:one,j:-one},number(span)
    for sign in (-one,one):
        yield {j:sign for j in d},sign


@lru_cache(None)
def lines(lo, hi):
    idx = round((lo+hi)*100)
    low, high = number(lo), number(hi)
    out = []
    for t0,l0 in PRICES:
        *_, D,E,B,C = terms(t0,l0)
        t = arb(t0)/1000
        k2 = C+1+D
        assert k2*t*t < one/9 or D > k2*t**4
        assert 31 <= l0 <= 49
        center,F,Fp = jet(t0,l0,idx)
        slope = Fp+C*(low+high-2*center)
        intercept = F-Fp*center+C*(center**2-low*high)
        out.append((slope,arb(l0)/50,B,intercept))
    return out


def costs(box, threshold):
    yield {i:-one for i in q}, -number(threshold)
    for i in range(3):
        lo,hi = map(number,box[y[i]])
        for slope,price,B,intercept in lines(*box[p[i]]):
            yield {q[i]:one,p[i]:-slope,u[i]:-price,y[i]:-B*(lo+hi),
                   z[i]:-201*B/200}, intercept-B*lo*hi+201*B/3000**2


def solve(box, rows):
    M = np.zeros((len(rows),21))
    rhs = np.zeros(len(rows))
    for j,(row,r) in enumerate(rows):
        rhs[j] = float(r)
        for i,c in row.items():
            M[j,i] = float(c)
    objective = np.zeros(21)
    objective[q] = -1
    sol = linprog(objective,M[1:],rhs[1:],bounds=box)
    if sol.success:
        ray = [[0,SCALE]]+[[j+1,int(round(m*SCALE))]
               for j,m in enumerate(-sol.ineqlin.marginals) if round(m*SCALE)>0]
    else:
        sol = linprog(np.r_[np.zeros(21),1],np.c_[M,-np.ones(len(rows))],
                      rhs,bounds=box+[(None,None)])
        if not sol.success:
            raise RuntimeError(sol.message)
        ray = [[j,int(round(m*SCALE))] for j,m in enumerate(-sol.ineqlin.marginals)
               if round(m*SCALE)>0]
    if separation(box,rows,ray)>0:
        return ray
    def error(i):
        lo,hi = map(float,box[i])
        if i in p:
            return (hi-lo)**2
        return 2.4*(sol.x[i]-lo)*(hi-sol.x[i])
    return max(p+y,key=error)


def check(left, right, data, generate):
    target, floor, span = parameters(left, right)
    low, high = f(1,3)-floor, f(1,3)+2*span/3
    assert 1-(1-number(low))**(2*one/3) > arb(".195")
    assert number(high)**(2*one/3) < arb(".54")
    assert one/3+2*(number(span)-one/1250)/3 < arb(".391")
    root = [(f(195,1000),f(54,100))]*3+[(f(0),f(1))]*3
    root += [(f(0),f(2,5))]*2+[(f(0),f(1,5))]
    root += [(f(0),f(1))]*6+[(f(-10),f(10))]*3+[(low,high)]*3
    if generate:
        data["h"] = prices(left,right,floor,span)
        data["tree"] = []
    rows = list(base_rows(left,right,span,data["h"]))
    steps = data["tree"]
    stack = [(0,root)]
    idx = leaves = 0
    margin = one
    while stack:
        depth,box = stack.pop()
        current = list(costs(box,target))+rows
        if generate:
            if depth >= 36 or idx >= 4000:
                raise RuntimeError((left,right,depth,idx,target))
            steps.append(solve(box,current))
        step = steps[idx]
        idx += 1
        if type(step) is list:
            gap = separation(box,current,step)
            assert gap>0, (idx,gap)
            leaves += 1
            margin = margin.min(gap)
            continue
        assert type(step) is int and step in p+y
        lo,hi = box[step]
        mid = (lo+hi)/2
        for pair in ((lo,mid),(mid,hi)):
            child = box.copy()
            child[step] = pair
            stack.append((depth+1,child))
    assert idx == len(steps) == 2*leaves-1
    print(left,right,"floor",float(low),"target",float(target),
          "leaves",leaves,"margin",margin.lower(),flush=True)
    return leaves


def verify(gen=False):
    if not __debug__:
        raise RuntimeError("Run without -O")
    assert 2*phi0*(-one/2).exp()*(2*one/25)**2/8 < one/2500
    assert arb(6).sqrt()*(2*one/25)**2/48 < one/3000
    assert phi0 < 2*one/5 and (1/arb(".899")**2-1).sqrt() < one/2
    bill = (arb("-.07")**2/(-2)).exp()*(arb(".218")/1250-4*one/(5*3*25**3))
    assert 384*bill > arb(".0601")
    if gen:
        cuts = [8990,9005,9020,9040,9060,9080,9110,9140,9190,9240,9290,9350,9420,9500,9600,9720,9860,10000]
        data = [{"ends":[a,b]} for a,b in zip(cuts,cuts[1:])]
    else:
        data = json.loads(RECEIPT.read_text())
    total, previous = 0, 8990
    for slab in data:
        a,b = slab["ends"]
        assert type(a) is int and type(b) is int and a == previous
        total += check(f(a,10000), f(b,10000), slab, gen)
        previous = b
    assert previous == 10000
    print("PRJ",len(data),"rate bands,",total,"leaves")
    if gen:
        RECEIPT.write_text(json.dumps(data,separators=(",",":"))+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate",action="store_true",
                        help="replace the integer receipt only after verification")
    verify(parser.parse_args().generate)
