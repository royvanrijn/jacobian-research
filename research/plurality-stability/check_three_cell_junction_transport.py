"""Short pair check and concentration of fast receivers. Run without -O."""
import argparse
import json
from pathlib import Path

from check_three_cell_priced_junction_rank import (
    arb, base_rows, f, lines, number, one, p, phi0, pi, prices, q,
    separation, solve, terms, u, y, z,
)
import check_three_cell_posterior_rank as pm

RECEIPT = Path(__file__).with_name("three_cell_junction_transport.json")
LEFT, RIGHT = f(124,125), f(1)
FLOOR, SPAN = f(22,1000), f(435,10000)
SLOPE = f(102,10000)


def constants():
    # Receiver bounds in the two applications of the short pair test.
    cut = arb(181)/10000
    rate = number(LEFT)
    assert (1+one/64)*rate**2 < 1
    for radius, lam in [(one/200, one/8), (one/10, cut)]:
        tv = phi0 * radius * lam / arb(2).sqrt()
        upper = arb(".0601")*(radius**2/(2-lam**2)).exp()
        assert tv < arb(".0066") and upper < arb(".0605")
        assert 1-2*(upper+arb(".18")*tv) > arb(".8787")

    assert 1/(2*pi) < arb(".16")
    span = 3*(3*one/2 - (-arb(".431")**2/(1+rate)).exp())/(2*pi)
    assert span < arb(".288")
    for lam in (cut, one/8):
        dist = one/(100*lam)
        drift = phi0*(-one/2).exp()*dist**2/4
        assert arb(".16")*lam + drift < number(FLOOR)
        assert arb(".288")*lam + 2*drift < number(SPAN)
        third = phi0*(1+4*(-3*one/2).exp())
        assert third*dist**2/24 < number(SLOPE)

    # Faster points consume enough budget that they must be close together.
    assert (arb(".06461")*arb(".4")).sqrt() < arb(".161")
    B = max(terms(*pair)[-2].upper() for pair in pm.PRICES)
    assert B < arb("1.187")
    slow = arb(".06")
    charge = arb(".060812")-B*(arb(".322")*slow+slow**2)
    assert charge > arb(".0336")
    dist = arb(8)/5
    def density(t):
        return (-t*t).exp()
    factor = max((density(dist*i/2000)+density(dist*(1999-i)/2000)).upper()
                 for i in range(1000))
    assert factor*arb(".0605") < 2*arb(".0336")
    travel = (dist+2*(-one).exp()*(dist.sqrt()-1)/slow
              + arb(".192")*cut/number(SLOPE))
    assert travel < arb("5.2")
    assert factor*arb(".0605") < arb(".06668")
    assert one/200+arb("5.2")*cut < one/10
    print("fast charge", charge, "pair cap", factor*arb(".0605"),
          "travel in noise units", travel)


def costs(box):
    yield {i:-one for i in q}, -arb(".8787")
    for i in range(3):
        lo,hi = map(number,box[y[i]])
        for slope,price,B,intercept in lines(*box[p[i]]):
            yield {q[i]:one,p[i]:-slope,u[i]:-price,y[i]:-B*(lo+hi),
                   z[i]:-109*B/100}, intercept-B*lo*hi+109*B*number(SLOPE)**2/9


def check(generate):
    data = {"h":prices(LEFT, RIGHT, FLOOR, SPAN),"tree":[]} if generate else json.loads(RECEIPT.read_text())
    low, high = f(1,3)-FLOOR, f(1,3)+2*SPAN/3
    assert 1-(1-number(low))**(2*one/3) > arb(".195")
    assert number(high)**(2*one/3) < arb(".54")
    root = [(f(195,1000),f(54,100))]*3+[(f(0),f(1))]*3
    root += [(f(0),f(2,5))]*2+[(f(0),f(1,5))]
    root += [(f(0),f(1))]*6+[(f(-10),f(10))]*3+[(low,high)]*3
    rows = list(base_rows(LEFT, RIGHT, SPAN, data["h"]))
    steps = data["tree"]
    stack = [(0,root)]
    idx = leaves = 0
    margin = one
    while stack:
        depth,box = stack.pop()
        current = list(costs(box))+rows
        if generate:
            if depth >= 36 or idx >= 4000:
                raise RuntimeError((depth,idx))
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
    print("short pair",leaves,"leaves",margin.lower(),flush=True)
    if generate:
        RECEIPT.write_text(json.dumps(data,separators=(",",":"))+"\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--generate", action="store_true")
    constants()
    check(args.parse_args().generate)
