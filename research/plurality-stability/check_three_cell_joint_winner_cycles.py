"""Replay the complete two-annulus winner screen and its continuous neighborhoods."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial
from pathlib import Path
import json
import lzma

from flint import arb, arb_mat, ctx


LABEL_PERMUTATIONS = tuple(permutations(range(3)))
RATE_CASES = {"0.90": 24, "0.95": 48}


def orbit(labels):
    return {
        tuple(order[labels[6 * row + (rotation + flip * k) % 6]]
              for row in range(2) for k in range(6))
        for order in LABEL_PERMUTATIONS
        for rotation in range(6)
        for flip in (-1, 1)
    }


def all_representatives():
    panels = frozenset(range(12))
    todo = set()
    for first in combinations(panels, 4):
        remaining = panels.difference(first)
        for second in combinations(remaining, 4):
            todo.add(tuple(0 if k in first else 1 if k in second else 2
                           for k in range(12)))
    reps = set()
    while todo:
        equivalents = orbit(todo.pop())
        todo.difference_update(equivalents)
        reps.add(min(equivalents))
    return reps


def analytic_controls():
    simplex = (0, 0, 1, 1, 2, 2) * 2
    alternating = (0, 1, 2, 0, 1, 2) * 2
    return min(orbit(simplex)), min(orbit(alternating))


def check_neighborhood_constants():
    band_right = arb(951)/1000
    sigma = (1-band_right**2).sqrt()
    ball = arb(1)/2000
    radius = arb(17)/5
    inner_cut = (2*arb(2).log()).sqrt()
    delta = arb(1)/3_000_000_000
    rate_step = arb(1)/50_000

    min_radial = inner_cut/40
    min_angular_distance = min_radial * (arb.pi()/120).sin()
    assert min(min_radial, (radius-inner_cut)/40, min_angular_distance) > ball
    assert min(arb(3)/5000, (arb.pi()/600).sin()/8) > ball
    assert ball**2 / 2 * (-(radius+ball)**2/2).exp() > delta

    score_derivative = band_right/sigma * (2/arb.pi()).sqrt()
    rate_derivative = radius/sigma * (2/arb.pi()).sqrt() + 4*band_right/sigma**2 / arb(1).exp()
    mehler_sup = (radius**2/2).exp()/sigma**2
    charge = 2*score_derivative*ball+2*rate_derivative*rate_step+4*mehler_sup*delta
    assert charge < arb(1)/200

    band_left = arb(899)/1000
    d_max = 1-band_left**2
    radial_mass = (-arb(1)/32).exp()-(-arb(1)/8).exp()
    # Angular coefficient, Gaussian prefactor and radial mass on [1/4, 1/2].
    assert band_left/(16*d_max) > arb(1)/4
    assert band_right/(4*sigma**2) < arb(5)/2
    assert band_right**2/(4*sigma**2) < arb(5)/2
    assert radial_mass > arb(1)/12
    assert 9/(4*arb.pi()**2) > arb(1)/5
    assert (-arb(5)).exp()/2880 > arb(1)/500_000 > 2*delta


def angular_moment_tables(degree):
    """Normalized integrals of powers of cosine and sine on six wedges."""
    roots_real = [arb(1), arb(1)/2, -arb(1)/2, arb(-1), -arb(1)/2, arb(1)/2]
    h = arb(3).sqrt()/2
    roots_imag = [arb(0), h, h, arb(0), -h, -h]
    tau = 2*arb.pi()
    sectors = []
    for sector in range(6):
        exponent = {}
        for m in range(-degree,degree+1):
            if m:
                lo, hi = (m*sector)%6, (m*(sector+1))%6
                real = (roots_imag[hi]-roots_imag[lo])/(tau*m)
                imag = (roots_real[lo]-roots_real[hi])/(tau*m)
            else:
                real,imag = arb(1)/6,arb(0)
            exponent[m]=(real,imag,-real,-imag)
        sectors.append(exponent)
    moment = [dict() for _ in sectors]
    for total in range(degree+1):
        for a in range(total+1):
            b=total-a
            weighted=[0]*(total+1)
            for i in range(a+1):
                for j in range(b+1):
                    weighted[i+j]+=comb(a,i)*comb(b,j)*(-1)**j
            for sector, table in enumerate(sectors):
                moment[sector][a,b]=sum(c*table[total-2*i][b%4]
                                         for i,c in enumerate(weighted))/2**total
    return moment


def directed_panel_head(degree):
    size=degree+1
    log2=arb(2).log()
    mass=[[],[]]
    for total in range(size):
        k=arb(total)/2
        scale=arb(2)**k
        tail=log2.gamma_upper(k+1)
        mass[0].append(scale*((k+1).gamma()-tail))
        mass[1].append(scale*tail)
    hermite=arb_mat(size,size)
    for n in range(size):
        for j in range(n//2+1):
            k=n-2*j
            hermite[n,k]=(-1)**j*arb(factorial(n)).sqrt()/(2**j*factorial(j)*factorial(k))
    tbl=angular_moment_tables(degree)
    terms=tuple((a,b) for a in range(size) for b in range(size-a))
    panels=[]
    for row in mass:
        for moments in tbl:
            mono=arb_mat(size,size)
            for a,b in terms:
                mono[a,b]=row[a+b]*moments[a,b]
            head=hermite*mono*hermite.transpose()
            if not head[0,0].contains(arb(1)/12):
                raise ValueError("A panel did not have the prescribed Gaussian mass")
            panels.append(tuple(head[a,b] for a,b in terms))
    return terms,panels


def probes():
    cuts=(arb(0),(2*arb(2).log()).sqrt(),arb(17)/5)
    fractions=tuple(arb(n)/40 for n in (1,6,20,34,39))
    out=[]
    for lo,hi in zip(cuts[:-1],cuts[1:],strict=True):
        for k in range(6):
            for m in fractions:
                r=lo+(hi-lo)*m
                for n in fractions:
                    t=arb.pi()/3*(k+n)
                    out.append((r*t.cos(),r*t.sin()))
    for r, angle in ((arb(3)/2500, arb.pi()/2), (arb(1)/8, 401*arb.pi()/600)):
        out.append((r*angle.cos(), r*angle.sin()))
    return out


def hermites(degree,x):
    seq=[arb(1),x]
    for n in range(1,degree):
        seq.append((x*seq[n]-arb(n).sqrt()*seq[n-1])/arb(n+1).sqrt())
    return seq


def mehler(rate,x,y):
    norm=sum(a*a+b*b for a,b in zip(x,y,strict=True))
    cross=sum(a*b for a,b in zip(x,y,strict=True))
    return ((rate*cross-rate**2*norm/2)/(1-rate**2)).exp()/(1-rate**2)


def replay(record):
    if RATE_CASES.get(record["rate"]) != record["degree"]:
        raise ValueError("This receipt uses the prescribed rate and degree pairs")
    rate=Fraction(record["rate"])
    degree=record["degree"]
    rate=arb(rate.numerator)/rate.denominator
    terms,panels=directed_panel_head(degree)
    points=probes()
    point_panels = tuple(index // 25 for index in range(300)) + (1, 2)

    @lru_cache(maxsize=None)
    def frame(i):
        x,y=points[i]
        p,q=hermites(degree,x),hermites(degree,y)
        return tuple(rate**(a+b)*p[a]*q[b] for a,b in terms)


    @lru_cache(maxsize=None)
    def tail(x,y):
        change=tuple(a-b for a,b in zip(frame(x),frame(y),strict=True))
        positive=(mehler(rate**2,points[x],points[x])+mehler(rate**2,points[y],points[y])
                  -2*mehler(rate**2,points[x],points[y])-sum(v*v for v in change))
        return change,max(arb(0),positive.upper()).sqrt().upper()

    # Each retained exact witness excludes the full rotation, reflection and relabeling orbit.
    seen=set()
    covered=set()
    worst=arb(1)
    for w in record["witnesses"]:
        labels=tuple(w["labels"])
        i,j,x,y=(w[tag] for tag in ("i","j","x","y"))
        expected=(0,)*4+(1,)*4+(2,)*4
        if tuple(sorted(labels)) != expected or labels in seen or i==j:
            raise ValueError("An exact test needs a distinct balanced coloring and a nontrivial contrast")
        if not (0 <= x < len(points) and 0 <= y < len(points)
                and labels[point_panels[x]] == i and labels[point_panels[y]] == j):
            raise ValueError("A witness must use strict interior probe locations of its two labels")
        seen.add(labels)
        covered.add(min(orbit(labels)))
        coeff=[0]*len(terms)
        for k,l in enumerate(labels):
            a=(l==j)-(l==i)
            if a:
                coeff=[v+a*m for v,m in zip(coeff,panels[k],strict=True)]
        s2=sum(v*v for v in coeff)
        norm=max(arb(0),(arb(2)/3-s2).upper()).sqrt().upper()
        delta,theta=tail(x,y)
        margin=sum(a*b for a,b in zip(delta,coeff,strict=True))-norm*theta
        if not margin > arb(1)/200:
            raise ValueError(f"Undirected cycle at {labels}: {margin}")
        worst=min(worst,margin.lower())
    return len(seen),covered,worst


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path, nargs="?",
                        default=Path(__file__).with_name(
                            "three_cell_joint_winner_cycles_verification.json.xz"))
    args=parser.parse_args()
    ctx.prec=256
    check_neighborhood_constants()
    if args.receipt.suffix == ".xz":
        with lzma.open(args.receipt, "rt") as receipt:
            payload = receipt.read()
    else:
        payload = args.receipt.read_text()
    cases = json.loads(payload)["cases"]
    if {r["rate"] for r in cases} != RATE_CASES.keys() or len(cases) != len(RATE_CASES):
        raise ValueError("Both prescribed rate cases are required")
    complete = all_representatives() - set(analytic_controls())
    assert len(complete) == 541
    for result in cases:
        count, covered, worst = replay(result)
        if covered != complete:
            raise ValueError(f"{len(complete - covered)} representatives are uncovered")
        print(f"Rate {result['rate']}, degree {result['degree']}, exclusions {count}, "
              f"distinct orbits {len(covered)}, least margin {worst}", flush=True)


if __name__=="__main__":
    main()
