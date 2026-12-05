"""Directed obstruction to using the sharp midpoint bound with the exact difference."""
import json
from fractions import Fraction
from math import comb
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose


FIXTURE = Path(__file__).with_name("three_cell_aligned_pair_midpoint_obstruction.json")
RATE = Fraction(9, 10)
CUTOFF = Fraction(13, 100)
HEAD = 240


def fixture():
    data = json.loads(FIXTURE.read_text())
    assert Fraction(data["rate"]) == RATE
    edges = [Fraction(x) for x in data["panel_survival"]]
    widths = [tuple(map(Fraction, row)) for row in data["widths"]]
    assert len(edges) == len(widths) + 1 and edges[0] == 1 and edges[-1] == 0
    assert all(len(p) == 3 and sum(p) == 1 and min(p) >= 0 for p in widths)
    masses = [a-b for a,b in zip(edges,edges[1:])]
    assert min(masses) > 0
    assert all(sum(m*p[j] for m,p in zip(masses,widths,strict=True)) == Fraction(1,3)
               for j in range(3))
    return edges,widths


def cosine_weights(n):
    return [(m, Fraction(comb(n,(n-m)//2), 2**(n-(m!=0))))
            for m in range(n%2,n+1,2)]


def gamma_masses(edges, scale):
    def survival(e):
        if not e:
            return [arb(0)]*(HEAD+1)
        t = -enclose(e).log()/scale
        return [(-t).exp(),*gamma_survival(t,HEAD)]

    vals = list(map(survival,edges))
    return arb_mat(HEAD+1,len(edges)-1,[a[n]-b[n] for n in range(HEAD+1)
                                      for a,b in zip(vals,vals[1:])])


def harmonic_table(widths, sine):
    apply = arb.sin_pi if sine else arb.cos_pi
    return arb_mat(len(widths),3*HEAD,[apply(m*enclose(p)) for row in widths
                                     for m in range(1,HEAD+1) for p in row])


def midpoint_mask(widths):
    entries = []
    for p in widths:
        for q in widths:
            mid = tuple((a+b)/2 for a,b in zip(p,q,strict=True))
            energy = sum((a-Fraction(1,3))**2 for a in mid) if min(mid)>=CUTOFF else 0
            entries.append(enclose(energy))
    return arb_mat(len(widths),len(widths),entries)


def main():
    ctx.prec = 288
    edges,widths = fixture()
    rate = enclose(RATE)
    scale = 1-rate**2
    pi = arb.pi()
    masses = gamma_masses(edges,scale)
    z = [[enclose(a-Fraction(1,3)) for a in p] for p in widths]
    mean = masses*arb_mat(z)
    second = masses*arb_mat([[sum(a*a for a in row)] for row in z])
    sine = masses*harmonic_table(widths,True)
    cosine = masses*harmonic_table(widths,False)
    moment = midpoint_mask(widths)
    u = enclose(CUTOFF)
    level = (2*u).cos_pi()
    assert 0<level<1
    integrals = [u*u/2]+[
        u*(2*m*u).sin_pi()/(2*m*pi) + ((2*m*u).cos_pi()-1)/(2*m*pi)**2
        for m in range(1,HEAD+1)
    ]
    full,relaxed,reserve = arb(0),arb(0),arb(0)
    # gamma weights b_n, incremented by two to avoid factorial growth.
    weight = [scale,scale*rate*pi/2]
    for n in range(2,HEAD+1):
        weight.append(weight[n-2]*RATE.numerator**2/RATE.denominator**2*n/(n-1))
    for n in range(HEAD+1):
        q = cosine_weights(n)
        q0 = enclose(q[0][1]) if n%2==0 else arb(0)
        sigma,circ,phase,actual = arb(0),arb(0),arb(0),arb(0)
        for m,coefficient in q:
            if not m:
                continue
            angular = enclose(coefficient)/(m*pi)**2
            ss = sum(sine[n,3*(m-1)+j]**2 for j in range(3))
            cc = sum(cosine[n,3*(m-1)+j]**2 for j in range(3))
            ref = arb(9)/4 if m%3 else arb(0)
            sigma += (2*angular) if m%2 else 0
            circ += angular*ref
            phase += angular*(3-ss-cc)
            actual += angular*(ss-ref)
        square = sum(mean[n,j]**2 for j in range(3))
        variance = second[n,0]-square
        d_n = q0+6*(sigma-circ)
        full += weight[n]*(q0*square+actual)
        relaxed += weight[n]*(d_n*(second[n,0]+square)/2-(q0*variance+phase)/2)
        if n>=2:
            integral = sum(enclose(a)*integrals[m] for m,a in q)
            cap = 12*(integral-level**n*integrals[0]
                      -n*level**(n-1)*(integrals[1]-level*integrals[0]))
            assert cap > 0
            row = arb_mat([[masses[n,j] for j in range(len(widths))]])
            reserve += weight[n]*cap*(row*moment*row.transpose())[0,0]
    # The per-degree gains have absolute value at most four.
    tail = 4*scale*rate**(HEAD+1)*((HEAD+2)/(1-rate)+rate/(1-rate)**2)
    assert relaxed-tail>enclose(Fraction(15,10000))
    assert full+tail<enclose(-Fraction(12,1000))
    assert reserve>enclose(Fraction(24,10000))
    assert relaxed+tail-reserve<enclose(-Fraction(89,100000))
    print("sharp midpoint with exact difference",float((relaxed-tail).lower()),
          float((relaxed+tail).upper()))
    print("exact aligned gain upper",float((full+tail).upper()))
    print("convex tangent cap reserve lower",float(reserve.lower()))
    print("capped comparison upper",float((relaxed+tail-reserve).upper()))


if __name__ == "__main__":
    main()
