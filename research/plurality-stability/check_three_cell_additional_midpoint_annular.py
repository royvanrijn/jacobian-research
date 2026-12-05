"""Directed obstruction to using the sharp midpoint bound with the exact difference."""
import json
from fractions import Fraction
from math import comb
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_individual_phase_projection import probe_polynomial
from check_three_cell_sharp_aligned_pair import WITNESSES


FIXTURE = Path(__file__).with_name("three_cell_additional_midpoint_annular.json")
RATE = Fraction(19, 20)
CUTOFF = Fraction(43, 200)
HEAD = 535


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
    ctx.prec = 640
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
    cos_reserve=[]
    cosine_interior=[]
    cap_width=Fraction(21,50)
    cap_slope=Fraction(22,25)
    assert -arb.cos_pi(2*enclose(cap_width))<enclose(cap_slope)
    for p in widths:
        for q in widths:
            mid=[(a+b)/2 for a,b in zip(p,q)]
            zz=sum((v-Fraction(1,3))**2 for v in mid)
            numerator=sum(arb.cos_pi(2*enclose(v)) for v in mid)+arb(3)/2-3*enclose(zz)
            cos_value=numerator/(2*pi*pi)
            cos_reserve.append(cos_value)
            cosine_interior.append(cos_value if max(mid)<=cap_width else arb(0))
    cosine_slack=arb_mat(len(widths),len(widths),cos_reserve)
    cosine_mask=arb_mat(len(widths),len(widths),cosine_interior)
    added=arb(0)
    chord=arb(0)
    u = enclose(CUTOFF)
    level = (2*u).cos_pi()
    assert 0<level<1
    integrals = [u*u/2]+[
        u*(2*m*u).sin_pi()/(2*m*pi) + ((2*m*u).cos_pi()-1)/(2*m*pi)**2
        for m in range(1,HEAD+1)
    ]
    full,relaxed,reserve = arb(0),arb(0),arb(0)
    individual=[arb(0) for _ in range(3)]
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
            for i in range(3):
                individual[i]+=weight[n]*angular*sine[n,3*(m-1)+i]**2
        square = sum(mean[n,j]**2 for j in range(3))
        for i in range(3):
            individual[i]+=weight[n]*q0*(mean[n,i]+arb(1)/3)**2
        variance = second[n,0]-square
        d_n = q0+6*(sigma-circ)
        full += weight[n]*(q0*square+actual)
        relaxed += weight[n]*(d_n*(second[n,0]+square)/2-(q0*variance+phase)/2)
        row = arb_mat([[masses[n,j] for j in range(len(widths))]])
        if n>=1:
            added+=weight[n]*n*(-1)**(n-1)*(row*cosine_slack*row.transpose())[0,0]
            chord+=weight[n]*n*((-enclose(cap_slope))**(n-1)-(-1)**(n-1))*(row*cosine_mask*row.transpose())[0,0]
        if n>=2:
            integral = sum(enclose(a)*integrals[m] for m,a in q)
            cap = 12*(integral-level**n*integrals[0]
                      -n*level**(n-1)*(integrals[1]-level*integrals[0]))
            assert cap > 0
            row = arb_mat([[masses[n,j] for j in range(len(widths))]])
            reserve += weight[n]*cap*(row*moment*row.transpose())[0,0]
    # The per-degree gains have absolute value at most four.
    tail = 4*scale*rate**(HEAD+1)*((HEAD+2)/(1-rate)+rate/(1-rate)**2)
    # Lower Riemann sum for the two halfspace excesses gives an upper floor.
    qhigh=enclose(Fraction(4308,10000))
    assert (1+(qhigh/arb(2).sqrt()).erf())/2 > arb(2)/3
    step=rate.asin()/256
    hfloor=step*sum((-qhigh*qhigh/(1+(j*step).sin())).exp()
                    for j in range(256))/(2*pi)
    dfloor=3*((-rate).acos()**2-(rate/2).acos()**2)/(4*pi*pi)-2*hfloor
    assert dfloor<enclose(Fraction(166,1000))
    assert min(individual)>arb(1)/9+dfloor
    data = json.loads(WITNESSES.read_text())
    probe, _=probe_polynomial(next(v for v in data["checks"]
                                    if Fraction(v["lower"])==Fraction(v["upper"])==RATE))
    ps=[]
    for a,b in zip(edges,edges[1:]):
        left=(-enclose(a).log()).sqrt()
        right=(-enclose(b).log()).sqrt() if b else None
        row=moments(arb(1),left,right,probe.degree()+1)
        ps.append(sum(co*val for co,val in zip(probe.coeffs(),row[1:])))
    beta=[sum(ps[a]*z[a][i] for a in range(len(ps))) for i in range(3)]
    assert sum(value**2 for value in beta)<enclose(Fraction(67,1000))**2
    assert relaxed-tail>enclose(Fraction(69,100000))
    assert full+tail<enclose(-Fraction(12,10000))
    print("sharp midpoint with exact difference",float((relaxed-tail).lower()),
          float((relaxed+tail).upper()))
    print("exact aligned gain upper",float((full+tail).upper()))
    tail_second=scale*rate**(HEAD+1)*((HEAD+2)**2/(1-rate)
                                      +2*(HEAD+2)*rate/(1-rate)**2
                                      +rate*(1+rate)/(1-rate)**3)
    print("AP5 cap lower",float(reserve.lower()))
    print("Added cosine midpoint lower",float((added-tail_second).lower()))
    print("Chord improvement lower",float((chord-tail_second).lower()))
    assert relaxed+tail-reserve-added+tail_second<enclose(-Fraction(15,100000))
    print("Comparison after both distinct midpoint reserves upper",
          float((relaxed+tail-reserve-added+tail_second).upper()))
    print("beta",*[v.str(8) for v in beta],"floors",*[v.str(8) for v in individual],
          "maximizer label floor upper",(arb(1)/9+dfloor).str(8))


if __name__ == "__main__":
    main()
