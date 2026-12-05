"""Directed moderate .95 AP7 and weighted radial-moment neighborhood."""

from fractions import Fraction as Q
import json
from math import ceil
from pathlib import Path

from flint import arb, arb_poly, arb_mat, ctx

from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_individual_phase_projection import probe_polynomial
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_sharp_aligned_pair import WITNESSES
from check_three_cell_shifted_midpoint import (
    difference_comparison, gamma_masses, radial_weights,
)

INPUT = Path(__file__).with_name("three_cell_moderate_radial_moment_tube.json")
RATE = Q(19,20)
HEAD = 460
CORE_PARTS = 1000
VOLUME_PRICE = Q(-1,400)
PROBE_PRICE = Q(21,50)
RATE_RADIUS = Q(1,50000)
ROWS = ((Q(3,500), Q(-47,500), Q(49,100000)), (Q(7,1000), Q(-12,125), Q(12,100000)))


def fixture():
    data = json.loads(INPUT.read_text())
    scale = data["scale"]
    spec = tuple(Q(p,scale) for p in data["width3"])
    widths = tuple(((1-p)/2,(1-p)/2,p) for p in spec)
    assert len(spec) == 48 and sum(spec)==16 and 0<=min(spec) and max(spec)<1
    assert min(spec)>-1 and spec[-1]>0
    weight = tuple(tuple(Q(x,data["weight_scale"]) for x in row) for row in data["weight"])
    assert len(weight)==48 and all(len(row)==3 and row[0]==row[1] and min(row)>=1 for row in weight)
    edges = tuple(Q(j,48) for j in range(48,-1,-1))
    breaks = tuple((-enclose(e).log()).sqrt() if e else None for e in edges)
    return edges,widths,breaks,weight


def projection_polynomial():
    entry = next(d for d in json.loads(WITNESSES.read_text())["checks"]
                 if Q(d["lower"]) == RATE == Q(d["upper"]))
    return probe_polynomial(entry)[0]


def integrate_poly(poly, left, right, rate):
    """Integral of a polynomial in x against 2x exp(-rate*x^2) dx."""
    seq = moments(rate,left,right,poly.degree()+1)
    return sum(poly[j]*seq[j+1] for j in range(poly.degree()+1))


def verify_width_row(r,widths,breaks,weights):
    d = 1-r**2
    q = 2*r/d
    B = 2*r*(arb.pi()/d).sqrt()
    columns = tuple(zip(*widths,strict=True))
    for j,(row,lo,hi,w) in enumerate(zip(widths,breaks[:-1],breaks[1:],weights,strict=True)):
        for i,p in enumerate(row):
            m = min(p+min(columns[i]), 2-p-max(columns[i]))
            cap = enclose(w[i])
            if hi is not None and 1+B*hi < cap:
                continue
            assert m > 0
            den = 1-enclose(m).cos_pi()
            A = 2*arb.pi().sqrt()/(q*d.sqrt()*den)
            peak = (1+(1+4*B*A).sqrt())/2
            assert min(peak.upper(),(A/lo).upper()) < cap, (j,i,lo,hi,peak,cap)
    print("Every step bound on the angular curvature row passed",flush=True)
    return B


def pressure_coefficients(r,edges,widths):
    pi = arb.pi()
    d = 1-r**2
    n_panels = len(widths)
    masses = arb_mat(gamma_masses(edges,d,HEAD))
    # Because the first two labels agree, retain only the first and third.
    responses = []
    for row in widths:
        out = []
        for m in range(HEAD+1):
            for i in (0,2):
                out.append((m*enclose(row[i])).sin_pi()/(m*pi) if m else enclose(row[i]))
        responses.append(out)
    means = masses*arb_mat(responses)
    angular = [cosine_weights(n) for n in range(HEAD+1)]
    k = r*r/d
    radial = [arb(1),(k*pi).sqrt()]
    for n in range(2,HEAD+1):
        radial.append(radial[n-2]*2*k/(n-1))
    ans = []
    for row in widths:
        c0,c2 = ([enclose(row[i]*m).cos_pi() for m in range(HEAD+1)] for i in (0,2))
        coefficients = []
        for n in range(HEAD+1):
            val = sum(2*enclose(a)*(c2[m]*means[n,2*m+1]-c0[m]*means[n,2*m])
                      for m,a in angular[n])
            coefficients.append(val*radial[n])
        ans.append(arb_poly(coefficients))
    return ans


def score_tail_norm(r,B):
    d = 1-r**2
    weights = radial_weights(d,r,HEAD+2)
    pref = 2+HEAD
    ratio = r**2*(1+arb(1)/pref)**2
    assert ratio < 1
    bound = sum(4*weights[n]*(6+4*B*(d*(1+arb(n)/2)).sqrt())
                for n in (HEAD+1,HEAD+2))/(1-ratio)
    return bound.sqrt()


def check_pressure(r, edges, widths, breaks, weights, phi, B):
    polynomials = pressure_coefficients(r,edges,widths)
    kappa = r*r/(1-r*r)
    dual = phi*enclose(PROBE_PRICE)+enclose(VOLUME_PRICE)
    dual_square = dual*dual
    bound = arb(0)
    for coefficients,p,lo,hi,D in zip(polynomials,widths,breaks[:-1],breaks[1:],weights,strict=True):
        effective = enclose(D[2]+D[0]/2)
        if p[2] == 0:
            # At lower saturation a negative third-label pressure can be dropped.
            assert hi is not None
            count = max(1,ceil(float((hi-lo).upper())*CORE_PARTS))
            for j in range(count):
                left = lo+(hi-lo)*j/count
                right = lo+(hi-lo)*(j+1)/count
                x = left.union(right)
                g = (-kappa*x*x).exp()*coefficients(x)-dual(x)
                bound += g.nonnegative_part().upper()**2*((-left**2).exp()-(-right**2).exp())/effective
        else:
            square = integrate_poly(coefficients*coefficients,lo,hi,1+2*kappa)
            mixed = integrate_poly(coefficients*dual,lo,hi,1+kappa)
            tail = integrate_poly(dual_square,lo,hi,arb(1))
            bound += (square-2*mixed+tail)/effective
    tail = score_tail_norm(r,B)
    pressure = bound.sqrt()+tail
    print("Pressure head norm upper", float(bound.sqrt().upper()),
          "tail norm upper",float(tail.upper()),flush=True)
    print("Pressure norm upper",float(pressure.upper()),flush=True)
    assert pressure < enclose(Q(33,1000))
    return pressure


def main():
    ctx.prec = 900
    r = enclose(RATE)
    edges,widths,breaks,weight = fixture()
    B = verify_width_row(r,widths,breaks,weight)
    phi = projection_polynomial()
    moment = sum(enclose(w[2]-Q(1,3))*integrate_poly(phi,l,h,arb(1))
                 for w,l,h in zip(widths,breaks[:-1],breaks[1:],strict=True))
    assert moment > enclose(Q(-981,10000))
    print("Reference spectator moment",float(moment.mid()),flush=True)
    base,_,tail = difference_comparison(r,edges,widths)
    assert base+tail < -enclose(Q(1097,100000))
    pressure = check_pressure(r,edges,widths,breaks,weight,phi,B)
    transport = enclose(Q(2,3)*RATE_RADIUS/(1-RATE-RATE_RADIUS))
    for weighted_radius, probe_cutoff, target in ROWS:
        gain = (base+tail+enclose(PROBE_PRICE)*(enclose(probe_cutoff)-moment)
                +enclose(weighted_radius)+enclose(weighted_radius).sqrt()*pressure
                +transport)
        assert gain < -enclose(target)
        print(f"V <= {weighted_radius}, beta3 <= {probe_cutoff}, band gain upper",
              float(gain.upper()),flush=True)


if __name__ == "__main__":
    main()
