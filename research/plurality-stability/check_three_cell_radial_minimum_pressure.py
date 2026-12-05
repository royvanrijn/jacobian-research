"""Directed continuum AP7 caps from the radial minimum envelope."""

import argparse
from fractions import Fraction as Q
import json
from math import ceil, factorial
from pathlib import Path

from flint import arb, arb_mat, arb_poly, ctx

from check_three_cell_individual_phase_projection import probe_polynomial
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_phase_rate_transport import slope
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_radial_flux_impurity import label_energy_at_nineteen_twentieths
from check_three_cell_sharp_aligned_pair import WITNESSES

RATE = Q(19,20)
HEAD = 340
EXTENT = 5
SLAB = Q(1,50000)
INPUT = Path(__file__).with_name("three_cell_radial_minimum_pressure.json")


def load_price(record):
    knots = tuple(map(Q,record["knots"]))
    panels = len(knots)
    assert knots[0] == 0 and knots[-1] == EXTENT
    assert all(a<b for a,b in zip(knots,knots[1:]))
    scale = record["scale"]
    assert isinstance(scale,int) and scale>0
    sign = record["sign"]
    assert sign in (-1,1)
    raw_cap,price = record["capacity"],record["price"]
    assert type(raw_cap) is int and raw_cap>=0 and type(price) is int
    upper = iter(record["upper"])
    matrix = [[0]*panels for _ in range(panels)]
    for i in range(panels):
        for j in range(i+1,panels):
            a = next(upper)
            assert type(a) is int and -raw_cap<=a<=raw_cap
            matrix[i][j],matrix[j][i] = a,-a
    assert next(upper,None) is None
    return sign, arb(raw_cap)/scale,arb(price)/scale,arb_mat(matrix)*(arb(1)/scale),knots


def radial_coefficients(rate,knots):
    d = 1-rate**2
    x = tuple(map(enclose,knots))
    survival=[]
    for y in x:
        t = y*y/d
        g = gamma_survival(t,2*HEAD+1)
        survival.append(([(-t).exp(),*g[1::2]],g[::2]))
    total = [[arb(0)]*(HEAD+1) for _ in x]
    half = (d*arb.pi()).sqrt()/2
    for n in range(HEAD+1):
        for j,(left,right) in enumerate(zip(x,x[1:])):
            mass = survival[j][0][n]-survival[j+1][0][n]
            xmass = half*(survival[j][1][n]-survival[j+1][1][n])
            rising = (xmass-left*mass)/(right-left)
            total[j][n] += mass-rising
            total[j+1][n] += rising
        total[-1][n] += survival[-1][0][n]
        half *= (arb(n)+arb(3)/2)/(n+1)
    return x,arb_mat(total)


def certify(record,r,phi,norm,parts):
    sign,cap,price,flow,knots = load_price(record)
    panels = len(knots)
    ends,means = radial_coefficients(r,knots)
    coefficients = flow*means
    k = r**2/(1-r**2)
    x_max = k*EXTENT**2
    assert x_max < HEAD-1
    # Uniform tail bound for Poisson averages, including two differences.
    tail = (-x_max).exp()*x_max**(HEAD-1)/factorial(HEAD-1)/(1-x_max/HEAD)
    dif = max((coefficients[a,n+1]-coefficients[a,n]).abs_upper()
              for a in range(panels) for n in range(HEAD))
    dif2 = max((coefficients[a,n+2]-2*coefficients[a,n+1]+coefficients[a,n]).abs_upper()
               for a in range(panels) for n in range(HEAD-1))
    phi2 = phi.derivative().derivative()
    polynomials = {}

    def residual(x, row, next_row, alpha):
        t = k*x*x
        g = (-t).exp()
        value = g*(row[0]*(1-alpha)+next_row[0]*alpha)
        for n in range(1,HEAD+1):
            g *= t/n
            value += g*(row[n]*(1-alpha)+next_row[n]*alpha)
        r0 = sign*phi(x)-price-value
        return (2*r0/3).max(-r0/3)+2*cap*tail/3

    total = arb(0)
    for a,(left,right) in enumerate(zip(ends[:-1],ends[1:],strict=True)):
        if left >= EXTENT:
            break
        if right is None or right >= EXTENT:
            right = arb(EXTENT)
        count = max(1,ceil(float((right-left).upper())*parts))
        row = tuple(coefficients[a,n] for n in range(HEAD+1))
        next_row = tuple(coefficients[a+1,n] for n in range(HEAD+1))
        cross = max((next_row[n+1]-next_row[n]-row[n+1]+row[n]).abs_upper()
                    for n in range(HEAD))
        h0 = residual(left,row,next_row,arb(0))
        for j in range(count):
            lo = left+(right-left)*j/count
            hi = left+(right-left)*(j+1)/count
            h1 = residual(hi,row,next_row,arb(j+1)/count)
            width = hi-lo
            mom = moments(arb(1),lo,hi,2)
            blend = (mom[2]-lo*mom[1])/width
            midpoint = (lo+hi)/2
            q = int(float(midpoint)*4)
            center = arb(2*q+1)/8
            if q not in polynomials:
                polynomials[q] = phi2(arb_poly([center,1]))
            derivative = polynomials[q](lo.union(hi)-center).abs_upper()
            derivative += 2*k*(dif+2*cap*tail)
            derivative += 4*k*k*hi*hi*(dif2+4*cap*tail)
            derivative += 4*k*hi*(cross+4*cap*tail)/(right-left)
            total += (mom[1]-blend)*h0+blend*h1+mom[1]*derivative*width*width/12
            h0 = h1
    tail_mass = arb(-EXTENT*EXTENT).exp()
    total += arb(2)/3*(norm*tail_mass.sqrt()+(price.abs_upper()+cap)*tail_mass)
    # The radial cut and label floor are moved to the anchor together.
    r_upper = enclose(RATE+SLAB)
    assert slope(r_upper) < 2
    assert 1/(arb.pi()*(1-r_upper**2).sqrt()) < 2
    transport = enclose(SLAB)*(2+arb(2)/9/(1-r_upper))
    budget = arb(1)/3-arb(1)/9-enclose(Q(16563,100000))+transport
    return total+cap*budget,total


def check_nested_trial():
    path = Path(__file__).with_name("three_cell_shifted_midpoint_trial.json")
    data = json.loads(path.read_text())
    rows, scale = data["widths"], data["denominator"]
    count = len(rows)
    assert Q(data["rate"]) == RATE
    assert count == data["panel_count"] == 48
    assert type(scale) is int and scale > 0
    assert all(len(row) == 3 and sum(row) == scale
               and all(type(value) is int and value >= 0 for value in row)
               for row in rows)
    assert all(3 * sum(column) == count * scale for column in zip(*rows, strict=True))
    ordered = sorted(rows, reverse=True)
    assert all(a[1] <= b[1] and a[2] <= b[2] for a, b in zip(ordered, ordered[1:]))
    print("r=.95 nested trial: 48 balanced rows in common label order", flush=True)



def check_cyclic_trial():
    r = enclose(RATE)
    d = 1 - r**2
    kappa = r**2 / d
    radii = [enclose(Q(n, 10)) for n in (9, 10, 11)]
    agreements = []
    fractions = []
    pairwise_loss = arb(0)
    pi = arb.pi()
    for i, x in enumerate(radii):
        for y in radii[i + 1:]:
            a = 2 * r * x * y / d
            bessel = a.bessel_i(0)
            weight = (-kappa * (x*x + y*y)).exp() * bessel / d
            wrap_tail = 2 * (-a * (pi**2 / 2 - 2)).exp()
            wrap_tail /= 1 - (-4 * pi**2 * a).exp()
            delta = 1 / ((2 * pi * a).sqrt() * (-a).exp() * bessel * (1 + wrap_tail))
            fractions.append(delta.lower())
            agreements.append(weight.lower())
            # Positive odd Fourier coefficients subtracted from the mean distance.
            odd = sum(a.bessel_i(m) / m**2 for m in range(1, 45, 2))
            pairwise_loss += weight * (arb(1)/4 - 2 * odd / (pi**2 * bessel))
    common_loss = min(fractions) * min(agreements) / 2
    assert common_loss > enclose(Q(".8433"))
    assert pairwise_loss < enclose(Q(".1815"))
    print("r=.95 cyclic trial: common loss >", float(common_loss.lower()),
          "pairwise loss <", float(pairwise_loss.upper()), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--parts",type=int,default=400)
    cli.add_argument("--sign",type=int,choices=(1,-1))
    args = cli.parse_args()
    ctx.prec = 600
    check_nested_trial()
    check_cyclic_trial()
    label_energy_at_nineteen_twentieths()
    r = enclose(RATE)
    entry = next(d for d in json.loads(WITNESSES.read_text())["checks"]
                 if Q(d["lower"]) == RATE == Q(d["upper"]))
    phi,norm = probe_polynomial(entry)
    records = json.loads(INPUT.read_text())
    assert sorted(x["sign"] for x in records)==[-1,1]
    for row in records:
        if args.sign is not None and row["sign"]!=args.sign:
            continue
        pressure,remainder = certify(row,r,phi,norm,args.parts)
        print("sign",row["sign"],"pressure upper",float(pressure.upper()),
              "integrated remainder",float(remainder.upper()),flush=True)
        assert pressure < enclose(Q(".172") if row["sign"]>0 else Q(".1195"))
