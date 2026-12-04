"""Verify a fixed pair of radial probes on [.88,.95] and its moment support."""

from fractions import Fraction as Q
import json
from math import comb, factorial
from pathlib import Path

from flint import arb, arb_mat, arb_poly, ctx

from check_three_cell_radial_angular_prices import enclose, polynomial_value, positive_pivots
from check_three_cell_radial_angular_probe_transition import probe_vector
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows


RECEIPT = Path(__file__).with_name("three_cell_radial_angular_d950_wide.json")
SCALE = 2**24
HIGH = Q(19,20)


def verify_radial(record, lower, degree, directions=None):
    assert Q(record["lower"]) == lower and lower <= HIGH
    if directions is None:
        assert Q(record["upper"]) == HIGH and record["degree"] == degree
        directions = record["probes"]
    assert len(directions) == 2
    assert all(len(d) == degree and all(type(v) is int for v in d) for d in directions)
    if "theta" in record:
        theta = [list(map(Q,row)) for row in record["theta"]]
        assert len(theta) == 2 and all(len(row) == 2 for row in theta)
        assert theta[1][0] == theta[0][1]
    else:
        t1,t2 = map(Q,record["tau"])
        theta = [[t1,Q(0)],[Q(0),t2]]
    penalty = arb_mat([[enclose(x) for x in row] for row in theta])
    positive_pivots(penalty)
    finite,tail,total = (Q(record[k]) for k in ("finite","tail","total"))
    assert finite > 0 and tail > 0 and finite+tail <= total < 1

    G, omitted = sharp_gram(sharp_rows(lower,fine=True),HIGH,degree)
    assert omitted < enclose(tail)
    I = arb_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    vectors = [probe_vector(d,degree,HIGH,HIGH) for d in directions]
    V = arb_mat([[v[j,0] for v in vectors] for j in range(degree)])
    P = I-V*penalty*V.transpose()
    precision_pivot = positive_pivots(P)
    gram_pivot = positive_pivots(enclose(finite)*P.inv()-G)
    print("radial compression",lower,HIGH,"degree",degree,"coefficient",total,
          "pivots",float(precision_pivot),float(gram_pivot),flush=True)



def primitive(poly):
    n = len(poly)
    return [sum(poly[j]*(factorial(j)//factorial(i)) for j in range(i,n)) for i in range(n)]


def score_envelope(directions, coefficients, prices):
    """Integrate an upper bound for the maximum of the three priced scores."""
    curves = []
    tail_coef = arb(0)
    degree = len(directions[0])
    for i,price in enumerate(prices):
        poly = [arb(0) for _ in range(degree+1)]
        for j in range(1,degree+1):
            combined = sum(row[i]*d[j-1] for row,d in zip(coefficients,directions,strict=True))
            weight = enclose(Q(combined,SCALE)*HIGH**j)
            tail_coef += abs(weight)
            for k in range(j+1):
                poly[k] += weight*((-1)**k*comb(j,k))/factorial(k)
        poly[0] -= enclose(price)
        curves.append(poly)

    # The Laguerre envelope |L_j(t)| <= exp(t/2) controls the tail.
    tail = 2*(-arb(20)).exp()*tail_coef+(-arb(40)).exp()*enclose(max(map(abs,prices)))
    total = tail+enclose(sum(prices)/3)
    functions = list(map(arb_poly,curves))
    antiderivatives = list(map(primitive,curves))
    differences = {(i,j): functions[i]-functions[j]
                   for i in range(3) for j in range(3) if i != j}
    constants = {(i,j): prices[j]-prices[i] for i,j in differences
                 if all(row[i] == row[j] for row in coefficients)}
    work = [(Q(0),Q(40),0)]
    while work:
        left,right,depth = work.pop()
        middle = (left+right)/2
        radius = enclose((right-left)/2)
        interval = (-radius).union(radius)
        x,y = map(enclose,(left,right))
        center = enclose(middle)
        shift = arb_poly([center,1])
        i = max(range(3),key=lambda j:float(functions[j](center)))
        other = [j for j in range(3) if j != i]
        if all(constants[i,j] >= 0 if (i,j) in constants
               else differences[i,j](shift)(interval) >= 0 for j in other):
            total += (polynomial_value(antiderivatives[i],x)*(-x).exp()
                      -polynomial_value(antiderivatives[i],y)*(-y).exp())
        elif depth == 21:
            total += max(f(shift)(interval).upper() for f in functions)*((-x).exp()-(-y).exp())
        else:
            work.extend(((left,middle,depth+1),(middle,right,depth+1)))
    return total.upper()


def main():
    ctx.prec = 640
    data = json.loads(RECEIPT.read_text())
    verify_radial(data["wide"], Q(22,25), 80)
    verify_radial(data["endpoint"], HIGH, 100)
    directions = data["wide"]["probes"]
    refine = tuple(map(Q,(".90",".925",".94",".95")))
    for lower,record in zip(refine,data["refinements"],strict=True):
        verify_radial(record,lower,80,directions)
    rows = data["support"]
    assert len(rows) == 12
    for i,row in enumerate(rows):
        coefficients = row["direction"]
        assert len(coefficients) == 2
        assert all(len(d) == 3 and all(type(v) is int for v in d) for d in coefficients)
        prices = tuple(map(Q,row["prices"]))
        assert len(prices) == 3
        bound = Q(row["upper"])
        assert score_envelope(directions,coefficients,prices) < enclose(bound)
        print("joint support",i,coefficients,"upper",float(bound),flush=True)


if __name__ == "__main__":
    main()
