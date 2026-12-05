"""Directed replay of the linked midpoint reserve on the balanced .95 profile."""
from fractions import Fraction as Q
import json
from itertools import product
from math import comb, factorial
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose

TRIAL = Path(__file__).with_name("three_cell_shifted_midpoint_trial.json")
MIDPOINT = Q(1, 3)
END = Q(1, 2)
DIFFERENCE_HEAD = 440
CAP_HEAD = 180
PIECES = 10
ORDERS = (2, 6)


def fixture(path):
    data = json.loads(path.read_text())
    rate = Q(data["rate"])
    n = data["panel_count"]
    denominator = data["denominator"]
    widths = [tuple(Q(j, denominator) for j in row) for row in data["widths"]]
    assert len(widths) == n and all(len(row) == 3 and sum(row) == 1
                                     and min(row) >= 0 for row in widths)
    assert all(3*sum(row[i] for row in widths) == n for i in range(3))
    return rate, [Q(n-j, n) for j in range(n+1)], widths


def gamma_masses(edges, scale, head):
    surv = []
    for edge in edges:
        if edge:
            x = -enclose(edge).log()/scale
            surv.append([(-x).exp(), *gamma_survival(x, head)])
        else:
            surv.append([arb(0)]*(head+1))
    return [[a[n]-b[n] for a, b in zip(surv, surv[1:])] for n in range(head+1)]


def radial_weights(start, rate, head):
    coefficients = [start, start*rate*arb.pi()/2]
    for n in range(2, head+1):
        coefficients.append(coefficients[n-2]*rate**2*n/(n-1))
    return coefficients


def difference_comparison(r, edges, widths):
    """AP6 with the exact difference and an absolute two-sided tail."""
    size = len(widths)
    scale = 1-r**2
    masses = arb_mat(gamma_masses(edges, scale, DIFFERENCE_HEAD))
    z = [[enclose(a-MIDPOINT) for a in row] for row in widths]
    mean = masses*arb_mat(z)
    second = masses*arb_mat([[sum(a*a for a in row)] for row in z])
    widths_arb = [list(map(enclose, row)) for row in widths]
    features = [[m*a for m in range(1, DIFFERENCE_HEAD+1) for a in row]
                for row in widths_arb]
    sine = masses*arb_mat(size, 3*DIFFERENCE_HEAD, [(x.sin_pi()) for row in features for x in row])
    cosine = masses*arb_mat(size, 3*DIFFERENCE_HEAD, [(x.cos_pi()) for row in features for x in row])
    b = radial_weights(scale, r, DIFFERENCE_HEAD)
    exact, comparison = arb(0), arb(0)
    pi2 = arb.pi()**2
    for n in range(DIFFERENCE_HEAD+1):
        q0 = sigma = baseline = difference = actual = arb(0)
        for m, coefficient in cosine_weights(n):
            if m == 0:
                q0 = enclose(coefficient)
                continue
            weight = enclose(coefficient)/(m*m*pi2)
            ss = sum(sine[n, 3*(m-1)+j]**2 for j in range(3))
            cc = sum(cosine[n, 3*(m-1)+j]**2 for j in range(3))
            ref = arb(9)/4 if m % 3 else arb(0)
            if m % 2:
                sigma += 2*weight
            baseline += weight*ref
            difference += weight*(3-ss-cc)
            actual += weight*(ss-ref)
        square = sum(mean[n,j]**2 for j in range(3))
        variance = second[n,0]-square
        d_n = q0+6*(sigma-baseline)
        exact += b[n]*(q0*square+actual)
        comparison += b[n]*(d_n*(second[n,0]+square)-(q0*variance+difference))/2
    # b_n <= (1-r**2)*(n+1)*r**n, and the per-degree gains have magnitude <= 4.
    tail = 4*scale*r**(DIFFERENCE_HEAD+1)*((DIFFERENCE_HEAD+2)/(1-r)+r/(1-r)**2)
    return exact, comparison, tail


def angular_polynomial(p, q):
    """Endpoints and polynomial coefficients for the lower angular bracket."""
    coefficients = {}

    def add(lo, hi, values):
        if lo >= hi:
            return
        for sign, endpoint in ((1, hi), (-1, lo)):
            row = coefficients.setdefault(endpoint, [Q(0)]*3)
            for k, value in enumerate(values):
                row[k] += sign*value

    # These coefficients include the factor of two in MP1.
    centered_midpoint = sum(((a+b)/2-MIDPOINT)**2 for a,b in zip(p,q,strict=True))
    add(Q(0), MIDPOINT, (Q(0), 12*centered_midpoint, Q(0)))
    add(MIDPOINT, END, (12*centered_midpoint-2, 6-24*centered_midpoint, Q(0)))

    for a,b in zip(p,q,strict=True):
        for x,y in ((a,b),(1-a,1-b)):
            # Use the average of the two one-width hinge costs.
            for width in (x,y):
                add(width, END, (width, Q(-1), Q(0)))

            # Expand the product of clipped hinges into four quadratic products.
            # Both orders are needed for the gain of one unordered pair.
            for left,right in ((x,y),(y,x)):
                step = END/PIECES
                for j in range(PIECES):
                    lo = left+j*step
                    hi = right-j*step
                    if lo >= min(hi, END):
                        break
                    for shift_lo,shift_hi in product((0,1), repeat=2):
                        a0 = lo+shift_lo*step
                        b0 = hi-shift_hi*step
                        sign = (-1)**(shift_lo+shift_hi)
                        add(a0, min(b0, END),
                            (-sign*a0*b0/step, sign*(a0+b0)/step, -sign/step))

    return {u:row for u,row in coefficients.items() if u and any(row)}


def angular_primitives(endpoint):
    u = enclose(endpoint)
    cosine = u.cos_pi()
    sine = u.sin_pi()
    cosine2 = cosine**2
    pi2 = 2*arb.pi()
    i0, i1, i2 = u, u*u/2, u**3/3
    cos_odd = cosine
    ans = []
    for n in range(1,CAP_HEAD+1):
        cos_even = cos_odd*cosine
        boundary = sine*cos_odd/(n*pi2)
        recurrence = enclose(Q(2*n-1,2*n))
        i0 = boundary+recurrence*i0
        i1 = u*boundary+recurrence*i1+(cos_even-1)/(n*pi2)**2
        i2 = u*u*boundary+recurrence*i2+2*(u*cos_even-i0)/(n*pi2)**2
        if n >= 2:
            ans.append((i0,i1,i2))
        cos_odd *= cosine2
    return ans


def midpoint_reserves(r, edges, widths):
    count = len(widths)
    max_order = max(ORDERS)
    precision_degree = CAP_HEAD+2*max_order
    shift_scale = 1-r
    variance = 1-r*r
    masses = gamma_masses(edges, shift_scale, precision_degree)
    b = radial_weights(shift_scale**2/variance, 2*r/(1+r), CAP_HEAD)
    tables = [None]*(count*count)
    endpoints = {}

    for i, p in enumerate(widths):
        for j in range(i+1):
            combined = angular_polynomial(p, widths[j])
            for endpoint in combined:
                if endpoint not in endpoints:
                    endpoints[endpoint] = angular_primitives(endpoint)
            tables[i*count+j] = [
                (tuple(map(enclose, coeff)), endpoints[u]) for u,coeff in combined.items()
            ]
    print("Fixed angular breakpoints",len(endpoints),flush=True)

    def coefficients(order):
        size = 2*order+1
        matrix = arb_mat(size,size)
        for j in range(order+1):
            coefficient = (r/variance)**j/factorial(j)
            for k in range(2*j+1):
                matrix[k,2*j-k] = coefficient*((-1)**k*comb(2*j,k))
        return matrix

    spectral = [coefficients(order) for order in ORDERS]
    gamma = [arb(1),arb.pi().sqrt()/2]
    for n in range(2,precision_degree+1):
        gamma.append(arb(n)/2*gamma[n-2])
    powers = [shift_scale**(arb(k)/2) for k in range(2*max_order+1)]
    result = [arb(0) for _ in ORDERS]
    for n in range(2,CAP_HEAD+1):
        shape_integrals = [powers[k]*gamma[n+k]/gamma[n] for k in range(2*max_order+1)]
        panels = []
        for order, C in zip(ORDERS,spectral,strict=True):
            features = arb_mat([[shape_integrals[k]*masses[n+k][i]
                                 for k in range(2*order+1)] for i in range(count)])
            panels.append(features*C*features.transpose())

        total = [arb(0) for _ in ORDERS]
        for i in range(count):
            for j in range(i+1):
                payoff = arb(0)
                for (a0,a1,a2), primitives in tables[i*count+j]:
                    i0,i1,i2 = primitives[n-2]
                    payoff += a0*i0 + a1*i1 + a2*i2
                if i != j:
                    payoff *= 2
                for k, matrix in enumerate(panels):
                    total[k] += matrix[i,j]*payoff
        for k, item in enumerate(total):
            result[k] += b[n]*item
    return result


def main():
    ctx.prec = 192
    rate, edges, widths = fixture(TRIAL)
    assert rate == Q(19,20)
    r = enclose(rate)
    aligned, comparison, tail = difference_comparison(r, edges, widths)
    print("Aligned gain", (aligned+arb(0,tail)),flush=True)
    print("Uncapped comparison",comparison+arb(0,tail),flush=True)
    reserves = midpoint_reserves(r, edges,widths)
    gains = [comparison-cost+arb(0,tail) for cost in reserves]
    for order, gain in zip(ORDERS,gains,strict=True):
        print(f"Order {order}, ten fixed clip intervals",gain,flush=True)
    assert aligned+tail < -enclose(Q(13,10000))
    assert gains[0] > enclose(Q(49,10**6))
    assert gains[1] < -enclose(Q(68,10**6))


if __name__ == "__main__":
    main()
