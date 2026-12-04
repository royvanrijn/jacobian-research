"""Directed radial pressure for the three-cell aligned-arc objective."""

from fractions import Fraction
from math import comb, factorial

from flint import arb, arb_mat, ctx

from check_three_cell_weighted_dv6_local_basin import enclose, moments, tail_bound


R_LO = Fraction(197, 250)
R_HI = Fraction(4, 5)
RHO2_LO = R_LO**2 / (1 - R_LO**2)
RHO2_HI = R_HI**2 / (1 - R_HI**2)
RADIAL_BREAKS = tuple(map(Fraction, (
    ".19", ".2", ".25", ".3", ".4", ".5", ".6", ".75", "1",
    "1.1", "1.25", "1.5", "1.75", "2.1", "2.5", "3.5", "4.5", "6",
)))
RADIAL_CAPS = tuple(map(Fraction, (
    ".212", ".219", ".254", ".28", ".33", ".37", ".415", ".46", ".525",
    ".545", ".57", ".61", ".635", ".675", ".7", ".74", ".77", ".78",
)))
RATIO_ROWS = list(zip(RADIAL_BREAKS, RADIAL_BREAKS[1:] + (None,), RADIAL_CAPS))
DEGREE = 56
X_STEP = Fraction(1, 200)
WIDTH_MESH = 144
RADIAL_DEGREE = 16


def width_grid():
    M = WIDTH_MESH
    values = []
    for m in range(1, DEGREE + 1):
        angle = m * arb.pi()
        ref2 = (arb(0) if m % 3 == 0 else arb(3) / 4) / angle**2
        values.extend(ref2 - ((angle * k / M).sin() / angle)**2 for k in range(M + 1))
    # It is enough to check triples attainable in a rounding of a point with
    # a width smaller than 1/4. The smallest rounded width is at most 1/4+1/M.
    triples = [
        (i, j, M - i - j)
        for i in range(M // 4 + 2)
        for j in range(i, (M - i) // 2 + 1)
    ]
    return arb_mat(DEGREE, M + 1, values), triples


def diagonal_row(left, right, cap, sine_values, triples):
    # The panel minimum of the univariate polar weight is at an endpoint.
    assert 1 - (-left).exp() > cap
    columns = [arb(0) for _ in range(DEGREE)]
    for n in range(1, DEGREE + 1):
        prefix = (1 + arb(n) / 2).gamma() / factorial(n)
        coeff = min(
            ((2 * endpoint.sqrt())**n * (-endpoint).exp() * prefix).lower()
            for endpoint in (left, right)
        )
        for m in range(1 + (n % 2 == 0), n + 1, 2):
            columns[m - 1] += coeff * arb(comb(n, (n - m) // 2)) / 2**(n - 1)
    # This is the scalar curvature allowance for dependent width rounding.
    error = (arb(3) * sum(columns) / (4 * WIDTH_MESH**2)).upper()
    nodes = arb_mat(1, DEGREE, columns) * sine_values
    scalar = [
        (nodes[0, k] - cap * (arb(k) / WIDTH_MESH - arb(1) / 3)**2).lower()
        for k in range(WIDTH_MESH + 1)
    ]
    smallest = min(
        (scalar[i] + scalar[j] + scalar[k] - error).lower()
        for i, j, k in triples
    )
    assert smallest > 0, (left, right, cap, smallest)
    return smallest


def all_diagonal_rows():
    sine_values, triples = width_grid()
    global_min = arb(1)
    for left, right, cap in RATIO_ROWS:
        x_low = RHO2_LO * left
        x_high = RHO2_HI * right if right is not None else Fraction(12)
        assert x_high <= 12
        count = (x_high - x_low) // X_STEP
        if x_low + count * X_STEP < x_high:
            count += 1
        smallest = min(
            diagonal_row(
                enclose(x_low + k * X_STEP),
                enclose(min(x_high, x_low + (k + 1) * X_STEP)),
                enclose(cap), sine_values, triples,
            )
            for k in range(count)
        )
        print("diagonal", left, right, cap, smallest, flush=True)
        global_min = min(global_min, smallest)
    assert 1 - tail_bound(arb(12)) > enclose(RATIO_ROWS[-1][2])
    assert global_min > enclose(Fraction(1518,10**6))
    return global_min


def laguerre_rows():
    """Gram operator on the balanced exterior in the lower diagonal norm."""
    integrals = [arb(0) for _ in range(4 * RADIAL_DEGREE + 1)]
    for left, right, cap in RATIO_ROWS:
        values = moments(
            arb(1), enclose(left).sqrt(),
            enclose(right).sqrt() if right is not None else None,
            4 * RADIAL_DEGREE + 1,
        )
        for k in range(len(integrals)):
            integrals[k] += values[k + 1] / enclose(cap)
    hi = enclose(R_HI)
    functions = [
        [
            (2 * k, hi**j * arb((-1)**k * comb(j, k)) / factorial(k))
            for k in range(j + 1)
        ]
        for j in range(1, RADIAL_DEGREE + 1)
    ]
    mean = [sum(c * integrals[k] for k, c in poly) for poly in functions]
    midpoint = arb_mat(RADIAL_DEGREE, RADIAL_DEGREE)
    error = arb(0)
    for i, p in enumerate(functions):
        for j, q in enumerate(functions[:i + 1]):
            entry = sum(c * d * integrals[k + l] for k, c in p for l, d in q)
            entry -= mean[i] * mean[j] / integrals[0]
            midpoint[i,j] = midpoint[j,i] = entry.mid()
            error += (1 if i == j else 2) * entry.rad()**2
    square = midpoint * midpoint
    fourth = square * square
    eighth = fourth * fourth
    sixteen = eighth * eighth
    finite = (sixteen * sixteen).trace()**(arb(1)/32) + error.sqrt()
    tail = hi**(2 * RADIAL_DEGREE + 2) / enclose(min(row[2] for row in RATIO_ROWS))
    assert finite + tail < enclose(Fraction(943040,10**6))
    assert finite < enclose(Fraction(940648,10**6))
    beta = [s / integrals[0] for s in mean]
    T = RATIO_ROWS[0][0]
    inner_integrals = moments(arb(1), arb(0), enclose(T).sqrt(), 4 * RADIAL_DEGREE)
    mean_inner = [sum(c * inner_integrals[k] for k, c in poly) for poly in functions]
    midpoint = arb_mat(RADIAL_DEGREE, RADIAL_DEGREE)
    error = arb(0)
    for i, p in enumerate(functions):
        for j, q in enumerate(functions[:i+1]):
            entry = sum(c*d*inner_integrals[k+l] for k,c in p for l,d in q)
            entry -= beta[j]*mean_inner[i] + beta[i]*mean_inner[j]
            entry += beta[i]*beta[j]*inner_integrals[0]
            midpoint[i,j] = midpoint[j,i] = entry.mid()
            error += (1 if i==j else 2)*entry.rad()**2
    square=midpoint*midpoint
    fourth=square*square
    eighth=fourth*fourth
    inner=(eighth*eighth).trace()**(arb(1)/16)+error.sqrt()
    small_row = arb(3)/(2*arb.pi()**2)*(arb.pi()*enclose(RHO2_LO)).sqrt()*(-enclose(RHO2_HI*T)).exp()
    assert small_row > enclose(Fraction(6,25))
    epsilon = hi**(2*RADIAL_DEGREE+2)*(1+1/(1-hi**2))
    multiplier = max((((enclose(right).sqrt() if right < 1 else arb(1))) / enclose(c)).upper()
                     for l,right,c in RATIO_ROWS if right is not None)
    multiplier = max(multiplier,1/enclose(RATIO_ROWS[-1][2]))
    inner_ratio = enclose(Fraction(1,1600))
    pressure = (finite.sqrt()+(inner*inner_ratio).sqrt())**2 + epsilon*(inner_ratio+multiplier)
    print("mixed radial pressure", inner, epsilon, multiplier, pressure, flush=True)
    assert inner < enclose(Fraction(1171319,10**6))
    assert epsilon < enclose(Fraction(1916,10**6))
    assert multiplier < enclose(Fraction(2283106,10**6))
    assert pressure < enclose(Fraction(998238,10**6))
    return finite, tail, finite + tail



def inner_only_bound():
    # Keep part of the angular variance for widths supported on this inner disk.
    endpoint = Fraction(22,25)
    angular_degree = 24
    polarized = [(
        arb(2*comb(n,(n-1)//2))/(2**n*12) if n%2 else
        arb(2*comb(n,(n-2)//2))/(2**n*75)
    ) for n in range(1,angular_degree+1)]
    d = 1 - enclose(R_HI)**2
    tail = [
        (enclose(endpoint)/d).gamma_upper(1+arb(n)/2,1)
        for n in range(1,angular_degree+1)
    ]
    coeff = [
        (polarized[n-1]*tail[n-1]*(1+arb(n)/2).gamma()/factorial(n)).lower()
        for n in range(1,angular_degree+1)
    ]
    kappa_lo, kappa_hi = enclose(RHO2_LO),enclose(RHO2_HI)
    rows = [(Fraction(0),RATIO_ROWS[0][0],Fraction(6,25))] + [
        (l,min(u,endpoint),c) for l,u,c in RATIO_ROWS if l<endpoint
    ]
    integrals = [arb(0) for _ in range(4*RADIAL_DEGREE+1)]
    floor = arb(1)
    for lower,upper,diag in rows:
        L,U=enclose(lower).sqrt(),enclose(upper).sqrt()
        count=int(((U-L)*100).upper().ceil().unique_fmpz())
        assert count>=1
        for i in range(count):
            left,right=L+(U-L)*i/count,L+(U-L)*(i+1)/count
            cost=enclose(diag) if lower==0 else enclose(diag)/right
            cost += sum(
                coeff[n-1]*(2*kappa_lo.sqrt())**n*left**(n-1)*(-kappa_hi*right**2).exp()
                for n in range(1,angular_degree+1)
            )
            denominator=cost.lower()
            floor=min(floor,denominator)
            assert floor>0
            values=moments(arb(1),left,right,4*RADIAL_DEGREE)
            for k,c in enumerate(values):
                integrals[k]+=c/denominator
    hi=enclose(R_HI)
    functions=[
        [(2*k,hi**j*arb((-1)**k*comb(j,k))/factorial(k)) for k in range(j+1)]
        for j in range(1,RADIAL_DEGREE+1)
    ]
    mean=[sum(c*integrals[k] for k,c in poly) for poly in functions]
    midpoint=arb_mat(RADIAL_DEGREE,RADIAL_DEGREE)
    error=arb(0)
    for i,p in enumerate(functions):
        for j,q in enumerate(functions[:i+1]):
            entry=sum(c*d*integrals[k+l] for k,c in p for l,d in q)
            entry-=mean[i]*mean[j]/integrals[0]
            midpoint[i,j]=midpoint[j,i]=entry.mid()
            error+=(1 if i==j else 2)*entry.rad()**2
    square=midpoint*midpoint
    fourth=square*square
    eighth=fourth*fourth
    sixteen=eighth*eighth
    finite=(sixteen*sixteen).trace()**(arb(1)/32)+error.sqrt()
    tail=hi**(2*RADIAL_DEGREE+2)*(1+1/d)/floor
    assert floor > enclose(Fraction(274044,10**6))
    assert finite < enclose(Fraction(970842,10**6))
    assert finite+tail < enclose(Fraction(977832,10**6)),(finite,tail)
    beta = (sum(x*x for x in mean)/integrals[0]**2).sqrt()
    assert beta < enclose(Fraction(906584,10**6))
    hi= enclose(R_HI)
    epsilon=hi**(2*RADIAL_DEGREE+2)*(1+1/d)
    outer=(hi/d.sqrt()+beta)**2
    outer_ratio=enclose(Fraction(1,500000))
    pressure=(finite.sqrt()+(outer*outer_ratio).sqrt())**2 + tail + (396+epsilon)*outer_ratio
    assert pressure < enclose(Fraction(984877,10**6)),pressure
    return floor, finite, tail, finite+tail, beta, pressure



if __name__ == "__main__":
    ctx.prec = 160
    print("minimum width gap", all_diagonal_rows(), flush=True)
    print("restricted radial operator", *laguerre_rows(), flush=True)
    print("inner radial operator", *inner_only_bound(), flush=True)
