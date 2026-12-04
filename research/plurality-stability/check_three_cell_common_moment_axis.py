"""Verify the common angular moment bound in the amplitude-sensitive DV6 comparison."""

from fractions import Fraction
from math import comb, factorial

from flint import arb, arb_mat, ctx

from check_three_cell_first_tilt_quartic_obstruction import enclose


J, N = 14, 12
DIAGONAL_ORDER = 44
WIDTH_DENOMINATOR = 72
WIDTH_RADIUS = Fraction(3, 40)
U_START, U_END = Fraction(1, 16), Fraction(3)
U_STEP = Fraction(1, 64)
RATE_STEP = Fraction(1, 500)
RATES = (Fraction(197, 250), Fraction(17, 20))
AXIS_WEIGHTS = (
    -3762, -2595, -3695, -311, -1978, 495, -3846, -92, 293, -1794, 567, 0,
    -3721, -21, 348, -94, -1662, 588, 0, -56, -3407, -4, 367, -131, 0,
    -1505, 569, 0, -82, 21, -3020, -1, 362, -149, 0, 13,
    -1332, 526, 0, -96, 33, 0,
)


def angular_weights(n):
    return [(m, Fraction(2 * comb(n, (n-m)//2), 2**n))
            for m in range(1 if n % 2 else 2, n+1, 2)]


def diagonal_prefactor(n):
    return arb(2)**n*(1+arb(n)/2).gamma()/factorial(n)


def verify_global_cost():
    lo, hi = map(enclose, RATES)
    epsilon = hi**(2*J+2)*(1+1/(1-hi**2))
    weights = [enclose(Fraction(x,100)) for x in (62,46,33,23)]
    for left, right in ((1, 3), (3, 6)):
        lower = arb(0)
        for n, weight in zip((1,3,5,7), weights, strict=True):
            end_values = [(diagonal_prefactor(n)*arb(x)**(arb(n)/2)*(-arb(x)).exp()).lower()
                          for x in (left, right)]
            lower += weight*min(end_values)
        assert lower-epsilon > enclose(Fraction(3,20))
    assert weights[0]*arb.pi().sqrt()*(-arb(1)).exp()-epsilon > enclose(Fraction(3,20))
    assert lo/(1-lo**2).sqrt() > 1
    assert 1-enclose(Fraction(359,1000))-epsilon > enclose(Fraction(3,5))


def verify_axis_sign():
    pi = arb.pi()
    sine_one = (9*arb(3).sqrt()-12)/pi
    sine_two = 9*arb(3).sqrt()*(1-(-pi*pi/3).exp())/(8*pi)
    offset = 0
    for n in range(1, N+1):
        frequencies = angular_weights(n)
        row = [(m, arb(AXIS_WEIGHTS[offset+i])*enclose(w).sqrt())
               for i, (m,w) in enumerate(frequencies)]
        offset += len(row)
        first = row[0][1]
        assert first < 0
        leading = -first*(sine_one if n % 2 else sine_two)
        remainder = sum(abs(c)*m*pi/2 for m,c in row[1:] if not (m == 4 and c >= 0))
        assert leading > remainder
    assert offset == len(AXIS_WEIGHTS)


def width_tables():
    """Only sorted grid triples are needed because the axis is label-common."""
    size = WIDTH_DENOMINATOR
    threshold = enclose(WIDTH_RADIUS) - arb(2).sqrt()/size
    widths = []
    norm_squares = []
    for i in range(size+1):
        for j in range(min(i, size-i)+1):
            k = size-i-j
            if k > j:
                continue
            z2 = sum(Fraction(y, size)**2 for y in (i, j, k)) - Fraction(1, 3)
            if enclose(z2) < threshold**2:
                continue
            widths.append((i, j, k))
            norm_squares.append(enclose(z2))

    pi = arb.pi()
    denominator = [m*pi for m in range(1, DIAGONAL_ORDER+1)]
    center = [(arb(m)/3).sin_pi()/denominator[m-1]
              for m in range(1, DIAGONAL_ORDER+1)]
    delta = [
        [(arb(m*k)/size).sin_pi()/denominator[m-1] - center[m-1]
         for k in range(size+1)]
        for m in range(1, DIAGONAL_ORDER+1)
    ]
    n_weights = [angular_weights(n) for n in range(1, DIAGONAL_ORDER+1)]
    responses, costs = [], []
    for widths_at_node in widths:
        sums = [sum(row[k] for k in widths_at_node) for row in delta]
        sum_squares = [sum(row[k]*row[k] for k in widths_at_node) for row in delta]
        responses.append(sums[:N])
        degree_costs = []
        for n, weights in enumerate(n_weights, start=1):
            cost = -sum(enclose(q)*2*center[m-1]*sums[m-1] for m, q in weights)
            if n > N:
                cost -= sum(enclose(q)*sum_squares[m-1] for m, q in weights)
            degree_costs.append(cost)
        costs.append(degree_costs)
    return arb_mat(responses), arb_mat(costs), norm_squares


def radial_range(n, u0, u1, kappa):
    """Enclose u**n exp(-kappa*u**2) using its sole positive critical point."""
    a = u0**n * (-kappa*u0**2).exp()
    b = u1**n * (-kappa*u1**2).exp()
    lower = min(a.lower(), b.lower())
    upper = max(a.upper(), b.upper())
    critical = (n/(2*kappa)).sqrt()
    if not (critical < u0 or critical > u1):
        upper = max(upper, ((n/(2*kappa))**(arb(n)/2)*(-arb(n)/2).exp()).upper())
    return lower, upper


class AxisCertificate:
    def __init__(self, rates, width_data):
        lo, hi = map(enclose, rates)
        dl, dh = 1-hi**2, 1-lo**2
        self.klo, self.khi = lo**2/dh, hi**2/dl
        self.eps = hi**(2*J+2)*(1+1/dl)
        scale = (3*sum(v*v for v in AXIS_WEIGHTS)*arb(1)).sqrt()
        self.probes = []
        self.majorant = [arb(0)]*N
        index = 0
        pi = arb.pi()
        for n in range(1, N+1):
            row = []
            for m, q in angular_weights(n):
                e = arb(AXIS_WEIGHTS[index])/scale
                index += 1
                low = e*(enclose(q)*(2*lo)**n/(dh**(n+1)*factorial(n))).sqrt()
                high = e*(enclose(q)*(2*hi)**n/(dl**(n+1)*factorial(n))).sqrt()
                coefficient = low.union(high)
                row.append((m, coefficient))
                self.majorant[n-1] += abs(high)*m*pi/2
            self.probes.append(row)
        assert index == len(AXIS_WEIGHTS)
        self.responses, self.costs, self.node_norms = width_data
        self.width_error = arb(3)/(8*WIDTH_DENOMINATOR**2)
        self.diagonal_weights = [diagonal_prefactor(n) for n in range(1, DIAGONAL_ORDER+1)]

    def integral_origin(self):
        u0 = enclose(U_START)
        d1 = arb(3).sqrt()*(9*arb(3).sqrt()-3*arb.pi())/(2*arb.pi()**2)
        assert d1*(arb.pi()*self.klo).sqrt()*(-self.khi*u0*u0).exp()-self.eps > 1
        g0 = sum(c*u0**i for i, c in enumerate(self.majorant))
        return 4*g0**2*u0**3/9, 4*g0*u0**3/9

    def integral_tail(self):
        u1 = enclose(U_END)
        assert self.klo*u1*u1 > 6 and 1-enclose(Fraction(359, 1000))-self.eps > enclose(Fraction(3,5))
        beta = 1+2*self.klo
        integrals = [
            (beta*u1*u1).gamma_upper(1+arb(k)/2)/beta**(1+arb(k)/2)
            for k in range(2, 2*N+1)
        ]
        squared = (arb(10)/9) * sum(
            a*b*integrals[i+j] for i, a in enumerate(self.majorant)
                               for j, b in enumerate(self.majorant)
        )
        mean_exponent = 1+self.klo
        mean = (arb(2)/3)*sum(
            a*(mean_exponent*u1*u1).gamma_upper(1+arb(n)/2)/mean_exponent**(1+arb(n)/2)
            for n,a in enumerate(self.majorant, start=1)
        )
        return squared, mean

    def panel(self, left, right):
        """Bound f**2/C pointwise on the full radial-width cell."""
        u0, u1 = enclose(left), enclose(right)
        weight = min(u0, arb(1))
        cost_weight = enclose(Fraction(3, 20))*weight

        f_coeff = [arb(0)]*N
        point_majorant = arb(0)
        for n, row in enumerate(self.probes, start=1):
            lowest, _ = radial_range(n, u0, u1, self.khi)
            _, highest = radial_range(n, u0, u1, self.klo)
            for m, coefficient in row:
                f_coeff[m-1] += coefficient*lowest.union(highest)
            point_majorant += self.majorant[n-1]*highest
        small = enclose(WIDTH_RADIUS**2)*point_majorant**2/cost_weight
        f_grid = self.responses*arb_mat([[c] for c in f_coeff])
        f_error = self.width_error*sum(abs(c)*m*arb.pi() for m, c in enumerate(f_coeff, start=1))

        x0, x1 = self.klo*u0*u0, self.khi*u1*u1
        polar = []
        for n, constant in enumerate(self.diagonal_weights, start=1):
            values = [(x**(arb(n)/2)*(-x).exp()).lower() for x in (x0, x1)]
            polar.append((constant*min(values)).lower())
        cost_grid = self.costs*arb_mat([[c] for c in polar])
        diag_error = (2*self.width_error*sum(polar)).upper()
        epsilon = self.eps*min(u1, arb(1))

        ratio = small.upper()
        moment = (enclose(WIDTH_RADIUS**2)*point_majorant).upper()
        for j, z2 in enumerate(self.node_norms):
            lower_cost = (cost_grid[j,0]-epsilon*z2-diag_error).lower()
            if not lower_cost > 0:
                raise ArithmeticError(f"Nonpositive cost bound on [{left},{right}]")
            score = (abs(f_grid[j,0])+f_error).upper()
            if not score.is_finite():
                raise ArithmeticError(f"Nonfinite score bound on [{left},{right}]")
            value = score**2/lower_cost
            ratio = max(ratio, value.upper())
            moment = max(moment, score)
        return ratio, moment


def verify_slab(rates, width_data):
    proof = AxisCertificate(rates, width_data)
    origin, origin_mean = proof.integral_origin()
    tail, tail_mean = proof.integral_tail()
    total = origin+tail
    mean = origin_mean+tail_mean
    count = 0
    left = U_START
    while left < U_END:
        right = min(left+U_STEP, U_END)
        panel, panel_mean = proof.panel(left, right)
        weight = (-enclose(left)**2).exp()-(-enclose(right)**2).exp()
        total += weight*panel
        mean += weight*panel_mean
        left = right
        count += 1
    print(f"Rates {rates}, {count} panels: squared ratio {total}; moment {mean}")
    return total, mean


def main():
    ctx.prec = 100
    verify_global_cost()
    verify_axis_sign()
    width_data = width_tables()
    left, end = RATES
    worst = arb(0)
    largest_mean = arb(0)
    while left < end:
        right = min(left+RATE_STEP, end)
        value, mean = verify_slab((left, right), width_data)
        largest_mean = max(largest_mean, mean.upper())
        if right <= Fraction(4,5):
            assert value < enclose(Fraction(514,1000)) and mean < enclose(Fraction(59,100))
        worst = max(worst, value.upper())
        left = right
    print(f"Largest bounds: squared ratio {worst}; moment {largest_mean}")
    assert largest_mean < enclose(Fraction(613,1000))
    assert worst < enclose(Fraction(542,1000))


if __name__ == "__main__":
    main()
