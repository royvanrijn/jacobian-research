"""Directed sharp-arc bound for the restricted radial profile at rho=3/4."""

from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import platform

from flint import arb, arb_mat, arb_poly, ctx
import flint
import numpy as np

import check_three_cell_global_scalar_through_half as scalar
import check_three_cell_sharp_positive_arc_envelope as sharp
import sharper_hermite_radial_quadrature as hermite


MODE_ORDER = 320
ROW_ORDER = 96
PANELS = 512
RADIUS = 6
PRECISION = 144


def hybrid_moments(quadrature, d, kappa, beta, row, outer_constant):
    """Moments for the polynomial row inside R and outer_constant/x outside."""
    exponents = (beta, arb(1), 1-kappa)
    orders = (quadrature.order, quadrature.order//2, 0)
    values = [[] for _ in exponents]
    slopes = [[] for _ in exponents]
    errors = [[] for _ in exponents]
    polynomial = arb_poly(row)
    derivative = polynomial.derivative()
    second = derivative.derivative()
    third = second.derivative()
    fourth = third.derivative()
    for index, x in enumerate(quadrature.nodes):
        value = polynomial(x)
        assert value > 0
        first_value = derivative(x)
        for column, exponent in enumerate(exponents):
            at_node = 8*d*(-exponent*x*x).exp()/value
            values[column].append(at_node)
            slopes[column].append(at_node*(-2*exponent*x-first_value/value))
        if index:
            # Nonnegative polynomial coefficients supply the lower denominator
            # at the left endpoint and upper derivative numerators on the right.
            q1 = first_value/previous_value
            q2 = second(x)/previous_value
            q3 = third(x)/previous_value
            q4 = fourth(x)/previous_value
            log_third = q3+3*q1*q2+2*q1**3
            log_fourth = q4+4*q1*q3+3*q2**2+12*q1*q1*q2+6*q1**4
            for column, exponent in enumerate(exponents):
                log_first = 2*abs(exponent)*x+q1
                log_second = 2*abs(exponent)+q2+q1**2
                endpoint = previous_x if exponent >= 0 else x
                height = 8*d*(-exponent*endpoint**2).exp()/previous_value
                fourth_bound = height*(log_first**4+6*log_first**2*log_second
                    +3*log_second**2+4*log_first*log_third+log_fourth)
                error = (fourth_bound*quadrature.width**4/384).upper()
                errors[column].append((-error).union(error))
        previous_x, previous_value = x, value

    result = []
    for column, order in enumerate(orders):
        enclosure = (arb_mat(1, len(values[column]), values[column])*quadrature.value_weights
            + arb_mat(1, len(slopes[column]), slopes[column])*quadrature.slope_weights
            + arb_mat(1, len(errors[column]), errors[column])*quadrature.panel_weights)
        # Outer density in the x coordinate is 2x²/outer_constant times
        # exp[-(1+j*kappa)x²], with j equal to the number of feature factors.
        outer_exponent = 1+(2-column)*kappa
        outer_argument = outer_exponent*quadrature.radius**2
        moments = []
        for power in range(order+1):
            shape = arb(power+3)/2
            tail = outer_argument.gamma_upper(shape)/(outer_constant*outer_exponent**shape)
            moments.append(enclosure[0, power]+tail)
        result.append(moments)
    tt, uu, (ww,) = result
    assert ww > 0
    return tt, uu, ww


def centered_gram(modes, tt, uu, ww):
    roots = [coefficient.sqrt() for coefficient in modes]
    gram = arb_mat(len(roots), len(roots))
    for i, first in enumerate(roots):
        for j in range(i+1):
            gram[i,j] = gram[j,i] = first*roots[j]*(tt[i+j]-uu[i]*uu[j]/ww)
    return gram


def finite_enclosure(gram):
    dim = gram.nrows()
    midpoint = np.array([[float(gram[i,j].mid()) for j in range(dim)] for i in range(dim)])
    _, vectors = np.linalg.eigh(midpoint)
    trial = arb_mat(dim, 1, [arb(round(float(x)*2**44))/2**44 for x in vectors[:,-1]])
    norm = (trial.transpose()*trial)[0,0]
    assert norm > 0
    image = gram*trial
    rayleigh = (trial.transpose()*image)[0,0]/norm
    residual = image-rayleigh*trial
    residual_squared = (residual.transpose()*residual)[0,0]/norm
    # Compress onto the orthogonal complement of this same exact dyadic trial.
    compression = (gram-(image*trial.transpose()+trial*image.transpose())/norm
        + rayleigh*(trial*trial.transpose())/norm)
    square = compression*compression
    fourth_trace = (square*square).trace()
    assert fourth_trace > 0
    second_upper = fourth_trace.upper()**(arb(1)/4)
    assert rayleigh > second_upper
    top_upper = rayleigh+residual_squared/(rayleigh-second_upper)
    return rayleigh, residual_squared, fourth_trace, second_upper, top_upper


def feature_tail(n, d, kappa, gamma, plain_row, outer_constant):
    """Trace majorant for the omitted positive features n,n+1,... ."""
    inner_ratio = 4*gamma/(n+1)
    outer_exponent = 1+2*kappa
    outer_ratio = gamma/outer_exponent
    assert 0 < inner_ratio < 1 and 0 < outer_ratio < 1
    inner = 16*(4*gamma)**n/(plain_row*factorial(n)*(1-inner_ratio))
    angular = ((2/arb.pi()).sqrt()+9/(arb.pi()**2*arb(n).sqrt()))*(1+arb(1)/n).sqrt()
    prefactor = angular/(2*d*outer_constant*outer_exponent**(arb(3)/2))
    outer = prefactor*outer_ratio**n/(1-outer_ratio)
    return inner+outer


def main():
    ctx.prec = PRECISION
    rho = arb(3)/4
    d = 1-rho**2
    kappa = rho**2/d
    beta = 1+kappa
    gamma = 2*rho/d
    gain_fractions = ((2047,1000), (769,1000), (287,250), (577,1000), (167,250))
    gains = [arb(numerator)/denominator for numerator, denominator in gain_fractions]
    profile_cap = arb(11)/40
    difference = 2*profile_cap
    positive_coefficient = 31*arb.pi()**3/1000
    angular_one = (1-(arb.pi()*difference).cos())/difference**2-2
    angular_two = (1-(2*arb.pi()*difference).cos())/difference**2
    angular_three = (1-(3*arb.pi()*difference).cos())/difference**2-2
    lower_gains = (
        angular_one+2*(arb(2)/3-difference)*positive_coefficient,
        rho*angular_two/(2*arb.pi()),
        3*rho**2/2*(3*angular_one/4+angular_three/36),
        2*rho**3*angular_two/(3*arb.pi()),
        15*rho**4/8*(5*angular_one/8+5*angular_three/144-arb(1)/200),
    )
    assert all(lower > gain for lower, gain in zip(lower_gains, gains))
    outer_constant = arb(9)/250
    assert arb.pi()**2 < 10
    assert (2*arb.pi()/9).cos()**2 < arb(3)/5
    assert arb(31)/400*((-arb(18)/35).exp()-(-arb(72)/35).exp()) > outer_constant

    row, modes = scalar.radial_coefficients(d, beta, gamma,
                                            *sharp.sharp_moments(MODE_ORDER), ROW_ORDER)
    plain_row = row[0]
    gain_unit = rho*d/(2*arb.pi())
    for index, coefficient in enumerate(gains, start=1):
        shape = 1+arb(index)/2
        normalizer = shape.gamma()*d**shape
        gain = gain_unit*coefficient
        row[index-1] += 2*d*gain/normalizer
        modes[index] += gain/normalizer**2
    quadrature = hermite.HermiteQuadrature(PANELS, RADIUS, 2*MODE_ORDER)
    gram = centered_gram(modes, *hybrid_moments(quadrature,d,kappa,beta,row,outer_constant))
    rayleigh, residual_sq, fourth_trace, second, finite = finite_enclosure(gram)
    tail = feature_tail(len(modes),d,kappa,gamma,plain_row,outer_constant)
    total = finite+tail
    assert total < arb(399)/200
    paths = (Path(__file__), Path(scalar.__file__), Path(sharp.__file__), Path(hermite.__file__),
             Path(__file__).with_name('check_three_cell_sharp_undamped_extension.py'))
    print(json.dumps({
        'status': 'pass',
        'rho': '3/4',
        'profile_linf_cap': '11/40',
        'normalized_gains': [f'{n}/{den}' for n, den in gain_fractions],
        'mode_order': MODE_ORDER,
        'row_order': ROW_ORDER,
        'panels': PANELS,
        'inner_radius': RADIUS,
        'outer_row_constant': '9/250',
        'precision_bits': PRECISION,
        'python': platform.python_version(),
        'python_flint': flint.__version__,
        'finite_trial_rayleigh': rayleigh.str(18),
        'finite_trial_residual_squared': residual_sq.str(18),
        'compressed_fourth_trace': fourth_trace.str(18),
        'second_eigenvalue_upper': scalar.upper_float(second+tail),
        'finite_top_upper': scalar.upper_float(finite),
        'infinite_trace_tail_upper': scalar.upper_float(tail),
        'full_top_upper': scalar.upper_float(total),
        'required_cap': '399/200',
        'source_sha256': {path.name: sha256(path.read_bytes()).hexdigest() for path in paths},
    }, indent=2))


if __name__ == '__main__':
    main()
