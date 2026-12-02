"""Integer chirp convolution with uniform certified Fourier error."""

from fractions import Fraction
from math import factorial, isqrt

from verify_erdos404_conditional_averaging import cyclic

POWER_SCALE = 2**80
CHIRP_SCALE = 2**36
FREQUENCY_SCALE = 2**42
CHIRP_PRODUCT_ERROR = 7  # Units of 1/CHIRP_SCALE.


def atan_bracket(n, terms):
    val = sum(Fraction((-1)**j, (2*j+1) * n**(2*j+1)) for j in range(terms))
    step = Fraction((-1)**terms, (2*terms+1) * n**(2*terms+1))
    return min(val, val + step), max(val, val + step)


def round_scaled(numerator, denominator):
    return (2*numerator + denominator) // (2*denominator)


def primitive_root(size):
    # Machin's identity and the alternating arctangent series enclose pi.
    a, b = atan_bracket(5, 30)
    c, d = atan_bracket(239, 15)
    low, high = 16*a - 4*d, 16*b - 4*c
    x = (low + high) / size
    error = (high - low)/size + x**50/factorial(50)
    if error * POWER_SCALE >= 1:
        raise ValueError("the primitive-root precision bound failed")
    real = sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(25)) * POWER_SCALE
    imag = sum((-1)**j * x**(2*j+1) / factorial(2*j+1) for j in range(25)) * POWER_SCALE
    return (round_scaled(real.numerator, real.denominator),
            round_scaled(imag.numerator, imag.denominator))


def chirps(size):
    if size < 3 or size > 2**20 or size % 2 == 0:
        raise ValueError("expected an odd high modulus in [3, 2^20]")
    c, d = primitive_root(size)
    a, b = POWER_SCALE, 0
    powers = []
    step = POWER_SCALE // CHIRP_SCALE
    for _ in range(size):
        powers.append((round_scaled(a, step), round_scaled(b, step)))
        a, b = (round_scaled(a*c - b*d, POWER_SCALE),
                round_scaled(a*d + b*c, POWER_SCALE))
    half = (size + 1)//2
    return [powers[t*t*half % size] for t in range(size)]


def signed_cyclic(left, right):
    left_offset = max(0, -min(left))
    right_offset = max(0, -min(right))
    correction = (left_offset * sum(right) + right_offset * sum(left)
                  + len(left) * left_offset * right_offset)
    return [n - correction for n in cyclic([n + left_offset for n in left],
                                            [n + right_offset for n in right])]


def high_fourier_upper(hist, chirp):
    """Return rigorous upper bounds scaled by FREQUENCY_SCALE."""
    real, imag = map(list, zip(*chirp))
    left_real = [h*r for h, r in zip(hist, real)]
    left_imag = [h*i for h, i in zip(hist, imag)]
    rr = signed_cyclic(left_real, real)
    ii = signed_cyclic(left_imag, [-i for i in imag])
    mix = signed_cyclic([r+i for r, i in zip(left_real, left_imag)],
                        [r-i for r, i in chirp])
    mass = sum(hist)
    denominator = mass * CHIRP_SCALE**3
    error = CHIRP_PRODUCT_ERROR * mass * CHIRP_SCALE**2
    values = []
    # The integer autocorrelation is symmetric, so the omitted frequencies
    # are conjugate. Its Fourier transform is real and nonnegative.
    for t in range(1, (len(hist)+1)//2):
        numerator = real[t]*(rr[t]-ii[t]) - imag[t]*(mix[t]-rr[t]-ii[t]) + error
        if numerator < 0:
            raise ValueError("the histogram or error bound is invalid")
        upper = (numerator * FREQUENCY_SCALE + denominator - 1) // denominator
        values.append(min(FREQUENCY_SCALE, upper))
    return values


def direct_bound(histograms, candidates, grid):
    """Bound the exact frequency-adaptive sum by an integer multiple of 1/grid."""
    chirp = chirps(len(histograms[0]))
    spectra = [high_fourier_upper(hist, chirp) for hist in histograms]
    size = max(len(mixers) for _, mixers, _ in candidates)
    usable = [(mixers, constant**2) for _, mixers, constant in candidates if len(mixers) == size]
    denom = FREQUENCY_SCALE**size
    total = 0
    for values in zip(*spectra):
        bound = None
        for mixers, numerator in usable:
            for i in mixers:
                numerator *= values[i]
            if bound is None or numerator < bound:
                bound = numerator
        root = isqrt(bound // denom)
        total += root + (root*root*denom < bound)
    return Fraction(2*total, grid)
