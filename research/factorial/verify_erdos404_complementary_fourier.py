#!/usr/bin/env python3
"""Certify complementary Fourier errors with exact high-difference moments."""

import argparse
from fractions import Fraction
from itertools import combinations
from math import isqrt, prod
import subprocess
from tempfile import TemporaryFile

from erdos404_certified_cyclic_fourier import direct_bound
from verify_erdos404_conditional_averaging import cyclic


GRID = 10**12
CALIBRATIONS = {"101-one": 1053262324, "101-short": 1595619558}


def upper_root(value, degree):
    """Integer upper bound for GRID times a nonnegative rational root."""
    if value < 0:
        raise ValueError("negative exact moment")
    scaled, rest = divmod(value.numerator * GRID**degree, value.denominator)
    if degree == 2:
        root = isqrt(scaled)
    else:
        low, high = 0, 1 << ((scaled.bit_length() + degree - 1) // degree)
        while high - low > 1:
            mid = (low + high) // 2
            if mid**degree <= scaled:
                low = mid
            else:
                high = mid
        root = low
    return root + (root**degree != scaled or rest != 0)


def moment_sums(hist, largest_power):
    """Sums over all characters, principal included, of Fourier powers 1..4."""
    size, mass = len(hist), sum(hist)
    sums = [Fraction(size * hist[0], mass), Fraction(size * sum(x*x for x in hist), mass**2)]
    if largest_power >= 3:
        double = cyclic(hist, hist)
        sums.append(Fraction(size * sum(x*y for x, y in zip(hist, double)), mass**3))
        if largest_power >= 4:
            sums.append(Fraction(size * sum(x*x for x in double), mass**4))
    return sums[:largest_power]


def shell_moments(hist, prime, largest_power):
    masses = []
    size = 1
    while size < len(hist):
        size *= prime
        projected = [0] * size
        for d, n in enumerate(hist):
            projected[d % size] += n
        masses.append(moment_sums(projected, largest_power))
    if size != len(hist):
        raise ValueError("high group is not a prime power")
    previous = [Fraction(1)] * largest_power
    shells = []
    for moments in masses:
        shells.append([new - old for new, old in zip(moments, previous)])
        previous = moments
    return shells, [entry - 1 for entry in masses[-1]]


def squared_coarse_norm(mass):
    return Fraction(len(mass) * sum(n*n for n in mass), sum(mass)**2)


def young_constant(masses):
    norms = [squared_coarse_norm(mass) for mass in masses]
    error = Fraction(prod(upper_root(k - 1, 2) for k in norms), GRID**len(masses))
    if error >= 1:
        return None
    return prod(norms) / (1 - error)**len(masses)


def smoothing_candidates(masses, max_mixers):
    """Use exact coarse convolution or a Fourier upper envelope for kappa."""
    groups, coarse = len(masses), len(masses[0])
    all_groups = tuple(range(groups))
    if coarse <= 257:
        cache = {(): [1] + [0] * (coarse - 1)}

        def convolved(smooth):
            if smooth not in cache:
                cache[smooth] = cyclic(convolved(smooth[:-1]), masses[smooth[-1]])
            return cache[smooth]

        def kappa(smooth):
            law = convolved(smooth)
            return Fraction(max(law), min(law)) if min(law) else None
    else:
        # Holder and monotonicity of counting-measure norms: the product
        # of nonprincipal Fourier l2 norms bounds the l1 norm of the
        # pointwise product as long as there are at least two factors.
        norms = [upper_root(squared_coarse_norm(a) - 1, 2) for a in masses]

        def kappa(smooth):
            if len(smooth) < 2:
                return None
            rel = Fraction(prod(norms[i] for i in smooth), GRID**len(smooth))
            return (1 + rel)/(1 - rel) if rel < 1 else None

    candidates = []
    for size in range(2, min(max_mixers, groups - 1) + 1):
        for mixers in combinations(all_groups, size):
            smooth = tuple(i for i in all_groups if i not in mixers)
            bound = kappa(smooth)
            if bound is not None:
                candidates.append((smooth, mixers, upper_root(bound, 2)))
    if not candidates:
        raise ValueError("no usable coarse smoothing group")
    return candidates


def mixing_factors(statistics, candidates):
    sizes = {len(mixers) for _, mixers, _ in candidates}
    factors = {}
    for size in sizes:
        if size % 2:
            index = size // 2
            factors[size] = [upper_root(row[index-1] * row[index], 2*size) for row in statistics]
        else:
            factors[size] = [upper_root(row[size//2-1], size) for row in statistics]
    return factors


def best_bound(statistics, candidates):
    factors = mixing_factors(statistics, candidates)
    best = None
    for smooth, mixers, constant in candidates:
        weights = factors[len(mixers)]
        bound = Fraction(constant * prod(weights[i] for i in mixers), GRID**(1 + len(mixers)))
        if best is None or bound < best[0]:
            best = (bound, smooth)
    return best


def exploratory_adaptive(histograms, candidates):
    import numpy as np

    spectra = [np.maximum(0, np.fft.rfft(row).real[1:] / sum(row)) for row in histograms]
    best = np.full(len(spectra[0]), np.inf)
    for _, mixers, constant in candidates:
        product = np.prod([spectra[i] for i in mixers], axis=0)
        best = np.minimum(best, float(constant)/GRID * np.sqrt(product))
    return 2 * np.sum(best)  # odd cyclic group, conjugate frequencies


def read_vector(stream, expected):
    row = list(map(int, stream.readline().split()))
    if len(row) != expected or any(n < 0 for n in row):
        raise ValueError("invalid histogram row length or sign")
    return row


def check_stream(stream, max_mixers, diagnostic, want_calibration, certify_frequency):
    name, prime, coarse, high, groups, parameters = stream.readline().split()
    prime, coarse, high, groups, parameters = map(int, (prime, coarse, high, groups, parameters))
    masses, histograms = [], []
    for _ in range(groups):
        mass = read_vector(stream, coarse)
        masses.append(mass)
        histograms.append([read_vector(stream, high) for _ in range(parameters)])
        for hist in histograms[-1]:
            if not hist[0] or sum(hist) != sum(mass) or hist[1:] != hist[:0:-1]:
                raise ValueError("wrong histogram mass or symmetry")
    if stream.read():
        raise ValueError("extra histogram data")
    candidates = smoothing_candidates(masses, max_mixers)
    largest_power = max((len(mixers) + 1)//2 for _, mixers, _ in candidates)
    young = young_constant(masses) if 4 <= groups <= 10 and groups % 2 == 0 else None
    young_power = groups//2 - 1
    if young is not None:
        largest_power = max(largest_power, young_power)
    worst_whole, worst_shell, worst_energy = (Fraction(-1), ()), (Fraction(-1), ()), Fraction(0)
    worst_young = Fraction(0)
    worst_direct = Fraction(0)
    passed = True
    print(f"{name}: P={coarse}, M={high}, {parameters} parameters, {len(candidates)} smoothing subsets",
          flush=True)
    for u in range(parameters):
        laws = [rows[u] for rows in histograms]
        moments = [shell_moments(hist, prime, largest_power) for hist in laws]
        by_shell, whole = zip(*moments)
        whole_bound, whole_smoothing = best_bound(whole, candidates)
        shell_bounds = [best_bound(shell, candidates) for shell in zip(*by_shell)]
        shell_bound = sum(bound for bound, _ in shell_bounds)
        worst_whole = max(worst_whole, (whole_bound, (u, whole_smoothing)))
        worst_shell = max(worst_shell, (shell_bound, (u, tuple(j for _, j in shell_bounds))))
        worst_energy = max(worst_energy, *(mom[0] for mom in whole))
        bounds = [whole_bound, shell_bound]
        if young is not None:
            young_bound = Fraction(upper_root(young * prod(row[young_power - 1]**2 for row in whole),
                                               2 * groups), GRID)
            worst_young = max(worst_young, young_bound)
            bounds.append(young_bound)
        if certify_frequency:
            direct = direct_bound(laws, candidates, GRID)
            worst_direct = max(worst_direct, direct)
            bounds.append(direct)
        passed &= min(bounds) < 1
        if diagnostic and u == 0:
            print(f"  exploratory frequency-adaptive sum: {exploratory_adaptive(laws, candidates):.9f}",
                  flush=True)
    print(f"  worst whole-group bound {float(worst_whole[0]):.12f} at {worst_whole[1]}")
    print(f"  worst shell-adaptive bound {float(worst_shell[0]):.12f} at {worst_shell[1]}")
    print(f"  max collision excess {float(worst_energy):.9f}", flush=True)
    if want_calibration and name in CALIBRATIONS:
        # These checks compare certified upper bounds to the claimed precision.
        if abs(worst_whole[0] * 10**10 - CALIBRATIONS[name]) > Fraction(1, 2):
            raise ValueError(f"{name} did not reproduce the quoted whole-group bound")
    if young is not None:
        print(f"  worst all-reservoir Young bound {float(worst_young):.12f}")
    if certify_frequency:
        print(f"  worst certified frequency-adaptive bound {float(worst_direct):.12f}")
    print(f"  exact criterion {'passes' if passed else 'inconclusive'}", flush=True)
    return passed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("--counts", default=".scratch/verify_erdos404_conditional_averaging")
    parser.add_argument("--histograms", default=".scratch/verify_erdos404_fourier_histograms")
    parser.add_argument("--two-layers", default=".scratch/verify_erdos404_candidate_prime_two_layers")
    parser.add_argument("--mixers", type=int, choices=range(2, 9), default=8)
    parser.add_argument("--parameter", type=int, default=1)
    parser.add_argument("--certify-frequency", action="store_true",
                        help="also bound individual frequencies with exact chirp convolution")
    parser.add_argument("--diagnostic", action="store_true", help="include an exploratory FFT sum")
    parser.add_argument("--require", action="store_true", help="reject an inconclusive bound")
    args = parser.parse_args()
    if args.case in ("257-affine-4", "257-affine-5"):
        depth = args.case[-1]
        with subprocess.Popen([args.two_layers, f"--fourier-257-{depth}"],
                              stdout=subprocess.PIPE, text=True) as process:
            passed = check_stream(process.stdout, args.mixers, args.diagnostic,
                                  False, args.certify_frequency)
            if process.wait():
                raise RuntimeError("affine histogram extraction failed")
    else:
        with TemporaryFile() as raw:
            extraction = [args.counts, args.case, "--rows"]
            if args.case == "257-affine-5-sample":
                extraction = [args.two_layers, "--fourier-257-5-sample", str(args.parameter)]
            subprocess.run(extraction, stdout=raw, check=True)
            raw.seek(0)
            with subprocess.Popen([args.histograms], stdin=raw, stdout=subprocess.PIPE,
                                  text=True) as process:
                passed = check_stream(process.stdout, args.mixers, args.diagnostic,
                                      args.mixers >= 3, args.certify_frequency)
                if process.wait():
                    raise RuntimeError("histogram extraction failed")
    if args.require and not passed:
        raise RuntimeError("could not certify complete coverage")


if __name__ == "__main__":
    main()
