"""Directed two-mode projection for the initial full row at three quarters."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, arb_mat, ctx
import numpy as np

import check_three_cell_full_row_tilts as base


RECEIPT = Path(__file__).with_name("three_cell_full_row_two_modes_verification.json")
QUADRATURE_PANELS = 2048
DENOMINATOR = 2**44


def propose_directions(gram):
    n = gram.nrows()
    center = np.array([[float(gram[i, j].mid()) for j in range(n)] for i in range(n)])
    eigenvalues, vectors = np.linalg.eigh(center)
    return {
        "directions": [[round(float(x)*DENOMINATOR) for x in row]
                       for row in vectors[:, -1:-3:-1]],
        "trial_values": [round(float(x)*DENOMINATOR) for x in eigenvalues[-1:-3:-1]],
    }


def compress(gram, directions):
    image = gram*directions
    trial_gram = directions.transpose()*image
    if not trial_gram[0, 0] > 0 or (trial_gram.nrows() == 2 and not trial_gram.det() > 0):
        raise ValueError("The chosen physical directions are dependent")
    return gram-image*trial_gram.inv()*image.transpose(), trial_gram


def ldlt_margin(matrix):
    n = matrix.nrows()
    lower = arb_mat(n, n)
    diagonal = []
    for i in range(n):
        for j in range(i):
            correction = sum(lower[i, k]*lower[j, k]*diagonal[k] for k in range(j))
            lower[i, j] = (matrix[i, j]-correction)/diagonal[j]
        pivot = matrix[i, i]-sum(lower[i, k]**2*diagonal[k] for k in range(i))
        if not pivot > 0:
            raise ValueError(f"Unverified positive pivot {i}: {pivot}")
        diagonal.append(pivot)
    return min(p.lower() for p in diagonal)


def evaluate(proposal=None):
    ctx.prec = base.cc10.PRECISION
    base.row_tail_checks()
    rate = Fraction(3, 4)
    band = base.cubic.BAND
    angular = base.cc10.proof.spent.sharp_moments(band.mode_order)
    d, kappa, beta, _, row, modes, tail = base.cubic.mixed_parts(
        base.enclose(rate), rate, rate, angular, base.cubic.ROWS,
        base.cc10.INITIAL_GAIN, Fraction(0),
    )
    quadrature = base.FullRowQuadrature(QUADRATURE_PANELS, base.SCALED_RADIUS, 2*band.mode_order)
    tt, uu, ww = quadrature.radial_moments(d, kappa, beta, row)
    gram = base.restricted.centered_gram(modes, tt, uu, ww)
    if proposal is None:
        proposal = propose_directions(gram)
    n = gram.nrows()
    seed_rows = proposal["directions"]
    if len(seed_rows) != n or any(len(row) != 2 for row in seed_rows):
        raise ValueError("Two complete coefficient directions are required")
    directions = arb_mat(n, 2, [arb(x)/DENOMINATOR for row in seed_rows for x in row])
    first = arb_mat(n, 1, [directions[i, 0] for i in range(n)])
    second = arb_mat(n, 1, [directions[i, 1] for i in range(n)])
    after_first, _ = compress(gram, first)
    rayleigh = (second.transpose()*after_first*second)[0, 0]/(second.transpose()*second)[0, 0]
    if not rayleigh > arb(1269)/500:
        raise ValueError("The complementary lower certificate lost its margin")

    after_both, trial_gram = compress(gram, directions)
    image = gram*directions
    interior = image.transpose()*image-(arb(253)/100)*trial_gram
    if not (interior[0, 0] > 0 and interior.det() > 0):
        raise ValueError("The chosen two-dimensional section needs two adverse modes")
    cap = arb(33)/20
    cap_matrix = arb_mat(n, n)
    for i in range(n):
        cap_matrix[i, i] = cap
    pivot = ldlt_margin(cap_matrix-after_both)
    if not cap+tail < arb(169)/100:
        raise ValueError("The omitted modes use too much of the complementary gap")

    trial_values = [arb(x)/DENOMINATOR for x in proposal["trial_values"]]
    diag = arb_mat([[trial_values[0], 0], [0, trial_values[1]]])
    residual = gram*directions-directions*diag
    trial_minimum = trial_gram.det()/trial_gram.trace()
    cross = ((residual.transpose()*gram*residual).trace()/trial_minimum).upper().sqrt()
    if not cross < arb(1)/100:
        raise ValueError("The projected cross norm lost its margin")

    return {
        "source_sha256": base.pins() | {
            Path(base.__file__).name: sha256(Path(base.__file__).read_bytes()).hexdigest(),
        },
        "rate": str(rate), "initial_first_gain": str(base.cc10.INITIAL_GAIN),
        "quadrature_panels": QUADRATURE_PANELS, "dyadic_denominator": DENOMINATOR,
        "proposal": proposal, "one_mode_rayleigh_lower": str(rayleigh.lower()),
        "two_mode_section_lower": "253/100",
        "two_mode_finite_upper": "33/20", "two_mode_with_tail_upper": "169/100",
        "omitted_norm_upper": str(tail.upper()), "minimum_ldlt_pivot": str(pivot),
        "projected_cross_norm_upper": str(cross.upper()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path)
    args = parser.parse_args()
    retained = json.loads(args.verify.read_text()) if args.verify else None
    observed = evaluate(retained["proposal"] if retained else None)
    if retained is not None and observed != retained:
        raise ValueError("Two-mode spectral replay differs from the retained receipt")
    print(json.dumps(observed, indent=2))


if __name__ == "__main__":
    main()
