"""Replay the lower-band centroid LP cover with a monotone spectral floor."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

import check_three_cell_signed_contact_centroid_lp as centroid
import check_three_cell_signed_contact_high_centroid_lp as broad
from check_three_cell_signed_contact_band import simplex_values
from check_three_cell_signed_contact_global import number
from check_three_cell_signed_contact_spectral_export import lower


BAND = (Fraction(79, 100), Fraction(41, 50))
RECEIPT = Path(__file__).with_name(
    "three_cell_signed_contact_lower_band_centroid_lp_verification.json.xz"
)
HALF = Fraction(1, 2)


def monotone_floor(upper):
    """Certify the right-endpoint C floor for every rate in [1/2, upper]."""
    if not HALF <= upper < 1:
        raise ValueError("The monotonicity bound starts at 1/2")
    value, slope, curvature = simplex_values(HALF)
    half = number(HALF)
    # (C/r)' = W_2(T) - sum_{m>=4} (m-1)(m-3) r^(m-2) W_m(T).
    # All weights are nonnegative, so it suffices to check r=1/2.
    numerator = 3 * half * slope - half**2 * curvature - 3 * (value - arb(1) / 3)
    if not numerator < 0:
        raise ArithmeticError("C/r monotonicity has no strict enclosure")
    value, slope, _ = simplex_values(upper)
    return lower(3 * (value - arb(1) / 3) - number(upper) * slope)


def verify(receipt, workers):
    ctx.prec = broad.signed.PRECISION
    summary, boxes, earlier, header = broad.base()
    old = centroid.load(broad.RECEIPT)
    if any(old.get(k) != v for k, v in header.items()):
        raise ValueError("Unexpected broad centroid overlay")
    earlier |= set(old["trees"])
    header["broad_centroid_sha256"] = centroid.exact.digest(broad.RECEIPT)
    header["band"] = list(map(str, BAND))
    if any(receipt.get(k) != v for k, v in header.items()):
        raise ValueError("Unexpected original-root or overlay fingerprints")
    trees = receipt["trees"]
    if not trees:
        raise ValueError("Expected complete original-root subtrees")
    for path in trees:
        if path not in boxes or any(centroid.batch.overlaps(path, p) for p in earlier):
            raise ValueError("Each parent must be new and belong to the broad original root")
        if broad.signed.path_box(path) != boxes[path]:
            raise ValueError("Parent box differs from the original split path")
    centroid.exact.BAND = centroid.subtree.BAND = BAND
    centroid.subtree.LOWER = monotone_floor(BAND[1])
    centroid.line_bank()
    centroid.directions()
    tasks = [(p, boxes[p], tree) for p, tree in trees.items()]
    if workers == 1:
        results = dict(map(centroid.replay_job, tasks))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = dict(pool.map(centroid.replay_job, tasks, chunksize=4))
    if results != receipt["summary"]:
        raise ValueError("Stored counts do not match exact replay")
    counts = Counter()
    for count in results.values():
        counts.update(count)
    remaining = summary["ordinary_d3_representatives"] - len(earlier) - len(trees)
    return counts, remaining


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    receipt = centroid.load(args.verify)
    counts, remaining = verify(receipt, args.workers)
    print("New closed representatives", len(receipt["trees"]), "terminals", dict(counts),
          "remaining", remaining, "throughout", list(map(str, BAND)))


if __name__ == "__main__":
    main()
