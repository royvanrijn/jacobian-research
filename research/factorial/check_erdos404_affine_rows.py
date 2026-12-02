#!/usr/bin/env python3
"""Profile exact missing outputs of catalogues whose slopes affect the final digit."""

import argparse
import csv
from itertools import chain
from check_erdos404_affine_catalogue import read_points


def affine_rows(points, p, row_count):
    rows = {}
    for constant, derivative in points:
        digit, row = divmod(constant, row_count)
        slope, remainder = divmod(derivative, row_count)
        if not (0 <= digit < p and 0 <= slope < p and remainder == 0):
            raise ValueError("point must lie in the upper ring with a final-digit slope")
        slopes = rows.setdefault(row, {})
        slopes[slope] = slopes.get(slope, 0) | 1 << digit
    return rows


def row_outputs(slopes, p):
    """Return one bitset per parameter, plus incidence diagnostics."""
    full = (1 << p) - 1
    sizes = [digits.bit_count() for digits in slopes.values()]
    n = sum(sizes)
    if not n:
        return [0]*p, 0, p*p
    variance = p*n - sum(size*size for size in sizes)
    # One missing affine line also omits p distinct points in the coefficient plane.
    bound = min(p*p, p*p*variance//(n*n))
    if n > p*p-p or bound == 0:
        return [full]*p, n, 0
    outputs = []
    for parameter in range(p):
        support = 0
        for slope, digits in slopes.items():
            shift = (parameter*slope) % p
            support |= ((digits << shift) | (digits >> (p-shift))) & full
            if support == full:
                break
        outputs.append(support)
    holes = sum(p-output.bit_count() for output in outputs)
    if not max(0, p-1+len(slopes)-n) <= holes <= bound:
        raise ArithmeticError("exact hole count disagrees with the incidence or blocking bound")
    return outputs, n, bound


def profile(points, p, row_count):
    rows = affine_rows(points, p, row_count)
    supports = [0]*p
    ranked = []
    incidence_bound = (row_count-len(rows))*p*p
    pair_count = 0
    complete_rows = 0
    for row, slopes in rows.items():
        outputs, n, bound = row_outputs(slopes, p)
        counts = [mask.bit_count() for mask in outputs]
        missing = p*p-sum(counts)
        pair_count += n
        complete_rows += missing == 0
        if missing:
            ranked.append((missing, row, n, bound))
        incidence_bound += bound
        supports = [a+b for a, b in zip(supports, counts)]
    return rows, supports, sorted(ranked), pair_count, complete_rows, incidence_bound


def write_targets(path, profiles, parameters, p, row_count, limit):
    full = (1 << p) - 1
    written = 0
    with open(path, "w", encoding="ascii", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("catalogue", "row", "parameter", "digit"))
        for number, (rows, _, ranked, *_) in enumerate(profiles, 1):
            for row in chain((entry[1] for entry in ranked),
                             (row for row in range(row_count) if row not in rows)):
                outputs, _, _ = row_outputs(rows.get(row, {}), p)
                for u in parameters:
                    missing = full ^ outputs[u]
                    while missing:
                        if limit is not None and written == limit:
                            return
                        bit = missing & -missing
                        writer.writerow((number, row, u, bit.bit_length()-1))
                        written += 1
                        missing ^= bit


def self_test():
    p = 3
    for selected in range(1 << (p*p)):
        points = {(y, b) for b in range(p) for y in range(p) if selected >> (p*b+y) & 1}
        slopes = affine_rows(((y, b) for y, b in points), p, 1).get(0, {})
        outputs, n, bound = row_outputs(slopes, p)
        incidences = [[sum((y+u*b) % p == z for y, b in points)
                       for z in range(p)] for u in range(p)]
        assert outputs == [sum(1 << z for z, count in enumerate(totals) if count)
                           for totals in incidences]
        assert sum(count**2 for totals in incidences for count in totals) == (
            p*n+n*n-sum(mask.bit_count()**2 for mask in slopes.values())
        )
        assert sum(count == 0 for totals in incidences for count in totals) <= bound
    p = 41
    assert profile(((p**3*y, p**3*5) for y in range(p)), p, p**3)[1] == [p]*p
    assert profile(((p**3*y, p**3*y) for y in range(p)), p, p**3)[1][-1] == 1
    print("affine rows: exhaustive p=3 and two p=41 checks passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", action="append", nargs="+",
                        help="point files sharing a width and lower class, one group per alternative")
    parser.add_argument("--text", action="store_true", help="read pairs as lines of decimal coordinates")
    parser.add_argument("--upper-digits", type=int, default=4)
    parser.add_argument("--targets", help="CSV of exact missing triples, nearest-complete rows first")
    parser.add_argument("--limit", type=int, help="cap the number of CSV triples")
    parser.add_argument("--parameter", action="append", type=int, choices=range(41),
                        help="only export targets for these parameter classes")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
    if not args.catalogue:
        if args.self_test:
            return
        parser.error("provide at least one catalogue")
    if args.upper_digits < 1 or (args.limit is not None and args.limit < 0):
        parser.error("upper digit count must be positive and the target limit nonnegative")
    p = 41
    row_count = p**(args.upper_digits-1)
    profiles = []
    certified = set()
    for number, files in enumerate(args.catalogue, 1):
        points = chain.from_iterable(read_points(path, not args.text) for path in files)
        record = profile(points, p, row_count)
        profiles.append(record)
        rows, supports, ranked, pairs, complete, bound = record
        good = [u for u, size in enumerate(supports) if size == p*row_count]
        certified.update(good)
        print(f"catalogue {number}: {pairs} distinct pairs; "
              f"{len(rows)}/{row_count} occupied rows; {complete} complete rows")
        print(f"  support for u=0..40: {supports}")
        print(f"  missing triples: {p*p*row_count-sum(supports)} (incidence bound {bound})")
        print(f"  closest incomplete rows (holes, row, points, bound): {ranked[:5]}")
        print(f"  certified parameters: {good}")
    print(f"union of certified parameter classes: {sorted(certified)}")
    if args.targets:
        parameters = sorted(set(range(p) if args.parameter is None else args.parameter)-certified)
        write_targets(args.targets, profiles, parameters, p, row_count, args.limit)


if __name__ == "__main__":
    main()
