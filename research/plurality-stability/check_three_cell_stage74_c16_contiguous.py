"""Replay all raw bins of the directed Stage 74 endpoint comparison through 12/125."""

from argparse import ArgumentParser
from fractions import Fraction
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_stage74_joint_raw as improvement
import check_three_cell_stage74_wide_angular as stage74

AMPLITUDE_EDGES = tuple(map(Fraction, ("21/250", "9/100", "19/200", "12/125")))
CENTRAL_RAW_EDGES = tuple(map(Fraction, ("47/50", "97/100", "1", "103/100", "423/400")))
MINIMUM_MARGIN = Fraction(1, 100000)

LOW_PRICES = ((4771, -1601, -30000),) * 6
# Modal, balance and raw prices share the denominator 10000.
PRICES = (
    LOW_PRICES + (
        (3511, -1140, -17663),
        (1778, -541, -2101),
        (1453, -433, 547),
        (1202, -352, 2553),
        (1148, -334, 3018),
        (865, -243, 5185),
        (657, -178, 6703),
        (636, -170, 6850),
        (636, -170, 6850),
        (636, -170, 6850),
        (636, -170, 6850),
        (636, -170, 6850),
        (636, -170, 6850),
    ),
    LOW_PRICES + (
        (3532, -1149, -17863),
        (1795, -547, -2270),
        (1459, -436, 514),
        (1163, -339, 2845),
        (1154, -336, 2931),
        (884, -250, 5048),
        (655, -175, 6814),
        (638, -171, 6850),
        (638, -171, 6850),
        (637, -171, 6850),
        (637, -171, 6850),
        (638, -171, 6850),
        (638, -171, 6850),
    ),
    LOW_PRICES + (
        (3552, -1157, -17919),
        (1809, -552, -2258),
        (1479, -443, 439),
        (1174, -344, 2905),
        (1162, -340, 2993),
        (911, -258, 4897),
        (677, -184, 6687),
        (653, -177, 6850),
        (653, -177, 6850),
        (653, -177, 6850),
        (653, -177, 6850),
        (653, -177, 6850),
        (653, -177, 6850),
    ),
)


def raw_edges(receipt_rows):
    if receipt_rows[8][:2] != (CENTRAL_RAW_EDGES[0], CENTRAL_RAW_EDGES[-1]):
        raise ValueError("Changed raw parent interval")
    edges = ([row[:2] for row in receipt_rows[:8]]
             + list(zip(CENTRAL_RAW_EDGES, CENTRAL_RAW_EDGES[1:]))
             + [row[:2] for row in receipt_rows[9:]])
    if (len(edges) != 19 or edges[0][0] != 0 or edges[-1][1] != stage74.CEILING
            or any(lo >= hi for lo, hi in edges)
            or any(hi != nxt for (_, hi), (nxt, _) in zip(edges, edges[1:]))):
        raise ValueError("Incomplete raw interval cover")
    return edges


def replay(stage, receipt_rows, strip=None):
    if (len(AMPLITUDE_EDGES) != len(PRICES) + 1
            or any(lo >= hi for lo, hi in zip(AMPLITUDE_EDGES, AMPLITUDE_EDGES[1:]))):
        raise ValueError("Incomplete amplitude strip")
    with patch.object(stage74.prior.c, "F1", stage74.FIRST):
        data = list(stage74.prepare(stage))
    data[10] = arb(improvement.LIMIT)
    data = tuple(data)

    edges = raw_edges(receipt_rows)
    finer_angular = stage74.compiler(
        stage74.wide_angular, "<refined Stage74 angular quadrature>", {"N=180": "N=360"})
    amplitude_bins = zip(AMPLITUDE_EDGES, AMPLITUDE_EDGES[1:])
    for index, ((lo, hi), prices) in enumerate(zip(amplitude_bins, PRICES, strict=True)):
        if strip is not None and strip != index:
            continue
        rows = [(*edge, *(Fraction(n, 10000) for n in triple))
                for edge, triple in zip(edges, prices, strict=True)]
        central_angular = stage74.wide_angular if index == 0 else finer_angular
        with patch.object(stage74.prior, "MARGIN", MINIMUM_MARGIN):
            with patch.object(stage74.prior.c, "angular_bonus", stage74.wide_angular):
                ordinary = stage74.prior.compare(data, lo, hi, 8000, rows[:7] + rows[13:])
            with patch.object(stage74.prior.c, "angular_bonus", central_angular):
                fine = stage74.prior.compare(data, lo, hi, 30000, rows[7:13])
        print("Stage 74 amplitude", lo, hi, "raw bins", len(rows),
              "directed minimum margin", min(ordinary, fine), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--strip", type=int, choices=range(len(PRICES)),
                        help="Replay a single indexed amplitude strip")
    args = parser.parse_args()
    ctx.prec = 128
    bound, count, _ = improvement.centered_remainder_bound()
    print("Centered remainder coefficient", bound, "directed cells", count, flush=True)
    stage, receipt_rows = stage74.read_receipt()
    replay(stage, receipt_rows, args.strip)


if __name__ == "__main__":
    main()
