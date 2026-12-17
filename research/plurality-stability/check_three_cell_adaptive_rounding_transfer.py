"""Diagnostic for THREE_CELL_CENTRED_ARC_CEILING.md: replay the stored .9325 prices and rounding charges of
THREE_CELL_ADAPTIVE_ROUNDING.md at other rates and print the reserve the existing checker computes.
Usage, from this directory: python check_three_cell_adaptive_rounding_transfer.py N [N ...]   with N = 10000 r.
Needs python-flint, NumPy and g++ with OpenMP, as the adaptive rounding checker does.  A few minutes per rate.
It proves nothing.  A negative reserve only says that these stored prices do not serve at that rate."""
import lzma
import sys
from pathlib import Path

import numpy as np
from flint import arb as R

from check_three_cell_gram_prices import mesh_width
from check_three_cell_local_rounding import large

ROOT = Path(__file__).parent
DEN = 2 ** 18

if __name__ == "__main__":
    grid = mesh_width(128, 1100)
    with lzma.open(ROOT / "three_cell_adaptive_rounding_9325_fees.xz", "rb") as f:
        price = np.frombuffer(f.read(), dtype="<i4").reshape(172, 256)
    for n in map(int, sys.argv[1:]):
        r = R(n) / 10000
        scale = R.pi().sqrt() * r / (1 - r * r).sqrt()
        caps = []
        for side in range(2):                       # least caps allowed by the two-knot variance condition
            worst = max(float(scale) * (abs(grid[j]) - abs(grid[j + 1])) ** 2 / (abs(grid[j]) + abs(grid[j + 1])) ** 2
                        for j in range(128 * side, 128 * side + 127))
            caps.append(R(str(round(worst * 1.0005 + 5e-7, 6))))
        print(n, "scale", float(scale), "caps", [float(c) for c in caps], flush=True)
        fee = R(".00036")
        row = lambda i: [fee + caps[j // 128] * int(v) ** 2 / (DEN * DEN) for j, v in enumerate(price[i])]
        large(n, costs=row, path=ROOT / "three_cell_adaptive_rounding_9325.xz", minimum=-10 ** 6)
