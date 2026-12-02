#!/usr/bin/env python3
"""Generate certified sine-square bins for the factorial phase-energy replay."""

import argparse
import subprocess

from erdos404_certified_cyclic_fourier import POWER_SCALE, primitive_root, round_scaled

GRID = 2**15
ENERGY_SCALE = 2**22


def phase_table():
    c, d = primitive_root(GRID)
    a, b = POWER_SCALE, 0
    denominator = 2 * POWER_SCALE
    error = 8 * GRID
    bounds = []
    for k in range(GRID//2 + 1):
        if k in (0, GRID//2):
            lo = hi = 0 if k == 0 else ENERGY_SCALE
        else:
            lo = max(0, (POWER_SCALE - a - error) * ENERGY_SCALE // denominator)
            hi = min(ENERGY_SCALE, ((POWER_SCALE - a + error) * ENERGY_SCALE
                                    + denominator - 1) // denominator)
        bounds.append(f"{lo} {hi}\n")
        a, b = (round_scaled(a*c - b*d, POWER_SCALE),
                round_scaled(a*d + b*c, POWER_SCALE))
    return "".join(bounds)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=".scratch/verify_erdos404_virtual_phase_energy")
    parser.add_argument("parameters", nargs="+")
    args = parser.parse_args()
    payload = phase_table() if args.parameters[0] == "scan" else None
    subprocess.run([args.binary, *args.parameters], input=payload, text=True, check=True)


if __name__ == "__main__":
    main()
