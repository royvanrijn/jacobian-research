"""Directed two-block angular compatibility checks on aligned-arc obstructions."""

import argparse
from fractions import Fraction
import json

from flint import arb, ctx

from check_three_cell_compatible_polar import PRECISION, polar_head, validate_profile
from check_three_cell_equal_pair_aligned import INPUT, REFINED_INPUT


def enclose(value):
    return arb(value.numerator) / value.denominator


def survival_probability(x, scale):
    if x == 0:
        return arb(0)
    return (-enclose(x).log() / scale).gamma_upper(arb(3) / 2, regularized=1)


def block_caps(survival, widths, cuts, scale):
    # Refine the original exact step intervals by the finitely many block cuts.
    edges = sorted(set(survival).union(cuts), reverse=True)
    tails = {x: survival_probability(x, scale) for x in edges}
    caps = [[enclose(p).sin_pi() / arb.pi() for p in row] for row in widths]
    blocks = [[arb(0) for _ in range(3)] for _ in range(len(cuts) - 1)]
    index = block = 0
    for upper, lower in zip(edges[:-1], edges[1:], strict=True):
        while upper <= survival[index + 1]:
            index += 1
        while upper <= cuts[block + 1]:
            block += 1
        mass = tails[upper] - tails[lower]
        assert mass > 0
        for i in range(3):
            blocks[block][i] += mass * caps[index][i]
    return blocks


def angular_loss(scale, rho, blocks):
    total = [sum(col) for col in zip(*blocks, strict=True)]
    assert all(value > 0 for value in total)
    gram = [[arb(0) for _ in range(3)] for _ in range(3)]
    for row in blocks:
        ratio = [b / a for b, a in zip(row, total, strict=True)]
        weight = sum(ratio)
        assert weight > 0
        for i in range(3):
            for j in range(3):
                gram[i][j] += ratio[i] * ratio[j] / weight
    lam = []
    for i, j, k in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
        lam.append(gram[i][i] - gram[i][j] - gram[i][k] + gram[j][k])
    numerator = sum(x * a**2 for x, a in zip(lam, total, strict=True))
    assert numerator > 0
    factor = arb.pi() * rho * scale**3 / (2 * (1 - rho**2)**2)
    return (factor * numerator / (1 + max(x.upper() for x in lam))).lower()


def verify(path, loss_floor, deficit_floor, *, boundary_safe=False):
    record = json.loads(path.read_text())
    rate = Fraction(record["rate"])
    rho = enclose(rate)
    survival = tuple(map(Fraction, record["survival"]))
    singled = tuple(map(Fraction, record["single_label_mass"]))
    widths = [(x, (1 - x) / 2, (1 - x) / 2) for x in singled]
    validate_profile(survival, widths)
    excess, _ = polar_head(rho, record["order"], survival, widths)
    scale = 1 - rho
    if boundary_safe:
        assert all(max(row) <= Fraction(1, 2) for row in widths)
        scale = (1 - rho**2) / (1 + 2 * rho / 3)
    loss = angular_loss(scale, rho, block_caps(survival, widths, (1, rate, 0), scale))
    assert excess > 0
    assert loss > enclose(loss_floor)
    assert loss - excess > enclose(deficit_floor)
    print(path.name, "aligned excess", excess, "two-block loss lower", loss,
          "ordinary deficit lower", (loss - excess).lower(), flush=True)


if __name__ == "__main__":
    ctx.prec = PRECISION
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--boundary-safe", action="store_true")
    if parser.parse_args().boundary_safe:
        verify(REFINED_INPUT, Fraction("5.75e-7"), Fraction("5.59e-7"), boundary_safe=True)
        verify(INPUT, Fraction("1.10e-6"), Fraction("9.43e-7"), boundary_safe=True)
    else:
        verify(REFINED_INPUT, Fraction("3.58e-7"), Fraction("3.43e-7"))
        verify(INPUT, Fraction("6.88e-7"), Fraction("5.27e-7"))
