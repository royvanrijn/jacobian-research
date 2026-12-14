"""Directed replay of radial and width dependent rounding charges."""

import lzma
from pathlib import Path

import numpy as np
from flint import arb as R
from flint import ctx

from check_three_cell_gram_prices import UNIT, allowances, mesh_width
from check_three_cell_local_rounding import large
from check_three_cell_reciprocal_widths import interpolation

ROOT = Path(__file__).parent
END = 9325
DEN = 2**18


def costs(n):
    grid = mesh_width(128, 1100)
    with lzma.open(ROOT / f"three_cell_adaptive_rounding_{n}_fees.xz", "rb") as f:
        price = np.frombuffer(f.read(), dtype="<i4").reshape(172, 256)
    assert 0 < price.min() and price.max() < 4 * DEN
    r = R(n) / 10000
    scale = R.pi().sqrt() * r / (1 - r * r).sqrt()
    if n == 9310:
        assert scale < R("4.521")
        caps = [R(".00899"), R(".01013")]
        fee = R(".00039")
    elif n == 9320:
        assert scale < R("4.577")
        caps = [R(".00906"), R(".01021")]
        fee = R(".00037")
    else:
        assert n == END and scale < R("4.577")
        caps = [R(".00910"), R(".01025")]
        fee = R(".00036")
    # Verify the exact two-knot variance condition in every radial row.
    for side, cap in enumerate(caps):
        for j in range(128 * side, 128 * side + 127):
            a, b = abs(grid[j]), abs(grid[j + 1])
            assert grid[j] * grid[j + 1] > 0
            assert scale * (a - b) ** 2 < cap * (a + b) ** 2
            assert all(
                a * int(row[j]) + b * int(row[j + 1]) >= (a + b) * DEN for row in price
            )

    def row(i):
        return [
            fee + caps[j // 128] * int(v) ** 2 / (DEN * DEN)
            for j, v in enumerate(price[i])
        ]

    return row


def margins():
    allowances()
    ctx.prec = 384
    interpolation(R(".931"), R(".00013"), R(".00030"))
    assert R("8.5") * R(".001") ** 2 / (
        8 * R(".92") * (1 - R(".931") ** 2) ** R("2.5")
    ) < R(".00018")
    assert (R(".00043").sqrt() + R(".00009").sqrt()) ** 2 > 4 * R(".00018")
    assert (
        R("4.521") * 2 / 3 * R("4e-6") ** 2 * R.pi().sqrt() / 2
        < R(".00035") * R(".00035") ** 2
    )
    common = R(".00035") + R(".00031") + R(".001")
    assert R(".0026") * R(".97") - R(".00013") - R(".00024") - R(".00003") > common
    assert R(".15") - R(".11") - 18 * R(".00018") - R(".005") > common
    assert R(".2") - R(".17") > common
    end = R(".932")
    interpolation(end, R(".00015"), R(".00033"))
    chord = R(".00019")
    assert (
        R("8.5") * (end - R(".931")) ** 2 / (8 * R(".92") * (1 - end**2) ** R("2.5"))
        < chord
    )
    assert 2 * (26 - 12) == 4 * 7  # (p_left-p_common) = .0004 times 3.5
    assert (R(".00049").sqrt() + (R(".00037") - R(".00033")).sqrt()) ** 2 > 4 * chord
    assert (
        R("4.577") * 2 / 3 * R("4e-6") ** 2 * R.pi().sqrt() / 2
        < R(".00036") * R(".00035") ** 2
    )
    common = R(".00036") + R(".00031") + R(".00005")
    assert R(".0012") * R(".97") - R(".00015") - R(".00024") - R(".00003") > common
    assert R(".15") - R(".11") - 18 * chord - R(".005") > common
    assert R(".2") - R(".17") > common
    end = R(END) / 10000
    interpolation(end, R(".00015"), R(".00033"))
    assert R("8.5") * (end - R(".932")) ** 2 / (
        8 * R(".92") * (1 - end**2) ** R("2.5")
    ) < R(".000048")
    assert R(".0015") - R(".0012") > R(".00008") * R("3.5")
    assert (R(".00012").sqrt() + R(".00003").sqrt()) ** 2 > 4 * R(".000048")
    print("Continuum allowances passed", flush=True)


def ceiling(tag, residual):
    """AR2 (5) with exact vertex weights, ordering as in mesh_width."""
    assert abs(tag - R("1.1")) < R("1e-20")
    x = mesh_width(128, 1100)
    w = {}
    for i, j, k, m in [
        (33, 33, 223, 38777121),
        (33, 224, 32, 15122839),
        (34, 34, 222, 46100040),
    ]:
        a, b, l, u = x[i], x[j], x[k], x[k + 1]
        z = -a - b
        assert l < z < u
        q = [a * a * (u - l), b * b * (u - l), l * l * (u - z), u * u * (z - l)]
        for idx, t in zip((i, j, k, k + 1), q):
            w[idx] = w.get(idx, R(0)) + R(m) * t / (10**8 * sum(q))
    assert abs(sum(w.values()) - 1) < R("1e-30")
    incident = {k: R(0) for k in w}
    total = R(0)
    for k, m in [(32, 22469), (33, 641581), (222, 50471), (223, 1445337)]:
        assert x[k] * x[k + 1] > 0
        lam = R(m) / 10**8
        total -= lam
        for j in (k, k + 1):
            incident[j] += lam / (x[k + 1] - x[k])
    r = R(".932")
    g = R.pi().sqrt() * r * tag / (1 - r * r).sqrt()
    for k, p in w.items():
        assert p > 0
        total += p * (R(int(residual[k])) / UNIT + R(".000001") - R(".00037") * tag)
        total += (x[k] * incident[k]) ** 2 / (4 * g * p)
    print("Fixed pair prices, ceiling for any rounding", total, flush=True)
    assert total < R(".001607")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    margins()
    tags, residual = large(
        9310,
        costs=costs(9310),
        path=ROOT / "three_cell_adaptive_rounding_9310.xz",
        minimum=26,
    )
    # Use the same repaired charges on the pure triple, disabling the redistribution.
    i = 108
    assert len(tags) == 172 and abs(tags[i] - R("1.4")) < R("1e-20")
    assert R(3) / UNIT + 2 * 172 * 64 / R(2**36) < R(".000001")
    pure = R(int(residual[i, 0]) + 2 * int(residual[i, -1])) / (3 * UNIT)
    loss = tags[i] * ((R(".00899") + 2 * R(".01013")) / 3 + R(".00039"))
    print(
        "Fixed charges at pure triple, upper bound",
        pure - loss + R(".000001"),
        flush=True,
    )
    assert pure - loss + R(".000001") < R("-.00347")
    tags, residual = large(
        9320,
        costs=costs(9320),
        path=ROOT / "three_cell_adaptive_rounding_9320.xz",
        minimum=15,
    )
    ceiling(tags[99], residual[99])
    large(
        END,
        costs=costs(END),
        path=ROOT / f"three_cell_adaptive_rounding_{END}.xz",
        minimum=12,
    )
