"""Exact vertex benchmark for product and coupled four-dimensional D900 bounds."""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from time import perf_counter
import argparse
import json

from flint import arb, ctx

from check_three_cell_d900_adaptive_price_cover_0920 import (
    RECEIPT as BASE, SOURCE, SCHUR_PENALTY, add_angular_norms, matrix, radial_data, read,
)
from check_three_cell_d900_corner_head_support import clip
from check_three_cell_d900_east_link_0920 import PERMUTATIONS, VALUE_ERROR, inherited_prices, left_bank
from check_three_cell_d900_lower_join_0920 import charged_vertices, ordered_corners, oriented_packet
from check_three_cell_d900_north_atlas_0920 import conditional_support
from check_three_cell_radial_angular_prices import enclose

DEFAULT = Path(__file__).with_name("three_cell_d900_joint_polytope_benchmark.json")

def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))

def support_rows(data):
    for v, eta, xi, c in data["cuts"]:
        v, eta, xi = (tuple(map(Q, entries)) for entries in (v, eta, xi))
        c = Q(c)
        assert conditional_support(((Q(0), Q(0)),), v, eta, xi) < enclose(c)
        yield v, eta, c

def box_rows(rect):
    n = len(rect)
    for i, (low, high) in enumerate(rect):
        assert low <= high
        e = tuple(Q(i == k) for k in range(n))
        yield tuple(-a for a in e), -low
        yield e, high

def make_enclosures(data, supports):
    rect = tuple(tuple(map(Q, row)) for row in data["first"])
    second_rect = tuple(tuple(map(Q, row)) for row in data["second"])
    first = ordered_corners(rect)
    assert first
    (a, b), (c, d) = second_rect
    second = ((a, c), (b, c), (b, d), (a, d))
    first_box, second_box = tuple(box_rows(rect)), tuple(box_rows(second_rect))
    order = (((Q(1), Q(-2)), Q(0)), ((Q(-2), Q(1)), Q(0)))
    base = tuple((n + (Q(0), Q(0)), v) for n, v in first_box + order)
    base += tuple(((Q(0), Q(0)) + n, v) for n, v in second_box)
    product_rows = list(base)
    joint_rows = []
    for v, eta, cap in supports:
        shifted = cap + max(dot(eta, p) for p in first)
        second = clip(second, v, shifted)
        product_rows.append(((Q(0), Q(0)) + v, shifted))
        joint_rows.append((tuple(-e for e in eta) + v, cap))
    product_vertices = tuple(sorted(set(x + y for x, y in product(first, second))))
    assert product_vertices
    return product_vertices, tuple(product_rows), tuple(joint_rows), base + tuple(joint_rows)

def solve(rows):
    a = [list(n) + [b] for n, b in rows]
    n = len(a)
    for col in range(n):
        piv = next((j for j in range(col, n) if a[j][col]), None)
        if piv is None:
            return None
        a[col], a[piv] = a[piv], a[col]
        divisor = a[col][col]
        for j in range(col, n + 1):
            a[col][j] /= divisor
        for row in range(n):
            if row == col:
                continue
            factor = a[row][col]
            if factor:
                for j in range(col + 1, n + 1):
                    a[row][j] -= factor * a[col][j]
                a[row][col] = Q(0)
    return tuple(r[-1] for r in a)

def vertices(rows):
    found = set()
    trials = nonsingular = total = 0
    for active in combinations(rows, 4):
        trials += 1
        z = solve(active)
        if z is None:
            continue
        nonsingular += 1
        if all(dot(n, z) <= b for n, b in rows):
            found.add(z)
            total += 1
    return tuple(sorted(found)), (trials, nonsingular, total)

def upper_data(data, replay_left):
    names = tuple(data["additional_receipts"])
    extra = tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz") for tag in names)
    bank = inherited_prices(extra)
    packets = []
    source = read(SOURCE)
    weights = []
    denominator = sum(row[2] for row in data["weights"])
    assert denominator in (16,256)
    for name, permutation, w in data["weights"]:
        assert 0 <= permutation < len(PERMUTATIONS) and w > 0
        packets.append(oriented_packet({**source, **bank[name]}, PERMUTATIONS[permutation]))
        weights.append(Q(w, denominator))
    pairs = tuple(combinations(range(len(packets)), 2))
    bounds, norms, ends = radial_data(packets, source, pairs)
    add_angular_norms(packets, norms, ends)
    c = sum(enclose(w) * row[0] for w, row in zip(weights, bounds, strict=True))
    c -= sum(enclose(weights[i] * weights[j]) * norms[i, j] for i, j in pairs)
    ell = sum((enclose(w) * row[1] for w, row in zip(weights, bounds, strict=True)),
              matrix(((0, 0, 0), (0, 0, 0))))
    a = tuple(tuple(map(Q, row)) for row in SCHUR_PENALTY)
    assert a[0][1] == a[1][0] and a[0][0] > 0 and a[0][0] * a[1][1] > a[0][1] ** 2
    return c, ell, matrix(SCHUR_PENALTY), left_bank(data, not replay_left, 1)

def evaluate(vertices_, data, pricing):
    c, ell, theta, lbank = pricing
    firsts = tuple(sorted({p[:2] for p in vertices_}))
    debt = dict(charged_vertices(firsts, lbank, data["anchors"]["first"]))
    right, charged = [], []
    for x, y, u, v in vertices_:
        beta = matrix(((x, y - x, -y), (u, v - u, -v)))
        th = theta * beta
        bound = c + sum(beta[j, k] * (th[j, k] + ell[j, k]) for j, k in product(range(2), range(3)))
        right.append(bound.upper())
        charged.append((bound + enclose(debt[x, y] + VALUE_ERROR)).upper())
    return max(right), max(charged), vertices_[charged.index(max(charged))]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, default=DEFAULT, nargs="?")
    parser.add_argument("--replay-left", action="store_true")
    args = parser.parse_args()
    ctx.prec = 500
    data = json.loads(args.input.read_text())
    t0 = perf_counter()
    supports = tuple(support_rows(data))
    t1 = perf_counter()
    product_v, product_r, joint_r, full = make_enclosures(data, supports)
    t2 = perf_counter()
    joint_v, counts = vertices(full)
    t3 = perf_counter()
    assert joint_v
    assert all(all(dot(n, p) <= v for n, v in product_r) for p in joint_v)
    touched = tuple(p for p in product_v if any(dot(n, p) > v for n, v in joint_r))
    active = tuple((n, v) for n, v in joint_r if any(dot(n, p) > v for p in product_v))
    if not active:
        assert product_v == joint_v
    excess = max(dot(n, p) - v for n, v in joint_r for p in product_v)
    t4 = perf_counter()
    screened_v, screened_counts = (vertices(product_r + active) if active else (product_v, (0, 0, len(product_v))))
    t5 = perf_counter()
    assert screened_v == joint_v
    price = upper_data(data, args.replay_left)
    t6 = perf_counter()
    prod_u, prod_charged, prod_v = evaluate(product_v, data, price)
    t7 = perf_counter()
    joint_u, joint_charged, joint_v_worst = evaluate(joint_v, data, price)
    t8 = perf_counter()
    print("first", data["first"], "second", data["second"], "historical cell", data["historical_cell"])
    print("support certification seconds", t1 - t0)
    print("product vertices", len(product_v), "geometry seconds", t2 - t1)
    print("joint vertices", len(joint_v), "active-set counts", counts, "geometry seconds", t3 - t2)
    print("largest exact joint-row excess on the product", excess, "approx.", float(excess))
    print("removed product vertices", len(touched), "violation rows", len(active), "screen seconds", t4 - t3)
    print("redundancy-screened active-set counts", screened_counts, "geometry seconds", t5 - t4)
    print("directed price seconds", t6 - t5)
    print("product right", prod_u.str(18), "charged", prod_charged.str(18),
          "argmax", tuple(map(str, prod_v)), "evaluation seconds", t7 - t6)
    print("joint right", joint_u.str(18), "charged", joint_charged.str(18),
          "argmax", tuple(map(str, joint_v_worst)), "evaluation seconds", t8 - t7)

if __name__ == "__main__":
    main()
