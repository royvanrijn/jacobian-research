"""Ten split witnesses on the two Petersen counterexamples, Python 3.10+.

Run this file without -O. Everything is over F_2. Bit i is coordinate i.
No graph library, optimisation solver or external input is needed.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import prod

from check_petersen_splits import graph
from check_snark_transfer import PAIRS, covers

SPLITS = [i for i in range(32) if i.bit_count() == 3]
W = list(graph(False))[:10]
PORTS = (2, 0, 3, 4)
CENTRE = (3, 12, 48)


def reduce_mod(x, basis):
    for v in basis:
        x = min(x, x ^ v)
    return x


def echelon(rows):
    basis = []
    for row in rows:
        pivot = reduce_mod(row, basis)
        if pivot:
            basis.append(pivot)
            basis.sort(reverse=True)
    return basis


def span(rows):
    out = [0]
    for v in rows:
        out += [x ^ v for x in out]
    return out


def solutions(edges, labels, split):
    """Solve the fixed bits and the vertex equations. A port has one end."""
    rhs = fixed = 0
    cols, kernel = {}, []
    for j, (edge, label) in enumerate(zip(edges, labels, strict=True)):
        if label & split == label:
            continue
        vector = sum(1 << v for v in edge)
        bits = 1 << j
        if not (label & split):
            rhs ^= vector
            fixed |= bits
            continue
        while vector and vector.bit_length() in cols:
            v, b = cols[vector.bit_length()]
            vector ^= v
            bits ^= b
        if vector:
            cols[vector.bit_length()] = vector, bits
        else:
            kernel.append(bits)
    while rhs:
        if rhs.bit_length() not in cols:
            return None
        v, b = cols[rhs.bit_length()]
        rhs ^= v
        fixed ^= b
    return fixed, kernel


def complement_rows(labels):
    return [sum(1 << j for j, pair in enumerate(labels) if not pair & (1 << i))
            for i in range(6)]


def check_stars(edges, labels):
    incident = defaultdict(list)
    for edge, label in zip(edges, labels, strict=True):
        assert label in PAIRS
        for v in edge:
            incident[v].append(label)
    for a, b, c in incident.values():
        assert a | b | c == 63


def witness_data(edges, labels):
    check_stars(edges, labels)
    rows = echelon(complement_rows(labels))
    assert len(rows) == 5
    readings = [solutions(edges, labels, s) for s in SPLITS]
    assert all(readings)
    directions = echelon(rows + [d for _, ds in readings for d in ds])
    values = [reduce_mod(x, directions) for x, _ in readings]
    return rows, readings, values


def relations(values):
    """Retain masks, even for dependent vectors."""
    return [i for i, x in enumerate(span(values)) if not x]


def joint_lift(readings, rows, relations_basis, width):
    # A column for a direction at i has a copy in every equation using i.
    def column(x, i):
        return sum(x << (width*j) for j, mask in enumerate(relations_basis)
                   if mask >> i & 1)

    rhs, generators = 0, []
    for i, (x, ds) in enumerate(readings):
        rhs ^= column(reduce_mod(x, rows), i)
        for v in ds:
            generators.append(column(reduce_mod(v, rows), i))
    basis = echelon(generators)
    return 0 if reduce_mod(rhs, basis) else 1 << (len(generators)-len(basis))


# On W record exactly which four bits can be supplied for each split.
@cache
def restrictions(row):
    table = []
    for split in SPLITS:
        result = solutions(W + [(v,) for v in PORTS], row, split)
        if result is None:
            return None
        x, ds = result
        table.append({(x >> 10) ^ v for v in span([d >> 10 for d in ds])})
    return table


def four_poles():
    table = defaultdict(list)
    count = 0
    for a, b in product(PAIRS, repeat=2):
        for row in covers(W, PORTS, a, b):
            count += 1
            if restrictions(row):
                table[row[-4:]].append(row)
    print("W rows, retained, boundary words", count, sum(map(len, table.values())), len(table))
    return table


def boundaries(table, crossed):
    # The outgoing blue pair of one block determines the next red pair.
    steps = defaultdict(list)
    for r1, b1, top, link in table:
        for bot in PAIRS:
            if top & bot:
                continue
            green = 63 ^ top ^ bot
            if green not in CENTRE:
                continue
            for r2 in PAIRS:
                b2 = r2 ^ link ^ bot
                if (link, bot, b2, r2) in table:
                    steps[green, r1, r2].append((link, top, bot, green, b1, b2))

    def extend(data, start, red):
        i = len(data) // 6
        if i == 3:
            if red == start:
                yield data
            return
        for step in steps[(CENTRE[i],) + red]:
            blue = step[4:]
            if crossed and i == 0:
                blue = blue[::-1]
            yield from extend(data + step, start, blue)

    for red in product(PAIRS, repeat=2):
        yield from extend((), red, red)


def contraction(edges):
    # Contract each W, leaving the three subdivision vertices and the centre.
    def vertex(v):
        if v == 51:
            return 9
        return 3*(v//17) + (v % 17)//8

    outer = [(u, v) for i, (u, v) in enumerate(edges) if i % 26 >= 20]
    small = [(vertex(u), vertex(v)) for u, v in outer]
    ports = [tuple(next(j for j, e in enumerate(outer) if offset+v in e) for v in PORTS)
             for offset in (0, 8, 17, 25, 34, 42)]
    return small, ports


def project(bits, indices):
    return sum(((bits >> j) & 1) << i for i, j in enumerate(indices))


def survivors(small, ports, data, options):
    # One bit per Cartesian product element. First W varies fastest.
    size = prod(map(len, options))
    valid = (1 << size) - 1
    for si, split in enumerate(SPLITS):
        result = solutions(small, data, split)
        if result is None:
            return
        x, ds = result
        stride = 1
        tables = []
        for rows in options:
            block = stride * len(rows)
            repeated = ((1 << size)-1) // ((1 << block)-1)
            mask = ((1 << stride)-1) * repeated
            by_word = [0]*16
            for row in rows:
                for word in restrictions(row)[si]:
                    by_word[word] |= mask
                mask <<= stride
            tables.append(by_word)
            stride = block
        allowed = 0
        for diff in span(ds):
            subset = valid
            for by_word, indices in zip(tables, ports):
                subset &= by_word[project(x ^ diff, indices)]
                if not subset:
                    break
            allowed |= subset
        valid = allowed
        if not valid:
            return
    while valid:
        index = (valid & -valid).bit_length()-1
        valid &= valid-1
        labels = []
        for i, rows in enumerate(options):
            index, pos = divmod(index, len(rows))
            labels.extend(rows[pos][:10])
            if i % 2:
                j = 6*(i//2)
                labels.extend(data[j:j+6])
        yield tuple(labels)


def profile(edges, labels):
    rows, readings, values = witness_data(edges, labels)
    rel = relations(values)
    checks = echelon(sum(1 << i for i, s in enumerate(SPLITS) if s & p in (0, p))
                     for p in PAIRS)
    assert len(checks) == 5 and set(span(checks)) <= set(rel)
    wt2 = [v for v in rel if v.bit_count() == 2]
    assert len(rel) in (32, 64)
    if len(rel) == 32:
        assert not wt2
    else:
        assert len(wt2) == 3 and (wt2[0] | wt2[1] | wt2[2]).bit_count() == 6
        assert set(span(checks + wt2[:1])) == set(rel)
    assert joint_lift(readings, rows, echelon(rel), len(edges)) == 1
    return len(echelon(values)), len(set(values))


def census(crossed, table):
    edges = list(graph(crossed))
    small, ports = contraction(edges)
    counts, seen = Counter(), set()
    raw = normal = candidates = 0
    for data in boundaries(table, crossed):
        raw += 1
        # The remaining symmetry swaps the two slots in each central pair.
        first = [next(p & a for a in data if p & a not in (0, p)) for p in CENTRE]
        if any(t > (p ^ t) for t, p in zip(first, CENTRE)):
            continue
        normal += 1
        options = [table[tuple(data[j] for j in js)] for js in ports]
        candidates += prod(map(len, options))
        for labels in survivors(small, ports, data, options):
            assert labels not in seen
            seen.add(labels)
            counts[profile(edges, labels)] += 1
    print("crossed", crossed, "boundary words", raw, normal, "candidates", candidates,
          "rank and cosets", counts)
    assert (raw, normal) == (680, 85)
    assert candidates == (440128 if crossed else 440896)
    assert counts == Counter({(5, 10): 192, (4, 7): int(not crossed)})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    table = four_poles()
    for crossed in (False, True):
        census(crossed, table)
