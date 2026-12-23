"""Prescribe exactly which triple spans can be retained. Python 3.10+, no -O."""

from itertools import permutations

from check_split_spectrum import LABELS, SPLITS, W, check_stars, dictionary, opened, ring, solutions


# Partition of slots, distinguished split, assigned splits. Bit 0 is slot 1.
PLAN = [
    ((5, 24, 34), 11, (14, 19, 22)),
    ((3, 24, 36), 14, (13, 21)),
    ((5, 18, 40), 14, (25, 11, 28)),
    ((9, 20, 34), 14, (26, 7)),
]


def transverse(s, pairs):
    return all((p & s).bit_count() == 1 for p in pairs)


def check_local(edges, words):
    for letter in ("O", "D"):
        es, labels = opened(edges, words[letter])
        assert set(labels) == {p for p in range(64) if p.bit_count() == 2}
        for s in SPLITS:
            x, moves = solutions(es, labels, s)
            if transverse(s, PLAN[0][0]):
                def parity(v):
                    return (v >> 159 ^ v >> 161) & 1

                if s == 14 or letter == "D":
                    assert parity(x) == (s == 14) and not any(map(parity, moves))
                else:
                    assert any(map(parity, moves))
            else:
                expected = 0 if s & 5 == 5 else 15
                assert (x >> 159) & 15 == expected
                assert not any((d >> 159) & 15 for d in moves)

    # For every triple test all six alternatives to summing the three rows.
    # Choose the lowest set bit of the linear form as its distinguished value.
    es, labels = opened(edges, words["D"])
    for s in range(64):
        if s.bit_count() != 3:
            continue
        for c in range(1, 64):
            if c & s != c or c == s:
                continue
            marks = [(63 ^ p) & s for p in labels]
            # Solver with shore 7 interprets 9 as free, 24 as one and 3 as zero.
            tags = [9 if (c & h).bit_count() % 2 == 0 else
                    24 if h == (c & -c) else 3 for h in marks]
            assert solutions(es, tags, 7) is None
    print("O and D parity tables, all 120 other directions excluded on open D")


def permutation(pairs, anchor):
    for perm in permutations(range(6)):
        image = [sum(1 << perm[i] for i in range(6) if p >> i & 1) for p in range(64)]
        if (set(image[q] for q in PLAN[0][0]) == set(pairs)
                and image[14] in (anchor, 63 ^ anchor)):
            return image
    raise AssertionError("no slot permutation")


def assemble(edges, words, gap):
    assert gap >= 1
    assert sorted(s for _, _, targets in PLAN for s in targets) == SPLITS
    output, changes, sites = [], {}, []
    size = 0
    for index, (pairs, anchor, targets) in enumerate(PLAN):
        assert transverse(anchor, pairs)
        image = permutation(pairs, anchor)
        seam = image[5]
        if index:
            common, = set(PLAN[0][0]) & set(pairs)
            cuts = [common]*2
        else:
            cuts = [next(iter(set(pairs) & set(p))) for p, _, _ in PLAN[1:] for _ in range(2)]
        sites.append([])
        # Piece order D, gap, O, gap, ..., O, longer gap back to D.
        # Each partition specifies two edges at each join, both with label seam.
        schedule, toggles = [], {}
        for s in (None,) + targets:
            if s:
                p, = [p for p in pairs if anchor ^ p in (s, 63 ^ s)]
                assert transverse(s, pairs)
                toggles[s] = p
            schedule.append(("O" if s else "D", s, None))
            schedule.extend(("X", None, None) for _ in range(gap))
        for j, p in enumerate(cuts):
            if j:
                schedule.append(("X", None, None))
            schedule.append(("X", None, p))
        schedule.extend(("X", None, None) for _ in range(gap))
        left, right = [], []
        for name, s, cut in schedule:
            if name == "X":
                es, labels = W, LABELS[76:86]
                inp, out = (2, 3), (0, 4)
            else:
                es, labels = edges[:159]+edges[161:], words[name][:159]+words[name][161:]
                inp, out = (2, 34), (110, 93)
            if s:
                changes[s] = (range(len(output), len(output)+len(es)), toggles[s])
            vertices = sorted({v for edge in es for v in edge})
            relabel = dict(zip(vertices, range(size, size+len(vertices))))
            size += len(vertices)
            left.append(tuple(map(relabel.get, inp)))
            right.append(tuple(map(relabel.get, out)))
            if cut:
                edge_id = next(i for i, p in enumerate(labels) if image[p] == cut)
                sites[index].append(len(output) + edge_id)
            output.extend((relabel[u], relabel[v], image[p])
                          for (u, v), p in zip(es, labels, strict=True))
        for a, b in zip(right, left[1:]+left[:1], strict=True):
            output.extend((u, v, seam) for u, v in zip(a, b, strict=True))

    for i, j in zip(sites[0], sum(sites[1:], []), strict=True):
        u, v, p = output[i]
        a, b, q = output[j]
        assert p == q
        output[i], output[j] = (u, a, p), (v, b, p)
    assert size == 1700 + 144*gap and len(output)*2 == size*3
    graph = [(u, v) for u, v, _ in output]
    assert len(set(map(frozenset, graph))) == len(graph)
    assert all(u != v for u, v in graph)
    initial = [p for _, _, p in output]
    check_stars(graph, initial)
    return size, graph, initial, changes


def possible(size, graph, labels, s):
    """Fixed one-edges contribute even parity in each crossing component."""
    parent = list(range(size))

    def root(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    for (u, v), p in zip(graph, labels, strict=True):
        if (p & s) not in (0, p):
            a, b = root(u), root(v)
            if a != b:
                parent[a] = b
    # Endpoints of fixed one-edges may have been merged earlier.
    charge = bytearray(size)
    for (u, v), p in zip(graph, labels, strict=True):
        if not (p & s):
            charge[root(u)] ^= 1
            charge[root(v)] ^= 1
    return not any(charge)


def main():
    edges = ring()
    words = dictionary(edges)
    check_local(edges, words)
    size, graph, initial, changes = assemble(edges, words, 1)
    for mask in range(1024):
        labels = initial.copy()
        for i, s in enumerate(SPLITS):
            if mask >> i & 1:
                positions, p = changes[s]
                for j in positions:
                    if (labels[j] & p).bit_count() == 1:
                        labels[j] ^= p
        check_stars(graph, labels)
        failures = sum(1 << i for i, s in enumerate(SPLITS)
                       if not possible(size, graph, labels, s))
        assert failures == mask, (mask, failures)
    print(size, "vertices,", len(graph), "edges, all 1024 prescribed failure sets verified")


if __name__ == "__main__":
    main()
