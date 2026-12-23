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


def all_pairs_plan():
    plan = []
    for anchor in SPLITS:
        a = [1 << i for i in range(6) if anchor >> i & 1]
        b = [1 << i for i in range(6) if not (anchor >> i & 1)]
        for k in range(3):
            pairs = tuple(a[i] | b[(i+k) % 3] for i in range(3))
            targets = tuple(min(anchor ^ p, 63 ^ anchor ^ p) for p in pairs)
            plan.append((pairs, anchor, targets))
    return plan


def splice_tree(plan):
    # For each tree edge, reserve two spacers on each side.
    cuts = [[] for _ in plan]
    links = []
    done = {0}
    while len(done) < len(plan):
        for j, (pairs, _, _) in enumerate(plan):
            if j in done:
                continue
            for i in sorted(done):
                common = set(plan[i][0]) & set(pairs)
                if common:
                    for _ in range(2):
                        links.append((i, len(cuts[i]), j, len(cuts[j])))
                        cuts[i].append(min(common))
                        cuts[j].append(min(common))
                    done.add(j)
                    break
            if j in done:
                break
        else:
            raise AssertionError("disconnected partitions")
    return cuts, links


def assemble(edges, words, gap, plan):
    assert gap >= 1
    reserved, links = splice_tree(plan)
    output, changes, sites = [], {}, []
    size = 0
    for index, (pairs, anchor, targets) in enumerate(plan):
        assert transverse(anchor, pairs)
        image = permutation(pairs, anchor)
        seam = image[5]
        cuts = reserved[index]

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
                assert (s, toggles[s]) not in changes
                changes[s, toggles[s]] = range(len(output), len(output)+len(es))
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

    for k, u_id, l, v_id in links:
        i, j = sites[k][u_id], sites[l][v_id]
        u, v, p = output[i]
        a, b, q = output[j]
        assert p == q
        output[i], output[j] = (u, a, p), (v, b, p)
    assert len(output)*2 == size*3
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


def verify(settings, size, graph, initial, changes):
    labels = initial.copy()
    for key in settings:
        p = key[1]
        for j in changes[key]:
            if (labels[j] & p).bit_count() == 1:
                labels[j] ^= p
    check_stars(graph, labels)
    failures = {s for s in SPLITS if not possible(size, graph, labels, s)}
    assert failures == {s for s, p in settings}, (settings, failures)


def main():
    edges = ring()
    words = dictionary(edges)
    check_local(edges, words)
    small = assemble(edges, words, 1, PLAN)
    assert small[0] == 1844
    switches = sorted(small[-1])
    assert [s for s, p in switches] == SPLITS
    for mask in range(1024):
        verify([key for i, key in enumerate(switches) if mask >> i & 1], *small)
    print("1844 vertices, all 1024 prescribed failure sets verified")

    large = assemble(edges, words, 1, all_pairs_plan())
    assert large[0] == 16016
    switches = sorted(large[-1])
    pairs = [p for p in range(64) if p.bit_count() == 2]
    assert switches == [(s, p) for s in SPLITS for p in pairs if (s & p).bit_count() == 1]
    verify([], *large)
    for key in switches:
        verify([key], *large)
    verify(switches, *large)
    for fixed in pairs:
        allowed = [(s, p) for s, p in switches if not fixed & p]
        assert {s for s, p in allowed} == set(SPLITS)
        verify(allowed, *large)
    print("16016 vertices, all 90 single switches, all on, all off and 15 fixed pairs verified")


if __name__ == "__main__":
    main()
