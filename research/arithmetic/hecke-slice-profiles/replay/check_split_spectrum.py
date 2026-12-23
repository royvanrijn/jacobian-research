"""Exact ranks for cyclic words of arbitrary length. Python 3.10+, no -O."""

from itertools import combinations

from check_split_rank import (
    SPLITS, check_stars, complement_rows, echelon, joint_lift, relations,
    solutions, span, witness_data,
)
from check_split_three import ALPHABET, LABELS, W, WORDS, ring


def decode(text):
    return [ALPHABET[int(digit, 16)] for digit in text]


def tau(word):
    # Simultaneously exchange (13)(26)(45) in one period.
    perm = [2, 5, 0, 4, 3, 1]
    return [sum(1 << perm[i] for i in range(6) if p >> i & 1) for p in word]


def dictionary(edges):
    # Exchange slots 1 and 3 along just one alternating eight-cycle.
    cycle = [77, 78, 79, 84, 81, 83, 80, 82]
    b = LABELS.copy()
    for i, v in enumerate(cycle):
        j = next(j for j, edge in enumerate(edges) if set(edge) == {cycle[i-1], v})
        assert b[j] & 5 == (1 if i % 2 == 0 else 4)
        b[j] ^= 5
    c = decode(
        "c970bad5864ee13342ee241e3257bac1894062dd66622dde236d9bb"
        "15596bb296abb259616d29b11999bb1388b333b88833b888b33bbbc"
        "367825da0149e111b49e9b4e6c54666bc5411e994b11b4ebb1111bb"
    )
    d = decode(
        "3b7895da02e441cce6446e14c6a795310be826dd22266dd46c2db99"
        "1aab2996b25996ab212d6b981bbb3980cc97703ccc079ccc3079998"
        "0adc5276314be11194beb94eb883aab488322eee332234e33111133"
    )
    return dict(O=LABELS, A=tau(LABELS), B=b, C=c, D=d)


def opened(edges, word):
    return (edges[:159] + [(v,) for edge in edges[159:161] for v in edge] + edges[161:],
            word[:159] + [p for p in word[159:161] for _ in range(2)] + word[161:])


def candidates(edges, word):
    # Individual feasibility on an open period is only a necessary test.
    es, labels = opened(edges, word)
    rows, readings, values = witness_data(es, labels)
    return {u for u in relations(values) if joint_lift(readings, rows, [u], len(es))}


def system(edges, words, closed, spacer=False):
    """Use ONE coefficient vector on the six rows for all the pieces."""
    es, labels = [], []
    pieces = [(edges, word) if closed else opened(edges, word) for word in words]
    if spacer:
        assert closed and edges[76:86] == [(52+v, 52+w) for v, w in W]
        assert set(LABELS[76:86]) == {5, 24, 34}
        pieces.append((W + [(0, 2), (4, 3)], LABELS[76:86] + [5, 5]))
    for i, (piece, pairs) in enumerate(pieces):
        check_stars(piece, pairs)
        start = len(es)
        es.extend(tuple(v + 200*i for v in edge) for edge in piece)
        labels.extend(pairs)
        if closed and i:
            # Append a parity equation equating corresponding closing bits.
            # The two closing edges are never equated with each other.
            seam = 159 if i < len(words) else 10
            for bit in (0, 1):
                equation = (200*len(pieces) + 2*i + bit,)
                es[159+bit] += equation
                es[start+seam+bit] += equation
    readings = [solutions(es, labels, s) for s in SPLITS]
    assert all(readings)
    return readings, echelon(complement_rows(labels)), len(es)


def attainable(data, allowed, k):
    """Can ten simultaneous choices have rank at most k modulo the rows?"""
    readings, rows, width = data

    def extend(options, chosen, sums):
        if not options:
            return True
        for u in options[0]:
            extra = [u ^ v for v in sums]
            if not all(v in allowed for v in extra):
                continue
            if joint_lift(readings, rows, chosen+[u], width):
                if extend(options[1:], chosen+[u], sums+extra):
                    return True
        return False

    # Greedy basis positions padded up to k. Every other position has to
    # depend on earlier basis positions via a jointly feasible relation.
    for pivots in combinations(range(10), k):
        options = []
        for i in range(10):
            if i not in pivots:
                masks = [u ^ (1 << i) for u in span(1 << j for j in pivots if j < i)]
                options.append([u for u in masks if u in allowed])
        if all(options) and extend(sorted(options, key=len), [], [0]):
            return True
    return False


def predicted(names):
    if names == "A":
        return 3
    if names == "D":
        return 8
    if "D" in names:
        return 9 + int("A" in names and "C" in names)
    if "C" in names:
        return 7 + int("A" in names)
    return 3 + int("A" in names) + 2*int("B" in names)


def check_radii(edges):
    def inside(pieces, root, size):
        seen = {root}
        for _ in range(11):
            seen |= {v for e in pieces if seen.intersection(e) for v in e}
        assert len(seen) == size == len(set(sum(pieces, ())))

    assert all(not ({2, 3}.intersection(e) and {0, 4}.intersection(e)) for e in W)
    adjacent = [(i+m, j+m) for m in (120, 130) for i, j in W]
    inside(adjacent + [(120, 132), (124, 133)], 120, 16)
    inside(edges[:159] + edges[161:] + adjacent +
           [(120, 2), (124, 34), (110, 132), (93, 133)], 52, 126)


def flipped(word, mask):
    """The subgroup fixing each spacer pair. Bits of mask index the pairs."""
    out = word.copy()
    for i, pair in enumerate((5, 24, 34)):
        if mask >> i & 1:
            out = [p ^ pair if (p & pair).bit_count() == 1 else p for p in out]
    return out


def parity_system(edges, words, spacer):
    # For each open period the stubs at 159..162 come in the order
    # out1, in1, out2, in2. Add equations equating the outgoing sums.
    es, labels = [], []
    m = 200*len(words)
    for i, word in enumerate(words):
        piece, pairs = opened(edges, word)
        start = len(es)
        es.extend(tuple(v + 200*i for v in edge) for edge in piece)
        labels.extend(pairs)
        if i:
            for j in (159, 161):
                es[start+j] += (m+i,)
                es[j] += (m+i,)
    if spacer:
        # One reference copy of X with its ports closed in pairs. Set
        # its bits equal to the first period's two outgoing bits.
        base = m+20
        piece = W + [(0, 2), (4, 3)]
        pairs = LABELS[76:86] + [5, 5]
        check_stars(piece, pairs)
        es.extend(tuple(v+base for v in edge) for edge in piece)
        labels.extend(pairs)
        for i, j in enumerate((159, 161)):
            es[j] += (base+10+i,)
            es[-2+i] += (base+10+i,)
    readings = [solutions(es, labels, s) for s in SPLITS]
    assert all(readings)
    return readings, echelon(complement_rows(labels)), len(es)


def check_all_flips(edges):
    words = [flipped(LABELS, i) for i in range(8)]
    feasible = [candidates(edges, w) for w in words]
    for word in words:
        assert word[159:161] == [5, 5]
        piece, labels = opened(edges, word)
        for split in SPLITS:
            if all((split & p).bit_count() == 1 for p in (5, 24, 34)):
                continue
            x, moves = solutions(piece, labels, split)
            expected = 0 if split & 5 == 5 else 15
            assert (x >> 159) & 15 == expected
            assert not any((d >> 159) & 15 for d in moves)

    # Every support contains an affine basis and is contained in its
    # affine span. Translate a basis by each of its members to deduplicate.
    lower, upper = set(), set()
    for t in range(4):
        for basis in combinations(range(1, 8), t):
            h = tuple(sorted(span(basis)))
            if len(set(h)) != 1 << t:
                continue
            if t == 0:
                k = 3
            elif t == 1:
                k = 4 if 7 in h else 5 if 2 in h else 6
            elif t == 2:
                k = 8 - (7 in h) - (2 in h)
            else:
                k = 8
            points = (0,) + basis
            b = min(tuple(sorted(x ^ y for x in points)) for y in points)
            if b not in lower:
                data = parity_system(edges, [words[i] for i in b], False)
                allowed = set.intersection(*(feasible[i] for i in b))
                assert not attainable(data, allowed, k-1), (b, k)
                lower.add(b)
            if h not in upper:
                data = parity_system(edges, [words[i] for i in h], True)
                allowed = set.intersection(*(feasible[i] for i in h))
                assert attainable(data, allowed, k), (h, k)
                upper.add(h)
    assert (len(lower), len(upper)) == (22, 16)
    print("All local alignments: 22 affine basis tests, 16 subspace tests")



def main():
    edges = ring()
    assert edges[159:161] == [(110, 2), (93, 34)]
    labels = dictionary(edges)
    assert all(v[159:161] == [5, 5] for v in labels.values())
    feasible = {name: candidates(edges, v) for name, v in labels.items()}

    def certify(names, k):
        allowed = set.intersection(*(feasible[i] for i in names))
        words = [labels[i] for i in names]
        assert not attainable(system(edges, words, False), allowed, k-1), names
        assert attainable(system(edges, words, True, spacer=True), allowed, k), names

    for n in range(1, 6):
        line = []
        for subset in combinations(labels, n):
            names = "".join(subset)
            k = predicted(names)
            certify(names, k)
            line.append(f"{names}={k}")
        print(*line)

    # The final link from eight to nine.
    labels["G"] = tau(labels["D"])
    assert labels["G"][159:161] == [5, 5]
    feasible["G"] = candidates(edges, labels["G"])
    certify("DG", 9)
    assert set(LABELS) == set(ALPHABET)
    check_radii(edges)
    check_all_flips(edges)

    # A shorter way of forcing ten, with a different common seam label.
    pair = [decode(WORDS[i]) for i in (1, 4)]
    assert all(v[159:161] == [3, 3] for v in pair)
    assert set.intersection(*(candidates(edges, v) for v in pair)) == {0}
    system(edges, pair, True)
    print("Alternative pair at seam mask 3: all ten possible and forced independent")


if __name__ == "__main__":
    main()
