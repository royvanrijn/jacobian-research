"""Both sharp endpoints on the same snarks, Python 3.10+ without -O."""

from check_petersen_splits import graph
from check_split_rank import (
    W, SPLITS, check_stars, complement_rows, echelon, span, witness_data, relations, solutions,
)
from check_split_snarks import X_PORTS, geometry, check_petersen_boundary

# Slot masks on R (76), X (10), S (73), then the six joining edges.
LABELS = [
    36, 24, 18, 3, 34, 33, 40, 12, 20, 17, 10, 48, 48, 5, 9, 9, 10, 6, 48, 48,
    6, 10, 5, 48, 9, 6, 12, 18, 34, 33, 36, 5, 20, 24, 10, 3, 17, 6, 40, 40,
    17, 17, 17, 6, 6, 40, 40, 48, 6, 9, 17, 40, 24, 34, 34, 5, 12, 12, 24, 17,
    34, 34, 6, 24, 17, 33, 34, 34, 6, 12, 24, 17, 5, 17, 40, 6,
    24, 34, 34, 5, 24, 24, 24, 5, 34, 34,
    5, 24, 24, 34, 34, 34, 5, 5, 24, 24, 24, 5, 34, 34, 24, 24, 24, 5, 5, 34,
    34, 34, 34, 6, 17, 9, 40, 12, 36, 20, 18, 3, 33, 5, 48, 24, 10, 5, 5, 5,
    34, 48, 24, 10, 24, 34, 48, 10, 10, 5, 48, 48, 10, 10, 10, 5, 5, 48, 5, 48,
    48, 10, 10, 10, 5, 5, 48, 48, 5, 48, 10, 5, 5,
    5, 5, 5, 5, 5, 5,
]
CYCLES = [
    0x12E00000000AB34B071F300F12C284,
    0x150000000400160C94A114012C33E000025C000097,
    0x12E000000006A10B0C2A000F12C284,
]
# One of the three cycles and a mask on the first five complement rows.
SHIFTS = [(0, 1), (0, 2), (0, 23), (1, 2), (0, 15),
          (0, 4), (1, 4), (0, 30), (2, 8), (2, 16)]


# Five alternative labellings, one digit per edge in increasing pair-mask order.
ALPHABET = sorted(m for m in range(64) if m.bit_count() == 2)
WORDS = [
    (
        "19dbc28634e55077ea55ae057a6dc21039eb4a88444aa885a7489cc"
        "06694cca942cca694048a9c00999cc0099c000c99733c777c33cccb"
        "368724da1059e000c59e9c5e6b45666cb4144e661c44c5ecc0000cc"
    ),
    (
        "19dbc28634e55077ea55ae057a6dc21039eb4a88444aa885a7489cc"
        "06694cca942cca694048a9cb09991cb099cbb019973dc77713dcccb"
        "368724da1059e000c59e9c5ee045eee104144eee114415e11000011"
    ),
    (
        "b981cad4765ee03352ee250e3248cab0795162dd66622dde236d9cc"
        "04496cc296acc249606d29c10999bc1733c887b33901c999b01ccc1"
        "74d3a682b0e95000ce959ce5506e555b06b66555bb66be5bb0000bb"
    ),
    (
        "7cd39682ba5ee01154ee450e142d9670bc53a488aaa4488e41a8c99"
        "022ca994ca69942ca0a84c930ccc793b119ddb711c039ccc7039993"
        "b2816ad470ec50009ec5c9e550ae55570a7aa55577aa7e577000077"
    ),
    (
        "3c8794da12e550bbe6556e05b6a894301ce726dd22266dd56b2dc99"
        "0aac2996c24996ac202d6c970ccc3971bb98813bbc079ccc3079997"
        "1adb4286305ce00095cec95ee025eee302322eee332235e33000033"
    ),
]


def ring():
    base = list(graph(False))
    assert base[76:] == [(34, 2), (45, 12)]
    rest = [e for e in base if 16 not in e and 51 not in e]
    pieces = [(base[:76], base[76:], 0), (W, X_PORTS, 52),
              (rest, ((3, 8), (33, 50)), 60)]
    es = []
    for edges, pairs, offset in pieces:
        ids = sorted(set(sum(edges, ())))
        local = [(ids.index(a), ids.index(b)) for a, b in edges]
        ends = tuple(tuple(ids.index(v) for v in pair) for pair in pairs)
        geometry(local, ends, len(ids))
        es.extend((offset + a, offset + b) for a, b in edges)
    es.extend([(110, 2), (93, 34), (12, 54), (45, 55), (52, 63), (56, 68)])
    assert len(set(sum(es, ()))) == 110 and len(es) == len(LABELS) == 165
    assert len({frozenset(e) for e in es}) == 165
    check_stars(es, LABELS)
    return es


def both_ends(es, opened):
    # Paths between dangling ends must use at least five internal edges.
    ports = [e[0] for e in opened if len(e) == 1]
    assert len(ports) == len(set(ports)) == 4
    for v in ports:
        seen = {v}
        for _ in range(4):
            seen |= {u for e in opened if seen.intersection(e) for u in e}
        assert seen.intersection(ports) == {v}

    common = set(range(1024))
    boundary = [0, 0, 3, 1, 0, 0, 0, 3, 3, 3]
    for word, count in zip(WORDS, [32, 8, 4, 2, 1], strict=True):
        labels = [ALPHABET[int(c, 16)] for c in word]
        assert len(labels) == len(es) and labels[159:161] == [3, 3]
        check_stars(es, labels)
        for split, bits in zip(SPLITS, boundary, strict=True):
            z, ds = solutions(es, labels, split)
            moves = echelon([(d >> 159) & 3 for d in ds])
            assert bits ^ ((z >> 159) & 3) in span(moves)
        _, _, values = witness_data(opened, labels[:159] + [3]*4 + labels[161:])
        common.intersection_update(relations(values))
        assert len(common) == count
    assert common == {0}
    print("Five compatible open pieces exclude every nonempty relation")


def main():
    check_petersen_boundary()
    es = ring()
    rows = complement_rows(LABELS)
    assert len(echelon(rows + CYCLES)) == 8
    for x in CYCLES:
        assert x.bit_length() <= len(es)
        odd = 0
        for i, (a, b) in enumerate(es):
            if x >> i & 1:
                odd ^= (1 << a) ^ (1 << b)
        assert not odd
    for s, (which, mask) in zip(SPLITS, SHIFTS, strict=True):
        z = CYCLES[which] ^ span(rows[:5])[mask]
        for j, p in enumerate(LABELS):
            if s & p in (0, p):
                assert z >> j & 1 == int(not s & p)
    print("All ten splits covered by three cycles using 6, 2 and 2 shifts")
    # Open at S to R. Its four dangling edges have independent bits.
    opened = es[:159] + [(u,) for e in es[159:161] for u in e] + es[161:]
    for edges in (es, opened):
        _, _, values = witness_data(edges, LABELS[:159] + [5]*(len(edges)-159))
        assert values[0] and len(set(values)) == 1
    both_ends(es, opened)
    print("One common nonzero residue after pooling directions, closed and open")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
