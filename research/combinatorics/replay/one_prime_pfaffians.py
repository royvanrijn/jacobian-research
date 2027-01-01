"""Exact finite checks for ONE_PRIME_PFAFFIANS.md. No arithmetic oracle."""

from collections import Counter
from itertools import combinations, product


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in basis:
                basis[i] = row
                break
            row ^= basis[i]
    return len(basis)


def invertible(indices, entries):
    """Eliminate on the whole alternating submatrix, without the Pfaffian."""
    rows = (sum(entries.get(tuple(sorted((i, j))), 0) << b
                for b, j in enumerate(indices)) for i in indices)
    return int(rank(rows) == len(indices))


A = ((3, 1, 2, 1), (1, 2, 3, 1), (3, 3, 3, 2), (2, 3, 1, 1))
SYSTEM = (12, 13, 14, 23, 24, 34, 56, 17)
PARITY = ((15, 25), (16, 26), (36, 46), (35, 45))
PAIRS = SYSTEM + sum(PARITY, ())
HUBS = (8, 9)


def gray_word(symbols):
    letters = symbols + tuple(sum(a*b for a, b in zip(symbols, col)) % 4
                              for col in zip(*A))
    gray = (0, 2, 3, 1)  # first bit of each pair is least significant
    return sum(gray[c] << (2*i) for i, c in enumerate(letters))


def probes(x, y, star):
    u, v = x[0] ^ x[1], x[2] ^ x[3]
    d, e = x[0] ^ x[2], x[1] ^ x[3]
    spokes = ((d, 0), (d, 0), (e, 0), (e, 0), (0, u), (0, v), (star, 0))
    p = {HUBS: 1}
    for i, row in enumerate(spokes, 1):
        for hub, entry in zip(HUBS, row):
            p[i, hub] = entry
    for i, edge in enumerate(SYSTEM):
        p[divmod(edge, 10)] = y[i//2] ^ (i % 2 & x[i//2])
    for col, pairs, extra in zip(zip(*A), PARITY, (0, 2, 3, 1)):
        low = sum(a*b for a, b in zip(col, x)) % 2
        high = sum((a//2)*b + a*c for a, b, c in zip(col, x, y)) % 2
        for bit, edge in enumerate(pairs):
            p[divmod(edge, 10)] = high ^ x[extra] ^ (bit & low)
    return p


def reading(p):
    return sum(invertible(HUBS + divmod(edge, 10), p) << i
               for i, edge in enumerate(PAIRS))


def check_nr():
    words, images = set(), []
    for symbols in product(range(4), repeat=4):
        word = gray_word(symbols)
        words.add(word)
        x = tuple(c % 2 for c in symbols)
        y = tuple(c // 2 for c in symbols)
        for star in (0, 1):
            p = probes(x, y, star)
            assert len(p) == 31 and reading(p) == word
            images.append(sum(p[k] << i for i, k in enumerate(sorted(p))))
            p[1, 5] ^= 1
            assert reading(p) == word ^ (1 << 8)
    assert len(set(images)) == 512
    assert rank(a ^ images[0] for a in images) == 9
    assert len(words) == 256 and 0 in words and rank(words) == 11
    assert Counter(w.bit_count() for w in words) == {0: 1, 6: 112, 8: 30, 10: 112, 16: 1}
    assert min((u ^ v).bit_count() for u, v in combinations(words, 2)) == 6
    for i, j in combinations(range(16), 2):
        assert sum(((w >> i) ^ (w >> j)) & 1 for w in words) == 128
    assert all(sum((w >> i) & 1 for w in words) == 128 for i in range(16))
    print("NR: 256 words, distance 6, rank 11, 120 balanced differences")
    print("31 probes, dimension 9, 8192 readings and 512 corrupted arrays checked")


def check_border():
    for s in range(2, 5):
        n = 2*s - 2
        core = {(i, i+1): 1 for i in range(0, n, 2)}
        for x in product(range(2), repeat=2*n+1):
            p = core | {(i, n): x[i] for i in range(n)}
            p.update({(i ^ 1, n+1): x[n+i] for i in range(n)})
            p[n, n+1] = x[-1]
            target = (sum(x[i]*x[n+i] for i in range(n)) + x[-1]) % 2
            assert invertible(range(n+2), p) == target
        print(f"order {s}: {1 << (2*n+1)} bordered matrices")


def check_offsets():
    # Pivot 0, four other vertices. Build the twist matrix before restriction
    # and compare with probe plus (1). Single-bit changes span all d.
    vertices = range(5)
    leaves = range(1, 5)
    pairs = tuple(combinations(leaves, 2))
    changes = [(k, i, j) for i, j in combinations(vertices, 2)
               for k in vertices if k not in (i, j)]
    for row in product(range(2), repeat=4):
        z = (1,) + row
        for change in changes:
            k, a, b = change
            for i, j in pairs:
                # The pairing change in the full basis is the wedge a,b.
                def wedge(u, v):
                    return int({u, v} == {a, b})

                full = wedge(i, j) ^ (z[i]*wedge(0, j)) ^ (z[j]*wedge(i, 0))
                probe = full if {k, a, b} <= {0, i, j} else 0
                diff = 0
                for l in set(leaves) - {i, j}:
                    diff ^= int(change == (l, i, j))
                    diff ^= z[i] * int(change == (l, 0, j))
                    diff ^= z[j] * int(change == (l, 0, i))
                assert full == probe ^ diff
    print("offsets: 16 rows, 30 basis changes, 6 entries")


def check_gate():
    # Compute the probe on a basis of the kernel of the three-bit row.
    for row in product(range(2), repeat=3):
        for entries in product(range(2), repeat=3):
            p = dict(zip(combinations(range(3), 2), entries))
            value = 0
            if any(row):
                basis = [v for v in product(range(2), repeat=3)
                         if any(v) and sum(a*b for a, b in zip(row, v)) % 2 == 0]
                u, v = basis[:2]
                value = sum((u[i]*v[j] + u[j]*v[i])*b
                            for (i, j), b in p.items()) % 2
            assert value == sum(a*b for a, b in zip(row, reversed(entries))) % 2
            if row[1:] == (0, 0):
                assert value == row[0]*entries[2]
    print("raw gate: 64 rows and forms")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check_nr()
    check_border()
    check_offsets()
    check_gate()
