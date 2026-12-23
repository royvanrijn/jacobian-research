"""Direct checks of the ring game on the pentagon and Steinberger disk 97.

Run without -O. With a path to the original U_2822.conf, also verify
the source hash and regenerate every edge record in memory.
"""
from functools import lru_cache
import hashlib
from pathlib import Path
import sys

DATA = Path(__file__).resolve().parents[1] / 'data' / 'steinberger_rings.txt'
DIGITS = '0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ'


def compare_source(path):
    raw = Path(path).read_bytes()
    blob = b'blob %d\0' % len(raw) + raw
    assert hashlib.sha1(blob).hexdigest() == 'b9d294c9b5533aa4a8fc8f6327939de278464f3f'
    out = []
    for case in raw.decode('ascii').strip().split('\n\n'):
        name, header, contract, *lines = case.splitlines()
        n, r, count, residual = map(int, header.split())
        assert not residual and contract.strip() == '0'
        sequence, directed = [], set()
        for i, line in enumerate(lines[:n]):
            v, deg, *neighbours = map(int, line.split())
            assert v == i+1 and deg == len(set(neighbours)) == len(neighbours)
            for u in neighbours:
                j = u-1
                assert 0 <= j < n and j != i
                directed.add((i, j))
                if i < j and j >= r:
                    sequence.extend([DIGITS[i], DIGITS[j]])
        assert all((j, i) in directed for i, j in directed)
        boundary = {(i, j) for i, j in directed if i < j < r}
        assert boundary == {(i, i+1) for i in range(r-1)} | {(0, r-1)}
        out.append(f"{name} {n} {r} {count} {''.join(sequence)}\n")
    assert len(out) == 2822 and ''.join(out) == DATA.read_text()
    print('All 2822 edge records agree with source')


def normalized(word):
    labels = {}
    return tuple(labels.setdefault(a, len(labels)) for a in word)


def ring_words(n):
    def extend(prefix):
        if len(prefix) == n:
            if prefix[0] != prefix[-1]:
                yield prefix
            return
        for a in range(min(4, max(prefix)+2)):
            if a != prefix[-1]:
                yield from extend(prefix + (a,))
    return set(extend((0, 1)))


def can_fill(word, adj):
    # Assign the interior last, directly from the ring colours.
    if len(word) == len(adj):
        return True
    v = len(word)
    forbid = {word[u] for u in adj[v] if u < v}
    return any(can_fill(word + (a,), adj) for a in range(4) if a not in forbid)


@lru_cache(None)
def matchings(edges):
    if not edges:
        return ((),)
    return tuple(((edges[0], edges[k]),) + p + q
                 for k in range(1, len(edges), 2)
                 for p in matchings(edges[1:k])
                 for q in matchings(edges[k+1:]))


def game(n, r, edges, budget):
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    words = ring_words(r)
    bad = {w for w in words if not can_fill(w, adj)}

    # For each possible first bit choose a translation of the four
    # colours by nonzero t. This fixes precisely the partition into
    # cosets of {0,t}. Try the intervals cut off by each paired edge.
    def stuck(w):
        for t in (1, 2, 3):
            trans = tuple(i for i in range(r) if w[i-1] ^ w[i] != t)
            if not trans:
                continue
            def change(i, j):
                return normalized(w[:i] + tuple(a ^ t for a in w[i:j]) + w[j:])
            simple = {(i, j): change(i, j) for i in trans for j in trans if i < j}
            def blocks(p):
                if any(simple[e] not in bad for e in p):
                    return False
                if budget == 2:
                    for k, (a, b) in enumerate(p):
                        for c, d in p[:k]:
                            v = normalized(x ^ (t if (a <= i < b) != (c <= i < d) else 0)
                                           for i, x in enumerate(w))
                            if v not in bad:
                                return False
                return True
            if not any(blocks(p) for p in matchings(trans)):
                return False
        return True

    counts = [len(bad)]
    while bad:
        new = {w for w in bad if stuck(w)}
        if new == bad:
            break
        bad = new
        counts.append(len(bad))
    print('Ring', r, 'budget', budget, 'remaining', counts)
    return len(words), counts


def check():
    if not __debug__:
        raise RuntimeError('Run without -O')
    if len(sys.argv) > 1:
        compare_source(sys.argv[1])
    assert game(6, 5, [(i, 5) for i in range(5)], 2) == (10, [5])
    name, n, r, _, data = DATA.read_text().splitlines()[96].split()
    assert (name, n, r) == ('97', '18', '11')
    edges = [(DIGITS.index(a), DIGITS.index(b)) for a, b in zip(data[::2], data[1::2])]
    for k in (1, 2):
        total, counts = game(18, 11, edges, k)
        assert total == 7381 and counts[0] == 6016
        assert counts[-1] == (5640 if k == 1 else 0)


if __name__ == '__main__':
    check()
