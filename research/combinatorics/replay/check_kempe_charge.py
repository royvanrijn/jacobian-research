"""One discharging rule and its boundary test. CPython 3.12, standard library."""
from collections import Counter
from itertools import product

from check_kempe_adjacent import projected_basis, signatures
from check_kempe_ring_controls import can_fill, ring_words


def positive_links():
    # 7 denotes any degree at least seven. Only the centre has a fixed degree d.
    for d in (5, 7, 8, 9, 10, 11):
        for s in product((5, 6, 7), repeat=d):
            score = 2 - s.count(7) if d == 5 else s.count(5) - 2*(d-6)
            if score <= 0:
                continue
            if s != min(x[i:] + x[:i] for x in (s, s[::-1]) for i in range(d)):
                continue
            if 7 in s:
                k = s.index(7) + 1
                s = s[k:] + s[:k]
            yield s


def disk(s):
    d = len(s)
    runs = sum(v != 7 and s[i-1] == 7 for i, v in enumerate(s))
    n = d + runs + s.count(6)
    assert 5 <= n <= 11
    # Centre n, deleted neighbours in link order from n+1 onwards.
    adj = [set() for _ in range(n + 1 + d - s.count(7))]

    def edge(i, j):
        assert i != j and j not in adj[i]
        adj[i].add(j)
        adj[j].add(i)

    cur = 0
    inner = n+1
    link = []
    for i, v in enumerate(s):
        if v == 7:
            link.append(cur)
            cur += 1
        else:
            link.append(inner)
            for k in range(v-3):
                edge(inner, (cur+k) % n)
            inner += 1
            cur += (v-4) + (s[(i+1) % d] == 7)
    assert cur == n and inner == len(adj)
    for i, u in enumerate(link):
        edge(u, n)
        if s[i] != 7 or s[i-1] != 7:
            edge(u, link[i-1])
        else:
            assert (u - link[i-1]) % n == 1
    assert len(adj[n]) == d
    assert all(len(adj[u]) == t for t, u in zip(s, link) if t != 7)
    return n, adj, link


def screen(n, shapes):
    # One bit per shape. Each word stores which shapes still permit it.
    words = sorted(ring_words(n))
    ids = {w: i for i, w in enumerate(words)}
    mask = [0]*len(words)
    for j, s in enumerate(shapes):
        length, adj, link = disk(s)
        assert length == n
        for i, w in enumerate(words):
            if not can_fill(w, adj):
                mask[i] |= 1 << j

    def choices(w, h):
        return {tuple(sorted({ids[u] for u, t in col})) for col in signatures(w, h)}

    opts = {i: [choices(w, h) for h in (1, 2, 3)]
            for i, w in enumerate(words) if mask[i]}
    changed = True
    while changed:
        changed = False
        for i, groups in opts.items():
            for cols in groups:
                if not mask[i]:
                    break
                keep = 0
                for col in cols:
                    add = mask[i]
                    for u in col:
                        add &= mask[u]
                        if not add:
                            break
                    keep |= add
                    if keep == mask[i]:
                        break
                if keep != mask[i]:
                    changed = True
                    mask[i] = keep
    for j, s in enumerate(shapes):
        yield s, [w for w, bits in zip(words, mask) if bits >> j & 1]


def failures(adj, w, centre=None):
    # The rim is already proper. Require just one improper edge.
    def fill(u, fail):
        i = len(u)
        if i == len(adj):
            if fail is not None:
                yield fail
            return
        for a in range(4):
            hit = [j for j in adj[i] if j < i and u[j] == a]
            if not hit:
                yield from fill(u + (a,), fail)
            elif fail is None and len(hit) == 1:
                if centre is None or centre in (i, hit[0]):
                    yield from fill(u + (a,), (i, hit[0]))

    yield from fill(w, None)


def possible(s, live):
    n, adj, link = disk(s)
    need = {(max(n, i), min(n, i)) for i in link}
    for w in live:
        need.difference_update(failures(adj, w, n))
        if not need:
            return True
    return False


def compare(s, live):
    end = s == (5, 5, 5, 6, 6, 6, 7)
    assert end or s == (6, 5, 5, 5, 6, 6, 7)
    n, adj, link = disk(s)
    assert n == 11 and all(max(w) >= 2 for w in live)
    allowed = set(live)
    groups = {(w, h): {col for col in signatures(w, h)
                       if all(u in allowed for u, t in col)}
              for w in live for h in (1, 2, 3)}
    size, basis = projected_basis(live, groups)
    expected = (10776, 8461, 7159) if end else (10638, 8382, 7076)
    assert size == expected and len(basis) == 2
    print(s, len(live), size, len(basis), flush=True)
    totals = [Counter() for row in basis]
    for w in live:
        if any(row[w] for row in basis):
            for e in failures(adj, w):
                for counter, row in zip(totals, basis):
                    counter[e] += row[w]

    for counts in totals:
        def weight(i, j):
            return counts[max(i, j), min(i, j)]
        x, y = n, link[-1]
        left, right = link[-2], link[0]
        delta = sum(weight(y, q) - weight(x, q) for q in (left, right))
        spoke = weight(x, link[s.index(5)])
        if end:
            assert 2*delta == weight(x, y) + 2*spoke
        else:
            assert 18*delta == weight(x, right) + 13*spoke


def run():
    batch = {n: [] for n in range(5, 12)}
    for s in positive_links():
        batch[disk(s)[0]].append(s)
    expected = [(1, 0, 0, 0), (2, 0, 0, 0), (5, 0, 0, 0), (12, 3, 3, 3),
                (25, 9, 8, 8), (55, 24, 19, 18), (70, 32, 25, 25)]
    leaves = []
    tally = Counter()
    for n, shapes in batch.items():
        nonempty = contracted = cones = 0
        for s, live in screen(n, shapes):
            if not live:
                continue
            nonempty += 1
            if not possible(s, live):
                continue
            contracted += 1
            if 7 not in s and not any(max(w) < 3 for w in live):
                continue
            cones += 1
            d, q, k = len(s), s.count(7), s.count(5)
            tally[d, q] += 1
            assert q >= 1
            if d == 5:
                assert q == 1 and k <= 2
                assert k < 2 or any(t == s[i-1] == 5 for i, t in enumerate(s))
            else:
                assert d <= 9 and k - 2*(d-6) <= 3
                if q == 1:
                    leaves.append((s, live))
        row = len(shapes), nonempty, contracted, cones
        assert row == expected[n-5]
        print(n, *row, flush=True)
    print(sorted(tally.items()), flush=True)
    assert tally == {(5, 1): 5, (7, 1): 2, (7, 2): 18, (7, 3): 12,
                     (7, 4): 4, (8, 2): 8, (8, 3): 4, (9, 2): 1}
    assert len(leaves) == 2
    for s, live in leaves:
        compare(s, live)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    run()
