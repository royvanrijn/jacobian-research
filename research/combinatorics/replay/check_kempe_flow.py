"""Transfers between high vertices. Run with CPython 3.12 and g++ 13.3."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory

from check_kempe_adjacent import signatures
from check_kempe_charge import disk, failures
from check_kempe_fringe import DRIVER, disks, game, grow, orbit
from check_kempe_ring_controls import can_fill, ring_words


def selections(s, count):
    # Choose the required number of matched private fives, after paying
    # for odd runs. A 7 or 8 denotes a high neighbour.
    d = len(s)
    sixes = [i for i, v in enumerate(s) if v == 6]
    for chosen in combinations(sixes, count):
        for signs in product((-1, 1), repeat=count):
            marks = frozenset((i+t) % d for i, t in zip(chosen, signs, strict=True))
            if len(marks) != count or any(s[i] != 5 or max(s[i-1], s[(i+1) % d]) >= 7
                                          for i in marks):
                continue
            if any((j-i) % d % 2 == 0 and set((s+s)[i:i+(j-i) % d+1]) == {5}
                   for i in marks for j in marks if i != j):
                continue
            yield marks


def senders(verify):
    # The seven has charge three. Leave one high at the end for disk().
    for s in product((5, 6, 7), repeat=7):
        if s.count(7) != 2 or s != min(orbit(s)):
            continue
        i = s.index(7)+1
        s = s[i:]+s[:i]
        for marks in sorted(set(selections(s, s.count(6))), key=sorted):
            if any(v == 7 and all(s[(j+t) % 7] == 5 for t in (-2, -1, 1, 2))
                   for j, v in enumerate(s)):
                continue
            n, adj, link = disk(s)
            if not marks:
                verify('three', (n, adj))
                continue
            j = min(marks)
            start = min(t for t in adj[link[j]] if t < n)
            if j+1 in marks:
                for middle in (0, 1):
                    verify('three', grow((n, adj), start, (2, middle, 2)))
            else:
                verify('three', grow((n, adj), start, (2, 2)))


def leaves(verify):
    for s in product((5, 6), repeat=6):
        if s > s[::-1]:
            continue
        if s.count(5) == 3 and any(s[i:i+3] == (5,)*3 for i in range(4)):
            yield s
        if s.count(5) != 2 or 5 not in s[1:-1]:
            continue
        if any(s[i:i+2] == (5, 5) for i in range(5)):
            yield s
            continue
        for i in range(1, 5):
            if s[i] == 5:
                for patch in disks(s, (i,), 1):
                    verify('leaf', patch)


def star(s, double=False):
    # The same cyclic walk construction works for a single star and
    # the union of two seven-stars. Retain all symbols >=7 on the rim.
    d = len(s)
    both = (0, 5) if double else ()
    assert not double or d == 10
    width = [v-4-(i in both) if v < 7 else 0 for i, v in enumerate(s)]
    n = sum(width) + sum(v >= 7 for v in s) + sum(
        v < 7 and s[i-1] >= 7 for i, v in enumerate(s))
    adj = [set() for _ in range(n+1+double+sum(v < 7 for v in s))]

    def edge(i, j):
        assert i != j and i not in adj[j]
        adj[i].add(j)
        adj[j].add(i)

    if double:
        edge(n, n+1)
    link = []
    p, inside = 0, n+1+double
    for i, v in enumerate(s):
        if v >= 7:
            u = p
            p += 1
        else:
            u = inside
            inside += 1
            for j in range(p, p+width[i]+1):
                edge(u, j % n)
            p += width[i]+(s[(i+1) % d] >= 7)
        link.append(u)
        if not double or i <= 5:
            edge(n, u)
        if double and (i == 0 or i >= 5):
            edge(n+1, u)
    for i, u in enumerate(link):
        if u >= n or link[i-1] >= n:
            edge(u, link[i-1])
    assert p == n and inside == len(adj)
    degrees = [7, 7] if double else [d]
    assert [len(row) for row in adj[n:]] == degrees + [v for v in s if v < 7]
    return n, adj, link


def expose(n, old, lengths):
    # Delete one or more disjoint blocks of the old rim. Every block
    # replaces one more edge than its number of vertices.
    blocks = sum((i-1) % n not in lengths for i in lengths)
    r = n + sum(lengths.values()) - len(lengths) - blocks
    start = next(i for i in range(n) if i not in lengths)
    interior = list(range(n, len(old)))+sorted(lengths)
    new = {u: r+i for i, u in enumerate(interior)}
    adj = [set() for _ in range(r+len(interior))]

    def edge(i, j):
        assert i != j and j not in adj[i]
        adj[i].add(j)
        adj[j].add(i)

    p = 0
    for j in range(n):
        i = (start+j) % n
        if i not in lengths:
            new[i] = p
            if (i+1) % n not in lengths:
                p += 1
        else:
            for a in range(p, p+lengths[i]+1):
                edge(new[i], a % r)
            p += lengths[i]
    assert p == r
    for i in lengths:
        if (i-1) % n in lengths:
            edge(new[i], new[(i-1) % n])
    for i in range(n, len(old)):
        for j in old[i]:
            if j < i:
                edge(new[i], new[j])
    for i in range(n, len(old)):
        assert len(adj[new[i]]) == len(old[i])
    return r, adj


def spoke():
    # Test all interval subsets, then require a witness with a single
    # failed edge from x to the common tip b.
    n, adj, link = star((5, 5, 7, 7, 5, 5, 6, 5, 7, 7), True)
    assert n == 11 and link[5] == n+5
    live = {w for w in ring_words(n) if not can_fill(w, adj)}
    assert len(live) == 5797
    while True:
        drop = {w for w in live if any(
            not any(all(v in live for v, _ in col) for col in signatures(w, h))
            for h in (1, 2, 3))}
        if not drop:
            break
        live -= drop
    assert len(live) == 729
    assert not any((link[5], n) in failures(adj, w, n) for w in live)
    print('spoke', len(live), 'survivors, no witness', flush=True)


def sevens(verify):
    # The t side of y is L,M,N,R. A 7 is retained even if its actual
    # degree could be low. The first side with two five pairs is symmetric.
    ends = [(5, 7, 7, 7), (6, 5, 7, 7)]
    for t in (ends[0], (6, 6, 6, 6)):
        verify('paired', star((5, 5, 7, 7, 5, 5)+t, True)[:2])
    spoke()
    sides = list(leaves(verify))
    assert len(sides) == 5
    for s in sides:
        for t in ends+[w[::-1] for w in ends]:
            n, adj, link = star(s+t, True)
            if s == (5, 5, 6, 6, 6, 6) and t == (7, 7, 5, 6):
                assert [len(row) for row in adj[:2]] == [3, 2]
                for length in (0, 1):
                    verify('leaf pair', expose(n, adj, {0: length, 1: 2}))
            else:
                verify('leaf pair', (n, adj))


def receivers(d):
    # 8 marks a sending seven, 7 denotes every other high vertex.
    for s in product((5, 6, 7, 8), repeat=d):
        if 8 not in s or s != min(orbit(s)):
            continue
        if any(s[i-1] != 5 or s[(i+1) % d] != 5 for i, v in enumerate(s) if v == 8):
            continue
        m = s.count(8)
        if m+s.count(7) < 2:
            continue
        debit = sum(v == 5 and min(s[i-1], s[(i+1) % d]) >= 7
                    and max(s[i-1], s[(i+1) % d]) == 8 for i, v in enumerate(s))
        need = max(0, 2*(d-6)-s.count(5)+3-m+debit)
        for marks in selections(s, need):
            yield s, marks


def higher(verify):
    for d in (8, 9):
        cases = set(receivers(d))
        words = sorted({s for s, marks in cases})
        print(d, len(cases), 'marked cases,', len(words), 'words')
        for s in words:
            assert all(s[i-1] < 7 for i, v in enumerate(s) if v >= 7)
            n, adj, link = star(s)
            count = 2 if s == (5, 5, 8)*3 else 1
            selected = [link[i] for i, v in enumerate(s) if v == 8][:count]
            lengths = {(i+t) % n: width for i in selected
                       for t, width in zip((-1, 0, 1), (2, 1, 2), strict=True)}
            assert len(lengths) == 3*count
            assert sum((i-1) % n not in lengths for i in lengths) == count
            for i in selected:
                assert [len(adj[(i+j) % n]) for j in (-1, 0, 1)] == [1, 3, 1]
            verify(str(d), expose(n, adj, lengths))


def check():
    src = Path(__file__).with_name('check_kempe_rings.cpp').read_text()
    kernel, main, _ = src.partition('int main(')
    assert main
    totals, heights, rims = Counter(), Counter(), Counter()
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'flow'
        run(['g++', '-std=c++20', '-O3', '-x', 'c++', '-', '-o', exe],
            input=kernel+DRIVER, text=True, check=True)
        with Popen([exe], stdin=PIPE, stdout=PIPE, text=True) as proc:
            def verify(tag, patch):
                n, adj = patch
                rounds = game(proc, n, adj)
                assert rounds > 0, (tag, n, rounds)
                totals[tag] += 1
                heights[tag] = max(heights[tag], rounds)
                rims[tag] = max(rims[tag], n)
            try:
                senders(verify)
                sevens(verify)
                higher(verify)
            finally:
                proc.stdin.close()
        assert proc.returncode == 0
    print('family, complete rankings, maximum rim, maximum rounds')
    for tag in totals:
        print(tag, totals[tag], rims[tag], heights[tag])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
