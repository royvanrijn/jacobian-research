"""Charge at isolated vertices and leaves. CPython 3.12 and g++ 13.3."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from string import digits, ascii_uppercase
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory


def orbit(s):
    return {t[i:] + t[:i] for t in (s, s[::-1]) for i in range(len(s))}


def isolated(d):
    # For 6, 7 and 8 test the stronger statement with even one five.
    words = [s for s in product((5, 6), repeat=d) if s == min(orbit(s))]
    todo = set()
    for s in words:
        j = s.count(6)
        if d <= 8:
            if j < d:
                todo.add(s)
            continue
        if j > 5:
            continue
        a = sum(x == 5 and 6 in (s[i-1], s[(i+1) % d]) for i, x in enumerate(s))
        b = sum(x == 6 and 5 in (s[i-1], s[(i+1) % d]) for i, x in enumerate(s))
        c = sum((s+s)[i:i+5] == (6, 5, 5, 5, 6) for i in range(d))
        if min(a-c, b) >= d+j-11:
            todo.add(s)

    masks = [t for t in words if t.count(5) == max(1, 2*d-16)]
    def covered(t, s):
        return any(all(a >= b for a, b in zip(t, u, strict=True)) for u in orbit(s))
    return len(todo), {(t, ()): {s for s in todo if covered(t, s)} for t in masks}, todo


def leaves(d):
    # The unique high neighbour is at d-1. Retain the minimum number of
    # matched fives needed after paying the cost of odd runs.
    for s in product((5, 6), repeat=d-1):
        if s > s[::-1] or s.count(5) <= d-6:
            continue
        if s.count(5) > (3 if d == 7 else 2*(d-6)):
            continue
        if d == 7 and s.count(5) == 3 and (5, 5, 5) not in [s[i:i+3] for i in range(4)]:
            continue
        sixes = [i for i in range(d-1) if s[i] == 6]
        count = max(0, len(sixes)+d-10+(d == 7))
        for chosen in combinations(sixes, count):
            for offsets in product((-1, 1), repeat=count):
                marks = frozenset(i+x for i, x in zip(chosen, offsets, strict=True))
                if len(marks) != count or any(i < 1 or i > d-3 or s[i] != 5 for i in marks):
                    continue
                if any((j-i) % 2 == 0 and 6 not in s[i:j+1]
                       for i in marks for j in marks if i < j):
                    continue
                yield s, marks


def leaf_masks(d):
    cases = set(leaves(d))
    options = set()
    for s, marks in cases:
        # Keep at most 16 exposed positions and at most 29 vertices in all.
        limit = min(len(marks), 16-(d+1+s.count(6)), 1 if d == 10 else 2)
        for size in range(1+limit):
            for pos in combinations(sorted(marks), size):
                # If two distinct runs are used, at least one six must
                # intervene. Two adjacent marks use a single block of tips.
                if size == 2 and pos[1] > pos[0]+1 and 6 not in s[pos[0]:pos[1]]:
                    continue
                rev = tuple(d-2-i for i in reversed(pos))
                options.add((s, pos if s != s[::-1] else min(pos, rev)))

    def covered(t, pos, s, marks):
        if any(p not in marks or t[p-1:p+2] != s[p-1:p+2] for p in pos):
            return False
        return all(x >= y for x, y in zip(t, s, strict=True))

    masks = {tag: {(s, m) for s, m in cases
                   if covered(*tag, s, m) or covered(*tag, s[::-1], {d-2-i for i in m})}
             for tag in sorted(options)}
    return len(cases), masks, cases


def grow(patch, first, lengths):
    # Replace consecutive positions by their outside paths. The path of
    # length zero for a middle five consists of a single common vertex.
    m, old = patch
    end = first + len(lengths)
    assert 0 < first and end < m
    assert all(len(old[i]) == 2 for i in range(first, end))
    n = m + sum(lengths)-1-len(lengths)
    adj = [set() for _ in range(n+len(old)-m+len(lengths))]

    def move(i):
        if first <= i < end:
            return len(adj)-len(lengths)+i-first
        return i if i < first else i+n-m

    for i, row in enumerate(old):
        adj[move(i)].update(move(j) for j in row)
    p = first-1
    for i, length in enumerate(lengths, first):
        v = move(i)
        if i > first:
            adj[v].add(v-1)
            adj[v-1].add(v)
        for j in range(p, p+length+1):
            adj[v].add(j)
            adj[j].add(v)
        p += length
    assert p == move(end)
    return n, adj


def disks(s, pos, q):
    # With one high neighbour, the two edges at position zero on the
    # outer walk lead to the two tips of the high edge.
    d = len(s)+q
    n = d+s.count(6)+q
    h = n+len(s)
    adj = [set() for _ in range(h+1)]

    def edge(i, j):
        assert i != j and i not in adj[j]
        adj[i].add(j)
        adj[j].add(i)

    if q:
        edge(h, 0)
        edge(n, 0)
        edge(h-1, 0)
    cur = q
    starts = []
    for i, a in enumerate(s):
        v = n+i
        edge(h, v)
        if i or not q:
            edge(v, n+(i-1) % len(s))
        if i in pos:
            assert q and a == 5 and 1 <= i <= d-3
            starts.append(cur)
        for j in range(cur, cur+a-3):
            edge(v, j % n)
        cur += a-4
    assert cur == n-q and [len(a) for a in adj[n:]] == [*s, d]
    if len(starts) == 2 and starts[1] == starts[0]+1:
        # Keep the actual degree of the middle tip.
        for middle in (0, 1):
            yield grow((n, adj), starts[0], [2, middle, 2])
    else:
        assert len(starts) <= 1 or starts[1] >= starts[0]+3
        for first in reversed(starts):
            n, adj = grow((n, adj), first, [2, 2])
        yield n, adj


# Reuse ring tables. Each disk is generated here and never read from a file.
DRIVER = r"""
int main() {
    Disk d;
    Ring *rings[17]{};
    while (d.read()) {
        auto& table = rings[d.r];
        if (!table) table = new Ring(d.r, 2);
        vector<int> depth(table->total, -1);
        Fill f(d, *table, depth);
        f.visit(0,0,0,0,0,0);
        d.recorded = f.filled;
        int rounds = solve(d, *table);
        cout << table->total-f.filled << ' ' << rounds << endl;
        d = Disk{};
    }
    assert(cin.eof());
    for (auto ring: rings) delete ring;
}
"""


def game(proc, n, adj):
    labels = digits+ascii_uppercase
    assert 6 <= n <= 16 and len(adj) <= 29
    data = ''.join(labels[j]+labels[i] for i in range(n, len(adj))
                   for j in sorted(adj[i]) if j < i)
    print(0, len(adj), n, 0, data, file=proc.stdin, flush=True)
    initial, rounds = map(int, proc.stdout.readline().split())
    assert initial > 0
    return rounds


def search(proc, d, q):
    count, options, todo = leaf_masks(d) if q else isolated(d)
    used, heights = Counter(), Counter()
    attempts = 0
    while todo:
        tag = max(options, key=lambda x: (len(options[x] & todo), -len(x[1])))
        covered = options.pop(tag) & todo
        assert covered, (d, q, todo)
        success = []
        for n, adj in disks(*tag, q):
            rounds = game(proc, n, adj)
            attempts += 1
            if rounds <= 0:
                break
            success.append((n, rounds))
        else:
            assert success
            todo -= covered
            for n, rounds in success:
                used[n] += 1
                heights[n] = max(heights[n], rounds)
    print(d, q, count, attempts, sorted(used.items()), max(heights.values()), flush=True)


def double_wheels(proc):
    # The two sevens are 26,27. Common tips are at 0 and 5 on the
    # ten-cycle indexed from 0; never lengthen a tip of degree five.
    heights = []
    for i, j in combinations(range(6), 2):
        if j == 5 and i:
            continue  # put the sole five-tip first
        if i and i+j > 5:
            continue  # reverse the side
        adj = [set() for _ in range(28)]

        def edge(u, v):
            assert u != v and u not in adj[v]
            adj[u].add(v)
            adj[v].add(u)

        edge(26, 27)
        cur = 0
        for a in range(10):
            x = 16+a
            edge(x, 16+(a+1) % 10)
            if a <= 5:
                edge(x, 26)
            if a == 0 or a >= 5:
                edge(x, 27)
            length = 2 - (a in (i, j)) - (a in (0, 5))
            for z in range(cur, cur+length+1):
                edge(x, z % 16)
            cur += length
        assert cur == 16
        assert [len(row) for row in adj[16:]] == [
            6-(a in (i, j)) for a in range(10)] + [7, 7]
        heights.append(game(proc, 16, adj))
    assert len(heights) == 9 and min(heights) > 0
    print('two sevens', len(heights), max(heights))


def check():
    src = Path(__file__).with_name('check_kempe_rings.cpp').read_text()
    kernel, main, _ = src.partition('int main(')
    assert main
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'fringe'
        run(['g++', '-std=c++20', '-O3', '-x', 'c++', '-', '-o', exe],
            input=kernel+DRIVER, check=True, text=True)
        with Popen([exe], stdin=PIPE, stdout=PIPE, text=True) as proc:
            try:
                for q in (0, 1):
                    for d in (range(7, 11) if q else range(6, 12)):
                        search(proc, d, q)
                double_wheels(proc)
            finally:
                proc.stdin.close()
        assert proc.returncode == 0


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
