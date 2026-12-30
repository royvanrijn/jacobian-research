"""Consecutive sevens on a high path. CPython 3.12 and g++ 13.3."""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory

from check_kempe_flow import expose, selections, star
from check_kempe_fringe import DRIVER, game


def least(w):
    # Exchange centres and reverse orientation independently.
    def reverse(s):
        return s[5::-1]+s[:5:-1]
    z = w[5:]+w[:5]
    return min(w, z, reverse(w), reverse(z))


def marks(s, t):
    # The tips occur in opposite orders on the two sides.
    debit = sum(s[i] == 5 and s[j] == 7 and t[k] != 7
                for i, j, k in ((0, 1, 4), (5, 4, 1)))
    need = max(0, 3-s.count(5)+debit)
    return set(selections(s+(7,), need))


def cases():
    for w in product((5, 6, 7), repeat=10):
        s, t = w[:6], w[5:]+w[:1]
        if s.count(7) != 1 or t.count(7) != 1 or w != least(w):
            continue
        for a in marks(s, t):
            for b in marks(t, s):
                yield w, a | {i+5 for i in b}


def masks(words):
    # 7 retains a position of arbitrary degree. Only a noncommon five
    # can be lengthened. Keep short masks covering at least two words.
    groups = defaultdict(set)
    for w in words:
        choices = [(v,) if i in (0, 5) else range(v, 8) for i, v in enumerate(w)]
        for t in product(*choices):
            if t.count(5) >= 3:
                groups[least(t)].add(w)
    return {t: hit for t, hit in groups.items() if len(hit) >= 2 and star(t, True)[0] <= 13}


def extend(w, i):
    # Expose both tips of the private five at i. If the rim would be
    # too long, retain a six beside the common high, away from the mark.
    assert i not in (0, 5) and w[i] == 5 and max(w[i-1], w[(i+1) % 10]) < 7
    n, adj, link = star(w, True)
    if n == 16:
        assert w[5] == 7
        j = next(j for j in (4, 6) if w[j] == 6 and abs(j-i) > 1)
        w = w[:j]+(7,)+w[j+1:]
        n, adj, link = star(w, True)
        assert n == 15
    a, b = sorted(j for j in adj[link[i]] if j < n)
    if b != a+1:
        a, b = b, a
    assert (a+1) % n == b
    assert all(len(adj[j]) in (2, 3) for j in (a, b))
    choices = [(2,) if len(adj[j]) == 2 else (0, 1) for j in (a, b)]
    for p, q in product(*choices):
        yield expose(n, adj, {a: p, b: q})


# The ordinary kernel returns -left at stability. At this point depth
# is negative exactly on unranked states. Try every spoke of x and y.
# Copy depth afresh for each test. A positive code above OFFSET identifies
# a spoke whose deletion supplies no new filling on the unranked set.
OFFSET = 1000000
SPOKES = r"""
        for (int i = d.r; i < d.r+2; ++i) {
            for (int j = 0; j < d.n; ++j) if (d.adj[i] & bit(j)) {
                Disk h = d;
                h.adj[i] ^= bit(j);
                h.adj[j] ^= bit(i);
                vector<int> copy = depth;
                Fill test(h, ring, copy);
                test.visit(0,0,0,0,0,0);
                if (!test.filled) return 1000000+32*(i-d.r)+j;
            }
        }
        return -left;
"""


def check(proc):
    counts, heights = Counter(), Counter()
    seen = {}

    def wins(tag, patch):
        n, adj = patch
        result = game(proc, n, adj)
        if result >= OFFSET:
            i, j = divmod(result-OFFSET, 32)
            assert i in (0, 1) and j in adj[n+i]
        elif result > 0:
            heights[tag] = max(heights[tag], result)
        counts[tag, 'spoke' if result >= OFFSET else 'rank' if result > 0 else 'open'] += 1
        return result > 0

    todo = defaultdict(set)
    for w, m in cases():
        todo[w].add(m)
    print('words and marked cases', len(todo), sum(map(len, todo.values())), flush=True)
    options = masks(todo)
    while options:
        mask = min(options, key=lambda s: (-len(options[s]), s))
        hit = options.pop(mask)
        if len(hit) < 2:
            break
        if wins('short', star(mask, True)[:2]):
            for w in hit:
                del todo[w]
            for group in options.values():
                group.difference_update(hit)
    print('after short masks', len(todo), flush=True)

    remaining = set()
    for w in sorted(todo):
        if wins('full', star(w, True)[:2]):
            continue
        for m in sorted(todo[w], key=sorted):
            for i in sorted(m):
                if (w, i) not in seen:
                    seen[w, i] = all(wins('private', p) for p in extend(w, i))
                if seen[w, i]:
                    break
            else:
                remaining.add((w, m))
    s = (5, 6, 5, 7, 6, 5, 6, 5, 7, 6)
    assert remaining == {(s, frozenset())}, remaining
    print('remaining', ''.join(map(str, s)))
    n, adj, link = star(s, True)
    for j in (0, 5):
        u, = (i for i in adj[link[j]] if i < n)
        assert len(adj[u]) == 3
        assert wins('third', expose(n, adj, {u: 2}))
    print('test, complete rankings, missing spokes, inconclusive, maximum rounds')
    for tag in ('short', 'full', 'private', 'third'):
        print(tag, counts[tag, 'rank'], counts[tag, 'spoke'], counts[tag, 'open'], heights[tag])


def main():
    src = Path(__file__).with_name('check_kempe_rings.cpp').read_text()
    kernel, main, _ = src.partition('int main(')
    assert main and kernel.count('return -left;') == 1
    kernel = kernel.replace('return -left;', SPOKES)
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'chain'
        run(['g++', '-std=c++20', '-O3', '-x', 'c++', '-', '-o', exe],
            input=kernel+DRIVER, text=True, check=True)
        with Popen([exe], stdin=PIPE, stdout=PIPE, text=True) as proc:
            try:
                check(proc)
            finally:
                proc.stdin.close()
        assert proc.returncode == 0


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
