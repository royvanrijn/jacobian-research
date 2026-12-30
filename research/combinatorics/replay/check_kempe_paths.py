"""Half units on high edges. CPython 3.12 and g++ 13.3, assertions enabled."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from functools import lru_cache
from itertools import product
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory

from check_kempe_chain import DRIVER, OFFSET, SPOKES, extend, least, masks
from check_kempe_flow import expose, receivers, star
from check_kempe_fringe import game, orbit


def degrees(w):
    # 4 marks a private five. Before masking, 7 means any high vertex.
    return tuple(max(v, 5) for v in w)


def after(w, i):
    return w[i+1:]+w[:i]


def tips(s):
    return (s[0] == 5)+(s[5] == 5)


def charge(s):
    middle = sum(s[i] == 5 and s[j] == 7 for i, j in ((0, 1), (5, 4)))
    return 2*s.count(4)+s.count(5)-2-middle


def share(s):
    # Twice the signed contribution to the edge preceding the six letters.
    b = charge(s)
    if 7 not in s:
        return 2*b
    opposite = after(s+(7,), s.index(7))
    if {tips(s), tips(opposite)} == {1, 2}:
        if b == 3 and s.count(4) == 1:
            return 2*tips(s)
        if b == -1 and s.count(5) == 2 and 4 not in s:
            return 2-2*tips(s)
    return b


def links():
    for w in product((4, 5, 6, 7), repeat=7):
        if w.count(7) not in (1, 2) or w != min(orbit(w)):
            continue
        if any(max(w[i-1], w[(i+1) % 7]) != 6 for i, v in enumerate(w) if v == 4):
            continue
        if w.count(7) == 1:
            s = after(w, w.index(7))
            if charge(s) > 1:
                continue
            if charge(s) == 1:
                label = ''.join(map(str, min(degrees(s), degrees(s[::-1]))))
                if label not in ('555666', '655566', '556666', '655666', '665566'):
                    continue
        yield w


def excluded(w, test):
    if w.count(7) == 1 or w.count(4)+w.count(5) < 2:
        return False
    n, adj, link = star(degrees(w))
    if test('single', (n, adj)):
        return True
    marks = [i for i in range(7) if w[i] == 4]
    block = Counter()
    for i in marks:
        row = {u: 2 for u in adj[link[i]] if u < n}
        assert len(row) == 2 and all(len(adj[u]) == 2 for u in row)
        if test('single mark', expose(n, adj, row)):
            return True
        block.update(row.keys())
    if len(marks) != 2:
        return False
    if len(block) == 3:
        return all(test('single mark', expose(n, adj, {j: t if block[j] == 2 else 2
                                                       for j in block})) for t in (0, 1))
    assert len(block) == 4 and sum((j-1) % n not in block for j in block) == 2
    return test('single mark', expose(n, adj, {j: 2 for j in block}))


def arms(test):
    sides = set()
    for w in links():
        if excluded(w, test):
            continue
        choices = [after(w, i) for i in range(7) if w[i] == 7]
        assert len({charge(s) for s in choices}) == 1
        assert sum(map(share, choices)) == 2*charge(choices[0])
        for s in choices:
            assert share(s) == share(s[::-1])
            low = (s[0] < 7)+(s[5] < 7)
            assert share(s) <= low+2*(share(s) > 2)
            if share(s) > 2:
                assert all(degrees(s)[i] == 5 for i in (0, 1, 4, 5))
            sides.update((s, s[::-1]))
    return sides


def need(w):
    # Also reserve half a unit at a common five with both flanks high.
    reserve = sum(w[i] == 5 and w[i-1] == w[i+1] == 7 for i in (0, 5))
    return share(w[:6])+share(w[5:]+w[:1])+reserve


def pairs(sides):
    for s, t in product(sides, repeat=2):
        if s[0] != t[5] or t[0] != s[5] or (7 not in s and 7 not in t):
            continue
        w = s+t[1:-1]
        if w == least(w) and need(w) > 0:
            yield w


def short_tests(test):
    sides = arms(test)
    todo = defaultdict(set)
    for w in pairs(sides):
        todo[least(degrees(w))].add(w)
    print('sides, degree words, marked words', len(sides), len(todo),
          sum(map(len, todo.values())), flush=True)
    options = masks(todo)
    while options:
        mask = min(options, key=lambda s: (-len(options[s]), s))
        hit = options.pop(mask)
        if len(hit) < 2:
            break
        if test('short', star(mask, True)[:2]):
            for w in hit:
                del todo[w]
            for group in options.values():
                group.difference_update(hit)
    print('remaining degree words, marked words', len(todo), sum(map(len, todo.values())), flush=True)
    return sorted(todo.items())


def full_tests(test, batch):
    @lru_cache(None)
    def third(s, i):
        n, adj, link = star(s, True)
        u, = (j for j in adj[link[i]] if j < n)
        assert len(adj[u]) == 3
        return test('third', expose(n, adj, {u: 2}))

    @lru_cache(None)
    def private(s, i):
        n = star(s, True)[0]
        if n > 16 or (n == 16 and s[5] != 7):
            return False
        return all(test('joint mark', patch) for patch in extend(s, i))

    for v, words in batch:
        if test('full', star(v, True)[:2]):
            continue
        for w in sorted(words):
            s = degrees(w)
            debt = need(w)
            for i in (0, 5):
                if s[i] == 5 and max(s[i-1], s[i+1]) < 7 and third(s, i):
                    if 4 in (w[i-1], w[i+1]):
                        debt = 0  # Forced high neighbour of a private five.
                    else:
                        debt -= 2
                    if debt <= 0:
                        break
            if debt > 0:
                assert any(private(s, i) for i, v in enumerate(w) if v == 4), (w, debt)


def upper_degrees():
    # The only higher-degree equality cases used from the flow calculation.
    eight = {s for s, marks in receivers(8)}
    nine = {s for s, marks in receivers(9)}
    assert (5, 5, 8)*3 in nine
    for s in product((5, 6, 8), repeat=8):
        if s.count(8) != 2 or s.count(5) < 4:
            continue
        if any(v == 8 and (s[i-1] != 5 or s[(i+1) % 8] != 5)
               for i, v in enumerate(s)):
            continue
        if any(v == 5 and s[i-1] == s[(i+1) % 8] == 8 for i, v in enumerate(s)):
            continue
        if s.count(5) == 4 and not any(
                v == 5 and max(s[i-1], s[(i+1) % 8]) == 6 for i, v in enumerate(s)):
            continue
        assert min(orbit(s)) in eight


@contextmanager
def tester(exe, counts):
    with Popen([exe], stdin=PIPE, stdout=PIPE, text=True) as proc:
        def test(tag, patch):
            n, adj = patch
            if n > 16 or len(adj) > 29:
                counts[tag, 'skip'] += 1
                return False
            code = game(proc, n, adj)
            if code >= OFFSET:
                i, j = divmod(code-OFFSET, 32)
                assert i in (0, 1) and j in adj[n+i]
            kind = 'spoke' if code >= OFFSET else 'rank' if code > 0 else 'open'
            counts[tag, kind] += 1
            return code > 0
        try:
            yield test
        finally:
            proc.stdin.close()
    assert proc.returncode == 0


def main():
    upper_degrees()
    src = Path(__file__).with_name('check_kempe_rings.cpp').read_text()
    kernel, main, _ = src.partition('int main(')
    assert main and kernel.count('return -left;') == 1
    kernel = kernel.replace('return -left;', SPOKES)
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'paths'
        run(['g++', '-std=c++20', '-O3', '-x', 'c++', '-', '-o', exe],
            input=kernel+DRIVER, text=True, check=True)
        counts = Counter()
        with tester(exe, counts) as test:
            pending = short_tests(test)

        def worker(batch):
            subtotal = Counter()
            with tester(exe, subtotal) as test:
                full_tests(test, batch)
            return subtotal

        with ThreadPoolExecutor(4) as pool:
            for part in pool.map(worker, [pending[i::4] for i in range(4)]):
                counts.update(part)
    print('family, complete rankings, missing spokes, inconclusive, skipped')
    for tag in ('single', 'single mark', 'short', 'full', 'third', 'joint mark'):
        print(tag, *(counts[tag, k] for k in ('rank', 'spoke', 'open', 'skip')))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
