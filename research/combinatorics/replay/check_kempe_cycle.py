"""Half-unit savings at all-high fives. CPython 3.12 and g++ 13.3."""
from collections import Counter
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_flow import star
from check_kempe_mixed import OFFSET, encode
from check_kempe_paths import arms, degrees, share, tester
from check_kempe_chain import DRIVER, SPOKES
from check_kempe_pentagon import delete
from check_kempe_seven import wheel


SRC = Path(__file__).parent


def marked_sides(tmp):
    source = (SRC / 'check_kempe_rings.cpp').read_text()
    kernel, main, _ = source.partition('int main(')
    assert main and kernel.count('return -left;') == 1
    exe = tmp / 'paths'
    run(['g++', '-std=c++20', '-O3', '-x', 'c++', '-', '-o', exe],
        input=kernel.replace('return -left;', SPOKES) + DRIVER, text=True, check=True)
    counts = Counter()
    with tester(exe, counts) as test:
        sides = arms(test)
    assert len(sides) == 256 and not any(v for (tag, k), v in counts.items() if k == 'skip')
    return sorted(sides)


def word(s):
    return ''.join(map(str, s))


def cost_one(sides):
    # The A neighbour after y has side s=(d,e,j,k,Z',f).
    # At y the link is Z,f,X,b,T,c,d.
    for s in sides:
        if s[0] == 7 or s[4:] != (7, 5):
            continue
        assert share(s) <= 1
        for c in (5, 6):
            h = (s[0] == 6) + (c == 6)
            # h - share(s) + 2 beta = 1, beta possible only at d.
            if h - share(s) == 1 or (s[0] == 5 and h - share(s) == -1):
                yield h, s, c


def patches(sides):
    # Exclude an outside five-tip with both outside flanks fives.
    yield 'three', '234', *delete(*wheel([7] * 5), {2: 5, 3: 5, 4: 5}), 6
    cases = sorted(cost_one(sides))
    for h in range(3):
        print('h', h, 'cost-one sides', *(word(s) for i, s, c in cases if i == h))
    assert Counter(i for i, s, c in cases) == {0: 2, 1: 9, 2: 4}
    for h, s, c in cases:
        if h == 0:
            assert degrees(s)[1] == 5
            continue
        if h == 2:
            assert degrees(s)[1] == 5 or s == (6, 6, 4, 5, 7, 5)
            continue
        assert h == 1 and share(s) == 0
        # Both centres Z,y. The six at b allows a true five as well.
        w = degrees(s) + (7, 6, 7, c)
        n, g, link = star(w, True)
        if s[0] == 5:
            assert c == 6 and s[1] < 7
            t, = (u for u in g[link[0]] if u < n)
            assert g[t] == {link[9], link[0], link[1]}
            yield 'beta', word(s), *delete(n, g, {t: 6}), 2
        elif 4 in s:
            mark = link[s.index(4)]
            t = sorted(u for u in g[mark] if u < n)
            assert len(t) == 2 and t[1] == t[0] + 1 and all(len(g[u]) == 2 for u in t)
            yield 'private', word(s), *delete(n, g, {u: 6 for u in t}), 2
        else:
            yield 'direct', word(s), n, g, 2
    # T,y with c=d=6, f=5. Delete Z and the outside tip e of Zd.
    positive = [s for s in sides if s[0] == 6 and s[5] < 7 and share(s) >= 2]
    distinct = sorted(set(map(degrees, positive)))
    assert len(positive) == 18 and len(distinct) == 14
    print('outside marked and degree sides', len(positive), len(distinct))
    for s in distinct:
        n, g, link = star(s + (7, 5, 7, 6), True)
        z = link[8]
        assert g[z] == {n + 1, link[7], link[9]} and g[z + 1] == {link[9]}
        yield 'outside', word(s), *delete(n, g, {z: 7, z + 1: 5}), 2


def check(tmp, batch):
    assert len(batch) == 24
    exe = tmp / 'full'
    run(['g++', '-std=c++20', '-O3', '-march=native', '-fopenmp',
         SRC / 'check_kempe_subsets.cpp', '-o', exe], check=True)
    data = ''.join(encode(i, n, g, k) for i, (tag, label, n, g, k) in enumerate(batch))
    output = run([exe], input=data, capture_output=True, check=True, text=True).stdout
    rows = sorted(tuple(map(int, line.split())) for line in output.splitlines())
    counts, widths, rounds = Counter(), Counter(), Counter()
    for i, ((tag, label, n, g, k), row) in enumerate(zip(batch, rows, strict=True)):
        j, r, initial, left, code = row
        assert i == j and r == n and initial > 0 and code > 0, (tag, label, row)
        assert r <= 16
        widths[tag] = max(widths[tag], n)
        if code >= OFFSET:
            a, b = divmod(code - OFFSET, 64)
            assert 0 < left <= initial and a < k and b in g[n+a]
            counts[tag, 'spoke'] += 1
        else:
            assert left == 0
            counts[tag, 'rank'] += 1
            rounds[tag] = max(rounds[tag], code)
        print(tag, label, *row)
    print('family rankings missing-spokes rim sweeps')
    for tag in widths:
        print(tag, counts[tag, 'rank'], counts[tag, 'spoke'], widths[tag], rounds[tag])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    with TemporaryDirectory() as dirname:
        tmp = Path(dirname)
        sides = marked_sides(tmp)
        check(tmp, list(patches(sides)))
