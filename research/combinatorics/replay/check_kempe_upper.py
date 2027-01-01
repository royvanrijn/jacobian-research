"""Mixed seven with at least four high neighbours, CPython 3.12 and g++ 13.3."""
from collections import Counter
from subprocess import run
from check_kempe_continuation import paired
from check_kempe_flow import star
from check_kempe_gaps import fits, DIRECT, DEBIT
from check_kempe_mixed import OFFSET, encode
from check_kempe_paths import share, degrees
from check_kempe_pentagon import wheel, delete
from check_kempe_sectors import triangle


def word(s):
    return "".join(map(str, s))


def q5(groups):
    # Wheel at a with link I,Y,P,v,w. Outside tip of wI is 0.
    n, g = wheel((7, 7, 7, 5, 5))
    assert n == 11
    for extra in ({9: 5}, {9: 6, 10: 6}):
        yield 'boundary', str(extra), *delete(n, g, {2: 5, 3: 5} | extra), 6
    prefixes = [(5, 5, 7, 7), (6, 5, 5, 7), (6, 6, 5, 5)]
    for s in groups[3]:
        if s[4] == 7:
            assert any(all(x <= y for x, y in zip(degrees(s[:4]), p)) for p in prefixes)
    # Triangle centres Y,Q,P, positions 0=a,4=R,8=k.
    # Retain ALL three exclusive positions at P, regardless of degree.
    for p in prefixes:
        w = (5, 7, 5, 7, 7) + p[::-1] + (7, 7, 7)
        n, g, l = triangle(w)
        i = l[1]
        assert g[i] == {n, l[0], l[2]} and g[i-1] == {l[0]}
        yield 'relay', word(w), *delete(n, g, {i: 7, i-1: 5}), 2


def q41(sides):
    # I c d R Q P a, with I isolated.
    missing = []
    for s in sides:
        for d in (5, 6):
            if share(s) > 2 and d == 5:
                continue   # KEMPE_FLOW
            need = share(s) - 2 * ((s[0] == 6) + (d == 6))
            if need <= 0:
                continue
            w = s + (7, 7, 7, d)
            ref = w[5::-1] + w[:5:-1]
            if any(fits(t, m, need, b) for t in (w, ref)
                   for b, options in ((False, DIRECT), (True, DEBIT)) for m in options):
                continue
            missing.append(w)
    print('outside gap masks', *(word(v) for v in missing))
    assert len(missing) == 6
    for w in missing:
        yield 'one isolated', word(w), *star(degrees(w), True)[:2], 2

    # Last path edge from J0 at a=5 or 6. At c the singleton is five.
    w = (5, 7, 6, 7, 5, 5, 7, 7, 7, 5)
    yield 'path', word(w), *star(w, True)[:2], 2
    # Opposite of an extension, at m=2. Delete middle and private five.
    w = (5, 7, 5, 7, 5, 6, 7, 7, 7, 5)
    n, g, l = star(w, True)
    assert l[1] == 1 and g[0] == {l[0], l[9]} and g[1] == {n, l[0], l[2]}
    yield 'opposite', word(w), *delete(n, g, {0: 5, 1: 7}), 2


def q42(sides):
    # K,Y at a positive A assignment, with c=6. Q is high, so retain it.
    for s in sides:
        if s[0] != 6 or s[5] != 5 or share(s) <= 0:
            continue
        n, g, l = star(degrees(s) + (7, 5, 7, 7), True)
        z, = (i for i in g[l[5]] if i < n and i not in l)
        assert z + 1 == l[6] and len(g[z]) == 1 + (s[4] < 7)
        assert g[l[6]] == {l[5], n+1, l[7]}
        extra = {z: 5, l[6]: 7}
        if word(s) in ('667645', '676645'):
            assert g[z-1] == {l[3], l[4]}
            extra[z-1] = 6
        yield 'other assignment', word(s), *delete(n, g, extra), 2

    # K,Y at a receipt with singleton c=6. U sends positively to K.
    # KEMPE_BRIDGE extensions(), with the last position retained.
    words = sorted({degrees(x) for x in sides if x[0] == 6 and share(x) > 0})
    assert len(words) == 34
    for t in words:
        w = (6, 7, t[5], 7, 5, 5, 7, 5, 7, 7)
        n, g = paired(w)
        (u,) = (v for v in g[n] if v < n and n + 2 in g[v] and n + 3 in g[v])
        assert g[u] == {n, n + 2, n + 3}
        n, g = delete(n, g, {u: 7})
        pp = [(u - 1 + i) % n for i in range(4)]
        assert [len(g[i]) for i in pp] == [2, 1, 1, 2]
        low = {i: v for i, v in zip(pp, t[1:-1], strict=True) if v < 7}
        yield 'two isolated', word(t), *delete(n, g, low), 2


def upper(exe, sides, groups):
    batch = [*q5(groups), *q41(sides), *q42(sides)]
    data = ''.join(encode(i, n, g, k) for i, (tag, label, n, g, k) in enumerate(batch))
    output = run([exe], input=data, capture_output=True, check=True, text=True).stdout
    rows = sorted(tuple(map(int, line.split())) for line in output.splitlines())
    counts, widths, rounds = Counter(), Counter(), Counter()
    for i, ((tag, label, n, g, k), row) in enumerate(zip(batch, rows, strict=True)):
        j, r, initial, left, code = row
        assert i == j and r == n and initial > 0 and code > 0, (tag, label, row)
        widths[tag] = max(widths[tag], n)
        if code >= OFFSET:
            a, b = divmod(code - OFFSET, 64)
            assert 0 < left <= initial and a < k and b in g[n+a]
            counts[tag, 'spoke'] += 1
        else:
            assert left == 0
            counts[tag, 'rank'] += 1
            rounds[tag] = max(rounds[tag], code)
    print('family rankings missing-spokes rim sweeps')
    for tag in widths:
        print(tag, counts[tag, 'rank'], counts[tag, 'spoke'], widths[tag], rounds[tag])
