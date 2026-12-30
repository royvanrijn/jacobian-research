"""All-subset interval controls and mixed high edges. CPython 3.12 and g++ 13.3."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from string import ascii_uppercase, digits
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_charge import can_fill, failures, ring_words, signatures
from check_kempe_flow import star
from check_kempe_paths import after, degrees, links, share

OFFSET = 10**6


def controls():
    # The single pentagon has five genuine survivors and no missing spoke.
    yield 5, [{5} for _ in range(5)] + [set(range(5))], 1
    for s, double in [
        ((5, 5, 6, 6, 6), False),
        ((5, 5, 6, 6, 7), False),
        ((5, 5, 7, 7, 5, 5, 6, 5, 7, 7), True),
    ]:
        n, adj, _ = star(s, double)
        yield n, adj, 1 + double

    # Put an interior vertex whose edges all have witnesses first. The
    # first missing edge is at the second interior vertex in this order.
    n, adj, _ = star((5, 5, 7, 7, 7, 5, 7, 7, 7, 5), True)
    order = list(range(len(adj)))
    order[10], order[14] = order[14], order[10]
    yield n, [{order[v] for v in adj[i]} for i in order], 2


def direct(n, adj, count):
    # Work with words and explicit interval translations. No bit packing.
    live = {w for w in ring_words(n) if not can_fill(w, adj)}
    initial = len(live)
    while True:
        drop = {
            w
            for w in live
            if any(
                not any(all(v in live for v, _ in col) for col in signatures(w, h))
                for h in (1, 2, 3)
            )
        }
        if not drop:
            break
        live -= drop
    if not live:
        return initial, 0, []
    witnesses = {e for w in live for e in failures(adj, w)}
    missing = [
        (i, j)
        for i in range(n, n + count)
        for j in sorted(adj[i])
        if (max(i, j), min(i, j)) not in witnesses
    ]
    return initial, len(live), missing


def encode(index, n, adj, count):
    labels = digits + ascii_uppercase
    edges = "".join(
        labels[j] + labels[i] for i in range(n, len(adj)) for j in sorted(adj[i]) if j < i
    )
    return f"{index} {len(adj)} {n} {count} {edges}\n"


def compare(exe):
    disks = list(controls())
    data = "".join(encode(i, *disk) for i, disk in enumerate(disks))
    res = run([exe], input=data, capture_output=True, check=True, text=True)
    rows = sorted(tuple(map(int, row.split())) for row in res.stdout.splitlines())
    for i, (disk, row) in enumerate(zip(disks, rows, strict=True)):
        n = disk[0]
        initial, left, missing = direct(*disk)
        assert row[:4] == (i, n, initial, left)
        code = row[4]
        if not left:
            assert 0 < code < OFFSET
        elif missing:
            assert code >= OFFSET
            a, b = divmod(code - OFFSET, 64)
            assert (n + a, b) == missing[0]
        else:
            assert code == -left
        print(n, initial, left, missing)

    # Odd single-apex wheels. Every four-colour state survives. For each
    # binary cut, take a bit value with a run of length at least two and
    # isolate every run of that value. The long run retains both second
    # colours for its bit, and the other bit value is unchanged. Every
    # spoke has a witness by using its colour exactly once on the rim.
    data = ""
    expected = []
    for r in range(7, 20, 2):
        n_bad = (3**r - 3 - 4 * (2**r - 2)) // 24
        expected.append((r, r, n_bad, n_bad, -n_bad))
        data += encode(r, r, [{r} for _ in range(r)] + [set(range(r))], 1)
    res = run([exe], input=data, capture_output=True, check=True, text=True)
    observed = sorted(tuple(map(int, row.split())) for row in res.stdout.splitlines())
    assert observed == expected
    print("odd wheels", len(observed), "largest", observed[-1])


def joint(s):
    # The first six positions are the seven-side, with tips at 0 and 5.
    # A 7 means retain a position of arbitrary degree. The first two
    # interior positions must be the two centres for the spoke test.
    m = len(s)
    width = [v - 4 - (i in (0, 5)) if v < 7 else 0 for i, v in enumerate(s)]
    n = sum(width) + s.count(7) + sum(v < 7 and s[i - 1] == 7 for i, v in enumerate(s))
    adj = [set() for _ in range(n + 2 + m - s.count(7))]

    def edge(i, j):
        assert i != j and i not in adj[j]
        adj[i].add(j)
        adj[j].add(i)

    edge(n, n + 1)
    link = []
    p, inside = 0, n + 2
    for i, v in enumerate(s):
        if v == 7:
            u = p
            p += 1
        else:
            u = inside
            inside += 1
            for j in range(p, p + width[i] + 1):
                edge(u, j % n)
            p += width[i] + (s[(i + 1) % m] == 7)
        link.append(u)
        if i <= 5:
            edge(n, u)
        if i == 0 or i >= 5:
            edge(n + 1, u)
    for i, u in enumerate(link):
        if u >= n or link[i - 1] >= n:
            edge(u, link[i - 1])
    assert p == n and inside == len(adj)
    assert [len(row) for row in adj[n:]] == [7, m - 3] + [v for v in s if v < 7]
    return n, adj


def matchable(y, need):
    # Match the necessary number of private fives to adjacent sixes.
    # Common positions 1 and d-1 are next to the high vertex at 0.
    sixes = [j for j in range(1, len(y)) if y[j] == 6]
    for chosen in combinations(sixes, need):
        for signs in product((-1, 1), repeat=need):
            marks = {j + t for j, t in zip(chosen, signs)}
            if len(marks) == need and all(2 <= j <= len(y) - 2 and y[j] == 5 for j in marks):
                return True
    return False


def masks(d, i):
    # Preserve the selected pair of fives and the actual common tips.
    # Retain the run of noncommon positions after that pair if its length
    # is at least two. This saves 2-i positions on the facial walk.
    a = (6,) * i + (5, 5) + ((7,) if i < 2 else (6,)) * (3 - i) + (6,)
    words = list(product((5, 6), repeat=d - 3))
    todo = set()
    for b in words:
        y = (7, a[5]) + b + (a[0],)
        need = max(0, 2 * (d - 6) - y.count(5))
        if matchable(y, need):
            todo.add(b)
    count = len(todo)
    # Pad the receiver's side to at most five sixes, using as many as
    # possible subject to the 19-position limit for the whole rim.
    sixes = min(5, 16 - d - i)
    options = {}
    for t in words:
        if t.count(6) != sixes:
            continue
        options[t] = {
            b
            for b in todo
            if any(all(u <= v for u, v in zip(w, t)) for w in ((b, b[::-1]) if i == 2 else (b,)))
        }
    return count, cover(a, todo, options)


def cover(a, todo, options):
    selected = []
    while todo:
        t = min(options, key=lambda z: (-len(options[z] & todo), z))
        hit = options.pop(t) & todo
        assert hit
        selected.append(a + t)
        todo -= hit
    return selected


def twelve():
    # Two five-tips, W at least -1. Keep five sixes among the other nine
    # positions, allowing reflection because the sender mask is symmetric.
    a = (5, 5, 7, 7, 5, 5)
    words = list(product((5, 6), repeat=9))
    todo = {b for b in words if matchable((7, 5) + b + (5,), max(0, 9 - b.count(5)))}
    options = {
        t: {b for b in todo if any(all(u <= v for u, v in zip(w, t)) for w in (b, b[::-1]))}
        for t in words
        if t.count(6) == 5 and t <= t[::-1]
    }
    print("ordered candidates at twelve", len(todo))
    return cover(a, todo, options)


def eight(existing):
    # All positive assignments from a seven with two high neighbours.
    # A preliminary superset suffices, without any individual star tests.
    sides = set()
    for w in links():
        if w.count(7) != 2:
            continue
        for i, v in enumerate(w):
            if v != 7:
                continue
            s = after(w, i)
            if max(s[0], s[5]) < 7 and share(s) > 0:
                t = degrees(s)
                sides.add(min(t, t[::-1]))

    def covers(a, t):
        return a[0] == t[0] and a[5] == t[5] and all(x <= y for x, y in zip(a, t))

    print("positive sides at eight before covering", len(sides))
    for a in sorted(sides):
        if not any(t != a and (covers(a, t) or covers(a, t[::-1])) for t in sides | existing):
            yield a + (6,) * 5


def candidates(d):
    for i in range(3):
        a = (6,) * i + (5, 5) + (6,) * (4 - i)
        for b in product((5, 6, 7), repeat=d - 3):
            if not 1 <= b.count(7) <= 10 - d or (i == 2 and b > b[::-1]):
                continue
            y = (7, a[5]) + b + (a[0],)
            eligible = sum(y[j] == 5 and max(y[j - 1], y[j + 1]) == 6 for j in range(2, d - 1))
            discount = int(a[0] == 5 and b[-1] == 7)
            if y.count(5) + min(eligible, y.count(6)) - discount > 2 * (d - 6):
                yield a, b


def cases():
    # X is the rule 1 sender. Its side is 55**55.
    a = (5, 5, 7, 7, 5, 5)
    for d in (8, 9, 10):
        yield "X-leaf", a + (6,) * (d - 3)
    # Four or more fives on eight positions. Partition into 3, 2, 3.
    # Keep one pair in one block, using reversal for the last triple.
    for block in (range(3), range(3, 5)):
        for pair in combinations(block, 2):
            yield "X-leaf", a + tuple(5 if i in pair else 6 for i in range(8))
    # Link 55L6L55X. Keep the two L on the rim.
    yield "mixed", a + (5, 7, 6, 7, 5)
    for d in (8, 9):
        for a, b in candidates(d):
            yield f"L-branch {d}", a + b


def check(exe):
    tests = []
    totals = Counter()
    for d in range(8, 12):
        for i in range(3):
            count, words = masks(d, i)
            totals[d] += count
            tests.extend((f"L-leaf {d}", word) for word in words)
    tests.extend(cases())
    tests.extend(("X-twelve", word) for word in twelve())
    existing = {s[:6] for _, s in tests if s[6:] == (6,) * 5}
    assert len(existing) == 4
    tests.extend(("positive-eight", word) for word in eight(existing))
    patches = [joint(s) for tag, s in tests]
    data = "".join(encode(i, *patch, 2) for i, patch in enumerate(patches))
    result = run([exe], input=data, capture_output=True, check=True, text=True)
    rows = sorted(tuple(map(int, line.split())) for line in result.stdout.splitlines())
    ranks, spokes, sweeps, rims = Counter(), Counter(), Counter(), Counter()
    for i, ((tag, s), patch, row) in enumerate(zip(tests, patches, rows, strict=True)):
        n, adj = patch
        j, r, initial, left, code = row
        assert i == j and n == r and initial > 0 and code > 0, (s, row)
        rims[tag] = max(rims[tag], r)
        if code >= OFFSET:
            v, u = divmod(code - OFFSET, 64)
            assert left > 0 and v in (0, 1) and u in adj[n + v]
            spokes[tag] += 1
            print("missing spoke", "".join(map(str, s)), row, (n + v, u))
        else:
            assert not left
            ranks[tag] += 1
            sweeps[tag] = max(sweeps[tag], code)
    print("ordered candidate counts at leaves", sorted(totals.items()))
    print("family, complete rankings, missing spokes, maximum rim and sweeps")
    for tag in rims:
        print(tag, ranks[tag], spokes[tag], rims[tag], sweeps[tag])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    src = Path(__file__).with_name("check_kempe_subsets.cpp")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "subsets"
        run(["g++", "-std=c++20", "-O3", "-march=native", "-fopenmp", src, "-o", exe], check=True)
        compare(exe)
        check(exe)
