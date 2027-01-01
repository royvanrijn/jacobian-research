"""Charge at sevens with three nonadjacent high neighbours. CPython 3.12, g++ 13.3."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_chain import DRIVER, SPOKES, extend, least, masks
from check_kempe_flow import expose, star
from check_kempe_paths import after, arms, degrees, share, tester


def accounting(sides):
    # A, J and the other high vertices, around an all-high five.
    for w in product("AJO", repeat=5):
        debit = reserve = 0
        for i, v in enumerate(w):
            if v == "A":
                debit += 2
            if v == "J":
                debit += 1 + ("A" in (w[i - 1], w[(i + 1) % 5]))
            reserve += "A" in (w[i - 1], v) and "O" not in (w[i - 1], v)
        assert debit <= 6 + reserve
    for s in sides:
        both = sum(s[i] == 5 and s[j] == 7 for i, j in ((0, 1), (5, 4)))
        if share(s) == 4:
            assert s[1] == 4 or s[4] == 4
        if share(s) <= 2:
            assert share(s) + both <= 2
        else:
            assert not both and all(degrees(s)[i] == 5 for i in (0, 1, 4, 5))
        other = share(after(s + (7,), s.index(7))) if 7 in s else 0
        assert max(0, share(s)) + max(0, other) <= 6


# The link at y is Z a X b T c d. The Z side starts at d and ends at a.
# All charges and bounds are doubled.
def side_words(sides):
    for s in sides:
        if max(s[0], s[5]) == 7:
            continue
        for b, c in product([5, 6], repeat=2):
            w = s + (7, b, 7, c)
            value = share(s) + (s[5] == 5 and s[4] == 7)
            bound = (s[0] == 6) + (c == 6)
            if bound == 1 and s == (5, 5, 7, 6, 4, 5):
                bound = 2
            collision = (s[0], b, c) == (6, 5, 5)
            if value > bound or (collision and value > 0):
                yield w, value, bound, collision


def delete_pair(n, adj, v, seven, degree):
    # Remove consecutive rim positions. Each has one newly deleted
    # neighbour, in addition to the earlier contacts recorded in adj.
    assert 0 <= v < n and 0 <= seven < n and (v - seven) % n in (1, n - 1)
    assert degree in (5, 6) and len(adj[seven]) == 3
    expected = {v: degree, seven: 7}
    lengths = {i: d - len(adj[i]) - 2 for i, d in expected.items()}
    r, enlarged = expose(n, adj, lengths)
    # expose appends the newly deleted vertices in order of old rim index.
    assert len(enlarged) - r == len(adj) - n + 2
    assert [len(row) for row in enlarged[-2:]] == [expected[i] for i in sorted(expected)]
    return r, enlarged


def ordinary(test, sides):
    todo = defaultdict(set)
    for w, val, bound, collision in side_words(sides):
        todo[least(degrees(w))].add((w, val, bound, collision))
    print(
        "ordinary degree words, marked cases", len(todo), sum(map(len, todo.values())), flush=True
    )
    options = masks(todo)
    while options:
        mask = min(options, key=lambda s: (-len(options[s]), s))
        hit = options.pop(mask)
        if len(hit) < 2:
            break
        if test("short", star(mask, True)[:2]):
            for w in hit:
                del todo[w]
            for group in options.values():
                group.difference_update(hit)
    print(
        "remaining degree words, marked cases", len(todo), sum(map(len, todo.values())), flush=True
    )

    @lru_cache(None)
    def common(s):
        n, g, link = star(s, True)
        (v,) = (t for t in g[link[0]] if t < n)
        assert len(g[v]) == 3
        return test("third", expose(n, g, {v: 2}))

    @lru_cache(None)
    def private(s, i):
        n = star(s, True)[0]
        if n > 15:
            return False
        return all(test("private", patch) for patch in extend(s, i))

    @lru_cache(None)
    def opposite(s):
        n, g, link = star(s, True)
        assert s[8:] == (7, 5) and s[0] == 6
        (v,) = (t for t in g[link[9]] if t < n and t not in link and len(g[t]) == 1)
        # T is the seven with the exceptional opposite side.
        assert (v - 1) % n == link[8] and g[v] == {link[9]}
        assert g[link[8]] == {n + 1, link[7], link[9]}
        return test("opposite", delete_pair(n, g, v, link[8], 5))

    for t, words in sorted(todo.items()):
        if test("full", star(t, True)[:2]):
            continue
        for w, val, bound, collision in sorted(words):
            s = degrees(w)
            if s[0] == 5 and s[1] < 7 and common(s):
                if w[1] == 4:
                    continue
                val -= 2
            if val <= bound and not (collision and val > 0):
                continue
            if any(private(s, i) for i in range(1, 5) if w[i] == 4):
                continue
            assert val <= bound and collision and opposite(s), (w, val, bound)


def heavy(test, sides):
    branch = {
        u
        for u in product((5, 6, 7), repeat=6)
        if u.count(7) == 2
        and u[0] == u[5] == 5
        and all(u[j - 1] != 7 or u[j] != 7 for j in range(1, 6))
    }
    # For each degree word, record the doubled amount still needed
    # for every marked case before using beta at d.
    pending = defaultdict(dict)
    for c in [5, 6]:
        for s in sides:
            if s[0] == 7 or s[5] != 5:
                continue
            val = share(s) + (s[4] == 7)
            bound = (-2, 0, 1)[(c == 6) + (s[0] == 6)]
            if val > bound:
                w = s + (7, 5, 7, c)
                pending[degrees(w)][w] = val - bound
    # With c=d=5, also test Z in J unless y is its middle neighbour.
    for s in branch:
        if s[1] != 7 or s[4] != 7:
            w = s + (7, 5, 7, 5)
            pending[w][w] = 2
    print(
        "heavy marked cases, degree words",
        sum(map(len, pending.values())),
        len(pending),
        flush=True,
    )

    def common(w):
        n, g, link = star(w, True)
        (v,) = (t for t in g[link[5]] if t < n and t not in link)
        # X is the seven making the heavy assignment.
        assert g[v] == ({link[4], link[5]} if w[4] < 7 else {link[5]})
        assert g[link[6]] == {n + 1, link[5], link[7]}
        return test("middle", delete_pair(n, g, v, link[6], 5))

    def third(w):
        n, g, link = star(w, True)
        (v,) = (t for t in g[link[0]] if t < n)
        assert len(g[v]) == 3
        return test("other tip", expose(n, g, {v: 2}))

    for s, amounts in sorted(pending.items()):
        if common(s):
            continue
        # At d both flanks must be low. Forcing the remaining neighbour
        # high then gives one unit of beta for every case of this word.
        assert s[0] == 5 and max(s[1], s[9]) < 7
        assert third(s) and max(amounts.values()) <= 2, (s, amounts)
        print("paid at d", "".join(map(str, s)), flush=True)


def private_flank(test):
    # X, y with a private five next to b on the X side, T seven and c five.
    # The outer neighbour of b must be low, contrary to both tests.
    n, adj, link = star((5, 7, 7, 7, 5, 5, 7, 5, 7, 7), True)
    u = (link[6] - 1) % n
    assert adj[u] == {link[4], link[5]}
    assert adj[link[6]] == {n + 1, link[5], link[7]}
    for degree in (5, 6):
        assert test("two units", delete_pair(n, adj, u, link[6], degree))


def main():
    src = Path(__file__).with_name("check_kempe_rings.cpp").read_text()
    kernel, main_part, _ = src.partition("int main(")
    assert main_part and kernel.count("return -left;") == 1
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "fork"
        run(
            ["g++", "-std=c++20", "-O3", "-x", "c++", "-", "-o", exe],
            input=kernel.replace("return -left;", SPOKES) + DRIVER,
            text=True,
            check=True,
        )
        counts = Counter()
        with tester(exe, counts) as test:
            sides = arms(test)
            assert len(sides) == 256
            accounting(sides)
            ordinary(test, sides)
            heavy(test, sides)
            private_flank(test)
    print("family, complete rankings, missing spokes, inconclusive, skipped")
    for tag in (
        "single",
        "single mark",
        "short",
        "full",
        "third",
        "private",
        "opposite",
        "middle",
        "other tip",
        "two units",
    ):
        print(tag, *(counts[tag, k] for k in ("rank", "spoke", "open", "skip")))
        assert not counts[tag, "skip"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
