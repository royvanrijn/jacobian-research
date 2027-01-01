"""Branch deficits and five-cycles of sevens. CPython 3.12 and g++ 13.3."""

from collections import Counter
from itertools import permutations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_flow import expose, star
from check_kempe_mixed import OFFSET, encode
from check_kempe_seven import wheel


def delete(n, adj, degrees):
    # Each newly deleted neighbour takes away one endpoint of the path.
    lengths = {
        i: v - len(adj[i]) - ((i - 1) % n in degrees) - ((i + 1) % n in degrees) - 1
        for i, v in degrees.items()
    }
    assert min(lengths.values()) >= 0
    r, g = expose(n, adj, lengths)
    assert [len(row) for row in g[-len(degrees) :]] == [degrees[i] for i in sorted(degrees)]
    return r, g


def branch():
    # Wheel around b with link X, y, L, D, z. The tips a,c are at 3,6.
    for d in (5, 6):
        yield "force D", *delete(*wheel([7, 7, 7, d, 5]), {3: 5, 6: 5}), 6
    base = wheel([7, 7, 7, 7, 5])
    assert base[0] == 13
    for i, values in ((9, [5]), (7, [5]), (8, [5, 6]), (7, [6, 6, 6])):
        yield "link L", *delete(*base, {3: 5, 6: 5} | dict(enumerate(values, i))), 6
    for tail in permutations((5, 6, 7)):
        # U, S, Q, P. A 7 in a mask means retain that rim position.
        extra = {i: v for i, v in enumerate((6,) + tail, 9) if v < 7}
        yield "link D", *delete(*base, {3: 5, 6: 5} | extra), 6

    for t in sorted(set(permutations((5, 5, 6, 7)))):
        # V,L with common tips U,W. Expose z and D, in that order.
        n, adj, link = star((6,) + t + (6, 5, 7, 5, 7), True)
        d = link[9]
        assert adj[d - 1] == {link[8]} and adj[d] == {n + 1, link[8], link[0]}
        yield "link V", *delete(n, adj, {d - 1: 5, d: 7}), 2


def sides():
    masks = sorted(set(permutations((5, 6, 6, 7))))
    triples = [t + (5,) for t in permutations((5, 6, 7))]
    private = [(6, 7, 6, 5), (7, 6, 6, 5)]
    for t in [t for t in masks if t[3] != 5] + triples + private:
        # T,y with common tips c,b. Expose the next five at b and X.
        n, adj, link = star((6,) + t + (5, 7, 5, 7, 6), True)
        (z,) = (i for i in adj[link[5]] if i < n and i not in link)
        assert len(adj[z]) == 1 + (t[3] < 7)
        assert (z + 1) % n == link[6]
        extra = {z: 5, link[6]: 7}
        if t in private:
            assert adj[z - 1] == {link[3], link[4]}
            extra[z - 1] = 6
        yield "side T", *delete(n, adj, extra), 2

    for t in masks:
        # Z,y when d is a five. Delete X and the five next to it.
        n, adj, link = star((5,) + t + (5, 7, 5, 7, 6), True)
        x = link[6]
        z = (x + 1) % n
        assert adj[x] == {n + 1, link[5], link[7]} and adj[z] == {link[7]}
        yield "side Z", *delete(n, adj, {x: 7, z: 5}), 2


def pentagon():
    # The rim is five triples t_i, u_i, v_i indexed from zero.
    for mask in ("557557777666677", "577577777577777"):
        degrees = {i: int(v) for i, v in enumerate(mask) if v != "7"}
        yield "five-cycle", *delete(*wheel([7] * 5), degrees), 6
    for v in (5, 6):
        # Both endpoints mark this edge. The outer tip is a five.
        n, adj, link = star((5, 5, 7, 6, 7, 5, 7, 6, 7, v), True)
        (u,) = (i for i in adj[link[0]] if i < n)
        assert adj[u] == {link[0], link[1], link[9]}
        yield "outer tip", *delete(n, adj, {u: 6}), 2


def check(exe):
    tests = [*branch(), *sides(), *pentagon()]
    assert len(tests) == 57
    data = "".join(encode(i, n, adj, k) for i, (_, n, adj, k) in enumerate(tests))
    result = run([exe], input=data, capture_output=True, check=True, text=True)
    rows = sorted(tuple(map(int, line.split())) for line in result.stdout.splitlines())
    ranks, spokes, sweeps, rims = Counter(), Counter(), Counter(), Counter()
    for i, ((tag, n, adj, k), row) in enumerate(zip(tests, rows, strict=True)):
        j, r, initial, left, code = row
        assert i == j and n == r and initial > 0 and code > 0, (tag, row)
        rims[tag] = max(rims[tag], r)
        if code >= OFFSET:
            v, u = divmod(code - OFFSET, 64)
            assert left > 0 and v < k and u in adj[n + v]
            spokes[tag] += 1
            print("missing spoke", tag, row, (n + v, u))
        else:
            assert not left
            ranks[tag] += 1
            sweeps[tag] = max(sweeps[tag], code)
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
        check(exe)
