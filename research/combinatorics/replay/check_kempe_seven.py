"""Generate and test the arcs at isolated sevens. Needs CPython 3.12 and g++."""
from collections import Counter
from itertools import product
from pathlib import Path
from string import digits, ascii_uppercase
from subprocess import run
from tempfile import TemporaryDirectory

def wheel(degrees):
    # Centre v, link h,a,b,c,d, t0 on edge dh, t3 on ha.
    n = sum(degrees)-20
    adj = [set() for _ in range(n+6)]
    p = 0
    for i, d in enumerate(degrees):
        for j in [n+(i+1) % 5, n+5] + [(p+k) % n for k in range(d-3)]:
            adj[n+i].add(j)
            adj[j].add(n+i)
        p += d-4
    return n, adj


def grow(patch, first, extra):
    # Remove this interval of rim vertices. The old rim edges are implicit.
    # Consecutive added vertices share one exterior tip. The interval ends
    # keep their old outside neighbours just before and after the interval.
    m, adj = patch
    old = range(first, first+len(extra))
    assert 0 < first and old[-1] < m-1
    lengths = [d-len(adj[j])-(j > first)-(j < old[-1])-1
               for j, d in zip(old, extra, strict=True)]
    assert min(lengths) >= 1
    n = m + sum(lengths)-1-len(extra)
    out = [set() for _ in range(n+len(adj)-m+len(extra))]

    def ren(j):
        if j in old:
            return len(out)-len(extra)+j-first
        return j if j < first else j+n-m

    for i in range(len(adj)):
        for j in adj[i]:
            out[ren(i)].add(ren(j))

    def edge(i, j):
        assert j not in out[i] and i != j
        out[i].add(j)
        out[j].add(i)

    p = first-1
    for j, size in zip(old, lengths, strict=True):
        if j > first:
            edge(ren(j), ren(j-1))
        for t in range(p, p+size+1):
            edge(ren(j), t)
        p += size
    assert [len(out[ren(j)]) for j in old] == extra
    return n, out


def cases():
    # The second five on h is at distance 2 or 3. The first six
    # after h in the link of v lies on the short side.
    for b, c in product((5, 6), repeat=2):
        v = wheel([7, 6, b, c, 6])
        yield grow(v, 3, [5])
        yield grow(v, 2, [5, 6])

    # Distance 1. a is private, or sees a second isolated seven.
    for b in (5, 6):
        v = wheel([7, 5, b, 6, 6])
        yield grow(v, 3, [6, 6])
        for z in (5, 6):
            w = grow(v, 3, [6, 7, z])
            if min(b, z) == 5:
                yield w
                continue
            # The remaining three places in the second seven's link
            # are at positions 4,5,6. Take a five nearest an end.
            assert w[1][-2] == {4, 5, 6, 14, 15, 19, 21}
            for first in (4, 6):
                yield grow(w, first, [5])
            yield grow(w, 4, [6, 5])


# Use only the kernel preceding main. The input consists exclusively of
# the arcs generated above. Count the initially unfilled states as a control.
DRIVER = r"""
int main() {
    Disk d;
    while (d.read()) {
        Ring ring(d.r, 2);
        vector<int> depth(ring.total, -1);
        Fill f(d, ring, depth);
        f.visit(0,0,0,0,0,0);
        d.recorded = f.filled;
        int rounds = solve(d, ring);
        assert(rounds > 0);
        cout << d.id << ' ' << d.r << ' ' << ring.total-f.filled
             << ' ' << rounds << endl;
        d = Disk{};
    }
    assert(cin.eof());
}
"""


def check():
    labels = digits+ascii_uppercase
    lines = []
    sizes = []
    for case, (n, adj) in enumerate(cases()):
        text = ''.join(labels[j]+labels[i] for i in range(n, len(adj))
                       for j in sorted(adj[i]) if j < i)
        lines.append(f'{case} {len(adj)} {n} 0 {text}\n')
        sizes.append(n)
    assert Counter(sizes) == {9: 1, 10: 5, 11: 5, 12: 2, 13: 2, 14: 1}
    src = Path(__file__).with_name('check_kempe_rings.cpp').read_text()
    kernel, main, _ = src.partition('int main(')
    assert main
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'seven'
        run(['g++', '-std=c++20', '-O3', '-x', 'c++', '-', '-o', exe],
            input=kernel+DRIVER, check=True, text=True)
        result = run([exe], input=''.join(lines), stdout=-1, check=True, text=True)
    total = Counter()
    height = Counter()
    for i, line in enumerate(result.stdout.splitlines()):
        case, n, initial, rounds = map(int, line.split())
        assert case == i and sizes[i] == n and initial > 0 and rounds > 0
        total[n] += initial
        height[n] = max(height[n], rounds)
    assert len(result.stdout.splitlines()) == len(lines)
    assert [total[n] for n in range(9, 15)] == [550, 8838, 28827, 36738, 111799, 172267]
    assert [height[n] for n in range(9, 15)] == [5, 6, 9, 10, 7, 7]
    print('rim, tests, initially unfilled, maximum rounds')
    for n, count in sorted(Counter(sizes).items()):
        print(n, count, total[n], height[n])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
