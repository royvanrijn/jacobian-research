"""W33–W35. Ordered meridians, fixed reference sheet. Run with assertions."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from pathlib import Path
from subprocess import Popen, run, PIPE
from tempfile import TemporaryDirectory

import numpy as np

from check_weil_divisors import (
    dot, minus, mul, mw, mww, one, reflect, reflection_table, root_orbit,
    roots, w, ww, zero,
)
from check_weil_hurwitz import product_columns, sub


def profiles(output, lines):
    # Count one prescribed ordering 1...12...23...3 for each triple.
    rows = iter(output.splitlines())
    counts = [{(0, 0, 0): 1}]
    for length in range(1, 11):
        old, new = map(int, next(rows).split())
        assert old == len(counts)
        nxt = [Counter() for _ in range(new)]
        for src in counts:
            data = iter(map(int, next(rows).split()))
            total = Counter()
            for d, j, mult in zip(data, data, data, strict=True):
                total[d] += mult
                for (u, v, t), number in src.items():
                    if (d == 1 and (v or t)) or (d == 2 and t):
                        continue
                    nxt[j][u+(d == 1), v+(d == 2), t+(d == 3)] += number*mult
            assert total == {1: 126, 2: 5670, 3: 10080}
        counts = nxt
        assert sum(sum(row.values()) for row in counts) == sum(
            126**u * 5670**v * 10080**(length-u-v)
            for u in range(length+1) for v in range(length-u+1))
    result = Counter()
    for row in rows:
        j, *word = map(int, row.split())
        assert len(word) == 20
        if all(x == zero for col in product_columns(lines, word) for x in col):
            result.update(counts[j])
    # Ninth-disc data plus the type of the product of the two singles.
    by_count = Counter()
    for m in range(10):
        for k in range(m+1):
            for d in (1, 2, 3):
                n = result[9-m+(d == 1), m-k+(d == 2), k+(d == 3)]
                assert n % 3**k == 0
                by_count[m] += comb(9, m)*comb(m, k)*(n//3**k)
    print("Nonempty ten-block profiles", len(result))
    for profile in sorted(result):
        print(profile, result[profile])
    print("Local pure orbits by nonidentity disc count", list(by_count.values()))
    assert by_count.total() == 370337615714713523555325523968000
    assert set(result) == {(10-v-k, v, k) for v in range(11)
                           for k in range(11-v)} - {(9, 1, 0), (9, 0, 1), (8, 1, 1)}
    print("Total", by_count.total())


P = 97
Z = 35
SAMPLES = (42, 46, 50, 76, 65, 96, 75, 72)
I = np.eye(126, dtype=np.int64)
LABELS = range(1, 11)


def eliminate(matrix, kernel=False):
    a = matrix % P
    pivots = []
    for j in range(a.shape[1]):
        k = len(pivots)
        rows = a[k:, j].nonzero()[0]
        if not len(rows):
            continue
        lead = k+rows[0]
        a[[lead, k]] = a[[k, lead]]
        a[k, j:] = a[k, j:]*pow(int(a[k, j]), -1, P) % P
        change = a[:, j].nonzero()[0]
        change = change[change != k] if kernel else change[change > k]
        a[change, j:] = (a[change, j:] - np.outer(a[change, j], a[k, j:])) % P
        pivots.append(j)
    if not kernel:
        return len(pivots)
    free = [j for j in range(a.shape[1]) if j not in pivots]
    basis = np.eye(a.shape[1], dtype=np.int64)[:, free]
    basis[pivots, :] = -a[:len(pivots), free] % P
    assert not np.any((matrix % P) @ basis % P)
    return basis


def null(matrix):
    return eliminate(matrix, True)


def act(g, m):
    # Left multiplication by a monomial matrix.
    return m[g.nonzero()[1]] * g[g.nonzero()][:, None] % P


def diff(g, m):
    return (m-act(g, m)) % P


def setup(lines, table):
    global roots126, conj, idx, T, E, L
    roots126, conj = lines, table
    assert (Z**2+Z+1) % P == 0
    units = (one, minus, w, ww, mw, mww)
    idx = {tuple(mul(c, x) for x in v): (i, c)
           for i, v in enumerate(lines) for c in units}
    assert len(idx) == 756
    T = []
    for t in lines:
        cols = [idx[reflect(t, v)] for v in lines]
        mat = np.array([I[j]*((a+Z*b) % P) for j, (a, b) in cols]).T
        assert np.array_equal(act(mat, mat), I)
        T.append(mat)
    E = np.array([[(a+b*Z) % P for a, b in v] for v in lines]).T
    assert eliminate(E) == 6
    L = {i: idx[tuple(mul((3, 0) if dot(v, v) == (2, 0) else (2, 1), x)
                      for x in v)][0] for i, v in enumerate(roots, 1)}


def space(*conditions):
    return null(np.vstack((E, *conditions)))


def fixed(word):
    return space(*(I-T[k] for k in word))


def rotation(i, j):
    a, b = T[L[i]], T[L[j]]
    g = act(a, b)
    d = 2 if np.array_equal(g, act(b, a)) else 3
    assert not np.array_equal(g, I)
    assert np.array_equal(np.linalg.matrix_power(g, d) % P, I)
    return a, b, g, d


def local_orbits():
    # Projective products distinguish all cyclic Hurwitz lists, even
    # before checking their actual linear products.
    pairs = {}
    for i, a in enumerate(conj):
        for j, b in enumerate(conj):
            pairs.setdefault(bytes(a[x] for x in b), set()).add((i, j))
    assert Counter(map(len, pairs.values())) == {126: 1, 2: 2835, 3: 3360}
    for words in pairs.values():
        for i, j in words:
            assert (j, conj[j][i]) in words
            if len(words) == 2:
                assert conj[j][i] == i
            if len(words) == 3:
                assert conj[j][i] not in (i, j)

    def triple(t):
        todo = [t]
        seen = {t}
        for v in todo:
            for moves in ((0, 0), (1, 1), (0, 1)*3):
                u = v
                for l in moves:
                    a, b = u[l:l+2]
                    u = u[:l]+(b, conj[b][a])+u[l+2:]
                if u not in seen:
                    todo.append(u)
                    seen.add(u)
        return seen

    def summary(t):
        orbit = triple(t)
        letters = list(set(t))
        for x in letters:
            for r in t:
                if conj[r][x] not in letters:
                    letters.append(conj[r][x])
        # Exact order in the 756-vector action. The letter permutation
        # and a unit per letter suffice.
        perm = np.arange(126)
        scale = np.ones(126, dtype=np.int64)
        for k in reversed(t):
            scale = scale*T[k][conj[k], np.arange(126)][perm] % P
            perm = np.array(conj[k])[perm]
        powers, values = np.arange(126), np.ones(126, dtype=np.int64)
        for order in range(1, 7):
            values = values*scale[powers] % P
            powers = perm[powers]
            if np.array_equal(powers, np.arange(126)) and (values == 1).all():
                break
        else:
            raise AssertionError(t)
        types = {1 if a == b else 2 if conj[a][b] == b else 3 for a, b, _ in orbit}
        return len(letters), order, len(orbit), tuple(sorted(types))

    rows = Counter(summary((0, i, j)) for i in range(126) for j in range(126))
    assert rows == {(1, 2, 1, (1,)): 1, (2, 2, 1, (1,)): 45, (2, 2, 1, (2,)): 90,
                    (3, 2, 1, (2,)): 540, (3, 2, 8, (1, 3)): 320,
                    (4, 6, 3, (2,)): 2880, (4, 6, 3, (3,)): 1440,
                    (6, 4, 16, (2, 3)): 8640, (9, 6, 24, (3,)): 1920}
    print("Pair products and triple pure orbits checked")


def exact_plane(word, a, b, r, other):
    # Find a fixed vector on symbols, then apply 378 I - evaluation* evaluation.
    # Work in Z[w] here. Check the two-dimensional space before any reduction.
    def add(x, y):
        return sub(x, sub(zero, y))

    def apply(k, v):
        out = [zero]*126
        for line, x in zip(roots126, v, strict=True):
            j, unit = idx[reflect(roots126[k], line)]
            out[j] = mul(unit, x)
        return out

    def delta(k, v):
        return [sub(x, y) for x, y in zip(v, apply(k, v), strict=True)]

    def independent(v, u):
        pivot = next((i for i, x in enumerate(v) if x != zero), None)
        return pivot is not None and any(mul(x, u[pivot]) != mul(y, v[pivot])
                                         for x, y in zip(v, u, strict=True))

    generators = [a]+[l for j, l in enumerate(word) if j != r]
    for start in range(126):
        v = [zero]*126
        v[start] = one
        queue = [start]
        for j in queue:
            for k in generators:
                dest, unit = idx[reflect(roots126[k], roots126[j])]
                if v[dest] == zero:
                    v[dest] = mul(unit, v[j])
                    queue.append(dest)
        if any(any(x != zero for x in delta(k, v)) for k in generators):
            continue
        image = [zero]*6
        for x, line in zip(v, roots126, strict=True):
            image = [add(t, mul(x, y)) for t, y in zip(image, line, strict=True)]
        v = [sub(mul((378, 0), x), dot(line, image))
             for x, line in zip(v, roots126, strict=True)]
        if any(x != zero for x in v):
            break
    u = apply(word[r], v)
    assert independent(v, u)
    for k in generators+[b, word[r]]:
        x, y = delta(k, v), delta(k, u)
        assert not independent(x, y)
        assert any(z != zero for z in x+y) == (k in (b, word[r], word[other]))


def scan(proc, blocks):
    cols = blocks[0][0].shape[1]
    out = [str(cols), str(len(blocks))]
    for choices in blocks:
        out.append(str(len(choices)))
        for m in choices:
            assert m.shape[1] == cols
            m = m[m.any(axis=1)]
            out.append(str(len(m)))
            out.append(' '.join(map(str, m.ravel().tolist())))
    print(' '.join(out), file=proc.stdin, flush=True)
    line = proc.stdout.readline()
    assert line.endswith('\n')
    data = iter(map(int, line.split()))
    answer = {}
    for number, defect in zip(data, data, strict=True):
        key = tuple(map(int, str(number).zfill(len(blocks))))
        answer[key] = defect
    return answer


def triple_test(i, j, word, samples, defect):
    a, b, g, d = rotation(i, j)
    h = fixed([L[i], L[j]])
    plus = space(I-a)
    odd = space(I+a, I-b if d == 2 else I+g+act(g, g))
    ss = [pow(z, -1, P) for z in samples]
    xx = [s*s % P for s in ss]
    assert len(set(xx)) == 8

    def stack(values):
        return np.vstack([diff(T[k], m) for k, m in zip(word, values, strict=True)])

    base = stack([np.hstack([h, x*plus, s*odd]) for x, s in zip(xx, ss)])
    kernel = null(base)
    assert kernel.shape[1] == defect
    t, u = h.shape[1], h.shape[1]+plus.shape[1]
    slope = plus @ kernel[t:u] % P
    assert not np.any(kernel[u:])
    if d == 2:
        first = stack([pow(x, -1, P)*diff(b, slope) for x in xx])
    else:
        first = stack([pow(s, -1, P)*diff(a, act(b, slope)) for s in ss])
    assert eliminate(np.hstack([base, first])) == base.shape[1]
    # If the kernel is x times a constant fixed vector, this suffices.
    if not np.any(kernel[:t]):
        assert exact_fixed_bound(word+[L[i]]) == defect
        return "constant", defect

    assert defect == 1 and d == 3
    r, k = sorted([l for l, y in enumerate(word) if diff(T[y], slope).any()],
                  key=lambda l: fixed([L[i]]+word[:l]+word[l+1:]).shape[1])
    exact_plane(word, L[i], L[j], r, k)
    # Obstruction on varying the k-th ordinary node. Subtract the Taylor
    # polynomial at 0, and take the regular part in x at the node itself.
    q = diff(T[word[k]], slope)
    z = ss[k]

    def inv(t):
        return pow(t, -1, P) if t % P else 0

    def pole(s):
        return (q*inv(s-z)-act(a, q)*inv(s+z)) % P

    deriv = (act(a, q)-q)*inv(z*z) % P
    second = stack([(pole(s)-pole(0)-s*deriv+(q*inv(2*z) if s == z else 0)) % P
                    for s in ss])
    assert eliminate(np.hstack([base, first, second])) == base.shape[1]+1
    return "plane", defect


def triangle(proc, i, j, stats, reverse=False):
    a, b, g, d = rotation(i, j)
    h = fixed([L[i], L[j]])
    unit = Z if d == 3 else P-1
    eig = [space(g-pow(unit, l, P)*I) for l in range(1, d)]
    rest = [k for k in LABELS if k not in (i, j)]
    if not reverse:
        # Delete each one of the eight nodes, retaining the other seven.
        blocks = []
        for k, z in zip(rest, SAMPLES, strict=True):
            f = np.hstack([h, (pow(z, d, P)+pow(z, -d, P))*h]+[
                pow(z, l, P)*v+pow(z, -l, P)*act(a, v) for l, v in enumerate(eig, 1)])
            blocks.append(diff(T[L[k]], f))
        for l, k in enumerate(rest):
            reduced = np.vstack(blocks[:l]+blocks[l+1:])
            loss = reduced.shape[1]-eliminate(reduced)
            assert loss == int(k in (3, 9) and 3 in rest and 9 in rest)
            stats["deletion", loss] += 1
        assert eliminate(np.vstack(blocks)) == blocks[0].shape[1]

    # Representatives up to the remaining cyclic monodromy at each end.
    rot = np.array(conj[L[i]])[conj[L[j]]]
    for triple in ([True] if reverse else [False, True]):
        def choices(k):
            l = L[k]
            if triple:
                return sorted({min(y, conj[L[i]][y]) for y in (l, rot[l], rot[rot[l]])})
            return sorted({min(y, rot[y], rot[rot[y]]) for y in (l, conj[L[i]][l])})

        order = sorted(rest, key=lambda k: len(choices(k)))
        lists = [choices(k) for k in order]
        plus = space(I-a)
        odd = space(I+a, I-b if d == 2 else I+g+act(g, g))
        blocks = []
        for labels, z in zip(lists, SAMPLES, strict=True):
            if triple:
                f = np.hstack([h, pow(z, -2, P)*plus, pow(z, -1, P)*odd])
            else:
                f = np.hstack([h, pow(z, d, P)*h]+[
                    pow(z, l, P)*v for l, v in enumerate(eig, 1)])
            blocks.append([diff(T[r], f) for r in labels])
        failures = scan(proc, blocks)
        stats["triple" if triple else "merged"] += prod(map(len, lists))
        assert triple or not failures
        for key, defect in failures.items():
            word = [int(lst[m]) for lst, m in zip(lists, key, strict=True)]
            stats[triple_test(i, j, word, SAMPLES, defect)] += 1


EXCEPTIONS = {(3, 2, 6): ({9}, set()), (4, 6, 9): ({2, 3, 7}, {8}),
              (9, 4, 7): ({3}, {8}), (9, 7, 8): ({3}, {4})}


def crossed(i, j, h):
    a, b, g, d = rotation(i, j)
    s = T[L[h]]
    assert d == 3 and all(np.array_equal(act(s, v), act(v, s)) for v in (a, b))
    invariant = fixed([L[i], L[j], L[h]])
    odd = space(I+s, I-g)
    e1, e2 = (space(I-s, g-z*I) for z in (Z, Z**2 % P))
    rest = [k for k in LABELS if k not in (i, j, h)]
    zz = SAMPLES[:7]
    xx = [pow(z, 3, P) for z in zz]
    assert len(set(xx)) == 7
    blocks, odd_blocks, joint = [], [], []
    for k, z, x in zip(rest, zz, xx, strict=True):
        r = T[L[k]]
        blocks.append(diff(r, np.hstack([invariant, x*invariant, z*e1, z*z*e2])))
        odd_blocks.append(diff(r, odd))
        rot = act(r, s)
        term = act(rot, odd)
        joint.append(odd+term+(0 if np.array_equal(rot, act(s, r)) else act(rot, term)))
    base = np.vstack(blocks)
    assert eliminate(base) == base.shape[1]
    key = h, i, j
    line = null(np.vstack(joint))
    assert line.shape[1] == int(key in EXCEPTIONS)
    if key in EXCEPTIONS:
        flips, free = EXCEPTIONS[key]
        extra = np.vstack([np.pad(m @ line % P, ((0, 0), (l, 6-l)))
                           for l, m in enumerate(odd_blocks)])
        assert eliminate(np.hstack([base, extra])) == base.shape[1]+5-len(free)
        for flags in product((False, True), repeat=len(free)):
            change = flips | {k for k, flag in zip(sorted(free), flags) if flag}
            word = [L[i], L[j]]+[conj[L[h]][L[k]] if k in change else L[k] for k in rest]
            assert exact_fixed_bound(word) >= 1
    for l, x in enumerate(xx):
        test = np.vstack([(y-x)*m for y, m in zip(xx, odd_blocks)])
        if (h, rest[l]) in [(3, 9), (9, 3)]:
            test[:126] *= -1
        assert eliminate(np.hstack([base, test])) == base.shape[1]+odd.shape[1]


def exact_fixed_bound(word):
    # The six units stay distinct. Fixed-symbol dimension is exact by
    # the orbit argument of W32, and normal rank is bounded from below.
    symbols = null(np.vstack([I-T[l] for l in word])).shape[1]
    return symbols - (6-eliminate(E[:, word]))


def coverage(arity, d):
    """Count the union under G, disc permutations and separate outer sheet choices."""
    # bytes.translate acts on the 126 letters, extended by the identity.
    tail = bytes(range(126, 256))
    eye = bytes(range(256))
    generators = [bytes(conj[x])+tail for x in L.values()]
    starts = []
    for seed in permutations(L, arity):
        key = bytes(L[i] for i in seed)
        if arity > 1 and (conj[key[0]][key[1]] == key[1]) != (d == 2):
            continue
        if arity == 3 and any(conj[key[2]][x] != x for x in key[:2]):
            continue
        starts.append((key, bytes(L[i] for i in L if i not in seed)))
    start = starts[0][0]
    back = {start: eye}
    todo = [start]
    for key in todo:
        for t in generators:
            dest = key.translate(t)
            if dest not in back:
                back[dest] = t.translate(back[key])  # t is an involution
                todo.append(dest)
    assert all(key in back for key, _ in starts)

    ops = [bytes(conj[x])+tail for x in start]
    if arity == 3:
        ops = [ops[1].translate(ops[0]), ops[2]]  # g and s, not the two factors
    parts = []
    for x in range(126):
        orbit = [x]
        for v in orbit:
            for t in ops:
                if t[v] not in orbit:
                    orbit.append(t[v])
        parts.append(orbit)
    rep = bytes(min(q) for q in parts)+tail

    # Stabilizer action on outer conjugacy classes, from all tree-return paths.
    loops = set()
    for key in todo:
        forward = bytes(sorted(range(256), key=back[key].__getitem__))
        for t in generators:
            loop = forward.translate(t).translate(back[key.translate(t)])
            loops.add(loop.translate(rep))
    group, gens = {rep}, []
    for g in sorted(loops):
        if g in group:
            continue
        gens.append(g)
        layer = list(group)
        for u in layer:
            for v in gens:
                w = u.translate(v)
                if w not in group:
                    group.add(w)
                    layer.append(w)

    seen, lists = set(), 0
    for key, ordinary in starts:
        seq = bytes(sorted(ordinary.translate(back[key]).translate(rep)))
        if seq in seen:
            continue
        orbit = [seq]
        seen.add(seq)
        for v in orbit:
            for gen in gens:
                dest = bytes(sorted(v.translate(gen)))
                if dest not in seen:
                    seen.add(dest)
                    orbit.append(dest)
        ways = factorial(len(seq))
        for x, count in Counter(seq).items():
            ways = ways*len(parts[x])**count // factorial(count)
        lists += ways*len(orbit)
    mult = {1: 1, 2: 9*(2 if d == 2 else 1), 3: 36}[arity]
    assert arity != 3 or len(todo) % 3 == 0
    return len(todo), len(seen), lists*len(todo)*mult // (3 if arity == 3 else 1)


def tests(binary):
    stats = Counter()
    assert exact_fixed_bound([L[k] for k in LABELS if k not in (3, 9)]) == 1
    for j in (3, 9):
        assert fixed([L[k] for k in LABELS if k != j]).shape[1] == 0
    with Popen([binary, "ranks"], stdin=PIPE, stdout=PIPE, text=True) as proc:
        # One singular and three nonsingular choices.
        assert scan(proc, [[I[:1, :2], I[1:2, :2]], [I[:1, :2], np.array([[1, 1]])]]) == {(0, 0): 1}
        for i, j in combinations(LABELS, 2):
            triangle(proc, i, j, stats)
            if conj[L[i]][L[j]] == L[j]:
                triangle(proc, j, i, stats, True)
                continue
            for h in LABELS:
                if h not in (i, j) and all(conj[L[h]][L[k]] == L[k] for k in (i, j)):
                    crossed(i, j, h)
                    stats["crossed"] += 1
        proc.stdin.close()
        assert proc.wait() == 0
    assert stats == {"triple": 14200, "merged": 325, ("deletion", 0): 304,
                     ("deletion", 1): 56, ("constant", 1): 75, ("constant", 2): 1,
                     ("plane", 1): 3, "crossed": 28}
    print(stats)
    counts = [coverage(*case) for case in [(1, 1), (2, 2), (2, 3), (3, 3)]]
    assert counts == [(126, 259200, 1516975423488000),
                      (5670, 8064, 67353708802867200),
                      (10080, 19764, 1039061797414502400),
                      (181440, 954, 197367983692185600)]
    print("Based orbits excluded by W32–W35", sum(x[-1] for x in counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    lines, table = reflection_table(root_orbit())
    setup(lines, table)
    local_orbits()
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"lifts"
        run(["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic",
             str(Path(__file__).with_suffix(".cpp")), "-o", str(binary)], check=True)
        profiles(run([binary, "census"], input=''.join(' '.join(map(str, row))+'\n'
                     for row in table), text=True, capture_output=True, check=True).stdout, lines)
        tests(binary)
