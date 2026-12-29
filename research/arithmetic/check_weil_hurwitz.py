"""Exact checks for W23–W25. Run from the repository root with assertions on."""
from collections import Counter
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_weil_root_images import root_orbit
from check_weil_sylow import act, sub
from check_weil_transfer import (
    direct_twist, dot, intervals, kernel, minus, mul, mw, mww, normalized_gram,
    one, p, reduce_rows, root, w, ww, zero,
)

# Entries are reflection numbers in W9. Merge slots 10,11 after doubling.
orders = [(8, 3, 7, 10, 2, 5, 6, 9, 1, 4), (7, 5, 10, 6, 2, 4, 1, 9, 3, 8)]


def canonical(v):
    return min(tuple(mul(c, x) for x in v) for c in (one, w, ww, minus, mw, mww))


def reflect(t, u):
    """The normal t is three times a root of squared length two."""
    a, b = dot(t, u)
    assert a % 9 == b % 9 == 0
    return tuple(sub(y, mul((a//9, b//9), x)) for x, y in zip(t, u, strict=True))


def reflection_table(orbit):
    lines = sorted({canonical(v) for v in orbit})
    assert len(lines) == 126 and set(lines) <= set(orbit)
    index = {v: i for i, v in enumerate(lines)}
    table = []
    for i, v in enumerate(lines):
        for j, u in enumerate(lines):
            if i != j:
                assert mul(dot(v, u), dot(u, v)) in (zero, (81, 0))
        row = [index[canonical(reflect(v, u))] for u in lines]
        assert row[i] == i and sorted(row) == list(range(126))
        table.append(row)

    # Every rank-one element is an involution. Conjugate so it moves first.
    first = orbit[0]
    normals = set()
    for u in orbit[1:]:
        v = tuple(sub(x, y) for x, y in zip(first, u, strict=True))
        n, im = dot(v, v)
        assert not im and n > 0
        if mul((2, 0), dot(v, first)) != (n, 0):
            continue
        for t in lines:
            factor = mul((2, 0), dot(v, t))
            diff = [mul(factor, x) for x in v]
            if any(e % n for pair in diff for e in pair):
                break
            image = tuple(sub(y, (a//n, b//n)) for y, (a, b) in zip(t, diff, strict=True))
            if canonical(image) not in index:
                break
        else:
            parallel = [i for i, t in enumerate(lines)
                        if mul(dot(t, v), dot(v, t)) == (18*n, 0)]
            assert len(parallel) == 1
            normals.add(parallel[0])
    assert len(normals) == 81
    print("126 lines, 81 possible normals moving the first vector")
    return lines, table


def product_columns(lines, word):
    columns = []
    for j in range(6):
        base = tuple((9, 0) if i == j else zero for i in range(6))
        v = base
        for i in reversed(word):
            v = reflect(lines[i], v)
        columns.append([sub(x, y) for x, y in zip(v, base, strict=True)])
    return columns


def rank_mod_13(matrix):
    return len(reduce_rows([[(a + b*root) % p for a, b in row] for row in matrix])[1])


def braid_check(lines, table):
    data = ''.join(' '.join(map(str, row)) + '\n' for row in table)
    source = Path(__file__).with_name('check_weil_braids.cpp')
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'braids'
        run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra', '-pedantic',
             str(source), '-o', str(binary)], check=True)
        result = run([binary], input=data, text=True, capture_output=True, check=True)
    counts = list(map(int, result.stderr.split()))
    assert counts == [1, 3, 9, 32, 90, 227, 400, 70, 75, 86] + [79, 90]*5
    print('Covering list sizes:', *counts)
    ranks = Counter()
    for row in result.stdout.splitlines():
        word = [int(x) for x in row.split()]
        assert len(word) in (18, 20) and all(0 <= i < len(lines) for i in word)
        matrix = product_columns(lines, word)
        rank = rank_mod_13(matrix)
        ranks[len(word), rank] += 1
        if rank == 0:
            assert all(x == zero for col in matrix for x in col)
        if rank == 2:
            # Verify rank also from above, and the order, in exact coordinates.
            trace = tuple(map(sum, zip(*(matrix[i][i] for i in range(6)))))
            assert trace in ((-36, 0), (-27, 0))
            order = 2 if trace == (-36, 0) else 3
            assert all(x == zero for col in product_columns(lines, word*order) for x in col)
            ranks[len(word), -order] += 1
    for length in (18, 20):
        histogram = [ranks[length, i] for i in range(7)]
        assert histogram == [1, 0, 2, 2, 13, 14, 58]
        assert ranks[length, -2] == ranks[length, -3] == 1
        print(f'{length} letters, ranks 0 through 6 mod 13:', *histogram)


def det_mod_13(rows):
    a = [row[:] for row in rows]
    det = 1
    for j in range(len(a)):
        k = next((i for i in range(j, len(a)) if a[i][j] % p), None)
        if k is None:
            return 0
        if k != j:
            a[j], a[k] = a[k], a[j]
            det = -det
        det = det * a[j][j] % p
        for i in range(j+1, len(a)):
            t = a[i][j] * pow(a[j][j], -1, p) % p
            a[i] = [(x-t*y) % p for x, y in zip(a[i], a[j], strict=True)]
    return det


def period_check(order):
    assert sorted(order) == list(range(1, 11))
    gram = normalized_gram()
    gram = [[(a+b*root) % p for j in order for a, b in [gram[i-1][j-1]]] for i in order]
    right, left = kernel(gram), kernel(list(zip(*gram)))
    assert len(right) == len(left) == 4
    pair = order[4:6]
    assert gram[4][5]*gram[5][4] % p == int(pair == (2, 4))
    # In the expanded word the old (9,10) becomes (9,11), (11,12) disappears.
    expanded = [(a, 11 if (a, b) == (9, 10) else b)
                for a, b in intervals if (a, b) != (11, 12)]
    assert all((a <= 10 <= b) == (a <= 11 <= b) for a, b in expanded)
    merged = [(a-int(a > 10), b-int(b > 10)) for a, b in expanded]
    assert len(set(merged)) == 16
    for a, b in merged:
        assert 1 <= a < b <= 19 and b-a+1 <= 17
        assert all(d < a or b < c or a <= c <= d <= b or c <= a <= b <= d
                   for c, d in merged)
    rows = []
    for a, b in expanded:
        full = [i for i in range(10) if a <= 2*i+1 and 2*i+2 <= b]
        cut = [i for i in range(10) if (a <= 2*i+1 <= b) != (a <= 2*i+2 <= b)]
        assert len(cut) <= 1

        def entry(i, j):
            return 2*gram[i][j] - sum(gram[i][t]*gram[t][j] for t in cut)

        for j in range(10):
            values = [int(i//2 == j) for i in range(20)]
            assert direct_twist(gram, a, b, values) == [0]*10
        columns = []
        for y in right:
            values = [v for u in y for v in (u, 0)]
            z = direct_twist(gram, a, b, values)
            assert z == [sum(entry(i, j)*y[j] for j in full) % p
                         if i in full else 0 for i in range(10)]
            columns.append(z)
        rows.append([sum(xi*zi for xi, zi in zip(x, z, strict=True)) % p
                     for x in left for z in columns])
    det = det_mod_13(rows)
    assert det and len(reduce_rows(rows)[1]) == 16
    assert det_mod_13(rows[:-1]+[rows[0]]) == 0
    print(f'Merge {pair}: rank 16, determinant {det} mod 13')


def root_genus(order, orbit):
    a, b = order[4:6]
    fixed = sum(tuple(act([a, b], v)) == v for v in orbit)
    inertia = 2 if b == 5 else 3
    assert (756-fixed) % inertia == 0
    defect = 18*243 + (756-fixed)//inertia*(inertia-1)
    assert defect % 2 == 0
    genus = 1-756+defect//2
    assert (fixed, genus) == ((72, 1603) if inertia == 2 else (108, 1648))
    print(f'Order {inertia}: {fixed} fixed vectors, genus {genus}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so all assertions are checked.')
    assert (p, root) == (13, 3) and (root*root+root+1) % p == 0
    orbit = root_orbit()  # W18 control
    braid_check(*reflection_table(orbit))
    for example in orders:
        period_check(example)
        root_genus(example, orbit)
