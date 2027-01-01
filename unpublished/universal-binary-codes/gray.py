"""Sections 7.6 and 7.7. Run with sage -python or use python3 with --binary."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path
import subprocess
import tempfile

A = [(3,1,2,1), (1,2,3,1), (3,3,3,2), (2,3,1,1)]
PIVOTS = ((1,1), (2,1), (1,2), (2,2), (3,2), (4,2), (3,1), (4,1))


def in_class(p, cl):
    return (p >= 5 and p % 4 == cl and pow(p,215,431) == 430 and
            all(p%d != 0 for d in range(2,isqrt(p)+1)))


def encode(z, height):
    x = [a%2 for a in z]
    y = [a//2 for a in z]
    U = [sum(a*b for a,b in zip(g,x))%2 for g in zip(*A)]
    L = [sum(a*c + (a//2)*b for a,b,c in zip(g,x,y))%2 for g in zip(*A)]
    a,b,u,v = x[0]^x[2], x[1]^x[3], x[0]^x[1], x[2]^x[3]
    H = [[1,u,v],
         [a,L[0]^x[0],L[1]^x[2]],
         [a,L[0]^x[0]^U[0],L[1]^x[2]^U[1]],
         [b,L[3]^x[1],L[2]^x[3]],
         [b,L[3]^x[1]^U[3],L[2]^x[3]^U[2]]]
    bits = [w for xi,yi in zip(x,y) for w in [yi,yi^xi]] + [0]
    if height == 8:
        H.extend(bits[i:i+3] for i in range(0,9,3))
        entries = [(i,j) for i in range(5,8) for j in range(3)][:8]
    else:
        assert height == 6
        for i in range(5):
            H[i].append(bits[i])
        H.append(bits[5:])
        entries = [(i,3) for i in range(5)] + [(5,j) for j in range(3)]
    return H, entries


def gray(z):
    word = list(z) + [sum(a*b for a,b in zip(z,g))%4 for g in zip(*A)]
    return tuple(b for a in word for b in (a//2, (a//2)^(a%2)))


def rank(rows):
    pivots = {}
    for value in rows:
        while value:
            i = value.bit_length()
            if i not in pivots:
                pivots[i] = value
                break
            value ^= pivots[i]
    return len(pivots)


def pack(bits):
    return sum(b << i for i, b in enumerate(bits))


def det(rows):
    assert all(len(r) == len(rows) for r in rows)
    return int(rank(map(pack, rows)) == len(rows))


def read(H, entries):
    bits = [H[i][j] for i, j in entries]
    bits.extend(det([[H[0][0], H[0][j]], [H[i][0], H[i][j]]]) for i, j in PIVOTS)
    return tuple(bits)


def profiles(H, entries):
    """Test both choices of an alternating edge on every two by two reading."""
    cells = [({(i, j)}, (i, j)) for i, j in entries]
    for i, j in PIVOTS:
        cells.append(({(0, 0), (0, j), (i, 0), (i, j)}, (i, j)))
    for (positions, cell), b in zip(cells, read(H, entries)):
        assert sum(cell in other for other, _ in cells) == 1
        i, j = cell
        N = [[H[i][j]]] if len(positions) == 1 else [[H[0][0], H[0][j]], [H[i][0], H[i][j]]]
        s = len(N)
        assert det([r[:-1] for r in N[:-1]]) == 1
        assert det(N) == b
        N[-1][-1] ^= 1
        assert det(N) == 1-b
        N[-1][-1] ^= 1
        for edge in range(s):
            graph = [[0]*s + r for r in N]
            graph += [list(c) + [edge*int(u != v) for v in range(s)]
                      for u, c in enumerate(zip(*N))]
            assert 2*s-rank(map(pack, graph)) == 2*(1-b)


def octacode():
    # The cyclic generator in (51), including the check column.
    cyclic = [[1] + [0]*i + [3, 1, 2, 1] + [0]*(3-i) for i in range(4)]
    for i, row in enumerate(cyclic):
        assert row[i] % 2 == 1
        row[:] = [row[i]*a % 4 for a in row]
        for j, other in enumerate(cyclic):
            if i != j:
                other[:] = [(a - other[i]*b) % 4 for a, b in zip(other, row)]
    assert [tuple(r[4:]) for r in cyclic] == A
    words = []
    arrays = {6: [], 8: []}
    for z in product(range(4), repeat=4):
        word = gray(z)
        words.append(pack(word))
        for height in arrays:
            H, entries = encode(z, height)
            for spare in (0, 1):
                H[-1][-1] = spare
                assert read(H, entries) == word
                profiles(H, entries)
                arrays[height].append(pack(b for r in H for b in r))
    for values in arrays.values():
        assert len(set(values)) == 512
        assert rank(v ^ values[0] for v in values) == 9
    assert len(set(words)) == 256 and rank(words) > 8
    assert Counter(w.bit_count() for w in words) == {0:1, 6:112, 8:30, 10:112, 16:1}
    assert min((u ^ v).bit_count() for u, v in combinations(words, 2)) == 6
    for d in range(17):
        X = 16 - 2*d
        K = [sum((-1)**i * comb(d, i) * comb(16-d, j-i) for i in range(j+1))
             for j in range(5)]
        f = (X+16)*X*(X*X-16)
        assert f == sum(a*b for a, b in zip(K, [480, 480, 144, 96, 24]))
        if d >= 6 and d % 2 == 0:
            assert f <= 0
    print("Both arrays, both spare bits, 256 words, minimum distance 6, binary rank", rank(words))


def bordered(z, g):
    """The two determinants from the paired carry calculation."""
    active = [a % 2 for a, b in zip(z, g) if b % 2]
    L = sum((a//2)*b + a*(b//2) for a, b in zip(z, g)) % 2
    h, skip = divmod(len(active), 2)
    P = sum(active[:skip])
    block, last = [], []
    for i in range(h):
        p, q = active[skip + 2*i:skip + 2*i + 2]
        block.append([int(i == j) for j in range(h)] + [p ^ q])
        last.append(P ^ p)
        P ^= p ^ q
        L ^= p
    return tuple(det(block + [last + [v]]) for v in (L, L ^ P))


def paths(z):
    """Build identity plus adjacency before choosing a column or output bit."""
    k = len(z)
    n = 3*k+2
    M = [[int(i == j) for j in range(n)] for i in range(n)]
    for i, a in enumerate(z, 1):
        M[0][i] = M[0][2*k+i] = a % 2
        M[0][k+i] = a//2
        M[k+i][-1] = M[2*k+i][-1] = 1
        for j in range(1, i):
            M[j][k+i] = a % 2

    def column(g, epsilon):
        take = []
        for i, a in enumerate(g, 1):
            if a % 2:
                take.extend([i, k+i])
            if (a//2) ^ (epsilon & a):
                take.append(2*k+i)
        return det([[M[i][j] for j in take + [n-1]] for i in [0] + take])
    return column


def check_columns():
    count = 0
    for k in range(5):
        for z in product(range(4), repeat=k):
            column = paths(z)
            for g in product(range(4), repeat=k):
                t = sum(a*b for a, b in zip(z, g)) % 4
                expected = (t//2, (t//2) ^ (t % 2))
                assert bordered(z, g) == expected
                assert tuple(column(g, e) for e in (0, 1)) == expected
                count += 1
    print(count, "message and column pairs, both determinants")


def bases(limit):
    """Plane bases of the extended Hamming residue code with two spare lists."""
    rows = []
    first = second = [(0, 1), (0, 1)]
    for d in range(1, limit+1):
        n = 1 << d
        assert all(len(set(r)) == 4 and r[0] ^ r[1] ^ r[2] ^ r[3] == 0 for r in rows)
        assert rank(sum(1 << a for a in r) for r in rows) == len(rows) == n-d-1
        load = Counter(a for r in rows for a in r)
        for group in (first, second):
            assert len(group) == d+1 and rank(a ^ b for a, b in group) == d
        load.update(a for pair in first + second for a in pair)
        assert load == Counter({a:4 for a in range(n)})
        yield rows
        diffs, extra = [], []
        new = rows + [tuple(x+n for x in r) for r in rows]
        for a, b in first:
            if rank(diffs + [a ^ b]) > len(diffs):
                new.append((a, b, a+n, b+n))
                diffs.append(a ^ b)
            else:
                extra.append((a, b))
        [(u, v)] = extra
        first = second + [(u, u+n)]
        second = [(a+n, b+n) for a, b in second] + [(v, v+n)]
        rows = new


def check_bases():
    for d, basis in enumerate(bases(10), 1):
        if d < 3 or d % 2 == 0:
            continue
        # A lift of the check matrix with entries 0,1. Correct each row
        # by twice a vector on the unit pivot points and the origin.
        n = 1 << d
        H = [[1]*n] + [[(t >> i) & 1 for t in range(n)] for i in range(d)]
        lifted = []
        for r in basis:
            row = [int(i in r) for i in range(n)]
            for i, h in enumerate(H[1:]):
                row[1 << i] ^= sum(h[t] for t in r) % 4
            row[0] = (row[0] - sum(row)) % 4
            assert all(sum(a*b for a, b in zip(row, h)) % 4 == 0 for h in H)
            assert [i for i, a in enumerate(row) if a % 2] == sorted(r)
            lifted.append(row)
        z = [(i*i+i//7) % 4 for i in range(len(basis))]
        for g in zip(*lifted):
            t = sum(a*b for a, b in zip(z, g)) % 4
            assert bordered(z, g) == (t//2, (t//2) ^ (t % 2))
    print("Plane bases through dimension 10, sample lifts in dimensions 3, 5, 7 and 9")


def length64():
    """The length-32 quaternary example following (51) of Hammons et al."""
    g = list(map(int, "11120122010303133013212213"))
    H = [[-sum(g) % 4] + [0]*i + g + [0]*(5-i) for i in range(6)]
    for i in range(6):
        j = next(j for j in range(i, 6) if H[j][i] % 2)
        H[i], H[j] = H[j], H[i]
        H[i] = [H[i][i]*a % 4 for a in H[i]]
        for j in range(6):
            if i != j:
                H[j] = [(a - H[j][i]*b) % 4 for a, b in zip(H[j], H[i])]
    columns = list(zip(*H))
    assert all(sum(c) % 2 for c in columns)
    assert max(sum(a % 2 for a in c) for c in columns) == 5
    position = {pack(a % 2 for a in c[1:]): j for j, c in enumerate(columns)}
    assert set(position) == set(range(32))
    weights = Counter()
    for z in product(range(4), repeat=6):
        w = 0
        for c in columns:
            t = sum(a*b for a, b in zip(z, c)) % 4
            bits = bordered(z, c)
            assert bits == (t//2, (t//2) ^ (t % 2))
            w += sum(bits)
        weights[w] += 1
    assert weights[0] == 1 and min(w for w in weights if w) == 28

    # Lift each binary plane by adjusting only even parts at pivot columns.
    dual = []
    for plane in list(bases(5))[-1]:
        r = [0]*32
        for a in plane:
            r[position[a]] = 1
        check = [sum(a*b for a, b in zip(h, r)) % 4 for h in H]
        assert all(t % 2 == 0 for t in check)
        for i, t in enumerate(check):
            r[i] = (r[i]-t) % 4
        assert all(sum(a*b for a, b in zip(h, r)) % 4 == 0 for h in H)
        dual.append(r)
    assert max(sum(a % 2 for a in c) for c in zip(*dual)) == 4
    # Every Lee error of weight at most two has a different syndrome.
    units = [tuple(s*a % 4 for a in c) for c in columns for s in (1, -1)]
    syndromes = {(0,)*6, *units}
    syndromes.update(tuple((a+b) % 4 for a, b in zip(u, v)) for u in units for v in units)
    assert len(syndromes) == 1 + 64 + comb(64, 2)
    # All dual weights are even. Radius three exceeds the syndrome space.
    assert len(syndromes) + comb(64, 3) > 4**6
    print("Length 64, Kerdock distance 28, dual distance 6, both orders 3")


def columns(fixed, bound, counts):
    assert len(set(fixed)) == len(fixed) and all(in_class(p,1) for p in fixed)
    Q = [q for q in range(7,bound+1,4) if in_class(q,3)]
    ns = [3*p*h for p,h in combinations(fixed,2)] + [p*q for p in fixed for q in Q]
    coeff = counts(sorted(ns))
    assert all(coeff[3*p*h] % 4 == 0 for p,h in combinations(fixed,2))
    table = defaultdict(list)
    for q in Q:
        assert all(coeff[p*q]%2 == 0 for p in fixed)
        table[tuple(coeff[p*q]//2%2 for p in fixed)].append(q)
    print(len(coeff),'small counts, max index',max(ns))
    return coeff, table


def realize(H, transpose, table):
    pending = {key:iter(row) for key,row in table.items()}
    moving = tuple(next(pending[tuple(c)]) for c in (H if transpose else zip(*H)))
    assert len(set(moving)) == len(moving)
    return moving


def verify(height, transpose, fixed, bound, counts, sample=None):
    """Check all small pairs. Directly count the five-factor terms on sample
    only, or all messages if sample=None. Return the 256 tuples, their indices and the computed coefficients.
    """
    coeff, table = columns(fixed, bound, counts)
    tuples, indices, five = {}, {}, set()
    for z in product(range(4),repeat=4):
        H, entries = encode(z,height)
        tuples[z] = realize(H,transpose,table)
        R,C = (tuples[z],fixed) if transpose else (fixed,tuples[z])
        T = [[coeff[r*c]//2%2 for c in C] for r in R]
        assert T == H
        assert read(T, entries) == gray(z)
        indices[z] = ([R[i]*C[j] for i,j in entries] +
                      [3*R[0]*R[i]*C[0]*C[j] for i,j in PIVOTS])
        if sample is None or sample == z:
            five.update(indices[z][8:])
    assert len(set(tuples.values())) == 256
    assert five and max(five) <= 10**12
    coeff.update(counts(sorted(five)))
    print(len(five),'direct five-factor counts, max index',max(five))
    print(len({q for t in tuples.values() for q in t}),'different moving primes')
    for z,ns in indices.items():
        if sample is None or sample == z:
            for n,bit,d in zip(ns,gray(z),[2]*8+[4]*8):
                assert coeff[n] % (2*d) == d*bit
    return tuples, indices, coeff


def complete_groups(counts):
    """Finite witnesses only. Extra valuation tests are part of this selection."""
    fixed = (13, 73, 137)
    coeff, table = columns(fixed, 4999, counts)
    words = {}
    tested = {}
    for z in product(range(4), repeat=4):
        H, entries = encode(z, 8)
        chosen = []
        for i, row in enumerate(H):
            for q in table[tuple(row)]:
                if q in chosen:
                    continue
                if 1 <= i <= 4:
                    terms = [3*fixed[0]*p*chosen[0]*q for p in fixed[1:]]
                    if terms[0] not in coeff:
                        coeff.update(counts(sorted(terms)))
                    if any(coeff[n] % 16 == 0 for n in terms):
                        continue
                if i >= 5 and any(coeff[p*q] % 8 == 0 for p in fixed):
                    continue
                chosen.append(q)
                break
            else:
                raise AssertionError((z, i))
        assert H == [[coeff[q*p]//2 % 2 for p in fixed] for q in chosen]
        assert read(H, entries) == gray(z)
        indices = ([chosen[i]*fixed[j] for i, j in entries] +
                   [3*chosen[0]*chosen[i]*fixed[0]*fixed[j] for i, j in PIVOTS])
        for n, bit, d in zip(indices, gray(z), [2]*8 + [4]*8):
            assert coeff[n] % (2*d) == d*bit and coeff[n] % (4*d) != 0
            tested[n] = coeff[n]
        words[z] = (tuple(chosen), tuple(indices), tuple(coeff[n] for n in indices))
    assert len(set(m for m, _, _ in words.values())) == 256
    assert len(tested) == 190 and max(tested) == 5315221743
    assert max(max(m) for m, _, _ in words.values()) == 4999
    print(len(coeff), "counts including rejected candidates, largest index", max(coeff))
    print("All 4096 readings have valuation s or s+1 at", len(tested), "indices")
    return words


def pure_grid(counts):
    """Eight order-two readings and two order-one readings with pure dyadic coefficients."""
    fixed = (89, 13)
    pivot, data, single = (7, 67), (271, 311, 47, 31), (211, 43)
    moving = pivot + data + single
    assert len(set(moving)) == 8
    assert all(in_class(p, 1) for p in fixed) and all(in_class(q, 3) for q in moving)
    base = 3*89*13
    ns = [base] + [p*q for p in fixed for q in moving]
    ns += [base*r*t for r in pivot for t in data]
    c = counts(sorted(ns))
    assert c[base] == 0
    assert [[c[p*q] for q in moving] for p in fixed] == [
        [-6, 14, 4, 0, 2, -2, 4, 2], [0, 2, 0, -6, 4, 2, 2, 2]]
    assert [[c[base*r*t] for t in data] for r in pivot] == [
        [8, -4, 8, -4], [-8, 4, 4, -8]]
    for x, y, z in product(range(2), repeat=3):
        q, r = pivot[y], data[2*x+z]
        M = [[c[p*t]//2 % 2 for t in (q, r)] for p in fixed]
        assert M == [[1, x], [y, z]]
        assert abs(c[base*q*r]) == 8 >> ((x & y) ^ z)
    assert [c[89*q] for q in single] == [4, 2]
    print("Pure dyadic grid", len(c), "direct counts through", max(c))


def descent(groups):
    """Numerical cross-check of the Selmer dimensions and first alternating forms."""
    expected = {}
    for z, (_, indices, _) in groups.items():
        for n, b in zip(indices, gray(z)):
            assert expected.setdefault(n, (0, 0, 2*(1-b))) == (0, 0, 2*(1-b))
    assert Counter(expected.values()) == {(0, 0, 2):95, (0, 0, 0):95}
    expected[77797239] = (0, 2, 0)
    source = ['E=ellinit([1,-1,1,-9,-8]);']
    for n in sorted(expected):
        source.append(f'r=ellrank(elltwist(E,-{n}),0);print({n}," ",r[1]," ",r[2]," ",r[3]);')
    run = subprocess.run(['gp', '-q', '-f', '-s', '256M'], text=True, capture_output=True,
                         input='\n'.join(source)+'\n', check=True)
    assert not run.stderr, run.stderr
    result = {}
    for row in run.stdout.splitlines():
        n, low, high, pairing = map(int, row.split())
        result[n] = (low, high, pairing)
    assert result == expected
    print("GP descent and first pairings on 190 indices and the twist by -77797239")


def group_table(output, groups):
    with output.open('x', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(['message', 'coordinate', 'bit', 'fixed_tuple', 'moving_tuple',
                         'twist_D', 'coefficient', 'minor_order', 'selmer_dimension',
                         'rank', 'two_primary_Sha_cyclic_orders'])
        for z, (moving, indices, values) in groups.items():
            for i, (n, c, bit) in enumerate(zip(indices, values, gray(z)), 1):
                writer.writerow([' '.join(map(str, z)), i, bit, '13 73 137',
                                 ' '.join(map(str, moving)), -n, c, 1 + (i > 8),
                                 2*(1-bit), 0, 'trivial' if bit else '2 2'])


def arithmetic(output, group_output):
    from verify import forms
    here = Path(__file__).resolve().parent
    src = here / 'counts.cpp'
    if not src.exists():
        src = here.parents[1] / 'research/arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp'
    ternary = forms()
    header = [str(len(ternary))] + [' '.join(map(str, f)) for f in ternary]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'counts'
        subprocess.run(['g++', '-O3', '-std=c++17', str(src), '-o', str(exe)], check=True)

        def counts(ns):
            run = subprocess.run([str(exe)], input='\n'.join(header+list(map(str, ns)))+'\n',
                                 text=True, capture_output=True, check=True)
            data = dict(tuple(map(int, row.split())) for row in run.stdout.splitlines())
            assert sorted(data) == ns
            return data

        fixed = (17, 313, 233)
        small, indices, coeff = verify(8, True, fixed, 947, counts)
        assert len(coeff) == 250 and max(coeff) == 842096139
        assert max(map(max, small.values())) == 947
        six, ix, c = verify(6, False, (13, 181, 241, 401, 557, 577), 9187, counts, (1, 0, 1, 0))
        z = (1, 0, 1, 0)
        assert six[z] == (103, 83, 107, 599)
        assert ix[z][10] == 77797239 and c[77797239] == -32
        assert [[c[p*q]//2 % 2 for q in (103, 107)] for p in (13, 181)] == [[1, 1], [0, 0]]
        assert [c[n] for n in ix[z]] == [-12, 2, 0, 0, -24, 2, 4, 20, 44, 20, -32, 40, -48, -212, 44, 0]
        eight, _, _ = verify(8, False, (13, 241, 401, 557, 577, 853, 1249, 1553),
                             47287, counts, (2, 2, 1, 2))
        assert max(map(max, eight.values())) == 47287
        pure_grid(counts)
        groups = complete_groups(counts)
    descent(groups)
    if group_output:
        group_table(group_output, groups)
    if output:
        with output.open('x', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream)
            writer.writerow(['message', 'word', 'moving_8x3', 'moving_6x4',
                             'fixed_3x8', 'moving_3x8', 'indices_3x8', 'coefficients_3x8'])
            for z, ns in indices.items():
                fields = [z, gray(z), eight[z], six[z], fixed, small[z], ns, [coeff[n] for n in ns]]
                writer.writerow(' '.join(map(str, field)) for field in fields)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--binary', action='store_true', help='omit prime and lattice checks')
    mode.add_argument('--csv', type=Path, help='write the checked witnesses to a new file')
    parser.add_argument('--groups-csv', type=Path, help='export all 4096 two-primary group readings')
    args = parser.parse_args()
    if args.binary and args.groups_csv:
        parser.error('--groups-csv needs the lattice checks')
    octacode()
    check_columns()
    check_bases()
    length64()
    if not args.binary:
        arithmetic(args.csv, args.groups_csv)
