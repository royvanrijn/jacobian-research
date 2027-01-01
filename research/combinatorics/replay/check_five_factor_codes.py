"""Reproduce the length-22 search, optimize readings and check length-23 bounds.

Run with ordinary Python 3.10+ for the binary proofs. Add --primes with
sage -python to generate witnesses by direct counts of the pair coefficients.
"""
import argparse
from collections import Counter
import csv
from itertools import combinations
from math import comb
from pathlib import Path
import subprocess
import sys
import tempfile


A, B, C = 3982095, 4129776, 4193280
X, Y, Z = 265198, 620646, 1174154
P, Q, R = 41504, 163880, 133582
S, T = 2098193, 81937
J0, J1 = (0, 1, 2, 4, 7, 10), (1, 2, 6, 7, 8, 11)
DISTANCES = {10: 1376, 12: 192, 14: 384, 16: 32, 18: 32}
ALL = (1 << 64)-1


def span(rows):
    F = {0}
    for v in rows:
        F |= {v ^ w for w in F}
    return F


def word(i, mode):
    a, b, c, x, y, z = (i >> j & 1 for j in range(6))
    w = A*a ^ B*b ^ C*c ^ X*x ^ Y*y ^ Z*z ^ P*(x*y) ^ Q*(x*z) ^ R*(y*z)
    if mode >= 1:
        w ^= S*((a ^ b)*(a ^ c))
    if mode >= 2:
        w ^= T*((c ^ y ^ z)*(1 ^ a ^ b))
    return w


def seed():
    """Find the lexicographically first clique with vanishing sum."""
    kernel = span([A, B, C])
    assert len(kernel) == 8 and min(k.bit_count() for k in kernel if k) >= 10
    # Positions 0,4,10 are an identity submatrix. Fix these bits to zero.
    candidates = [x for x in range(1 << 22) if x & 1041 == 0 and x.bit_count() % 2 == 0
                  and all((x ^ k).bit_count() >= 10 for k in kernel)]
    assert len(candidates) == 18616
    good = set(candidates)

    def visit(prefix, choices, subtotal):
        if len(prefix) == 7:
            return prefix+[subtotal] if subtotal in choices else None
        for i, a in enumerate(choices):
            if len(prefix) == 6 and a ^ subtotal not in good:
                continue
            tail = [b for b in choices[i+1:] if a ^ b in good]
            if len(prefix)+1+len(tail) < 8:
                continue
            result = visit(prefix+[a], tail, subtotal ^ a)
            if result:
                return result
        return None

    reps = visit([0], candidates, 0)
    assert reps == [word(i << 3, 0) for i in range(8)]
    print("Coset representatives", reps)


def coefficients(values):
    """Vector-valued algebraic normal form in six variables."""
    q = list(values)
    for i in range(6):
        bit = 1 << i
        for j in range(64):
            if j & bit:
                q[j] ^= q[j ^ bit]
    return q


def planes(q):
    """Return all polar row spaces. Their sizes must be 1 or 4."""
    result = []
    for h in range(22):
        rows = [sum(((q[1 << a | 1 << b] >> h) & int(a != b)) << b
                    for b in range(6)) for a in range(6)]
        result.append(tuple(sorted(span(rows) - {0})))
    return result


def kernel_size(words):
    U = set(words)
    assert 0 in U
    return sum(all(x ^ y in U for y in U) for x in U)


def switches(mode):
    """All four-coordinate toggles on affine codimension-two flats avoiding 0."""
    W = [word(i, mode) for i in range(64)]
    forms = {sum(((i & m).bit_count() % 2) << i for i in range(64)) for m in range(1, 64)}
    cuts = sorted({x & y for x in forms for y in forms | {z ^ ALL for z in forms}
                   if (x & y).bit_count() == 16})
    assert len(cuts) == 1953
    # Encode sets of candidate cuts as bit sets. Pairs too close after
    # toggling one endpoint prohibit cuts separating that pair.
    at = [sum(((a >> i) & 1) << j for j, a in enumerate(cuts)) for i in range(64)]
    forbidden = [(x ^ y, at[i] ^ at[j])
                 for i, x in enumerate(W) for j, y in enumerate(W[:i])]
    options = Counter()
    found = False
    for J in combinations(range(22), 4):
        mask = sum(1 << j for j in J)
        left = (1 << len(cuts))-1
        for difference, separated in forbidden:
            if (difference ^ mask).bit_count() < 10:
                left &= ~separated
                if not left:
                    break
        while left:
            cut = cuts[(left & -left).bit_length()-1]
            left &= left-1
            V = [w ^ (mask if cut >> i & 1 else 0) for i, w in enumerate(W)]
            if any(len(g) > 3 for g in planes(coefficients(V))):
                continue
            options[kernel_size(V)] += 1
            found |= V == [word(i, mode+1) for i in range(64)]
    assert found and options == ({2: 15, 4: 9}, {1: 9, 2: 9, 8: 3})[mode]
    print("Switch counts by kernel size", mode, dict(options))


def systematic(W, J):
    events = [sum(((i >> h) & 1) << pos for pos, h in enumerate(J)) for i in W]
    assert len(set(events)) == 64
    Y = [0]*64
    for j, v in zip(events, W):
        Y[j] = v
    return Y


def optimize(W, target):
    """Allow any affine input space with uniform outputs, including extra bits."""
    columns = [sum(((w >> j) & 1) << i for i, w in enumerate(W)) for j in range(22)]
    assert len(set(columns)) == 22 and 0 not in columns
    assert all(v.bit_count() == 32 for v in columns)
    assert all((u & v).bit_count() == 16 for u, v in combinations(columns, 2))
    # Every collection of rank <= 5 extends to one of rank five.
    best5 = max(len(span(J).intersection(columns)) for J in combinations(columns, 5))
    assert best5 == 9
    info = quad = permitted = best6 = 0
    for J in combinations(range(22), 6):
        mask = sum(1 << j for j in J)
        if len({v & mask for v in W}) != 64:
            continue
        info += 1
        q = coefficients(systematic(W, J))
        if any(v and j.bit_count() > 2 for j, v in enumerate(q)):
            continue
        quad += 1
        rowspaces = planes(q)
        if any(len(g) > 3 for g in rowspaces):
            continue
        permitted += 1
        best6 = max(best6, rowspaces.count(()))
    print("Information sets, quadratic, permitted, most affine", info, quad, permitted, best6)
    assert (info, quad, permitted, best6) == target


def layout(W, mode):
    """Use one common pivot for the seven planes and a second for repeats.
    Output is transposed so that the six fixed primes index the rows.
    """
    Y = systematic(W, J0 if mode == 0 else J1)
    q = coefficients(Y)
    assert q[0] == 0 and not any(w for i, w in enumerate(q) if i.bit_count() > 2)
    forms = planes(q)
    multiplicities = Counter(forms)
    single = [g for g in forms if g and multiplicities[g] == 1]
    assert len(single) == 7
    V = sorted({v for g in single for v in g})
    assert len(V) == 7

    def covers(I, J):
        return all(any(i in g and j in g and i != j for i in I for j in J) for g in single)

    first = next((I, J) for I in combinations(V, 3) for J in combinations(V, 4)
                 if covers(I, J))
    layout = [[None]*6 for _ in range(7)]
    read = [None]*22

    def put(r, c, u):
        assert layout[r][c] is None
        layout[r][c] = u

    def linear(h):
        return sum((q[1 << i] >> h & 1) << i for i in range(6))

    def block(start, I, J, repeat):
        put(start, 0, 64)  # high bit encodes the constant term
        for r, a in enumerate(I, start+1):
            put(r, 0, a)
        for c, b in enumerate(J, 1):
            put(start, c, b)
        for h, g in enumerate(forms):
            if not g or (multiplicities[g] > 1) != repeat:
                continue
            r, c, a, b = next((r, c, a, b) for r, a in enumerate(I, start+1)
                              for c, b in enumerate(J, 1)
                              if a in g and b in g and a != b and layout[r][c] is None)
            put(r, c, linear(h) ^ (a & b))
            read[h] = ((0, c), (start, r))

    block(0, *first, False)
    if mode == 1:
        [(a, b, _)] = [g for g, count in multiplicities.items() if g and count == 4]
        block(4, (a, a), (b, b), True)
    elif mode == 2:
        block(4, (6, 6), (17, 33, 48), True)
    free = iter((r, c) for r in range(7) for c in range(6) if layout[r][c] is None)
    for h, g in enumerate(forms):
        if not g:
            r, c = next(free)
            put(r, c, linear(h))
            read[h] = ((c,), (r,))
    cells = tuple(tuple(a or 0 for a in row) for row in zip(*layout))
    assert len(set(read)) == len(read) and sum(len(I) == 2 for I, J in read) == (7, 11, 13)[mode]
    matrices = []
    for i, y in enumerate(Y):
        M = tuple(tuple(((i+64) & a).bit_count() % 2 for a in row) for row in cells)
        assert evaluate(M, read) == y
        matrices.append(M)
    assert len(set(matrices)) == 64
    return cells, read, matrices, Y


def evaluate(M, read):
    y = 0
    for h, (I, J) in enumerate(read):
        i, j = I[0], J[0]
        bit = M[i][j]
        if len(I) == 2:
            k, l = I[1], J[1]
            bit = (bit & M[k][l]) ^ (M[k][j] & M[i][l])
        y |= bit << h
    return y


def bound23():
    """Exact split Krawtchouk certificates. No optimization software needed."""
    from itertools import product
    from math import prod

    # w: (multiplier of odd intersection, map (outside,inside) -> coefficient)
    certs = {
        10: (0, {(0,0):78, (0,2):10, (0,10):24, (1,0):42, (1,2):2,
                 (1,10):12, (2,0):14, (3,0):3, (11,0):3}),
        12: (10, {(0,0):53, (0,2):8, (0,10):2, (1,0):29, (1,2):2,
                  (2,0):10, (3,0):3, (9,0):1}),
        14: (0, {(0,0):6, (1,0):4, (2,0):2, (3,0):1, (7,0):1, (8,0):2, (9,0):4}),
        16: (10, {(0,0):4, (1,0):10, (2,0):6, (3,0):5, (4,0):3}),
        18: (0, {(i,0):1 for i in range(6)}),
        20: (0, {(0,0):34, (0,2):7, (1,0):22, (1,2):1}),
        22: (0, {(0,0):6, (0,2):1, (1,0):3})
    }

    def kraw(n, j, t):
        return sum((-1)**i * comb(t, i) * comb(n-t, j-i) for i in range(j+1))

    def verify(sizes, coeff, bonus, minimum, off):
        zero = (0,)*len(sizes)
        assert all(c >= 0 and len(j) == len(sizes) and
                   all(0 <= a <= b for a, b in zip(j, sizes)) for j, c in coeff.items())

        def F(t):
            return sum(c * prod(kraw(n, a, b) for n, a, b in zip(sizes, j, t))
                       for j, c in coeff.items()) + bonus(t)

        assert F(zero) < minimum
        assert off and max(map(F, off)) <= 0
        print("Block sizes", sizes, "profiles", len(off), "diagonal gap", minimum-F(zero))

    assert sorted(certs) == list(range(10, 23, 2))
    for w, (B, coeff) in certs.items():
        off = [(a, b) for a in range(24-w) for b in range(w+1)
               if (a+b) % 2 == 0 and a+min(b, w-b) >= 10]
        verify((23-w, w), coeff, lambda t: B*(t[1] % 2), 64*coeff[0,0]+24*B, off)

    # A two-space all of whose nonzero weights equal 12.
    sizes = (5, 6, 6, 6)
    coeff = {(0,0,0,0):83, (0,0,0,2):19, (0,0,2,0):19, (0,1,1,1):4,
             (0,2,0,0):19, (1,0,0,0):51, (1,0,0,2):3, (1,0,2,0):3,
             (1,2,0,0):3, (2,0,0,0):13, (3,0,0,0):5}

    def distances(t):
        a, b, c, e = t
        return (a+b+c+e, a+b+12-c-e, a+c+12-b-e, a+e+12-b-c)

    off = [t for t in product(*(range(n+1) for n in sizes))
           if sum(t) % 2 == 0 and t[1] % 2 == t[2] % 2 == t[3] % 2 and min(distances(t)) >= 10]
    verify(sizes, coeff, lambda t: 24*sum(x % 4 == 0 for x in distances(t)), 32*83+16*24, off)


def checks():
    seed()
    bound23()
    for mode in (0, 1):
        switches(mode)
    targets = [(10184, 10184, 10184, 15), (4862, 342, 246, 11), (3307, 57, 48, 9)]
    layouts = []
    for mode in range(3):
        W = [word(i, mode) for i in range(64)]
        assert len(set(W)) == 64 and W[0] == 0 and max(W) < 1 << 22
        assert Counter((u ^ v).bit_count() for u, v in combinations(W, 2)) == DISTANCES
        assert all(any((u ^ v).bit_count() == 18 for v in W) for u in W)
        assert len(span(W)) == 1 << (9+mode) and kernel_size(W) == (8, 2, 1)[mode]
        optimize(W, targets[mode])
        layouts.append(layout(W, mode))
        # Negative control. Changing one endpoint of a closest pair reduces distance.
        u, v = next((u, v) for u, v in combinations(W, 2) if (u ^ v).bit_count() == 10)
        corrupt = u ^ ((u ^ v) & -(u ^ v))
        assert (corrupt ^ v).bit_count() == 9
        # A nonzero third difference must fail the quadratic test.
        altered = W[:]
        altered[7] ^= 1
        assert coefficients(altered)[7] != 0
    for d in range(23):
        x = 22-2*d
        k = [sum((-1)**i * comb(d, i)*comb(22-d, j-i) for i in range(j+1)) for j in range(4)]
        f = (x-2)*(x+6)*(x+10)
        assert f == 188+92*k[1]+28*k[2]+6*k[3]
        if d >= 10 and d % 2 == 0:
            assert f <= 0
    print("All 192 words and 4224 minor readings verified")
    return layouts


def primes(layouts, output):
    """Count pair edges. Larger indices are evaluated by the simultaneous minors theorem."""
    from math import prod
    root = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(root / "unpublished/universal-binary-codes"))
    from verify import forms
    from sage.all import ZZ

    def admissible(p):
        return ZZ(p).is_prime(proof=True) and pow(p, 215, 431) == 430

    fixed = (13, 181, 241, 401, 557, 577)
    assert all(p % 4 == 1 and admissible(p) for p in fixed)
    moving = [q for q in range(7, 24000, 4) if admissible(q)]
    src = root / "research/arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp"
    ternary = forms()
    header = [str(len(ternary))] + [' '.join(map(str, f)) for f in ternary]
    ns = sorted([3*p*r for p, r in combinations(fixed, 2)] + [p*q for p in fixed for q in moving])
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'counts'
        subprocess.run(['g++', '-O3', '-std=c++17', str(src), '-o', str(exe)], check=True)
        run = subprocess.run([str(exe)], input='\n'.join(header+list(map(str, ns)))+'\n',
                             text=True, capture_output=True, check=True)
    data = dict(tuple(map(int, row.split())) for row in run.stdout.splitlines())
    assert sorted(data) == ns and all(v % 2 == 0 for v in data.values())
    assert all(data[3*p*r] % 4 == 0 for p, r in combinations(fixed, 2))
    table = {}
    for q in moving:
        table.setdefault(tuple(data[p*q]//2 % 2 for p in fixed), []).append(q)
    print(len(ns), "exact pair counts through index", max(ns))
    answers = []
    for mode, (_, readings, matrices, Y) in enumerate(layouts):
        tuples = set()
        for i, M in enumerate(matrices):
            choices = {k: iter(v) for k, v in table.items()}
            Qs = tuple(next(choices[col]) for col in zip(*M))
            assert len(set(Qs)) == 7
            tuples.add(Qs)
            recovered = tuple(tuple(data[p*q]//2 % 2 for q in Qs) for p in fixed)
            assert recovered == M and evaluate(recovered, readings) == Y[i]
            indices = [(3 if len(I) == 2 else 1)*prod(fixed[j] for j in I)*prod(Qs[j] for j in J)
                       for I, J in readings]
            answers.append([mode, i, ' '.join(map(str, fixed)), ' '.join(map(str, Qs)),
                            ' '.join(map(str, indices)), ' '.join(str(Y[i] >> j & 1) for j in range(22))])
        assert len(tuples) == 64
        print("Code", mode, "maximum moving prime", max(map(max, tuples)))
    if output:
        with output.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["code", "input_mask", "fixed", "moving", "indices", "bits"])
            writer.writerows(answers)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primes", action="store_true", help="replay pair counts under SageMath")
    parser.add_argument("--csv", type=Path, help="write prime witnesses to a new file, implies --primes")
    args = parser.parse_args()
    layouts = checks()
    if args.primes or args.csv:
        primes(layouts, args.csv)
