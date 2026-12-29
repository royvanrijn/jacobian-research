"""Finite rank certificate for the doubled twists in WEIL_TRANSFER.md.

Roots and intervals from B. Severn, Hexagon 2610.00387v2, Appendix A.
We compute the maps from differences to common values modulo coboundaries.
No character table, numerical period matrix or group enumeration is needed.
"""
from itertools import product

# a+b*w in Z[w], w^2+w+1=0
one, minus, zero = (1, 0), (-1, 0), (0, 0)
w, ww, mw, mww = (0, 1), (-1, -1), (0, -1), (1, 1)
roots = [
    (one, ww, one, w, ww, w),
    (one, zero, zero, mww, zero, zero),
    (zero, one, mww, zero, zero, zero),
    (one, w, ww, w, ww, one),
    (one, ww, ww, ww, ww, w),
    (one, ww, w, w, w, w),
    (zero, zero, one, zero, zero, minus),
    (one, w, w, ww, one, ww),
    (one, mw, zero, zero, zero, zero),
    (zero, one, zero, zero, zero, minus),
]
intervals = [(1, 8), (1, 18), (2, 8), (3, 8), (4, 8), (5, 6), (5, 8),
             (7, 8), (9, 10), (9, 12), (9, 16), (9, 17), (9, 18),
             (11, 12), (13, 14), (13, 16), (15, 16)]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c - b*d


def dot(x, y):
    pairs = [mul((a-b, -b), z) for (a, b), z in zip(x, y, strict=True)]
    return tuple(map(sum, zip(*pairs)))


def normalized_gram():
    # Keep roots of norm 2. Multiply roots of norm 6 by (2+w)/3.
    scaled = []
    for v in roots:
        norm = dot(v, v)
        assert norm in [(2, 0), (6, 0)]
        factor = (3, 0) if norm == (2, 0) else (2, 1)
        scaled.append([mul(factor, z) for z in v])
    gram = []
    for v in scaled:
        row = []
        for u in scaled:
            a, b = dot(v, u)
            assert a % 9 == b % 9 == 0
            row.append((a//9, b//9))
        gram.append(row)
    assert all(gram[i][i] == (2, 0) for i in range(10))
    reached = {0}
    for _ in range(9):
        reached |= {j for i in reached for j in range(10) if gram[i][j] != zero}
    assert len(reached) == 10
    assert any(mul(mul(gram[i][j], gram[j][k]), gram[k][i])[1] != 0
               for i, j, k in product(range(10), repeat=3))
    return gram


p, root = 13, 3


def reduce_rows(rows):
    a = [list(row) for row in rows]
    pivots = []
    for col in range(len(a[0])):
        r = len(pivots)
        lead = next((i for i in range(r, len(a)) if a[i][col] % p), None)
        if lead is None:
            continue
        a[r], a[lead] = a[lead], a[r]
        inv = pow(a[r][col], -1, p)
        a[r] = [v*inv % p for v in a[r]]
        for k in range(len(a)):
            if k != r:
                a[k] = [(x-a[k][col]*y) % p for x, y in zip(a[k], a[r])]
        pivots.append(col)
    return a, pivots


def kernel(rows):
    a, pivots = reduce_rows(rows)
    free = sorted(set(range(len(a[0]))) - set(pivots))
    basis = []
    for j in free:
        v = [0]*len(a[0])
        v[j] = 1
        for i, k in enumerate(pivots):
            v[k] = -a[i][j] % p
        assert all(sum(x*y for x, y in zip(row, v)) % p == 0 for row in rows)
        basis.append(v)
    return basis


def direct_twist(gram, a, b, values):
    """Evaluate the doubled loop word backwards on an affine cocycle.

    A vector x is stored by its ten pairings <v_j,x>. Each affine
    letter acts by x -> s_i x + lambda v_i. Evaluate at x=0.
    """
    state = [0]*10
    for _ in range(2):
        for slot in range(b-1, a-2, -1):
            i = slot//2
            diff = values[slot] - state[i]
            state = [(x+row[i]*diff) % p for x, row in zip(state, gram)]
    shifts = [state[i//2] if a-1 <= i < b else 0 for i in range(20)]
    assert shifts[::2] == shifts[1::2]
    return shifts[::2]


def check():
    assert (root**2 + root + 1) % p == 0
    gram = [[(a+b*root) % p for a, b in row] for row in normalized_gram()]
    right = kernel(gram)
    left = kernel(list(zip(*gram)))
    assert len(right) == len(left) == 4
    rows = []
    for a, b in intervals:
        assert 1 <= a < b <= 20
        assert all(d < a or b < c or a <= c <= d <= b or c <= a <= b <= d
                   for c, d in intervals)
        full = [i for i in range(10) if a <= 2*i+1 and 2*i+2 <= b]
        cut = [i for i in range(10) if (a <= 2*i+1 <= b) != (a <= 2*i+2 <= b)]
        assert len(cut) <= 1

        def entry(i, j):
            correction = gram[i][cut[0]] * gram[cut[0]][j] if cut else 0
            return 2*gram[i][j] - correction

        # Check (11) also before the quotient, including the common
        # values of each pair, on all fourteen cocycle basis vectors.
        for j in range(10):
            values = [int(i//2 == j) for i in range(20)]
            assert direct_twist(gram, a, b, values) == [0]*10
        columns = []
        for y in right:
            values = [v for u in y for v in (u, 0)]
            shifts = direct_twist(gram, a, b, values)
            assert shifts == [sum(entry(i, j)*y[j] for j in full) % p
                              if i in full else 0 for i in range(10)]
            columns.append(shifts)
        rows.append([sum(a_i*b_i for a_i, b_i in zip(x, z)) % p
                     for x in left for z in columns])
    _, selected = reduce_rows(zip(*rows))
    assert len(selected) == 16
    print(f"F_{p}, w={root}: Gram rank 6, doubled twist span {len(selected)}")
    print("Independent intervals (one-based):", [j+1 for j in selected])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked.")
    check()
