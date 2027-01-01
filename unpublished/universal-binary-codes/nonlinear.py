"""Section 7.5. Construct a determinant for a Boolean truth table over F_2.

Bit x of table is f(x). In each matrix entry bits 0 through k-1 are
linear coefficients and bit k is the constant. No primes are needed.
"""
from random import Random


def affine_matrix(k, table, split=None):
    """Return a square matrix of affine masks with determinant f on k bits."""
    if k < 0 or table < 0 or table.bit_length() > 1 << k:
        raise ValueError("Expected a k-bit input and a table of at most 2^k bits")
    if split is None:
        t = max(0, k.bit_length() - 3)
        a = (k - t) // 2
        b = k - t - a
    else:
        a, b, t = split
        if min(split) < 0 or a + b + t != k or (1 << t) - 1 - t > a:
            raise ValueError("The first block must fit all nonlinear z-monomials")

    one = 1 << k
    left, right = 1 << a, 1 << b
    products = [u for u in range(1 << t) if u.bit_count() >= 2]
    index = {u: i for i, u in enumerate(products)}

    # Change variables by the involution y_i <-> w_i, then apply the
    # subset Möbius transform for the squarefree expansion in (w,v,z).
    coeff = []
    for x in range(one):
        z = x >> (a + b)
        shift = sum(1 << i for u, i in index.items() if (z & u) == u)
        coeff.append((table >> (x ^ shift)) & 1)
    for i in range(k):
        for mask in range(one):
            if mask & (1 << i):
                coeff[mask] ^= coeff[mask ^ (1 << i)]

    # Vertices 0 and left are the two empty sets (source and sink).
    edges = {}

    def add(i, j, label):
        edges[i, j] = edges.get((i, j), 0) ^ label

    vertices = left + right
    for s in range(1, left):
        i = s.bit_length() - 1
        parent = s ^ (1 << i)
        add(parent, s, 1 << i)
        if i < len(products):
            # A private parallel path contributes M_i(z).
            path = [1 << (a + b + j) for j in range(t) if products[i] & (1 << j)]
            for label in path[:-1]:
                add(parent, vertices, label)
                parent = vertices
                vertices += 1
            add(parent, s, path[-1])
    for r in range(1, right):
        i = r.bit_length() - 1
        add(left + r, left + (r ^ (1 << i)), 1 << (a + i))

    for mask, bit in enumerate(coeff):
        if not bit:
            continue
        s = mask % left
        dest = left + ((mask >> a) % right)
        u = mask >> (a + b)
        if u == 0:
            add(s, dest, one)
        elif u.bit_count() == 1:
            add(s, dest, u << (a + b))
        else:
            i = index[u]
            add(s, dest, 1 << i)
            add(s | (1 << i), dest, one)  # w_i squared is w_i

    # Delete the sink row and source column of I+D. The vertex labels
    # need not be topologically sorted, since all signs are one.
    for i in range(vertices):
        if i not in (0, left):
            add(i, i, one)
    matrix = [[0] * (vertices - 1) for _ in range(vertices - 1)]
    for (i, j), label in edges.items():
        assert i != left and j != 0 and 0 <= label < 2 * one
        matrix[i - (i > left)][j - 1] = label
    return matrix


def evaluate(k, matrix, x):
    """Evaluate the determinant by binary row elimination, without path sums."""
    if not 0 <= x < (1 << k) or any(len(row) != len(matrix) for row in matrix):
        raise ValueError("Expected a square matrix and a k-bit input")
    point = x | (1 << k)
    pivots = {}
    for row in matrix:
        bits = sum(((entry & point).bit_count() & 1) << j for j, entry in enumerate(row))
        while bits and bits.bit_length() in pivots:
            bits ^= pivots[bits.bit_length()]
        if not bits:
            return 0
        pivots[bits.bit_length()] = bits
    return 1


def check(split):
    a, b, t = split
    k = a + b + t
    n = 1 << k
    if n == 16:
        tables = range(1 << n)
    else:
        rng = Random(431)
        tables = ([0, (1 << n) - 1] + [1 << x for x in range(n)]
                  + [rng.getrandbits(n) for _ in range(96)])
    for table in tables:
        matrix = affine_matrix(k, table, split)
        assert len(matrix) <= (1 << a) + (1 << b) + t * (1 << ((1 << t) - 1 - t))
        for x in range(n):
            assert evaluate(k, matrix, x) == ((table >> x) & 1), (split, table, x)

    # For w_0 M_0 the constant crossing from {0} stays at {0}.
    # Using symmetric difference instead of union moves it to the empty set.
    witness = sum(1 << x for x in range(n) if (x & 1) == 0 and ((x >> (a + b)) & 3) == 3)
    bad = affine_matrix(k, witness, split)
    col = (1 << a) - 1
    assert bad[1][col] == ((1 << k) | 1)
    bad[1][col] ^= 1 << k
    bad[0][col] ^= 1 << k
    assert evaluate(k, bad, 0) != (witness & 1)
    print(split, "order", len(matrix), "tables", len(tables), "comparisons", n * len(tables))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for k in range(4):
        for table in range(1 << (1 << k)):
            matrix = affine_matrix(k, table)
            assert all(evaluate(k, matrix, x) == ((table >> x) & 1) for x in range(1 << k))
    for split in ((1, 1, 2), (1, 2, 2), (4, 1, 3), (4, 2, 3)):
        check(split)
