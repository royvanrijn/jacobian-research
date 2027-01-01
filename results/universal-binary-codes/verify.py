"""Finite inputs and examples for Universal Binary Codes in One Modular Form.
Run with sage -python verify.py in this directory. Requires GP on PATH.
"""
from itertools import combinations
from math import gcd, isqrt, prod
import json
from pathlib import Path
import subprocess
from sage.all import ZZ, GF, QQ, matrix, identity_matrix, diagonal_matrix, prime_range, pari


def representations(gram, bound):
    """Count all nonzero vectors up to bound, using exact coordinate bounds."""
    inv = gram.inverse()
    sides = [isqrt(int(bound * r)) for r in inv.diagonal()]
    # Reverse the lower triangular LDL decomposition to bound one
    # coordinate at a time. Dimensions here are only 3 and 4.
    m = gram.change_ring(QQ)
    n = m.nrows()
    for i in range(n):
        for j in range(i+1, n):
            for k in range(i+1, n):
                m[j,k] -= m[i,k]*m[i,j]/m[i,i]
    assert all(v > 0 for v in m.diagonal())
    x = [0]*n
    def visit(i, budget):
        if i < 0:
            return int(any(x))
        shift = sum(m[i,j]*x[j] for j in range(i+1, n))
        count = 0
        for xi in range(-sides[i], sides[i]+1):
            x[i] = xi
            cost = (xi*m[i,i]+shift)**2/m[i,i]
            if cost <= budget:
                count += visit(i-1, budget-cost)
        return count
    return ZZ(visit(n-1, bound))


# Coordinates store twice the coefficients on 1, i, j, ij.
O = matrix(ZZ, [[2, 0, 0, 0], [0, 2, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1]])
W = diagonal_matrix(ZZ, [1, 1, 431, 431])


def ideals():
    yield 1, O
    for p in prime_range(23, 200):
        k = GF(p)
        i = matrix(k, [[0, -1], [1, 0]])
        a = next(x for x in k if (-431 - x * x).is_square())
        b = (-431 - a * a).sqrt()
        j = matrix(k, [[a, b], [b, -a]])
        images = [identity_matrix(k, 2), i, (1 + j) / 2, i * (1 + j) / 2]
        for c in range(p + 1):
            row = matrix(k, [[1, c] if c < p else [0, 1]])
            ker = (
                matrix(k, [(row * u).list() for u in images])
                .left_kernel()
                .basis_matrix()
            )
            basis = (
                ker.change_ring(ZZ)
                .stack(p * identity_matrix(ZZ, 4))
                .hermite_form(include_zero_rows=False)
                * O
            )
            assert abs(basis.det()) == 4 * p * p
            yield p, basis


def hom(left, right):
    p, U = left
    q, V = right
    products = []
    for a, b, c, d in U.rows():
        for w, x, y, z in V.rows():
            # (a+bi+cj+dk) * conjugate(w+xi+yj+zk)
            products.append(
                [
                    a * w + b * x + 431 * (c * y + d * z),
                    -a * x + b * w + 431 * (-c * z + d * y),
                    -a * y + b * z + c * w - d * x,
                    -a * z - b * y + c * x + d * w,
                ]
            )
    basis = matrix(ZZ, products).hermite_form(include_zero_rows=False) / 2
    gram = (basis * W * basis.transpose() / (2 * p * q)).change_ring(ZZ)
    assert gram.det() == 431**2
    U = matrix(ZZ, pari(gram).qflllgram()).transpose()
    assert abs(U.det()) == 1
    return U * gram * U.transpose(), (U * basis).change_ring(ZZ)


def lattices():
    reps = []
    for candidate in ideals():
        if all(not representations(hom(candidate, R)[0], 2) for R in reps):
            reps.append(candidate)
            if len(reps) == 37:
                break
    assert len(reps) == 37
    mass = 0
    for i, I in enumerate(reps):
        for j in range(i, len(reps)):
            H, B = hom(reps[j], I)
            if i == j:
                mass += QQ(2) / representations(H, 2)
            yield " ".join(map(str, [i, j, I[0], reps[j][0], *H.list(), *B.list()]))
    assert mass == QQ(430) / 12


def ternary(basis, p):
    # Rows of basis/p are twice elements of the left order.
    m = basis[:, 1:].hermite_form(include_zero_rows=False)
    g = m * diagonal_matrix(ZZ, [1, 431, 431]) * m.transpose()
    g = (g / p**2).change_ring(ZZ)
    assert g.det() == 4 * 431**2
    t = matrix(ZZ, pari(g).qflllgram()).transpose()
    assert abs(t.det()) == 1
    return t * g * t.transpose()


def forms():
    grams, weights, orders = {}, {}, {}
    for row in lattices():
        i, j, p, q, *z = map(int, row.split())
        gram = matrix(ZZ, 4, z[:16])
        if i == j:
            weights[i] = representations(gram, 2) // 2
            orders[i] = ternary(matrix(ZZ, 4, z[16:]), p)
        grams[i, j] = grams[j, i] = gram
    space = QQ**37
    for ell, dim in [(2, 2), (3, 1)]:
        def entry(i, j):
            g = grams[i, j]
            reps = representations(g, 2*ell) - representations(g, 2*ell-2)
            assert reps % (2*weights[j]) == 0
            return reps // (2*weights[j])

        T = matrix(ZZ, 37, 37, entry)
        assert all(sum(x) == ell+1 for x in T.rows())
        space = space.intersection((T - {2:-1, 3:3}[ell]*identity_matrix(37)).right_kernel())
        assert space.dimension() == dim
    v = space.basis()[0]
    v *= v.denominator()
    assert gcd(*(int(z) for z in v)) == 1
    assert list(weights.values()).count(3) == 1
    idx = next(i for i in weights if weights[i] == 3)
    if v[idx] == -3:
        v = -v
    assert v[idx] == 3 and sum(v[i]/weights[i] for i in range(37)) == 0
    data = []
    for i, t in enumerate(v):
        assert t % weights[i] == 0
        if not t:
            continue
        a, b, c, _, d, e, _, _, f = orders[i].list()
        minors = [a*d-b*b, a*e-b*c, a*f-c*c]
        assert all(m % 431 == 0 for m in minors)
        data.append([ZZ(t/weights[i]), a, b, c, *(m//431 for m in minors)])
    print("Brandt line, 37 classes, mass 430/12, 2 then 1 dimensions")
    return data


def half_count(form, n):
    """Use one nonzero root mod 431 to count exactly one vector of each +/- pair."""
    weight, a, b, c, A, B, C = map(int, form)
    delta = A*C - B*B
    assert a > 0 and a % 431 and C > 0 and delta == 4*a
    assert n > 0 and ZZ(-n).kronecker(431) == -1
    r = next(r for r in range(1,431) if (r*r-a*n) % 431 == 0)
    h = isqrt(a*n)
    count = 0
    for l in range(r-431*((h+r)//431), h+1, 431):
        m = (a*n-l*l)//431
        top = isqrt(C*m//delta)
        for y in range(-top, top+1):
            s = C*m - delta*y*y
            t = isqrt(s)
            if t*t != s:
                continue
            for u in {t,-t}:
                z, rem = divmod(u-B*y, C)
                if rem == 0 and (l-b*y-c*z) % a == 0:
                    count += 1
    return weight*count


def coefficient(n):
    return sum(half_count(f, n) for f in data)


def index(s):
    n = prod(s)
    return 3*n if n % 4 == 1 else n


def example():
    assert coefficient(3) == 1
    print("c(3) = 1")
    pool = (13,73,89,37,17)
    assert all(ZZ(p).is_prime() and p%4 == 1 and ZZ(p).kronecker(431) == -1 for p in pool)
    assert [coefficient(index((13,73)))%4] == [0]
    assert [[coefficient(index((p,r)))%4 for p in pool[:2]] for r in pool[2:]] == [[0,2],[2,0],[2,2]]
    for q, expected in zip((7,43,79,31), ((-32,0,-24),(60,24,-20),(-56,-4,12),(-28,4,-8))):
        assert q%4 == 3 and ZZ(q).is_prime() and ZZ(q).kronecker(431) == -1
        values = tuple(coefficient(13*73*r*q) for r in pool[2:])
        assert values == expected
        print(q, values)


def matrix_examples():
    """Two independent rows, with and without edges among the moving vertices."""
    fixed = (13, 73)
    moving = (31, 43, 67, 131)
    extra = (7, 47)
    assert len(set(fixed + moving + extra)) == 8
    for p in fixed + moving + extra:
        assert ZZ(p).is_prime(proof=True) and ZZ(p).kronecker(431) == -1
        assert p % 4 == (1 if p in fixed else 3)
    assert coefficient(index(fixed)) == 0
    for qs, cols, internal, minors, dims in (
        (moving, [(2,-2), (2,0), (2,2), (8,-2)], [4,0,-4,-4,4,-4],
         [4,8,-52,-60,4,-4], [0,2,0,0,0,0]),
        (extra, [(0,0), (4,-4)], [-2], [16], [2]),
    ):
        signed = [tuple(coefficient(p*q) for p in fixed) for q in qs]
        assert signed == cols
        M = matrix(GF(2), [[c//2 for c in col] for col in signed]).transpose()
        for k, (i, j) in enumerate(combinations(range(len(qs)), 2)):
            pair = qs[i], qs[j]
            c = coefficient(index(pair))
            assert c == internal[k]
            d = coefficient(index(fixed + pair))
            N = M.matrix_from_columns([i, j])
            assert d == minors[k] and d % 8 == 4*int(N.det())
            block = matrix(GF(2), 4, 4)
            block[:2, 2:] = N
            block[2:, :2] = N.transpose()
            block[2, 3] = block[3, 2] = (c//2) % 2
            assert 4 - block.rank() == dims[k]
    print("Matrix examples, 27 direct coefficients including seven maximal minors")


def rank_profiles():
    """Enumerate all 2 by 3 arrays, all eight internal blocks and all subarrays."""
    F = GF(2)
    subsets = lambda n: [list(s) for j in range(n+1) for s in combinations(range(n), j)]
    cases = squares = 0
    for mask in range(64):
        M = matrix(F, 2, 3, lambda i, j: (mask >> (3*i+j)) & 1)
        for I in subsets(2):
            for J in subsets(3):
                a, b = len(I), len(J)
                N = M.matrix_from_rows_and_columns(I, J)
                H = N.right_kernel_matrix()
                assert H.nrows() == b - N.rank()
                for bits in range(8):
                    B = matrix(F, 3, 3)
                    for k, (i, j) in enumerate(combinations(range(3), 2)):
                        B[i, j] = B[j, i] = (bits >> k) & 1
                    C = B.matrix_from_rows_and_columns(J, J)
                    D = matrix(F, a+b, a+b)
                    if a and b:
                        D[:a, a:] = N
                        D[a:, :a] = N.transpose()
                    if b:
                        D[a:, a:] = C
                    restricted = H * C * H.transpose()
                    assert D.rank() == 2*N.rank() + restricted.rank()
                    cases += 1
                    if a == b:
                        assert D.det() == N.det()
                        squares += 1
    assert (cases, squares) == (16384, 5120)
    print("All 16384 block ranks and 5120 square-minor identities")


LEFT = (101, 257, 317)
RIGHT = (577, 557, 617)
HELP = (233, 421, 181)
FOUR = LEFT + RIGHT + HELP
# Lexicographic order on the two differences from the first vertex per triple.
Q4 = (487, 131, 331, 103, 167, 43, 239, 191, 83, 7, 199, 499, 383, 79, 47, 31)


def cofactor_row(graph, support):
    """Row of the moving adjacency column, in the coordinates of the pool."""
    row = 0
    for i in support:
        rest = [j for j in support if j != i]
        if not rest or graph.matrix_from_rows_and_columns(rest, rest).det():
            row |= 1 << i
    return row


def verify_small_dimensions():
    # Dimension one, a triple with an edge and the independent triple.
    edge = matrix(GF(2), 4, 4, lambda i, j: {i, j} == {0, 3})
    assert cofactor_row(edge, (0, 1, 2)) == 0
    assert cofactor_row(edge, (0, 1, 3)) == 2
    # Dimension two. A star with three leaves gives all four rows at width four.
    star = matrix(GF(2), 4, 4, lambda i, j: (i == 3) != (j == 3))
    assert {cofactor_row(star, s) for s in combinations(range(4), 3)} == {0, 3, 5, 6}
    # Dimension three. The six distinct columns omit 111 and 001 is repeated.
    cols = (1, 2, 3, 4, 5, 6, 1)
    G = matrix(GF(2), 3, 7, lambda i, j: (cols[j] >> i) & 1)
    H = G.right_kernel_matrix()
    J = matrix(GF(2), 4, 4, lambda i, j: j == (i ^ 1))
    graph = H.transpose() * J * H
    assert graph.rank() == 4 and G * graph == 0
    wanted = {sum(int(b) << i for i, b in enumerate(v)) for v in G.row_space()}
    assert {cofactor_row(graph, s) for s in combinations(range(7), 5)} >= wanted
    print("Fixed factor counts for h=1,2,3, including the zero row")


def check_four():
    V = FOUR + Q4
    pairs = list(combinations(range(len(V)), 2))
    norms = [index((V[i], V[j])) for i, j in pairs]
    assert len(set(V)) == len(V)
    assert all(ZZ(p).is_prime() and ZZ(p).kronecker(431) == -1 for p in V)
    assert all(p % 4 == 1 for p in FOUR) and all(q % 4 == 3 for q in Q4)
    graph = matrix(GF(2), len(V))
    counts = {n: coefficient(n) for n in norms}
    for (i, j), n in zip(pairs, norms):
        assert counts[n] % 2 == 0
        graph[i,j] = graph[j,i] = counts[n]//2 % 2
    assert graph[:3, :3] == graph[3:6, 3:6] == 0
    assert all(graph[i, j] == 1 for i in range(3) for j in range(3, 6))
    for j in range(3):
        assert all(graph[i, 6+j] == (i % 3 == j) for i in range(6))
    # A row mask consists of two triples of even parity.
    wanted = {a + 8*b for a in (0, 3, 5, 6) for b in (0, 3, 5, 6)}
    rows = {}
    for support in combinations(range(9), 5):
        row = cofactor_row(graph, support)
        if row in wanted:
            rows.setdefault(row, support)
    assert set(rows) == wanted
    for pos, q in enumerate(Q4):
        col = 9 + pos
        bits = [int(graph[i, col] + graph[i+j, col]) for i in (0, 3) for j in (1, 2)]
        assert int("".join(map(str, bits)), 2) == pos
        for row, support in rows.items():
            block = list(support) + [col]
            det = graph.matrix_from_rows_and_columns(block, block).det()
            expected = sum(int(graph[i, col]) for i in range(6) if row >> i & 1) % 2
            assert int(det) == expected
    # In order 1, 2, 3, 4, 123, 124, 134 select seven of the sixteen readings.
    linear = (3, 5, 24, 40)
    a, b, c, d = linear
    columns = linear + (a ^ b ^ c, a ^ b ^ d, a ^ c ^ d)
    words = []
    for pos in range(16):
        col = 9 + pos
        bits = []
        for mask in columns:
            block = list(rows[mask]) + [col]
            bits.append(int(graph.matrix_from_rows_and_columns(block, block).det()))
        words.append(tuple(bits))
    assert len(set(words)) == 16
    assert sorted(map(sum, words)) == [0] + [3]*7 + [4]*7 + [7]
    print("h=4, 300 direct pair counts and 256 six-vertex determinants")


def marker_bounds():
    """Check all the weight identities in Section 4 as rational linear forms."""
    from math import comb
    from sage.all import vector

    def K(n, j, w):
        # Coefficients by multiplying the two binomials.
        return sum((-1)**i * comb(w, i) * comb(n-w, j-i) for i in range(j+1))

    def F(w):
        return sum(c*K(32, j, w) for j, c in [(0, 65), (2, 25), (4, 3), (30, 5), (32, 55)])
    assert F(0) == F(32) == 122880
    assert max(map(F, range(11, 22))) == 0
    assert 65*4096 > 2*F(0)

    for k in (10, 12):
        n = 3*k-1  # 29 or 35
        weights = [0] + list(range(k, n-k+1, 2))
        for zero in (False, True):
            length, dim = n-int(zero), k+int(zero)
            allowed = weights + ([length] if zero else [])

            def row(f):
                return vector(QQ, [f(w) for w in allowed])

            def A(i):
                return row(lambda w: int(w == i))

            def B(j):
                return row(lambda w: K(length, j, w)) / (1 << dim)

            # Homogenize every constant by A_0. If two expressions differ
            # by a combination of the constraints, the identity is exact.
            unit = A(0)
            constraints = [B(0)-unit, B(1), B(2)]
            if zero:
                constraints += [A(w)-A(length-w) for w in allowed]
            relations = matrix(QQ, constraints).row_space()
            x, y = B(3), B(4)
            Q = row(lambda w: (-1)**(w//2))
            S = row(lambda w: (length-2*w)*(-1)**(w//2))
            if length == 29:
                assert A(12) - (4*unit-16*y) in relations
                assert B(5) - (181*unit-10*x+y) in relations
                assert Q - (-1472*unit+64*x-64*y) in relations
                assert S + 3*Q + 2944*unit + 256*y in relations
                assert -1472+64*18 == -320 and 2944 % 256 == 128
            elif length == 35:
                assert 11*A(14)+8*B(5) + 1000*unit + 256*y + 53*Q/32 in relations
                assert S - Q - (22784*unit - 512*x + 512*y) in relations
                assert 22784 % 512 == 256 and 32000 > 512*53
            elif length == 28:
                assert A(12) + A(16) - (126*unit-64*y) in relations
                assert Q + 1792*unit + 128*y in relations
                assert 1024 < 1792 <= 1792+128 < 2048
            else:
                assert length == 34
                assert S - 35328*unit - 1024*y in relations
                assert 35328 % 1024 == 512 and 35328 > 34*1024

    # Chubenko and Kurz, version 3, p. 17 left, top row low bit.
    cols = [1 << i for i in range(10)] + [
        365, 375, 791, 91, 613, 197, 313, 153, 457, 470,
        678, 582, 1018, 170, 330, 658, 802, 828, 960]
    assert len(set(cols)) == 29 and 0 not in cols
    for u in range(1, 1024):
        span = {0}
        for v in cols:
            if (v & u).bit_count() % 2 == 0:
                span |= {w ^ v for w in span}
        assert len(span) == 512
    print("Marker identities at lengths 28, 29, 32, 34, 35 and 1023 hyperplanes at length 29")


def marker_table():
    """Apply the stated inputs, without attempting to prove the table entries."""
    lower = [1, 3, 6, 9, 13, 15, 20, 24, 26, 28, 31, 34, 39, 41, 45, 47, 51]
    upper = lower[:9] + [29, 35, 38, 43, 48, 52, 56, 62]
    # Grassl upper bounds at (lower[k-1]+1, k+1), before the 2020 exclusion.
    distance = [1, 2, 3, 4, 5, 6, 8, 8, 9, 9, 10, 11, 13, 14, 15, 16, 16]
    result = []
    for k, (lo, hi, d) in enumerate(zip(lower, upper, distance), 1):
        n, dim = lo+1, k+1
        # Parity extension (odd d) or shortening to the forbidden parameters.
        extension = (n+1, dim, k+1) if k % 2 else None
        shortening = (n-1, dim-1, k)
        excluded = d < k or (41, 14, 14) in (extension, shortening)
        assert lo + excluded <= hi
        result.append(lo + excluded)
    assert result == lower[:9] + [29, 32, 35, 40, 42, 45, 47, 52]
    assert (52-17, 18-1, (17+1)//2) == (35, 17, 9)
    print("Table 2 with the specified distance bounds", result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run = subprocess.run(["gp", "-fq", "-s", "512M", str(Path(__file__).with_name("symbols.gp"))],
                         stdin=subprocess.DEVNULL, text=True, capture_output=True, check=True)
    if run.stderr or not run.stdout.endswith("Checks complete\n"):
        raise RuntimeError(run.stdout + run.stderr)
    print(run.stdout, end="")
    data = forms()
    ratios = json.loads(next(line[7:] for line in run.stdout.splitlines() if line.startswith("Ratios ")))
    small = [3, 7*13, 7*17, 7*37, 7*73, 7*89, 3*13*17, 3*13*37, 3*13*73]
    assert ratios == [coefficient(n)**2 for n in small]
    print("Nine exact symbol ratios agree with squared lattice counts")
    example()
    verify_small_dimensions()
    matrix_examples()
    rank_profiles()
    check_four()
    marker_bounds()
    marker_table()
