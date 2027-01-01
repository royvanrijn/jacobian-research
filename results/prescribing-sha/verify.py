"""Reconstruct the quaternionic eigenline and count ternary vectors."""
from math import gcd, isqrt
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
