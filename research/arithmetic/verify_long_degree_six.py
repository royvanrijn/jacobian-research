"""Exact QR8 elimination and shared fibre equations for QR10. Run from the repository root with sage -python."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product

from sage.all import GF, QQ, ZZ, NumberField, PolynomialRing, QuadraticField, gcd, matrix, prod, vector
from verify_long_twist_obstructions import CUBICS, D, R, x


K = QuadraticField(-15, 'w')
w = K.gen()
A = QuadraticField(-3, 'v')
OLD = [A.gen()/3, w/5, (1+w)/8, (-1+w)/8]
M = NumberField(x**4+36*x**2+144, 'a')
a = M.gen()
vM, wM = (a+12/a)/2, (a-12/a)/2
assert vM**2 == -3 and wM**2 == -15
assert D.monic() == prod(x**2-QQ(u.trace())*x+QQ(u.norm()) for u in OLD)


def assignments(j, degree=6):
    """The first old pair maps to infinity. Label 0 denotes infinity."""
    if j == 6:
        labels = [None, K(0), -112+16*w, -112-16*w]
        conj = [0, 1, 3, 2]
    else:
        labels = [None, *sorted(CUBICS[j].roots(multiplicities=False))]
        conj = [0, 1, 2, 3]
    assert len(labels) == 4 and len(set(labels)) == 4
    assert all(not CUBICS[j](e) for e in labels[1:])
    for tail in product(range(4), repeat=3):
        at = (0, *tail)
        factors = [R.one() for _ in labels]
        for i, t in zip(at, OLD):
            if i == conj[i]:
                factors[i] *= x**2-QQ(t.trace())*x+QQ(t.norm())
            else:
                factors[i] *= x-t
                factors[conj[i]] *= x-t.conjugate()
        for pair in combinations_with_replacement(range(4), 2):
            if sorted(conj[i] for i in pair) != list(pair):
                continue
            sizes = [f.degree()+pair.count(i) for i, f in enumerate(factors)]
            if sizes.count(0) <= 1 and all(n <= degree and n % 2 == 0 for n in sizes):
                yield labels, at, factors, pair


def value(labels, j, i):
    """Value of fibre j at label i, in coordinates [1:0] or [e_i:1]."""
    assert i != j
    return QQ.one() if not i or not j else labels[i]-labels[j]


@lru_cache(None)
def classes(r):
    """All rational squareclasses equal to r modulo squares in its quadratic field."""
    n = r.norm()
    if not n.is_square():
        return []
    d = QQ(r.parent().gen()**2)
    c = r.trace()+2*n.sqrt() or r.trace()-2*n.sqrt()
    assert c and (r/c).is_square()
    return [QQ(c).squarefree_part(), QQ(d*c).squarefree_part()]


@lru_cache(None)
def sqrt_in_field(r):
    if not r.is_square():
        return None
    s = r.sqrt()
    assert s.parent() == r.parent() and s*s == r
    return s


def kernels(edges, fixed, counts, degree):
    """Each edge gives two systems of rational rows for the two possible signs."""
    counts['classes'] += 1
    for extra in product((0, 1), repeat=len(edges)-fixed):
        signs = (0,)*fixed + extra
        rows = [r for pair, bit in zip(edges, signs, strict=True) for r in pair[bit]]
        V = matrix(QQ, rows).right_kernel().basis_matrix()
        counts[V.nrows()] += 1
        if V.nrows():
            # For QR10 use a basis integral at the two test primes.
            if degree == 8 and gcd(V.denominator(), 11*29) != 1:
                U = V.row_space().intersection(ZZ**V.ncols()).basis_matrix()
                assert U.row_space().change_ring(QQ) == V.row_space()
                V = U
            yield V


def relation(left, right, root):
    """right = +/- root * left, expanded over the rationals."""
    rows = []
    for s in (1, -1):
        row = right-s*root*left
        rows.append([[c[k] for c in row] for k in range(root.parent().degree())])
    return rows


def polynomial(coeffs, variable):
    return variable.parent()(list(coeffs))


def parameter_vector(V, base=QQ):
    Z = PolynomialRing(base, V.nrows(), 'z')
    t = PolynomialRing(Z, 't').gen()
    return t, vector(Z, Z.gens())*V.change_ring(Z)


def consistency(delta, degree):
    """The third pure fibre agrees at the eight old points. Keep the last equation."""
    c = delta[8]
    assert degree in (6, 8) and delta == polynomial(D.monic(), delta.parent().gen())*c
    return c


def rational_labels(labels, at, factors, pair, counts, degree=6):
    """Three pure rational fibres. Use two tree edges to fix their relative signs."""
    pure = [i for i in range(4) if i not in pair]
    sizes = [degree//2+1-f.degree()//2 if i in pure else 0 for i, f in enumerate(factors)]
    start = [sum(sizes[:i]) for i in range(4)]

    def evaluation(i, t):
        v = vector(t.parent(), sum(sizes))
        for k in range(sizes[i]):
            v[start[i]+k] = t**k
        return v

    edges = []
    for i, t in zip(at, OLD):
        h, *rest = [k for k in pure if k != i]
        for k in rest:
            r = QQ(value(labels, k, i)/value(labels, h, i))*factors[h](t)/factors[k](t)
            edges.append((h, k, t, r))
    assert len({(h, k) for h, k, _, _ in edges}) >= 2

    def choose(pos, c, tree, extra):
        if pos == len(edges):
            assert len(tree) == 2 and len(c) == 3
            for V in kernels(tree+extra, 2, counts, degree):
                X, z = parameter_vector(V)
                H = {}
                for i in pure:
                    u = polynomial(z[start[i]:start[i]+sizes[i]], X)
                    H[i] = c[i]*polynomial(factors[i], X)*u**2
                h, k, l = pure
                Q = H[h] if not h else (H[k]-H[h])*(1/(labels[h]-labels[k]))
                P = H[k]+labels[k]*Q
                yield P, Q, consistency(H[l]-P+labels[l]*Q, degree)
            return
        h, k, t, r = edges[pos]
        if h not in c:
            assert k in c
            h, k, r = k, h, 1/r
        left, right = evaluation(h, t), evaluation(k, t)
        if k not in c:
            for d in classes(r):
                edge = relation(left, right, sqrt_in_field(r/d))
                yield from choose(pos+1, {**c, k:c[h]*d}, tree+[edge], extra)
        else:
            s = sqrt_in_field(r*c[h]/c[k])
            if s is not None:
                yield from choose(pos+1, c, tree, extra+[relation(left, right, s)])

    yield from choose(0, {edges[0][0]:QQ(1)}, [], [])


def parts(H):
    """Separate the two rational components of a form with coefficients in K[z]."""
    Z = PolynomialRing(QQ, H.base_ring().ngens(), 'z')
    T = PolynomialRing(Z, 't')
    return [T([Z({m:c[j] for m, c in g.dict().items()}) for g in H]) for j in (0, 1)]


def conjugate_fibres(labels, at, factors, pair, counts, degree=6):
    """New pair at one rational label of E_6. The other rational fibre is pure."""
    h = 1-pair[0]
    assert pair[0] == pair[1] and h in (0, 1)
    assert factors[2].degree() == factors[3].degree() == 2
    n = degree//2+1-factors[h].degree()//2
    m = degree//2
    roots = factors[3].roots(multiplicities=False)
    assert len(roots) == 2
    t = roots[0]
    c = value(labels, 2, 3)/value(labels, h, 3)*factors[h](t)/factors[2](t)
    scales = {h:K(1), 2:c, 3:c.conjugate()}

    def constraint(j, k, i, t):
        B = t.parent()
        def coefficient(a):
            return a[0]+wM*a[1] if B == M else a
        def weight(l):
            f = sum(coefficient(K(b))*t**m for m, b in enumerate(factors[l]))
            return coefficient(value(labels, l, i)/scales[l])/f
        def ev(l):
            row = vector(B, n+2*m)
            if l == h:
                for k in range(n):
                    row[k] = t**k
            else:
                for k in range(m):
                    row[n+k] = t**k
                    row[n+m+k] = (1 if l == 2 else -1)*coefficient(w)*t**k
            return row
        s = sqrt_in_field(weight(k)/weight(j))
        if s is not None:
            return relation(ev(j), ev(k), s)

    edges = [constraint(h, 2, 3, t) for t in roots]
    for i, t in zip(at[1:], OLD[1:]):
        if i == h:
            edges.append(constraint(2, 3, i, t))
        elif i < 2:
            edges.extend(constraint(h, 2, i, u) for u in (t, t.conjugate()))
    edges.append(constraint(2, 3, 0, vM/3) if h == 0 else constraint(h, 2, 0, vM/3))
    if None in edges:
        return
    for V in kernels(edges, 1, counts, degree):
        X, z = parameter_vector(V, K)
        v = polynomial(z[:n], X)
        y = polynomial(z[n:n+m], X)+w*polynomial(z[n+m:], X)
        H = c*polynomial(factors[2], X)*y*y
        H0, H1 = parts(H)
        Q = -H1*QQ(1/labels[2][1])
        P = H0+QQ(labels[2][0])*Q
        delta = (P if h else Q)-parts(polynomial(factors[h], X)*v*v)[0]
        yield P, Q, consistency(delta, degree)


def bezout_minors(H):
    """3-by-3 minors of the Bezout matrix of the two binary quintic partials."""
    g = H.derivative()
    f = 5*H-H.parent().gen()*g
    B = matrix(H.base_ring(), 4, 4)
    for i in range(5):
        for j in range(i):
            for r in range(i-j):
                B[i-1-r, j+r] += f[i]*g[j]-f[j]*g[i]
    return B.minors(3)


def plane_test(H, Q, counts):
    Z = Q.base_ring()
    eq = [Z({m:c[j] for m, c in g.dict().items()})
          for g in bezout_minors(H) for j in (0, 1)]
    common = gcd(eq)
    if common != 1:
        assert common == Z.gen(0)**2 and all(not c % common for c in Q)
        eq = [f//common for f in eq]
        counts['removed'] += 1
    assert all(f.is_homogeneous() for f in eq)
    F = GF(11)
    tests = [(f*f.denominator()).change_ring(F) for f in eq if f]
    points = [(1, s, t) for s in F for t in F]+[(0, 1, t) for t in F]+[(0, 0, 1)]
    assert len(points) == 133 and all(any(f(*p) for f in tests) for p in points)
    counts['planes'] += 1


def separate_labels(labels, at, factors, pair, counts, degree=6):
    """One new root at each nonrational label of E_6. Only P and Q are pure."""
    assert pair == (2, 3) and labels[1] == 0
    n, m = (degree//2+1-f.degree()//2 for f in factors[:2])
    roots = factors[2].roots(multiplicities=False)
    assert len(roots) == factors[2].degree() in (1, 3)
    ratios = [labels[2]*factors[0](t)/factors[1](t) for t in roots]
    for c in classes(ratios[0]):
        edges = []
        for t, r in zip(roots, ratios, strict=True):
            s = sqrt_in_field(r/c)
            if s is None:
                break
            left = vector(K, [t**i for i in range(n)]+[0]*m)
            right = vector(K, [0]*n+[t**i for i in range(m)])
            edges.append(relation(left, right, s))
        else:
            for V in kernels(edges, 1, counts, degree):
                X, z = parameter_vector(V, K)
                P = c*polynomial(factors[1], X)*polynomial(z[n:], X)**2
                Q = polynomial(factors[0], X)*polynomial(z[:n], X)**2
                H, rem = (P-labels[2]*Q).quo_rem(polynomial(factors[2], X))
                assert not rem
                P, Q = parts(P)[0], parts(Q)[0]
                if degree == 8 or V.nrows() == 1:
                    yield P, Q, P.base_ring().zero()
                else:
                    assert V.nrows() == 3 and len(roots) == 1 and H.degree() <= 5
                    plane_test(H, Q, counts)


def sylvester(P, Q):
    """Resultant for two binary sextics, even if a leading coefficient vanishes."""
    return matrix(P.base_ring(), 12, 12, lambda i, j:
                  (P if i < 6 else Q)[j-i%6] if 0 <= j-i%6 <= 6 else 0).det()


def branch_count(P, Q, j):
    if max(P.degree(), Q.degree()) != 6 or P.gcd(Q).degree():
        return 0
    h = P*Q*(P**2+CUBICS[j][2]*P*Q+CUBICS[j][1]*Q**2)
    return odd_count(h)


def odd_count(h):
    assert h
    odd = prod([a for a, e in h.factor() if e % 2], R.one())
    assert not odd % D.monic()
    return odd.degree()+odd.degree() % 2


def twelve_branch_controls():
    # The LT4 quartic and its two transforms occur in the relaxed systems.
    B = -(33*x*x+7)*(119*x*x+33)
    P = -32*(5*x*x+3)*B
    Q = (3*x*x+1)*(13*x*x-5)**2
    V = 256*(13*x*x-5)*(2679*x**4+1986*x*x+391)
    assert P*Q*(P**2+224*P*Q+16384*Q**2) == D*B*V**2
    assert branch_count(P, Q, 6) == 12
    ans = {P/Q}
    for t in (x, -x):
        u = (t-1)/(3*t+1)
        assert D(u)*(3*t+1)**8 == 256*D
        ans.add(P(u)/Q(u))
    assert len(ans) == 3
    return ans


def controls():
    assert sylvester(x**6, R(1)) and not sylvester(x**5, R(1))
    assert not sylvester(x**6, x)
    assert all(not any(bezout_minors(f)) for f in
               [(x+3)*(x*x+1)**2, (x+3)*x**2, (x-1)**5])
    assert any(bezout_minors(x**5-x+1))
    assert classes(A(1)) == [1, -3] and classes(K(-1)) == [-1, 15]
    assert not classes(1+w*2)
    # A branch at infinity contributes to the binary odd part.
    assert odd_count(D*x) == 10 and odd_count(D*(x*x+1)**2) == 8


def main():
    controls()
    near = twelve_branch_controls()
    # systems, scalar choices, dimensions 0..3, isolated outcomes 0/8/12/14,
    # planes tested at 11, planes with discarded common factor
    expected = {
        (0, False):(210, 126, 534, 120, 66, 0, 0, 0, 0, 120, 0, 0),
        (1, False):(210, 126, 537, 120, 63, 0, 0, 0, 0, 120, 0, 0),
        (2, False):(210, 114, 393, 129, 54, 0, 0, 14, 0, 115, 0, 0),
        (6, False):(48, 15, 72, 90, 0, 6, 30, 12, 3, 45, 0, 0),
        (6, True):(32, 64, 0, 64, 0, 48, 0, 0, 0, 64, 48, 12),
    }
    for (j, separate), want in expected.items():
        counts = Counter()
        solver = separate_labels if separate else conjugate_fibres if j == 6 else rational_labels
        for args in assignments(j):
            pair = args[-1]
            if j < 6:
                assert pair[0] == pair[1]
            if (pair[0] != pair[1]) != separate:
                continue
            counts['systems'] += 1
            for P, Q, c in solver(*args, counts):
                assert not c
                assert max(P.degree(), Q.degree()) <= 6
                dim = P.base_ring().ngens()
                if dim > 1:
                    assert not separate and dim in (2, 3) and not sylvester(P, Q)
                    counts['singular'] += 1
                    continue
                p, q = (R([c(1) for c in f]) for f in (P, Q))
                number = branch_count(p, q, j)
                assert number in (0, 8, 12, 14)
                if number == 12:
                    assert j == 6 and p/q in near
                    near.remove(p/q)
                counts['branches', number] += 1
        keys = ['systems', 'classes', 0, 1, 2, 3]
        keys += [('branches', k) for k in (0, 8, 12, 14)]+['planes', 'removed']
        row = tuple(counts[k] for k in keys)
        assert row == want, (row, want)
        assert counts['singular']+counts['planes'] == counts[2]+counts[3]
        assert sum(row[6:10]) == counts[1]
        print(j, "separate" if separate else "together", row)
    assert not near
    print("QR8: no degree-six map")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
