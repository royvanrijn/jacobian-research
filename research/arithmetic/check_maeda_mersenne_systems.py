"""Simultaneous level-one Hecke systems. CPython 3.12.3, python-flint 0.9.0."""
from collections import Counter, defaultdict

from flint import fmpq, fmpz, nmod_mat, nmod_poly

from check_buzzard_fields import require
from check_maeda_intermediate import factors
from check_maeda_mersenne_traces import dimension, eisenstein

P = 2039
J = (2, 3, 5, 7)


def series(p, limit):
    a, b = [nmod_poly([v % p for v in eisenstein(limit, e, c)], p)
            for e, c in ((3, 240), (5, -504))]
    n = limit+1
    cube = a.pow_trunc(3, n)
    ratio = ((cube-b.mul_low(b, n))/1728).mul_low(cube.inverse_series_trunc(n), n)
    return a, b, ratio


def basis(data, k, n):
    a, b, ratio = data
    e = k//2 % 2
    g = a.pow_trunc((k-6*e)//4, n)
    if e:
        g = g.mul_low(b, n)
    for j in range(1, dimension(k)+1):
        g = g.mul_low(ratio, n)
        require(g[j] == 1 and not any(g[i] for i in range(j)), "triangular basis")
        yield g


def matrices(p, data, k, primes):
    """Row action on the first d coefficients, including the zero space."""
    d = dimension(k)
    if not d:
        return [nmod_mat(0, 0, p) for _ in primes]
    n = max(primes)*d+1
    base, images = [], [[] for _ in primes]
    for g in basis(data, k, n):
        row = list(map(int, g.coeffs()))
        row += [0]*(n-len(row))
        base.append(row[1:d+1])
        for ell, rows in zip(primes, images):
            y = row[ell:ell*d+1:ell]
            for i in range(ell, d+1, ell):
                y[i-1] = (y[i-1]+pow(ell, k-1, p)*row[i//ell]) % p
            rows.append(y)
    inv = nmod_mat(base, p).inv()
    return [inv*nmod_mat(rows, p) for rows in images]


def check_step(p, mats, k, t):
    """Compare det(X - T2 - t*T3) directly with the twisted product."""
    def pencil(u, i):
        a, b, _ = mats[u]
        return (pow(2, i, p)*a + (t*pow(3, i, p) % p)*b).charpoly()

    a, r = k-p-1, (k-2) % (p-1)
    g = pencil(a, 1)*pencil(r+2, 0)*pencil(p+1-r, r)
    if r and a > 2:
        c = 2+pow(2, r, p)+t*(3+pow(3, r, p))
        g *= nmod_poly([(-c) % p, 1], p)
    require(pencil(k, 0) == g, "joint recurrence")
    # After removing zero T_p values the ordinary characteristic polynomial
    # already occurs at the smallest representative of the weight class.
    def ordinary(u):
        f = mats[u][2].charpoly()
        return f.right_shift(next(i for i, c in enumerate(f.coeffs()) if c))
    require(ordinary(k) == ordinary(4+(k-4) % (p-1)), "ordinary part")


def controls():
    for p in (5, 7, 11, 13, 17, 29):
        limit = 12*p-2
        data = series(p, p*(limit//12))
        mats = {k: matrices(p, data, k, (2, 3, p)) for k in range(2, limit+1, 2)}
        require((int(mats[12][0][0, 0]), int(mats[12][1][0, 0])) ==
                (-24 % p, 252 % p), "Delta")
        for k in range(p+3, limit+1, 2):
            for t in range(dimension(k)+1):
                check_step(p, mats, k, t)
        if dimension(p+3):
            mats[p+3][0] = mats[p+3][0]+mats[p+3][0]**0
            try:
                check_step(p, mats, p+3, 0)
            except ArithmeticError:
                continue
            raise ArithmeticError("accepted corrupt boundary matrix")


def cyclic_coordinates(a, ops):
    """Recover every operator as a polynomial in a by its first column."""
    d = a.nrows()
    v = nmod_mat(d, 1, [1]+[0]*(d-1), P)
    cols = []
    for _ in range(d):
        cols.append(v.entries())
        v = a*v
    c = nmod_mat(cols, P).transpose()
    require(c.rank() == d and all(a*b == b*a for b in ops), "cyclic and commuting")
    rhs = nmod_mat([[b[i, 0] for b in ops] for i in range(d)], P)
    sol = c.solve(rhs)
    require(c*sol == rhs, "operator polynomials")
    return [nmod_poly(list(map(int, v)), P) for v in sol.transpose().tolist()]


def canonical(h, z):
    """Use the first coordinate generating F_p[X]/h as the parameter."""
    x = nmod_poly([0, 1], P)
    if z[0] == x % h:
        return 0, h, z
    n = h.degree()
    for j in (0, 1):
        t = nmod_poly([1], P)
        cols = []
        for _ in range(n):
            cols.append([int(t[s]) for s in range(n)])
            t = t*z[j] % h
        c = nmod_mat(cols, P).transpose()
        if c.rank() < n:
            continue
        rhs = nmod_mat([[int(a[s]) for a in [-t]+z] for s in range(n)], P)
        sol = c.solve(rhs)
        f, *w = [nmod_poly(list(map(int, v)), P) for v in sol.transpose().tolist()]
        f += x**n
        require(c*sol == rhs and (not j or (w[0].degree() <= 0 and n == 2)),
                "change of generator")
        return j, f, w
    raise ArithmeticError("expected a generator in the first two coordinates")


def seed(k, ops):
    a = ops[0]
    if k in (132, 1020, 2040):
        a = a+ops[1]
    if k == 1530:
        a = a+ops[2]
    z = cyclic_coordinates(a, ops)
    product = nmod_poly([1], P)
    for h, e in factors(a.charpoly(), P):
        j, g, w = canonical(h, [b % h for b in z])
        require(e == 1 or (k == 1980 and e == 2 and g == nmod_poly([1540, 1], P)),
                "unexpected joint repetition")
        if j:
            require(k == 2040 and tuple(map(int, g.coeffs())) ==
                    {1232: (1232, 1234, 1), 806: (806, 808, 1)}[int(w[0][0])],
                    "degree drop")
            product *= (nmod_poly([0, 1], P)-w[0])**(2*e)
        else:
            product *= g**e
        yield j, g, w, e
    require(product == ops[0].charpoly(), "T2 projection")


def twist(j, g, w, i):
    scales = [pow(ell, i, P) for ell in J]
    r = scales[j]

    def scale(u, y):
        return tuple(int(c)*y*pow(r, -s, P) % P for s, c in enumerate(u.coeffs()))

    return (j, scale(g, pow(r, g.degree(), P)), *(scale(u, y) for u, y in zip(w, scales)))


def linear(w):
    return (0, ((-w[0]) % P, 1), *((x,) if x else () for x in w))


def project(key, t):
    if t == 1 and key[0] == 1:
        return linear([key[2][0]])
    return key[:2+t]


def degree(key):
    return len(key[1])-1


def self_twists(t7):
    """The entire left kernel has zero coefficients at nonsquares."""
    v, r = t7.transpose().nullspace()
    require(r == 22 and 85-t7.rank() == r and t7.transpose()*v == 0*v, "seven kernel")
    limit = (1020+1020*(P+1))//12
    fs = list(basis(series(P, limit), 1020, limit+1))
    b = nmod_mat([[f[i] for i in range(1, 86)] for f in fs], P)
    u = v.transpose()*b.inv()
    require(nmod_mat(u.tolist()[:r], P).rank() == r, "kernel basis")
    indices = [i for i in range(1, limit+1) if pow(i, 1019, P) == P-1]
    require(limit == 173485 and len(indices) == 86682, "theta comparison bound")
    for i in range(r):
        f = sum((int(u[i, j])*g for j, g in enumerate(fs)), nmod_poly([], P))
        require(all(f[j] == 0 for j in indices), "quadratic self twist")
    print("weight 1020 kernel", r, "through q degree", limit)


def coincidences(obs):
    """Check all identifications, including the two Eisenstein overlaps."""
    bern = fmpq.bernoulli(1300)
    require(bern.numerator % P == 0 and bern.denominator % P != 0, "Bernoulli")
    shared = Counter()
    for key, sources in obs.items():
        if len(sources) == 1:
            continue
        if sources[0][0] == 0:
            i, j = [a for k, a, e in sources]
            require((i+j-1) % (P-1) == 0, "symmetric pair")
        elif sources[0][0] == 1020:
            require(sources == [(1020, 0, 2), (1020, 1019, 2)] and not key[-1],
                    "self twist overlap")
            shared[1020] += degree(key)
        else:
            k, t, e = sources[0]
            require(k == 1300 and e == 2 and degree(key) == 1 and
                    sorted(sources[1:]) == sorted((0, (i+t) % (P-1), 1)
                                                  for i in (-649, 650)),
                    "Eisenstein overlap")
            shared[1300] += 1
    require(shared == {1020: 22, 1300: 2}, "all overlaps")


def transitivity():
    for p, shape in ((103, [1, 6]), (809, [1, 1, 5])):
        require(fmpz(p).is_prime(), "auxiliary prime")
        a, b = matrices(p, series(p, 21), 94, (2, 3))
        raw = factors(a.charpoly(), p)
        require(sorted(h.degree() for h, e in raw for _ in range(e)) == shape, "T2 cuts")
        if p == 809:
            require((nmod_poly([38, 1], p), 2) in raw, "linear collision")
            joint = factors((a+b).charpoly(), p)
            require(sorted(h.degree() for h, e in joint if e == 1) == [2, 5] and
                    (nmod_poly([708, 279, 1], p), 1) in joint, "joint cuts")
    print("weight 94 at 103 and 809: (1,6) versus (2,5)")


def audit():
    require(fmpz(P).is_prime(), "prime")
    data = series(P, max(J)*((P+1)//12))
    obs, counts = defaultdict(list), {}
    for k in range(2, P+2, 2):
        counts[k] = Counter()
        if not dimension(k):
            continue
        ops = matrices(P, data, k, J)
        if k == 1020:
            self_twists(ops[-1])
        for j, g, w, e in seed(k, ops):
            counts[k][g.degree()] += e
            for t in (0, 1019):
                key = twist(j, g, w, t-(k-2)//2)
                obs[key].append((k, t, e*(1 if k == 2040 else 2)))
    for i in range(P-1):
        if i % 1019 != 0:
            w = [(pow(ell, i, P)+pow(ell, 1-i, P)) % P for ell in J]
            obs[linear(w)].append((0, i, 1))
    coincidences(obs)
    expected = [(4952, 86246, 21554), (5392, 86696, 21550),
                (5395, 86699, 21550), (10777, 173375, 21550)]
    for t, target in enumerate(expected, 1):
        fibres, copies = Counter(), Counter()
        for key, sources in obs.items():
            y = project(key, t)
            ratio = degree(key)//degree(y)
            fibres[y] += ratio
            copies[degree(y)] += ratio*sum(e for k, i, e in sources)
        row = len(fibres), sum(map(degree, fibres)), sum(copies.values())
        mass = sum(n*e for n, e in copies.items())
        require(row == target and mass == 346460, "projection counts")
        print(J[:t], row, "even copies", sum(e for n, e in copies.items() if not n % 2))
        if t == 1:
            hist = Counter()
            for y, m in fibres.items():
                hist[m] += degree(y)
            require(hist == {2: 85888, 3: 1, 4: 283, 5: 3, 6: 61, 8: 9, 11: 1},
                    "geometric fibres")
            print("T2 fibre histogram", sorted(hist.items()))
        if t == 4:
            require(sum(e for n, e in copies.items() if not n % 2) == 8350, "parity")

    def total(k):
        cycles, tail = divmod(k-4, (P*P-1)//2)
        u, value = tail+4, 10775*cycles
        while u >= P+3:
            r = (u-2) % (P-1)
            value += sum(counts[r+2].values())+sum(counts[P+1-r].values())
            value += int(r != 0 and u > P+3)
            u -= P+1
        return value+sum(counts[u].values())

    for m, target in ((19, 32589), (23, 521513), (29, 33393726)):
        require(total(12*(2**m-1)+10) == target, "initial exponents")
        print("m =", m, "joint count", target)


if __name__ == "__main__":
    controls()
    transitivity()
    audit()
