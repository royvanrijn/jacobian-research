"""Finite integer checks of the local counting identities. Python 3, no imports outside stdlib."""
from functools import cache
from itertools import combinations
from math import gcd, lcm, prod


@cache
def factors(n):
    assert n > 0
    p, fs = 2, []
    while p*p <= n:
        e = 0
        while n % p == 0:
            e += 1
            n //= p
        if e:
            fs.append((p, e))
        p += 1
    if n > 1:
        fs.append((n, 1))
    return tuple(fs)


def rad(n):
    return prod(p for p, _ in factors(n))


def triples(cap):
    return [(a, w-a, w) for w in range(2, cap+1)
            for a in range(1, w) if gcd(a, w) == 1]


@cache
def data(row):
    # Recover the least common square and the cube parts directly.
    d = prod(p for p, e in factors(prod(row)) if e == 1)
    W = J = 1
    for q in row:
        y = prod(p for p, e in factors(d*d*q) if e % 2)
        W *= y
        assert d*d*q % y**3 == 0
        r = prod(p**((e-3)//2 if e % 2 and e >= 3 else e//2)
                 for p, e in factors(q))
        J *= y*r
    L = rad(prod(row))
    assert J % L == 0 and J**2 * W == d*d*prod(row)
    return L, J//L


def check_pair(x, y):
    L, J = data(x)
    R, K = data(y)
    g = [gcd(a, b) for a, b in zip(x, y)]
    G = prod(g)
    delta = abs(x[0]*y[2] - x[2]*y[0])
    assert delta > 0 and delta % G == 0
    assert G <= rad(G)**3 * J*K
    for k in range(3):
        H, U, ratios = 1, 1, []
        for i in range(3):
            if k == i:
                continue
            a, b = x[i]*y[k], y[i]*x[k]
            assert abs(a-b) == delta and gcd(a, b) == g[i]*g[k]
            a, b = a//gcd(a, b), b//gcd(a, b)
            H *= max(a, b)
            U = lcm(U, rad(a), rad(b), rad(abs(a-b)))
            ratios.append((a, b))
        assert H*G*g[k] == prod(max(x[i]*y[k], y[i]*x[k]) for i in range(3) if i != k)
        assert (L*R//rad(G)*(delta//G)) % U == 0
        (a, b), (c, d) = ratios
        assert a*d != b*c
        if k == 2:
            # z' = (1-t)/(s-t), z = s z'
            assert (d-c)*b*y[2] == (a*d-b*c)*y[0]
            assert (d-c)*a*x[2] == (a*d-b*c)*x[0]
    return G > rad(G)**3


def check_cluster(rows):
    # gcd of minors, with the three corner contributions divided out.
    m = gcd(*(abs(x[0]*y[2]-y[0]*x[2]) for x, y in combinations(rows, 2)))
    corners = prod(gcd(*column) for column in zip(*rows))
    assert m and m % corners == 0
    E = m//corners
    L = lcm(*(data(x)[0] for x in rows))
    assert (L*E) % lcm(L, rad(m)) == 0
    # Compute the local contact again in an affine chart. Choose a
    # coordinate unit in every row, then a parameter vanishing at the mark.
    for p, v in factors(m):
        den = next(i for i in range(3) if all(x[i] % p for x in rows))
        num = next((i for i in range(3) if all(x[i] % p == 0 for x in rows)),
                   (den+1) % 3)
        assert num != den
        t = [x[num]*pow(x[den], -1, p**(v+1)) % p**(v+1) for x in rows]
        scale = gcd(p**v, *t)
        assert all(ti % scale == 0 for ti in t)
        contact = gcd(p**(v+1), *((ti-t[0])//scale for ti in t[1:]))
        assert contact == gcd(E, p**(v+1))
    return corners > 1, gcd(E, L) > 1, L % rad(E) != 0


def mapped(row, n):
    a, b, c = row
    A, C = (n+1)**(n+1)*a**n*b, n**n*c**(n+1)
    ell = abs(a-n*b)
    assert ell and 0 < A < C and (C-A) % ell**2 == 0
    T = (C-A)//ell
    g = gcd(A, C)
    assert (n*(n+1))**(n+1) % g == 0
    return (A//g, (C-A)//g, C//g), ell, T, rad(T)


def residual(x, y):
    delta = abs(x[0]*y[2] - y[0]*x[2])
    G = prod(gcd(a, b) for a, b in zip(x, y))
    assert delta and delta % G == 0
    return delta//G


def check_vertices(cap=48):
    # Use the valuation-one factors of each reduced row to group least entries.
    bins = {}
    count = forced = extra = 0
    for row in triples(cap):
        d = tuple(prod(p for p, e in factors(q) if e == 1) for q in row)
        for k in range(3):
            bins.setdefault((k, row[k]*prod(d)**2, d), []).append(row)
    for (k, target, d), rows in bins.items():
        i, j = (k+1)%3, (k+2)%3
        F = d[i]*d[j]
        for x, y in combinations(rows, 2):
            count += 1
            L, J = data(x)
            R, K = data(y)
            gap = abs(x[i]-y[i])
            assert gap == abs(x[j]-y[j]) and gap % F == 0
            m = gap//F
            E = residual(x, y)
            assert m % E == 0
            h = m//E
            assert F*h == gcd(x[i], y[i])*gcd(x[j], y[j])
            assert rad(target) == F*rad(x[k])
            assert gcd(L, R) % (rad(target)*rad(h)) == 0
            assert h <= rad(h)**3 * J*K
            forced += F > 1
            extra += h > 1
    assert min(count, forced, extra) > 0
    print("vertex pairs, nontrivial forced divisor, extra gcd:", count, forced, extra)


def check_maps(cap=20):
    maps = range(2, 8)
    points = {x: [mapped(x, n) for n in maps] for x in triples(cap) if x[0] <= x[1]}
    count = colored = repeated = 0
    absorbed = essential = fresh_power = 0
    for x, y in combinations(points, 2):
        divisors, common = [], []
        E = residual(x, y)
        old = data(x)[0]*data(y)[0]
        fresh = prod(p for p, _ in factors(E) if old % p)
        fresh_power += any(old % p and v > 1 for p, v in factors(E))
        delta = abs(x[0]*y[1]-y[0]*x[1])
        for n, (p, e, T, R), (q, f, U, S) in zip(maps, points[x], points[y]):
            count += 1
            g, d = gcd(p[1], q[1]), gcd(e, f)
            assert T*U*d % (g*lcm(R, S)) == 0 and delta % d == 0
            repeated += g*lcm(R, S) > T*U
            # E can disappear at new middle-letter roots. Isolate that loss.
            En = residual(p, q)
            h = gcd(delta, g)
            common.append(h)
            loss = E//gcd(E, En)
            C = (n**n*(n+1)**(n+1))**2
            assert (C*h) % loss == 0
            assert (C*h) % d == 0
            common_part = gcd(E, En)
            assert E//fresh <= loss * (common_part//gcd(fresh, common_part))
            absorbed += loss > 1
            essential += C % loss != 0
            for j, dj in zip(maps, divisors):
                assert (n-j) % gcd(d, dj) == 0
            divisors.append(d)
            assert (x[0]*y[2]-y[0]*x[2])*(p[0]*q[2]-q[0]*p[2]) > 0
            s, t = p[0]*q[1], q[0]*p[1]
            r, w = p[2]*q[1], q[2]*p[1]
            assert abs(s-t) == abs(r-w)
            s, t = s//gcd(s, t), t//gcd(s, t)
            r, w = r//gcd(r, w), w//gcd(r, w)
            if all(gcd(pi, qj) == 1 for i, pi in enumerate(p) for j, qj in enumerate(q) if i != j):
                colored += 1
                chain = (-t*w, (t-s)*w, s*(w-r), s*r)
                assert gcd(*chain) == gcd(s, w) == 1
                assert max(map(abs, chain)) == max(s, t)*max(r, w)
        assert delta*prod(gcd(a, b) for a, b in combinations(divisors, 2)) % prod(divisors) == 0
        assert (delta**2*prod(gcd(*a) for a in combinations(common, 3))) % prod(common) == 0
    assert repeated and colored and absorbed and essential and fresh_power
    print("fresh powers in original pairs, losses, losses beyond constants:",
          fresh_power, absorbed, essential)
    print("map comparisons, double-root cost needed, role-compatible:", count, repeated, colored)


def check_crossed(cap=40):
    """Compare support and height via the signed, reduced rational maps."""
    signed = cancellation = large = opposite = label_matches = 0
    for T in range(2, cap+1):
        choices = [z for z in range(-cap, cap+1) if z and gcd(z, T) == 1]
        for U in choices:
            for V in choices:
                if gcd(U, V) != 1 or U == -V or T == -V:
                    continue
                B, C, F = T-U, T-V, U+V
                g = gcd(B, F)
                assert gcd(T*F, B*V) == g and (T+V) % g == 0
                assert T*T-V*V == C*(T+V)
                assert T*F-B*V == U*(T+V)
                # Independent reductions, including negative denominators.
                height, support = 1, 1
                for a, b in ((T*T, V*V), (T*F, B*V)):
                    a, b = a//gcd(a, b), b//gcd(a, b)
                    assert a*b*(a-b)
                    height *= max(abs(a), abs(b))
                    support = lcm(support, rad(abs(a)), rad(abs(b)), rad(abs(a-b)))
                assert height*g == max(T, abs(V))**2*max(abs(T*F), abs(B*V))
                old = lcm(*(rad(abs(n)) for n in (T, U, B, V, C)))
                six = lcm(old, rad(abs(F)))
                assert (six*(abs(T+V)//g)) % support == 0
                # Recover x from y and the signed second ratio.
                p, q = T*F//g, B*V//g
                assert p*V+q*T and U*(p*V+q*T) == T*V*(p-q)
                signed += 1
                cancellation += g > 1
                opposite += U*V < 0
                if U != V:
                    # Second chart and one extra polynomial mark, f(z)=z^2.
                    g0 = gcd(B, C)
                    assert (U-V) % g0 == 0 and gcd(B*V, C*U) == g0
                    a, b = B*V//g0, C*U//g0
                    assert a-b == T*((V-U)//g0)
                    assert U*(b-a) and V*U*(b-a) == T*(b*V-a*U)
                    support2 = lcm(rad(abs(U)), rad(abs(V)), rad(abs(U-V)),
                                   rad(abs(U+V)), rad(abs(a)), rad(abs(b)), rad(abs(a-b)))
                    assert (six*(abs(U-V)//g0)) % support2 == 0
                if min(U, V, B, C) <= 0:
                    continue
                assert height*g == T**3*F
                large += F > T
                letters = (U, C, B, V, T, F)
                labels = [prod(p for p, e in factors(n) if e == 1) for n in letters]
                if labels[::2] != labels[1::2]:
                    continue
                label_matches += 1
                d = prod(labels[::2])
                cubes = prod(prod(p for p, e in factors(n) if e >= 3 and e % 2)
                             for n in letters)
                assert six**2*cubes <= prod(letters)
                assert all(all(e >= 2 for p, e in factors(d*d*n)) for n in letters)
    T, U, V = 209**2, 47**2, 2*60**2
    B, C, F = T-U, T-V, U+V
    assert (B, C, F) == (2*144**2, 191**2, 97**2) and U != C
    assert gcd(U, V) == gcd(U, T) == gcd(V, T) == 1
    letters = (U, C, B, V, T, F)
    assert all(e >= 2 for n in letters for _, e in factors(n))
    six = lcm(*(rad(n) for n in letters))
    cubes = prod(prod(p for p, e in factors(n) if e % 2) for n in letters)
    assert six**2*cubes <= prod(letters)
    counts = signed, cancellation, opposite, large, label_matches
    assert min(counts) > 0
    print("crossed cases, g>1, opposite signs, positive F>T, matched labels:", *counts)


def check_one_primitive(cap=2000):
    # Build square-full terms from their exact prime valuations.
    sf = {n: prod(p for p, e in factors(n) if e % 2)
          for n in range(1, 2*cap+1) if all(e >= 2 for p, e in factors(n))}
    count = shared = common = both = 0
    for T in sf:
        if T > cap:
            break
        terms = [v for v in sf if T-v in sf]
        for V in terms:
            if gcd(T, V) != 1:
                continue
            for U in terms:
                B, C, F = T-U, T-V, U+V
                if F not in sf:
                    continue
                l, j = gcd(T, U), gcd(V, U)
                g = gcd(B//l, F//j)
                assert gcd(T*F, B*V) == l*j*g and (T+V) % g == U % (l*j) == 0
                letters = T, U, B, V, C, F
                R = lcm(*(rad(n) for n in letters))
                assert (l*j*R)**6*prod(sf[n] for n in letters) <= prod(letters)**3
                count += 1
                shared += l > 1
                common += j > 1
                both += min(l, j) > 1
    assert min(count, shared, common, both) > 0
    print("one primitive, first nonprimitive, crossed nonprimitive, both:",
          count, shared, common, both)


def check_squared_rows(cap=72):
    count = content = missing = nontrivial = 0
    for t in range(3, cap+1):
        for v, u in combinations(range(1, t), 2):
            if gcd(t, u, v) != 1:
                continue
            l, k, j = gcd(t, u), gcd(t, v), gcd(u, v)
            g = l*k*j
            p, q, s = t*t-u*u, u*u-v*v, t*t-v*v
            d = gcd(p, q)
            a, b, c = p//d, q//d, s//d
            x, y, z = v*v*p, t*t*q, u*u*s
            assert gcd(x, y, z) == d*g*g
            x, y, z = x//(d*g*g), y//(d*g*g), z//(d*g*g)
            assert a+b == c and x+y == z and a*z > c*x
            delta = a*z-c*x
            G = gcd(a, x)*gcd(b, y)*gcd(c, z)
            assert delta == G*d and G*d**3*g*g == p*q*s
            assert delta*t*t == a*y*s
            assert x*c*u*u == a*z*v*v and b*z*t*t == y*c*u*u
            old = lcm(*(rad(n) for n in (t, u, v, t-u, t-v, u+v)))
            aux = (t+u)*(t+v)*(u-v)
            support = lcm(*(rad(n) for n in (a, b, c, x, y, z)))
            extra = rad(d)//gcd(rad(d), support)
            assert aux % g == 0 and gcd(g, d) == 1
            assert d*support*extra*g <= 2*aux*old
            assert 4*u*u*s >= aux*(u+v)
            count += 1
            content += d > 1
            missing += d*d*support*g > 2*aux*old
            nontrivial += min(l, k, j) > 1
    assert min(count, content, missing, nontrivial) > 0
    print("squared rows, D>1, raw height loss, all gcds>1:",
          count, content, missing, nontrivial)


def check_scaled(cap=2500):
    sf = {n for n in range(1, 2*cap+1) if all(e >= 2 for p, e in factors(n))}
    count = common = deficit = single = triple = primitive = 0
    sample = {}
    for T in sorted(n for n in sf if n <= cap):
        terms = sorted(v for v in sf if T-v in sf)
        for U in terms:
            for V in terms:
                if U+V not in sf:
                    continue
                m = gcd(T, U, V)
                t, u, v = T//m, U//m, V//m
                l, k, j = gcd(t, u), gcd(t, v), gcd(u, v)
                g = l*k*j
                letters = t, u, v, t-u, t-v, u+v
                def cube(n):
                    return prod(p for p, e in factors(n) if e % 2 and (m*g) % p)
                bt, bu, bv, bb, bc, bf = map(cube, letters)
                pairs = bv*bf, bu*bb, bt*bc
                assert min(pairs)**3 <= prod(pairs)
                R = lcm(*(rad(n) for n in letters))
                z0 = 1
                for p, _ in factors(R):
                    exps = [dict(factors(n)).get(p, 0) for n in letters]
                    loss = 2+2*dict(factors(g)).get(p, 0)-sum(exps)
                    assert loss <= 1
                    if loss > 0:
                        assert m % p == 0 and max(exps) == 1
                        assert sum(exps) == (3 if g % p == 0 else 1)
                        z0 *= p
                        sample.setdefault(sum(exps), (T, U, V, m, p))
                        single += sum(exps) == 1
                        triple += sum(exps) == 3
                assert m % z0 == 0 and prod(pairs)*(g*R)**2 <= z0*prod(letters)
                count += 1
                common += m > 1
                deficit += z0 > 1
                primitive += m == 1 and min(l, k, j) > 1
    assert min(count, common, deficit, single, triple, primitive) > 0
    print("scaled cases, common scale, Z0>1, single and triple incidences,",
          "primitive with all gcds>1:", count, common, deficit, single, triple, primitive)
    print("deficit examples (T,U,V,m,p):", sample)


def check_incomplete_labels(cap=240):
    # Recover normalized rows directly from the valuation table.
    sizes = {}
    count = nontrivial = omitted = 0
    for row in triples(cap):
        info = [factors(q) for q in row]
        d = [prod(p for p, e in fs if e == 1) for fs in info]
        b = [prod(p for p, e in fs if e >= 3 and e % 2) for fs in info]
        y = [d[i]*b[i] for i in range(3)]
        r = [prod(p**((e-3)//2 if e % 2 else e//2) for p, e in fs if e > 1)
             for fs in info]
        for j in range(3):
            i, k = [z for z in range(3) if z != j]
            assert gcd(r[i], r[k]) == 1
            sign = 1 if j != 2 else -1
            for m in range(1, b[j]+1):
                if b[j] % m:
                    continue
                q = m**3
                residue = r[i]*pow(r[k], -1, q) % q
                assert (residue**2*d[i]*b[i]**3-sign*d[k]*b[k]**3) % q == 0
                key = j, y[i], y[k], d[i], d[k], m, residue
                ls = sizes.setdefault(key, [])
                for x, z in ls:
                    det = abs(x*r[k]-z*r[i])
                    assert det and det % q == 0
                ls.append((r[i], r[k]))
                count += 1
                nontrivial += q > 1
                omitted += q > 1 and d[j] > 1
    assert min(nontrivial, omitted) > 0
    print("incomplete labels, nonunit base, hidden d_j>1:", count, nontrivial, omitted)


def check_moved_marks(cap=22):
    # f(t)=4t^2(1-t^2). The auxiliary quadratic occurs with multiplicity two.
    def lift(x, w):
        y = 4*x*x*(w*w-x*x)
        g = gcd(y, w**4)
        return y//g, (w**4-y)//g, w**4//g

    counts = [0]*5
    for a, b, w in triples(cap):
        for i, t in enumerate((-a, a-w, 2*a-w)):
            if not t:
                continue
            U = lift(t, w)
            A = abs((w+abs(t) if i < 2 else t)*(w*w-2*t*t))
            for x, y, z in triples(cap):
                V = lift(x, z)
                if U == V:
                    continue
                B = (z+x)*abs(z*z-2*x*x)
                D = abs(t*z-x*w)
                g = gcd(w, z)*(gcd(a, x), gcd(b, x), gcd(b, y))[i]
                assert D > 0 and D % g == 0
                L = lcm(*(rad(n) for n in (a, b, w, x, y, z)))
                new = rad(D)//gcd(rad(D), L)
                delta = abs(U[0]*V[2]-V[0]*U[2])
                G = prod(gcd(n, m) for n, m in zip(U, V))
                assert delta % G == 0
                E = delta//G
                old = lcm(*(rad(n) for n in (*U, *V)))
                K = E//(rad(E)//gcd(rad(E), old))
                left, right = old*(D//g), K*L*A*B*new
                assert right % left == 0
                # Clear denominators in the second comparison of (27).
                # The matched finite marks are (0,0), (1,0), (1,1).
                c = max((a if i == 0 else b)*z, (x if i < 2 else y)*w)
                high, low = sorted((U[0]*V[2], V[0]*U[2]), reverse=True)
                assert delta == high-low
                assert (c*delta*U[2]*V[2]*A*B
                        <= 64*D*(w*z)**3*high*(U[2]*V[2]-low))
                counts[0] += 1
                counts[1] += g > 1
                counts[2] += gcd(A, B) > 1
                counts[3] += K > 1
                counts[4] += (L*A*B*new) % left != 0
    # Identity chart at 1/w, 2/w. D/(ww')=1/w, C=2/w and
    # delta=w/(2(w-1)). Dropping C loses an unbounded factor.
    for w in range(3, 512, 2):
        assert 2*w <= 4*(w-1)
        if w >= 129:
            assert w*w > 128*(w-1)
    assert min(counts) > 0
    print("marked pairs, G_M>1, auxiliary gcd, K>1, failures without K:", *counts)



def check_square_filter():
    from itertools import product
    from math import isqrt

    def mu(n):
        return 0 if rad(n) != n else (-1)**len(factors(n))

    def phi(n):
        return prod((p-1)*p**(k-1) for p, k in factors(n))

    @cache
    def divisors(n):
        return [t for t in range(1, n+1) if n % t == 0]

    @cache
    def projection(M, g):
        # g=gcd(T,M). These are the numerators in (32).
        weights = {f: sum(mu(f//e)*phi(e) for e in divisors(f) if g % e == 0)
                   for f in divisors(M)}
        assert sum(weights.values()) == phi(M)*(g == M)
        for t in divisors(M):
            assert sum(weights[f] for f in divisors(t)) == phi(t)*(g % t == 0)
        if len(factors(M)) == 1 and factors(M)[0][1] == 3:
            p = factors(M)[0][0]
            assert weights[M]*p == phi(M)*(p*(g == M)-(g % (p*p) == 0))
        return weights[M]

    @cache
    def jac(x, m):
        v = 1
        for p, e in factors(m):
            t = pow(x, (p-1)//2, p)
            v *= (-1 if t == p-1 else t)**e
        return v

    # The same odd valuation may have different d and b encodings.
    letters = [(d, b, d*b**3) for d in range(1, 5) for b in range(1, 8)
               if rad(d*b) == d*b]
    total = hit = squares = diff = noncanonical = negative = 0
    mods = set()
    for (d, b, A), (e, c, B), (h, k, M) in product(letters, repeat=3):
        if M < max(A, B) or gcd(A, B)*gcd(A*B, M) > 1:
            continue
        tests = [m for m in range(3, 32, 2) if mu(m) and gcd(m, A*B*M) == 1]
        for r, s in product(range(1, 19), repeat=2):
            if gcd(r, s*B*M)*gcd(s, A*M) != 1:
                continue
            x, y = A*r*r, B*s*s
            for sign in (1, -1):
                T = x+sign*y
                if T < M:
                    continue
                total += 1
                g = gcd(T, M)
                negative += projection(M, g) < 0
                mods.add(M)
                if g < M:
                    continue
                hit += 1
                n = T//M
                square = isqrt(n)**2 == n
                for m in tests:
                    assert jac(T*M, m) == jac(n, m)
                    if square:
                        assert jac(n, m) == (gcd(n, m) == 1)
                if square:
                    squares += 1
                    diff += sign < 0
                    row = (x, y, T) if sign > 0 else (T, y, x)
                    assert row[0]+row[1] == row[2] and gcd(*row) == 1
                    W = prod(p for p, v in factors(prod(row)) if v % 2)
                    assert W == d*b*e*c*h*k
                    least = prod(p for p, v in factors(prod(row)) if v == 1)
                    assert d*e*h % least == 0
                    noncanonical += least < d*e*h
    assert min(diff, squares-diff, noncanonical, negative) > 0
    print("square filter: tests, moduli, negative projections, lifts, squares, "
          "difference squares, noncanonical:", total, len(mods), negative,
          hit, squares, diff, noncanonical)

    # Complete quadratic sums and the singular slices v=0 mod p.
    regular = singular = linear = 0
    for p in (3, 5, 7, 11, 13):
        for a, b, c in product(range(p), repeat=3):
            if (b*b-4*a*c) % p == 0:
                continue
            for v in range(p):
                S = sum(jac((a*u*u+b*u*v+c*v*v) % p, p) for u in range(p))
                assert S == ((p-1) if not v else -1)*jac(a, p)
                singular += not v
                linear += bool(v and not a)
                regular += bool(v and a)
    print("complete slices: quadratic, linear, singular:", regular, linear, singular)



def check_projective_fourier():
    # Test the transform by reducing exact root-of-unity polynomials.
    def quotient(poly, divisor):
        rem = poly[:]
        out = [0]*(len(rem)-len(divisor)+1)
        for i in reversed(range(len(out))):
            a = out[i] = rem[i+len(divisor)-1]
            for j, b in enumerate(divisor):
                rem[i+j] -= a*b
        assert not any(rem)
        return out

    @cache
    def cyclotomic(n):
        poly = [-1]+[0]*(n-1)+[1]
        for d in range(1, n):
            if n % d == 0:
                poly = quotient(poly, cyclotomic(d))
        return poly

    def symbol(z, p):
        v = pow(z, (p-1)//2, p)
        return -1 if v == p-1 else v

    cases = [(1, 3), (1, 5), (1, 15), (9, 1), (27, 1), (27, 5),
             (27, 7), (125, 1), (125, 3), (225, 1)]
    freq = orbits = active = 0
    for L, m in cases:
        Q = L*m
        units = [u for u in range(Q) if gcd(u, Q) == 1]

        def weight(x, y):
            if gcd(x*y, L) != 1:
                return 0
            T = x*x-y*y
            return (prod(p*(T % (p**a) == 0)-(T % (p**(a-1)) == 0)
                         for p, a in factors(L))
                    * prod(symbol(L*T, p) for p, _ in factors(m)))

        points = {(x, y): w for x in range(Q) for y in range(Q)
                  if (w := weight(x, y))}
        assert points
        seen = set()
        for u in range(Q):
            for v in range(Q):
                if (u, v) in seen:
                    continue
                W = points.get((u, v), 0)
                for k in units:
                    t = k*u % Q, k*v % Q
                    assert points.get(t, 0) == W
                    seen.add(t)
                hist = [0]*Q
                for (x, y), w in points.items():
                    hist[(x*v-y*u) % Q] += w
                hist[0] -= Q*W
                quotient(hist, cyclotomic(Q))
                orbits += 1
        assert len(seen) == Q*Q
        freq += len(seen)
        active += len(points)
    assert sum(symbol(x*x+y*y, 5) for x in range(1, 5) for y in range(1, 5)) == -8
    print("projective Fourier: cases, frequencies, orbits, nonzero:", len(cases),
          freq, orbits, active)


if __name__ == "__main__":
    assert __debug__
    pairs = [check_pair(x, y) for x, y in combinations(triples(48), 2)]
    assert check_pair((32, 1, 33), (32, 3, 35))
    print("pairs, G > rad(G)^3:", len(pairs), sum(pairs))
    for k in (2, 3, 4):
        cases = [check_cluster(rows) for rows in combinations(triples(10), k)]
        totals = tuple(sum(col) for col in zip(*cases))
        assert all(totals)
        print("dimension, subsets, corners, overlap, new primes:", k, len(cases), totals)
    check_maps()
    check_vertices()
    check_crossed()
    check_one_primitive()
    check_squared_rows()
    check_scaled()
    check_incomplete_labels()
    check_moved_marks()
    check_square_filter()
    check_projective_fourier()
