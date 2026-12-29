"""Integer controls for LEHMER_E8_SHARING.md, CPython standard library."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import prod

from check_lehmer_e8_pairs import dot, shell, vectors


def check(ok):
    if not ok:
        raise ArithmeticError("failed E8 sharing check")


def turn(x):
    return tuple(c for a, b in zip(x[::2], x[1::2]) for c in (-b, a))


def generators():
    # All root coordinates in this function are doubled.
    roots = shell(1)
    number = {x: j for j, x in enumerate(roots)}
    identity = tuple(range(240))
    check(len(number) == 240)

    def permutation(f):
        g = tuple(number[f(x)] for x in roots)
        check(tuple(sorted(g)) == identity)
        return g

    def inverse(g):
        result = [None]*240
        for i, j in enumerate(g):
            result[j] = i
        return tuple(result)

    def then(g, h):
        return tuple(h[j] for j in g)

    def reflection(r):
        check(r in number)
        return permutation(lambda x: tuple(a-(dot(x, r)//4)*b for a, b in zip(x, r)))

    def hurwitz(x):
        a, b, c, d = x
        y = (a-b-c-d, a+b-c+d, a+b+c-d, a-b+c+d)
        check(all(t % 2 == 0 for t in y))
        return tuple(t//2 for t in y)

    A = reflection((-1, 1, -1, 1, -1, 1, 1, -1))
    B = then(reflection((0, 0, 0, 0, 0, -2, -2, 0)),
             reflection((-1, 1, 1, -1, -1, -1, -1, -1)))
    rot = permutation(turn)
    moves = [permutation(lambda x: hurwitz(x[:4])+hurwitz(x[4:]))]
    moves.extend(then(then(g, rot), inverse(g)) for g in (A, B))

    basis = [(1, -1, -1, -1, -1, -1, -1, 1), (2, 2, 0, 0, 0, 0, 0, 0)]
    basis.extend(tuple(2*((j == k+1)-(j == k)) for j in range(8)) for k in range(6))
    targets = [then(reflection(basis[0]), reflection(r)) for r in basis[1:]]
    sizes = []
    for r in basis:
        if not moves:
            break
        base = number[r]
        orbit = [base]
        transport = {base: identity}
        for i in orbit:
            for g in moves:
                j = g[i]
                if j not in transport:
                    transport[j] = then(transport[i], g)
                    orbit.append(j)
        sizes.append(len(orbit))
        back = {j: inverse(t) for j, t in transport.items()}
        targets = [then(t, back[t[base]]) for t in targets]
        # Any subset of these elements suffices for a positive certificate.
        stabilizer = {}
        for g in moves:
            for i, t in transport.items():
                u = then(then(t, g), back[g[i]])
                check(u[base] == base)
                if u != identity:
                    stabilizer[u] = None
                if len(stabilizer) == 79:
                    break
            if len(stabilizer) == 79:
                break
        moves = list(stabilizer)
    check(targets == [identity]*7)
    print("orbit sizes for even Weyl moves", sizes)


def orbit(x):
    u = turn(x)
    return x, u, tuple(-a for a in x), tuple(-a for a in u)


def line(x, p):
    # Divide by the first nonzero Gaussian coordinate, modulo the inert p.
    a, b = next((a, b) for a, b in zip(x[::2], x[1::2]) if a % p or b % p)
    t = pow(a*a+b*b, -1, p)
    return tuple(t*(a*r-b*s) % p for r, s in zip(x, turn(x)))


def planes():
    # Doubled coordinates. The Hermitian Gram matrix has diagonal 8.
    roots = [x for x in shell(1) if x == max(orbit(x))]
    check(len(roots) == 60)
    h = [[(dot(x, y), dot(turn(x), y)) for y in roots] for x in roots]

    def determinant(i, j, k):
        a, b = h[i][j]
        c, d = h[j][k]
        e, f = h[k][i]
        return (8**3 - 8*(a*a+b*b+c*c+d*d+e*e+f*f)
                + 2*((a*c-b*d)*e-(a*d+b*c)*f))

    spans = Counter()
    for i, j in combinations(range(60), 2):
        members = tuple(k for k in range(60) if determinant(i, j, k) == 0)
        check(i in members and j in members)
        spans[members] += 1
    counts = Counter(map(len, spans))
    check(counts == {2: 360, 3: 320, 6: 30})
    check(all(2*n == len(s)*(len(s)-1) for s, n in spans.items()))
    print("planes by orbit count", sorted(counts.items()))

    # Restriction of the first projection to each plane. For plane basis
    # i,j use entries a,c,d of its A-Gram matrix and b of its full Gram.
    rows = Counter()
    for P in spans:
        i, j = P[:2]
        x, y = roots[i][:4], roots[j][:4]
        a, d = dot(x, x), dot(y, y)
        b, e = h[i][j]
        c, f = dot(x, y), dot(turn(x), y)
        D = 64-b*b-e*e
        T = 8*(a+d)-2*(b*c+e*f)
        U = a*d-c*c-f*f
        check(D > 0)
        rows[len(P), Fraction(T, D), Fraction(U, D)] += 1
    half = Fraction(1, 2)
    check(rows == {
        (2, half, 0): 48, (2, 1, 0): 24, (2, 1, Fraction(1, 8)): 192,
        (2, 1, Fraction(1, 4)): 48, (2, 3*half, half): 48,
        (3, Fraction(2, 3), 0): 96, (3, 1, Fraction(1, 6)): 128,
        (3, Fraction(4, 3), Fraction(1, 3)): 96,
        (6, 0, 0): 1, (6, 1, 0): 12, (6, 1, Fraction(1, 4)): 16, (6, 2, 1): 1,
    })
    print("compression table", len(rows), "rows")


def lines():
    # Independently group the entire doubled shell at eleven.
    p = 11
    counts = Counter(line(x, p) for x in shell(p))
    sizes = Counter(counts.values())
    check(sum(counts.values()) == 319680)
    check(sizes == {4: 57600, 8: 4320, 12: 3840, 24: 360})
    print("lines by vector count", sorted(sizes.items()))


def sextic(x):
    a, b, c, d = x
    return (a**4-6*a*a*b*b+b**4)*(a*a+b*b-5*(c*c+d*d))


def octic(x):
    a, b = x[:2]
    return (a**4-6*a*a*b*b+b**4)**2 - (4*a*b*(a*a-b*b))**2


def lattice(x):
    # Input twice the vector.
    return sum(x) % 4 == 0 and all((v-x[0]) % 2 == 0 for v in x)


def branch(y, roots):
    # E3 directly, with y and roots doubled. Try the entire root set.
    answers = []
    for r in roots:
        d = tuple(a-b for a, b in zip(y, r))
        if all(a % 2 == 0 for a in d) and lattice(tuple(a//2 for a in d)):
            check(dot(d, d) % 32 == 0)
            answers.append(dot(d, d)//32 % 2)
    check(len(answers) == 2 and answers[0] == answers[1])
    return answers[0]


def balanced():
    p = 7
    roots = shell(1)
    pure = defaultdict(list)
    X = shell(p)
    for v in X:
        if not any(v[4:]):
            x = tuple(i//2 for i in v[:4])
            pure[line(x, p)].append(x)
    check(len(pure) == 8 and all(len(s) == 24 for s in pure.values()))
    signs, F, G = {}, {}, {}
    for P, S in pure.items():
        for x in S:
            v = prod(x[i]**2-x[j]**2 for i, j in combinations(range(4), 2))
            check(abs(v) == 4320)
            check(signs.setdefault(P, v//4320) == v//4320)
        F[P] = sum(map(sextic, S))
        G[P] = sum(map(octic, S))
    check(Counter(signs.values()) == {1: 4, -1: 4})
    check(sum(signs[P]*F[P] for P in pure) == 0)
    check(sum(signs[P]*G[P] for P in pure) == 0)

    blocks = defaultdict(list)
    for y in X:
        a, b = y[:4], y[4:]
        if dot(a, a) == 4*p:
            blocks[line(a, p), line(b, p)].append(y)
    check(len(blocks) == 64)
    types, corners = {}, {}
    single = 0
    for (P, R), Y in blocks.items():
        check(len(Y) == 192)
        labels = {branch(y, roots) for y in Y}
        check(labels == {(1+signs[P]*signs[R])//2})
        types[P, R] = labels.pop()
        single += sum(sextic(y[:4])*octic(y[4:]) for y in Y)
        values = Counter()
        for x in pure[P]:
            ix, f = turn(x), sextic(x)
            matches = 0
            for y in Y:
                a = y[:4]
                m, n = dot(x, a), dot(ix, a)
                check(m in (-14, 0, 14) and n in (-14, 0, 14))
                values[m//14, n//14] += f*octic(y[4:])
                matches += m == n == 14
            check(matches == 8)
        check(len(values) == 9)
        for (m, n), val in values.items():
            check(48*val == (1 if m*n else 4)*F[P]*G[R]*2**8)
        corners[P, R] = values[1, 1]
    check(384*single == -sum(F.values())*sum(G.values())*2**14)
    totals = Counter()
    for A, B in blocks:
        e = signs[A]*signs[B]
        products = [(P, R) for P, R in blocks if P != A and R != B] + [(A, B)]*p
        zero = sum(types[k] == 0 for k in products)
        signed = sum((2*types[k]-1)*corners[k] for k in products)
        check(48*signed == (p+1)*e*F[A]*G[B]*2**8)
        check(zero == (p+1)*(p-e)//2)
        totals[zero] += 1
    check(totals == {24: 32, 32: 32})
    print("vertical choices by number of type-zero products", sorted(totals.items()))


def repeated():
    # Directly enumerate both projected halves at 23. Work in doubled
    # coordinates, requiring the E8 congruences after concatenation.
    p = 23
    roots = shell(1)
    groups = defaultdict(list)
    for parity in (0, 1):
        half = list(vectors(4, 4*p, parity))
        for a in half:
            for b in half:
                y = a+b
                if lattice(y):
                    groups[line(y, p)].append(y)
    check(sum(map(len, groups.values())) == 192*24**2)
    counts = Counter()
    for group in groups.values():
        members = set(group)
        check(len(members) == len(group))
        if len(group) == 4:
            check(members == set(orbit(group[0])))
            continue
        labels = {branch(y, roots) for y in group}
        check(len(labels) == 1)
        label = labels.pop()
        counts[label] += 1
        for y in group:
            check(set(orbit(y)) <= members)
            angles = Counter(dot(y, z) for z in members.difference(orbit(y)))
            check(angles == ({0: 4} if label == 0 else {0: 4, 92: 8, -92: 8}))
    check(counts == {0: 1152, 1: 384})
    print("repeated balanced lines by type", sorted(counts.items()))


if __name__ == "__main__":
    generators()
    planes()
    lines()
    balanced()
    repeated()
