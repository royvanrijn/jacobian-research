"""Exact interval counts in the shortened cube. Python 3.10+, standard library."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, prod


def check(ok):
    if not ok:
        raise ArithmeticError("certificate mismatch")


def polynomial(n):
    # Coefficients of (1 + x + xz + y + yz + xyz)^n.
    table = {(0, 0, 0): 1}
    for _ in range(n):
        new = defaultdict(int)
        for (i, j, k), value in table.items():
            for a, b, c in ((0, 0, 0), (1, 0, 0), (1, 0, 1),
                            (0, 1, 0), (0, 1, 1), (1, 1, 1)):
                new[i+a, j+b, k+c] += value
        table = new
    check(sum(table.values()) == 6**n)
    return table


def rate(n, size, total, digits):
    # Bound log2(size^3/total) by extracting 48 binary digits.
    # Invariant: 2^k * log2(ratio) = prefix + log2(residual).
    # All operations on the residual round outwards on a 128-bit grid.
    ratio = size**3 / Fraction(total)
    prefix = 0
    check(1 <= ratio)
    while ratio >= 2:
        ratio /= 2
        prefix += 1
    scale = 1 << 128
    lo = int(scale*ratio)
    hi = lo + 1
    for _ in range(48):
        bit = int(lo*lo >= 2*scale**2)
        check(bit or hi*hi < 2*scale**2)
        base = scale << bit
        lo, hi = lo*lo//base, -(-hi*hi//base)
        prefix = 2*prefix + bit
    denominator = 2*n*(1 << 48)
    check(digits*denominator < 10**11*prefix)
    check(10**11*(prefix+1) < (digits+1)*denominator)
    print(n, size, total, "rate in", digits, "to", digits+1, "times 10^-11")


def elementary():
    counts = polynomial(20)
    layers = (7, 12)
    size = sum(comb(20, k) for k in layers)
    rows = [[(1+(i != j))*counts[i, j, k] for k in layers]
            for i, j in ((7, 7), (7, 12), (12, 12))]
    check(rows == [[1997005510800, 25374389040], [8086316628000, 8086316628000],
                   [152246334240, 8299081847550]])
    total = sum(map(sum, rows))
    check((size, total) == (203490, 26646341337630))
    check(316*total < size**3 and 316**5 > 11**12)
    check(size**75 > 11**60 * total**25)
    rate(20, size, total, 20761981069)


def profiles():
    # Direct matrix multiplication for all possible centre distances,
    # followed by testing the actual distances, including the zero centre.
    H = [[1-2*((i & j).bit_count() % 2) for j in range(16)] for i in range(16)]
    result = set()
    for e in product((-1, 1), repeat=16):
        w = []
        for row in H:
            num = 6 - sum(a*b for a, b in zip(row, e))
            if num % 4 or not 0 <= num <= 12:
                break
            w.append(num//4)
        if len(w) != 16 or w[0] == 3:
            continue
        d = [sum(t if a == 1 else 3-t for a, t in zip(row, w)) for row in H]
        check(d == [24-4*s for s in e])
        result.add(bytes(w))
    return sorted(result)


def partition(words):
    # All moves fix the shortened bit. No assumption about transitivity.
    indices = range(16)
    moves = []
    for bit in (1, 2, 4, 8):
        moves.append((list(indices), bit))
        for other in (1, 2, 4, 8):
            if bit != other:
                moves.append(([i ^ (other if i & bit else 0) for i in indices], 0))
    todo = set(words)
    for x in words:
        if x not in todo:
            continue
        orbit = {x}
        todo.remove(x)
        stack = [x]
        while stack:
            w = stack.pop()
            for perm, bit in moves:
                v = bytes(3-w[j] if j & bit else w[j] for j in perm)
                if v not in orbit:
                    todo.remove(v)  # also checks membership and disjointness
                    orbit.add(v)
                    stack.append(v)
        yield x, len(orbit)
    check(not todo)


def shortened():
    words = profiles()
    sizes = [2]+[3]*15
    cardinality = sum(prod(comb(n, k) for n, k in zip(sizes, w)) for w in words)
    check(cardinality == 423263232)
    local = [polynomial(n) for n in sizes]
    # The jth bit records whether profile j can be the middle profile.
    possible = defaultdict(int)
    for j, z in enumerate(words):
        for a, k in enumerate(z):
            possible[a, k] |= 1 << j
    factors, masks = {}, {}
    for a, n in enumerate(sizes):
        for i, j in product(range(n+1), repeat=2):
            f = [local[a][i, j, k] for k in range(n+1)]
            factors[a, i, j] = f
            masks[a, i, j] = sum(possible[a, k] for k in range(n+1) if f[k])
    counts = [0]*5
    orbits = list(partition(words))
    check(len(words) == 11648)
    check([("".join(map(str, x)), m) for x, m in orbits] == [
        ("0002022202222220", 2688), ("1001013203121221", 4480), ("2000022202220222", 4480)])
    for x, mult in orbits:
        print("first profile", list(x), "multiplicity", mult, flush=True)
        for y in words:  # no second-profile orbit reduction
            bits = (1 << len(words))-1
            rows = []
            for a, (i, j) in enumerate(zip(x, y)):
                bits &= masks[a, i, j]
                if not bits:
                    break
                rows.append(factors[a, i, j])
            while bits:
                pos = bits.bit_length()-1
                bits ^= 1 << pos
                z = words[pos]
                power = x[0]+y[0]-2*z[0]
                check(-2 <= power <= 2)
                counts[power+2] += mult*prod(row[k] for row, k in zip(rows, z))
    print("shortened profiles", len(words), "coefficients", counts)
    check(counts == [11342488435149392640, 20472912882442460160, 29247773592317575680,
                     20176939189438940160, 11079602433175207680])
    total = sum(counts)
    check(total == 92319716532523576320)
    check(cardinality**675 > total**225 * 2**(94*47))
    rate(47, cardinality, total, 20901773607)
    v = sum(c*Fraction(160, 159)**d for d, c in enumerate(counts, -2))
    check(v == Fraction(5186376144441519575093847, 56180) < total)
    rate(47, cardinality, v, 20901816672)


def sextic_bound(t, m, r, upper):
    # Recover 28 monomial coefficients from 28 evaluations, including
    # zeros. Invert the evaluation matrix once by rational elimination.
    I = range(3)
    grid = [(i, j, 6-i-j) for i in range(7) for j in range(7-i)]
    n = len(grid)
    a = [[Fraction(prod(x**y for x, y in zip(v, e))) for e in grid]+
         [Fraction(i == j) for j in range(n)] for i, v in enumerate(grid)]
    for j in range(n):
        k = next(i for i in range(j, n) if a[i][j])
        a[j], a[k] = a[k], a[j]
        a[j] = [v/a[j][j] for v in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    check(all(a[i][j] == (i == j) for i in range(n) for j in range(n)))
    inv = [row[n:] for row in a]

    # Evaluate a positive constant multiple of the cleared sextic.
    def value(x):
        d = [sum(t[i, j, k]*x[i]*x[j] for i in I for j in I) for k in I]
        ell = sum(m[i]*x[i]*(prod(r)//r[i]) for i in I)
        other = sum(m[i]**2*x[i]*r[i]*(prod(d)//d[i]) for i in I)
        return upper.numerator*prod(r)*prod(d)-upper.denominator*ell*other

    def covers(vertices):
        vals = [value([sum(row[i]*w for row, w in zip(vertices, v)) for i in I])
                for v in grid]
        return all(sum(x*y for x, y in zip(row, vals)) >= 0 for row in inv)

    # Keep one common denominator per triangle by doubling the vertices.
    pending = [(0, [(1, 0, 0), (0, 1, 0), (0, 0, 1)])]
    visits = maximum = 0
    while pending:
        depth, vs = pending.pop()
        visits += 1
        maximum = max(maximum, depth)
        if covers(vs):
            continue
        check(depth < 60)
        _, i, j = max((sum((x-y)**2 for x, y in zip(vs[i], vs[j])), i, j)
                      for i in I for j in range(i+1, 3))
        middle = tuple(x+y for x, y in zip(vs[i], vs[j]))
        for side in (i, j):
            child = [tuple(2*x for x in v) for v in vs]
            child[side] = middle
            pending.append((depth+1, child))
    print("sextic visits", visits, "maximum depth", maximum)


def bent(stream):
    I = range(3)
    triples = list(product(I, repeat=3))
    table = [
        [2671573295, 5177774000, 8901921280],
        [8795952200, 24445230320, 47297550720],
        [20489571200, 52848942720, 136238569600],
        [22837898720, 131535348532, 260837483200],
        [50799114240, 313803628320, 782463166240],
        [121045084160, 723871861440, 2397863140720]]
    pairs = [(i, j) for i in I for j in I if i <= j]
    t = {}
    for line in stream:
        i, j, k, v = map(int, line.split())
        key = (i-1, j-1, k-1)
        check(key in triples and key not in t)
        check(v == table[pairs.index(tuple(sorted(key[:2])))][k-1])
        t[key] = v*23998464
    check(sorted(t) == triples and sum(t.values()) == 157168473449103986688)
    m = [119992320, 671956992, 1919877120]
    q = [422998, 830999, 1000000]
    r = [986342, 995871, 1000000]
    mass = sum(a*b for a, b in zip(m, q))
    check(mass == 2529029219770368)
    cost = sum(Fraction(q[k], r[k]**2) *
               sum(t[i, j, k]*q[i]*r[i]*q[j]*r[j] for i in I for j in I)
               for k in I)
    ratio = mass**3/cost
    print("P", ratio)
    rate(63, mass, cost, 21367980292)
    upper = ratio*Fraction(10**11+1, 10**11)
    sextic_bound(t, m, r, upper)
    rate(63, mass, mass**3/upper, 21367980292)


if __name__ == "__main__":
    import sys
    elementary()
    shortened()
    bent(sys.stdin)
