"""Count qubit stabilizer orbits through length twelve and mark affine slopes.

Run under Python 3.10+ without optimization. This uses only the standard
library. Integers stand for binary vectors, wedges and binary polynomials.
"""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations
from math import comb, factorial, prod
from operator import xor
from fractions import Fraction


N = 12


def gauss(n, k):
    if not 0 <= k <= n:
        return 0
    return prod((1 << n) - (1 << j) for j in range(k)) // gl(k)


def gl(d):
    return prod((1 << d) - (1 << j) for j in range(d))


def isotropic(n, k):
    """Totally isotropic k-spaces in nondegenerate dimension 2n."""
    if not 0 <= k <= n:
        return 0
    return prod((1 << (2*n-j)) - (1 << j) for j in range(k)) // gl(k)


def projected(n, k):
    """Count labelled isotropic spaces with every pair projection onto."""
    total = 0
    for a in range(n+1):
        for b in range(n-a+1):
            t = sum(gauss(a, j) * (1 << ((a-j)*(k-j))) *
                    isotropic(n-a-b, k-j) for j in range(min(a, k)+1))
            total += comb(n, a) * comb(n-a, b) * (-3)**a * 2**b * t
    return total


def mul(x, y):
    return reduce(xor, (x << i for i in range(y.bit_length()) if y >> i & 1), 0)


def divides(f, g):
    while g.bit_length() >= f.bit_length():
        g ^= f << (g.bit_length() - f.bit_length())
    return g == 0


def irreducibles(d):
    for f in range(3, 2 << d, 2):
        m = f.bit_length()-1
        if not any(divides(g, f) for g in range(3, 2 << (m//2), 2)):
            yield f


def types(d, blocks, lo=0):
    if not d:
        yield []
    for i in range(lo, len(blocks)):
        f, e = blocks[i]
        n = (f.bit_length()-1)*e
        if n <= d:
            for t in types(d-n, blocks, i):
                yield [(f, e)] + t


def conjugacy_classes(d):
    blocks = [(f, e) for f in irreducibles(d)
              for e in range(1, d//(f.bit_length()-1)+1)]
    for t in types(d, blocks):
        rows = []
        parts = defaultdict(list)
        for f, e in t:
            parts[f].append(e)
            poly = reduce(mul, [f]*e)
            l = poly.bit_length()-1
            base = len(rows)
            rows.extend(1 << (base+i) for i in range(1, l))
            rows.append((poly ^ (1 << l)) << base)
        c = 1
        for f, exps in parts.items():
            q = 1 << (f.bit_length()-1)
            p = sum(min(a, b) for a in exps for b in exps)
            for m in Counter(exps).values():
                c *= prod(q**m - q**j for j in range(m))
                p -= m*m
            c *= q**p
        assert gl(d) % c == 0
        yield rows, gl(d)//c, tuple(t), parts


def wedge(a, b):
    result = 0
    for i in range(1, max(a, b).bit_length()):
        left = b if (a >> i) & 1 else 0
        right = a if (b >> i) & 1 else 0
        result |= ((left ^ right) & ((1 << i)-1)) << comb(i, 2)
    return result


def plane_cycles(rows, planes):
    """Record each short orbit's wedge sum. Omit lengths above N."""
    images = [reduce(xor, (v for i, v in enumerate(rows) if x >> i & 1), 0)
              for x in range(1 << len(rows))]
    pending = set(planes)
    orbits = defaultdict(list)
    while pending:
        y = next(iter(pending))
        k = s = 0
        while y in pending:
            pending.remove(y)
            a, b = planes[y]
            s ^= y
            k += 1
            y = wedge(images[a], images[b])
        if k <= N:
            orbits[k].append(s)
    points = Counter()
    seen = set()
    for x in images:
        k = 0
        while x not in seen:
            seen.add(x)
            k += 1
            x = images[x]
        if 0 < k <= N:
            points[k] += 1
    return orbits, points


def compressed(cycles):
    basis = {}

    def encode(x):
        c = 0
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x, 1 << len(basis)
            v, bit = basis[i]
            c ^= bit
            x ^= v
        return c

    words = {j: [encode(x) for x in xs] for j, xs in cycles.items()}
    return words, len(basis)


def walsh(words, r):
    a = [0] * (1 << r)
    for x in words:
        a[x] += 1
    for i in range(r):
        h = 1 << i
        for start in range(0, len(a), 2*h):
            for j in range(start, start+h):
                a[j], a[j+h] = a[j]+a[j+h], a[j]-a[j+h]
    return a


def times(a, b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(N+1)]


def factors(a, d, multiplicity, sign=1, repeat=False):
    """Multiply by (1 + sign*T^d)^m, or by (1 - T^d)^(-m) in repeat mode."""
    if not multiplicity:
        return a
    b = [0]*(N+1)
    for k in range(N//d+1):
        b[k*d] = (comb(multiplicity+k-1, k) if repeat
                  else comb(multiplicity, k)*sign**k)
    return times(a, b)


def fixed(planes, points):
    """Enumerate the character average compressed to the cycle-sum span."""
    one = [1] + [0]*N
    denominator = one
    for j, xs in planes.items():
        denominator = factors(denominator, 2*j, len(xs), repeat=True)
    words, r = compressed(planes)
    lengths = sorted(words)
    if lengths:
        profiles = Counter(zip(*(walsh(words[j], r) for j in lengths)))
    else:
        profiles = {(): 1}
    num = [0]*(N+1)
    for values, count in profiles.items():
        poly = one
        for j, score in zip(lengths, values):
            plus = (len(words[j])+score)//2
            poly = factors(poly, j, plus)
            poly = factors(poly, j, len(words[j])-plus, -1)
        for i, x in enumerate(poly):
            num[i] += x*count
    assert all(x % (1 << r) == 0 for x in num)
    num = [x >> r for x in num]
    by_odd = [num[i]*denominator[10-i] for i in range(11)]
    full = times(num, denominator)
    unrestricted = full
    for d, c in points.items():
        unrestricted = factors(unrestricted, d, c, repeat=True)
    return full, unrestricted, by_odd


def burnside(d, records):
    planes = {wedge(a, b): (a, b) for a, b in combinations(range(1, 1 << d), 2)
              if b < (a ^ b)}
    assert len(planes) == gauss(d, 2)
    totals = [[0]*(N+1) for _ in range(3)]
    order = 0
    for rows, size, key, parts in conjugacy_classes(d):
        order += size
        data = fixed(*plane_cycles(rows, planes))
        records.append((d, key, parts, data[0][N], size))
        for acc, vals in zip(totals, data):
            for j, x in enumerate(vals):
                acc[j] += size*x
    assert order == gl(d)
    for acc in totals:
        for i, x in enumerate(acc):
            assert x % order == 0
            acc[i] = x // order
    assert sum(totals[2]) == totals[0][10]
    return totals


def indecomposable(tables):
    """Factor ordinary orbit counts by length and binary rank."""
    product = {(0, 0): 1}
    atoms = {}
    for n in range(1, N+1):
        for d in range(0, min(7, n)+1):
            c = tables[d][n] - product.get((n, d), 0)
            assert c >= 0
            atoms[n, d] = c
            if c:
                for (i, j), val in list(product.items()):
                    for k in range(1, (N-i)//n+1):
                        key = (i+k*n, j+k*d)
                        if key[1] <= 7:
                            product[key] = (product.get(key, 0) +
                                            comb(c+k-1, k)*val)
    return [atoms[n, 7] for n in range(7, 11)], atoms


def ordered_mass():
    """Count lists of planes spanning the ambient d-space at length ten."""
    exact = []
    for d in range(8):
        planes = [wedge(a, b) for a, b in combinations(range(1, 1 << d), 2)
                  if b < (a ^ b)]
        total = sum(v**10 for v in walsh(planes, comb(d, 2))) >> comb(d, 2)
        exact.append(total - sum(gauss(d, j)*x for j, x in enumerate(exact)))
    return exact[-1]


def subspaces(source, target):
    """Count invariant subspaces via injective module maps."""
    answer = 1
    for f in source:
        q = 1 << (f.bit_length()-1)
        mu = sorted(source[f], reverse=True)
        lam = target.get(f, [])
        p = sum(min(a, b) for a in mu for b in lam)
        a = sum(min(x, y) for x in mu for y in mu)
        inj, aut = q**p, q**a
        for i, e in enumerate(mu):
            b = sum(x >= e for x in lam)
            if b <= i:
                return 0
            c = sum(x >= e for x in mu)
            inj = inj//(q**b)*(q**b - q**i)
            aut = aut//(q**c)*(q**c - q**i)
        assert inj % aut == 0
        answer *= inj//aut
    return answer


def stabilizer():
    """Enumerate all maps preserving the affine slope set."""
    slopes = {1, 2, 4, 8, 16, 32, 64, 15, 51, 85, 106}

    def extend(images):
        n = len(images)
        if n == 128:
            yield images
            return
        for y in slopes.difference(images):
            new = images + [x ^ y for x in images]
            if all(new[x] in slopes for x in slopes if n <= x < 2*n):
                yield from extend(new)

    return list(extend([0]))


def module_type(images):
    """Identify by successive nullities of f(g)^e."""
    parts = []
    for f in irreducibles(7):
        m = f.bit_length()-1
        emax = 7//m
        def value(x):
            y = 0
            for i in range(f.bit_length()):
                if f >> i & 1:
                    y ^= x
                x = images[x]
            return y

        action = [value(x) for x in range(len(images))]
        span = set(images)
        counts = []
        for _ in range(emax):
            nxt = {action[x] for x in span}
            counts.append((len(span).bit_length()-len(nxt).bit_length())//m)
            span = nxt
        counts.append(0)
        for i in range(emax):
            parts.extend([(f, i+1)]*(counts[i]-counts[i+1]))
    assert sum((f.bit_length()-1)*e for f, e in parts) == 7
    return tuple(parts)


def marked(records, unmarked):
    """Remove proper spans separately before averaging the subgroup."""
    known = {}
    counts = {}
    weighted = 0
    for d, key, parts, raw, size in records:
        x = raw
        for (r, _), (smaller, count) in known.items():
            if r < d:
                x -= subspaces(smaller, parts)*count
        assert x >= 0
        known[d, key] = (parts, x)
        if d == 7:
            counts[key] = x
            weighted += size*x
    assert weighted == gl(7)*unmarked
    mult = Counter(map(module_type, stabilizer()))
    assert sum(mult.values()) == 48
    total = 0
    for key, m in sorted(mult.items()):
        print("Affine stabilizer type, multiplicity, fixed lists", key, m, counts[key])
        total += m*counts[key]
    assert total == 48*2752150248888865689763203
    print("Fixed slope configuration, twelve products", total//48)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    records = []
    tables = [burnside(d, records) for d in range(8)]
    for d, v in enumerate(tables):
        print("Through rank", d, "at length ten", v[0][10], v[1][10])
    for d in reversed(range(1, 8)):
        for f, g in zip(tables[d], tables[d-1]):
            for n, x in enumerate(g):
                f[n] -= x
    for j in (0, 1):
        t, atoms = indecomposable([v[j] for v in tables])
        print("Indecomposable, lengths 7 through 10", t)
        if j == 0:
            assert t == [26, 1121, 98473, 17391368]
        else:
            assert t == [26, 1767, 167595, 28999009]
    full, all_codes, odd = tables[7]
    print("Rank seven, lengths 7 through 10", full[7:11], all_codes[7:11])
    print("Odd-multiplicity counts at ten", odd[:11:2])
    assert full[7:11] == [33, 1160, 98728, 17393579]
    assert all_codes[7:11] == [59, 2371, 181039, 29545493]
    assert odd[:11:2] == [109, 0, 1676, 25329, 783435, 16583030]
    print("Pure polar counts for 11, 12", full[11:])
    assert full[11:] == [3779276954, 817155160860]
    marked(records, full[12])
    labelled = projected(10, 7)
    assert labelled == 3188141836028358249600
    print("Labelled rank-seven full projections", labelled)
    assert ordered_mass()*6**10 == labelled*gl(7)
    print("Orbit mass", Fraction(labelled, 6**10 * factorial(10)))
    print("Labelled full-projection flags", labelled*isotropic(3, 3))
    print("Unfiltered extension presentations", 3990*gauss(10, 7))
    print("After excluding isolated vertices", (3990-675)*gauss(10, 7))


if __name__ == "__main__":
    main()
