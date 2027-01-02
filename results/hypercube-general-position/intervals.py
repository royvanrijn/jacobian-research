"""Exact interval counts in the shortened cube. Python 3.10+, standard library."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, lcm, prod
from functools import cache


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


def ceiling(t, m, r, upper):
    """Clear the product of denominators, then bisect by weighted edge length."""
    n = len(m)
    I = range(n)
    degree = 2*n
    unit = [tuple(int(i == j) for j in I) for i in I]
    zero = (0,)*n

    def times_linear(poly, factors):
        result = defaultdict(int)
        for key, c in poly.items():
            for i, a in enumerate(factors):
                if a:
                    target = key[:i]+(key[i]+1,)+key[i+1:]
                    result[target] += a*c
        return result

    # In y_i = m_i a_i coordinates use the integral quadratics H D_k/m_k.
    H = lcm(*m)**3
    rows = [[[t[i, j, k]*H//(m[i]*m[j]*m[k]) for j in I] for i in I] for k in I]

    def times_quadratic(poly, k):
        out = defaultdict(int)
        for i in I:
            part = times_linear(times_linear(poly, rows[k][i]), unit[i])
            for key, value in part.items():
                out[key] += value
        return out

    def term(omit):
        p = {zero: 1}
        for k in I:
            if k != omit:
                p = times_quadratic(p, k)
        return p

    S = prod(r)
    poly = {key: c*upper.numerator*S for key, c in term(None).items()}
    for k in I:
        p = times_linear(times_linear(term(k), unit[k]), [S//a for a in r])
        for key, c in p.items():
            poly[key] -= c*upper.denominator*r[k]*H
    keys = list(poly)
    index = {k: i for i, k in enumerate(keys)}
    check(len(keys) == comb(degree+n-1, n-1))

    @cache
    def stencil(i, j):
        # Coefficient with powers (a,b) after i <- midpoint(i,j).
        result = []
        for key in keys:
            a, b = key[i], key[j]
            sources = []
            for h in range(a+1):
                k = list(key)
                k[i] -= h
                k[j] += h
                sources.append((index[tuple(k)], comb(b+h, h)))
            result.append((degree-a, sources))
        return result

    weights = [3, 1, 1, 30, 40][:n]
    vertices = [tuple(x*y for x, y in zip(v, weights)) for v in unit]
    stack = [(vertices, list(poly.values()), 0)]
    visits = maximum = 0
    while stack:
        vs, values, depth = stack.pop()
        visits += 1
        maximum = max(maximum, depth)
        if min(values) >= 0:
            continue
        check(depth < 100)
        _, a, b = max((sum((x-y)**2 for x, y in zip(vs[i], vs[j])), i, j)
                      for i in I for j in I if i < j)
        for i, j in [(a, b), (b, a)]:
            side = [tuple(2*x for x in v) for v in vs]
            side[i] = tuple(x+y for x, y in zip(vs[i], vs[j]))
            child = [sum(values[k]*c for k, c in sources) << shift
                     for shift, sources in stencil(i, j)]
            stack.append((side, child, depth+1))
    check((visits, maximum) == {3: (161, 34), 5: (2613, 76)}[n])
    print("degree", degree, "visits", visits, "maximum depth", maximum)


@cache
def coefficient(radii, distances, n=63):
    # distances are d(0,1), d(0,2), d(1,2). Each column contributes
    # a polynomial in the three flips. Encode exponent triples in radix 11
    # and keep 168 bits per coefficient (the total is at most 6**63).
    a, b, c = distances
    h = (a+b+c)//2
    counts = (n-h, h-c, h-b, h-a)
    check(2*h == a+b+c and min(counts) >= 0 and max(radii) <= 9 and n <= 63)

    def shift(i, j, k):
        return 168*(i+11*j+121*k)

    field = (1 << 168)-1
    mask = sum(field << shift(*v) for v in product(*(range(r+1) for r in radii)))
    value = 1
    for bits, count in zip(((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)), counts):
        shifts = [shift(x ^ bits[0], y ^ bits[1], z ^ bits[2])
                  for x, y, z in product((0, 1), repeat=3) if x != y or y == z]
        for _ in range(count):
            value = sum(value << s for s in shifts) & mask
    return (value >> shift(*radii)) & field


def shell_entries(t, m, pairs):
    # First form centre triples using only linear words, then complement
    # the centre of any class-5 word. All indices here start at zero.
    sides = ((0, 1), (0, 2), (1, 2))
    radii = [0, 0, 0, 9, 8]

    def count(classes, ds):
        adjusted = tuple(63-d if (classes[i] == 4) != (classes[j] == 4) else d
                         for d, (i, j) in zip(ds, sides))
        return coefficient(tuple(radii[k] for k in classes), adjusted)

    def put(labels, lengths, number):
        if not number:
            return
        i, j, k = labels
        # The first two labels are of the same kind (bent or shell).
        # The odd kind may occur in any one of the three positions.
        a, b, c = lengths
        for key, ds in [((i, j, k), (a, b, c)), ((i, k, j), (b, a, c)),
                        ((k, i, j), (b, c, a))]:
            t[key] += number*count(key, ds)

    for (i, j, d), full in pairs.items():
        check(full*(64-d) % 128 == 0)
        short = full*(64-d)//128
        # 36 centres with positive Walsh sign per word. Exactly d
        # opposite signs between the two lists of 64.
        for b, c in product((28, 36), repeat=2):
            both = (64-b)-d//2 if b == c else d//2
            for k in (3, 4):
                put((i, j, k), (d, b, c), both*short)
    for i, j in product((3, 4), repeat=2):
        for k in range(3):
            for b, c in product((28, 36), repeat=2):
                equal = 64-b if b == c else 0
                put((i, j, k), (0, b, c), m[k]*equal)
                put((i, j, k), (32, b, c), m[k]*((64-b)*(64-c)-equal))
        for k in (3, 4):
            key = i, j, k
            # By translation fix the first index at zero.
            for x, y in product(range(64), repeat=2):
                ds = (32*(x != 0), 32*(y != 0), 32*(x != y))
                t[key] += 64*count(key, ds)
    m.extend(64*comb(63, u) for u in radii[3:])
    check(len(t) == 125 and all(t[i, j, k] == t[j, i, k] > 0 for i, j, k in t))
    check(sum(t.values()) == 12017617171428112281628402180096)


def printed_histogram():
    rows = {
        0: [1, 0, 0, 1, 0, 1],
        8: [112, 448, 0, 40, 320, 264],
        12: [1792, 896, 7168, 5056, 5120, 9408],
        14: [4096, 28672, 57344, 15360, 51200, 38912],
        16: [14924, 98560, 241920, 92220, 336640, 329084],
        18: [86016, 602112, 2121728, 691200, 1771520, 1863680],
        20: [682752, 3244416, 8422400, 3075776, 8970240, 8792000],
        22: [1572864, 11010048, 33947648, 11689984, 33710080, 33753088],
        24: [8255184, 39283776, 102882304, 36316568, 102668480, 103082168],
        26: [11239424, 78675968, 248184832, 86261760, 247521280, 246765568],
        28: [36498944, 175725312, 459612160, 162385280, 463498240, 463987584],
        30: [31137792, 217964544, 684572672, 236361728, 676392960, 676501504],
        32: [60996838, 290644480, 759653888, 270124038, 769902080, 769507718],
    }
    pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    return {(i, j, d): rows.get(min(d, 64-d), [0]*6)[k]
            for k, (i, j) in enumerate(pairs) for d in range(0, 65, 2)}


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
    t = defaultdict(int)
    hist = {}
    if stream is None:  # Fast arithmetic check from the two printed tables.
        hist = printed_histogram()
        for i, j, k in triples:
            t[i, j, k] = table[pairs.index(tuple(sorted((i, j))))][k]*23998464
    for line in (() if stream is None else stream):
        if line.startswith("D "):
            i, j, d, v = map(int, line.split()[1:])
            key = i-1, j-1, d
            check(key not in hist and v >= 0)
            hist[key] = v
            continue
        i, j, k, v = map(int, line.split())
        key = (i-1, j-1, k-1)
        check(key in triples and key not in t)
        check(v == table[pairs.index(tuple(sorted(key[:2])))][k-1])
        t[key] = v*23998464
    check(sorted(t) == triples and sum(t.values()) == 157168473449103986688)
    m = [119992320, 671956992, 1919877120]
    check(hist == printed_histogram())
    full = {}
    for i, j in pairs:
        check(sum(hist[i, j, d] for d in range(0, 65, 2)) == 2*m[j])
        for d in range(0, 65, 2):
            check(hist[i, j, d] == hist[i, j, 64-d])
            full[i, j, d] = full[j, i, d] = hist[i, j, d]*2*m[i]
    q, r = [422998, 830999, 1000000], [986342, 995871, 1000000]
    mean = certify(t, m, q, r, 2529029219770368, 21367980292)
    shell_entries(t, m, full)
    for k in (3, 4):
        # Linear coefficient for a new class of unit total mass and tilt 10^6.
        a = [Fraction(u*v) for u, v in zip(q, r)] + [0, 0]
        b = [Fraction(u, v*v) for u, v in zip(q, r)] + [0, 0]
        a[k], b[k] = Fraction(10**6, m[k]), Fraction(1, 10**12*m[k])
        linear = sum(a[x]*a[y]*b[z]*v for (x, y, z), v in t.items()
                     if (x, y, z).count(k) == 1)
        check(Fraction(749, 1000) < linear/(3*mean) < Fraction(3, 4))
    certify(t, m, [42254700000, 83091300000, 10**11, 199585, 302377],
            [986359, 995878, 10**6, 822350, 858479], 253268998062970978816, 21368717814)
    return t


def certify(t, m, q, r, expected, digits):
    I = range(len(m))
    mass = sum(a*b for a, b in zip(m, q))
    check(mass == expected)
    cost = sum(Fraction(q[k], r[k]**2) *
               sum(t[i, j, k]*q[i]*r[i]*q[j]*r[j] for i in I for j in I)
               for k in I)
    ratio = mass**3/cost
    print("P", ratio)
    rate(63, mass, cost, digits)
    upper = ratio*Fraction(10**11+1, 10**11)
    ceiling(t, m, r, upper)
    rate(63, mass, mass**3/upper, digits)
    return cost/mass


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--tables"]:
        bent(None)
    elif len(sys.argv) == 1:
        elementary()
        shortened()
        bent(sys.stdin)
    else:
        raise SystemExit("usage: intervals.py [--tables]")
