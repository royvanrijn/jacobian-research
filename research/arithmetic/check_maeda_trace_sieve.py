"""Exact controls for MAEDA_TRACE_SIEVE.md. CPython 3.12 and python-flint 0.9.0."""

from bisect import bisect_left, bisect_right
from itertools import combinations, product
from math import comb, isqrt, prod

from flint import nmod_mat

from check_maeda_projectors import Matrix, gram, hecke, require
from check_maeda_square_zero import smith, val

K, D = 128, 10
# Common scale p^E on the line projectors, and trace precision.
PARAMETERS = {2: (36, 38), 3: (13, 17), 7: (2, 10), 17: (0, 4), 19: (0, 5)}


def operators():
    ops = hecke(K, [2, 3, 5, 7])
    identity = Matrix([[int(i == j) for j in range(D)] for i in range(D)])
    t = ops[2]
    ops[1] = identity
    ops[4] = t*t - 2**127*identity
    ops[6] = t*ops[3]
    ops[8] = t*ops[4] - 2**127*t
    ops[9] = ops[3]*ops[3] - 3**127*identity
    ops[10] = t*ops[5]
    return ops, gram([ops[j] for j in range(1, D+1)])


def value(poly, x):
    y = 0
    for c in reversed(poly):
        y = y*x+c
    return y


def roots(f, p, digits):
    """Descend by least significant digits until the residue root is simple."""
    def descend(poly, prefix, step):
        require(step < p**digits, "unresolved disk")
        while not any(c % p for c in poly):
            poly = [c//p for c in poly]
        derivative = [i*c for i, c in enumerate(poly)][1:]
        for x in range(p):
            if value(poly, x) % p:
                continue
            if value(derivative, x) % p:
                modulus = p
                while step*modulus < p**digits:
                    modulus *= modulus
                    x = (x-value(poly, x)*pow(value(derivative, x), -1, modulus)) % modulus
                yield (prefix+step*x) % p**digits
            else:
                shifted = [p**j*sum(comb(i, j)*poly[i]*x**(i-j)
                                    for i in range(j, D+1)) for j in range(D+1)]
                yield from descend(shifted, prefix+step*x, step*p)

    result = list(descend(f, 0, 1))
    require(len(set(result)) == D, "all ten distinct roots")
    if p == 19:
        require(result == sorted(result, key=lambda x: tuple(x//p**j % p for j in range(digits))),
                "order for the alternative at 19")
    return result


def trace(a):
    return int(sum(a.entries()[::D+1]))


def line(ops, f, x, p, digits, e, h):
    """Return p^e P_x mod p^(2e+h) by synthetic division and evaluation."""
    df = value([i*c for i, c in enumerate(f)][1:], x)
    t = val(df, p)
    require(digits >= 2*t+e+h and value(f, x) % p**(digits+t) == 0,
            "root and derivative precision")
    modulus = p**(t+e+h)
    a, b = 0*ops[1], 0
    for c in f[:0:-1]:
        b = (b*x+c) % modulus
        a = a*ops[2]+b*ops[1]
    unit = pow(df//p**t, -1, modulus)

    def entry(z):
        y, rem = divmod((int(z)*unit % modulus)*p**e, p**t)
        require(not rem, "projector scale")
        return y

    y = Matrix([[entry(z) for z in row] for row in a.tolist()])
    require(all(v % p**(2*e+h) == 0 for v in (y*y-p**e*y).entries()), "line equation")
    require((trace(y)-p**e) % p**(2*e+h) == 0, "line rank")
    require((trace(y*ops[2])-p**e*x) % p**(2*e+h) == 0, "T2 trace")
    return y


def local(ops, g, p):
    e, h = PARAMETERS[p]
    f = list(map(int, ops[2].charpoly().coeffs()))
    digits = 440 if p == 2 else 80
    xs = roots(f, p, digits)
    if p == 2:
        require(sorted(val(x, 2) for x in xs) == [3, 7, 13, 15, 17, 25, 29, 31, 33, 37],
                "dyadic slopes")
    lines = [line(ops, f, x, p, digits, e, h) for x in xs]
    require(all(v % p**(2*e+h) == 0 for v in
                (sum(lines, 0*ops[1])-p**e*ops[1]).entries()), "partition")
    invariants = smith(g, D, p)
    records = {}
    for r in range(1, D//2+1):
        choices = []
        for subset in combinations(lines, r):
            y = sum(subset, 0*ops[1])
            # Primitive scale p^a on this sum. The first coefficient of P h_d
            # is the T_d coordinate. Record whether full support is witnessed.
            v = min([e]+[val(z, p) for z in y.entries() if z])
            a = e-v
            if p != 2 and a:
                z = nmod_mat([[int(w)//p**v % p for w in row] for row in y.tolist()], p)
                q = z.rank()
                require(1 <= q <= r and (z*z).rank() == 0, "square-zero rank")
                require(all(2*a <= invariants[D-2*q+i]+invariants[D-1-i] for i in range(q)),
                        "M21 paired bounds")
                require(a <= invariants[-1] and 2*a <= sum(invariants[-2:]), "M21 and M20")
                require(all(trace(y*op) % p**e == 0 for op in ops.values()), "trace kernel")
            x2, x3 = (trace(y*ops[j]) for j in (2, 3))
            require(x2 % p**e == x3 % p**e == 0, "integral traces")
            choices.append((x2//p**e % p**h, x3//p**e % p**h, a,
                            bool(y[0, D-1] % p**(2*e+h))))
        require(max(c[2] for c in choices) == e, "attained local maximum")
        if p in (2, 3, 7):
            require(any(c[2] == e and c[3] for c in choices), "maximum at full support")
        records[r] = choices
    return records


def bound(r, j):
    return isqrt(4*r*r*j**(K-1))


def centered(z, n):
    return (z+n//2) % n - n//2


def weights(moduli):
    n = prod(moduli)
    return n, [n//m*pow(n//m, -1, m) % n for m in moduli]


def join(groups, n, radius):
    """Return all index tuples whose sum mod n has distance <= radius from 0."""
    require(len(groups) in (3, 5) and 2*radius < n, "join domain")
    # Sort the last two groups. Each query is an interval on the residue circle.
    a = sorted(((u+v) % n, i, j) for i, u in enumerate(groups[-2])
               for j, v in enumerate(groups[-1]))
    keys = [z for z, _, _ in a]
    left = groups[:-2]
    for indices in product(*(range(len(g)) for g in left[:-1])):
        x = -sum(g[i] for g, i in zip(left, indices))
        for j, y in enumerate(left[-1]):
            u = (x-y) % n
            lo, hi = u-radius, u+radius
            b = bisect_left(keys, lo)
            if 0 <= lo and hi < n:
                if b == len(a) or keys[b] > hi:
                    continue
                shifts = (0,)
            else:
                shifts = (0, n if lo < 0 else -n)
            for shift in shifts:
                start = b if shift == 0 else bisect_left(keys, lo+shift)
                for _, l, m in a[start:bisect_right(keys, hi+shift)]:
                    yield indices+(j, l, m)


def controls():
    for lists in ([[0, 0, 8], [0, 1, 21], [0, 2, 8, 22]],
                  [[2, 9], [0, 3], [8, 10], [0, 16], [1, 22]]):
        for b in (0, 1, 5, 11):
            brute = [ix for ix in product(*(range(len(g)) for g in lists))
                     if abs(centered(sum(g[i] for g, i in zip(lists, ix)), 23)) <= b]
            require(sorted(join(lists, 23, b)) == brute, "circular intervals and ties")
    # Two local factors over Z, with order {(b,c): b = c mod 3}.
    # The rank-one selector has denominator 3 and trace vector (1,0) on
    # (1,1),(0,3). Changing its second trace to one fails the denominator test.
    g = Matrix([[2, 3], [3, 9]])
    require((g.inv()*Matrix([[1], [0]])*3).numer_denom()[1] == 1, "split selector")
    require((g.inv()*Matrix([[1], [1]])*3).numer_denom()[1] != 1, "corrupt trace")


def sieve(data, precisions, g):
    primes = list(precisions)
    require(all(0 < h <= PARAMETERS[p][1] for p, h in precisions.items()), "trace precision")
    ms = [p**precisions[p] for p in primes]
    n, crt = weights(ms)
    observed = []
    for r in range(1, D//2+1):
        records = [data[p][r] for p in primes]
        lists = [[c*z[0] % n for z in group] for c, group in zip(crt, records)]
        for ix in join(lists, n, bound(r, 2)):
            selected = [group[i] for group, i in zip(records, ix)]
            x, y = [centered(sum(c*z[j] for c, z in zip(crt, selected)), n) for j in (0, 1)]
            require(all((x-z[0]) % m == (y-z[1]) % m == 0 for m, z in zip(ms, selected)),
                    "reconstructed residues")
            require(all(z[3] for z in selected), "survivor support")
            require((D*x-int(g[0, 1])*r)**2 <=
                    r*(D-r)*(D*int(g[1, 1])-int(g[0, 1])**2), "real T2 interval")
            observed.append((r, x, y, tuple(z[2] for z in selected)))
            if len(ms) == 5:
                require(abs(y) > bound(r, 3), "T3 exclusion")
                require(all(n//m <= 2*bound(r, 3)+1 for m in ms), "deleting any prime")
                alt = records[-1][0]
                u, v = (centered(w+crt[-1]*(alt[j]-selected[-1][j]), n)
                        for j, w in enumerate((x, y)))
                require(abs(u) > bound(r, 2) and abs(v) <= bound(r, 3), "switch at 19")
                require(v == 13024005919676601921008823251376, "alternative trace")
            print("residues", [(z[0] % m, z[1] % m) for z, m in zip(selected, ms)])
    print(tuple(precisions.values()), "T2 survivors", observed)
    return observed


if __name__ == "__main__":
    controls()
    ops, g = operators()
    data = {p: local(ops, g, p) for p in PARAMETERS}
    counts = [sum(comb(D, r)**t for r in range(1, D//2+1)) for t in (3, 5)]
    require(counts == [27084133, 1449732948157], "tuple counts")
    require(2**38*7**10 <= 2*bound(2, 2)+1, "every pair after lifting for ranks >= 2")
    require(2**38*3**17 <= 2*bound(1, 2)+1 and 7**9 < 3**17 < 2**38, "every pair")
    require(sieve(data, {2: 38, 3: 17, 7: 9}, g) == [
        (4, -24787606104013012992, 452257092859300012861875504, (36, 11, 2))], "three places")
    require(not sieve(data, {2: 38, 3: 17, 7: 10}, g), "one more digit")
    require(sieve(data, {2: 38, 3: 13, 7: 4, 17: 4, 19: 5}, g) == [
        (4, -64220621378058368640, -91733547800873023672670730767952, (34, 13, 2, 0, 0))],
        "five places")
    print("k=128: all tuples excluded in both final tests", counts)
