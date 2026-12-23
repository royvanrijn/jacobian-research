"""Finite controls for HECKE_WITT.md. Run from this directory or by path."""
from itertools import combinations, product
from math import gcd
from functools import reduce
from operator import xor

from check_selmer_inverse import Q, witnesses


def norm_poly(values):
    coeff = [1]
    for v in values:
        coeff.append(0)
        for i in range(len(coeff) - 1, 0, -1):
            coeff[i] -= v * coeff[i-1]
    return coeff


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            j = row.bit_length()
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    return len(pivots)


def dim(points):
    return rank(2*v + 1 for v in points) - 1


def sign(u, v):
    return 1 - 2 * ((u & v).bit_count() & 1)


def spectrum(points, s):
    return [sum(sign(u, v) for v in points) for u in range(1 << s)]


def examples():
    assert Q == (41, 97, 337, 353, 433)
    obs = witnesses()
    assert obs == [(2069, 11), (907, 3), (197, -15), (449, 15), (677, -1)]
    for h in range(1, 8):
        m = 1 << h
        half = m // 2
        common = [m, 2*m, 3*m]
        v = list(range(half)) + common
        w = list(range(half, m)) + common
        assert (dim(v), dim(w)) == (h+1, h+2)
        assert dim(v[:-1]) == dim(w[:-1])
        sv, sw = (spectrum(t, h+2) for t in (v, w))
        assert [(u, x-y) for u, (x, y) in enumerate(zip(sv, sw)) if x != y] == [
            (half+i*m, m) for i in range(4)]
        diffs = []
        for u in range(1 << (h+2)):
            f, g = (norm_poly(sign(u, x) for x in t) for t in (v, w))
            diffs.extend(a-b for a, b in zip(f, g))
        assert gcd(*diffs) == m
        if h == 3:
            assert reconstruct(sv, 7) == (5, 4)
            assert reconstruct(sw, 7) == (4, 5)
            assert obs[2][1]*(sv[4]-sw[4]) == -120
            # A common mixed expression in the five good Hecke generators.
            def test(x):
                a, b, c, d, e = (t*sign(1 << i, x) for i, (_, t) in enumerate(obs))
                return (a+b)*d + c*e + 2*c - a*b*e
            f, g = (norm_poly(map(test, t)) for t in (v, w))
            assert all((a-b) % m == 0 for a, b in zip(f, g))
            print("431 packets mod 8:", v, w, "first trace difference at 197:", -120)
        print("precision", h, "size", len(v), "dimensions", dim(v), dim(w))


def small_cases():
    # The six-point frame has a single affine type. Enumerate the rest in F2^4.
    types = set()
    for pts in combinations(range(16), 6):
        cols = [2*v + 1 for v in pts]
        gram = [reduce(xor, (v for v in cols if v >> i & 1), 0) for i in range(5)]
        d = dim(pts)
        assert rank(gram) == 2*d-4
        zero = reduce(xor, pts) == 0
        if d == 4:
            assert zero == all(reduce(xor, sub) for sub in combinations(pts, 4))
        types.add((d, zero))
    assert types == {(3, False), (4, True), (4, False)}
    for pts in combinations(range(16), 4):
        assert (dim(pts) == 2) == (reduce(xor, pts) == 0)
    print("four- and six-point Gram checks:", types)


def square():
    # Work in Z[r] with r^2=r+1, on all eight sign branches.
    def mul(x, y):
        a, b = x
        c, d = y
        return a*c+b*d, a*d+b*c+b*d

    f = [(1, 0)]
    trace = [0, 0]
    for g, i, j in product((1, -1), repeat=3):
        a = (1, 2) if g == 1 else (-3, 0)
        val = tuple(x*(i-1)*(j-1) for x in a)
        trace = [x+g*y for x, y in zip(trace, val)]
        f.append((0, 0))
        for t in range(len(f)-1, 0, -1):
            f[t] = tuple(x-y for x, y in zip(f[t], mul(val, f[t-1])))
    assert f == [(1, 0), (8, -8), (-48, -96)] + [(0, 0)]*6
    assert tuple(x % 16 for x in trace) == (0, 8)
    print("67 square:", f[:3], "trace against old sign:", trace)


def ramified():
    # B=Z2[pi], pi^2=2. A=B[C2]. Direct characteristic polynomials.
    def mul(x, y):
        a, b = x
        c, d = y
        return a*c+2*b*d, a*d+b*c

    def factors(x):
        a, b, c, d = x
        return ((a+c, b+d), (a-c, b-d))

    for h in (1, 2, 3):
        m = 1 << h
        base = list(product(range(m), repeat=2))
        def invisible(pair, prec):
            a, b = pair
            return (2*a) % prec == (a*a-2*b*b) % prec == 0

        old = {x for x in base if all(invisible(mul(x,y), m) for y in base)}
        if h == 2:
            assert old == {x for x in base if not any(t % 2 for t in x)}
        small = max(2, m//2)
        old_small = {x for x in base if all(invisible(mul(x,y), small) for y in base)}
        # Cache the determinant on each of the m^4 elements of the order.
        vectors = list(product(range(m), repeat=4))
        def poly(x):
            (a,b), (c,d) = factors(x)
            s, t = a*a-2*b*b, c*c-2*d*d
            return (-2*(a+c), s+t+4*a*c, -2*(a*t+c*s), s*t)

        zeros = {tuple(tuple(t % m for t in branch) for branch in factors(x))
                 for x in vectors if all(t % m == 0 for t in poly(x))}
        # For a fixed x all branch pairs xy come from the image of the sign
        # evaluation lattice, including the parity restriction between signs.
        tests = {tuple(tuple(t % m for t in branch) for branch in factors(y))
                 for y in vectors}
        def verify(x):
            a, b = factors(x)
            return all(((e % m, f % m), (g % m, i % m)) in zeros
                       for c, d in tests for e, f in [mul(a, c)] for g, i in [mul(b, d)])

        observed = {x for x in vectors if verify(x)}
        predicted = {(a,b,c,d) for a,b,c,d in vectors
                     if ((a+c) % m, (b+d) % m) in old_small
                     and (4*c) % m == (8*d) % m == 0}
        assert observed == predicted
        print("ramified sign extension mod", m, "invisible:", len(observed), "of", len(vectors))


def projected():
    """Recover regular determinants using just the p-power coefficients of P_p star F."""
    from fractions import Fraction

    def typical(values, p, d, m):
        # Exponential recurrence on the integral lift. Exact divisions before reduction.
        a = [Fraction(1)]
        for n in range(1, d+1):
            t, total = 1, 0
            while t <= n:
                total -= a[n-t]*sum(v**t for v in values)
                t *= p
            assert (total/n).denominator % p != 0
            a.append(total/n)
        return [v.numerator*pow(v.denominator, -1, m) % m for v in a]

    def multiply(left, right, m):
        return [sum(left[i]*right[n-i] for i in range(n+1)) % m
                for n in range(len(left))]

    def recover(values, p, h):
        d, m = len(values), p**h
        unit = [1] + [0]*d
        proj = typical([1], p, d, m)
        answer = unit
        for j in range(1, d+1):
            if j % p == 0:
                continue
            full = typical([v**j for v in values], p, d//j, m)
            s = unit
            t = 1
            while j*t <= d:
                # The only use of the input series is full[t] for t a p-power.
                a = (s[j*t]-full[t]) % m
                term = [0]*(d+1)
                for i in range(d//(j*t)+1):
                    term[i*j*t] = proj[i]*pow(a,i,m) % m
                s = multiply(s, term, m)
                t *= p
            assert s[::j] == full
            # Binomial coefficients of 1/j make sense modulo m.
            z = s[:]
            z[0] = 0
            power = unit
            root = unit[:]
            c = Fraction(1)
            for i in range(1, d//j+1):
                c *= (Fraction(1, j)-(i-1))/i
                power = multiply(power, z, m)
                scalar = c.numerator*pow(c.denominator, -1, m) % m
                root = [(x+scalar*y) % m for x, y in zip(root, power)]
            answer = multiply(answer, root, m)
        assert answer == [v % m for v in norm_poly(values)]

    for p in (2, 3, 5):
        for h in range(1, 5):
            for values in ((1,)*8, (-3, 1, 0, 4, 12, 2, 3, 4, 6), (0, 0, 0, 0, 0, 0, 4, 4)):
                recover(values, p, h)
    print("projector reconstructions:", 36)



def reduce_traces(traces, words, modulus, rhs=()):
    """Triangularise the trace matrix with minimum-valuation pivots.

    Column indices are sign words. Each new column uses only the corresponding
    original column and earlier pivots. The retained original columns therefore
    generate the image. Carry any RHS columns along by the same row operations.
    """
    axes = list(range(len(words)))
    matrix = [[traces[i ^ j] % modulus for j in [*words, *rhs]] for i in words]
    exponents = []
    for k in range(len(words)):
        tail = range(k, len(words))
        pivot = min(((x & -x, i, j) for i in tail for j in tail
                     if (x := matrix[i][j])), default=None)
        if pivot is None:
            break
        d, i, j = pivot
        exponents.append(d.bit_length()-1)
        axes[k], axes[j] = axes[j], axes[k]
        matrix[k], matrix[i] = matrix[i], matrix[k]
        for row in matrix:
            row[k], row[j] = row[j], row[k]
        inv = pow(matrix[k][k]//d, -1, modulus)
        matrix[k] = [x*inv % modulus for x in matrix[k]]
        for i in range(k+1, len(words)):
            multiplier = matrix[i][k]//d
            matrix[i] = [(x-multiplier*y) % modulus for x, y in zip(matrix[i], matrix[k])]
    return exponents, axes[:len(exponents)], matrix


def recover_table(traces, basis, modulus):
    n = len(basis)
    rhs = [x ^ y for x, y in product(basis, repeat=2)]
    _, axes, matrix = reduce_traces(traces, basis, modulus, rhs)
    table = []
    # Each solve is unique modulo two once all pivots are visible.
    for j in range(n, n+n*n):
        coeff = [0]*n
        for i in range(n-1, -1, -1):
            row = matrix[i]
            value = (row[j]-sum(row[l]*coeff[axes[l]] for l in range(i+1, n))) % modulus
            assert value % row[i] == 0
            coeff[axes[i]] = value//row[i]
        table.append(sum((c & 1) << i for i, c in enumerate(coeff)))
    return table


def reconstruct(traces, d):
    # Only traces of sign words and rank enter. There is no point labelling.
    for h in range(1, 16):
        powers, basis, _ = reduce_traces(traces, range(len(traces)), 1 << h)
        if len(powers) == d:
            break
    assert len(powers) == d and max(powers)+1 == h
    table = recover_table(traces, basis, 1 << h)
    for extra in range(1, 4):
        assert recover_table(traces, basis, 1 << (h+extra)) == table

    def multiply(x, y):
        value = 0
        for i, j in product(range(d), repeat=2):
            if (x >> i) & (y >> j) & 1:
                value ^= table[i*d+j]
        return value

    vectors = [1 << i for i in range(d)]
    for x, y, z in product(vectors, repeat=3):
        assert multiply(multiply(x, y), z) == multiply(x, multiply(y, z))
    for x, y in product(vectors, repeat=2):
        assert multiply(x, y) == multiply(y, x)
        assert multiply(1 << basis.index(0), x) == x
    # All sign words have residue one. Differences with the first span the radical.
    e = d-1-rank(multiply(i ^ 1, j ^ 1) for i, j in product(vectors, repeat=2))
    print("trace reconstruction: exponents", powers, "precision", h, "dimension of tangent", e)
    return h, e



if __name__ == "__main__":
    projected()
    square()
    assert reconstruct([8]+[0]*7, 8) == (4, 3)
    ramified()
    small_cases()
    examples()
