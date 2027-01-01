"""Exact binary-code tests from BINARY_MOMENTS.md. Python 3, standard library.

The spectral certificates require the local lemma checked by check_binary_triangles.cpp.
The optional search for multipliers lives in generate_binary_moments.py.
"""

import argparse
from functools import cache
from math import comb as C, prod


def kraw(n, j, d):
    return sum((-1)**i*C(d, i)*C(n-d, j-i) for i in range(j+1))


def cubics(n, d, size):
    """Yield (slack, second root distance, coefficients, number of odd columns).
    For even sizes take the largest slack across possible column parities.
    """
    for k in range(d+2, n-1, 2):
        x, y, z = n-2*d, n-2*k, n-2*k-4
        c = (-n*(x+y+z)-x*y*z, 3*n-2+x*y+x*z+y*z, -2*(x+y+z), 6)
        if c[0] <= 0 or min(c[1:]) < 0:
            continue
        def value(t):
            return prod(n-2*t-u for u in (x, y, z))
        for t in range(n+1):
            assert value(t) == sum(v*kraw(n, j, t) for j, v in enumerate(c))
            if t >= d and t % 2 == 0:
                assert value(t) <= 0
        budget = size*(value(0)-size*c[0])
        if size % 2:
            yield budget-sum(c[i]*C(n, i) for i in (1, 2, 3)), k, c, 0
        else:
            def floor(w):
                return 4*sum(c[i]*C(w, j)*C(n-w, i-j) for i in (1, 2, 3)
                             for j in range(i+1) if (size-2*j) % 4)
            loss, w = min((floor(w), w) for w in range(0, n+1, 2))
            yield budget-loss, k, c, w


@cache
def cuts(count, n, cap, target, total):
    """Lower bound sum |target-d(n-d)| at fixed degree sum via lower hull."""
    if count == 0:
        assert total == 0
        return 0
    assert 0 <= total <= count*cap
    def cost(d):
        return abs(target-d*(n-d))
    if total == count*cap:
        return count*cost(cap)
    return min((cost(d)*(count*e-total)+cost(e)*(total-count*d)+e-d-1)//(e-d)
               for d in range(total//count+1)
               for e in range(max(d+1, (total+count-1)//count), cap+1))


@cache
def internal(n, edges):
    """Odd triangles in an n-vertex graph. Use all stars and a smallest star."""
    if n < 3:
        return 0
    low = (cuts(n, n, n-1, edges, 2*edges)+2)//3
    dist = min(abs(edges-d*(n-d)) for d in range(n))
    low = max(low, min(max(i*(n-1-i), (n*i+2)//3)
                       for i in range(dist, C(n-1, 2)+1)))
    return low+(low+edges*(n-2)) % 2


def together(x, y, inside, mixed):
    if x < 3 or not y:
        return inside+mixed
    need = y*C(x, 3)-y*inside-(x-2)*mixed
    return inside+mixed+max(0, -(-need//max(y, x-2)))


def signed_cost(n, size, coeff):
    """Vertex congruences for the two cubics with inner products 3,-5,-9."""
    if (n, size, coeff) not in [(23, 149, (118, 70, 22, 6)), (27, 169, (162, 82, 22, 6))]:
        return 0
    gamma = (size-1)//4 % 2
    r = (n-15)//2
    assert all((r+kraw(n, 1, d)+kraw(n, 2, d)) % 8 == 0 for d in range(0, n+1, 2))
    for w in range(n+1):
        for edge_count in range(2):
            if (edge_count-(w if gamma else n-w)) % 2:
                continue
            for in_a in (0, 1):
                degree = (w+1-in_a) % 2
                single = 1-4*(gamma ^ in_a)
                marked = edge_count-degree
                if in_a:
                    marked = C(n-1, 2)-marked
                diff = (r-1)*(single-size)+4*(edge_count-degree-marked)
                assert diff % 16 == 8
    # Odd pair displacements flip all vertices except the two endpoints.
    assert 16*coeff[1] > 544 and 16*coeff[2] == 352 and 16*coeff[3] == 96
    assert 96*((n+2)//3) > 544
    return 544


@cache
def switch_cost(n, edges, cross, single_outside):
    """Extra internal bound when the graph has few odd degrees, or few even ones.

    Used on the complement in A, and the original graph in W when m=1.
    In both graphs degree parity differs from the constant one (W) or
    zero (complement in A) only at vertices with odd cross degree.
    """
    if n < 3 or n%2 or cross >= n:
        return 0
    best = C(n, 3)+1
    for j in range(n//2+1):
        # When m=1 exactly cross vertices in W have even internal degree.
        odd = (cross if j%2 else n-cross) if single_outside else (n-cross if j%2 else 0)
        low = max((odd+1)//2, abs(edges-j*(n-j)))
        for i in range(low, C(n-1, 2)+1):
            if n*i >= 3*best:
                break
            if (i-edges+j*(n-j)) % 2:
                continue
            # At least odd entries of the switched degree list are positive.
            pairs = min(C(i, 2), C(2*i-odd+1, 2))
            best = min(best, max((n*i+2)//3, i*(n-2)-2*pairs))
    return best


def graph_cost(m, w, a, b, c):
    """Lower bound marked triples. m vertices of class A, w of class W.
    Edge totals are a inside A, b inside W, c across (even).
    """
    k = internal(m, C(m, 2)-a)
    g = internal(w, b)
    k = max(k, switch_cost(m, C(m, 2)-a, c, False))
    if m == 1:
        g = max(g, switch_cost(w, b, c, True))
    f = cuts(m, w, w, C(w, 2)-b, c)
    i = cuts(w, m, m, a, c)
    f = max(f, (w*((w-1)*m-c)+c-m*2*b-(w-1)*c+1)//2)
    if a == 0 and m:
        i = max(i, (c % m)*(m-c % m))
    if b == C(w, 2) and w:
        f = max(f, (c % w)*(w-c % w))
    f += (f+m*(C(w, 2)-b)) % 2
    i += (i+w*a) % 2
    h = together(w, m, g, f)
    l = together(m, w, k, i)
    s = min(c, c//2+C(w, 2)-b)
    if m > 2 and s < w and s <= m-2:
        l = max(l, (w-s)*a+k+(s*(C(m, 3)-k)+m-3)//(m-2))
    # When the complement on A is a cut with even sides, every A
    # vertex has even cross degree. For complete W this gives f >= c.
    if (m >= 4 and m%2 == 0 and b == C(w, 2) and
            all(j%2 == 0 for j in range(m+1) if j*(m-j) == C(m, 2)-a)):
        zero = together(w, m, g, max(c, f))+l
        positive = h+together(m, w, max(k, m-2), i)
        return max(h+l, min(zero, positive))
    return h+l


def odd_screen(n, size, coeff):
    """Minimum excess lower bounds in the n+1 classes, for odd n and size."""
    assert n % 2 and size % 2 and min(coeff) >= 0
    extra = signed_cost(n, size, coeff)
    sigma = 2-size % 4
    gamma = ((size-sigma)//4) % 2
    for m in range(n+1):
        w = n-m
        singles = w if gamma else m
        best = None
        for a in range(C(m, 2)+1):
            for b in range(C(w, 2)+1):
                if (a+b-singles-gamma*C(n+1, 2)) % 2:
                    continue
                floor = extra+8*(coeff[1]*singles+coeff[2]*(a+b))
                if best is not None and floor >= best:
                    continue
                for c in range(0, m*w+1, 2):
                    if (w%2 == 0 and 2*b+c < w) or (m%2 == 0 and 2*a+c < m):
                        continue
                    cost = floor+8*coeff[2]*c
                    if best is not None and cost >= best:
                        break
                    cost += 8*coeff[3]*graph_cost(m, w, a, b, c)
                    best = cost if best is None else min(best, cost)
        yield best


def screen(n, d, size, graph=False):
    if not (4 <= d <= n and d%2 == 0 and size >= 1):
        raise ValueError('require n >= even d >= 4 and positive cardinality')
    candidates = list(cubics(n, d, size))
    if not candidates:
        print(n, d, size, 'no admissible cubic')
        return
    remaining = None
    slack, k, c, _ = min(candidates)
    print(n, d, size, 'roots', (d, k, k+2), 'coefficients', c, 'slack', slack)
    if graph and n%2 and size%2 and slack >= 0:
        lower = list(odd_screen(n, size, c))
        print('  excess lower bounds by m', lower)
        remaining = [i for i, v in enumerate(lower) if v is not None and v <= slack]
        print('  not excluded', remaining)
        if not remaining:
            slack = -1
    print('  excluded' if slack < 0 else '  inconclusive')
    return remaining


def profiles(size):
    """n=22, d=10. Output t,a,b,g, twice r, z and twice R."""
    for g in (0, 4, 5, 6):
        for b in range({0: 8, 4: 5, 5: 1, 6: 1}[g]):
            for a in range(size-b-int(g != 0)):
                if (g == 6 and a) or (b == 7 and a > 9):
                    continue
                z = 22**2+4*(size-1)-22*size+16*(2*a+6*b+g*(g-1))
                for t in range(size-b-a-int(g != 0)):
                    r2 = 10+size-2*(t+2*a+3*b+g)
                    if b == 7:
                        bonus = max({8: 4, 9: 18}.get(a, 0),
                                    3*t+{7: -12, 8: -3, 9: 12}.get(a, -30))
                    elif b == 6:
                        bonus = 2*max(0, 4*a-41)
                    elif b == 5:
                        bonus = 2*max(0, a-13)
                    elif b == 4 and g == 4:
                        bonus = 2*max(0, a-9)
                    else:
                        bonus = 0
                    yield t, a, b, g, r2, z, bonus


def energy_range(size):
    # Compute the maximum directly, cancelling r on complements.
    upper = size*max(z+(0 if g == 6 else 8*r2)
                     for _, _, _, g, r2, z, _ in profiles(size))
    lower = 462 if size%2 else 880 if size%4 else 0
    return range(lower, upper+1)


def covered(size, cert, energies):
    """Multipliers are integers with common denominator D. No floating point."""
    D, u, y, A, H, Q = cert
    if (not all(type(v) is int for v in cert) or D <= 0 or u < 0 or
            y < 2*u or Q < 0 or 4*H < size*Q):
        return set()
    least = None
    for t, _, b, g, r, z, bonus in profiles(size):
        v = y if g == 4 else 0
        X = 2*u*t+60*u*b+14*v
        Y = u*(t+6*b)+v
        W = u*u*(t+36*b)+v*v
        # 88 D^2 times L-Az-Hr+Qr^2. The variable r holds twice the row sum / 4.
        L = 4*(D*z+X)**2+88*(-20*W-2*Y*Y+2*D*(
            (8*r-4*size-80)*Y+(size-40)*X+64*u*bonus))
        gap = L-22*D*(4*A*z+2*H*r-Q*r*r)
        least = gap if least is None else min(least, gap)
    floor = 22*(size%2)
    result = set()
    for E in energies:
        if (4*H-size*Q)**2 < E*Q*Q:
            continue
        left = size*least+88*D*(A-size*D)*E+floor*11*D*(4*H-size*Q)//2
        right = 88*D*D*E+floor*11*D*Q//2
        if left > 0 and left*left > E*right*right:
            result.add(E)
    return result


# D, u, y, A, H, Q. Divide the last five integers by D.
CERTIFICATES = [
    [100000, 105022, 1371878, 12235019, 209492640, 5875182],
    [100000, 113856, 1491371, 13327690, 228871919, 6743804],
    [100000, 123388, 1619406, 14524295, 250169476, 7786514],
    [100000, 156684, 2227082, 18995854, 326878675, 9076345],
    [100000, 369563, 4538026, 50063576, 935632159, 24034778],
    [100000, 581395, 6282979, 100678580, 1872841455, 28758148],
]


def controls():
    """Compare small graphs with literal triangle counts, and charge whole triangles."""
    from itertools import combinations, combinations_with_replacement, permutations
    # In units of u, pay for every eligible centre, even for an unrealizable triangle.
    prices = {1: 1, 3: 6, 4: 2}
    charges = {(2, 2, 1): 8, (2, 3, 1): 24, (2, 3, 2): 24,
               (2, 4, 1): 8, (1, 3, 1): 12, (1, 3, 2): 12,
               (1, 3, 3): 12, (1, 2, 1): 4}
    for sides in combinations_with_replacement(range(7), 3):
        value = sum(prices.get(a, 0)*b*c for a, b, c in permutations(sides))
        cost = sum(charges.get((a, b, c), 0)*(1 if a == b else 2)
                   for a, b, c in permutations(sides))
        assert 2*value >= cost
    for m in range(6):
        w = 5-m
        pairs = list(combinations(range(5), 2))
        for mask in range(1 << len(pairs)):
            edges = {p for j, p in enumerate(pairs) if mask >> j & 1}
            if any((sum(i in e for e in edges)+w+(i >= m)) % 2 for i in range(5)):
                continue
            a = sum(j < m for i, j in edges)
            b = sum(i >= m for i, j in edges)
            actual = sum((sum(i < m for i in t)+sum(e in edges for e in combinations(t, 2))) % 2
                         for t in combinations(range(5), 3))
            assert graph_cost(m, w, a, b, len(edges)-a-b) <= actual
    # Seven nonzero simplex words padded by two zeros, size 7 at (9,4).
    words = [sum(((u & i).bit_count() % 2) << (i-1) for i in range(1, 8))
             for u in range(1, 8)]
    assert min((u ^ v).bit_count() for u, v in combinations(words, 2)) == 4
    candidates = list(cubics(9, 4, 7))
    assert candidates
    for slack, _, coeff, _ in candidates:
        assert min(x for x in odd_screen(9, 7, coeff) if x is not None) <= slack


def replay():
    controls()
    energies = set(energy_range(81))
    assert len(list(profiles(81))) == 41006 and energies == set(range(462, 6967))
    assert not covered(81, [1, 1, 1, 0, 0, 0], energies)
    assert not covered(81, [1, 0, 0, 0, 0, 0], energies)
    for cert in CERTIFICATES:
        valid = covered(81, cert, energies)
        assert valid
        print(cert, 'covers', len(valid), 'energies from', min(valid), 'to', max(valid))
        energies -= valid
    assert not energies, sorted(energies)[:10]
    print('All 41006 profiles and 6505 energies covered')
    for args in [(21,10,45), (22,10,81), (23,10,149), (24,10,268),
                 (25,12,53), (26,12,96), (27,12,170), (27,12,169),
                 (28,12,288), (28,12,287), (28,12,286)]:
        expected = {(23,10,149): [0,1,2,3,19,20,21,22,23], (27,12,169): [0]}
        residual = screen(*args, graph=args in expected)
        if args in expected:
            assert residual == expected[args]


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parameters', nargs='*', type=int, help='n d M, or omit to replay')
    parser.add_argument('--graph', action='store_true', help='refine at odd n and odd M')
    args = parser.parse_args()
    if args.parameters:
        if len(args.parameters) != 3:
            parser.error('pass n d M')
        screen(*args.parameters, graph=args.graph)
    else:
        replay()
