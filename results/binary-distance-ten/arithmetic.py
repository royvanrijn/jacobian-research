"""Integer and rational checks for both lengths. Python 3.10+, standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

signs = (-1, 1)


def check(test):
    if not test:
        raise ArithmeticError("failed comparison")


def triangles():
    # Charge all three vertices. The vertex between sides p and q
    # sees the opposite side d. A unit here is 8u, with u=1, y=2.
    prices = {12: 1, 16: 6, 18: 2}

    def credit(p, q, d):
        if p > q:
            return credit(q, p, d)
        if p == q == 14 and d == 12:
            return 8
        if (p, q) == (14, 16) and d in (12, 14):
            return 24
        if (p, q) == (14, 18) and d == 12:
            return 8
        if (p, q) == (12, 16) and d in (12, 14, 16):
            return 12
        if (p, q) == (12, 14) and d == 12:
            return 4
        return 0

    for a, b, c in product(range(10, 23, 2), repeat=3):
        triple = [(a, b, c), (b, c, a), (c, a, b)]
        supply = sum(prices.get(d, 0)*(p-10)*(q-10)//2 for p, q, d in triple)
        check(sum(credit(*t) for t in triple) <= supply)


def length22():
    from math import isqrt
    triangles()
    rows = []
    for far, b, a in product((0, 18, 20, 22), range(8), range(81)):
        if far == 18 and b > 4 or far >= 20 and b or far == 22 and a:
            continue
        if b == 7 and a > 9:
            continue
        for t in range(81-a-b-bool(far)):
            ns = {10: 80-t-a-b-bool(far), 12: t, 14: a, 16: b}
            if far:
                ns[far] = 1
            r = F(22+sum(n*(22-2*w) for w, n in ns.items()), 4)
            z = 22**2-81*22+sum(n*(22-2*w)**2 for w, n in ns.items())
            check(z+16*r <= 86 if far != 22 else z == -498)
            credit = 0
            if b == 4 and far == 18:
                credit = a-9
            if b == 5:
                credit = a-13
            if b == 6:
                credit = 4*a-41
            if b == 7:
                credit = max({8: 2, 9: 9}.get(a, 0),
                             F(3*t, 2)+{7: -6, 8: F(-3, 2), 9: 6}.get(a, -15))
            rows.append((r, z, t, b, int(far == 18), max(credit, 0)))
    check(len(rows) == 41006)
    data = [
        (1149, 105022, 1371878, 12235019, 209492640, 5875182),
        (1428, 113856, 1491371, 13327690, 228871919, 6743804),
        (2257, 123388, 1619406, 14524295, 250169476, 7786514),
        (3976, 156684, 2227082, 18995854, 326878675, 9076345),
        (5582, 369563, 4538026, 50063576, 935632159, 24034778),
        (6966, 581395, 6282979, 100678580, 1872841455, 28758148)]
    left = 462
    for right, *values in data:
        u, y, A, H, Q = [F(n, 100000) for n in values]
        check(y >= 2*u >= 0 and Q >= 0)

        def trial(r, z, t, b, f, R):
            X = 2*t*u+10*6*b*u+14*y*f
            Y = t*u+6*u*b+y*f
            W = t*u*u+b*(6*u)**2+f*y*y
            return ((z+X)**2/22-20*W-2*Y*Y+
                    2*((16*r-404)*Y+41*X+128*u*R)-A*z-H*r+Q*r**2)

        c = min(trial(*p) for p in rows)
        # Upper approximation of the radical on a grid with step 10^-12.
        def lower(E):
            U = 81+F(isqrt(E*10**24)+1, 10**12)
            check(4*H >= Q*U)
            return 81*c+(A-U)*E+F(11, 2)*(H-Q*U/4)

        gap = min(lower(E) for E in range(left, right+1))
        check(gap > 0)
        print("length 22:", len(rows), "rows, energies", left, right,
              "minimum c", c, "positive margin", gap)
        left = right+1
    check(left == 6967)



def polynomials():
    # Evaluate by multiplying actual coordinate signs. For the weighted
    # identity it suffices to test one coordinate of each sign.
    for d in range(24):
        row = [-1]*d + [1]*(23-d)
        x, y, z = (sum(prod(t) for t in combinations(row, j)) for j in (1, 2, 3))
        p = 118 + 70*x + 22*y + 6*z
        check(p == (x-3)*(x+5)*(x+9))
        if d in range(10, 23, 2):
            check(p == 0 if d in (10, 14, 16) else p <= -128)
        h = 4+x+y
        check(2*h == (x-3)*(x+5))
        if d in (0, 10, 14, 16):
            check(h == {0: 280, 16: 24}.get(d, 0))
        for sign in set(row):
            tail = row.copy()
            tail.remove(sign)
            check(sign*h == 1+x+3*sign+sign*(sum(tail)+sum(i*j for i, j in combinations(tail, 2))))
    check(150*((23-3)*(23+5)*(23+9)-118*150) == 33000)


def parity():
    # A parity class contributes its minimum square for every subset
    # containing an even number of odd columns. Compute by convolution.
    budgets = {}
    for m in range(1, 24, 2):
        n = 23-m
        cost = sum(4*c*sum(comb(n, j)*comb(m, k-j) for j in range(0, k+1, 2))
                   for k, c in enumerate((0, 70, 22, 6)))
        r = 33000-cost
        if r < 0:
            continue
        budgets[m] = r
        for w in range(1, n+1):
            check(1120*w > r or 96*w*comb(n-w, 3) > (r-1120*w)*(n-3))
        edges = [b for b in range(1+3*(r//96)//n) if 96*b*(n-1-b) <= r]
        check(edges == (list(range(5)) if n == 22 else [0]))
    check(budgets == {1: 6848, 3: 1472})
    # Recover residues from all possible triple tables modulo four.
    # Redistributing groups of four changes no signed sum mod 8.
    patterns = list(product(signs, repeat=3))
    for cells in product(range(4), repeat=8):
        if (150-sum(cells)) % 4:
            continue
        counts = list(cells)
        counts[0] += 150-sum(counts)
        def char(*coords):
            return sum(c*prod(p[i] for i in coords) for p, c in zip(patterns, counts))
        x, y, z = map(char, range(3))
        xy, xz, yz = char(0, 1), char(0, 2), char(1, 2)
        t = char(0, 1, 2)
        check((150+x+y+z+xy+xz+yz+t) % 8 == 0)
        if x % 4 == y % 4 == z % 4 == 0:
            check(t % 8 == (x+y+z+xy+xz+yz+6) % 8)
        if x % 8 == 2 and y % 8 == z % 8 == 0:
            b = (yz+2)//4 % 2
            check(t % 8 == (2*(-1)**((b+xy//4+xz//4) % 2)) % 8)
            check((150-y-z+yz)//4 % 2 == (1+b) % 2)
            check((150-x-y+xy)//4 % 2 == (1+xy//4) % 2)
    for s in range(-150, 151):
        for t in (-2, 2):
            if (s-t) % 8 == 0:
                check(s*s-4 >= 32*((s-t)//8)**2)
    check(20-1472//96 >= 5 and 256 % 24)
    check(3*((150-6-3*6-15+7)//8)-2*(1472//256) > 2*10)
    check(min(352*(22-2*b)+96*b*(21-b) for b in range(5)) > 6848)
    for t in range(-22, 23, 2):
        a = 1 if t % 4 == 0 else -1
        check((342+2*a-t*t) % 8 == 0)
        for bracket in range(-4, 5):
            if a == 1 and (344-t*t+4*bracket) % 48 == 24:
                check(abs(bracket) == 4)
    print("length 23: residual budgets", budgets)


def empty_graph():
    # Enumerate feasible coefficient costs after eliminating the single sums.
    check(6848-6720 < 192)
    check(2*((6848-4480)//256) < (150-6-8-8)//4)
    check(4480+21*2*96 > 6848 and 2240+22*2*96+512 > 6848)
    cases = []
    for q, b, g, u in product(range(5), range(10), range(36), range(18)):
        cost = 1408*q+704*b+192*g+384*u
        degree = q+2*b+2*g+3*u
        if cost <= 6848 and degree >= 22 and degree % 2 == 0 and q+b >= 2:
            # At most (degree-22)/2 columns can have odd degree >1.
            cases.append(((6848-cost)//256, 22-(degree-22)//2))
    check(max(e for e, _ in cases) <= 14 and min(k for _, k in cases) >= 2)
    for c, a, y, t in product(range(8), signs, signs, range(-22, 23, 2)):
        if c % 2 != (a == 1):
            continue
        for s in range(-6, 7):
            if (-32-(1-a)//2*y*t+2*s-6*c) % 12 == 0:
                check((s-(1 if a == 1 else -2+y*t//2)) % 6 == 0)
    check([s for s in range(-2, 3, 2) if s % 6 == 2] == [2])
    check(76-28 > (76+4)//2 and 76+(74+2)//2-28 > (150+8)//2)


def sparse_graph():
    # Derive the number of marked triples from a graph, then spend the
    # remaining budget in all orders of the integer variables.
    check(32*2496*(F(1, 704)+F(1, 192)) < 24**2)
    for q, r, x, y, z in product(signs, repeat=5):
        if abs((q+x)*y+(r+x)*z) == 4:
            check(q == r == x)
    margins = []
    for edges in ([(0, 1), (0, 2)], [(0, 1), (2, 3)],
                  [(0, 1), (1, 2), (2, 3), (0, 3)]):
        ends = [i for pair in edges for i in pair]
        j = len(set(ends))
        odd = sum(ends.count(v) % 2 for v in set(ends))
        marked = sum(sum(i in t and k in t for i, k in edges) % 2
                     for t in combinations(range(22), 3))
        r = 6848-352*odd-96*marked
        if len(edges) == 4:
            check(r < 0)
            continue
        check(r == (2496 if j == 3 else 1600))
        for p in (0, -1):
            for e in range(r//256+1):
                for u in range(r//384+1):
                    for g in range(r//192+1):
                        free = r-2240*abs(p)-256*e-384*u-192*g
                        for s in range(int(j == 3 and p == 0), free//704+1):
                            margins.append(22-j-2*s-3*u-g-2*e)
                            possible = [a for a in range(-odd-4, odd+5)
                                        if (a+2*p-32) % 12 == 6]
                            check(possible == [2-2*p])
    check(len(margins) == 234 and min(margins) > 2)
    print("two-edge tuples", len(margins), "minimum surviving rank", min(margins))


if __name__ == "__main__":
    length22()
    polynomials()
    parity()
    empty_graph()
    sparse_graph()
