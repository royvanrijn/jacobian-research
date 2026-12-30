"""Exact four-weight bounds and product and shortening tests. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb
from pathlib import Path

from check_trifferent_pairs import K, joint, yang

HERE = Path(__file__).parent
# Values at weights 0,3,...,36. Used only in the divisible branch.
TESTS = (
    (0, 0, 0, 0, -1, 10, 0, -4, -5, -1, 0, 0, 0),
    (0, 0, 0, 0, 3, 10, -1, -5, -5, -2, 0, 0, 0),
    (0, 0, -1, -2, 4, 9, 7, -7, -10, -1, 0, 0, 0),
)


def profiles(n, weights):
    for W in combinations_with_replacement(weights, 4):
        u, remainder = divmod(sum(W), 3)
        if not remainder and W[-1] <= u <= n:
            yield W, u


def gram_price(n, W, v):
    # Sum over the 12 unordered choices {i,j}, l with l outside the pair.
    return sum(v[W[i]//3] * v[W[j]//3] * K(n, 1, W[l])
               for i, j, l in permutations(range(4), 3) if i < j)


def verify(n, case, scale, rows):
    """Check all unordered profiles. Prices and residuals are scaled integers."""
    assert scale > 0
    weights = (0, *range(3, n+1, 3 if case == "zero" else 1))
    signed = {"S3", "S4"} | {f"V{w}" for w in weights}
    positive = {"S5", "tri", "lines"}
    if (n, case) == (36, "zero"):
        positive.update(f"G{i}" for i in range(len(TESTS)))
    if case in ("four", "six"):
        positive.add("mass")
    if case == "both":
        positive.add("res2")
    for w in weights:
        for j in range(1, n-w+1):
            (signed if j <= 2 else positive).add(f"Y{w}.{j}")

    prices = {}
    for row in rows:
        key, value = row.split()
        assert key not in prices
        prices[key] = int(value)
        assert key in signed or (key in positive and prices[key] >= 0)

    def p(key):
        return prices.get(key, 0)

    @cache
    def residual(w, u):
        # Contribution of one entry before the conditional second moment.
        def y(j):
            return K(n-w, j, u-w) if j <= n-w else 0

        value = scale * (w == u)
        value -= sum(p(f"Y{w}.{j}") * y(j) for j in range(1, n-w+1))
        value -= sum(p(f"S{j}") * (3**(j-1)*y(j) - K(n, j, w))
                     for j in (3, 4, 5))
        g = K(n-3, 1, w) * y(3) if w <= n-3 else 0
        value -= p("tri") * (2*K(n, 3, w) - 9*g)
        value -= p("lines") * (8*K(n, 4, w) - 81*g)
        value -= 9 * (p("mass") * (w % 3 != 0) + p("res2") * (w % 3 == 2))
        return value

    least = None
    count = 0
    for W, u in profiles(n, weights):
        count += 1
        moment = sum(K(n, 2, w) for w in W)
        value = sum(residual(w, u) - p(f"V{w}") * (moment - K(n, 2, w))
                    for w in W)
        for i, v in enumerate(TESTS):
            if price := p(f"G{i}"):
                value -= price * gram_price(n, W, v)
        least = value if least is None else min(least, value)

    low = least - 4*144*((n-1)//4)*p("lines")
    low += 4*((4 if case == "four" else 6)*p("mass") + 2*p("res2"))
    assert low > 0
    assert (1000000 * low)**2 * 9**n > (1000083 * 4 * scale)**2 * 5**n
    print(n, case, count, "profiles, 4 * scale * P >=", low)
    return count


def verify_all(data):
    cases = {36: ("zero", "four"), 37: ("zero", "six", "both")}
    remaining = {(n, case) for n in range(28, 40)
                 for case in cases.get(n, ("any",))}
    count = 0
    for block in data.strip().split("\n\n"):
        header, *rows = block.splitlines()
        n, case, scale = header.split()
        remaining.remove((int(n), case))
        count += verify(int(n), case, int(scale), rows)
    assert not remaining and count == 54990
    assert (3**12 - 2)**2 * 9**40 >= 9**22 * 5**40


def projection(data):
    first, *rows = data.splitlines()
    n, M = 28, 3**10
    F = {}
    for row in rows:
        w, j, value = map(int, row.split())
        assert (w, j) not in F and w+j <= n and min(w, j, value) >= 0
        F[w, j] = Q(value, int(first)*M)

    def axis(t):
        return sum(F[w, j]*t**w for w, j in F if not j)

    def H(z, x, y):
        return sum(F[w, j]*z**(n-w-j)*x**w*y**j for w, j in F)

    assert axis(1) == 1
    h, z = Q(1, 2), Q(4, 5)
    lhs = H(1+2*z**3, 3*h*z**2, 1-z**3)/3**n
    rhs = axis(h)*axis(z**3)
    assert 223*rhs < 100*lhs < 224*rhs
    t = Q(1, 4)
    rhs = axis(h)*M*sum(F[w, j]*t**j for w, j in F if not w)
    assert 287*rhs < 100*H(1, h, t) < 288*rhs
    print("Projected moment ratios in (2.23, 2.24) and (2.87, 2.88)")


def geometric_products(points, rank_cap=True):
    b, r = len(points), len(points[0])
    numerator = 1
    for s in product(range(3), repeat=r):
        vals = [sum(x*y for x, y in zip(s, a)) % 3 for a in points]
        cap = r + int(not any(s)) if rank_cap else b
        numerator *= sum(3**(b-min(cap, vals.count(j))) for j in range(3))
    return numerator**2, (9*5**b)**(3**r)


def check_disjoint():
    counts = []
    for b in range(1, 8):
        total = 0
        for r in range(b):
            basis = [(0,)*r] + [tuple(int(i == j) for j in range(r)) for i in range(r)]
            rest = [a for a in product(range(3), repeat=r) if a not in basis]
            least = None
            for extra in combinations(rest, b-1-r):
                lhs, rhs = geometric_products(basis + list(extra))
                least = lhs if least is None else min(least, lhs)
                total += 1
            if least is not None:
                # The denominator depends only on b and r.
                assert least**60 * 81**(b*3**r) > rhs**60 * 125**(b*3**r)
        counts.append(total)
    assert counts == [1, 1, 2, 7, 39, 350, 4874]
    seven = [a for a in product(range(3), repeat=2) if a not in [(0, 0), (0, 1)]]
    lhs, rhs = geometric_products(seven, rank_cap=False)
    assert lhs < rhs
    print("Disjoint supports", counts, "uncapped seven-point comparison reversed")


def gram_block(n, J, p, b, j):
    """Bordered block for a normalized ordered four-weight law, constant index last."""
    G = [[0]*(n+2) for _ in range(n+2)]
    G[-1][-1] = comb(n, b)*K(n-b, j, 0)
    for a in range(n-b+1):
        G[a][-1] = G[-1][a] = p[a]*comb(n-a, b)*K(n-b, j, a)
    for W, mass in J.items():
        a, c, _, d = W
        zeros = n-sum(W)//3
        if zeros >= b:
            G[a][c] += mass*comb(zeros, b)*K(n-b, j, d)
    return G


def check_psd(G):
    assert G == list(map(list, zip(*G)))
    while G:
        pivot, *row = G[0]
        assert pivot >= 0
        if not pivot:
            assert not any(row)
        G = [[x - (Q(a*b, pivot) if pivot else 0) for x, b in zip(rest, row)]
             for a, *rest in G[1:]]


def sdp(A, variable):
    """Assemble the general fixed-spectrum SDP, without projectivity assumptions.

    variable(side, sorted_weights) returns one affine scalar per orbit, the
    probability of EACH ordered profile in it. The two sides are "C" and "D".
    Minimize objective, set zero entries to zero, require nonnegative entries
    and PSD blocks. The last output links nodes via shortening(). Direct
    expansion of the full transform is intended for small instances.
    """
    n, M = len(A)-1, sum(A)
    assert A[0] == 1 and all(isinstance(a, int) and a >= 0 for a in A)
    assert 3**n % M == 0
    transform = [sum(a*K(n, j, w) for w, a in enumerate(A)) for j in range(n+1)]
    assert all(t >= 0 and t % M == 0 for t in transform)
    B = [t//M for t in transform]
    zero, nonnegative, blocks = [], [], []
    laws, types, mixed = {}, {}, {}
    for side, counts, other in (("C", A, B), ("D", B, A)):
        p = [Q(a, sum(counts)) for a in counts]
        laws[side], types[side], mixed[side] = Counter(), Counter(), Counter()
        pairs = Counter()
        for W, u in profiles(n, [i for i, a in enumerate(counts) if a]):
            x = variable(side, W)
            nonnegative.append(x)
            for V in sorted(set(permutations(W))):
                a, c = V[:2]
                laws[side][V] = x
                types[side][(n-u, *(u-w for w in V))] = x
                pairs[a, c] += x
                for j in range(n-a+1):
                    mixed[side][a, j] += K(n-a, j, u-a)*x
        # The other five product equations follow by the imposed symmetry.
        for a, c in product(range(n+1), repeat=2):
            zero.append(pairs[a, c]-p[a]*p[c])
            y = mixed[side][a, c]
            nonnegative.extend((y, p[a]*other[c]-y))
        for b in range(n+1):
            for j in range(n-b+1):
                blocks.append(gram_block(n, laws[side], p, b, j))

    transformed = yang(types["C"])
    for key in sorted(transformed.keys() | types["D"].keys()):
        zero.append(transformed[key] - sum(B)**2*types["D"][key])
    for w, j in product(range(n+1), repeat=2):
        zero.append(M*mixed["C"][w, j] - sum(B)*mixed["D"][j, w])
    objective = sum(x for W, x in laws["C"].items() if sum(W) == 3*W[0])
    return objective, zero, nonnegative, blocks, laws["C"]


def shortening(n, b, parent, children):
    """Zero residuals in (19). Each child supplies (rank lost, normalized law)."""
    assert len(children) == comb(n, b)
    residual = Counter({W: comb(n-sum(W)//3, b)*x for W, x in parent.items()})
    for rank, child in children:
        assert 0 <= rank <= b
        for W, x in child.items():
            residual[W] -= Q(1, 9**rank)*x
    return list(residual.values())


def ordered_law(code):
    J = Counter()
    for s, x in product(code, repeat=2):
        z, *counts = joint(s, x)
        J[tuple(len(s)-z-i for i in counts)] += Q(1, len(code)**2)
    return J


def control(code):
    n, size = len(code[0]), len(code)
    dual = [v for v in product(range(3), repeat=n)
            if all(sum(a*b for a, b in zip(s, v)) % 3 == 0 for s in code)]
    counts = Counter(sum(map(bool, s)) for s in code)
    A = [counts[a] for a in range(n+1)]
    actual = {"C": ordered_law(code), "D": ordered_law(dual)}
    objective, zero, positive, blocks, law = sdp(A, lambda side, W: actual[side][W])
    assert not any(zero) and min(positive) >= 0 and law == actual["C"]
    assert objective == Q(sum(all(a or not b for a, b in zip(s, x))
                              for s, x in product(code, repeat=2)), size**2)
    for G in blocks:
        check_psd(G)
    for i, j in combinations(range(4), 2):
        pairs = Counter()
        for W, mass in law.items():
            pairs[W[i], W[j]] += mass
        for a, c in product(range(n+1), repeat=2):
            assert pairs[a, c]*size**2 == A[a]*A[c]
    for b in range(n+1):
        children = []
        for mask in combinations(range(n), b):
            short = [tuple(s[i] for i in range(n) if i not in mask)
                     for s in code if not any(s[i] for i in mask)]
            rank = next(r for r in range(b+1) if len(short)*3**r == size)
            children.append((rank, ordered_law(short)))
        assert not any(shortening(n, b, law, children))
    return actual["C"]


def check_controls():
    line = [(a, b, (a+b) % 3, (a-b) % 3) for a, b in product(range(3), repeat=2)]
    short = [s[1:] for s in line if not s[0]]
    left, right = control(line), control(short)
    assert sum(m for w, m in left.items() if 3*w[0] == sum(w)) == Q(25, 81)
    combined = Counter()
    for W, V in product(left, right):
        combined[tuple(a+b for a, b in zip(W, V))] += left[W]*right[V]
    assert control([s+x for s, x in product(line, short)]) == combined
    print("Pair products and bordered kernels passed on the line, shortening and product")


if __name__ == "__main__":
    check_controls()
    projection((HERE / "trifferent_projection.txt").read_text())
    check_disjoint()
    verify_all((HERE / "trifferent_joint.txt").read_text())
