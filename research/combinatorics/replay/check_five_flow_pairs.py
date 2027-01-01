"""Exact finite proof and controls for FIVE_FLOW_PAIRS.md. CPython 3.12.3."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb

from check_five_flow_signs import route


def require(condition):
    if not condition:
        raise ValueError("failed pairing check")


def partitions(n, least=1):
    if n == 0:
        yield ()
    for j in range(least, n+1):
        for rest in partitions(n-j, j):
            yield (j,)+rest


def numerator(parts, d):
    """Integer coefficients up to d in the product of 2**j P_j."""
    a = [1]+[0]*d
    for j in parts:
        b = [0]*(d+1)
        for k in range(j % 2, min(j, d)+1, 2):
            c = 2*comb(j, k)
            for i in range(d-k+1):
                b[i+k] += c*a[i]
        a = b
    return a


def table():
    # A second partition count by allowed largest part checks the coverage.
    counts = [1]+[0]*33
    for j in range(1, 34):
        for r in range(j, 34):
            counts[r] += counts[r-j]
    rows = [(14, 16, 2, 15, 15, 16), (17, 21, 3, 18, 225, 256),
            (22, 24, 4, 23, 1541, 2048), (25, 27, 5, 26, 2769, 4096),
            (28, 33, 6, 29, 6815, 8192)]
    total = 0
    for lo, hi, d, witness, a, b in rows:
        largest = (Fraction(0), 0)
        for m in range(lo, hi+1):
            L = 5*m-4-d
            n = m-L % 2
            checked = 0
            maximum = 0
            for parts in partitions(n):
                checked += 1
                maximum = max(maximum, sum(numerator(parts, d)))
            require(checked == counts[n])
            total += checked
            largest = max(largest, (Fraction(m*maximum, 2**n), m))
        require(largest == (Fraction(a, b), witness) and a < b)
        print(lo, hi, "deficit", d, "maximum", largest[0], "at", largest[1])
    require((64*34)**2*5**33 < 8**33 and 35**2*5 < 34**2*8)
    print(total, "partition cases and analytic tail passed")


def matching(parts):
    """Realize the given half lengths on consecutive P-pairs 2i,2i+1."""
    edges = []
    start = 0
    for j in parts:
        edges.extend((2*(start+h)+1, 2*(start+(h+1) % j)) for h in range(j))
        start += j
    return edges


def score(edges, signs):
    return sum((signs[u//2] ^ (u % 2)) != (signs[v//2] ^ (v % 2))
               for u, v in edges)


def completions(m, edges, d, fixed):
    """Number of completions of a prefix with at most d separated Q-pairs."""
    if d < 0:
        return 0
    q = {}
    for u, v in edges:
        require(u != v and u not in q and v not in q)
        q[u], q[v] = v, u
    require(all(0 <= u < 2*m and (u ^ 1) in q for u in q))
    left = set(q)
    poly = Counter({0: 1})
    while left:
        start = min(left)
        v = start
        # The state records the first vertex, current sign and changes so far.
        states = Counter((s, s, 0) for s in (0, 1))
        while True:
            left.remove(v)
            on_p = v ^ 1
            left.remove(on_p)
            after = Counter()
            for (s, sign, changes), count in states.items():
                if v//2 < len(fixed) and sign != (fixed[v//2] ^ (v % 2)):
                    continue
                for nxt in (0, 1):
                    t = changes+int(nxt != (sign ^ 1))
                    if t <= d:
                        after[s, nxt, t] += count
            states = after
            v = q[on_p]
            if v == start:
                break
        out = Counter()
        for (s, sign, changes), count in states.items():
            if s == sign:
                for a, b in poly.items():
                    if a+changes <= d:
                        out[a+changes] += b*count
        poly = out
    omitted = sum(2*i not in q for i in range(len(fixed), m))
    return sum(poly.values()) << omitted


def choose(m, tests):
    def risk(fixed):
        return sum(completions(m, edges, d, fixed) for edges, d in tests)
    fixed = ()
    require(risk(fixed) < 2**m)
    for i in range(m):
        a, b = fixed+(0,), fixed+(1,)
        require(risk(a)+risk(b) == risk(fixed))
        fixed = min((a, b), key=risk)
        require(risk(fixed) < 2**(m-i-1))
    require(all(score(edges, fixed) > d for edges, d in tests))
    return fixed


def small():
    # Check formula (5) and the prefix counts independently by brute force.
    for n in range(1, 9):
        for parts in partitions(n):
            edges = matching(parts)
            values = [(x, score(edges, x)) for x in product((0, 1), repeat=n)]
            counts = Counter(j for x, j in values)
            require(numerator(parts, n) == [counts[i] for i in range(n+1)])
            for j in range(n+1):
                prefix = tuple(i % 2 for i in range(j))
                d = n//2
                direct = sum(t <= d and x[:j] == prefix for x, t in values)
                require(completions(n, edges, d, prefix) == direct)
    # Condition on signs for three differently labelled matchings, one omitting a pair.
    m = 10
    tests = []
    for shift, n in [(0, m), (2, m-1), (5, m)]:
        def relabel(u):
            return ((u+2*shift) % (2*m)) ^ int(u//2 % 3 == 0)
        edges = [(relabel(u), relabel(v)) for u, v in matching([n])]
        tests.append((edges, 2))
        for k in range(m+1):
            fixed = tuple((i+shift) % 2 for i in range(k))
            direct = sum(score(edges, fixed+y) <= 2
                         for y in product((0, 1), repeat=m-k))
            require(completions(m, edges, 2, fixed) == direct)
    print("conditional sign choice", choose(m, tests))


def example():
    # Cycles 2i and 2i+1 are C_i,D_i. Position zero is the mark.
    F, M, N = [], [], []
    for j in range(6):
        w = 11*j
        F.extend((w+i, w+(i+1) % 11) for i in range(11))
        N.extend((w+i, w+i+1) for i in range(1, 11, 2))
    positions = [j for j in range(11) if j not in (8, 10)]
    for i in range(3):
        w = 22*i
        M.extend((w+j, w+11+j) for j in positions)
        M.extend([(w+8, w+10), (w+21, (w+22) % 66+19)])
    R = [e for e in F if e not in N]
    marks = list(range(0, 66, 11))
    require(sorted(v for e in M for v in e) == list(range(66)))
    require(sorted(v for e in N for v in e) == sorted(set(range(66))-set(marks)))
    require(len({tuple(sorted(e)) for e in F+M}) == 99)
    direct = [(w, w+11) for w in range(0, 66, 22)]
    for p, J in [(5, M+N+6*R), (3, M+3*R)]:
        for i in range(3):
            w = 22*i
            paths = [(w+j, w+11+j) for j in positions]
            exits = [e for e in J if sum(w <= v < w+11 for v in e) == 1]
            require(set(paths) == set(exits) and len(exits) == 9)
            # Contract the two specified cycles, using their marks as representatives.
            def contract(u):
                return 11*(u//11) if w <= u < w+22 else u
            for L in (6, 9):
                removed = set(paths[-L:])
                remaining = [(contract(u), contract(v)) for u, v in J
                             if (u, v) not in removed and contract(u) != contract(v)]
                Q = [e for j, e in enumerate(direct) if i != j or L % 2 == 0]
                deg = Counter(u for e in remaining for u in e)
                require({u for u in deg if deg[u] % 2} == {u for e in Q for u in e})
                require(set(Q) <= set(remaining))
                d = (11 if p == 5 else 7)-L
                require((len(Q) <= d) == (p == 5))
    # Alternate signs on every H component. The direct edges are the only paths.
    adj = [[] for _ in range(66)]
    for u, v in M+N:
        adj[u].append(v)
        adj[v].append(u)
    base = [0]*66
    for root in range(66):
        if base[root]:
            continue
        base[root] = 1
        queue = [root]
        for u in queue:
            for v in adj[u]:
                if not base[v]:
                    base[v] = -base[u]
                    queue.append(v)
                require(base[v] == -base[u])
    words = set()
    for x in product((1, -1), repeat=3):
        b = base.copy()
        for s, (u, v) in zip(x, direct, strict=True):
            b[u], b[v] = s, -s
        require(all(b[u] == -b[v] for u, v in M+N))
        word, bad = route(F+M, b)
        require(bad is None and word is not None)
        words.add(word)
    require(len(words) == 8)
    print("66 vertices, eight distinct full words")


if __name__ == "__main__":
    table()
    small()
    example()
