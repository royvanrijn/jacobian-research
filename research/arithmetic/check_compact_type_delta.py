"""Exact 3-spin test for the functional in COMPACT_TYPE_DELTA.md.

Run with ordinary Python 3.12. No external files or dependencies.
A polynomial is a tuple in order b^3, a*b^2, a^2*b, a^3.
The six odd labels are red 0,1,2 then blue 3,4,5.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod


def require(ok, message):
    if not ok:
        raise ValueError(message)


def relations(q):
    """Pixton data on genus 3 with 6-q flags and r=5-q."""
    limit = 3 * (5 - q) - 4
    indices = [i for i in range(limit + 1) if i % 3 != 2]
    single = list(combinations(indices, 3 - q))
    # Repeated indices in a color give zero by alternation.
    for red, blue in combinations_with_replacement(single, 2):
        for pairs in combinations_with_replacement(indices, q):
            legs = red + blue + pairs
            room = limit - sum(legs)
            for k in range(room + 1):
                parts = [i for i in indices if 0 < i <= room - k + 1]
                for sigma in combinations_with_replacement(parts, k):
                    if sum(sigma) <= room and (room - sum(sigma)) % 2 == 0:
                        yield legs, sigma


def sign(order):
    return (-1) ** sum(i > j for k, i in enumerate(order) for j in order[k+1:])


@cache
def integral(h, marks):
    """Descendants on fixed E (first flag at 0), fixed F, or Mbar_0,n.

    Each entry is (psi exponent, ordered tuple of 0=red and 1=blue).
    Integrals of red cup blue are set to one on both curves here.
    """
    n = len(marks)
    if h == 0:
        return factorial(n - 3) // prod(factorial(d) for d, _ in marks)
    if any(len(set(word)) != len(word) for _, word in marks):
        return 0
    if h == 1 and marks[0][1]:
        return 0
    for i, (power, word) in enumerate(marks):
        if power or (h == 1 and i == 0):
            continue
        # The free-point term, then the sections where i and j bubble.
        total = 0
        if len(word) == 2:
            total = sign(word) * integral(h, marks[:i] + marks[i+1:])
        for j, (d, other) in enumerate(marks):
            if not d:
                continue
            between = marks[min(i, j)+1:max(i, j)]
            crossings = len(word) * sum(len(w) for _, w in between)
            new = list(marks)
            new[j] = (d - 1, word + other if i < j else other + word)
            del new[i]
            total += (-1)**crossings * integral(h, tuple(new))
        return total
    # Dimension leaves just dilaton insertions.
    fixed = int(h == 1)
    require(not fixed or marks[0] == (0, ()), "degree at the origin")
    require(all(m == (1, ()) for m in marks[fixed:]), "dilaton degree")
    return prod(range(2*h - 2 + fixed, 2*h - 2 + n))


def A(n):
    return factorial(6*n) // (factorial(3*n) * factorial(2*n))


def B(n):
    return A(n) * (6*n + 1) // (6*n - 1)


def C(a, n):
    return 0 if n < a//3 else (A, B)[a % 3](n - a//3)


@cache
def compositions(n, k):
    if k == 0:
        return [()] if n == 0 else []
    return [(i,) + rest for i in range(n + 1) for rest in compositions(n-i, k-1)]


@cache
def vertex(h, words, legs, edges, sigma):
    """Two coefficients indexed by the parity of zeta at this vertex."""
    n = len(words)
    dim = (n-3, n-1, n)[h]
    deg = dim - sum(map(len, words)) // 2
    remaining = deg - sum(edges)
    indices = legs + sigma
    parity = (remaining + sum(a % 3 - a//3 for a in indices)) % 2
    total = 0
    # k unlabeled entries from exp{1-A}. The sigma entries are labeled.
    # Each K entry becomes a forgotten marking of exponent one higher.
    for k in range(remaining + 1):
        for exps in compositions(remaining-k, len(indices)+k):
            terms = exps[:len(indices)]
            coef = prod(C(a, d) for a, d in zip(indices, terms))
            if not coef:
                continue
            extra = exps[len(indices):]
            coef *= prod(-A(d+1) for d in extra)
            powers = edges + terms[:len(legs)]
            forgotten = tuple((d+1, ()) for d in terms[len(legs):])
            forgotten += tuple((d+2, ()) for d in extra)
            value = integral(h, tuple(zip(powers, words)) + forgotten)
            total += Fraction(coef * value, factorial(k))
    return (0, total) if parity else (total, 0)


@cache
def edge(i, j):
    """Divide the numerator by x+y and return (left bit,right bit,value)."""
    coeff = Counter()
    for k in range(i+1):
        m = i+j+1-k
        coeff[k % 2, (m+1) % 2] += (-1)**(i-k) * A(k) * B(m)
        coeff[(k+1) % 2, m % 2] += (-1)**(i-k) * B(k) * A(m)
    return tuple((a, b, c) for (a, b), c in sorted(coeff.items()) if c)


def graphs(q):
    """Enumerate the E--F path, possible pair tails and all label locations.

    Vertex 0 is E, vertex 1 is F. Edges point away from E.
    The first incident edge at either positive vertex is the node.
    """
    s = 3 - q
    blocks = [(i,) for i in range(s)] + [(3+i,) for i in range(s)]
    blocks += [(i, i+3) for i in range(s, 3)]
    for k in range(s+1):
        for red in combinations(range(s), k):
            for blue in permutations(range(s, 2*s), k):
                free = [(i,) for i in range(6-q) if i not in red+blue]
                units = free + list(zip(red, blue))
                for bridges in range(3):
                    if 1 + bridges + k > 5-q:
                        continue
                    path = (0,) + tuple(range(2, 2+bridges)) + (1,)
                    for where in product(path, repeat=len(units)):
                        if any(v not in where for v in path[1:-1]):
                            continue
                        ends = list(zip(path, path[1:]))
                        at = [[] for _ in path]
                        # site is (vertex, flag number) for each odd insertion.
                        # On the bridge all positions map to the node on F.
                        sites = [None] * 6
                        for v, unit in zip(where, units):
                            if len(unit) == 2:
                                target = len(at)
                                at.append(list(unit))
                                ends.append((v, target))
                            else:
                                at[v].extend(unit)
                        flags = [[] for _ in at]
                        for i, (u, v) in enumerate(ends):
                            flags[u].append(2*i)
                            flags[v].append(2*i+1)
                        for v, legs in enumerate(at):
                            for j, leg in enumerate(legs):
                                if v < 2:
                                    site = (v, len(flags[v])+j)
                                elif v < len(path):
                                    site = (1, 0)
                                else:
                                    parent_flag = flags[v][0]-1
                                    u = ends[parent_flag//2][0]
                                    site = (u, flags[u].index(parent_flag)) if u < 2 else (1, 0)
                                for label in blocks[leg]:
                                    sites[label] = site
                        yield ends, flags, at, sites


def insertions(flags, at, sites):
    # For each E position the insertion is the sum of its E class and
    # the F class at the moving node. At most two can go to the node.
    options = [i for i, site in enumerate(sites) if site[0] == 0]
    for k in range(min(2, len(options))+1):
        for move in combinations(options, k):
            labels = [[[] for _ in f + a] for f, a in zip(flags, at)]
            for i, (v, j) in enumerate(sites):
                if i in move:
                    v, j = 1, 0
                labels[v][j].append(i)
            words = tuple(tuple(tuple(i//3 for i in b) for b in a) for a in labels)
            if any(len(set(w)) < len(w) for a in words for w in a):
                continue
            count = [sum(map(len, a)) for a in words]
            if any(c % 2 for c in count):
                continue
            dims = [len(a)-3-c//2 for a, c in zip(words, count)]
            dims[0] += 2
            dims[1] += 3
            if min(dims) < 0:
                continue
            order = [i for a in labels for b in a for i in b]
            yield count[0]//2, sign(order), words, dims


@cache
def assignments(sigma, size):
    # Cycles of the kappa permutation each live on one vertex.
    # First allocate the labeled entries, retaining multiplicities.
    out = Counter()
    for where in product(range(size), repeat=len(sigma)):
        values = [[] for _ in range(size)]
        for a, v in zip(sigma, where):
            values[v].append(a)
        out[tuple(map(tuple, values))] += 1
    return tuple(out.items())


@cache
def configurations(h, words, legs, arity, sigma, dim):
    room = dim - sum(a//3 for a in legs+sigma)
    result = []
    for allocation in compositions(room, arity+1):
        edges = allocation[:-1]
        pair = vertex(h, words, legs, edges, sigma)
        if any(pair):
            result.append((edges, pair))
    return result


def contraction(genera, ends, flags, data):
    # Eliminate a leaf at a time, keeping both parities at its parent.
    powers = [0] * (2*len(ends))
    coeff = []
    for f, (degrees, pair) in zip(flags, data):
        for j, d in zip(f, degrees):
            powers[j] = d
        coeff.append(pair)
    for i in reversed(range(len(ends))):
        u, v = ends[i]
        target = (genera[v]+1) % 2
        new = [0, 0]
        for a, b, weight in edge(powers[2*i], powers[2*i+1]):
            scale = coeff[v][target ^ b] * weight
            for t in (0, 1):
                new[t ^ a] += scale * coeff[u][t]
        coeff[u] = new
    return coeff[0][(genera[0]+1) % 2]


def polynomials(q):
    values = {case: [0]*4 for case in relations(q)}
    for ends, flags, at, sites in graphs(q):
        size = len(at)
        genera = (1, 2) + (0,) * (size-2)
        for power, orientation, words, dims in insertions(flags, at, sites):
            require(sum(dims) == 5-q-len(ends), "total degree")
            for (legs, sigma), poly in values.items():
                local = [tuple(legs[i] for i in ls) for ls in at]
                if any(sum(a//3 for a in l) > d for l, d in zip(local, dims)):
                    continue
                for parts, multiplicity in assignments(sigma, size):
                    configs = []
                    for v in range(size):
                        terms = configurations(genera[v], words[v], local[v],
                                               len(flags[v]), parts[v], dims[v])
                        if not terms:
                            break
                        configs.append(terms)
                    else:
                        for data in product(*configs):
                            value = contraction(genera, ends, flags, data)
                            poly[power] += orientation * multiplicity * value
    return values


def vanishes(poly):
    return sum((-1)**i * coeff for i, coeff in enumerate(poly)) == 0


def main():
    require(edge(0, 0) == ((0, 0, 84), (1, 1, -60)), "edge numerator")
    require(integral(2, ((1, ()),)) == 2, "degree of the canonical bundle")
    require(integral(1, ((0, ()), (0, (1, 0)))) == -1, "odd orientation")
    require(integral(2, ((0, (0,)), (1, (1,)))) == 1, "section contribution")
    require(not vanishes([0, 0, 0, 2]), "product cycle must be detected")
    for q, count, nonzero in [(3, 4, 4), (2, 48, 37), (1, 63, 44), (0, 8, 8)]:
        values = polynomials(q)
        require(len(values) == count, "relation enumeration")
        require(sum(any(p) for p in values.values()) == nonzero, "polynomial count")
        for case, poly in values.items():
            require(vanishes(poly), (q, case, poly))
        if q == 3:
            sample = values[(0, 0, 0), ()]
            require(sample == [-55440, -166320, -166320, -55440], "three tails")
            sample[0] += 1
            require(not vanishes(sample), "corrupted coefficient escaped")
        print(f"q={q}  data={count}  nonzero polynomials={nonzero}  failures=0")
    print("All 123 residual 3-spin evaluations vanish at a=1, b=-1.")


if __name__ == "__main__":
    main()
