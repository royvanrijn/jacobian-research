"""Exact necessary-condition checks for RANK_SIXTEEN.md. No grading cutoff."""

from itertools import permutations

import z3 as z


def three_specials():
    """Enumerate the two shifts of the rank-seven Floer diagonals."""
    ends = (0, 0, 3, -7, -9, -12)
    # U must be in a pair, and a=3, g=5 by the argument in the note.
    possible_u = {e + gap for e in ends for gap in (1, 7, 9, 15, -1, -7, -9, -15)}
    outcomes = set()
    for u in sorted(possible_u):
        if not (u >= 1 and u % 2 or u <= -10 and u % 2 == 0):
            continue
        levels = [e - u for e in ends] + [0]
        even = [e for e in levels if e % 2 == 0]
        odd = [e for e in levels if e % 2]
        assert len(even) == 4 and len(odd) == 3
        # Order the even classes as D,D,X,X and the odd ones as D,D,Z.
        for sign in (-1, 1):
            delta = [0, 0, 7 * sign, 7 * sign, 0, 0, 3 * sign]
            for p in set(permutations(even)):
                for n in set(permutations(odd)):
                    ell = p + n
                    # Each odd class has a distinct even mate.
                    for mates in permutations(range(4), 3):
                        if not all(
                            abs(ell[i] - ell[j]) == 1 + 2 * abs(delta[i] - delta[j])
                            and (ell[i] - ell[j]) * (delta[i] - delta[j]) <= 0
                            for j, i in enumerate(mates, start=4)
                        ):
                            continue
                        free, = set(range(4)) - set(mates)
                        shift = -ell[free] // 2 - delta[free]
                        jones = [-x - d - shift for x, d in zip(ell, delta)]
                        if sum(jones[:4]) != sum(jones[4:]):
                            continue
                        second = sum(x*x for x in jones[:4]) - sum(x*x for x in jones[4:])
                        outcomes.add((u, second))
    assert outcomes == {(-24, 64), (-10, 64), (1, 48), (15, 48)}
    print("Three specials, (relative ell of U, second derivative)", sorted(outcomes))


INDICES = range(9)
PAIRS = [(i, k) for i in INDICES for k in INDICES]


def matrix(key):
    return {(i, k): z.Bool(f"{key}_{i}_{k}") for i, k in PAIRS}


def product(left, right, i, k, size=9):
    # Row convention, the left factor acts first.
    value = False
    for j in range(size):
        value = z.Xor(value, z.And(left[i, j], right[j, k]))
    return value


def rank_at_most(solver, mat, rank, key):
    left, right = matrix(key + "L"), matrix(key + "R")
    for i, k in PAIRS:
        solver.add(mat[i, k] == product(left, right, i, k, rank))


def matching(solver, mat, size, degree, key):
    edges = matrix(key)
    for i, k in PAIRS:
        solver.add(z.Implies(edges[i, k], mat[i, k]))
    for i in INDICES:
        incident = [edges[i, k] for k in INDICES] + [edges[k, i] for k in INDICES]
        solver.add(z.AtMost(*incident, 1))
        if size == 4:
            solver.add(z.Implies(degree[i] != degree[8], z.Or(*incident)))
    if size:
        solver.add(z.AtLeast(*edges.values(), size))


def four_specials(c):
    solver = z.Solver()
    m, k, h, l, a, b = z.Ints("m k h l a b")
    solver.add(m > 0, m % 2 == 1, k >= 0, h % 2 == 1, l % 2 == 0)
    left_u, left_j = [0, m, h, l], [0, 0, k, k]
    u = left_u + [x + 5 for x in left_u] + [a]
    jones = left_j + [x + 4 for x in left_j] + [b]
    ell = [x - 2*y for x, y in zip(u, jones)]

    f, d, scalar, v, e, y, w = [matrix(name) for name in "fdcveyw"]
    for i, j in PAIRS:
        du, de = u[j] - u[i], ell[j] - ell[i]
        solver.add(z.Implies(f[i, j], z.And(du <= 1, de <= 1, du % 2 == 1, du + de <= 0)))
        solver.add(z.Not(product(f, f, i, j)))
        solver.add(d[i, j] == z.And(f[i, j], du == 1))
        solver.add(scalar[i, j] == z.And(f[i, j], de == 1))
        solver.add(v[i, j] == z.And(f[i, j], de == -1))
        solver.add(z.Implies(e[i, j], z.And(de == -1, du <= 1)))
        solver.add(z.Implies(y[i, j], de == -2), z.Implies(w[i, j], de == -4))
        solver.add(z.Xor(e[i, j], v[i, j]) ==
                   z.Xor(product(scalar, y, i, j), product(y, scalar, i, j)))
        second = z.Xor(
            z.Xor(product(scalar, w, i, j), product(w, scalar, i, j)),
            z.Xor(product(v, y, i, j), product(y, e, i, j)),
        )
        solver.add(z.Implies(du >= 5, second == (i < 4 and j == i + 4)))

    matching(solver, d, 4, u, "ordinary")
    matching(solver, scalar, c, ell, "scalar")
    if c == 0:
        rank_at_most(solver, scalar, 0, "C")
        rank_at_most(solver, v, 3, "V")
    if c == 1:
        rank_at_most(solver, scalar, 1, "C")
        x1, x2 = matrix("X1"), matrix("X2")
        for i, j in PAIRS:
            solver.add(z.Implies(x1[i, j], ell[j] == ell[i] - 2),
                       z.Implies(x2[i, j], ell[j] == ell[i] - 2))
        reduced = {
            (i, j): z.Xor(v[i, j], z.Xor(product(scalar, x1, i, j),
                                         product(x2, scalar, i, j)))
            for i, j in PAIRS
        }
        rank_at_most(solver, reduced, 2, "induced")
        solver.add(z.Or([ell[i] >= ell[j] + 9 for i, j in PAIRS]))
        # Positive control before excluding the possible surviving pattern.
        assert solver.check() == z.sat
        solver.add(z.Not(z.And(
            m == 1, k == 1, h == 1, l == 2, scalar[5, 2],
            d[0, 2], d[1, 3], d[4, 6], d[5, 7],
        )))
    result = solver.check()
    assert result == z.unsat, result
    print(f"Four specials, c={c}, outside the stated cases: {result}")


def same_multiset(solver, xs, ys):
    assert len(xs) == len(ys)
    solver.add(z.Or(*[z.And(*[x == y for x, y in zip(xs, order)]) for order in permutations(ys)]))


def mixed(ours, other, tests, refined=False):
    """Fix the two sides of the balance equation and test component ranks."""
    lengths = ours + other
    n = len(lengths)
    u = list(z.IntVector('u', n))
    j = list(z.IntVector('j', n))
    solver = z.Solver()
    solver.add(u[0] == 0, j[0] == 0)
    for i in range(1, n):
        solver.add(u[i] % 2 == int(i >= len(ours)))
        if i != len(ours) and lengths[i] == lengths[i-1]:
            solver.add(z.Or(j[i] > j[i-1], z.And(j[i] == j[i-1], u[i] >= u[i-1])))

    def starts(indices):
        return [j[i] + 2*a for i in indices for a in range(lengths[i])]

    levels = starts(range(len(ours)))
    same_multiset(solver, levels, starts(range(len(ours), n)))
    solver.add(z.Or(*[x - y >= 2 for x in levels for y in levels]))

    # Only odd half-lengths contribute to the parity on a diagonal.
    odd = [j[i] - u[i] for i in range(n) if lengths[i] % 2]

    def parity(values):
        if not values:
            return True
        return z.Or(*[
            z.And(values[0] == values[i], parity(values[1:i] + values[i+1:]))
            for i in range(1, len(values))
        ])

    solver.add(parity(odd))
    if refined:
        # The two diagonal levels and the perfect matching of elementary starts.
        points = [(x+2*r, y+2*r) for x, y, length in zip(u, j, lengths)
                  for r in range(length)]
        delta = z.Int("delta")
        solver.add(delta % 2 == 1)
        solver.add(*[z.Or(y-x == 0, y-x == delta) for x, y in points])

        def arrow(p, q):
            x, y = p
            a, b = q
            return z.And(x > a, a-2*b == x-2*y+1)

        def perfect(seq):
            if not seq:
                return True
            return z.Or(*[z.And(z.Or(arrow(seq[0], q), arrow(q, seq[0])),
                                perfect(seq[1:k] + seq[k+1:]))
                          for k, q in enumerate(seq) if k])

        solver.add(perfect(points))

    u = u + [x + 2*k + 1 for x, k in zip(u, lengths)] + [z.Int('u_extra')]
    j = j + [x + 2*k for x, k in zip(j, lengths)] + [z.Int('j_extra')]
    ell = [x - 2*y for x, y in zip(u, j)]
    size = 2*n + 1
    indices = range(size)
    pairs = [(i, k) for i in indices for k in indices]

    def boolean_matrix(name):
        return {(i, k): z.Bool(f"{name}_{i}_{k}") for i, k in pairs}

    f, y, ordinary, scalar = [boolean_matrix(name) for name in "fydc"]
    first = {}
    flag = [0]*n+[2]*n+[1]
    for i, k in pairs:
        du, de = u[k] - u[i], ell[k] - ell[i]
        solver.add(z.Implies(f[i, k], z.And(du <= 1, de <= 1, du % 2 == 1, du + de <= 0)))
        solver.add(z.Not(product(f, f, i, k, size)))
        solver.add(ordinary[i, k] == z.And(f[i, k], du == 1))
        solver.add(scalar[i, k] == z.And(f[i, k], de == 1))
        solver.add(z.Implies(y[i, k], de == -2))
        first[i, k] = z.And(ordinary[i, k], de == -1)
        if flag[i] > flag[k]:
            solver.add(z.Not(first[i, k]), z.Not(z.And(scalar[i, k], du == -1)))

    def short(i):
        return 0 <= i < n and lengths[i] == 1

    for i, k in pairs:
        top = z.Xor(product(scalar, y, i, k, size), product(y, scalar, i, k, size))
        solver.add(z.Implies(u[k] - u[i] >= 3, top == (short(i) and k == i + n)))
        solver.add((first[i+n,k] if short(i) else False) ==
                   (first[i, k-n] if short(k-n) else False))

    def pair(mat, count, degrees, name):
        edges = boolean_matrix(name)
        for i, k in pairs:
            solver.add(z.Implies(edges[i, k], mat[i, k]))
        for i in indices:
            incident = [edges[i, k] for k in indices] + [edges[k,i] for k in indices]
            solver.add(z.AtMost(*incident, 1))
            if count == n:
                solver.add(z.Implies(degrees[i] != degrees[-1], z.Or(*incident)))
        solver.add(z.AtLeast(*edges.values(), count))

    pair(ordinary, n, u, 'ordinary')
    for rho, expected in tests:
        solver.push()
        c = n - (rho-1)//2
        pair(scalar, c, ell, 'scalar')
        if rho == 7:
            solver.add(z.Or(*[ell[i] - ell[k] >= 9 for i, k in pairs]))
            left, right = boolean_matrix("L"), boolean_matrix("R")
            for i, k in pairs:
                solver.add(scalar[i, k] == product(left, right, i, k, c))
        if refined and not (ours == other == (2, 1, 1)):
            gap = z.If(delta > 0, delta, -delta)

            def shape(width):
                return z.Or(*[z.And(b == a+1, c == a+width, d == c+1)
                              for a, b, c, d in permutations(levels)])

            if ours == (1, 1, 1, 1):
                allowed = z.Or(shape(1), shape(gap+1))
                controls = [(1, 1), (3, 4)]
            else:
                allowed = z.And(gap == 1, shape(2))
                controls = [(1, 2)]
            for distance, width in controls:
                solver.push()
                solver.add(gap == distance, shape(width))
                assert solver.check() == z.sat, (ours, other, distance, width)
                solver.pop()
            solver.add(z.Not(allowed))
        result = solver.check()
        print(ours, other, "component rank", rho, "refined exclusions" if refined else "initial", result, flush=True)
        assert result == expected, (ours, other, rho, result)
        solver.pop()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    print("Z3", z.get_version_string())
    three_specials()
    for rank in (0, 1, 4):
        four_specials(rank)
    for side in ((3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)):
        mixed((3, 1), side, [(1, z.unsat), (7, z.unsat)])
    mixed((2, 2), (2, 1, 1), [(1, z.unsat), (7, z.sat)])
    mixed((2, 1, 1), (2, 1, 1), [(7, z.unsat)])
    for side in ((2, 2), (2, 1, 1), (1, 1, 1, 1)):
        mixed(side, (1, 1, 1, 1), [(1, z.unsat)], refined=True)
    mixed((2, 1, 1), (2, 1, 1), [(1, z.unsat)], refined=True)
