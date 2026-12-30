"""Necessary curved quiver conditions for rank sixteen with the stable dimensions of Y_2.

Run from the repository root with Python 3 and z3-solver.  Degrees of U have
no cutoff.  Matrix products below act on row vectors from left to right.
"""

import z3 as z


# Row indices are the order of the left degrees in MIXED_SPECIALS.md.
# Right indices are offset by the number of rows. The last index is U.
STANDARD = {
    0: {(0, 2), (1, 4), (3, 6), (5, 7), (8, 10), (9, 12), (11, 14), (13, 15)},
    1: {(0, 4), (1, 2), (3, 5), (6, 11), (7, 13), (8, 9), (10, 12)},
    2: {(0, 4), (2, 1), (3, 8), (5, 10), (6, 11), (9, 7)},
}

# Old edge, replacement, (u,j) of U.
EXCEPTIONS = {
    0: [((1, 4), (16, 4), (1, 0)), ((9, 12), (16, 12), (4, 3)),
        ((3, 6), (3, 16), (3, 2)), ((11, 14), (11, 16), (6, 5))],
    1: [((0, 4), (14, 4), (1, 0)), ((6, 11), (14, 11), (4, 3)),
        ((3, 5), (3, 14), (3, 2)), ((10, 12), (10, 14), (6, 5))],
    2: [((0, 4), (12, 4), (1, 0)), ((5, 10), (12, 10), (4, 3)),
        ((3, 8), (3, 12), (3, 2)), ((9, 7), (9, 12), (6, 5))],
}


def possible(condition):
    """Prune only identically false expressions."""
    return condition if isinstance(condition, bool) else not z.is_false(z.simplify(condition))


def check(count, parity):
    solver = z.Solver()
    longs = [(parity, 0), (2 - parity, 1)][:count]
    left = longs + [(u, j) for j in range(4) for u in (j, j + 1)
                    if (u, j) not in longs and (u - 2, j - 2) not in longs]
    n = len(left)
    lengths = [2]*count + [1]*(n - count)
    extra = 2*n
    ux, jx = z.Ints("ux jx")
    # Use q=2j also on the cap, where j need not be integral.
    points = ([(u, 2*j) for u, j in left]
              + [(u+2*h+1, 2*j+4*h) for (u, j), h in zip(left, lengths)]
              + [(ux, 2*jx)])
    ordinary_s = set()
    ordinary_cap = set()
    for k, ((u, j), h) in enumerate(zip(left, lengths)):
        first = len(points)
        points.extend((u + 1 + i, 2*j + 1 + 2*i) for i in range(2*h))
        ordinary_s.update([(k, first), (first+2*h-1, n+k)])
        for i in range(h):
            ordinary_cap.add((first+2*i, first+2*i+1))
            if i+1 < h:
                ordinary_s.add((first+2*i+1, first+2*i+2))
    u = [x for x, q in points]
    ell = [x-q for x, q in points]
    straight = range(extra + 1)
    all_points = range(len(points))
    flag = [0]*n + [2]*n + [1]

    def product(a, b, i, j):
        bit = z.BoolVal(False)
        for k in all_points:
            if (i, k) in a and (k, j) in b:
                bit = z.Xor(bit, z.And(a[i, k], b[k, j]))
        return bit

    d, s = {}, {}
    ordinary, scalar, first_loop = {}, {}, {}
    for i in all_points:
        for j in all_points:
            du, de = u[j]-u[i], ell[j]-ell[i]
            ok = z.And(du % 2 == 1, du <= 1, de <= 1, z.Or(du < 1, de < 1))
            if not possible(ok):
                continue
            if possible(z.Or(du < 1, (i, j) in ordinary_s)):
                s[i, j] = z.Bool(f"s_{i}_{j}")
                solver.add(z.Implies(s[i, j], ok),
                           z.Implies(du == 1, s[i, j] == ((i, j) in ordinary_s)))
            if (i in straight) != (j in straight):
                continue
            if i not in straight and not possible(z.Or(du < 1, (i, j) in ordinary_cap)):
                continue
            bit = d[i, j] = z.Bool(f"d_{i}_{j}")
            solver.add(z.Implies(bit, ok))
            solver.add(z.Implies(de == 1, bit == s.get((i, j), False)))
            if i not in straight:
                solver.add(z.Implies(du == 1, bit == ((i, j) in ordinary_cap)))
                continue
            ordinary[i, j] = z.simplify(z.And(bit, du == 1))
            scalar[i, j] = z.simplify(z.And(bit, de == 1))
            first_loop[i, j] = z.simplify(z.And(ordinary[i, j], de == -1))
            if flag[i] > flag[j]:
                solver.add(z.Not(first_loop[i, j]))

    for i in all_points:
        for j in all_points:
            solver.add(z.Not(product(s, s, i, j)))
            if (i in straight) == (j in straight):
                solver.add(product(d, d, i, j) == (i == j and i not in straight))

    # V P = P V, where P takes each short L to the corresponding R.
    for i in straight:
        for j in straight:
            pv = first_loop.get((i+n, j), False) if count <= i < n else False
            vp = first_loop.get((i, j-n), False) if count <= j-n < n else False
            solver.add(pv == vp)

    def one_survivor(matrix, grading, name):
        homotopy = {}
        x = z.BoolVector(name+"x", extra+1)
        y = z.BoolVector(name+"y", extra+1)
        for i in straight:
            for j in straight:
                allowed = grading[j] == grading[i] - 1
                if possible(allowed):
                    t = z.Bool(f"h_{name}_{i}_{j}")
                    homotopy[i, j] = t
                    solver.add(z.Implies(t, allowed))
        for i in straight:
            for j in straight:
                lhs = z.Xor(product(homotopy, matrix, i, j),
                            product(matrix, homotopy, i, j))
                rhs = z.And(x[i], y[j], grading[i] == grading[extra],
                            grading[j] == grading[extra])
                solver.add(lhs == z.Xor(i == j, rhs))

    one_survivor(scalar, ell, "C")
    one_survivor(ordinary, u, "O")
    if parity == 0:
        result = solver.check()
        print(count, "longs, even placement", result)
        assert result == z.unsat
        return

    def support(matrix, edges):
        return z.And(*[matrix.get((i, j), False) == ((i, j) in edges)
                       for i in straight for j in straight])

    base = STANDARD[count]

    def covered(matrix):
        patterns = [support(matrix, base)]
        # Removable extra terms on a single standard edge.
        for a, b in base:
            patterns.append(z.And(z.Or(2*jx < points[a][1],
                                       z.And(2*jx == points[a][1], a >= n)),
                                  support(matrix, base | {(extra, b)})))
            patterns.append(z.And(z.Or(2*jx > points[b][1],
                                       z.And(2*jx == points[b][1], b < n)),
                                  support(matrix, base | {(a, extra)})))
        if count == 0:
            patterns.append(z.And(ux == 3, jx < 2,
                                  support(matrix, base | {(16, 7), (16, 10)})))
            patterns.append(z.And(ux == 4, jx > 3,
                                  support(matrix, base | {(5, 16), (8, 16)})))
        for old, new, (x, j) in EXCEPTIONS[count]:
            patterns.append(z.And(ux == x, jx == j,
                                  z.Or(support(matrix, (base - {old}) | {new}),
                                       support(matrix, base | {new}))))
        return z.Or(*patterns)

    def shear(matrix, a, b):
        # Replace generator a by a+b. Only used at equal bidegrees.
        result = dict(matrix)
        for i in straight:
            result[a, i] = z.Xor(matrix.get((a, i), False), matrix.get((b, i), False))
        for i in straight:
            result[i, b] = z.Xor(result.get((i, b), False), result.get((i, a), False))
        return result

    def final_changes(matrix):
        if count:
            return covered(matrix)
        return z.Or(covered(matrix), covered(shear(matrix, 7, 10)))

    accepted = final_changes(ordinary)
    if count <= 1:
        accepted = z.Or(accepted, z.And(ux == 3, jx == 2,
                                        final_changes(shear(ordinary, extra, 8))))
    if count == 0:
        accepted = z.Or(accepted, z.And(ux == 4, jx == 3,
                                        final_changes(shear(ordinary, 7, extra))))

    controls = [(base, (0, 0))] + [
        ((base - {old}) | {new}, degree) for old, new, degree in EXCEPTIONS[count]
    ]
    for edges, (x, j) in controls:
        result = solver.check(ux == x, jx == j, support(ordinary, edges))
        assert result == z.sat, (count, edges, result)
    result = solver.check(z.Not(accepted))
    print(count, "longs, odd placement," if count else "longs,", len(controls), "controls sat, outside forms", result)
    if result == z.sat:
        m=solver.model()
        print(m[ux],m[jx],[(i,j) for (i,j),val in ordinary.items() if z.is_true(m.eval(val))])
    assert result == z.unsat


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the checks are active.")
    print("Z3", z.get_version_string())
    check(0, 1)
    for long_count in (1, 2):
        for first_parity in (0, 1):
            check(long_count, first_parity)
