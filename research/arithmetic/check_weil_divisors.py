"""Finite inputs to the twenty-point divisor test. CPython, standard library."""
from check_weil_hurwitz import (
    det_mod_13, direct_twist, dot, intervals, kernel, minus, mul, mw, mww,
    normalized_gram, one, p, reflect, reflection_table, root, root_orbit, w, ww,
    zero,
)
from check_weil_transfer import roots


def orbit_check(lines, table):
    # The line stabilizer contains all reflections fixing that line.
    generators = [row for row in table if row[0] == 0]
    target = {i for i in range(1, 126) if dot(lines[0], lines[i]) != zero}
    seen = {min(target)}
    queue = list(seen)
    for i in queue:
        for row in generators:
            if row[i] not in seen:
                queue.append(row[i])
                seen.add(row[i])
    assert seen == target and len(seen) == 80
    print("Nonorthogonal neighbours in one stabilizer orbit:", len(seen))


def rank(rows):
    echelon = {}
    for row in rows:
        v = [x % p for x in row]
        for j, a in enumerate(v):
            if a == 0:
                continue
            if j not in echelon:
                echelon[j] = [x * pow(a, -1, p) % p for x in v[j:]]
                break
            for i, b in enumerate(echelon[j], j):
                v[i] = (v[i] - a*b) % p
    return len(echelon)


def paired_evaluations(lines, z):
    # Basis indexed by root lines, [c*v] = c [v] at the chosen embedding.
    index = {tuple(mul(c, x) for x in v): (i, (c[0]+c[1]*z) % p)
             for i, v in enumerate(lines) for c in (one, minus, w, ww, mw, mww)}
    assert len(index) == 756
    rows = []
    for t, u in enumerate(roots):
        c = (3, 0) if dot(u, u) == (2, 0) else (2, 1)
        normal = tuple(mul(c, x) for x in u)
        perm = [index[reflect(normal, v)] for v in lines]
        assert all(perm[j] == (i, pow(a, -1, p)) for i, (j, a) in enumerate(perm))
        assert sum(i == j and a == 1 for i, (j, a) in enumerate(perm)) == 45
        assert sum(i == j and a == p-1 for i, (j, a) in enumerate(perm)) == 1
        rows.extend(row + [t*x for x in row] for row in odd_rows(perm))
    assert len(rows) == 410
    assert rank(rows) == 250
    assert rank([row[:126] for row in rows]) == 126  # constant sections
    assert rank(rows[:6*41]) < 250  # too few paired nodes
    print(f"w={z}: paired evaluation rank 250 of 252, constant rank 126")
    return index


def odd_rows(perm):
    """Equations for fixed columns in the root line basis."""
    for i, (j, z) in enumerate(perm):
        if i < j or (i == j and z != 1):
            row = [0]*126
            row[j] += 1
            row[i] -= z
            yield row


def pull(row, perm):
    return [row[j]*z % p for j, z in perm]


def joint_odd(s, r, order):
    # Sum an s-odd covector over the rotations of the dihedral group.
    for row in odd_rows(s):
        total = row[:]
        u = row
        for _ in range(1, order):
            u = pull(pull(u, r), s)
            total = [x+y for x, y in zip(total, u)]
        assert pull(pull(u, r), s) == [x % p for x in row]
        assert all((a+b) % p == 0 for g in (s, r)
                   for a, b in zip(total, pull(total, g)))
        yield total


def tensor_span(lines):
    # v^2 tensor v^*, using the Hermitian form in the last slot.
    rows = []
    for v in lines:
        x = [(a+root*b) % p for a, b in v]
        y = [(a+root**2*b) % p for a, b in v]
        rows.append([x[i]*x[j]*z for i in range(6) for j in range(i, 6) for z in y])
    assert rank(rows) == 126 and rank(rows[:-1]) == 125
    print("Root tensors span 126 dimensions")


def fixed_dimension(perms):
    # A cycle with nontrivial unit product kills its connected component.
    # Reduction is faithful on the six units.
    unseen = set(range(126))
    dim = 0
    while unseen:
        start = min(unseen)
        values = {start: 1}
        queue = [start]
        consistent = True
        for i in queue:
            for perm in perms:
                j, z = perm[i]
                a = z*values[i] % p
                if j not in values:
                    values[j] = a
                    queue.append(j)
                elif values[j] != a:
                    consistent = False
        unseen.difference_update(queue)
        dim += int(consistent)
    return dim


def moving(lines, table, index):
    labels = range(1, 11)
    normals = {}
    for i, u in enumerate(roots, 1):
        c = (3, 0) if dot(u, u) == (2, 0) else (2, 1)
        normals[i] = index[tuple(mul(c, x) for x in u)][0]

    def action(n):
        return [index[reflect(lines[n], v)] for v in lines]

    perms = {i: action(n) for i, n in normals.items()}
    equations = {i: list(odd_rows(g)) for i, g in perms.items()}
    root_map = [[(a+root*b) % p for a, b in col] for col in zip(*lines)]
    assert len({(a+root*b) % p for a, b in (one, minus, w, ww, mw, mww)}) == 6
    exceptions = {3: ({9}, {2, 6}), 4: ({2, 3, 7}, {6, 8, 9}),
                  9: ({3}, {4, 7, 8})}
    for h in labels:
        s = perms[h]
        others = [i for i in labels if i != h]
        conjugates = {i: action(table[normals[h]][normals[i]]) for i in others}
        plus = []
        constraints = root_map[:]
        for j in range(126):  # (1+s)C = 0
            row = [int(i == j) for i in range(126)]
            constraints.append([x+y for x, y in zip(row, pull(row, s))])
        for a, i in enumerate(others):
            order = 2 if table[normals[h]][normals[i]] == normals[i] else 3
            constraints.extend(joint_odd(s, perms[i], order))
            for row in equations[i]:
                u = [x+y for x, y in zip(row, pull(row, s))]
                plus.append(u+[a*x for x in u])
        assert rank(plus) == 169
        candidates = kernel(constraints)
        assert len(candidates) == int(h in {1, 3, 4, 9})
        bound = 0
        if candidates:
            c, = candidates
            # Adjoin one independent multiplier per centre.
            expanded = []
            for a, i in enumerate(others):
                for b, row in enumerate(equations[i]):
                    q = [0]*9
                    q[a] = sum(x*y for x, y in zip(row, c))
                    expanded.append(plus[a*41+b]+q)
            bound = 9-(rank(expanded)-169)
        assert bound == {3: 4, 4: 5, 9: 5}.get(h, 0)
        if h in exceptions:
            flips, free = exceptions[h]
            for mask in range(2**len(free)):
                change = flips | {i for j, i in enumerate(sorted(free)) if mask >> j & 1}
                assert fixed_dimension([conjugates[i] if i in change else perms[i]
                                        for i in others]) == 2
                chosen = [table[normals[h]][normals[i]] if i in change else normals[i]
                          for i in others]
                assert rank([[row[j] for j in chosen] for row in root_map]) >= 5
        print(f"Moving {h}: plus 169, odd bound {len(candidates)}, multiplier bound {bound}")

        # At a triple collision specialize c to that centre too. Keep one
        # choice of the eight independent signs to certify generic rank.
        for j in others:
            if h > j and {h, j} != {3, 9}:
                continue  # identical unsigned test for the opposite ordering
            rows = []
            for i in labels:
                a = (min(h, j) if i in (h, j) else i)-1
                block = (odd_rows(conjugates[1]) if {h, j} == {3, 9} and i == 1
                         else equations[i])
                rows.extend(row+[a*x for x in row] for row in block)
            assert rank(rows) == 250
    print("All ordered triple collisions covered at rank 250")


def transverse():
    gram = [[(a+b*root) % p for a, b in row] for row in normalized_gram()]
    right, left = kernel(gram), kernel(list(zip(*gram)))
    assert len(right) == len(left) == 4
    rows = []
    for a, b in intervals:
        columns = []
        for v in right:
            y = [s for u in v for s in (u, 0)]
            columns.append(direct_twist(gram, a, b, y))
        row = [sum(u*v for u, v in zip(l, c, strict=True)) % p
               for l in left for c in columns]

        def inside(i):
            return int(a <= i <= b)

        order = sum((inside(i)-inside(i+3))*(inside(i+1)-inside(i+2))
                    for i in range(1, 21, 4))
        rows.append(row+[order])
    assert det_mod_13(rows) == 2
    assert det_mod_13([row[:-1]+[0] for row in rows]) == 0
    print("W9 with the cross-ratio column (before doubling that column): 2 mod 13")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked.")
    assert (p, root) == (13, 3)
    lines, table = reflection_table(root_orbit())
    orbit_check(lines, table)
    for embedding in (3, 9):
        assert (embedding**2 + embedding + 1) % p == 0
        index = paired_evaluations(lines, embedding)
        if embedding == root:
            tensor_span(lines)
            moving(lines, table, index)
    transverse()
