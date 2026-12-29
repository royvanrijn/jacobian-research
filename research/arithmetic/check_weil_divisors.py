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
        # Apply (1-s) to a column A+t B. Keep one equation per two-cycle.
        for i, (j, a) in enumerate(perm):
            if i < j or (i == j and a != 1):
                row = [0]*126
                row[j] += 1
                row[i] -= a
                rows.append(row + [t*x for x in row])
    assert len(rows) == 410
    assert rank(rows) == 250
    assert rank([row[:126] for row in rows]) == 126  # constant sections
    assert rank(rows[:6*41]) < 250  # too few paired nodes
    print(f"w={z}: paired evaluation rank 250 of 252, constant rank 126")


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
        paired_evaluations(lines, embedding)
    transverse()
