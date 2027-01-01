"""Optional LP search for a matched-graph potential. The integer checks are decisive."""

from contacts import potential, scale
from argparse import ArgumentParser
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from itertools import product


def make(D=24, C=4, N=149, H=25, E=1035):
    A = []
    B = []
    idx = {}

    def name(x):
        if x not in idx:
            idx[x] = len(idx)
        return idx[x]

    def add(b, *terms):
        A.extend((len(B), name(key), v) for v, key in terms if v)
        B.append(b)

    types = [(d, m) for m in range(2) for d in range(m, D + 1)]
    for d, m in types:
        s = 2 * m - 1
        i = s * d
        f, b, p, q, r = [(z, i) for z in "fbpqr"]
        if d > m:
            for j in range(1, d - m + 1):
                add(0, (j, b), (1, f), (-1, ("f", i - s * j)))
                if m:
                    add(0, (j - 1, b), (1, ("f", 1 - d)), (-1, ("f", j - d)))
        if m:
            add(0, (1, f), (-1, ("f", 1 - d)))
        if not m:
            add(1, (d + 1, f), (-d, p), (-2 * (d // 2), r))
        for e, n in types:
            j = e * (2 * n - 1)
            if (d, m) < (e, n):
                continue
            if d > m and e > n:
                for x, y in product(range(m + 1), range(n + 1)):
                    if x + y >= min(d, e):
                        continue
                    add(
                        0,
                        (1, p),
                        (x, q),
                        (y, r),
                        (1, ("p", j)),
                        (y, ("q", j)),
                        (x, ("r", j)),
                        (1 - e + x + y, b),
                        (1 - d + x + y, ("b", j)),
                    )
            if m and n:
                for t in range(min(C, d - 1, e - 1) + 1):
                    add(
                        2,
                        (d + 1, f),
                        (e + 1, ("f", j)),
                        (1 - d, p),
                        (1 - e, ("p", j)),
                        (-t, q),
                        (-t, ("q", j)),
                        (-((d - 1) // 2 * 2), r),
                        (-((e - 1) // 2 * 2), ("r", j)),
                        (e - 1 - t, f),
                        (d - 1 - t, ("f", j)),
                        (1 - e + t, ("f", 1 - d)),
                        (1 - d + t, ("f", 1 - e)),
                    )
        add(0, (1, "Z"), (d, "s"), (m, "u"), (-1, f))

    def solve(N, H, E):
        c = np.zeros(len(idx))
        c[idx["Z"]] = -N
        c[idx["s"]] = -2 * E
        c[idx["u"]] = -2 * H
        l, r, v = zip(*A)
        a = coo_matrix((v, (l, r)))
        res = linprog(
            c,
            a,
            B,
            bounds=[
                (
                    (None, 0)
                    if k[0] == "r" or k in ("s", "u")
                    else (0, None) if k[0] in ("b", "f") else (None, None)
                )
                for k in idx
            ],
        )
        if not res.success:
            print(res.message)
            raise ValueError(res.message)
        X = dict(zip(idx, res.x))
        print(D, N, H, E, -res.fun, *[round(X[k], 7) for k in ("Z", "s", "u")])
        return X

    return solve(N, H, E)


def build(D=44, cap=4, N=149, H=30, E=1047):
    """Find a candidate, round conservatively and certify the resulting supporting plane."""
    if D < 2 or cap < 0 or min(N, H, E) < 0 or not N:
        raise ValueError("Invalid graph parameters")
    X = make(D, cap, N, H, E)
    T = []
    for i in range(-D, D + 1):
        f, b, p, q, r = [
            round(X.get((key, i), 0) * (scale - 500000)) for key in "fbpqr"
        ]
        if i != 0:
            p -= 2000
        T.append((f, max(0, b - 10), p, q, r))
    table = tuple(T)
    slope, matched = (min(0, round(X[key] * scale)) for key in ("s", "u"))
    intercept = min(
        row[0] - abs(i) * slope - (i > 0) * matched for i, row in enumerate(table, -D)
    )
    plane = (intercept, slope, matched)
    potential(table, D, cap, plane)
    print("Verified plane", plane, "denominator", scale)
    print("cert = (")
    for row in table:
        print("    " + str(row) + ",")
    print(")")
    return table, plane


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for key, default in dict(
        degree=44, triangles=4, vertices=149, matching=30, edges=1047
    ).items():
        parser.add_argument("--" + key, type=int, default=default)
    args = parser.parse_args()
    build(args.degree, args.triangles, args.vertices, args.matching, args.edges)
