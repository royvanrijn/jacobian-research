"""Find square line restrictions by lifting binary cubic squares."""

from itertools import product
from math import comb, gcd, lcm
from pathlib import Path

from lift import ratrecon, solve_mod


def primitive(v):
    den = lcm(*(q.denominator for q in v))
    row = [int(q * den) for q in v]
    h = gcd(*row)
    if next(x for x in row if x) < 0:
        h = -h
    return tuple(i // h for i in row)


def solve(form, node, p, axis):
    # u = a*v + b*w, square in v and w.
    terms = []
    for c, m in zip(form, [(6 - i, i - j, j) for i in range(7) for j in range(i + 1)]):
        i, _, k = m[axis:] + m[:axis]
        terms.extend((k + r, i - r, r, c * comb(i, r)) for r in range(i + 1))

    def rhs(a, b):
        out = [0] * 7
        for r, i, j, c in terms:
            out[r] += c * a**i * b**j
        return out

    def equations(X):
        a, b, *g = X
        out = rhs(a, b)
        for i, j in product(range(4), repeat=2):
            out[i + j] -= g[i] * g[j]
        return out + [a * v + b * w - u] if hit else out

    squares = {x * x % p: x for x in range(1, p)}
    u, v, w = node[axis:] + node[:axis]
    for a, b in product(range(p), repeat=2):
        f = [z % p for z in rhs(a, b)]
        start = next((i for i, c in enumerate(f) if c), 7)
        if start % 2 or f[start] not in squares:
            continue
        r = start // 2
        g = [0] * 4
        g[r] = squares[f[start]]
        for k in range(r + 1, 4):
            g[k] = (
                (f[r + k] - sum(g[j] * g[r + k - j] for j in range(r + 1, k)))
                * pow(2 * g[r], -1, p)
                % p
            )
        hit = (u - a * v - b * w) % p == 0
        X = [a, b] + g
        f = equations(X)
        if any(c % p for c in f):
            continue
        rows = []
        for i in range(6):
            Y = X[:]
            Y[i] += p
            rows.append([(z - c) // p % p for z, c in zip(equations(Y), f)])
        jac = list(zip(*rows))
        pk = p
        try:
            for _ in range(40):
                vec, rank = solve_mod(jac, [-j // pk for j in f], p)
                if rank != 6:
                    raise ValueError()
                X = [s + t * pk for s, t in zip(X, vec)]
                pk *= p
                f = equations(X)
            Y = [ratrecon(s, pk) for s in X]
        except ValueError:
            continue
        if any(equations(Y)):
            continue
        line = [1, -Y[0], -Y[1]]
        yield primitive(line[-axis:] + line[:-axis])


if __name__ == "__main__":
    form = list(map(int, Path("form").read_text().split()))
    lines = set()
    for p in (31, 37, 41, 43, 47, 53, 59, 61):
        for i in range(3):
            lines.update(solve(form, [40, -7, 5], p, i))
    for row in sorted(lines):
        print(*row)
