"""Exact local checks for the four-braid fifth-root obstruction (Python 3)."""

from collections import Counter
from itertools import product

if not __debug__:
    raise SystemExit("Run without -O so that the checks are enabled.")

# Z[z]/Phi_5, in ascending powers through z^3.
zero = (0, 0, 0, 0)
one = (1, 0, 0, 0)
z = (0, 1, 0, 0)


def add(*xs):
    return tuple(map(sum, zip(*xs, strict=True)))


def neg(x):
    return tuple(-a for a in x)


def sub(x, y):
    return add(x, neg(y))


def star(x):
    a, b, c, d = x
    return (a-b, -b, d-b, c-b)


def mul(x, y):
    a = [0]*5
    for i, r in enumerate(x):
        for j, s in enumerate(y):
            a[(i+j) % 5] += r*s
    return tuple(v-a[4] for v in a[:4])


def norm(x):
    return mul(x, star(x))


D = sub(one, z)


def inner(x, y):
    """The Hermitian product scaled by D=1-z, in either dimension."""
    ans = zero
    for i, coord in enumerate(x):
        row = mul(D, y[i])
        if i:
            row = add(row, mul(z, y[i-1]))
        if i+1 < len(y):
            row = sub(row, y[i+1])
        ans = add(ans, mul(star(coord), row))
    return ans


def variance(x):
    return 5*sum(a*a for a in x)-sum(x)**2


def check_stabilizer():
    ks = [x for x in product(range(-4, 5), repeat=4) if variance(x) < 18]
    roots = [(x, y) for x, y in product(ks, repeat=2) if inner((x, y), (x, y)) == D]
    pairs = sum(inner(x, y) == neg(one) for x, y in product(roots, repeat=2))
    print("coordinate candidates, unit columns, ordered frames:", len(ks), len(roots), pairs)
    assert (len(ks), len(roots), pairs) == (161, 120, 600)


def act(m, x):
    return tuple(add(*(mul(a, b) for a, b in zip(row, x, strict=True))) for row in m)


def mm(m, n):
    return tuple(zip(*(act(m, col) for col in zip(*n)), strict=True))


def scale(a, x):
    return tuple(mul(a, b) for b in x)


def check_directions():
    identity = tuple(tuple(one if i == j else zero for j in range(3)) for i in range(3))
    a, b, c = [identity[:i]+(row,)+identity[i+1:]
               for i, row in enumerate(((z, one, zero), (neg(z), z, one), (zero, neg(z), z)))]
    v = ((1, 2, 2, 1), (2, 2, 1, 0), one)
    phi = (0, 0, -1, -1)
    assert inner(v, v) == neg(mul(D, phi))
    assert act(a, v) == act(b, v) == v
    for m in (a, b, c):
        for x, y in product(identity, repeat=2):
            assert inner(act(m, x), act(m, y)) == inner(x, y)
    abc = mm(a, mm(b, c))
    square = mm(abc, abc)
    assert mm(square, square) == tuple(scale(star(z), row) for row in identity)
    group = [identity]
    seen = set(group)
    for m in group:
        for g in (a, b):
            h = mm(g, m)
            if h not in seen:
                seen.add(h)
                group.append(h)
    assert len(group) == 600
    for sign, step in [(1, c), (-1, mm(mm(c, c), mm(c, c)))]:
        w = act(step, v)
        assert norm(w[2]) == norm(norm(phi))
        u = tuple(map(sub, w, scale(w[2], v)))
        assert u[2] == zero
        bot = norm(inner(u, u))
        assert bot != zero
        counts = Counter()
        for g in group:
            y = act(g, u)
            top = norm(inner(u, y))
            num = sub(add(top, top), bot)
            if num == bot:
                counts["same"] += 1
            elif num == neg(bot):
                counts["opposite"] += 1
            else:
                assert add(*([mul(num, num)]*5)) == mul(bot, bot)
                counts["other"] += 1
        print("direction counts at sign", sign, dict(counts))
        assert counts == {"same": 50, "opposite": 50, "other": 500}


def check_trace():
    # Build all reachable planar pairings by appending E_i. Matrix products
    # are tracked by the rank-one row rule, including any removed circles.
    vertical = tuple(range(4, 8)) + tuple(range(4))
    reps = {vertical: ()}
    todo = [vertical]
    for m in todo:
        for i in range(3):
            a, b = 4+i, 5+i
            if m[a] == b:
                continue
            n = list(m)
            n[m[a]], n[m[b]] = m[b], m[a]
            n[a], n[b] = b, a
            if tuple(n) not in reps:
                reps[tuple(n)] = reps[m]+(i,)
                todo.append(tuple(n))
    assert len(reps) == 14
    # Each non-scalar representation of a word is an outer product.
    def block(word, size, delta):
        if not word:
            return tuple(int(i == j) for i in range(size) for j in range(size))
        seq = tuple(i % size for i in word)
        def entry(i, j):
            return delta if i == j else int(abs(i-j) == 1)
        coeff = 1
        for i, j in zip(seq, seq[1:]):
            coeff *= entry(i, j)
        return tuple(coeff*entry(seq[-1], j) if i == seq[0] else 0
                     for i in range(size) for j in range(size))

    for m, word in reps.items():
        # Verify the right-action table as polynomial identities too.
        assert len(word) <= 4
        for i in range(3):
            a, b = 4+i, 5+i
            n = list(m)
            circle = m[a] == b
            if not circle:
                n[m[a]], n[m[b]] = m[b], m[a]
                n[a], n[b] = b, a
            reduced = reps[tuple(n)]
            assert reduced
            for d, size in product(range(7), (2, 3)):
                r = block(reduced, size, d)
                assert block(word+(i,), size, d) == tuple(d*x if circle else x for x in r)

        seen = set()
        loops = 0
        for j in range(8):
            if j in seen:
                continue
            loops += 1
            while j not in seen:
                seen.update((j, m[j]))
                j = vertical[m[j]]

        def cyclic_trace(seq, dim, delta):
            if not seq:
                return dim
            ans = 1
            for i, j in zip(seq, seq[1:]+seq[:1], strict=True):
                ans *= delta if i == j else int(abs(i-j) == 1)
            return ans

        # Degree at most max(4,2+word length) in the loop variable.
        for d in range(5+len(word)):
            value = ((0 if word else d**4-3*d**2+1)
                     + (d*d-1)*cyclic_trace(word, 3, d)
                     + cyclic_trace(tuple(i % 2 for i in word), 2, d))
            assert value == d**loops
    print("planar trace identities:", len(reps))


if __name__ == "__main__":
    check_trace()
    check_stabilizer()
    check_directions()
