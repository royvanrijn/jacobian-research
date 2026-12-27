"""Finite binary checks of the initial graph in HECKE_INTEGRAL_SELMER_TOWER.md."""

from itertools import combinations, combinations_with_replacement, product


def echelon(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length() - 1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return pivots


def kernel(n, rows):
    pivots = echelon(rows)
    basis = []
    for i in range(n):
        if i not in pivots:
            x = 1 << i
            for j in sorted(pivots):
                if (x & pivots[j]).bit_count() % 2:
                    x |= 1 << j
            basis.append(x)
    return basis


def graph(a, b, c, d, u, h):
    """Use one pair per prime or root pair. Return types and constant rows."""
    types, rows = [], []

    def link(i, j):
        assert i != j
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i

    def add(kind, bit=0):
        i = len(rows)
        types.append(kind)
        rows.extend([0, 0])
        if bit:
            link(i, i + 1)
        return i

    def connect(i, j):
        link(i, j)
        link(i + 1, j + 1)

    t = min(max(a - d, 0), c - b, u)
    if h == 1 and t:
        t -= 1
        h = 0

    matched, unused = [], []
    for z in range(a):
        root, p, q = add("Z"), add("P"), add("Q", z >= d)
        connect(root, p)
        connect(root, q)
        if z < d:
            matched.append((q, 1))
        elif z < d + t:
            connect(p, add("Q"))
        else:
            unused.append(q)
    for _ in range(b):
        p, q = add("P"), add("Q")
        connect(p, q)
        matched.append((q, 0))
    spare = [add("Q", 1) for _ in range(u - t)]
    isolated = [0] * (c - b - t) + [1] * max(0, d - a)
    if h == 1:
        if matched:
            q, bit = matched[0]
            link(q, q + 1)
            isolated.append(bit)
        elif isolated:
            bit = isolated.pop()
            i, j = add("S", bit), add("S", bit)
            link(i, j + 1)
        elif unused:
            connect(unused[0], add("S", 1))
        else:
            q = spare[0]
            link(q, q + 1)
            connect(q, add("S"))
    for bit in isolated:
        add("S", bit)
    if h >= 2:
        if h % 2:
            i, j, k = add("S"), add("S"), add("S")
            link(i, k + 1)
            link(j, i + 1)
            link(k, j + 1)
            link(j, k + 1)
        for _ in range((h - 3 * (h % 2)) // 2):
            i, j = add("S"), add("S", 1)
            link(i, j + 1)
            link(j, i + 1)
    return types, rows


def verify(case, types, rows):
    a, b, c, d, u, h = case
    n = len(rows)
    assert n == 2 * len(types)
    # 0 = unramified, 1 and 2 = the two ramified planes. Z keeps root output zero.
    labels = {"P": [0, 1, 0, 1], "Q": [0, 0, 1, 1],
              "S": [0, 0, 1, 2], "Z": [1, 1, 1, 1]}

    def equations(vertices):
        for i, row in enumerate(rows):
            local = {labels[types[i // 2]][x] for x in vertices}
            if len(local) == 1:
                yield (1 << i, row, row ^ (1 << (i ^ 1)))[local.pop()]

    def relaxed(*vertices):
        return kernel(n, equations(vertices))

    singles = [relaxed(i) for i in range(4)]
    assert [len(x) for x in singles] == [2*a, 2*b, 2*c, 2*d]
    assert len(echelon(sum(singles, []))) == 2 * (a + b + c + d)
    assert not kernel(n, [*equations([0, 1]), *equations([2, 3])])
    p, q, s = map(types.count, "PQS")
    edges = [len(relaxed(*edge)) for edge in combinations(range(4), 2)]
    assert edges == [2*x for x in (p, q+s, p+q+s, p+q+s, q+s, p+s)]
    assert len(relaxed(0, 1, 2, 3)) == 2 * (p + q + s)
    assert q - p == u
    assert 2*p + s - a - b - c - d == max(0, a+b-c-d, a-d-u) + h


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    count = 0
    triples = combinations_with_replacement(range(4), 3)
    for a, triple, u, h in product(range(5), triples, range(4), range(5)):
        if h == 1 and not (a + triple[-1] + u):
            continue
        case = (a, *triple, u, h)
        verify(case, *graph(*case))
        count += 1
    # Delete the entire P-Q link for a single pair at vertex 1.
    case = (0, 1, 1, 1, 0, 0)
    types, rows = graph(*case)
    verify(case, types, rows)
    rows[:4] = [0] * 4
    try:
        verify(case, types, rows)
    except AssertionError:
        print(count, "biquadratic graphs passed, deleted link rejected")
    else:
        raise AssertionError("deleted link went undetected")


if __name__ == "__main__":
    main()
