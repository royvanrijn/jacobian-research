"""Binary checks for HECKE_SHA_CUBE_RESTRICTIONS.md, with both places explicit."""


def require(ok):
    if not ok:
        raise AssertionError("cube restriction check failed")


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def basis(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length() - 1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return [pivots[i] for i in sorted(pivots)]


def kernel(rows, width):
    eqs = basis(rows)
    free = (1 << width) - 1 - sum(1 << (x.bit_length() - 1) for x in eqs)
    result = []
    for i in bits(free):
        v = 1 << i
        for row in eqs:
            if (v & row).bit_count() % 2:
                v |= 1 << (row.bit_length() - 1)
        result.append(v)
    return result


# Block lengths count input coordinates, two per prime.
LENGTHS = (0, 2, 4, 12)
START = (0, 0, 2, 6)
WIDTH = sum(LENGTHS)


def graph(count, swaps, changes, places=2):
    """Expand diagonal units, old links and corrections as literal binary edges."""
    rows = [0] * (sum(LENGTHS[:count]) * places)

    def edge(i, j):
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i

    for i in range(len(rows) // places):
        for p in range(places):
            if i % 2 == 0:
                q = p ^ (swaps >> (i // 2) & 1)
                edge(i * places + p, (i + 1) * places + q)
    for j in range(2, count):
        for i in range(START[j]):
            for p in range(places):
                edge(i * places + p, (START[j] + 2*i) * places + p)
    # A nonzero correction connects both old places to both new places.
    for i, j, k in changes:
        for p in range(2):
            for q in range(2):
                edge(2*i + p, 2*(START[j] + 2*k + 1) + q)
    return rows


def affine_spaces():
    spaces = {frozenset([x]) for x in range(16)}
    for _ in range(4):
        spaces |= {s | frozenset(x ^ u for x in s) for s in spaces for u in range(1, 16)}
    return spaces


def check_rational(rows):
    # Equations for all fixed bits. Other bits are relaxed.
    def equations(space):
        out = []
        for j in range(4):
            values = {x >> j & 1 for x in space}
            if len(values) == 1:
                active = values.pop()
                for i in range(START[j], START[j] + LENGTHS[j]):
                    out.append(rows[i] if active else 1 << i)
        return out

    spaces = affine_spaces()
    planes = 0
    for s in spaces:
        if len(s) == 1:
            require(not kernel(equations(s), WIDTH))
            continue
        top = max(s) ^ min(s)
        flag = 1 << (top.bit_length() - 1)
        lo = {x for x in s if not x & flag}
        hi = s - lo
        require(not kernel(equations(lo) + equations(hi), WIDTH))
        if len(s) == 4:
            planes += 1
            eqs = [row for x in lo for y in hi for row in equations({x, y})]
            fixed = len(kernel(equations(s), WIDTH))
            d1 = sum(LENGTHS[j] for j in range(4)
                     if len({x >> j & 1 for x in lo}) == 1
                     and len({x >> j & 1 for x in s}) == 2)
            require(len(kernel(eqs, WIDTH)) == 2*d1 - fixed)
    require((len(spaces), planes) == (307, 140))
    print(len(spaces), "affine spaces,", planes, "plane intersections")


def check_cube():
    # The first block with inputs occupies four binary slots, the next eight.
    # Solve the output constraints defining P' and Q' separately.
    counts = [0, 0, 0]
    for swaps in range(8):
        for mask in range(16):
            rows = graph(3, swaps, [(i//2, 2, i % 2) for i in bits(mask)])
            pprime = kernel(rows[4:], 12)
            qprime = kernel(rows[:4], 12)
            require(len(pprime) == len(basis(x & 15 for x in pprime)) == 4)
            require(len(qprime) == len(basis(x >> 4 for x in qprime)) == 8)
            projected = [x & ~15 for x in pprime]
            require(len(basis(projected)) == 4)
            rho = len(basis(projected + qprime)) - len(qprime)
            require(rho == 2 * ((mask >> 1 ^ mask >> 2) & 1))
            counts[rho] += 1
    print("four-face ranks 0, 1, 2:", counts)


def check_ordinary():
    # Blocks b,c,d occupy 4,8,24 slots. The two opposite faces inside the
    # doubled groups impose zero output at c alone or at c and d together.
    counts = [0, 0, 0]
    for swaps in range(512):
        for bit in (0, 1):
            rows = graph(4, swaps, [(3, 3, 5)] if bit else [])
            l = basis((x >> 4) & 255 for x in kernel([v & 4095 for v in rows[4:12]], 12))
            other = basis((x >> 4) & 255 for x in kernel(rows[4:], 36))
            require(len(l) == len(other) == 4)
            change = len(basis(l + other)) - len(l)
            require(change == 2*bit)
            counts[change] += 1
    print("ordinary dimension changes 0, 1, 2:", counts)


if __name__ == "__main__":
    rational = graph(4, 0, [], 1)
    check_rational(rational)
    rational[0] ^= 1 << 2
    rational[2] ^= 1
    try:
        check_rational(rational)
    except AssertionError:
        print("deleted matching link rejected")
    else:
        raise AssertionError("failed negative control")
    check_cube()
    check_ordinary()
