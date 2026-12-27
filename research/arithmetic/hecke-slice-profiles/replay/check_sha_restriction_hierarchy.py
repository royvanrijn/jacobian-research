"""All signed norm images and their inclusions for the four-dimensional test."""

from itertools import combinations

from check_sha_cube_restrictions import affine_spaces, basis, bits

# A byte is two copies of the four-place permutation module. The six bytes
# are the high bits of z0,z1, then u,l, then the low bits of z0,z1.
GENERATORS = [1 << i for i in range(16, 48)]
SIGMA, TAU = 4, 8


def require(test):
    if not test:
        raise AssertionError("restriction hierarchy check failed")


def add(x, y):
    return x ^ y ^ ((x & y) >> 32)


def negative(x):
    return x ^ (x >> 32)


def span(rows):
    # Triangular subgroup basis, retaining doubles when a pivot has order 4.
    pivots = {}
    pending = list(rows)
    while pending:
        x = pending.pop()
        while x:
            i = x.bit_length() - 1
            if i not in pivots:
                pivots[i] = x
                pending.append(add(x, x))
                break
            x = add(x, pivots[i])
    return pivots


def contains(pivots, x):
    while x:
        i = x.bit_length() - 1
        if i not in pivots:
            return False
        x = add(x, pivots[i])
    return True


def translate(x, g):
    if g & 1:
        a = x & 0x555555555555
        x = (a << 1) | ((x ^ a) >> 1)
    if g & 2:
        a = x & 0x333333333333
        x = (a << 2) | ((x ^ a) >> 2)
    return x


def delta(x, mask):
    out = 0
    for g in bits(mask):
        out ^= translate(x, g)
    return out


def act(g, x, mask):
    # The binary triple (p,u,v) has high bits (p+v,v).
    if g & SIGMA:
        a, b, extra = x >> 32 & 255, x >> 40, x >> 24 & 255
        x = negative(x) ^ extra ^ (extra << 8) ^ ((a ^ b ^ delta(b ^ extra, mask)) << 16)
    if g & TAU:
        x ^= (x >> 32) & 0xff00
    return translate(x, g)


def norm_image(space, mask):
    v = min(space)
    annihilator = basis(g for g in range(16)
                        if all(((x ^ v) & g).bit_count() % 2 == 0 for x in space))
    rows = GENERATORS
    for g in annihilator:
        sign = negative if (g & v).bit_count() % 2 else lambda x: x
        rows = [add(x, sign(act(g, x, mask))) for x in rows]
    return span(rows)


def identify(space, x, mask):
    if {a >> 2 for a in space} == {1, 3}:  # translated c-line
        return x ^ delta(x >> 8 & 255, mask)
    return x


def check_actions(mask):
    for x in GENERATORS:
        for i in (1, 2, SIGMA, TAU):
            require(act(i, act(i, x, mask), mask) == x)
            require(act(i, add(x, x), mask) == add(act(i, x, mask), act(i, x, mask)))
            for j in (1, 2, SIGMA, TAU):
                require(act(i, act(j, x, mask), mask) == act(i ^ j, x, mask))


def compare(spaces, left, right, mask):
    # Same shear is its own inverse. Check both directions on generating sets.
    for a in spaces:
        for source, target, i, j in ((left, right, 0, mask), (right, left, mask, 0)):
            for x in source[a].values():
                y = identify(a, x, mask)
                require(contains(target[a], y))
                for g in (1, 2, SIGMA, TAU):
                    require(identify(a, act(g, x, i), mask) == act(g, y, j))
    covers = 0
    for a, b in combinations(sorted(spaces, key=len), 2):
        if len(b) == 2 * len(a) and a < b:
            covers += 1
            for x in left[a].values():
                y = identify(a, x, mask)
                require(contains(left[b], x) and contains(right[b], y))
                require(y == identify(b, x, mask))
    return covers


def rank_test(images):
    # L = (P+P') intersect Q. The two P images are complementary to Q
    # individually in S. Compute dim(L+Q')-dim(Q') by projecting along P.
    p, pp, q, qp = (list(images[frozenset(x for x in range(16) if x & g == v)].values())
                    for g, v in ((TAU, 0), (TAU, TAU), (SIGMA, 0), (SIGMA, SIGMA)))
    require([len(p), len(pp), len(q), len(qp)] == [8, 8, 16, 16])
    require(len(basis(p + q)) == len(basis(pp + q)) == 24)
    require(all(x < 256 for x in p))
    projection = [x ^ (x & 255) ^ (x >> 8 & 255) for x in pp]
    require(all(contains(span(q), x) for x in projection))
    return len(basis(projection + qp)) - len(qp)


def main():
    spaces = affine_spaces()
    proper = {a for a in spaces if len(a) < 16}
    require(len(proper) == 306 and sum(len(a) == 8 for a in proper) == 30)
    images = {}
    for mask in (0, 15, 3):  # 0, (1+h1)(1+h2), 1+h1
        check_actions(mask)
        images[mask] = {a: norm_image(a, mask) for a in spaces}
        full = images[mask][frozenset(range(16))]
        require(len(full) == 48 and len(span(add(x, x) for x in full.values())) == 16)
    covers = compare(proper, images[0], images[15], 15)
    ranks = [rank_test(images[m]) for m in (0, 15)]
    require(covers == 1500 and ranks == [0, 2])
    print(len(proper), "proper affine spaces, 30 hyperplanes,", covers, "covers, ranks", ranks)
    # A linear term is already visible over the first auxiliary field.
    a = frozenset(x for x in range(16) if not x & 2)
    q = frozenset(x for x in a if not x & SIGMA)
    qp = frozenset(x for x in a if x & SIGMA)
    changes = []
    for m in (0, 15, 3):
        doubles = span(add(x, x) for x in images[m][a].values())
        # Q restricted to 2X has precisely the v-axis at these two places.
        vrows = [translate(5 << shift, h) * 257 for h in (0, 1) for shift in (0, 4)]
        require(all(contains(doubles, x) and contains(images[m][q], x) for x in vrows))
        require(len(doubles) + len(images[m][q]) -
                len(span([*doubles.values(), *images[m][q].values()])) == len(vrows))
        changes.append(len(basis(vrows + list(images[m][qp].values()))) - len(images[m][qp]))
    require(changes == [0, 0, 2])
    print("first three-space ranks for zero, quadratic and linear terms", changes)


if __name__ == "__main__":
    main()
