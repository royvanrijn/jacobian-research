"""Finite binary checks for Section 8. Run with python3 second.py."""
from collections import Counter
from itertools import combinations


def dot(x, y):
    return (x & y).bit_count() & 1


def span(vectors):
    result = {0}
    for v in vectors:
        result |= {a ^ v for a in result}
    return result


def basis(vectors):
    out = []
    for v in sorted(vectors):
        if v not in span(out):
            out.append(v)
    return out


def wedge(x, y, d):
    return sum(((((x >> i) & (y >> j)) ^ ((x >> j) & (y >> i))) & 1) << k
               for k, (i, j) in enumerate(combinations(range(d), 2)))


def plane_bit(space, z, coords, dim):
    # coords gives coordinates on the hyperplane killed by the row.
    alive = [coords[x] for x in space if x and not dot(z, x)]
    if len(alive) == 7:
        return 0
    assert len(alive) == 3 and alive[0] ^ alive[1] == alive[2]
    return wedge(*alive[:2], dim)


def check_words(h):
    # Low bits 0,1 are the distinguished vertices. Use the full simplex
    # as a blocking set. Only the chosen h-1 columns enter a reading.
    n = 1 << (h+2)
    spaces = []
    for w in range(1, 1 << h):
        labels = basis([l for l in range(1, 1 << h) if not dot(l, w)])
        assert len(labels) == h-1
        matrix = [sum(dot(1 << i, l << 2) << (h+2+j) for j, l in enumerate(labels))
                  for i in range(h+2)] + [l << 2 for l in labels]
        kernel = [x for x in range(1 << len(matrix)) if not any(dot(x, r) for r in matrix)]
        assert set(kernel) == span((1, 2, w << 2))
        spaces.append(kernel)
    # A border on an independent set of 2h+1 vertices leaves nullity >= 4.
    assert 2*h >= 4 and (1 << h)-1 >= 2*h-1
    code = {sum(dot(w, u) << (w-1) for w in range(1, 1 << h))
            for u in range(1 << h)}
    total, selected = Counter(), Counter()
    z_forms = 0
    for z in range(n):
        live = [x for x in range(n) if not dot(x, z)]
        coords = {0: 0}
        for j, b in enumerate(basis(live)):
            coords.update({x ^ b: i | (1 << j) for x, i in coords.items()})
        assert set(coords) == set(live)
        dim = len(basis(live))
        wedges = [plane_bit(s, z, coords, dim) for s in spaces]
        law = Counter()
        for form in range(1 << (dim*(dim-1)//2)):
            word = sum(dot(form, bit) << j for j, bit in enumerate(wedges))
            assert word in code
            law[word] += 1
        z_forms += law.total()
        # Each row has equal mass, including the zero row.
        weight = (1 << (h+2)) // len(law)
        assert len(set(law.values())) == 1
        for word in law:
            total[word] += weight
            if z & 3:
                selected[word] += weight
        if z & 3:
            assert law.keys() == code
    assert selected.keys() == code and len(set(selected.values())) == 1
    assert 4*selected.total() == 3*total.total()
    for word in code:
        assert 8*len(code)*total[word] == total.total()*(7 + (len(code) if word == 0 else 0))
    print("dimension", h, "row and form pairs", z_forms, "laws verified")


def check_limit():
    planes = [[x for x in range(16) if not dot(l, x)] for l in range(1, 16)]
    compatible = []
    for z in range(16):
        live = {x: x for x in range(16) if not dot(z, x)}
        compatible.append([plane_bit(s, z, live, 4) for s in planes])
    counts = Counter()
    for i, j, k in combinations(range(15), 3):
        counts[sum(bool(r[i] and r[j] and r[k] and r[i] ^ r[j] == r[k])
                   for r in compatible)] += 1
    assert max(counts) == 12 and counts.total() == 455
    print("compatible rows out of 16, triple counts", sorted(counts.items()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for h in (2, 3, 4):
        check_words(h)
    check_limit()
