"""Exact two-layer replay for ERDOS_404_ADAPTIVE_PREFIX.md. Run with assertions."""
from collections import Counter

P = 257
Q = P**3
ROWS = 16
Y = 127
B = 42


def layer(n, count, modulus):
    # n is the first index. Include its factorial with weight 1.
    v = 1
    weights = []
    for i in range(P):
        if i < count:
            weights.append(v)
        v = (v * (n+i+1)) % modulus
    return weights, v


def subsets(weights, modulus):
    values = [0]
    for v in weights:
        values += [(x+v) % modulus for x in values]
    return values


def early_masks():
    weights, h = layer(-2*P, 20, P*P)
    assert h % P == 0 and h
    target = h*Y % (P*P)
    low = subsets(weights[:10], P*P)
    high = subsets(weights[10:], P*P)
    table = {}
    for i, v in enumerate(low):
        table.setdefault(v, []).append(i)
    choices = [(j << 10)+i for j, v in enumerate(high)
               for i in table.get((target-v) % (P*P), ())]
    assert len(choices) == 24 and choices == sorted(set(choices))
    return choices[:ROWS]


def suffix_masks():
    weights, _ = layer(-P, 16, P*P)
    seen = {}
    for mask, a in enumerate(subsets(weights, P*P)):
        if a % P == (B-Y) % P:
            seen.setdefault(a//P, mask)
    assert len(seen) == 167
    return list(seen.values())[:118]


def evaluate(mask, weights):
    assert 0 <= mask < 1 << len(weights)
    return sum(x for i, x in enumerate(weights) if mask >> i & 1)


def neighbours(u, early, late):
    n = (u or P)*P**2
    ew, h = layer(n-2*P, 20, Q)
    lw, _ = layer(n-P, 16, Q)
    assert h % P == 0 and h % (P*P)
    inverse = pow(h//P, -1, P*P)
    prefix = []
    suffix = [evaluate(mask, lw) % (P*P) for mask in late]
    assert len(set(suffix)) == len(late)
    assert all(v % P == (B-Y) % P for v in suffix)
    for mask in early:
        e = evaluate(mask, ew) % Q
        assert e % P == 0
        x = e//P * inverse % (P*P)
        assert x % P == Y
        row = []
        for v in suffix:
            z = ((x+v-B)//P) % P
            # Verify also in the original early units, retaining the label carry.
            assert (e+h*v-h*(B+P*z)) % Q == 0
            row.append(z)
        assert len(set(row)) == len(late)
        prefix.append(row)
    return prefix


def hall(rows):
    # All rows have mass 1/16. Multiply a cut's slack by 16*257.
    sets = [sum(1 << x for x in row) for row in rows]
    unions = [0]
    smallest = P*ROWS
    for bit, candidate in enumerate(sets):
        for j in range(1 << bit):
            extended = unions[j] | candidate
            slack = ROWS*extended.bit_count()-P*(1+j.bit_count())
            if len(unions) == (1 << ROWS)-1:
                assert slack == 0
            else:
                smallest = min(smallest, slack)
            unions.append(extended)
    assert len(unions) == 1 << ROWS and smallest > 0
    return smallest


def check():
    early, late = early_masks(), suffix_masks()
    short_misses = []
    margins = Counter()
    for u in range(P):
        rows = neighbours(u, early, late)
        short = set().union(*(row[:-1] for row in rows))
        short_misses.extend((u, z) for z in range(P) if z not in short)
        margins[hall(rows)] += 1
    assert short_misses == [(111, 45), (170, 245)]
    assert min(margins) == 241 and late[-1] == 38104
    print("Literal early masks", early)
    print("Misses at 117", short_misses)
    print("Scaled minimum proper cut slack at 118", min(margins))
    print("Parameters and nonempty cuts", sum(margins.values()), P*((1 << ROWS)-1))
    print("Last mask", late[-1])


if __name__ == "__main__":
    check()
