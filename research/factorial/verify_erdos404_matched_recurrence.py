"""Exact template and small path checks for ERDOS_404_MATCHED_RECURRENCE.md."""

P = 257
TEMPLATES = (range(2, 31), range(47, 76))


def table(sites, modulus):
    """Bit t of levels[k] records t reachable with the first k sites."""
    weights = [1]
    for i in range(1, P):
        weights.append(weights[-1] * (i - P) % modulus)
    keep = (1 << modulus) - 1
    bits = 1
    for i in sites:
        w = weights[i]
        bits |= ((bits << w) & keep) | (bits >> (modulus - w))
    return bits.bit_count()


def examples():
    # At exact depth, d=p, W=2p, s=0. Only the first layer
    # is needed for either low carrier. Use all low labels.
    for r, u in ((4, 1), (19, 3), (40, P - 1)):
        N = P**r * u
        Q = P ** (r + 1)
        w = [1]
        for i in range(1, 2 * P):
            w.append(w[-1] * (N - 2 * P + i) % Q)
        carriers = []
        for sites in TEMPLATES:
            lookup = {0: 0}
            for i in sites:
                for v, mask in list(lookup.items()):
                    lookup.setdefault((v + w[i]) % P, mask | (1 << i))
            assert len(lookup) == P
            vals = []
            for v in range(P):
                vals.append(sum(w[i] for i in sites if lookup[v] >> i & 1) % Q)
            carriers.append(vals)
        R, C = carriers
        for b in range(P):
            x = acc = 0
            for site in [P - 1] * P + [P]:
                y = (x + w[site]) % P
                common = C[(b - y) % P]
                plus = R[x] + w[site] + common
                minus = R[y] + common
                assert plus % P == minus % P == b
                acc = (acc + (plus - minus) // P) % (Q // P)
                x = y
            assert x == 0
            assert acc == (N * w[P - 1] // P) % (Q // P)
            assert acc % (P ** (r - 1)) == 0 and acc != 0
        print(f"exact r={r}, unit={u}, checked {P} labels")


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    a, b = map(set, TEMPLATES)
    assert a.isdisjoint(b) and (a | b) <= set(range(1, P - 1))
    for sites in TEMPLATES:
        size = table(sites, P**3)
        print(f"offsets {sites.start}..{sites.stop - 1}: {size} residues")
        assert size == P**3
    examples()


if __name__ == "__main__":
    main()
