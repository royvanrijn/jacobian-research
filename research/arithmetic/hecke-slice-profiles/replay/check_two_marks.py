#!/usr/bin/env python3
"""Finite binary controls for HECKE_TWO_MARKS.md. Run Python 3.10+ without -O.
Use sage -python check_two_marks.py --theta for the arithmetic control."""

from collections import Counter
from itertools import combinations, product


def rank(words):
    basis = {}
    for w in words:
        while w:
            i = w.bit_length()-1
            if i not in basis:
                basis[i] = w
                break
            w ^= basis[i]
    return len(basis)


def all_tables():
    # Coordinates 0,1,2 free, 3,4 marked. Enumerate via a Gray walk.
    variables = [sum(1 << x for x in range(32) if x >> i & 1) for i in range(5)]
    monos = variables + [u & v for u, v in combinations(variables, 2)]
    observed = [Counter() for _ in range(3)]
    three = set()
    sizes = Counter()
    q = 0
    for i in range(1 << len(monos)):
        if i:
            q ^= monos[(i & -i).bit_length()-1]
        tables = [(q >> (8*a)) & 255 for a in range(4)]
        constants = sum((tables[a] & 1) << (a-1) for a in (1, 2, 3))
        corrected = [w ^ (255 if w & 1 else 0) for w in tables]
        assert corrected[0] == corrected[1] ^ corrected[2] ^ corrected[3]
        rows = [sum(((w >> (1 << j)) & 1) << j for j in range(3))
                for w in corrected]
        matrices = []
        for w in corrected:
            matrices.append(tuple(((w >> (j+k)) ^ (w >> j) ^ (w >> k)) & 1
                                  for j, k in combinations((1, 2, 4), 2)))
        assert len(set(matrices)) == 1
        for t, (a, b) in enumerate(combinations((1, 2, 3), 2)):
            observed[t][constants, matrices[0], rows[a], rows[b]] += 1
        three.add(tuple(tables[1:]))
        # The nonzero imbalances are supported on an affine flat of marks.
        active = sum(w.bit_count() != 4 for w in tables)
        assert active in (0, 1, 2, 4)
        sizes[active] += 1
    assert len(three) == 32768
    for counts in observed:
        assert len(counts) == 8*8*8*8 and set(counts.values()) == {8}
    return len(three), dict(sorted(sizes.items()))


def private_triples():
    # One common subproduct, or two with different supports.
    # No lower degree coefficients used. All seven positions are tail.
    a, b = 32, 64
    triples = [sum(t) for t in combinations((1, 2, 4, 8, 16, a, b), 3)]
    def row(x):
        return sum(int(x & t == t) << i for i, t in enumerate(triples))
    blocks = {x: [row(x | j) for j in (0, a, b, a | b)] for x in range(32)}
    pairs = 0
    for x, y in product(range(32), repeat=2):
        if (x & ~y).bit_count() >= 3:
            assert rank(blocks[x]+blocks[y]) == 4 + rank(blocks[y])
            pairs += 1
    assert rank(blocks[7]) == 4
    # Delete the triples containing both marks. The quartet test then fails.
    filt = sum(int(t & (a+b) != a+b) << i for i, t in enumerate(triples))
    assert rank(w & filt for w in blocks[7]) == 3
    return pairs


def four_way():
    # Condition on c. Each chosen vector of third bits also occurs with
    # its common reversal. Discard unused bits rather than conditioning on them.
    both = []
    for c in (0, 1):
        outcomes = Counter()
        for q in product(range(2), repeat=4):
            if sum(q) % 2 != c:
                continue
            for z in product(range(2), repeat=4):
                states = tuple(4 if u else (8 if v else 16) for u, v in zip(q, z))
                outcomes[states] += 1
        total = sum(outcomes.values())
        assert total == 128
        for indexes in combinations(range(4), 3):
            marginal = Counter()
            for states, count in outcomes.items():
                marginal[tuple(states[i] for i in indexes)] += count
            for t in product((4, 8, 16), repeat=3):
                assert marginal[t] == total * 2**t.count(4) // 4**3
        both.append(outcomes[(8,)*4])
    assert both == [1, 0]
    return both


def translate_checks():
    # Coordinates of the residual restriction are labelled by the subsets
    # of the active directions. Product of inertia differences = diagonal
    # after coordinate sum. For a shorter restriction it vanishes.
    total = 0
    for support in range(4):
        elts = [x for x in range(4) if x & support == x]
        for x in range(1 << len(elts)):
            word = x
            for i in (1, 2):
                moved = sum(((word >> j) & 1) << elts.index(g ^ (i & support))
                            for j, g in enumerate(elts))
                word ^= moved
            assert word == 15 * (support == 3 and x.bit_count() % 2 == 1)
            total += 1
    # Difference of two second bits and the second difference of four
    # third bits. Check the indicator expansion even off the joint zero.
    for u, v, s in product(range(2), repeat=3):
        value = sum((-1)**(s+eps*u) for eps in range(2)) * (u == v)
        assert value == 2 * (-1)**s * (u == v == 0)
    for lower in product(range(2), repeat=3):
        t, a, b = lower
        faces = [t, t ^ a, t ^ b, t ^ a ^ b]
        assert sum(faces) % 2 == 0
        assert (sum(faces) == 0) == (sum(lower) == 0)
    return total


def fluctuation_check():
    rad = []
    for r in range(5):
        cases = Counter()
        for a, b, d in product(range(1 << r), repeat=3):
            cases[(a, b, d, a ^ b ^ d).count(0)] += 1
        assert cases[4] == 1 and cases[3] == 0
        rad.append(cases[4]/sum(cases.values()))
    means = []
    for l in (2, 4, 6):
        def q(x):
            return sum((x >> i) & (x >> (i+1)) & 1 for i in range(0, l, 2)) % 2

        signs = [1-2*q(x) for x in range(1 << l)]
        value = sum(signs[a]*signs[b]*signs[d]*signs[a ^ b ^ d]
                    for a, b, d in product(range(1 << l), repeat=3))
        assert value == 1 << (2*l)
        means.append(value/2**(3*l))
    return rad, means


def theta_pair():
    """Optional exact coefficient control. No BSD or spin conjecture in this test."""
    from check_prime_spin import coefficients
    from check_prime_pairing import BASE, gp
    a, b = 19417, 2393
    # The first bit on this plane was also checked in check_selmer_line.
    out = gp(BASE + r"""
require(admissible(19417)&&admissible(2393),"eligibility");
{
for(i=1,3,
  my(m=[19417,2393,19417*2393][i],T=elltwist(E,d*m),red=ellglobalred(T));
  require(T.disc==-431*(d*m)^6&&red[1]==431*(d*m)^2&&red[3]==4,"local factors");
  require(polisirreducible(elldivpol(T,2))&&ellrank(T)[3]==0,"first pairing");
)
}
print("local data checked");
""")
    assert out.strip() == "local data checked"
    values = coefficients([a, b, a*b], 1)
    assert values == {a: 120, b: 0, a*b: 168}
    return values


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--theta", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("inertia inputs", translate_checks())
    print("full tables and active counts", all_tables())
    print("private-triple rank tests", private_triples())
    print("four exact eights per 128 histories for c=0,1", four_way())
    print("four active and sign means", fluctuation_check())

    if args.theta:
        print("theta coefficients", theta_pair())
