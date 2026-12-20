"""Transvections and the initial pair above 212651. Run with sage -python.

The base comparison uses check_a5_integral.py --symbols separately.
Here we bound binary lower-entry characters, without any raised symbols.
A surviving class is a necessary test, never a constructed deformation.
"""

from itertools import combinations

from sage.all import ZZ, kronecker, pari

from check_a5_integral import dec, evaluate, field, tests

P = 212651
SPLIT = tests[P] + [2309, 2393, 2441, 4957, 5051]
COUNTS = {
    107: [1524, 621, 234, 84, 42, 21, 15, 12, 12, 12],
    631: [1500, 561, 234, 114, 51, 39, 24, 21, 18, 12],
    3319: [1860, 669, 264, 120, 69, 27, 15, 15, 12, 12],
}


def residues(B, basis, places):
    """Bit i is the Legendre bit at the ith degree-one prime."""
    ans = []
    for u in basis:
        mask = 0
        for i, t in enumerate(places):
            l = int(t[0])
            assert t[2] == t[3] == 1 and l % 2 == 1
            r = B.nfmodpr(u, t)
            assert r != 0
            e = r ** ((l - 1) // 2)
            assert e == 1 or e == -1
            mask |= int(e == -1) << i
        ans.append(mask)
    return ans


def main():
    pari.allocatemem(2**29)
    B = field(P)  # proves odd class number by the regulator and the rank below
    units = [pari(-1), *B.bnf_get_fu()]
    assert len(units) == 9
    split = []
    for l in SPLIT:
        assert ZZ(l).is_prime() and dec(B, l) == [(1, 1)] * 15
        split.append(B.idealprimedec(l))
    rows = [residues(B, units, ts) for ts in split]
    assert [v for v in range(512) if not any(evaluate(v, r) for r in rows[:5])] == [0]
    old = [v for v in range(512)
           if all(evaluate(v, r).bit_count() in (0, 8) for r in rows)]
    assert len(old) == 4 and all(v ^ w in old for v in old for w in old)
    assert P % 5 == 1
    # A proposed additional prime with a different cycle type.
    assert ZZ(3853).is_prime() and dec(B, 3853) == [(1, 3)] * 5
    print("3853: order three, excluded")
    for q, expected in COUNTS.items():
        assert ZZ(q).is_prime() and kronecker(-P, q) == -1
        assert dec(B, q) == [(1, 1)] * 3 + [(1, 2)] * 6
        primes = B.idealprimedec(q)
        fixed = [t for t in primes if t[3] == 1]
        moving = [t for t in primes if t[3] == 2]
        gens = []
        for t in moving:
            a = B.nfbasistoalg(B.bnfisprincipal(t)[1])
            assert B.idealhnf(a) == B.idealhnf(t)
            gens.append(a)
        end = residues(B, units + gens, fixed)
        assert all(evaluate(v, end) == 0 for v in old)
        # Allow every weight-four support on the six pairs, even if it
        # need not occur for a linear functional on the residual column.
        new = [v + sum(1 << (9 + i) for i in subset)
               for subset in combinations(range(6), 4) for v in range(512)]
        assert len(set(new)) == 7680
        counts = []
        for ts, row in zip(split, rows):
            masks = row + residues(B, gens, ts)
            new = [v for v in new if evaluate(v, masks).bit_count() in (0, 8)]
            counts.append(len(new))
        assert counts == expected
        terminal = {evaluate(v, end) for v in new}
        assert terminal == ({3, 5, 6} if q == 107 else {0})
        if q in (631, 3319):
            other = 3319 if q == 631 else 631
            there = [t for t in B.idealprimedec(other) if t[3] == 1]
            assert len(there) == 3
            cross = residues(B, units + gens, there)
            assert {evaluate(v, cross) for v in new} == {0}
            print(q, "at", other, "all twelve readings zero")
        print(q, "old 4, terminal weight 0; new", counts,
              "terminal weights", sorted({w.bit_count() for w in terminal}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
