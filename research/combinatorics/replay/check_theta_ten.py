"""Upper witnesses and nested starting data for THETA_DIMENSION_TEN.md.

Run with Python 3 for the binary checks. Add --primes under sage -python
for direct ternary counts through dimension 11 or 12. Use --grow H to
continue the family from 11 through H (requires GP, exponential work).
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations

# The first nineteen columns of Chubenko--Kurz, arXiv:2312.00885v3,
# p. 17, left matrix. Row 1 is the least significant bit.
COLUMNS = (365, 375, 791, 91, 613, 197, 313, 153, 457, 470, 678, 582, 1018,
           170, 330, 658, 802, 828, 960)
DATA = (37, 73, 137, 349, 641, 1277, 1361, 1801, 2621, 4133)
AUX = (33317, 13633, 12601, 9613, 7841, 30161, 6101, 21661, 27509, 18233,
       50033, 91873, 61121, 47441, 63977, 79561, 6961, 8093, 20021)
NEXT_DATA = DATA + (7901,)
NEXT_AUX = AUX + (89849, 2909, 13037, 170957, 102181, 14957)
NEW_BIT = (1, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0, 1)
NEXT_COLUMNS = tuple(x + 1024*b for x, b in zip(COLUMNS, NEW_BIT)) + (
    153, 738, 1120, 1026, 470, 183)


def independent_indices(columns):
    pivots = {}
    for i, x in enumerate(columns):
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                yield i
                break
            x ^= pivots[k]


def reading(u, data, aux, columns):
    """Fixed factors for the linear form indexed by u on these data bits."""
    if u == 0:
        return data[:3]
    fixed = tuple(p for j, p in enumerate(data) if u >> j & 1)
    restricted = [x & u if (x & u).bit_count() % 2 == 0 else 0 for x in columns]
    chosen = tuple(aux[i] for i in independent_indices(restricted))
    assert len(chosen) == len(fixed) - 1
    return fixed + chosen


def normalized_sum(h, n, words):
    return Fraction((1 << (n-h))*sum(1 << (n-w.bit_count()) for w in words), 3**n)


def binary(data, aux, columns):
    h = len(data)
    n = h + len(columns)
    assert len(columns) == len(aux)
    all_cols = tuple(1 << i for i in range(h)) + columns
    assert len(set(all_cols)) == n and all(0 < x < 1 << h for x in all_cols)
    words = []
    for u in range(1, 1 << h):
        zeros = [x for x in all_cols if (x & u).bit_count() % 2 == 0]
        assert len(list(independent_indices(zeros))) == h - 1
        words.append(sum(((x & u).bit_count() % 2) << j for j, x in enumerate(all_cols)))
    assert len(set(words)) == (1 << h) - 1
    assert all(x & y for x, y in combinations(words, 2))
    weights = Counter(w.bit_count() for w in words)
    if h == 10:
        assert weights == {10: 92, 12: 234, 14: 264, 16: 231, 18: 156, 20: 46}
    q = normalized_sum(h, n, words)
    assert q < 2
    supports = {reading(u, data, aux, columns) for u in range(1 << h)}
    assert len(supports) == 1 << h and max(map(len, supports)) == 2*h - 1
    assert all(len(s) % 2 and len(set(s)) == len(s) for s in supports)
    print(f"h={h}, n={n}, {len(words)} hyperplanes, {len(supports)} readings, Q={q}")


def candidates(primes, used, zeros):
    """Cubic residue implementation of c(3pq)/2 mod 2. Require a zero prefix."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                           "arithmetic/hecke-slice-profiles/replay"))
    from check_selmer_line import COMMON, LOCAL_TESTS, gp

    # Batches only limit the size of one call to GP.
    low = 3
    while True:
        high = low + (50000 if zeros else 500)
        script = COMMON + LOCAL_TESTS + f"""
pr={list(primes)}; avoid=Set({list(used)}); V=apply(vertex,pr);
Z=apply(v->v[3]*u^v[4][2],V);
{{
  forprime(q={low},{high},
    if(q%4==1 && kronecker(q,431)==-1 && !setsearch(avoid,q),
      my(P=idealprimedec(K,q)[1],b=0);
      for(i=1,#Z,
        my(t=nfmodpr(K,Z[i],P));
        require(t!=0,"local unit");
        if(t^((q-1)/2)!=1,if(i<={zeros},b=-1;break,b+=2^(i-1))));
      if(b>=0,print(q," ",b))))
}}
"""
        for line in gp(script).splitlines():
            yield tuple(map(int, line.split()))
        low = high + 1


def disjoint(h, words):
    """The last input bit distinguishes the old and new messages."""
    for u in range(1, 1 << h):
        rest = (1 << h) - 1 - u
        v = rest
        while True:
            if not words[u] & words[v + (1 << h)]:
                yield u, v + (1 << h)
            if not v:
                break
            v = (v - 1) & rest


def grow(data, aux, columns):
    """Extend once, stopping as soon as the new code is intersecting."""
    h = len(data)
    k = h + 1
    n = k + len(columns)
    limit = 0
    while 4**limit < (1 << (2*k + 2))*3**limit:
        limit += 1
    assert n <= limit

    def potential(length, words, pairs):
        q = normalized_sum(k, length, words[1:])
        return len(pairs)*Fraction(3, 4)**(limit-length) + q/2

    for p, mask in candidates(data+aux, data+aux, h):
        lifted = tuple(x + (((mask >> (h+i)) & 1) << h) for i, x in enumerate(columns))
        words = [u + sum(((x & u).bit_count() % 2) << (k+j) for j, x in enumerate(lifted))
                 for u in range(1 << k)]
        pairs = list(disjoint(h, words))
        value = potential(n, words, pairs)
        if value < 1:
            break
    data = data + (p,)
    stream = candidates(data, data+aux, 0)
    while pairs:
        assert n < limit
        for p, a in stream:
            extended = [w + (((a & u).bit_count() % 2) << n) for u, w in enumerate(words)]
            missing = [(u, v) for u, v in pairs if not extended[u] & extended[v]]
            new_value = potential(n+1, extended, missing)
            if new_value <= value:
                break
        aux += (p,)
        lifted += (a,)
        n += 1
        words, pairs, value = extended, missing, new_value
    assert normalized_sum(k, n, words[1:]) < 2
    print(f"h={k}, length {n} of at most {limit}, data={data}, helpers={aux}")
    return data, aux, lifted


def arithmetic(data, aux, columns):
    from sage.all import ZZ
    from check_code_theta import direct_counts
    pool = data + aux
    assert len(set(pool)) == len(pool)
    assert all(ZZ(p).is_prime(proof=True) and p % 4 == 1 and
               ZZ(p).kronecker(431) == -1 for p in pool)
    edges = list(combinations(data, 2)) + [(p, r) for p in data for r in aux]
    norms = [3*p*r for p, r in edges]
    assert len(set(norms)) == (330 if len(data) == 11 else 534)
    counts = direct_counts(norms)
    for p, r in combinations(data, 2):
        assert counts[3*p*r] % 4 == 0
    for j, r in enumerate(aux):
        for i, p in enumerate(data):
            assert counts[3*p*r] % 4 == 2*((columns[j] >> i) & 1)
    print(f"{len(norms)} direct coefficients, including the 235 for h=10, max index {max(norms)}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primes", action="store_true")
    parser.add_argument("--grow", type=int, default=11, metavar="H",
                        help="continue through dimension H using PARI/GP")
    args = parser.parse_args()
    if args.grow < 11:
        parser.error("H must be at least 11")
    binary(DATA, AUX, COLUMNS)
    stage = NEXT_DATA, NEXT_AUX, NEXT_COLUMNS
    binary(*stage)
    if args.primes and args.grow == 11:
        arithmetic(*stage)
    for height in range(12, args.grow+1):
        stage = grow(*stage)
        if height == 12:
            assert stage[0] == NEXT_DATA + (19037,)
            assert stage[1] == NEXT_AUX + (101, 113, 181, 193, 233, 293, 313, 373, 557,
                                           601, 653, 857, 1049, 1061)
            binary(*stage)
            if args.primes:
                arithmetic(*stage)
