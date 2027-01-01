"""Finite controls for QUANTUM_CODES.md. Python 3 and PARI/GP, no database."""
from collections import Counter
from itertools import combinations
from math import comb

from check_code_l_values import codes
from check_selmer_cuts import dot, gp, span

POOL = (13, 241, 269, 401, 853)
Q = 3


def pair_graph():
    """Use only the second and third outputs of ellrank on each pair twist."""
    rows = gp(f"""
E=ellinit([1,-1,1,-9,-8]); P={list(POOL)}; q={Q};
{{
  if(!isprime(q)||q%4!=3||862%q==0||!polisirreducible(Mod(1,q)*(x^3-x-8)),error("moving prime"));
  if(#Set(P)!=5||!polisirreducible(elldivpol(E,2)),error("pool or torsion"));
  for(i=1,#P,
    if(!isprime(P[i])||P[i]%4!=1||kronecker(P[i],431)!=-1,error("fixed prime"));
    for(j=i+1,#P,
      my(T=elltwist(E,-q*P[i]*P[j]),v=ellrank(T));
      print(i," ",j," ",v[2]," ",v[3])
    )
  )
}}
""")
    data = [tuple(map(int, row.split())) for row in rows.splitlines()]
    assert [(i, j) for i, j, _, _ in data] == list(combinations(range(1, 6), 2))
    assert all(upper + s == 2 and s in (0, 2) for _, _, upper, s in data)
    edges = [(i, j) for i, j, _, s in data if s == 2]
    assert edges == [(1, 3), (1, 5), (2, 4), (2, 5), (3, 4)]
    print("Pair edges", edges)
    return sum(1 << t for t, (_, _, _, s) in enumerate(data) if s == 2)


def matrix(n, mask):
    rows = [0] * n
    for t, (i, j) in enumerate(combinations(range(n), 2)):
        if mask >> t & 1:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    return rows


def check_space(n, basis, witness=None):
    """Count by direct symplectic commutation with every generator."""
    words = range(1 << n)
    errors = [(a, b) for a in words for b in words if a or b]
    size = 1 << comb(n, 2)
    subspace = span(basis)
    dual = {b for b in words if all(not dot(b, x) for x in basis)}
    counts = Counter()
    successes = []
    for mask in range(size):
        rows = matrix(n, mask)
        images = [sum(dot(a, row) << j for j, row in enumerate(rows)) for a in words]
        generators = [(x, images[x]) for x in basis]
        commuting = {(a, b) for a, b in errors
                     if all(dot(a, y) == dot(b, x) for x, y in generators)}
        stabilizer = {(x, images[x]) for x in subspace if x}
        assert stabilizer <= commuting and len(commuting) + 1 == len(dual) << n
        counts.update(commuting)
        if witness is not None:
            clean = min((a | b).bit_count() for a, b in commuting) >= 3
            assert clean == all(row.bit_count() == 2 for row in rows)
            if clean:
                successes.append(mask)
            if mask == witness:
                logical = commuting - stabilizer
                assert min((a | b).bit_count() for a, b in logical) == 3
                assert len(logical) == 48
    for a, b in errors:
        if not a:
            assert counts[a, b] == size * (b in dual)
        else:
            factor = 1 if a not in subspace else 2 * (1 - dot(a, b))
            assert counts[a, b] * len(subspace) == size * factor
    for j in range(1, n + 1):
        total = sum(v for (a, b), v in counts.items() if a and (a | b).bit_count() == j)
        assert total * len(subspace) == size * comb(n, j) * (3**j - 1)
    if witness is not None:
        assert witness in successes and len(successes) == 12
        assert 0 not in successes
        print("Five qubits, repetition dual:", len(successes), "of", size, "pure to 3")


def main():
    for n, spaces in enumerate((2, 5, 16, 67), 1):
        bases = [basis for basis, _ in codes(n)]
        assert len({frozenset(span(basis)) for basis in bases}) == spaces == len(bases)
        for basis in bases:
            check_space(n, basis)
        print(n, "qubits:", spaces, "spaces,", 1 << comb(n, 2), "graphs each")
    check_space(5, [1 | (1 << i) for i in range(1, 5)], pair_graph())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
