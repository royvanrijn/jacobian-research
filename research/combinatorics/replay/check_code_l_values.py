"""Binary controls and a PARI/GP descent for CODE_L_VALUES.md. No L-values evaluated."""
from functools import reduce
from itertools import combinations
from json import loads
from operator import xor

from check_selmer_cuts import dot, gp, kernel, span


def codes(m):
    """The unique reduced row echelon basis of each subspace."""
    for b in range(m + 1):
        for pivots in combinations(range(m), b):
            free = [(i, j) for i, p in enumerate(pivots)
                    for j in range(p + 1, m) if j not in pivots]
            for mask in range(1 << len(free)):
                rows = [1 << p for p in pivots]
                for k, (i, j) in enumerate(free):
                    if mask >> k & 1:
                        rows[i] |= 1 << j
                yield rows, pivots


def apply(rows, x):
    return sum(dot(r, x) << i for i, r in enumerate(rows))


def gram(rows, subset):
    return [apply(rows, r & subset) for r in rows]


def decode(m, values):
    b = values[0] // 2
    basis = 0
    tests = [0]
    for j in range(m):
        if basis.bit_count() == b:
            break
        candidate = basis | (1 << j)
        tests.append(candidate)
        if values[candidate] == 2 * (b - candidate.bit_count()):
            basis = candidate
    rows = []
    for i in range(m):
        if basis >> i & 1:
            row = 1 << i
            for j in range(m):
                if not basis >> j & 1:
                    exchange = basis ^ (1 << i) ^ (1 << j)
                    tests.append(exchange)
                    row |= (values[exchange] == 0) << j
            rows.append(row)
    assert len(tests) <= 1 + m + b * (m - b)
    return rows, tests


def projection(matrix, null):
    """Check the selected coordinates and the columns of the projection."""
    b = len(matrix)
    selected, info = [], 0
    for i, row in enumerate(matrix + [1 << j for j in range(b)]):
        if row not in span(selected):
            selected.append(row)
            if i >= b:
                info |= 1 << (i - b)
    words = span(null)
    lookup = {w & info: w for w in words}
    assert len(lookup) == len(words) == 1 << info.bit_count()
    cols = [lookup[(1 << j) & info] for j in range(b)]
    for w in words:
        assert reduce(xor, (p for j, p in enumerate(cols) if w >> j & 1), 0) == w
        assert not w or any(dot(w & info, z) for z in null)


def check_code(m, rows, pivots):
    b = len(rows)
    dims, units = [], []
    for subset in range(1 << m):
        matrix = gram(rows, subset)
        null = kernel(matrix, b)
        dims.append(2 * len(null))
        if not null:
            units.append(subset)
        projection(matrix, null)
    smallest = min(s.bit_count() for s in units)
    assert smallest == b
    assert {s for s in units if s.bit_count() == b} == {
        s for s in range(1 << m) if s.bit_count() == b
        and len({w & s for w in span(rows)}) == 1 << b}
    recovered, tests = decode(m, dims)
    assert rows == recovered
    block = [r << b for r in rows] + [
        apply(rows, 1 << j) | (1 << (b+j)) for j in range(m)]
    for subset in tests:
        # Compute a half-kernel independently on the induced graph.
        active = (1 << b) - 1 | (subset << b)
        equations = [(r & active) if active >> i & 1 else 1 << i
                     for i, r in enumerate(block)]
        actual = span(kernel(equations, m + b))
        missing = [i for i, p in enumerate(pivots) if not subset >> p & 1]
        free = [1 << i for i in missing]
        extra = subset & ~sum(1 << p for p in pivots)
        if extra:
            assert extra.bit_count() == 1
            w = apply(rows, extra)
            if any(w >> i & 1 for i in missing):
                assert actual == {0}
                continue
            if w.bit_count() % 2:
                free.append(w | ((apply([apply(rows, 1 << j)
                                         for j in range(m)], w) & subset) << b))
        assert actual == span(free)
    return len(tests)


def completions(n):
    """Exercise all fixed plane diagonals, including the odd all-zero case."""
    for bits in range(1 << n):
        mat = [0] * (2 * n)

        def edge(i, j):
            mat[i] |= 1 << j
            mat[j] |= 1 << i

        empty = []
        for i in range(n):
            if bits >> i & 1:
                edge(2*i, 2*i+1)
            else:
                empty.append(i)
        if len(empty) % 2:
            if bits:
                empty.append((bits & -bits).bit_length() - 1)
            else:
                for i in range(3):
                    edge(2*i+1, 2*((i+1) % 3))
                empty = empty[3:]
        for i, j in zip(empty[::2], empty[1::2]):
            edge(2*i, 2*j)
            edge(2*i+1, 2*j+1)
        assert not kernel(mat, 2*n)
        assert all((mat[2*i] >> (2*i+1) & 1) == (bits >> i & 1) for i in range(n))


def triangle():
    """The actual 431 twists, in subset-mask order. See PARI's ellrank convention."""
    script = r"""
E=ellinit([1,-1,1,-9,-8]);
Q=[73,239,419,1061,1097,2017,2389,18233];
P=concat([431],Q);
sgn(d)=if(d%4==1,d,-d);
D=vector(8,j,sgn(Q[1]*Q[2]*prod(i=1,3,if(bittest(j-1,i-1),Q[2*i+1]*Q[2*i+2],1))));
{
  my(p=417649);
  if(!isprime(p) || p%8!=1 || !prod(i=1,#P,kronecker(p,P[i])==1),error("local"));
  if(!polisirreducible(Mod(1,p)*elldivpol(E,2)),error("Frobenius"));
  setrand(1);
  for(i=1,8,
    my(T=elltwist(E,p*D[i]),r=ellrank(T));
    if(!polisirreducible(elldivpol(T,2)),error("two-torsion"));
    if(ellglobalred(T)[1]!=431*(p*D[i])^2,error("conductor"));
    print([p*D[i],r[1],r[2],r[3]]));
  print(ellrank(elltwist(E,29761*D[4]))[3])
}
"""
    output = list(map(loads, gp(script, "768M").splitlines()))
    assert len(output) == 9 and output[-1] == 0  # Replacing the prime loses perfection.
    valuations = [2, 0, 0, 2, 0, 2, 2, 0]
    assert len({r[0] for r in output[:-1]}) == 8
    for (_, low, high, paired), expected in zip(output[:-1], valuations):
        assert (low, high, paired) == (0, 0, expected)
    assert decode(3, valuations)[0] == [7]
    print("Triangle (twist, lower rank, upper rank, pairing rank)", output[:-1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    count = queries = 0
    for m in range(7):
        for rows, pivots in codes(m):
            queries += check_code(m, rows, pivots)
            count += 1
    assert count == 3290
    print(count, "codes through length 6,", queries, "queries including repeats")
    for n in range(2, 9):
        completions(n)
    print("508 plane diagonals on 2 through 8 planes")
    triangle()
