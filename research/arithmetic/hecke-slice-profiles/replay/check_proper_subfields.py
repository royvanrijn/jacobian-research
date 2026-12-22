"""Finite algebra for HECKE_PROPER_SUBFIELDS.md, Python 3.12.

The auxiliary functions are synthetic integral tables, not arithmetic
evaluations. The prime selection in the note is a proof by density.
"""
from functools import cache
from itertools import product

from check_equal_four import hadamard, mobius, smith


def sign(x):
    return (-1) ** x.bit_count()


@cache
def subgroups(n):
    if n == 1:
        return (frozenset({0}),)
    # Intersect with the hyperplane of last coordinate zero, then choose
    # either no other coset or exactly one of its translates outside.
    out = []
    for h in subgroups(n // 2):
        out.append(h)
        for g in range(n // 2, n):
            coset = {g ^ x for x in h}
            if g == min(coset):
                out.append(h | coset)
    return tuple(out)


def reps(n, h):
    return [min(g ^ x for x in h) for g in range(n)]


def project(f, h, char=0):
    idx = reps(len(f), h)
    out = dict.fromkeys(idx, 0)
    for i, a in enumerate(f):
        out[idx[i]] += sign(char & i) * a
    return out


def fields(r):
    n = 1 << r
    f0 = [4] + [0] * (n - 1)
    f1 = [v + 2 * sign(i) for i, v in enumerate(f0)]
    for f, target in [(f0, [2] * n), (f1, [1] + [2] * (n - 2) + [3])]:
        assert smith([[f[x ^ y] for x in range(n)] for y in range(n)]) == target
        assert all(a % 8 == 4 for a in hadamard(f))

    signed = 0
    units = {}
    for h in subgroups(n):
        if len(h) == 1:
            continue
        seen = set()
        for char in range(n):
            key = tuple(sign(char & x) for x in sorted(h))
            if key in seen:
                continue
            seen.add(key)
            assert project(f0, h, char)[0] == 4
            lower = project(f1, h, char)
            assert all(v % 4 == 0 for v in lower.values())
            assert sum(lower.values()) % 8 == 4
            if char == 0:
                units[h] = {i: v // 4 for i, v in lower.items()}
            signed += 1
        assert len(seen) == len(h)

    # Traces send each basis element to its coset. Restrictions take the
    # coset sum. Check the change of paired bases commutes with both.
    for h, u in units.items():
        idx = reps(n, h)
        for k, v in units.items():
            if not k < h:
                continue
            fine = reps(n, k)
            push = dict.fromkeys(u, 0)
            for x, c in v.items():
                push[idx[x]] += c
            assert push == u
            # Multiply the pullback of 1 by v. Translation gives every row.
            cosets = {fine[x] for x in h}
            for x in v:
                assert sum(v[fine[x ^ g]] for g in cosets) == u[idx[x]]
    if r == 3:
        assert len(units) == 15 and signed == 50
        assert [sum(len(h) == size for h in units) for size in (2, 4, 8)] == [7, 7, 1]
    print(f"rank {r}: {len(units)} proper fields, {signed} signed projections, "
          "two Smith forms and all proper arrows OK")


def octic():
    # Test the kernel of all projections using order-two subgroups.
    keep = []
    for a in product(range(4), repeat=8):
        if all((a[i] + a[i ^ h]) % 4 == 0 for h in range(1, 8)
               for i in range(8)):
            keep.append(a)
    assert keep == [(0,) * 8, (2,) * 8]
    print("degree eight: exactly two residue vectors out of 65536")


def auxiliary(r):
    n = 1 << r
    # On a rank-(r+2) cube the top coefficient is constrained by
    # divisibility by 2^(r+2). Test a basis of all allowed bit tables:
    # even total parity, with a matching change on the original face.
    outputs = set()
    for pivot in range(1, 4*n):
        vals = [4 * (i < n) + 2*n * (1 + (i in (0, pivot))) for i in range(4*n)]
        differences = mobius(vals)
        assert all(v % (1 << i.bit_count()) == 0 for i, v in enumerate(differences))
        coeff = [v >> i.bit_count() for i, v in enumerate(differences)]
        answer = sum(v // (2*n) for v in vals[n:]) % 2
        assert all(c % 4 == 0 for c in coeff[:n-1])
        assert coeff[n-1] % 4 == 2*answer
        outputs.add(answer)
    assert outputs == {0, 1}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for r in range(2, 6):
        fields(r)
        auxiliary(r)
    octic()
    print("formal auxiliary pairing tests through height six OK")
