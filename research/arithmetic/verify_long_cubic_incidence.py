"""Cubic branch incidence in LT7. Run with sage -python."""
from collections import Counter
from itertools import permutations

from sage.all import CyclotomicField, PolynomialRing, QQ, matrix
from verify_long_twist_obstructions import D, CUBICS, roots, x, pull, quartic


def partitions(parts, i):
    """Restricted-growth order on the fibres, including a possible empty last one."""
    if i == 8:
        if len(parts) >= 3:
            yield parts + [[]]*(4-len(parts))
        return
    for j, part in enumerate(parts):
        if len(part) < 3:
            yield from partitions(parts[:j]+[part+[i]]+parts[j+1:], i+1)
    if len(parts) < 4:
        yield from partitions(parts+[[i]], i+1)


def cubics():
    K = CyclotomicField(60)
    targets = {}
    for j, c in enumerate(CUBICS):
        for a, b, e in permutations(c.change_ring(K).roots(multiplicities=False)):
            targets[(e-a)/(b-a)] = j
    assert len(targets) == 48
    rr = [a+b*K(d).sqrt() for d, a, b in roots(D)]
    assert len(set(rr)) == 8 and all(D(z) == 0 for z in rr)
    assert all(rr[i]+rr[i+1] in QQ and rr[i]*rr[i+1] in QQ for i in range(0, 8, 2))
    powers = [[1, z, z*z, z**3] for z in rr]
    stats, hits, good = Counter(), Counter(), {}
    T = PolynomialRing(K, 'v').gen()
    R = PolynomialRing(K, 'X')
    for parts in partitions([], 0):
        i0, i1, i2, i3 = parts
        stats[tuple(sorted(map(len, parts)))] += 1
        # First three fibres at 0, infinity, 1. Restrict the last fibre to this kernel.
        rows = [powers[i]+[0]*4 for i in i0] + [[0]*4+powers[i] for i in i1]
        rows += [powers[i]+[-a for a in powers[i]] for i in i2]
        basis = matrix(K, rows).right_kernel().basis_matrix().transpose()
        assert basis.ncols() == len(i3)
        if not i3:
            continue
        U = matrix(K, [powers[i] for i in i3])
        A, B = U*basis[:4, :], U*basis[4:, :]
        det = (A-T*B).det()
        for t, j in targets.items():
            if det(t):
                continue
            if all(any(set(pair) == {i, i+1} for i in range(0, 8, 2)) for pair in parts):
                raise AssertionError("A rational marking survived")
            ker = basis*(A-t*B).right_kernel().basis_matrix().transpose()
            v = ker.column(0)
            P, Q = R(list(v[:4])), R(list(v[4:]))
            assert P and Q
            deg = max(P.degree(), Q.degree())-P.gcd(Q).degree()
            hits[j, ker.ncols(), deg] += 1
            if deg < 3:
                continue
            assert ker.ncols() == 1
            h = P*Q*(P-Q)*(P-t*Q)
            k, rem = h.quo_rem(R(D))
            assert not rem
            if h.degree() < 11 or not h.is_squarefree():
                assert j == 3 and k.monic() == R((x*x+QQ(1)/3)**2)
                continue
            assert k.degree() == 4 and k.monic() not in good
            assert not all(s in QQ for s in k.monic())
            good[k.monic()] = j
    assert stats == {(1, 2, 2, 3): 840, (0, 2, 3, 3): 280,
                     (1, 1, 3, 3): 280, (2, 2, 2, 2): 105}
    assert hits == {(6, 1, 2): 72, (6, 2, 2): 3, (6, 1, 3): 18,
                    (0, 1, 3): 12, (3, 1, 3): 1}
    assert Counter(good.values()) == {0: 12, 6: 18}
    # The discarded cubic really does solve the incidence equations.
    f = (x*x+15)*(x*x+QQ(400)/27)
    assert quartic(f) == (3, -30)
    assert -30*pull(f, 2*x**3-2*x, (1-9*x*x)/10) == D*(x*x+QQ(1)/3)**2
    print("LT7:", sum(stats.values()), "partitions.", hits)
    print("Smooth, distinct residual quartics:", Counter(good.values()), "none rational")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cubics()
