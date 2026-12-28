"""Finite controls for HECKE_DERIVATIVE_TRANSITION.md. Python 3.12, stdlib."""

from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt

from check_growing_sha import d, transitions


def sqrt_bounds(x):
    scale = 10**15
    a = isqrt(x * scale**2 // 1)
    return Q(a, scale), Q(a + 1, scale)


def log_bounds(x):
    # Positive atanh series with a geometric tail.
    assert 1 <= x <= 3
    t = (x - 1) / (x + 1)
    n = 30
    lo = 2 * sum(t**(2*i+1) / (2*i+1) for i in range(n))
    return lo, lo + 2 * t**(2*n+1) / ((2*n+1)*(1-t**2))


def exp_bounds(x):
    assert 0 < x <= 2
    n = 24
    lo = sum(x**i / factorial(i) for i in range(n))
    return lo, lo + x**n / factorial(n) / (1 - x/(n+1))


def rate_bounds(y):
    # e^theta = (sqrt(9+48y)-3)/4. All rates tested have theta > 0.
    a, b = sqrt_bounds(9 + 48*y)
    u, v = (a-3)/4, (b-3)/4
    return (y*log_bounds(u)[0] - (v-1)/2 - (v**2-1)/6,
            y*log_bounds(v)[1] - (u-1)/2 - (u**2-1)/6)


def constants():
    cl, ch = log_bounds(Q(2))
    sl, sh = Q("1.7016241395"), Q("1.7016241396")
    kl = (1-1/exp_bounds(sl)[0])/3
    kh = (1-1/exp_bounds(sh)[1])/3
    # Evaluate the increasing equation separately at each bracket endpoint.
    assert sl + 2*ch*(1-1/exp_bounds(sl)[1])/3 < 3*cl
    assert sh + 2*cl*(1-1/exp_bounds(sh)[0])/3 > 3*ch
    assert sl > 3*kh and kh < Q(3, 8)
    gl, gh = Q(".996")*kl, Q(".996")*kh
    assert Q(".2714474") < gl < gh < Q(".2714475")
    assert gh < min(Q(".99")*min(3*cl/5, Q(3, 8)), Q(1, 3))
    a = Q(1, 3)-kl
    assert Q(".996")*a/(1+2*cl*a) < Q(".056")
    assert (3+2*ch)*Q(".198") + Q(".004") < 1

    zl, zh = sqrt_bounds(Q(2))
    xl, xh = zl+Q(8, 3), zh+Q(8, 3)
    il = 3*cl*xl/2 - zh - Q(2, 3)
    ih = 3*ch*xh/2 - zl - Q(2, 3)
    assert Q("2.1620957") < il < ih < Q("2.1620958")
    assert rate_bounds(Q("1.76395"))[1] < gl < gh < rate_bounds(Q("1.76396"))[0]
    assert rate_bounds(Q("3.814627"))[1] < il-gh
    assert rate_bounds(Q("3.814628"))[0] > ih-gl
    assert xl - Q(".266") > Q("3.814628")
    assert Q(".133")*3*cl > gh  # (8) at the critical tilt alone is insufficient.

    el, eh = exp_bounds(Q(1))
    yl, yh = el/2+el**2/3, eh/2+eh**2/3
    assert Q("3.814628") < yl < yh < xl < xh < Q("4.1")
    beta = (3*cl-log_bounds(Q(32, 31))[1])/2
    assert beta > 1
    assert rate_bounds(yl)[0]+beta*(xl-yh) > ih+Q(".0009")
    plane_constants(cl, ch, el, eh, xl, xh, il, ih, yh, gl)


def plane_constants(cl, ch, el, eh, xl, xh, il, ih, yh, gl):
    # A and the increasing root equation in (20), without float rounding.
    al = Q(1, 3) + el/8 + el**2/96
    ah = Q(1, 3) + eh/8 + eh**2/96
    sl, sh = Q("1.3179481410"), Q("1.3179481411")
    kl = al*(1-1/exp_bounds(sl)[0])
    kh = ah*(1-1/exp_bounds(sh)[1])
    assert sl + 2*ch*ah*(1-1/exp_bounds(sl)[1]) < 3*cl
    assert sh + 2*cl*al*(1-1/exp_bounds(sh)[0]) > 3*ch
    assert sl > ch*kh and kh < el/4+el**2/8
    delta = Q("0.00001")
    lo, hi = (1-2*delta)*kl, (1-2*delta)*kh
    assert Q(".5492903") < lo < hi < Q(".5492904")
    assert hi < min((1-3*delta), el/2)
    log_base = 3*ch-log_bounds(Q(32, 31))[0]
    assert Q(".268")*log_base < lo
    assert Q(".268")*(log_base-2*cl) < gl
    gap = ih-xl+(eh-1)/2+(eh**2-1)/6
    assert il-xh+(el-1)/2+(el**2-1)/6 > 0
    assert gap < min((3*cl-2)*(xl-yh)/2,
                     gl-(2-2*cl)*Q(".272"), lo-2*Q(".272"))


def mixed_terms():
    # One acted-on generator value at a local word. Coordinates are
    # r_1,...,r_k,p,q. The last one selects the word. Extract the full
    # mixed difference and compare with the regular-module coefficient.
    for k in range(1, 5):
        all_early = (1 << k)-1
        p = 1 << k
        q = 2*p
        full = 2*q-1
        for support in range(full+1):
            # In F2[C_2^k], multiplication by u_i permutes the group basis.
            # Only u_1 ... u_k has full coefficient in the (u_i-1) basis.
            basis = 0
            for i in range(k):
                if support & (1 << i):
                    basis ^= 1 << i
            for source in [0, p, q] + [1 << i for i in range(k)]:
                total = 0
                for point in range(full+1):
                    if point & q and (not source or point & source):
                        sign = (-1)**((support & point).bit_count())
                        total += sign * (-1)**point.bit_count()
                value = 2 if source & all_early else 1
                assert (total*value) % p == 0  # lower precision
                expected = source == p and basis == all_early
                assert (total*value) % (2*p) == p*expected
                if source == 1 and support == (all_early ^ 1) | p:
                    # An odd value at an early prime would spoil the test.
                    assert total % (2*p) == p


def odd_chains():
    # Build nullities by adjoining a row and column, independently of
    # the product formula. Test survival and the weighted order bound.
    table = transitions(31)
    cap = 36
    orders = {1: [Q(1)] + [Q(0)]*cap}
    for size in range(1, 32, 2):
        law = table[size]
        assert sum(law.values()) == 1
        moment = sum((2**r-2)*mass for r, mass in law.items())
        assert moment == 1-Q(2, 2**size) <= Q(2**size-2, 8)
        assert moment*4**((size-1)//2) == Q(2**size-2, 2)
        if size >= 5:
            large = sum((2**r-2)*mass for r, mass in law.items() if r >= 5)
            assert large <= Q(64, 31*28)
            assert large*4**((size-1)//2) <= Q(2**size-2, 8)
        if size == 1:
            continue
        k = (size-1)//2
        orders[size] = [Q(0)]*(cap+1)
        for j in range(k, cap+1):
            # j-k < j, even on a self loop.
            prob = sum(p*orders[r][j-k] for r, p in law.items())
            orders[size][j] = prob
            # The finite nullity mass at r is <= p_1(r)/c, where c
            # is the infinite odd product. Then c_1=2c in q_j.
            assert prob * 8**(j-k) <= 2 / d(j-k, 4)
            if size == 3:
                assert prob == Q(7, 8**j)
    assert table[3][3] == Q(1, 8)
    assert table[3][1] == Q(7, 8)


def marked_classes():
    # Coordinates in (Q_2/Z_2)^rank plus hyperbolic pairs of the given
    # lengths. At height i use numerators over 2^i, also for the short pairs.
    def elements(i):
        return product(*(range(0, 2**i, 2**max(i-h, 0)) for h in lengths))

    def size(i):
        return 2**sum(min(i, h) for h in lengths)

    def residual(x):
        return sum((a % 2) << k for k, a in enumerate(x))

    cap = 5
    base = Q(31, 4)
    t = base/8
    for rank, pairs in ([(1, (h,)) for h in range(1, cap+2)] +
                        [(3, ()), (1, (1, 3)), (1, (2, 2)), (3, (1,))]):
        lengths = [cap+1]*rank + [h for h in pairs for _ in range(2)]
        start = next((a for a in range(cap) if sum(h > a for h in lengths) == 3), None)
        if start is not None:
            space = sum(1 << k for k, h in enumerate(lengths) if h > start)
        discounted = Q(0)
        for i in range(1, cap+1):
            # Reduction of all actual (i+1)-numerators computes liftability
            # independently of the obstruction. Double each class in Q_2/Z_2.
            image = {tuple(a % 2**i for a in x) for x in elements(i+1)}
            next_residual = {residual(x) for x in image}
            mass = signs = lost = signed = raw = 0
            for x in elements(i):
                r = residual(x)
                obs = 0
                for p, h in enumerate(pairs):
                    k = rank + 2*p
                    # Pair against the two order-two basis elements.
                    if i >= h:
                        obs |= ((x[k+1] >> (i-h)) % 2) << k
                        obs |= ((x[k] >> (i-h)) % 2) << (k+1)
                assert (obs == 0) == (x in image)
                assert (obs & r).bit_count() % 2 == 0
                weight = 1 if r else -1
                mass += weight
                lost += r not in next_residual
                if start is not None and i > start and obs & space:
                    signed += weight
                if r:
                    raw += bool(obs)
                    signs += sum((-1)**((w & obs).bit_count())
                                 for w in range(1, 2**len(lengths)) if w != r)
            assert mass == size(i)-2*size(i-1)
            assert signs == size(i+1)-2*size(i)-mass
            if start is not None and i > start:
                assert signed == lost and 8*lost == 7*mass-signs
                if i == max(lengths[rank:], default=cap+1):
                    assert signed == 6*size(start)*8**(i-start-1)
                else:
                    assert signed == 0
            if start == 0:
                if pairs and i > pairs[0]:
                    assert lost == 0 < raw == 3*2**i*4**pairs[0]//8
                discounted += (t**i-t**cap)*signs
        if start == 0:
            limit = min(cap, pairs[0]) if pairs else cap
            assert base**limit == 1 + (base-1)/(1-t)*(1-t**cap+discounted/6)


def false_witness_rate():
    # Lower bound in (39). Check the transposition restriction and the
    # endpoint margins for the affine greedy count in units of L.
    rows = set(product(range(2), repeat=3)) - {(0, 0, 1)}
    p = sum(u == v == 0 for u, v, w in rows)
    q = sum(u == w == 0 for u, v, w in rows)
    assert (p, q, len(rows)) == (1, 2, 7)
    assert Q(1, 3) + Q(p, 7) + Q(2, 48) == Q(29, 56)
    assert Q(1, 3) + Q(q, 7) + Q(2, 48) == Q(37, 56)
    cl, ch = log_bounds(Q(2))
    zl, zh = sqrt_bounds(Q(2))
    k, delta = Q(".32"), Q(".00001")
    assert 1-2*cl*k-delta < Q(".56") and Q(".56")*Q(29, 56) < k
    assert 3*ch*k+3*delta < Q(".98")
    assert Q(".98")-2*ch*k-delta > Q(".53")
    for z in [0, k]:
        assert Q(37, 56)*(Q(".52")-ch*z) > k-z
    gamma = cl*(zl+Q(8, 3))/2 + 1 - zh - Q(2, 3)
    assert gamma-k*ch-Q(".56")*log_bounds(Q(8, 7))[1] > Q(".036")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    constants()
    mixed_terms()
    odd_chains()
    marked_classes()
    false_witness_rate()
    print("PASS rational rate brackets, plane cutoffs and mixed terms through 4, "
          "odd nullities through 31 and conditional orders through 36, "
          "marked classes through height 5 and false-witness rate")
