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
    joint_rates(cl, ch, el, eh, gap, gl)


def joint_rates(cl, ch, el, eh, gap, gl):
    # (41) and the limiting caps. Each new root uses all preceding
    # brackets, including their effect on the common rows.
    def decay(x):
        lo, hi = exp_bounds(x)
        return 1-1/lo, 1-1/hi

    common = [Q(1, 3) + e/16 + e**2/384 for e in (el, eh)]
    vl, vh = [e/16 + e**2/128 for e in (el, eh)]
    al, ah = common[0]+vl, common[1]+vh
    delta = Q(".00001")
    width = 1-2*delta
    assert ch*ah < 1
    brackets = [(".37090781184", ".37090781186"),
                (".40877312093", ".40877312096"),
                (".44230229166", ".44230229170")]
    rates, profiles = [], []
    total_l = total_h = Q(0)
    for p, (l, h) in zip((1, 2, 4), brackets):
        l, h = Q(l), Q(h)
        ul, uh = common
        kl = ul*decay(l)[0]+p*vl*decay(l/p)[0]
        kh = uh*decay(h)[1]+p*vh*decay(h/p)[1]
        assert l+2*ch*(uh*decay(l)[1]+p*vh*decay(l/p)[1]) < cl
        assert h+2*cl*(ul*decay(h)[0]+p*vl*decay(h/p)[0]) > ch
        assert 0 < kl < kh < Q(1, 4)
        total_l += kl
        total_h += kh
        rates.append((width*total_l, width*total_h))
        common = ul/exp_bounds(h)[1], uh/exp_bounds(l)[0]
        profiles.append((*common, vl/exp_bounds(h/p)[1], vh/exp_bounds(l/p)[0]))

    assert total_h < min(el/2, el/4+el**2/8)*(1-6*delta)
    assert gl > rates[0][1]
    lo, hi = rates[-1]
    assert 5*cl > 2+2*ch*ah*decay(Q(2))[1]
    assert width*al*decay(Q(2))[0] > hi
    log_lo = 3*cl-log_bounds(Q(32, 31))[1]
    log_hi = 3*ch-log_bounds(Q(32, 31))[0]
    assert Q(".2974419") < lo/(3*ch) < hi/(3*cl) < Q(".2974420")
    assert Q(".3020536") < lo/log_hi < hi/log_lo < Q(".3020537")
    for m, (rate, upper) in enumerate(rates, 1):
        bottom = Q([".2324419", ".4375703", ".6185130"][m-1])
        assert bottom < rate < upper < bottom + Q(1, 10**7)
        assert gap+(2-(3-m)*cl)*Q(".3066") < rate
        if m < 3:
            assert rate/(m*ch) > hi/(3*cl)
            assert rate/(log_hi-(3-m)*cl) > hi/log_lo

    # (46), proceeding from the shortest interval to the longest.
    left_l = left_h = mass_l = mass_h = Q(0)
    for (ul, uh, vl, vh), lower in zip(reversed(profiles), (239, 231, 220)):
        zl = (mass_l + ul*(width-left_h) + vl*width)/(1+2*ch*(uh+vh))
        zh = (mass_h + uh*(width-left_l) + vh*width)/(1+2*cl*(ul+vl))
        assert Q(lower, 1000) < zl < zh < Q(lower+1, 1000)
        right_l, right_h = width-2*ch*zh, width-2*cl*zl
        assert left_h < right_l < right_h < width
        mass_l += ul*(right_l-left_h)
        mass_h += uh*(right_h-left_l)
        left_l, left_h = right_l, right_h


def wider_range():
    # Bound (48), (57) and the conversion to (3) at both fixed tilts.
    cl, ch = log_bounds(Q(2))
    xl, xh = (z+Q(8, 3) for z in sqrt_bounds(Q(2)))
    delta = Q(".00001")
    width = 1-2*delta
    g0 = width*Q(7, 24)
    root = sqrt_bounds(Q(3, 80))
    el, eh = exp_bounds(Q(1))
    yh = eh/2+eh**2/3

    def rates(u, c, r):
        common = Q(1, 3)+u/16+u**2/384
        one = u/16+u**2/128
        power = [1/exp_bounds(c/p)[r] for p in (1, 2, 4)]
        total = Q(0)
        costs = []
        for p, b in zip((1, 2, 4), power):
            extra = common/(2*p)+p*one*(1-b)
            total += width*extra
            costs.append(total)
            if r:
                assert extra < Q(".38") and ch*(common+one) < 1
        pair = width*(common*Q(77, 80)+2*one*(1-root[1-r]))
        return costs, pair

    for theta in (Q(1), Q("1.016")):
        ul, uh = exp_bounds(theta)
        lo, pl = rates(ul, cl, 0)
        hi, ph = rates(uh, ch, 1)
        assert pl > hi[2] and ph < width*min(ul/2, ul/4+ul**2/8)
        assert hi[2]/(3*cl) < Q(".42")
        assert hi[2]/3 < min(g0, lo[0]-Q(".21")*log_bounds(Q(6, 5))[1], lo[1]/2)
        assert Q(".38")*8 < Q(7, 2)  # B = 10 delta L
        assert min(ul/2, ul/4+ul**2/8)*(1-10*delta) > ph
        if theta == 1:
            for m, guess in enumerate((".3750364", ".6389847", ".8491494"), 1):
                assert Q(guess) < lo[m-1] < hi[m-1] < Q(guess)+Q(1, 10**7)
                assert lo[m-1]-Q(".338")*m*ch > Q(".6185131")-Q(".690")*cl
            assert Q(".4083545") < lo[2]/(3*ch) < hi[2]/(3*cl) < Q(".4083546")
            lb = 3*cl-log_bounds(Q(32, 31))[1]
            ub = 3*ch-log_bounds(Q(32, 31))[0]
            assert Q(".4146859") < lo[2]/ub < hi[2]/lb < Q(".4146860")
            assert lo[0] > hi[1]/2
            # Recompute the flag upper endpoints with the upper intensities.
            common = Q(1, 3)+uh/16+uh**2/384
            one = uh/16+uh**2/128
            zhi = [width*(common/8+one/exp_bounds(cl/p)[0]) for p in (1, 2, 4)]
            assert max(zhi) < Q(".257") and ch*sum(zhi) < lo[2]
        else:
            gap = (3*ch/2-theta)*xh-xl+2+(uh-1)/2+(uh**2-1)/6
            assert gap < (3*cl-2*theta)*(xl-yh)/2
            assert gap+2*theta*Q(".4223") < lo[2]


def two_height_matrices():
    # Enumerate basis lifts 1+2A on alternating matrices modulo four.
    ij = ((0, 1), (0, 2), (1, 2))
    for low in product(range(2), repeat=3):
        def form(i, j):
            return sum(value*((i, j) == (a, b)) - value*((j, i) == (a, b))
                       for (a, b), value in zip(ij, low))

        counts = {}
        for digits in product(range(2), repeat=9):
            def entry(i, j):
                return int(i == j)+2*digits[3*i+j]

            new = tuple(sum(entry(a, i)*form(a, b)*entry(b, j)
                            for a in range(3) for b in range(3)) % 4 for i, j in ij)
            counts[new] = counts.get(new, 0)+1
        assert all(tuple(x % 2 for x in m) == low for m in counts)
        assert sorted(counts.values()) == ([64]*8 if any(low) else [512])
        for w in product(range(4), repeat=3):
            if not any(x % 2 for x in w):
                continue
            bins = [0]*4
            for m, freq in counts.items():
                bins[sum(a*b for a, b in zip(m, w)) % 4] += freq
            if any(low):
                assert bins[0] == bins[2] and bins[1] == bins[3]
                assert sorted(bins) == [0, 0, 256, 256]
            else:
                for high in product(range(2), repeat=3):
                    # On the even matrix the primitive character is a binary sign.
                    assert sum(2*a*b for a, b in zip(high, w)) % 4 == (
                        2*(sum(a*(b % 2) for a, b in zip(high, w)) % 2))
    # Compare one two-step map to two separate residual images on
    # a line plus a hyperbolic pair, also when the first step fails.
    for i in range(2, 7):
        for h in range(i, i+4):
            def image(j, step):
                return {(2**step*x) % 2**h
                        for x in range(0, 2**h, 2**max(0, h-j-step))}
            onto = image(i, 2) == image(i, 0)
            survived = image(1, i) == image(1, 0) and image(1, i+1) == image(1, 0)
            # Pair two generators 2^(h-i) on opposite axes with denominator 2^h.
            numerator = (4*2**(i-2)*2**(2*(h-i)) // 2**h) % 4
            assert onto == survived == (numerator == 0) == (h >= i+2)
            assert numerator == (1 if h == i else 2 if h == i+1 else 0)


def plane_characters():
    def sign(u, v):
        return (-1)**((u & v).bit_count())

    # Wedge coordinates of the 42 pairs of independent vectors.
    def wedge(x, y):
        return sum((((x >> a) & (y >> b) ^ (y >> a) & (x >> b)) & 1) << i
                   for i, (a, b) in enumerate([(1, 2), (2, 0), (0, 1)]))

    points = range(1, 8)
    pairs = [wedge(x, y) for x in points for y in points if x != y]
    assert all(pairs.count(u) == 6 for u in points)
    for f in range(8):
        assert sum(sign(u, f) for u in pairs) == (42 if f == 0 else -6)
    for mask in range(128):
        tests = {u for u in points if mask & (1 << (u-1))}
        if len(tests) >= 5:
            assert any(u ^ v in tests for u in tests for v in tests)
    for g in range(4):
        forms = [f for f in range(8) if f % (1 << g) == 0]
        for u in points:
            assert sum(sign(u, f) for f in forms) == (len(forms) if u < 2**g else 0)
    for b in range(3):
        kinds = []
        for rows in product(range(8), repeat=b):
            served = {u for u in points if all(r in (0, u) for r in rows)}
            kinds.append(served)
        assert kinds.count(set(points)) == 1
        assert all(kinds.count({u}) == 2**b-1 for u in points)


def permanent_survivor():
    d = 6041
    points = [(72492, 36493681), (1922764, 5325843119), (30646, 7297129)]

    def cubic(x, twist):
        return 4*x**3-3*twist*x**2-34*twist**2*x-31*twist**3

    assert d == 7*863 and d % 4 == 1 and d % 431
    for p in (7, 863, 13, 47, 83):
        assert all(p % k for k in range(2, isqrt(p)+1))
    for p, roots in [(7, [5]), (863, [12, 195, 441])]:
        assert [x for x in range(p) if cubic(x, 1) % p == 0] == roots
    assert all(y*y == cubic(x, d) for x, y in points)
    for p, a, row in [(13, 1, "010"), (47, 38, "001"), (83, 62, "100")]:
        assert cubic(a, d) % p == 0 and (12*a*a-6*d*a-34*d*d) % p
        assert all((x-a) % p for x, y in points)
        squares = {i*i % p for i in range(p)}
        assert ''.join(str(int((x-a) % p not in squares)) for x, y in points) == row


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


def exchange_rates():
    # Equations (60)–(64), with outward bounds for irrational constants.
    cl, ch = log_bounds(Q(2))
    rl, rh = sqrt_bounds(Q(1, 2))
    width = Q(".99998")
    s = Q(".4223")
    g = width*Q(63, 64)/3
    # Matrices on the quotient by the common line. Count the nonzero
    # directions in the simultaneous kernel, without rank formulas.
    for b, expected in enumerate(({15: 1}, {15: 1, 7: 15}, {15: 1, 7: 45, 3: 210})):
        counts = {}
        for rows in product(range(16), repeat=b):
            served = sum(all((v & x).bit_count() % 2 == 0 for x in rows)
                         for v in range(1, 16))
            counts[served] = counts.get(served, 0)+1
        assert counts == expected

    def rates(u, r, c, side):
        xi = Q(1, 3)+u/16+u*u/384
        nu = u/16+u*u/128
        assert ch*(xi+nu) < 1

        def saving(h):
            return 1-1/exp_bounds(8*c/15)[side]**h

        a, b, d = (saving(h) for h in (15, 7, 3))
        star = a/3+u*(a+15*b)/64+u*u*(a+45*b+210*d)/(24*256)
        total = Q(0)
        costs = []
        for i, (p, b) in enumerate(zip((1, 2, 4), (Q(1, 4), Q(1, 2), r))):
            inc = 3*xi/4**(i+1)+nu*p*(1-b)
            assert inc < Q(".59")
            total += width*inc
            costs.append(total)
        return costs, star

    def intensity(u, r):
        return Q(1, 3)+u*Q(1, 2**(r+1))+u*u*Q(1, 6*4**r)

    for (ul, uh), guess, start in [(exp_bounds(Q(1)), Q("1.1792884"), Q("1.184")),
                                   (sqrt_bounds(Q(8)), Q("1.2216872"), Q("1.227"))]:
        lo, fl = rates(ul, rh, cl, 0)
        hi, fh = rates(uh, rl, ch, 1)
        assert guess < lo[2] < hi[2] < guess+Q(1, 10**7)
        assert start < fl < fh < start+Q(".001")
        il = [intensity(ul, i) for i in range(7)]
        ih = [intensity(uh, i) for i in range(7)]
        zl = 1-1/exp_bounds(8*cl/3)[0]
        zh = 1-1/exp_bounds(8*ch/3)[1]
        assert 3*zl*il[2]-3*zh**2*ih[4]+zl**3*il[6] > fh
        z = Q(3, 4)
        assert (4*z*il[2]-3*z*z*(ih[3]+ih[4])
                +z**3*(il[4]+3*il[5])-z**4*ih[5]) > fh
        assert min(ul/2, ul/4+ul**2/8)*Q(".9999") > fh
        assert min(2*cl, width*fl, 6*cl*s, 4*cl*s+g,
                   3*cl*s+lo[0], 2*cl*s+lo[1]) > hi[2]
        # Check the largest increment allowed for geometric failure.
        assert (hi[0] < width*Q(".59")
                and all(hi[i]-lo[i-1] < width*Q(".59") for i in (1, 2)))

    # Critical-tilt flag count with a common row and seven single-plane marks.
    def flag(u, r):
        xi = Q(1, 3)+u/16+u*u/384
        nu = u/16+u*u/128
        factors = (Q(1, 4), Q(1, 2), r)
        depths = [width*(xi/64+nu*b) for b in factors]
        marked = sum(p*b for p, b in zip((1, 2, 4), factors))

        def ratio(b):
            rows = 2**b-1
            return 1+Q(1, 8**b)*(Q(1, 64)+rows*marked-1-7*rows)
        t = u/2*(1-width+width*ratio(1))+u**2/3*(1-width+width*ratio(2))
        return depths, t

    zl, tl = flag(ul, rl)
    zh, th = flag(uh, rh)
    assert Q("2.98") < tl < th < Q("2.99")
    assert (ul/2+Q(8, 3)-Q("2.99"))/2 > Q(".54")
    assert max(zh) < Q(".18") and lo[2] > 2*ch*sum(zh)
    assert Q(".54")*3*cl-hi[2]+cl*sum(zl) > Q(".14")


def finite_drop_pairs():
    # Odd paths with arbitrarily repeated dimensions, truncated after
    # six steps. Use a constant continuation, including permanent survivors.
    def paths(n, steps):
        if not steps:
            yield (n,)
            return
        for r in range(1, n+1, 2):
            for rest in paths(r, steps-1):
                yield (n,)+rest

    def sign(path, k):
        a = 0
        for i, n in enumerate(path[:-1]):
            a += (n-1)//2
            if a >= k:
                if a == k and n == 3:
                    form = int(path[i+1] == 1)
                    return Q(sum((-1)**((w & form).bit_count()) for w in range(1, 8)), 7)
                return 1-Q(8, 7)*(a == k and path[i+1] == 1)
            if path[i+1] == 1:
                return 0
        assert a >= k

    for n in range(1, 10, 2):
        for path in paths(n, 6):
            drop = sum((x-1)//2 for x in path) if path[-1] == 1 else None
            delta = [sign(path, k-1)-sign(path, k) for k in range(2, 7)]
            total = 8*(drop == 1)
            for k, diff in enumerate(delta, 2):
                assert 7*diff == 8*(drop == k)-(drop == k-1)
                total += 7*8**(k-1)*diff
                assert total == 8**k*(drop == k)
            if drop is None:
                assert not any(delta)

    # Count ordered pairs in unequal fibres directly. In the first fibre
    # the signed difference cancels even with positive finite mass.
    fibres = [[3]*8+[4, None], [None, 4, 4], [None, None]]
    mass = sum(map(len, fibres))
    pairs = square = Q(0)
    for fibre in fibres:
        values = [Q(8*(h == 4)-(h == 3), 7) for h in fibre]
        pairs += sum(a*b for a, b in product(values, repeat=2))/(len(fibre)*mass)
        square += Q(len(fibre), mass)*(sum(values)/len(fibre))**2
    assert pairs == square == Q(256, 49*3*mass)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    constants()
    mixed_terms()
    odd_chains()
    marked_classes()
    false_witness_rate()
    plane_characters()
    permanent_survivor()
    two_height_matrices()
    wider_range()
    exchange_rates()
    finite_drop_pairs()
    print("PASS rational rate brackets, plane cutoffs and mixed terms through 4, "
          "odd nullities through 31 and conditional orders through 36, "
          "marked classes through height 5, false-witness rate, "
          "seven plane tests, joint rates, flag profile, D=6041, "
          "two-height matrices, wider test rates and critical cut, "
          "pair rates, plane covers, finite drops and exchanged fibres")
