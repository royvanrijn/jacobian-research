"""Generate exact exclusion certificates by degree lists and opposite slices.

See BINARY_SLICES.md. No optimizer or precomputed degree lists are needed.
"""
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb as C

from binary_moments import cubics, graph_cost, internal, odd_screen


def even_lists(n, budget, parity, reserve=544):
    """Even graph degrees, descending. Bound the number of odd triangles."""
    for b in range(parity, (budget-reserve)//176+1, 2):
        def extend(prefix, left, top, stars):
            places = n-len(prefix)
            if (left > places*top or
                    176*b+48*((stars+2)//3)+reserve > budget):
                return
            if left:
                for a in range(min(left, top), (left-1)//places, -2):
                    k = len(prefix)+1
                    if 2*b-left+a <= k*(k-1)+min(left-a, k*(places-1)):
                        yield from extend(prefix+[a], left-a, a, stars+abs(b-a*(n-a)))
                return
            d = tuple(prefix+[0]*places)
            if any(sum(d[:k]) > k*(k-1)+sum(min(k, x) for x in d[k:])
                   for k in range(1, len(prefix)+1)):
                return
            # Lower bound common neighbors along oriented edges.
            common = sum(sum(max(0, x+y-n) for y in sorted(d[:i]+d[i+1:])[:x])
                         for i, x in enumerate(prefix))
            h = max((stars+b*places+2)//3,
                    n*b-sum(x*x for x in d)+4*((common+5)//6))
            if 176*b+48*h+reserve <= budget:
                yield b, d, h
        yield from extend([], 2*b, n-1, 0)


def pair_cost(d, b, v, marked):
    """Triple displacement cost when the constant in the pair equation is 1."""
    n = len(d)
    best = 0
    for a in (0, 2):
        k = n-a
        low = b-sum(d[:a])+C(a, 2)
        miss = a*k-sum(d[:a])+2*C(a, 2)
        assert low >= 0 and miss >= 0
        wedges = sum(C(i, 2) for i in d[a:])+C(miss, 2)
        side = min(k//2, miss+2*v)
        need = C(k, 2)-side*(k-side)-wedges-v
        twins = max(k-2*low-miss, 0) if a else d.count(0)
        side = min(twins//2, 2*v-marked if a else 2*(v-marked))
        inside = C(twins, 2)-side*(twins-side)-(v-marked)
        best = max(best, 32*need, 48*(need-low), 96*inside)
    return best


def pair_budgets(b, budget):
    """Pair displacement mass, part on marks and least cost."""
    for v in range(budget//352+1):
        for marked in range(v+1 if b else 1):
            cost = 352*marked+1056*(v-marked)+2816*max(0, marked-b)
            if cost <= budget:
                yield v, marked, cost


def slice_cases(n, size, single, budget, pair_floor, count, v):
    """Return possible (short links, exceptional cost in units of 256).

    For the indicated columns the opposite character differences have no
    mark terms. The two slices have sizes plus and minus. The bulk shift
    (n-17)*minus/8 has residue 3 mod 6 in the two applications.
    """
    plus, minus = (size+single)//2, (size-single)//2
    assert (n-17)*minus % 48 == 24 and plus+minus == size
    price = 96*max(0, 9-v)
    for short in range(count+1):
        floor = price*(count-short)
        for e in range((budget-pair_floor-floor)//256+1):
            room = budget-pair_floor-256*e
            # One short link, then all short links together.
            if short and 3*plus*1056 > 8*e*1056+3*pair_floor+11*room:
                continue
            if (3*plus*short*1056 >
                    8*((n-3)//2+2)*e*1056+3*short*(pair_floor+room-floor)+33*room):
                continue
            yield short, e


def link_cost(clean, v, odd, e):
    """Mass in units of 96 at untouched isolated vertices, given one shift."""
    t = max(9-v, odd//2)
    t += (t+v+1) % 2
    need = clean*t
    if not odd:
        need = max(need, (clean-1)*(4 if v % 2 else 3))
    if t == 1:
        need = max(need, 3*clean-4)
    if t == 2 and odd == 2 and 70-2*e > 43:
        need = max(need, 4*clean-8)
    if t == 2 and odd == 4:
        need = max(need, 4*clean-24)
    return 96*need


def generate27():
    n, size = 27, 169
    slack, root, coeff, _ = min(cubics(n, 12, size))
    assert (slack, root, coeff) == (18144, 16, (162, 82, 22, 6))
    assert min(list(odd_screen(n, size, coeff))[1:]) > slack
    counts = Counter()
    for b, d, h in even_lists(n, slack, 0):
        counts['degree lists'] += 1
        base = slack-176*b-48*h
        for u in range(base//3936+1):
            budget = base-3936*u
            for v, marked, price in pair_budgets(b, budget):
                left = budget-price
                counts['budgets'] += 1
                if u % 2 == 0:
                    assert pair_cost(d, b, v, marked) > left
                    counts['constant one'] += 1
                    continue
                if b >= n:
                    assert u == 1 and left//256 <= 15
                    twins = sum(d[:2])-2-25-(25-d[2:].count(2))-1-2*v+marked
                    assert 96*(2*twins-2 if v%2 else 3*twins-4) > left
                    counts['two hubs'] += 1
                    continue
                count = d.count(0)-u
                assert count > 0
                for short, e in slice_cases(n, size, 1, budget, price, count, v):
                    counts['slice cases'] += 1
                    assert short == 0 and u == 1 and e <= 18
                    for odd in range(0, min(2*v, n)+1, 2):
                        if not b and 288*((odd*(n-odd)-v+1)//2) > left-256*e:
                            continue
                        touched = min(count, 2*(v-marked), v-marked+odd//2)
                        for j in range(touched+1):
                            counts['link cases'] += 1
                            clean = link_cost(count-j, v, odd, e)
                            incidence = max(j, v if not b else 0)
                            other = 96*max(0, j*(9-v)+incidence)
                            assert clean+other > left-256*e
    return dict(counts)


@cache
def wedges(n, z, cap):
    """Upper bound on adjacent edge pairs, by deleting a largest star."""
    if not z:
        return 0
    if 2*z > n*min(cap, n-1):
        return -10**6
    return max(C(d, 2)+min(2*(z-d), d*(d-1))+wedges(n-1, z-d, d)
               for d in range((2*z+n-1)//n, min(z, n-1, cap)+1))


@cache
def switched(n, z):
    """Minimum-switch representative with z edges, cap floor((n-1)/2)."""
    cap = (n-1)//2
    assert 2*z <= n*cap
    best = max((n*z+2)//3, z*(n-2)-2*wedges(n, z, cap))
    if 2*z == n*cap:
        return best
    for r in range(1, 20):
        def price(d):
            return 3*r*(n*d-2*d*d)+2*(20-r)*max(z, d*(n-d)-z)
        best = max(best, min(((price(b)*(2*z-n*a)+price(a)*(n*b-2*z))//(b-a)+119)//120
                             for a in range(2*z//n+1)
                             for b in range(max(a+1, (2*z+n-1)//n), cap+1)))
    return best


def mixed(m):
    """Generate mark profiles. Entries after c describe a minimum switch."""
    w = 23-m
    n, s = max(m, w), min(m, w)
    floor = C(n, 2)-n*n//4
    for a in range(C(m, 2)+1):
        for b in range(C(w, 2)+1):
            if (a+b-w) % 2:
                continue
            for c in range(0, m*w+1, 2):
                base = 32560-560*w-176*(a+b+c)
                if base < 544:
                    break
                if (w%2 == 0 and 2*b+c < w) or (m%2 == 0 and 2*a+c < m):
                    continue
                old = graph_cost(m, w, a, b, c)
                bound = (base-544)//48
                if old > bound:
                    continue
                large = C(n, 2)-a if n == m else b
                small = b if n == m else C(s, 2)-a
                for z in range(min(3*bound//n, n*((n-1)//2)//2, large)+1):
                    inside = max(internal(n, large), switched(n, z))
                    rest = (internal(s, small)+max(0, (C(s, 2)-small)*n-(s-1)*c)
                            +max(s*(floor-z), s*(C(n, 2)-large)-(n-1)*c))
                    if inside+rest > bound:
                        continue
                    for j in range((n if n%2 else n//2)+1):
                        if n%2 and j%2:
                            continue
                        k = n-j
                        change = j*k-large
                        if abs(change) > z or (change+z)%2:
                            continue
                        cross = (z+change)//2
                        if cross > j*k:
                            continue
                        for x in range(z-cross+1):
                            y = z-cross-x
                            if x > C(j, 2) or y > C(k, 2):
                                continue
                            cap = (n-1)//2
                            p, q = wedges(j, x, cap), wedges(k, y, cap)
                            if min(p, q) < 0:
                                continue
                            if n == m:
                                # Baseline cliques of sizes j,k. Total degree parity w.
                                need = [l if (l-1-w)%2 else 0 for l in (j, k)]
                                if sum(max(0, t-2*f-cross) for t, f in zip(need, (x, y))) > c:
                                    continue
                                p = min(p, C(2*x-max(0, need[0]-cross-c)+1, 2))
                                q = min(q, C(2*y-max(0, need[1]-cross-c)+1, 2))
                            triangles = max(inside,
                                z*(n-2)-2*(p+q+C(cross, 2)+cross*(x+y)),
                                x*k+y*j+internal(j, x)+internal(k, y)-(n-2)*cross)
                            cost = base-48*max(old, rest+triangles)
                            if cost >= 544:
                                yield cost, a, b, c, j, x, y, cross


def masses(cost):
    for u in range(cost//1120+1):
        for v in range((cost-1120*u)//352+1):
            left = cost-1120*u-352*v
            flips = 23-u-2*v if v%2 == 0 else (2-u if v == 1 else 0)
            if 3*(left//96) >= flips:
                yield u, v, left


def small_three(cost, a, b, c, j, x, y, cross):
    """Mask counts on an independent set in W."""
    size = max(20-2*b, max(j, 20-j)-2*(x+y+cross))
    # Equal masks in each of two degree parity classes of the displacement graph.
    assert min(352*t+96*sum(C((l+i)//4, 2) for l in (t, size-t) for i in range(4))
               for t in range(size+1)) > cost
    if not any(u%2 for u, _, _ in masses(cost)):
        return
    assert b <= 2
    size = 20-2*b
    for l in range(size+1):
        f = size-l
        if not l+3*f <= c <= l+3*f+6*b:
            continue
        for p in range(l+1):
            for q in range(l-p+1):
                t = l-p-q
                if not t <= p <= q:
                    continue
                extra = min(352*r+96*max(0, p*q+p*t+q*t-r*(l-r)) for r in range(l+1))
                marks = internal(20, b)+sum(C(20, 2)-b-max(d*(20-d) for d in
                           range(f+i, min(f+i+2*b, 20)+1)) for i in (p, q, t))
                assert 1120+extra > min(cost, 32560-560*20-176*(a+b+c)-48*marks)


def large_class(m, cost, a, b, c, j, x, y, cross):
    if m == 20:
        assert j == 10 and not (x or y or cross)
        group = 20-c
    else:
        assert m == 21 and j%2 == 0
        # A vertex on the odd side affected at all uses at least two incidences.
        group = max(0, 21-j-(2*y+cross+c-max(0, j-2*x-cross))//2)
    for u, v, left in masses(cost):
        side = min(group//2, 2*v)
        if m == 20:
            assert u%2 == 0 and 32*(C(group, 2)-side*(group-side)-v) > left
        elif u%2 == 0:
            assert 96*(C(group, 2)-side*(group-side)-v) > left
        elif max(0, group-2*v)*max(0, j-2*x-2*v) <= 3*(left//96):
            assert c == cross == y == 0 and v == 1 and (group-2)*96 > left


@cache
def mask_cost(count, masks, v):
    return min(352*t+96*sum(C((l+i)//masks, 2)
                            for l in (t, count-t) for i in range(masks))
               for t in range(min(count, 2*v)+1))


def surviving(m, cost, a, b, c, j, x, y, cross):
    """Residual search. Yield displacements that pass necessary tests only."""
    w = 23-m
    if w > m:
        ordinary = max(0, w-2*b if not m else c//m-2*b)
        group = max(ordinary, w-2*b, j-2*x-cross, w-j-2*y-cross)
        masks = 1 << max(0, m-1)
        if not m and b < 3:
            return
    else:
        ordinary = 0
    for u, v, left in masses(cost):
        if w > m:
            if (u+w+1)%2 and mask_cost(group, masks, v) > cost-1120*u:
                continue
        else:
            need = 0
            for n, z in ((j, x), (m-j, y)):
                if (n-1-w)%2 or not (1+u+m+n)%2:
                    continue
                count = max(0, n-(2*z+cross+c)//2)
                side = min(count//2, 2*v)
                need += C(count, 2)-side*(count-side)
            if 96*(need-v) > left:
                continue
        price = 352*v+704*max(0, v-a-b-c)
        if price > cost-1120*u:
            continue
        cases = slice_cases(23, 149, -3, cost-1120*u, price,
                            max(0, ordinary-u), v)
        if next(cases, None) is not None:
            yield u, v


def controls():
    # Exhaust all labelled graphs of order five, including switches of every cut.
    n = 5
    pairs = list(combinations(range(n), 2))
    bounds = {(b, d): h for p in (0, 1)
              for b, d, h in even_lists(n, 100000, p)}
    for mask in range(1 << len(pairs)):
        edges = {p for i, p in enumerate(pairs) if mask >> i & 1}
        d = tuple(sorted((sum(i in p for p in edges) for i in range(n)), reverse=True))
        h = sum(sum(p in edges for p in combinations(t, 2))%2
                for t in combinations(range(n), 3))
        z = min(sum(((cut>>i) ^ (cut>>j) ^ ((i, j) in edges)) & 1 for i, j in pairs)
                for cut in range(1 << (n-1)))
        assert switched(n, z) <= h
        assert wedges(n, len(edges), d[0]) >= sum(C(x, 2) for x in d)
        if not any(x%2 for x in d):
            assert bounds[len(edges), d] <= h
    # Check the two parity formulas directly against integer minus cells
    # for real even codes with normalized columns (no distance assumption).
    for n, size in ((23, 149), (27, 169)):
        for seed in range(4):
            rows = []
            for t in range(size):
                word = (t*(2*seed+1) + 2*t*t) % (1 << (n-1))
                word ^= word >> (1+seed)
                word ^= word << (n//3)
                word &= (1 << (n-1))-1
                rows.append(2*word+word.bit_count()%2)
            assert len(set(rows)) == size
            offset = 0
            for r in rows:
                offset ^= r
            cols = [sum(1 << i for i, r in enumerate(rows) if (r^offset)>>j & 1)
                    for j in range(n)]
            plus = [r^offset for r in rows if not (r^offset)&1]
            minus = [r^offset for r in rows if (r^offset)&1]
            terms = {(j, k): 2*len(minus)-4*((cols[j]^cols[k])&cols[0]).bit_count()
                     for j, k in combinations(range(1, n), 2)}
            for word in plus:
                direct = sum((n+1-2*(word^r).bit_count())**2-16 for r in minus)
                expanded = ((n-17)*len(minus)+sum(
                    value*(1-2*(((word>>j)^(word>>k)) & 1))
                    for (j, k), value in terms.items()))
                assert expanded == direct
            one = [(size-2*r.bit_count()-1)//4 for r in cols]
            alpha = [(p+(size-1)//4)%2 for p in one]
            m = sum(alpha)
            q, v = {}, {}
            for i, j in combinations(range(n), 2):
                value = (size-2*(cols[i]^cols[j]).bit_count()-1)//4
                q[i,j] = q[j,i] = value%2
                v[i,j] = v[j,i] = (value+value%2)//2
            d = [sum(v[i,j] for j in range(n) if i != j) for i in range(n)]
            a = [sum(alpha[j]*q[i,j] for j in range(n) if i != j) for i in range(n)]
            u = sum((p+p%2)//2 for p in one)
            for i, j in combinations(range(n), 2):
                g = common = 0
                for k in range(n):
                    if k in (i, j):
                        continue
                    mark = (alpha[i]+alpha[j]+alpha[k]+q[i,j]+q[i,k]+q[j,k])%2
                    s = size-2*(cols[i]^cols[j]^cols[k]).bit_count()
                    assert (s-1+4*mark)%8 == 0
                    g += (s-1+4*mark)//8
                    common += q[i,k]*q[j,k]
                target = (u+v[i,j]+d[i]+d[j]+alpha[i]*alpha[j]+a[i]+a[j]+common
                          +m*(q[i,j]+alpha[i]+alpha[j])+(n == 27)*(1+m))
                assert (g-target)%2 == 0


def generate23():
    n, size = 23, 149
    slack, root, coeff, _ = min(cubics(n, 10, size))
    assert (slack, root, coeff) == (32560, 14, (118, 70, 22, 6))
    counts = {}
    for m, cost in enumerate(odd_screen(n, size, coeff)):
        if cost > slack:
            continue
        if m not in (3, 19, 20, 21):
            profiles = list(mixed(m))
            counts[m] = (len(profiles), sum(next(surviving(m, *p), None) is not None
                                            for p in profiles))
            continue
        counts[m] = 0
        for profile in mixed(m):
            counts[m] += 1
            if m == 3:
                small_three(*profile)
            else:
                large_class(m, *profile)
    return counts


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions for certificate checks")
    controls()
    length27, length23 = generate27(), generate23()
    assert length27 == {'degree lists': 144, 'budgets': 3375, 'constant one': 2903,
                       'slice cases': 161, 'link cases': 7848, 'two hubs': 92}
    assert length23 == {0: (798, 797), 1: (1333, 1040), 2: (646, 634), 3: 65,
                        19: 0, 20: 3, 21: 100, 22: (4028, 3320), 23: (3869, 3457)}
    print('27 excluded', length27)
    print('23 profiles (before, after) for open classes, counts before final exclusions otherwise')
    print(length23)
