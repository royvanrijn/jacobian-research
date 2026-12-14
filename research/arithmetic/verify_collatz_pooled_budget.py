"""Finite checks for pooled Collatz costs. Run with Python 3 and assertions on."""
from verify_collatz_integer_budget import least_on_path, try_budget, transition, initial_threshold


def leg(b, cap):
    info = least_on_path(b, cap)
    assert info
    cost, steps = info[:2]
    ok, length, y, _ = try_budget(b, cost)
    assert ok and length == steps and y < b
    assert not try_budget(b, cost-1)[0]
    return y, cost


def forward_prefix_costs(b, cap):
    """Charge each extra step exactly when its ratio becomes known."""
    x = b
    threshold = initial_threshold(b)
    edges = []
    last = 0
    for _ in range(cap):
        x, threshold, n, d = transition(x, threshold)
        need = 1
        for num, den in reversed(edges):
            need = (need*den+num-1)//num
        assert need > last
        last = need
        if x < b:
            return x, last
        edges.append((n, d))
    raise AssertionError("short path cap")


def brute(rows):
    best = 0
    for mask in range(1 << len(rows)):
        occupied = set()
        value = 0
        for i, (b, (y, cost)) in enumerate(rows.items()):
            if (mask >> i) & 1:
                levels = range(y+1, b+1)
                if occupied.intersection(levels):
                    break
                occupied.update(levels)
                value += cost
        else:
            best = max(best, value)
    return best


def minimum(rows):
    a = [0, 0]
    for b in range(2, max(rows)+1):
        y, cost = rows[b]
        a.append(max(a[-1], a[y]+cost))
    return a


def small():
    legs = {}
    pools = {}
    for b in range(2, 4097):
        legs[b] = leg(b, 1024)
        assert legs[b] == forward_prefix_costs(b, 1024)
        z, total = b, 0
        while 2*z > b:
            z, c = legs[z]
            total += c
        pools[b] = z, total
    assert legs[79] == (76, 32) and pools[79] == (38, 33)
    b, cash = 79, 78
    while b > 1:
        b, c = pools[b]
        cash -= c
        assert cash >= 0
    assert cash == 6
    first, pooled = minimum(legs), minimum(pools)
    assert all(p <= f for p, f in zip(pooled, first))
    for label, rows, opt in [('immediate', legs, first), ('pooled', pools, pooled)]:
        assert brute({b: rows[b] for b in range(2, 17)}) == opt[16]
        failures = sum(cost > b-y for b, (y, cost) in rows.items())
        print(label, 'minimum through 4096', opt[-1], 'linear local failures', failures)


def bridges(h, k, j, a):
    """Count length h words with k odds and prescribed strict peak (j,a)."""
    three = [3**i for i in range(k+1)]
    table = {0: (1, 0)}
    for t in range(1, h+1):
        new = {}
        for ones, (count, bits) in table.items():
            for bit in (0, 1):
                r = ones + bit
                if r > k or r+h-t < k:
                    continue
                if t == j:
                    if r != a:
                        continue
                elif t < h:
                    if three[r] <= 1 << t or three[r] << j >= three[a] << t:
                        continue
                previous = new.get(r, (0, 0))[0]
                new[r] = (previous+count, bits+(bit << (t-1)))
        table = new
    return table[k]


def many_legs():
    """Compare exact and gain-only cuts on every 12-bit word for large lifts."""
    from fractions import Fraction

    hits = 0
    words = set()
    for b in range(1 << 30, (1 << 30)+(1 << 12)):
        x = b
        minimum_x = b
        g = cut = maximum = Fraction(1)
        v = 0
        costs = []
        seen = set()
        word = 0
        for t in range(1, 13):
            v += maximum
            odd = x % 2
            word = (word << 1)+odd
            x = ((1+2*odd)*x+odd)//2
            g *= Fraction(1+2*odd, 2)
            assert (g < cut) == (x < minimum_x)
            if g < cut:
                y, cost = leg(minimum_x, 12)
                assert y == x and v <= 6*cost <= 120*v
                minimum_x, cut = x, g
                costs.append((cost, v))
                maximum = Fraction(1)
                v = 0
            else:
                maximum = max(maximum, g/cut)
            for r in range(1, 5):
                assert (g*(1 << r) <= 1) == (x*(1 << r) <= b)
                if minimum_x == x and (b >> (r+1)) < x <= (b >> r):
                    # Only the first crossing of each target counts.
                    if r not in seen:
                        assert len(costs) >= r
                        total = sum(c for c, _ in costs)
                        assert sum(w for _, w in costs[:r]) <= 6*total
                        assert total <= 20*sum(w for _, w in costs)
                        seen.add(r)
                        hits += 1
        words.add(word)
    assert len(words) == 1 << 12
    print('gain comparison words', len(words), 'target hits', hits)


def excursions():
    for h, k in [(8, 5), (27, 17), (65, 41), (485, 306)]:
        assert 3**k < 2**h and 2**(h*h) < 3**(k*h+1)
        # Illustrative rational approximations for choosing a peak.
        # All peak and descent tests below are exact.
        j = (52*h)//100
        a = ((10000*j+988*h)+15849-1)//15849
        count, bits = bridges(h, k, j, a)
        assert count > 0
        # Lift the sampled parity word, appending an even step.
        b = x = 1 << (2*h)
        slope = 1
        for t in range(h+1):
            bit = (bits >> t) & 1
            if (x & 1) != bit:
                b += 1 << t
                x += slope
            assert x % 2 == bit
            slope *= 1+2*bit
            x = ((1+2*bit)*x+bit)//2
            if t < h-1:
                assert x > b
        y, cost = leg(b, h)
        assert b < 2*y < 2*b and 0 < (b-y)*h <= 2*b
        assert leg(y, 1) == (x, 1) and 2*x <= b
        assert 6*cost*(1 << j) >= (h-j)*3**a
        print('h', h, 'fixed peak words', count, 'pooled cost', cost+1)


if __name__ == '__main__':
    small()
    excursions()
    many_legs()
