"""Finite rank certificate and shell controls for LEHMER_FIVE_SQUARES.md."""
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("failed five-square control")


def directions(x, modulus):
    for a, b in combinations(x, 2):
        for s in (a+b, a-b):
            yield min(s % modulus, -s % modulus)


def rank_certificate():
    # Restrict to unit coordinates. A full-rank minor on this subset suffices.
    pivots = {}
    used = 0
    for x in combinations_with_replacement([i for i in range(1, 32) if i % 11], 5):
        if sum(t*t for t in x) % 121 != 1:
            continue
        row = [0]*61 + [sum(t**6 for t in x) % 11]
        for j in directions(x, 121):
            row[j] += 1
        used += 1
        # The two known kernel vectors on the first 61 columns.
        check(sum(v*(5*i*i-2) for i, v in enumerate(row[:61])) % 11 == 0)
        check(sum(v*(2*i**6-30*i**4+9) for i, v in enumerate(row[:61])) % 11 == 0)
        for j, pivot in pivots.items():
            if row[j] % 11:
                row = [(a-row[j]*b) % 11 for a, b in zip(row, pivot)]
        j = next((i for i, a in enumerate(row) if a % 11), None)
        if j is not None:
            pivots[j] = [a*pow(row[j], -1, 11) % 11 for a in row]
    check(used == 1954)
    check(set(pivots) == set(range(59)) | {61})
    print("rows, ranks before and after the sixth moment", used, 59, 60)


WEIGHTS = (1, 12, 23, 3, 33, 55)


def six_sets():
    masks = {}
    for mask in range(64):
        v = sum(w for j, w in enumerate(WEIGHTS) if mask >> j & 1)
        masks.setdefault(v % 121, mask)
    values = [(t**4+t*t+3) % 121 for t in range(121)]
    check(len(set(values)) == 35 and set(values) <= masks.keys())
    return [masks[v] for v in values]


def local_checks():
    for t in range(11):
        j = min(t, 11-t)
        check((2*t**2+7*t**4+6*t**6) % 11 == (0, 4, 9, 9, 0, 0)[j])
    # Test every even indicator, allowing an arbitrary additive constant.
    rows = []
    for x in combinations_with_replacement(range(6), 5):
        if sum(t*t for t in x) % 11 == 1:
            rows.append((sum(t**4 for t in x), list(directions(x, 11))))
    check(len(rows) == 23)
    for bits in product(range(2), repeat=6):
        for slope in range(1, 11):
            check(len({(sum(bits[j] for j in r)-slope*f) % 11 for f, r in rows}) > 1)
    for b in range(121):
        for c in range(11):
            check(len({(t**4+b*t*t+11*c*(t**6-15*t**4)) % 121
                       for t in range(61)}) >= 35)
    traces = (-4, -12, 12, -156, 252)
    check([(t*t-4*3**(k-1)) % 121 for k, t in zip(range(4, 13, 2), traces)]
          == [29, 19, 108, 54, 88])
    check(((-24)**2-4*2**11) % 11 == 7)
    check(7 not in {i*i % 11 for i in range(11)})


def delta(limit):
    # q times the defining product. Work with the sparse binomial factors.
    a = [0, 1] + [0]*(limit-1)
    for i in range(1, limit):
        for j in range(limit, i, -1):
            a[j] += sum((-1)**k*comb(24, k)*a[j-i*k]
                        for k in range(1, min(24, (j-1)//i)+1))
    return a


def small_shell(p, nonzero=False):
    # Signed coordinate convolution, keeping both count and fourth moment.
    n = p*p
    a = {0: (1, 0)}
    for _ in range(3):
        b = {}
        for m, (u, v) in a.items():
            h = isqrt(n-m)
            for x in range(-h, h+1):
                if nonzero and x == 0:
                    continue
                i = m+x*x
                r, s = b.get(i, (0, 0))
                b[i] = r+u, s+v+u*x**4
        a = b
    hist = [0]*121
    total = 0
    for x in range(-p, p+1):
        h = isqrt(n-x*x)
        for y in range(-h, h+1):
            if nonzero and x*y == 0:
                continue
            u, v = a.get(n-x*x-y*y, (0, 0))
            hist[(x+y) % 121] += u
            total += 7*(v+u*(x**4+y**4))-3*p**4*u
    return hist, total


def large_shell(p):
    # Only the unweighted counts. Sort the three absolute coordinates
    # complementary to the marked pair and restore all signs and orders.
    n = p*p
    triples = [0]*(n+1)
    for a in range(isqrt(n//3)+1):
        for b in range(a, isqrt((n-a*a)//2)+1):
            m = a*a+b*b
            signs = 1 << ((a > 0)+(b > 0))
            triples[m+b*b] += signs*(1 if a == b else 3)*(2 if b else 1)
            weight = 2*signs*(3 if a == b else 6)
            for c in range(b+1, isqrt(n-m)+1):
                triples[m+c*c] += weight
    hist = [0]*121
    for x in range(-p, p+1):
        h = isqrt(n-x*x)
        for y in range(-h, h+1):
            hist[(x+y) % 121] += triples[n-x*x-y*y]
    return hist


def projections(p, hist):
    masks = six_sets()
    one = both = 0
    counts = [0]*6
    for i, number in enumerate(hist):
        t = i*pow(p, -1, 121) % 121
        r = min(t % 11, -t % 11)
        one += number*(r == 1)
        both += number*(r in (2, 3))
        for j in range(6):
            if masks[t] >> j & 1:
                counts[j] += number
    size = sum(hist)
    a = 40*(2*one-both)-6*size
    b = 70*sum(u*v for u, v in zip(WEIGHTS, counts))-262*size
    return one, both, counts, a, b


def main():
    rank_certificate()
    local_checks()
    small = {}
    tau = delta(887)
    check(tau[887] % 121 == 110 and all(887 % i for i in range(2, isqrt(887)+1)))
    for p in (1, 2, 3, 4, 5, 6, 7, 9, 11, 15, 19, 23, 887):
        if p == 887:
            hist = large_shell(p)
        else:
            hist, total = small_shell(p)
            check(total % 40 == 0)
            expected = sum(d**5*small[p//d] for d in range(3, p+1, 2) if p % d == 0)
            small[p] = total//40
            check(tau[p] == small[p]+expected)
        if p in (3, 5, 7, 11, 19, 23, 887):
            check(sum(hist) == 10*(p**3-p+1))
        if p not in (19, 23, 887):
            continue
        if p != 887:
            check(large_shell(p) == hist)
        one, both, counts, a, b = projections(p, hist)
        check((a*p**4-40*(tau[p]-p**5)) % 11 == 0)
        check((b*p**4-40*(tau[p]-p**5)) % 121 == 0)
        print(p, one, both, counts, tau[p] % 121)
        if p == 23:
            sub, inside = small_shell(p, True)
            check(small[p] == 12206929 and tau[p] == 18643272)
            check(sum(sub) == 100800 and 9*inside == -5*6321901824)
            check(144*(total-inside) == 40*(144*p**4+14361304320))
            one, both, counts, a, b = projections(p, sub)
            check((a*p**4-inside) % 11 == (b*p**4-inside) % 121 == 0)
            print("interior", one, both, counts, "quartic totals", inside, total-inside)


if __name__ == "__main__":
    main()
