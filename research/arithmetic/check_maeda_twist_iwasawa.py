"""Small exact controls for M87–M90. CPython 3.12.3, standard library."""

from collections import Counter
from itertools import product
from math import isqrt

from check_maeda_twist_nonvanishing import (
    Q, components, power_sums, require, residue, special,
)


def generator(n, h):
    # A generator of a pure power of a prime over 3 has trace prime to 3.
    # Choose the embedding at the other prime to get the local unit.
    for m in range(1, h + 1):
        target = 4 * 3**m
        for b in range(1, isqrt(target // n) + 1):
            a = isqrt(target - n*b*b)
            if a % 3 and a*a + n*b*b == target:
                units = [(a + b*s)*5 % 9 for s in range(9)
                         if (s*s + n) % 9 == 0 and (a + b*s) % 3]
                require(len(units) == 1 and h % m == 0, n, h, m)
                return m, units[0]
    raise ArithmeticError("no generator", n, h)


def split_tests():
    counts = Counter()
    examples = {23: (3, -24), 239: (15, -720), 35: (2, -72), 20: (2, -24)}
    for n in range(2, 251, 3):
        try:
            components(-n)
        except ArithmeticError:
            continue
        h = -Q(power_sums(-n)[1], n)
        require(h.denominator == 1 and h > 0, n)
        h = int(h)
        m, u = generator(n, h)
        ell = special(3*n, 2)
        ok = residue(ell / 3, 3) != 0
        require(ok == (h // m % 3 != 0 and u not in (1, 8)), n, h, m, u, ell)
        require(ok == (pow(u, h // m, 9) not in (1, 8)), n)
        if n in examples:
            require(examples.pop(n) == (h, ell), n, h, ell)
        counts[h % 3 == 0, ok] += 1
    require(not examples and len(counts) == 4, counts)
    print("Split D through 250 by (3 divides h, unit residue)", sorted(counts.items()))


def cubics():
    # Coefficients after translating the third polynomial by +1.
    for a, b, c, d in ((0, -1, -1, -23), (0, -1, 3, -239),
                       (3, -9, -30, -35), (3, 0, 6, -20)):
        def f(t):
            return ((t + a)*t + b)*t + c

        disc = a*a*b*b - 4*b**3 - 4*a**3*c - 27*c*c + 18*a*b*c
        require(all(f(t) for t in range(-abs(c), abs(c)+1)), d)
        if c in (-1, 3):
            require(disc == d, d)
            require(sum(f(t) % 3 == 0 for t in range(3)) == (0 if d == -23 else 3), d)
        else:
            require(disc == 81*d and a % 3 == b % 3 == c % 3 == 0 and c % 9, d)
            require(((-c // 3) % 9 in (1, 8)) == (d == -35), d)


def local_marks():
    # In Z_3[pi]/9, pi^2 = -3. Each pair is a + b*pi.
    units = [(a, b) for a, b in product(range(9), repeat=2) if a % 3]
    cubes = {((a**3-9*a*b*b) % 9, 3*b*(a*a-b*b) % 9) for a, b in units}
    require(cubes == {(1, 0), (8, 0)})
    roots = {(a, b) for a, b in units if a**2 % 9 == 7 and 2*b % 9 in (1, 8)}
    norm_one = {(a, b) for a, b in units if (a*a+3*b*b) % 9 == 1}
    selected = {(a, b) for a, b in norm_one if 2*b % 9 in (0, 1, 8)}
    require(len(norm_one) == 18 and len(roots) == 4 and selected == cubes | roots)
    images = Counter()
    for a, b in units:
        norm = a*a + 3*b*b
        images[a*norm % 9, b*norm % 9] += 1
        # The pi coefficient after multiplying by pi^3 is -3*a.
        require(-6*a % 9 not in (0, 1, 8))
    require(images == Counter({pair: 3 for pair in norm_one}))


if __name__ == "__main__":
    split_tests()
    cubics()
    local_marks()
    print("Four cubic examples and 54 local unit residues passed.")
