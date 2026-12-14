"""Verify the two reserved walks and their 42 local payments at p = 257."""

from fractions import Fraction
from pathlib import Path
from itertools import product

P = 257
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
FILE = Path(__file__).with_name("erdos404_depth19_walks.txt")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def main():
    excluded = sum(1 << (i+j*P) for i in ANCHORS for j in (0, 1))
    records = iter(FILE.read_text().splitlines())

    def read(*prefix):
        fields = next(records).split()
        require(fields[:len(prefix)] == list(map(str, prefix)), "record order")
        values = [int(s, 16) for s in fields[len(prefix):]]
        for x in values:
            require(0 <= x < (1 << (2*P)) and not x & excluded, "site exclusion")
        return values

    # Work locally in (N-10p)! units. No truncation of either coefficient.
    table = []
    a, b = 1, 0
    for i in range(2*P):
        if i:
            a, b = (i-10*P)*a, a+(i-10*P)*b
        table.append((a, b))

    def coefficient(bits, k=0):
        return sum(v[k] for j, v in enumerate(table) if bits >> j & 1)

    def verify(name, length, digit):
        sites = 0
        total = derivative = 0
        steps = []
        for i in range(length):
            positive, negative = read(name, i)
            require(not positive & negative, "signs")
            sites |= positive | negative
            steps.append((positive | negative, coefficient(negative)-total))
            total += coefficient(positive)-coefficient(negative)
            derivative += coefficient(positive, 1)-coefficient(negative, 1)
        require(total % P**28 == digit*P**27, "displacement")
        require(derivative % P**9 == 0, "linear coefficient")
        print(name, length, sites.bit_count(), digit)
        return steps, sites

    X, SX = verify("X", 7, 105)
    Y, SY = verify("Y", 6, 165)
    require(not SX & SY and (SX | SY).bit_length() <= P, "walk overlap or layer")
    require((SX | SY).bit_count() == 196, "walk size")
    # Exclude every short proportional pair of periods.
    for h, k in product(range(1, 8), range(-6, 7)):
        require((165*h - 105*k) % P != 0, "short slope")

    cells = set()
    for i, j in product(range(7), range(6)):
        pad, = read("C", i, j)
        active = X[i][0] | Y[j][0]
        require(not active & pad, "payment on an occupied site")
        shift = X[i][1] + Y[j][1] + coefficient(pad)
        require(shift % P**13 == 0, "lower payment")
        cells.add(shift % P**19)
    require(next(records, None) is None and len(cells) == 42, "cell count")
    print("Different shifts modulo p^19 in local units", len(cells))


def many_walk_bound():
    upper = Fraction(256**2)
    for k in range(1, 129):
        x = Fraction(314*k, 300*P)
        upper *= (1 - x**2/2 + x**4/24)**2
    require(upper < Fraction(376, 1000), "many-walk bound")
    print("Sufficient fraction", "376/1000")


if __name__ == "__main__":
    main()
    many_walk_bound()
