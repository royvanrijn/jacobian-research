"""Exact genus-two kernel dimensions from (2) in GENUS_TWO_GORENSTEIN_KERNEL.md.

No geometry is checked here. Run without arguments for the controls through
twelve markings. An optional n prints the nonzero (codimension, a) entries.
"""
from collections import Counter
from functools import cache
from math import comb
import argparse


@cache
def trees(n):
    """Count allowed single rooted trees by the sum of their decorations."""
    if n == 1:
        return Counter({0: 1})
    out = Counter()
    for children in range(3, n + 1):
        for weight, number in forests(n, children).items():
            for decoration in range(1, children - 1):
                out[weight + decoration] += number
    return out


@cache
def forests(n, roots):
    """Partition labelled leaves by taking the tree containing label one."""
    if roots == 0:
        return Counter({0: 1}) if n == 0 else Counter()
    out = Counter()
    for size in range(1, n - roots + 2):
        ways = comb(n - 1, size - 1)
        for left, count in trees(size).items():
            for right, rest in forests(n - size, roots - 1).items():
                out[left + right] += ways * count * rest
    return out


def tensor_powers(n):
    """Sp4 tensoring by the standard (minuscule) module."""
    mult = Counter({(0, 0): 1})
    for k in range(n + 1):
        yield mult
        if k == n:
            break
        nxt = Counter()
        for (x, y), size in mult.items():
            for i, j in ((x+1, y), (x-1, y), (x, y+1), (x, y-1)):
                if i >= j >= 0:
                    nxt[i, j] += size
        mult = nxt


def kernel(n):
    """Return dimensions indexed by (d, a) for all a >= 2."""
    if n < 0:
        raise ValueError("the number of markings must be nonnegative")
    out = Counter()
    for k, mult in enumerate(tensor_powers(n)):
        if k < 8 or k % 2:
            continue
        for a in range(2, k // 4 + 1):
            copies = mult[2*a, 2*a]
            for roots in range(k, n + 1):
                for weight, number in forests(n, roots).items():
                    for points in range(roots - k + 1):
                        d = 1 + weight + k // 2 + points
                        out[d, a] += (number * copies * comb(roots, k)
                                      * comb(roots - k, points))
    return out


def check():
    if not __debug__:
        raise RuntimeError("run without -O to enable the exact checks")
    try:
        kernel(-1)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted negative arity")
    assert not trees(2) and trees(3) == {1: 1} and trees(4) == {1: 1, 2: 1}
    assert forests(12, 8) == {1: 792, 2: 17952, 3: 792}
    for k, mult in enumerate(tensor_powers(12)):
        # Test all irreducibles together against the dimension of V^tensor k.
        assert sum(count * (i-j+1)*(i+j+3)*(i+2)*(j+1)
                   for (i, j), count in mult.items()) == 6 * 4**k
    for n in range(13):
        ranks = kernel(n)
        assert all(size > 0 and size == ranks[n+2-d, a]
                   and 4*a <= min(n, 2*d-2, 2*n+2-2*d)
                   for (d, a), size in ranks.items())
        if n < 8:
            assert not ranks
        if n == 8:
            assert ranks == {(5, 2): 14}
        if n == 12:
            assert ranks == {(5, 2): 6930, (6, 2): 261558, (7, 2): 816453,
                             (7, 3): 132, (8, 2): 261558, (9, 2): 6930}
    print("Exact dimension checks passed for n = 0,...,12.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", nargs="?", type=int)
    args = parser.parse_args()
    if args.n is None:
        check()
    elif args.n < 0:
        parser.error("n must be nonnegative")
    else:
        print("d a dimension")
        for (degree, index), value in sorted(kernel(args.n).items()):
            print(degree, index, value)
