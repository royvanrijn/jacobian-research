"""Exact odd Collatz trajectory and density checks. Standard library only."""
import argparse
from fractions import Fraction
from math import comb


def v2(n):
    return (n & -n).bit_length()-1


def step(n):
    y = 3*n+1
    return y >> v2(y)


def peak(n):
    m = (n+1)//2
    k = v2(m)
    return 3**k * (m >> k), k


def height(n, length):
    p, k = peak(n)
    product = p
    for _ in range(length-1):
        p, _ = peak(step(2*p-1))
        product *= p
    return product**2+k-1


def bounds(length):
    """Truncate the total number of rises, bound omitted probability by mass."""
    cutoff = 4*length+100
    cdf = [Fraction(0)]
    for s in range(cutoff+1):
        prob = Fraction(comb(length+s-1, s), 2**(length+s))
        cdf.append(cdf[-1]+prob)
    lower = Fraction(0)
    for t in range(cutoff+1):
        upper_s = (3**(length+t)).bit_length()-1-2*length-t
        assert upper_s <= cutoff
        if upper_s >= 0:
            lower += (cdf[t+1]-cdf[t])*cdf[upper_s+1]/2
    return lower, lower+(1-cdf[-1])/2


def check():
    if not __debug__:
        raise SystemExit("Enable assertions for the checks.")
    for path in ([95, 143, 215, 323], [17, 13, 5],
                 [143, 215, 323, 485, 91], [7, 11]):
        assert list(map(step, path[:-1])) == path[1:]
    assert (95, 323, 143, 91) == (19*5, 19*17, 13*11, 13*7)
    for n in range(1, 20001, 2):
        p, k = peak(n)
        assert k == 0 or height(step(n), 3) == height(n, 3)-1
        assert (height(n, 1) == 0) == (n == 1)
        if k == 0:
            a = v2(3*n+1)
            q, b = peak(step(n))
            assert 2**(a+b)*q == 3**b*(3*p+2**(a-1)-1)
    for length in (1, 2, 5, 10, 25, 50, 100):
        lo, hi = bounds(length)
        assert 0 < lo < hi < Fraction(1, 2)
        assert hi-lo < Fraction(1, 10**20)
        print(f"L={length:3}   non-descent density ~ {float(lo):.12g}")
    assert bounds(100)[1] < Fraction(1, 10**6)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("start", type=int, nargs="?")
    parser.add_argument("--length", type=int, default=1)
    parser.add_argument("--steps", type=int, default=30)
    args = parser.parse_args()
    if args.start is None:
        check()
    else:
        n = args.start
        if n <= 0 or n % 2 == 0 or args.length <= 0 or args.steps < 0:
            parser.error("Use a positive odd start, positive length, nonnegative steps.")
        print("n   peak-code   rises-left   height")
        for _ in range(args.steps+1):
            print(n, *peak(n), height(n, args.length))
            if n == 1:
                break
            n = step(n)
