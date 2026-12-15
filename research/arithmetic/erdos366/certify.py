"""Verify the cutoffs, search transcript and last prime witnesses, without third-party packages."""
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path
import sys

def require(test, name):
    if not test:
        raise ArithmeticError(name)

def small_log(x):
    require(1 <= x <= 2, 'log range')
    u = (x - 1) / (x + 1)
    lo = 2 * sum(u**j / j for j in range(1, 81, 2))
    return lo, lo + 2 * u**81 / (81 * (1 - u**2))

def log_iv(n):
    k = n.bit_length() - 1
    a, b = small_log(Q(n, 2**k))
    c, d = small_log(Q(2))
    return a + k*c, b + k*d

def bounds():
    scale = 10**20
    A = 2 - Q(19*scale, 6*isqrt(3*scale**2))
    chi = Q(5, 3) - Q(1+isqrt(5*scale**2//2), scale)
    require(min(A, chi) > 0, 'positivity')
    require(A*Q('2.03')*log_iv(3*10**19)[0] > Q('15.625'), 'cube-full cutoff')
    require(2*chi*log_iv(51*10**18)[0] > log_iv(2345)[1], 'fourth power cutoff')

# Each p divides x^2+1 exactly once.
witnesses = {
    3650401: 6662713730401,
    189750626: 41387713,
    456335045: 104120836647576013,
    1184384449: 489977,
    9863382151: 48643153728332693401,
    1730726404001: 857369,
    1385331749802026: 11353,
    3117419602578001: 438961,
    5964153172084899: 11437,
    72010600134783751: 214561,
    416483346590304049: 13633,
    2805533046066067201: 523969,
    3220013013190122249: 4648489,
}
# Lucas certificates for the larger witnesses. All prime factors of p-1
# here are small enough to certify by trial division.
roots = {6662713730401:17,48643153728332693401:61,104120836647576013:5}

def prime(p):
    require(p >= 2, 'positive prime')
    if p not in roots:
        require(p < 10**9, 'trial division size')
        require(all(p % k for k in range(2, isqrt(p)+1)), 'composite')
        return
    a = roots[p]
    require(pow(a, p-1, p) == 1, 'Lucas power')
    rem = p-1
    for q in range(2, 1001):
        if rem % q:
            continue
        prime(q)
        require(gcd(pow(a, (p-1)//q, p) - 1, p) == 1, 'Lucas order')
        while rem % q == 0:
            rem //= q
    require(rem == 1, 'Lucas factors')

def main():
    bounds()
    transcript = Path(sys.argv[1] if len(sys.argv)>1 else 'expected.txt').read_text().splitlines()
    expected = [
        'cube-full centers > 1: 14056013 survivors 0',
        'small kernels: D 2383095 solutions 290373 powerful pairs of odd parts 63 survivors 13',
        'large kernels: b 1502394 oriented cases 514569812 prefiltered 61905462 powerful other parts 0 survivors 0',
    ] + [f'SURVIVOR Pell fourth power base {x}' for x in witnesses]
    require(sorted(expected) == sorted(transcript), 'unexpected search transcript')
    for x,p in witnesses.items():
        prime(p)
        require(p > 2 and (x*x+1)%p == 0 and (x**4-1)%(p*p) != 0, 'bad witness')
        print(f'x = {x}, simple prime = {p}')
    print('Both cutoffs, transcript counts and all 13 prime witnesses verified.')

if __name__ == '__main__':
    main()
