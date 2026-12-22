#!/usr/bin/env python3
"""Individual 431 prime twists. Sage, PARI/GP and a C++17 compiler.

Regenerate the Brandt line and the ternary lattices, then compute the
normalised coefficient at each admissible prime up to 500000. Compare
the first bit with the Cassels pairing in PARI, independently of BSD.
Usage: sage -python check_prime_spin.py [--jobs 4] [--table]
"""
import argparse
from math import gcd, isqrt
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

from sage.all import ZZ, QQ, EllipticCurve, diagonal_matrix, identity_matrix, matrix, pari
from check_prime_pairing import BASE
from check_raised_brandt import lattices
from check_selmer_line import gp


def ternary(basis, p):
    # Rows of basis/p are twice elements of the left order.
    m = basis[:, 1:].hermite_form(include_zero_rows=False)
    g = m * diagonal_matrix(ZZ, [1, 431, 431]) * m.transpose()
    g = (g / p**2).change_ring(ZZ)
    assert g.det() == 4 * 431**2
    t = matrix(ZZ, pari(g).qflllgram()).transpose()
    assert abs(t.det()) == 1
    return t * g * t.transpose()


def forms():
    grams, weights, orders = {}, {}, {}
    for row in lattices():
        i, j, p, q, *z = map(int, row.split())
        gram = matrix(ZZ, 4, z[:16])
        if i == j:
            weights[i] = ZZ(pari(gram).qfminim(2)[0]) // 2
            orders[i] = ternary(matrix(ZZ, 4, z[16:]), p)
        grams[i, j] = grams[j, i] = gram
    E = EllipticCurve([1, -1, 1, -9, -8])
    space = QQ**37
    for ell, dim in [(2, 2), (3, 1)]:
        def entry(i, j):
            g = pari(grams[i, j])
            reps = ZZ(g.qfminim(2*ell)[0] - g.qfminim(2*ell-2)[0])
            assert reps % (2*weights[j]) == 0
            return reps // (2*weights[j])

        T = matrix(ZZ, 37, 37, entry)
        assert all(sum(x) == ell+1 for x in T.rows())
        space = space.intersection((T - E.ap(ell)*identity_matrix(37)).right_kernel())
        assert space.dimension() == dim
    v = space.basis()[0]
    v *= v.denominator()
    assert v[1] == 3 and sum(v[i]/weights[i] for i in range(37)) == 0
    data = []
    for i, t in enumerate(v):
        assert t % weights[i] == 0
        if not t:
            continue
        a, b, c, _, d, e, _, _, f = orders[i].list()
        minors = [a*d-b*b, a*e-b*c, a*f-c*c]
        assert all(m % 431 == 0 for m in minors)
        data.append([ZZ(t/weights[i]), a, b, c, *(m//431 for m in minors)])
    return data


def population():
    out = gp(BASE + r"""
{
forprime(p=3,500000,
  if(admissible(p),
    my(T=curve(p),red=ellglobalred(T));
    require(red[3]==4&&T.disc==-431*(17447*p)^6,"local constants");
    my(rk=ellrank(T)[3]);
    require(rk==0||rk==2,"first pairing");
    print(p," ",rk/2)
  )
)
}
""")
    return dict(tuple(map(int, row.split())) for row in out.splitlines())


def coefficients(primes, jobs):
    data = forms()
    text = str(len(data)) + "\n" + "".join(" ".join(map(str, v))+"\n" for v in data)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "theta"
        src = Path(__file__).with_name("prime_spin_theta.cpp")
        subprocess.run(["g++", "-O3", "-std=c++17", str(src), "-o", str(exe)], check=True)

        def batch(values):
            raw = subprocess.check_output([exe], text=True,
                                          input=text+"\n".join(map(str, values))+"\n")
            rows = [tuple(map(int, row.split())) for row in raw.splitlines()]
            assert [n for n, _ in rows] == values
            return dict(rows)

        # The small discriminants fix the sign and check the counting convention.
        small = batch([15, 23, 55, 119, 17447])
        assert small == {15: 1, 23: -1, 55: -1, 119: -2, 17447: 0}
        targets = [17447*p for p in primes]
        ans = {}
        with ThreadPoolExecutor(jobs) as pool:
            for block in pool.map(batch, [targets[i::jobs] for i in range(jobs)]):
                ans.update(block)
    return {p: ans[17447*p] for p in primes}


def class_number(n):
    """Primitive reduced forms [a,b,c] of discriminant -n."""
    count = 0
    for b in range(n%2, isqrt(n//3)+1, 2):
        m, rem = divmod(n + b*b, 4)
        assert not rem
        for a in ZZ(m).divisors():
            if a*a > m:
                break
            c = m//a
            if a >= b and gcd(int(a), b, int(c)) == 1:
                count += 1 if b == 0 or a == b or a == c else 2
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--table", action="store_true")
    args = parser.parse_args()
    primes = population()
    assert len(primes) == 223 and sum(primes.values()) == 100
    c = coefficients(list(primes), args.jobs)
    assert [c[p] for p in (15193, 19417, 331217)] == [0, 120, 0]
    hist = Counter()
    for p, bit in primes.items():
        a = c[p]
        assert a % 4 == 0 and a // 4 % 2 == bit
        val = (a & -a).bit_length()-1 if a else "zero"
        hist[val] += 1
        if args.table:
            print(p, bit, a, val)
    assert hist == {2: 100, 3: 62, 4: 26, 5: 14, 6: 11, 7: 3, "zero": 7}
    assert [c[p] for p in (5393, 6217, 11497)] == [8, 16, -128]
    assert [class_number(4*p) for p in (15193, 19417)] == [68, 68]
    assert [class_number(17447*p) for p in (27457, 60737)] == [21864, 21864]
    assert [c[p] for p in (27457, 60737)] == [0, -8]
    print("223 eligible primes, 123 with first bit zero")
    print("coefficient valuations", dict(hist))
    print("valuation 3 on 62/123 survivors. Higher interpretation requires BSD.")


if __name__ == "__main__":
    main()
