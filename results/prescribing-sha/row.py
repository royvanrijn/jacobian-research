"""Enumerate the complete 13,137,181 row with q <= 200000. Run with sage -python."""
from collections import Counter
import hashlib
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from math import prod
from pathlib import Path
import subprocess
import tempfile

from sage.all import ZZ, prime_range

ROOT = Path(__file__).resolve().parent
from verify import forms

TRIPLE = (13, 137, 181)
BOUND = 200000


def check_comparisons():
    # Mod out the known radical Delta S. Coordinates are r,s,X',Y'.
    # The orthogonal lifts X',Y' pair trivially with r,s. Try all
    # alternating forms with this property and every shift of the lifts.
    checks = Counter()
    for j in (0,1):
        for bit in (0,1):
            def form(v,w):
                return (j*((v & 1)*(w >> 1) ^ (v >> 1)*(w & 1))
                        ^ bit*((v >> 2)*(w >> 3) ^ (v >> 3)*(w >> 2))) & 1
            for x in range(4,8):
                for y in range(8,12):
                    zero = (form(x,1), form(y,1)) == (0,0)
                    correct = form(x,y) == bit
                    checks[zero,correct] += 1
                    assert not zero or correct
    assert checks[True,True] == 40 and checks[False,False] == 12
    print("64 lift and form cases,", checks[True,True], "passed the two-entry test")


def count_all():
    primes = [int(q) for q in prime_range(BOUND+1) if q % 4 == 3 and ZZ(q).kronecker(431) == -1]
    grams = forms()
    header = [str(len(grams)), *(' '.join(map(str, row)) for row in grams)]
    counter = ROOT/'prime_spin_theta.cpp'
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'theta'
        subprocess.run(['g++','-O3','-std=c++17',counter,'-o',exe],check=True)

        def batch(targets):
            assert all(0 < n <= 10**12 for n in targets)
            out = subprocess.check_output([exe], text=True, input='\n'.join(header+list(map(str, targets)))+'\n')
            values = dict(tuple(map(int, row.split())) for row in out.splitlines())
            assert set(values) == set(targets)
            return values

        def run(targets):
            with ThreadPoolExecutor(max_workers=8) as pool:
                return {n:c for r in pool.map(batch,[targets[i::8] for i in range(8)]) for n,c in r.items()}

        old = [3*x*y for x,y in combinations(TRIPLE,2)]
        values = run(old+[p*q for p in TRIPLE for q in primes])
        assert all(values[n] % 4 == 0 for n in old)
        assert all(c % 2 == 0 for c in values.values())
        row = [q for q in primes if [values[p*q] % 4 for p in TRIPLE] == [0,0,2]]
        print('eligible',len(primes),'row',len(row),'pair tests',len(values),flush=True)
        # Independently pin the two other fixed primes in the same class at q=367.
        for p, expected in [(73, 88), (181, 8), (193, 152)]:
            triple = (13, 137, p)
            tests = [3*x*y for x,y in combinations(triple,2)]
            other = batch(tests+[367*x for x in triple]+[367*prod(triple)])
            assert all(ZZ(x).is_prime(proof=True) and x % 4 == 1 and ZZ(x).kronecker(431) == -1
                       for x in triple)
            assert all(other[n] % 4 == 0 for n in tests)
            assert [other[367*x] % 4 for x in triple] == [0,0,2]
            assert other[367*prod(triple)] == expected
        data = []
        for low in range(0, BOUND, 25000):
            sample = [q for q in row if low < q <= low+25000]
            counts = run([prod(TRIPLE)*q for q in sample])
            for q in sample:
                c = counts[prod(TRIPLE)*q]
                assert c % 8 == 0
                data.append((q,c,(c&-c).bit_length()-3 if c else 'inf'))
            print('through',low+25000,len(data),flush=True)
        return data


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_comparisons()
    data = count_all()
    raw = ''.join(f'{q} {c} {r}\n' for q,c,r in data)
    assert hashlib.sha256(raw.encode()).hexdigest() == '4efc1df4cc7bd55c5f4e02f962f951c3a164e32998398c6b90f816d4feb0ca5e'
    pair_data = ''.join(f'{q} {int(r == 1)}\n' for q,c,r in data)
    print("first-pairing digest", hashlib.sha256(pair_data.encode()).hexdigest())
    assert hashlib.sha256(pair_data.encode()).hexdigest() == '121780e8805e4b4b557fbbad651bb1dcac2a72ba315597e98e5b72499b98a65d'
    assert len(data) == 567
    assert Counter(r for q,c,r in data) == {1:279,2:160,3:67,4:29,5:14,6:2,'inf':16}
    assert [(q,c) for q,c,r in data if r == 6] == [(10771,-256),(102811,768)]
    for cutoff in [10000,50000,100000,BOUND]:
        block = [r for q,c,r in data if q <= cutoff]
        print(cutoff, len(block), Counter(block))
    print("All 567 coefficients and the three comparison triples verified.")
