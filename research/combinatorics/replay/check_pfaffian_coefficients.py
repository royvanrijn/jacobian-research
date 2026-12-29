"""Small arithmetic example for THETA_PFAFFIAN_CODES.md. Run with sage -python."""
from itertools import combinations
from math import prod
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'unpublished/universal-binary-codes'))
from verify import forms
from sage.all import ZZ

BASE = (113, 13, 17, 37)
# The low bit marks the edge to 113. The last three bits go to the triangle.
HELPERS = (137, 257, 101, 601, 857, 89)
MASKS = (0, 7, 3, 4, 1, 6)
PROBE = 281
FRESH = (487, 47, 43, 31, 71, 587, 67, 83, 2663, 127, 103, 2143, 7, 571, 107, 1759)
SAMPLE = (7, 31, 43, 67)


def counts(targets):
    grams = forms()
    counter = ROOT / 'research/arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp'
    lines = [str(len(grams)), *(' '.join(map(str, row)) for row in grams)]
    assert min(targets) > 0 and max(targets) <= 10**12
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'theta'
        subprocess.run(['g++', '-O3', '-std=c++17', counter, '-o', exe], check=True)
        out = subprocess.check_output([exe], text=True,
                                      input='\n'.join(lines + list(map(str, targets))) + '\n')
    values = dict(tuple(map(int, row.split())) for row in out.splitlines())
    assert set(values) == targets
    return values


def run():
    fixed = BASE + HELPERS + (PROBE,)
    assert len(set(fixed + FRESH)) == 27
    for p in fixed + FRESH:
        assert ZZ(p).is_prime(proof=True) and ZZ(p).kronecker(431) == -1
        assert p % 4 == (1 if p in fixed else 3)
    pairs = {3*a*b for a, b in combinations(fixed, 2)}
    pairs.update(a*q for a in BASE for q in FRESH)
    readings = [(113, h, *suffix) for h in HELPERS
                for suffix in [(13,), (17,), (37,), (13, 17, 37)]]
    large = {q*prod(t) for q in SAMPLE for t in readings}
    assert len(large) == 96 and len(pairs) == 119
    values = counts(pairs | large)

    def bit(t):
        scale = 1 << (len(t)//2)
        n = prod(t)
        c = values[n if n % 4 == 3 else 3*n]
        assert c % scale == 0
        return (c // scale) % 2

    for a, b in combinations(BASE, 2):
        assert bit((a, b)) == int(a != 113)
    for h, mask in zip(HELPERS + (PROBE,), tuple(1+2*x for x in MASKS) + (14,)):
        assert sum(bit((h, a)) << j for j, a in enumerate(BASE)) == mask
    words = set()
    for x, q in enumerate(FRESH):
        assert sum(bit((a, q)) << j for j, a in enumerate(BASE)) == x
        word = [None]*8
        occ = []
        for mask in MASKS:
            row = []
            for j, tag in enumerate((1, 2, 4, 7)):
                side = (mask & tag).bit_count() % 2
                y = ((tag & (x >> 1)).bit_count() + side*(x & 1)) % 2
                pos = 2*j+side
                assert word[pos] in (None, y)
                word[pos] = y
                row.append(y)
            assert sum(row) % 2 == 0
            occ.extend(row)
        assert None not in word and sum(occ) == 3*sum(word)
        words.add(tuple(word))
        if q in SAMPLE:
            direct = [bit((*t, q)) for t in readings]
            assert direct == occ
            print(q, ''.join(map(str, word)), ''.join(map(str, direct)))
    assert len(words) == 16 and min(sum(w) for w in words if any(w)) == 4
    print(len(pairs), "pairs,", len(large), "direct readings, largest index", max(large))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run()
