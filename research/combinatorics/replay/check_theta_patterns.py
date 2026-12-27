"""Finite controls for THETA_PATTERNS.md. Run from the root with sage -python."""
from collections import Counter
from itertools import permutations, product

from sage.all import ZZ
from check_theta_graph import cubic_graph, direct_counts


def classes():
    # The three nonzero vectors are 1, 2, 3 with addition by xor.
    gl = [(0, *p) for p in permutations((1, 2, 3))]
    transpositions = [s for s in gl if sum(s[i] == i for i in range(1, 4)) == 1]
    assert len(transpositions) == 3
    for b in range(5):
        orbits = {}
        for s in transpositions:
            image = {j ^ s[j] for j in range(4)}
            assert len(image) == 2
            for v in product(range(4), repeat=b):
                bits = tuple(int(j not in image) for j in v)
                orbits.setdefault(bits, set()).add((s, v))
        assert len(orbits) == 2**b
        for bits, elements in orbits.items():
            s, v = next(iter(elements))
            orbit = set()
            for u in gl:
                t = tuple(u[s[u.index(j)]] for j in range(4))
                translates = {j ^ t[j] for j in range(4)}
                for w in product(translates, repeat=b):
                    orbit.add((t, tuple(u[j] ^ k for j, k in zip(v, w))))
            assert orbit == elements and len(elements) == 3 * 2**b
    print("Transposition classes in the abstract semidirect products, b = 0,...,4")


def local_tests():
    residues = [a for a in range(431) if ZZ(a).kronecker(431) == -1]
    assert len(residues) == 215 and 7 in residues
    pairs = Counter((x+y) % 431 for x in residues for y in residues)
    assert pairs[0] == 0
    assert all(pairs[a] == (430+2*ZZ(a).kronecker(431))//4 for a in range(1, 431))
    assert all(sum(pairs[(n-z) % 431] for z in residues) >= 214*107 for n in range(431))
    for p in (3, 5, 7, 11, 13):
        for t in range(2, 16):
            count = sum(all((a+i*d) % p for i in range(t))
                        for a, d in product(range(p), repeat=2))
            assert count == (p-1)*(1+p-min(t, p))
    print("Progression unit factors and all ternary targets modulo 431")


def patterns():
    data = (13, 73)
    checks = (89, 37, 17)
    ap = (77587, 82759, 87931, 93103)
    box = (7, 31, 43, 67)
    assert [p-ap[0] for p in ap] == [5172*i for i in range(4)]
    assert all(p % 1724 == 7 for p in ap)
    assert box[0]+box[3] == box[1]+box[2]
    primes = data + checks + ap + box
    assert len(set(primes)) == len(primes)
    assert all(ZZ(p).is_prime() and ZZ(p).kronecker(431) == -1 for p in primes)
    assert all(p % 4 == 1 for p in data + checks)
    assert all(q % 4 == 3 for q in ap + box)
    graph = cubic_graph(primes)
    assert graph[0, 1] == 0
    assert [(int(graph[0, i]), int(graph[1, i])) for i in range(2, 5)] == [
        (0, 1), (1, 0), (1, 1)]
    mult = [13*73*r for r in checks]
    counts = direct_counts([m*q for q in ap + box for m in mult])
    words = []
    for q in ap + box:
        values = [counts[m*q] for m in mult]
        assert all(c % 4 == 0 for c in values)
        word = "".join(str(c//4 % 2) for c in values)
        i = primes.index(q)
        x, y = int(graph[0, i]), int(graph[1, i])
        assert word == f"{x}{y}{x^y}"
        words.append(word)
        print(q, values, word)
    assert words[:4] == ["110", "011", "000", "101"]
    assert words[4:] == ["000", "110", "101", "110"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    classes()
    local_tests()
    patterns()
