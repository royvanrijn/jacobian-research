"""Replay the numerical construction with Python 3.12 and PARI/GP 2.15.4.

Run python3 verify.py for the full check. --binary skips all arithmetic.
No external tables are used. Bits and sites are numbered from zero in Python.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import reduce
from itertools import combinations
from math import comb, prod
from operator import xor
from pathlib import Path
import re
import subprocess

P = (193, 257, 281, 313, 1049, 1721, 4057, 4561, 5021, 5737, 6961, 7129)
L = range(12)
PAIRS = list(combinations(L, 2))
TRIPLES = list(combinations(L, 3))
ALL = (1 << 12) - 1


def prime(n):
    return n >= 2 and all(n % d for d in range(2, int(n**0.5) + 1))


Q = [1] + [-p for p in range(3, 2804, 4)
           if p != 431 and prime(p) and all((x**3-x-8) % p for x in range(p))]
assert len(Q) == 74 and Q[-1] == -2803
Q = Q[:65] + [Q[66], Q[73]]


def certificate():
    a, b = Path(__file__).with_name("certificate.txt").read_text().strip().split("\n\n")
    rows = [int(x, 16) for x in a.split()]
    probes = list(map(int, b.split()))
    assert len(rows) == 67 and all(0 <= v < 1 << 66 for v in rows)
    assert len(probes) == 220 and all(0 <= p <= 48 for p in probes)
    return rows, probes


def gp_batch(batch):
    # No rank lower bound or rational point search output is used.
    program = """E=ellinit([1,-1,1,-9,-8]);setrand(1);
if(!polisirreducible(elldivpol(E,2)),error("torsion"));
"""
    for d, dim, s in batch:
        program += (f'v=ellrank(elltwist(E,{d}));'
                    f'if(v[2]+v[3]!={dim}||v[3]!={s},error("twist {d}"));'
                    f'print({d})\n')
    p = subprocess.run(["gp", "-fq", "-s", "256M"], input=program,
                       text=True, capture_output=True, check=True)
    if p.stderr:
        raise RuntimeError(p.stderr)
    assert list(map(int, p.stdout.split())) == [d for d, _, _ in batch]


def replay(rows, probes, jobs):
    assert all(prime(p) and p % 4 == 1 and pow(p, 215, 431) == 430 for p in P)
    assert len(set(P)) == 12 and len(set(Q)) == 67
    tasks = [(q*P[i]*P[j], 2, 2*((row >> b) & 1))
             for q, row in zip(Q, rows, strict=True)
             for b, (i, j) in enumerate(PAIRS)]
    tasks += [(Q[s]*prod(P[i] for i in triple), 3, 0)
              for s, triple in zip(probes, TRIPLES, strict=True)]
    assert len(set(d for d, _, _ in tasks)) == 4642
    with ThreadPoolExecutor(jobs) as executor:
        list(executor.map(gp_batch, [tasks[i:i+40] for i in range(0, len(tasks), 40)]))
    print("4422 pair and 220 triple descents passed")


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length()-1
        x ^= b


def linear(rows, x):
    return reduce(xor, (rows[i] for i in bits(x)), 0)


def eliminate(rows):
    pivots = {}
    for i, v in enumerate(rows):
        mask = 1 << i
        while v:
            b = v.bit_length()-1
            if b not in pivots:
                pivots[b] = (v, mask)
                break
            a, z = pivots[b]
            v, mask = v ^ a, mask ^ z
    return pivots


def calibration(rows, probes):
    changes = [r ^ rows[0] for r in rows[1:]]
    pivots = eliminate(changes)
    assert len(pivots) == 66
    # Insertion of k changes the ij bit by the pair reading at a
    # vanishing triple. The order of i and j below is fixed by PAIRS.
    offsets = [0]*66
    for triple, s in zip(TRIPLES, probes, strict=True):
        for i, j in combinations(triple, 2):
            k = sum(triple)-i-j
            b = PAIRS.index((i, j))
            if rows[s] >> b & 1:
                offsets[b] |= 1 << k

    def solve(u, target):
        v = target ^ rows[0]
        for b, (i, j) in enumerate(PAIRS):
            selected = u if u >> i & 1 else ALL ^ u
            v ^= ((offsets[b] & selected).bit_count() % 2) << b
        mask = 0
        while v:
            a, z = pivots[v.bit_length()-1]
            v, mask = v ^ a, mask ^ z
        return mask

    def form(u, mask):
        result = [0]*12
        pair = rows[0] ^ linear(changes, mask)
        for side in (u, ALL ^ u):
            for i, j in combinations(bits(side), 2):
                b = PAIRS.index((i, j))
                if ((pair >> b) + (side & offsets[b]).bit_count()) % 2:
                    result[i] |= 1 << j
                    result[j] |= 1 << i
        return result

    return solve, form


def controls(form):
    # Additional twists with several insertions and signed factors.
    cases = [(15, 3), (0x7f0, 9), (0x333, 38), (0xccc, 117), (63, 3)]
    batch = []
    for u, mask in cases:
        d = prod(P[i] for i in bits(u))*prod(Q[i+1] for i in bits(mask))
        mat = form(u, mask)
        batch.append((d, u.bit_count(), len(eliminate(mat[i] for i in bits(u)))))
    gp_batch(batch)
    print("Five composite controls passed")


def css(name, size, basis, columns):
    # Identity columns first. Remaining columns are encoded low bit first.
    r = basis.bit_count()
    assert basis == (1 << r)-1 and len(columns) == size-r
    h = [sum(1 << (r+j) for j, col in enumerate(columns) if col >> i & 1)
         for i in range(r)] + columns + [0]*(12-size)
    groups = [1 << i for i in range(size)]
    groups[0] |= ALL ^ ((1 << size)-1)
    return name, size, basis, groups, h, h[:size], 2


def examples():
    # Hub 0 and rim 1 through 5.
    g = [62] + [1 | (1 << (1+(i-1) % 5)) | (1 << (1+(i+1) % 5)) for i in range(5)]
    yield "Five", 6, 63, [65 << i for i in range(6)], [v << 6 for v in g]+g, g, 4
    yield css("Steane", 8, 15, [14, 13, 11, 7])
    # Permute the coordinate order so that the parity column is first
    # in the physical interpretation, keeping the three pivots fixed.
    name, n, basis, groups, h, _, scale = css("Shor", 10, 7, [7, 1, 1, 2, 2, 4, 4])
    order = [3, 0, 1, 2, 4, 5, 6, 7, 8, 9]
    g = [sum(((h[i] >> j) & 1) << t for t, j in enumerate(order)) for i in order]
    groups = [1 << i for i in order]
    groups[0] |= 3072
    yield name, n, basis, groups, h, g, scale


def printed_masks():
    tex = Path(__file__).with_name("main.tex").read_text()
    table = tex.split(r"\label{tab:masks}")[1].split(r"\end{table}")[0]
    cells = [line.rstrip("\\").split("&") for line in table.splitlines()
             if re.match(r"^\d+&", line)]
    assert [row[0] for row in cells] == list(map(str, range(11)))
    masks = []
    for column, length in zip(list(zip(*cells, strict=True))[1:], (7, 9, 11), strict=True):
        assert all(not item.strip() for item in column[length:])
        masks.append([int(re.fullmatch(r"\\texttt\{([0-9a-f]{17})\}", item)[1], 16)
                      for item in column[:length]])
    return masks


def example(data, solve, form, printed):
    name, n, basis, groups, h, graph, scale = data
    target = sum(((h[i] >> j) & 1) << b for b, (i, j) in enumerate(PAIRS))
    constant = solve(basis, target)
    toggles = [solve(basis ^ g, target) ^ constant for g in groups]
    assert printed == [constant]+toggles
    assert reduce(xor, toggles) == 0
    print(name, "constant then toggles", *(f"{v:017x}" for v in [constant]+toggles))
    sites = range(1 << n)
    mult = []
    for x in sites:
        y = linear(groups, x)
        u = basis ^ y
        mask = constant ^ linear(toggles, x)
        assert mask == solve(u, target) == solve(ALL ^ u, target)
        actual = form(u, mask)
        assert actual == [h[i] & (ALL ^ y if y >> i & 1 else y) for i in L]
        mult.append(len(eliminate(actual)))
        assert mult[x] == scale * len(eliminate(graph[i] & ~x for i in bits(x)))
    assert mult[1] == scale and mult[0] == 0
    # Project Choi stabilizers to physical labels. Check all physical
    # supports against the inverse subset transform of the multiplicities.
    exact = [0]*(1 << (n-1))
    for x in sites:
        z = linear(graph, x)
        if (x | z) & 1:
            exact[(x | z) >> 1] += 1
    counts, leakage = [], Counter()
    for t in range(1 << (n-1)):
        d = (mult[1] + mult[2*t] - mult[2*t+1]) // scale
        leakage[t.bit_count(), d] += 1
        counts.append((1 << (t.bit_count()-mult[2*t]//scale))*((1 << d)-1))
    for i in range(n-1):
        for t in range(len(counts)):
            if t >> i & 1:
                counts[t] -= counts[t ^ (1 << i)]
    assert counts == exact
    weights = [sum(c for t, c in enumerate(counts) if t.bit_count() == w) for w in range(n)]
    assert sum(weights) == 3 << (n-2) and weights[:3] == [0]*3 and weights[3] > 0
    assert weights[3::2] == {"Five": [30, 18], "Steane": [21, 126, 45],
                             "Shor": [39, 207, 333, 189]}[name]
    if name == "Five":
        assert all(m == 4*min(x.bit_count(), n-x.bit_count()) for x, m in enumerate(mult))
    print("weights", weights, "erasures", sorted(leakage.items()))


def check_cycle():
    primes = (13, 241, 269, 401, 853)
    assert all(prime(p) and p % 4 == 1 and pow(p, 215, 431) == 430 for p in primes)
    assert Q[1] == -3
    ranks = (0, 2, 0, 2, 0, 2, 2, 2, 0, 0)
    gp_batch([(-3*p*q, 2, s) for (p, q), s in
              zip(combinations(primes, 2), ranks, strict=True)])
    edges = [ij for ij, s in zip(combinations(range(1, 6), 2), ranks, strict=True) if s]
    assert edges == [(1, 3), (1, 5), (2, 4), (2, 5), (3, 4)]
    print("Ten q=3 pair descents passed")


def graph_codes():
    # Physical sites first. Fix both G and J when testing the shell means.
    accepted = patterns = 0
    for size in range(2, 6):
        pairs = list(combinations(range(size), 2))
        for k in range(1, size//2+1):
            n = size-k
            physical = (1 << n)-1
            reference = ((1 << size)-1) ^ physical
            words = range(1 << n)
            totals, counts = Counter(), Counter()
            distances = {}
            for mask in range(1 << len(pairs)):
                graph = [0]*size
                for bit in bits(mask):
                    i, j = pairs[bit]
                    graph[i] |= 1 << j
                    graph[j] |= 1 << i
                block = tuple(graph[n:])
                g = [row & physical for row in block]
                if len(eliminate(g)) < k:
                    continue
                accepted += 1
                counts[block] += 1
                dc = min(linear(g, y).bit_count() for y in range(1, 1 << k))
                distances[block] = dc
                stabilizer = {(x, linear(graph, x)) for x in words
                              if not linear(graph, x) & reference}
                assert len(stabilizer) == 1 << (n-k)
                commuting = {(a, b) for a in words for b in words if a or b
                             if all(((a & y).bit_count() + (b & x).bit_count()) % 2 == 0
                                    for x, y in stabilizer)}
                logical = commuting - stabilizer
                distance = min((a | b).bit_count() for a, b in logical)
                assert distance <= dc
                for j in range(1, dc):
                    totals[block, j] += sum((a | b).bit_count() == j for a, b in commuting)

                def mult(x):
                    return 4*len(eliminate(graph[i] & ~x for i in bits(x)))

                for t in words:
                    patterns += 1
                    fail = any((a | b) & ~t == 0 for a, b in logical)
                    assert fail == (mult(reference)+mult(t) != mult(reference | t))
                    assert not fail or t.bit_count() >= distance
            for block, count in counts.items():
                assert count == 1 << comb(n, 2)
                for j in range(1, distances[block]):
                    assert totals[block, j] * (1 << (n-k)) == count*comb(n, j)*(3**j-1)
    print("Full-rank graph cases", accepted, "erasure patterns", patterns)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", action="store_true")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    rows, probes = certificate()
    if not args.binary:
        replay(rows, probes, args.jobs)
    solve, form = calibration(rows, probes)
    if not args.binary:
        controls(form)
        check_cycle()
    graph_codes()
    for data, printed in zip(examples(), printed_masks(), strict=True):
        example(data, solve, form, printed)
