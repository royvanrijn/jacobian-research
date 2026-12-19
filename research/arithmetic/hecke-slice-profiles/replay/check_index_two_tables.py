"""Audit three stored tables. This does not construct modular forms."""
from pathlib import Path
import json
import sys
import subprocess

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from check_arithmetic_fingerprints import (annihilator, closure, echelon, find_block,
    combine, quotient_coordinates, inside, kronecker, meet, mul, residual_eigenvalues, socle_of, sub_table)
from check_slice_profiles import slice_rank


def check_separator(M, T, C, J, powers, reduce_C):
    """Check Proposition 12.4 on the named 14351 table, in the odd trace ring."""
    shift = len(M)
    mask = (1 << shift) - 1

    def times_E(x, y):
        # Bits 0,...,3 encode z^i, bits 4,...,7 encode delta z^i.
        out = 0
        for i in range(8):
            for j in range(8):
                if i + j < 8 and i % 4 + j % 4 < 4:
                    out ^= (((x >> i) & (y >> j)) & 1) << (i + j)
        return out

    def multiply(x, y):
        return (mul(M, x & mask, y & mask)
                | (times_E(x >> shift, y >> shift) << shift))

    # Form the graph of the proposed homomorphism in C x E. Include the
    # level operators with the unramified twist and omit T_2 entirely.
    graph = [1 | (1 << shift)]
    for v, op in T.items():
        if v != 2:
            a = reduce_C(op) & 15
            image = a | ((a << 4) if v % 4 == 3 else 0)
            graph.append(op | (image << shift))
    graph = echelon(graph)
    while True:
        enlarged = echelon(graph + [multiply(x, y) for x in graph for y in graph])
        assert len(enlarged) <= len(C)
        if len(enlarged) == len(graph):
            break
        graph = enlarged
    assert len(graph) == len(C) == len(echelon([v & mask for v in graph]))
    assert len(echelon([v >> shift for v in graph])) == 8

    coords = quotient_coordinates([], [v & mask for v in graph])

    def top(x):
        return combine([v >> shift for v in graph], coords(x)) >> 7

    # T_7 agrees with j to first order. Its error dies against Y^3 J.
    preimages = [mul(M, powers[3], x) for x in J]
    pairs = echelon([mul(M, T[7], x) | (top(x) << shift) for x in preimages])
    pure = mul(M, powers[16], powers[3])
    mixed = pure ^ mul(M, powers[3], mul(M, T[7], T[11] ^ mul(M, T[3], T[3])))
    assert len(echelon([pure, mixed])) == len(pairs) == 2
    assert inside(pairs, [pure, mixed | (1 << shift)])
    radical = [1 << i for i in range(1, shift)]
    layer = radical
    for degree in range(1, 21):
        assert inside(layer, [pure]) == (degree <= 19)
        assert inside(layer, [mixed]) == (degree <= 5)
        layer = echelon([mul(M, x, y) for x in layer for y in radical])
    print("PASS 14351: twist image 8, separator 0 1, radical orders 19 5")


def audit(field, ell, mask):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    N, m = field["level"], field["h2"]
    record = json.loads((ROOT / "data" / "named" / f"named_{N}.json").read_text())
    primes = record["primes"]
    block = find_block(record, residual_eigenvalues(field["polynomial"], N, primes))
    M = block["M"]
    op = dict(zip(primes, block["named"]))  # shifted by residual eigenvalues
    T = {p: v ^ e for (p, v), e in zip(op.items(), block["eigen"])}
    p, d = sorted(record["level_primes"], key=lambda x: -(x % 4))
    assert d % 4 == 1 and kronecker(d, ell) == -1 and T[ell] == 1 ^ op[ell]
    # Products with the odd unit give all even words.
    even = closure(M, [mul(M, T[k], T[ell]) if kronecker(d, k) == -1 else T[k]
                       for k in primes if k != d])
    odd = [mul(M, x, T[ell]) for x in even]
    assert len(echelon(even + odd)) == len(M) == 2 * len(even)
    assert inside(even, [op[p], mul(M, T[ell], T[ell])])
    _, coords, B = sub_table(M, even)
    rad = [1 << i for i in range(1, len(B))]
    square = echelon([mul(B, x, y) for x in rad for y in rad])
    u = coords(op[p])
    W = echelon(annihilator(B, square) +
                meet(square, annihilator(B, [mul(B, u, x) for x in rad])))
    assert all(mul(B, x, y) == 0 for x in W for y in W)
    assert len(annihilator(B, square)) == {7223: 8, 13823: 10, 14351: 8}[N]
    assert len(rad) - len(square) == (5 if N == 13823 else 4)
    assert len(socle_of(B)) == 3 and 2 * len(W) == len(B) + 4
    top = 2 * (len(B) - len(W))
    assert slice_rank(B, mask) == top

    # Each generator below dies in the recorded dihedral quotient.
    Y = op[ell]
    powers = [1]
    for _ in range(m):
        powers.append(mul(M, powers[-1], Y))
    rows = {r: (kind, a, g) for r, kind, a, g in field["rows"]}
    assert rows[2][1] == 0
    assert field["two_part"] == [m] and rows[ell][1] and rows[ell][2][0] % 2
    assert all(rows[r] == (2, 0, [m // 2]) for r in (p, d))
    killed = [powers[m], op[p] ^ powers[m // 2], op[d] ^ powers[m // 2]]
    killed.extend(op[r] for r in rows if rows[r][0] == 0 and T[r] == op[r])

    def product(V, W):
        return echelon([mul(M, x, y) for x in V for y in W])

    C = closure(M, [T[r] for r in primes if r != 2 and N % r])
    assert inside(C, killed)
    I = product(C, killed)
    J = echelon(I + product([T[2]], I))
    assert len(I) + m == len(C) and len(J) + 2 * m == len(M)
    extended = product([1 << i for i in range(len(M))], killed)
    assert inside(J, extended) and len(extended) == len(J)
    assert inside(I, [powers[m]])
    # Verify the quotient maps on the full generator lists. Two bits per
    # coefficient encode 1 and a primitive cube root in F4[C_m].
    def term(a, b):
        return (1, 2, 3)[a % 3] << (2 * (b % m))

    def image(r):
        kind, a, g = rows[r]
        if kind == 0:
            return 0
        if kind == 2:
            return term(0, g[0])
        return term(a, g[0]) ^ term(-a, -g[0])

    def times(v, w):
        out = 0
        for i in range(2 * m):
            if (v >> i) & 1:
                for j in range(2 * m):
                    if (w >> j) & 1:
                        out ^= term(i % 2 + j % 2, i // 2 + j // 2)
        return out

    # Check that all odd operators have their required images, by
    # coordinates on powers of Y. Check the quadratic relation separately.
    reduce_C = quotient_coordinates(I, powers[:m])
    assert all(reduce_C(y) == 1 << i for i, y in enumerate(powers[:m]))

    def evaluate(x):
        v = 0
        a = reduce_C(x)
        for i in reversed(range(m)):
            v = times(v, image(ell) ^ 1) ^ ((a >> i) & 1)
        return v

    assert all(inside(C, [T[r]]) and evaluate(T[r]) == image(r) for r in primes if r != 2)
    ordinary = [mul(M, T[2], x) for x in powers[:m]]
    assert len(echelon(J + powers[:m] + ordinary)) == len(M)
    v = quotient_coordinates(J, powers[:m] + ordinary)(mul(M, T[2], T[2]))
    assert v % (1 << m) == 1
    assert evaluate(combine(powers[:m], v >> m)) == image(2)
    # Fricke Tate quotient. Use the full kernel, including its T2 translates.
    fricke = mul(M, T[p], T[d]) ^ 1
    ker = annihilator(M, [fricke])
    im = product([fricke], [1 << i for i in range(len(M))])
    assert len(ker) - len(im) == 2*m and inside(im, product(J, ker))
    assert [len(echelon(im + product([v], ker))) - len(im)
            for v in powers] == [2*(m-i) for i in range(m+1)]
    print("PASS Fricke", N, "rank and defect", len(im), 2*m)

    if N == 13823:
        # x in C goes to T2*x modulo C. Its kernel is the conductor.
        y, b = op[7], T[5]
        p5 = mul(M, y, powers[4])
        basis = powers + [p5, b, mul(M, y, b)]
        lift = lambda v: mul(M, T[2], v)
        reps = list(map(lift, basis))
        assert len(echelon(C + reps)) == len(C) + len(reps) == len(M)
        assert inside(C, [b, lift(mul(M, b, b) ^ powers[4]),
                          lift(mul(M, powers[2], b)), lift(mul(M, p5, y)),
                          lift(fricke ^ p5 ^ mul(M, y, b))])
        assert evaluate(b) == 0
        # The degree-two prime at 5 is the nonprincipal class.
        gp = """K=bnfinit(x^3-x^2+22*x+16,1);
z=select(q->q.f==2,idealprimedec(K,5));
print([K.disc,bnfcertify(K),K.cyc,#z,bnfisprincipal(K,z[1],0)[1]])
"""
        run = subprocess.run(["gp", "-fq"], input=gp, text=True, capture_output=True, check=True)
        assert not run.stderr and json.loads(run.stdout) == [-13823, 1, [2], 1, 1]
        print("PASS 13823 conductor quotient: y^2 b=0, b^2=y^4, Fricke shift=yb+y^5")
    JJ = product(J, J)
    stats = (len(C), len(M), len(I), len(J), len(product(I, I)), len(JJ),
             len(product(J, JJ)), len(product([powers[4]], J)), len(B), len(W), top)
    if N == 14351:
        check_separator(M, T, C, I, powers, reduce_C)
    print(N, *stats)
    return stats


if __name__ == "__main__":
    fields = json.loads((ROOT / "data" / "dihedral_quotient.json").read_text())["fields"]
    for N, ell, mask, expected in (
        (7223, 3, 2, (20, 24, 16, 16, 8, 8, 4, 4, 12, 8, 8)),
        (13823, 7, 8, (44, 52, 40, 44, 30, 32, 24, 16, 26, 15, 22)),
        (14351, 3, 4096, (32, 48, 16, 16, 8, 8, 0, 0, 24, 14, 20)),
    ):
        got = audit(next(f for f in fields if f["level"] == N), ell, mask)
        assert got == expected
