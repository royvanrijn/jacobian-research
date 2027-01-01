"""Ternary coefficient obstructions. Run with sage -python, assertions on."""
from math import gcd, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from sage.all import EllipticCurve, GF, QQ, ZZ, kronecker, matrix, pari


if not __debug__:
    raise RuntimeError("Enable assertions.")

# The two rows followed by the three columns of the pencil test.
pencil = (67, 103, 757, 1321, 1609)
four = (97, 103, 643, 709)
generators = {67: 2, 97: 5, 103: 5, 643: 11, 709: 2, 757: 2, 1321: 13, 1609: 7}
assert set(generators) == set(pencil) | set(four)
curve = EllipticCurve([0, -1, 1, -10, -20])
weights = {}
for p, g in generators.items():
    assert ZZ(p).is_prime() and p % 3 == 1
    group = curve.change_ring(GF(p)).abelian_group().invariants()
    assert sum(d % 3 == 0 for d in group) == 1
    w = [0] * p
    x = 1
    for j in range(p - 1):
        assert j == 0 or x != 1
        w[x] = j % 3
        x = (x * g) % p
    assert x == 1
    assert all(w[a] == w[-a] for a in range(p))
    if p in pencil:
        assert w[3] == 0 and w[11] != 0
    weights[p] = w

# Ordered pairs, Kurihara residue and the two signed theta coefficients.
tests = (
    (67, 757, 2, 0, 7), (67, 1321, 2, 21, 13), (67, 1609, 1, 2, 3),
    (103, 757, 0, 12, -13), (103, 1321, 1, -2, -1), (103, 1609, 2, 8, -1),
    (103, 97, 1, 4, -5), (103, 709, 2, -16, 1),
    (643, 97, 1, -19, 0), (643, 709, 2, -13, 2),
)
assert [(p, r) for p, r, *_ in tests] == [
    (i, j) for rows, cols in [(pencil[:2], pencil[2:]), ((103, 643), (97, 709))]
    for i in rows for j in cols
]

# qfrep counts opposite vectors once for positive norms.
forms = (
    [[4, 2, 0], [2, 12, 0], [0, 0, 11]],
    [[3, 2, 1], [2, 16, 8], [1, 8, 15]],
    [[4, 0, -2], [0, 27, 0], [-2, 0, 28]],
    [[7, 2, 1], [2, 16, 8], [1, 8, 31]],
)
indices = {p * r for p, r, *_ in tests} | {3, 4, 7, 11, 12, 15, 16, 19, 20}
counts = []
for rows, level in zip(forms, (44, 44, 108, 108)):
    m = matrix(ZZ, rows)
    assert m == m.transpose() and m.is_positive_definite()
    assert m.det() == (level // 2)**2
    dual = (level // 2) * m.inverse()
    assert dual.denominator() == 1 and all(x % 2 == 0 for x in dual.diagonal())
    v = pari(m).qfrep(max(indices))
    counts.append({n: int(v[n - 1]) for n in indices})
c11, c27 = [{n: a[n] - b[n] for n in indices}
            for a, b in (counts[:2], counts[2:])]
assert [c11[n] for n in (3, 4, 11, 12, 15, 16, 20)] == [-1, 1, 1, 1, -1, -2, -1]
assert [c27[n] for n in (4, 7, 19)] == [1, -1, -1]

# Plus symbols and convergent edges as in check_odd_symbols.py.
symbol = curve.modular_symbol(+1, implementation="sage")
assert symbol(0) == 1 / QQ(5)
k = GF(3)
edge = [-symbol(0)] + [symbol(1 / QQ(i)) - symbol(0) for i in range(1, 11)]
table = [[int(k(edge[y * pow(x, -1, 11) % 11] if x else symbol(0)))
          for y in range(11)] for x in range(11)]
assert table[0][1] == 2 and table[1] == [1, 0, 2, 1, 2, 1, 1, 2, 1, 2, 0]


def manin(a, n):
    x, y, value = 0, 1, table[0][1]
    while a:
        q, a, n = n // a, n % a, a
        x, y = y, (x + q * y) % 11
        value += table[x][y]
    return value % 3


def delta(p, r):
    n = p * r
    u, v = weights[p], weights[r]
    return 2 * sum(u[a % p] * v[a % r] * manin(a, n)
                   for a in range(1, n // 2 + 1) if u[a % p] and v[a % r]) % 3


for p, r, d, a, b in tests:
    n = p * r
    assert n % 12 == 7 and kronecker(-n, 11) == -1
    assert (delta(p, r), c11[n], c27[n]) == (d, a, b)
    print(p, r, d, a, b)
assert delta(103, 643) == 0 and delta(97, 709) == 1
# Compare one entire pair with direct plus-symbol evaluation.
n = 67 * 757
assert all(manin(a, n) == int(k(symbol(QQ(a) / n)))
           for a in range(1, n) if gcd(a, n) == 1)
assert (c11[103*97] * c11[643*709] - c11[103*709] * c11[643*97]) % 3 != 0

with TemporaryDirectory() as tmp:
    exe = Path(tmp) / "four"
    run(["g++", "-std=c++17", "-O3", "-fopenmp", str(Path(__file__).with_name("odd_four.cpp")),
         "-o", str(exe)], check=True)
    data = table + [weights[p] for p in four]
    result = run([str(exe)], input=" ".join(str(x) for row in data for x in row),
                 text=True, capture_output=True, check=True)
    n, terms, total = map(int, result.stdout.split())
    assert n == prod(four) == 4554767017
    assert terms == 439586816 and 2 * terms == prod(2 * (p - 1) // 3 for p in four)
    assert total == 2306082789 and (2 * total) % 3 == 0
    print(n, "half sum", total, "terms", terms, "residue", 2 * total % 3)
