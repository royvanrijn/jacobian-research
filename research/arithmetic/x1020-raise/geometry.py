"""Rank-raising covers for the compact X1020 pencil. Run with sage -python."""

import argparse
import json
import subprocess
import sys
import tempfile
from fractions import Fraction
from itertools import combinations
from multiprocessing import Pool
from pathlib import Path

from sage.all import QQ, ZZ, gcd, matrix, pari, prime_range, vector

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / name) for name in ("x1020", "x1020-search")]
from surface import DATA, load_surface, polynomials
from verify import certificate, specialize

A, B, _ = polynomials()
R = A.parent()
r = R.gen()
bad = 4 * A**3 + 27 * B**2
E, sections = load_surface()
G = matrix(ZZ, DATA["gram"])
SHORT = [0, 0, 1, 1, -1, 1, -1, 1, 1, -1, 0, -1, 1, 0, 1, -1, 0]
FIRST = [-1, -1, 0, 1, 0, 0, -1, 0, 0, 1, 0, -1, -1, 0, -1, 0, 0]
SECOND = [0, 0, 0, 1, 0, 1, 1, -1, -1, 0, 0, 0, 0, 0, 0, 0, -1]
WITNESS = QQ("-151011911991414373025/137970260341015231181")
PRIMES = tuple(map(int, prime_range(5, 150)))


def require(test, error):
    if not test:
        raise ArithmeticError(error)


def cover(word):
    """Return C,U,V,W,X for the point (U+Vz,W+Xz), z^2=C."""
    v = vector(ZZ, word)
    require(v * G * v == 10, "trace norm")
    T = sum((n * P for n, P in zip(word, sections, strict=True) if n), E(0))
    x, y = T.xy()
    d = R(x.denominator().sqrt())
    require(d.degree() == 3, "trace denominator")
    a, b = R(x * d**2), R(y * d**3)
    k = (-b * a.inverse_mod(d**2)) % (d**2)
    D = R((k**4 - 6 * a * k * k - 8 * b * k - 3 * a * a - 4 * A * d**4) / d**6)
    h = gcd(D.list())
    factor = ZZ(h.numerator() * h.denominator()).squarefree_part()
    scale = QQ(h / factor).sqrt()
    C = R(D / scale**2)
    require(C.degree() == 2 and not C.discriminant().is_square(), "branch divisor")
    require(bad.gcd(C) == 1, "singular branch fibre")
    U, V = R((k * k - a) / (2 * d * d)), R(d * scale / 2)
    W, X = R((k * (k * k - 3 * a) - 2 * b) / (2 * d**3)), R(k * scale / 2)
    require(V != 0, "coincident conjugates generically")
    require(W * W + C * X * X == U**3 + 3 * U * V**2 * C + A * U + B, "constant part")
    require(2 * W * X == 3 * U * U * V + V**3 * C + A * V, "radical part")
    require(2 * U + x == (X / V) ** 2 and W + y == (X / V) * (U - x), "trace")
    return C, U, V, W, X


def rational_point(C):
    c, b, a = map(ZZ, C)
    require(C == R([c, b, a]), "integral conic")
    M = matrix(ZZ, [[2 * a, b, 0], [b, 2 * c, 0], [0, 0, -2]])
    n, d, z = map(int, pari(M).qfsolve())
    require(d and a * n**2 + b * n * d + c * d**2 == z * z, "conic point")
    return [n, d, z]


def reduction_orders(L, H):
    """Two incompatible good reduction orders on the elliptic quotient."""
    require(L.gcd(H) == 1, "shared branch")
    F = (L * H)(r + 2)
    d, c, b, a = F.list()[1:]
    q = F[0].sqrt()
    m = b * d - 4 * a * q * q
    n = a * d * d + q * q * b * b - 4 * a * c * q * q
    x = d * d / (4 * q * q) - c
    y = -(d * x + 2 * q * q * b) / (2 * q)
    require(y * y == x**3 + c * x * x + m * x + n, "point on cubic")
    disc = c * c * m * m - 4 * m**3 - 4 * c**3 * n - 27 * n * n + 18 * c * m * n
    seen = {}
    for p in PRIMES:
        if not (q * disc) % p:
            continue
        e = pari.ellinit([0, int(c), 0, int(m), int(n)], p)
        order = int(e.ellorder([x, y]))
        for prev, h in seen.items():
            # For torsion of order N, N/h and N/order must be powers
            # of prev and p respectively. The cross-divisibility tests
            # force both powers to be 1.
            if order != h and h % p and order % prev:
                return prev, h, p, order
        seen[p] = order
    raise ArithmeticError("no infinite-order certificate")


def parameter(u):
    """The small conic, with the sign giving the indicated parametrization."""
    if isinstance(u, (int, Fraction)):
        u = QQ(u)
    n = -68 * u * u - 91 * u + 75
    d = -134 * u * u - 325 * u + 165
    z = -9906 * u * u + 2340 * u - 9360
    return n / d, z / d


def point(data, t, z):
    C, U, V, W, X = data
    require(z**2 == C(t), "chosen square root")
    return U(t) + z * V(t), W(t) + z * X(t)


def fibre_certificate(t, covers):
    a, b = int(t.numerator()), int(t.denominator())
    points = specialize(a, b)
    for data in covers:
        x, y = point(data, t, data[0](t).sqrt())
        points.append((Fraction(str(x * b**4)), Fraction(str(y * b**6))))
    f, g = ZZ(A(t) * b**8), ZZ(B(t) * b**12)
    require(
        4 * f**3 + 27 * g**2 and all(y * y == x**3 + int(f) * x + int(g) for x, y in points),
        "fibre",
    )
    return certificate(int(f), int(g), points)


def examples():
    S, L, H = map(cover, (SHORT, FIRST, SECOND))
    require(S[0] == 194065 * r * r - 144230 * r + 28681, "small polynomial")
    require(
        L[0] == 1735696 * r * r - 83320 * r - 709775
        and H[0] == 10678801 * r * r + 19444292 * r + 15458116,
        "pair",
    )
    t, z = parameter(r)
    require(
        t.numerator().degree() == 2 and z * z == S[0](t) and t(-5) == QQ(3) / 4, "parametrization"
    )
    require(L[0](2) == 2463**2 and H[0](2) == 9852**2, "base point")
    orders = reduction_orders(L[0], H[0])
    require(orders == (19, 7, 29, 6), "orders")
    print("elliptic quotient", orders)
    for t, cs in [(QQ(3) / 4, [S]), (WITNESS, [L, H])]:
        odd, pivots = fibre_certificate(t, cs)
        print(f"r={t}  rank >= {len(pivots)}  odd order at {odd}  pivots {pivots}")


def trial(t):
    try:
        fibre_certificate(t, [cover(SHORT)])
    except ArithmeticError as error:
        if not str(error).startswith("incomplete certificate:"):
            raise
        return False
    return True


def sample(workers):
    values = {parameter(QQ(a) / b)[0] for a in range(-16, 17) for b in range(1, 17)}
    with Pool(workers) as pool:
        passes = sum(pool.map(trial, sorted(values)))
    require((passes, len(values), max(t.height() for t in values)) == (294, 313, 79111), "sample")
    print(
        f"rank >= 18 on {passes}/{len(values)} distinct r, largest height {max(t.height() for t in values)}"
    )


def candidates():
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work) / "traces"
        subprocess.run(["g++", "-std=c++17", "-O3", HERE / "traces.cpp", "-o", binary], check=True)
        words = subprocess.check_output([binary], input=" ".join(map(str, G.list())), text=True)
    return [list(map(int, line.split())) for line in words.splitlines()]


def test_word(word):
    C = cover(word)[0]
    return word, list(map(int, C)), rational_point(C)


def catalogue(workers, output):
    words = candidates()
    require(len(words) == 40076 and all(v in words for v in [SHORT, FIRST, SECOND]), "roster")
    with Pool(workers) as pool:
        rows = list(pool.imap(test_word, words, chunksize=24))
    seen = set()
    above_two = []
    for _, coeff, _ in rows:
        C = R(coeff)
        key = tuple(C.monic())
        require(key not in seen, "duplicate branch")
        seen.add(key)
        if C(2).is_square():
            above_two.append(C)
    require(len(above_two) == 52, "covers over 2")
    count = 0
    for A1, A2 in combinations(above_two, 2):
        reduction_orders(A1, A2)
        count += 1
    print(
        f"{len(seen)} rational covers, {len(above_two)} split above 2, {count} positive-rank bases"
    )
    if output:
        with output.open("x") as f:
            for word, coeff, P in rows:
                print(json.dumps({"trace": word, "C": coeff, "point": P}), file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="verify the full catalogue")
    parser.add_argument("--sample", action="store_true", help="test finite u of height at most 16")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--export", type=Path, help="write verified conics to a new JSONL file")
    args = parser.parse_args()
    examples()
    if args.sample:
        sample(args.jobs)
    if args.all or args.export:
        catalogue(args.jobs, args.export)
