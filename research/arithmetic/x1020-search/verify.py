"""Check explicit rank lower bounds using only Python's standard library."""

import json
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODEL = json.loads((HERE.parent / "x1020" / "model.json").read_text())


def add(P, T, A, p):
    if P is None:
        return T
    if T is None:
        return P
    x, y = P
    u, v = T
    if x == u:
        if (y + v) % p == 0:
            return None
        m = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        m = (v - y) * pow(u - x, -1, p) % p
    w = (m * m - x - u) % p
    return w, (m * (x - w) - y) % p


def multiple(P, k, A, p):
    T = None
    while k:
        if k & 1:
            T = add(T, P, A, p)
        P = add(P, P, A, p)
        k //= 2
    return T


def reduce_point(point, p):
    x, _y = point
    if x.denominator % p == 0:
        return None
    return tuple(c.numerator * pow(c.denominator, -1, p) % p for c in point)


def certificate(A, B, points):
    pivots = {}
    odd = None
    primes = []
    for p in range(5, 3000, 2):
        if any(p % d == 0 for d in range(3, isqrt(p) + 1, 2)):
            continue
        a, b = A % p, B % p
        if (4 * a**3 + 27 * b * b) % p == 0:
            continue
        squares = [0] * p
        for y in range(p):
            squares[y * y % p] += 1
        N = 1 + sum(squares[((x * x + a) * x + b) % p] for x in range(p))
        if N % 2:
            if odd is None:
                odd = p
        else:
            row = 0
            torsion = None
            for j, P in enumerate(points):
                T = multiple(reduce_point(P, p), N // 2, a, p)
                if T is None:
                    continue
                if (
                    (T[0] ** 3 + a * T[0] + b) % p
                    or T[1] != 0
                    or (torsion is not None and T != torsion)
                ):
                    raise ArithmeticError("invalid order-two projection")
                torsion = T
                row |= 1 << j
            while row:
                k = row.bit_length()
                if k not in pivots:
                    pivots[k] = row
                    primes.append(p)
                    break
                row ^= pivots[k]
        if odd is not None and len(primes) == len(points):
            return odd, primes
    raise ArithmeticError(f"incomplete certificate: odd prime {odd}, {len(primes)} pivots")


def specialize(a, b):
    def evaluate(c):
        return sum(Q(v) * a**i * b ** (len(c) - 1 - i) for i, v in enumerate(c))

    return [tuple(evaluate(c) for c in pair) for pair in MODEL["points"]]


def translated(points, coeff, A):
    """Add the specified integral combination to the last point over Q."""
    if len(coeff) != len(points) - 1:
        raise ValueError("word length")
    T = points[-1]
    for (x, y), k in zip(points, coeff):
        if k < 0:
            y = -y
        for _ in range(abs(k)):
            if T is None:
                T = x, y
                continue
            u, v = T
            if u == x and v == -y:
                T = None
                continue
            slope = (3 * x * x + A) / (2 * y) if u == x else (v - y) / (u - x)
            w = slope**2 - x - u
            T = w, slope * (x - w) - y
    return T


def check(witness, verbose=True):
    a, b = witness["r"]
    if not b > 0 or gcd(a, b) != 1:
        raise ValueError("invalid parameter")

    def evaluate(c):
        return sum(Q(v) * a**i * b ** (len(c) - 1 - i) for i, v in enumerate(c))

    A, B = [evaluate(MODEL[key]) for key in ("A", "B")]
    if A.denominator != 1 or B.denominator != 1 or 4 * A**3 + 27 * B**2 == 0:
        raise ArithmeticError("expected a smooth integral model")
    A, B = int(A), int(B)
    points = specialize(a, b)
    if len(points) != 17:
        raise ValueError("section count")
    points = [point for i, point in enumerate(points) if i not in witness.get("omit", [])]
    points.extend((Q(x), Q(y)) for x, y in witness["extra"])
    if len(points) != witness["lower_bound"]:
        raise ValueError("point count")
    for x, y in points:
        if y * y != x**3 + A * x + B:
            raise ArithmeticError("point off curve")
    odd, primes = certificate(A, B, points)
    if len(points) == 27:
        T = translated(points, witness["translate"], A)
        if T != tuple(map(int, witness["integral"])):
            raise ValueError("wrong integral representative")
        certificate(A, B, points[:-1] + [T])
    if verbose:
        print(f"r={a}/{b}  odd order at {odd}  rank >= {len(primes)}  pivots {primes}")
    return len(primes)


def records():
    frozen = (HERE / "witnesses.json").read_bytes()
    if (
        sha256(frozen).hexdigest()
        != "7a69159f3361e1348c1b770bd7b4d740173e859c6cf17efce99de72437821fee"
    ):
        raise ValueError("the four original certificates changed")
    initial = {tuple(d["r"]): d for d in json.loads(frozen)}
    rows = json.loads((HERE / "results.json").read_text())
    if len(rows) != 365 or len({tuple(d["r"]) for d in rows}) != 365:
        raise ValueError("unexpected number of distinct trials")
    invariants = set()
    for d in rows:
        key = tuple(d["r"])
        if d["lower_bound"] >= 26:
            a, b = key
            A, B = [
                sum(int(v) * a**i * b ** (len(MODEL[k]) - 1 - i) for i, v in enumerate(MODEL[k]))
                for k in ("A", "B")
            ]
            invariants.add(Q(6912 * A**3, 4 * A**3 + 27 * B**2))
        if key in initial:
            if d["omit"]:
                raise ValueError("missing frozen section")
            d["extra"] = initial.pop(key)["extra"] + d["extra"]
        if d["lower_bound"] != max(v[-1] for v in d["stages"].values()):
            raise ValueError("mismatched reported bound")
    if len(invariants) != 6:
        raise ValueError("expected six distinct leading j-invariants")
    if initial:
        raise ValueError("missing frozen fibre")
    return rows


if __name__ == "__main__":
    counts = Counter(check(w, w["lower_bound"] >= 26) for w in records())
    if counts[27] != 2 or counts[26] != 4:
        raise ArithmeticError("unexpected leaders")
    print("verified independent sets", dict(sorted(counts.items())))
