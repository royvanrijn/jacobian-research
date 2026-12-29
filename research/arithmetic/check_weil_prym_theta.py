"""Finite integral exterior-algebra checks for WT2–WT4. No geometric inputs."""
from itertools import product
from math import gcd


def wedge(left, right):
    """Integer exterior forms with sorted basis monomials as bit sets."""
    out = {}
    for i, a in left.items():
        for j, b in right.items():
            if i & j:
                continue
            inversions = sum((j >> (s + 1)).bit_count()
                             for s in range(i.bit_length()) if i & (1 << s))
            out[i | j] = out.get(i | j, 0) + (-1)**inversions * a * b
    return {i: x for i, x in out.items() if x}


def check_lattice(n):
    # For each handle use a, rho a, b, rho b in that order.
    N = 2 * n
    top = (1 << (2 * N)) - 1
    theta = {(1 << (4*h+i)) | (1 << (4*h+2+j)): 2 if i == j else -1
             for h in range(n) for i in range(2) for j in range(2)}
    divided = {0: 1}
    for k in range(1, N + 1):
        raw = wedge(divided, theta)
        assert all(x % k == 0 for x in raw.values())
        divided = {i: x // k for i, x in raw.items()}
        assert gcd(*divided.values()) == 3**max(0, k-n)
        if k == n:
            middle = divided
    assert divided == {top: (-3)**n}

    # Multiply the linear factors x + omega y using omega^2 = -1-omega.
    u, v = {}, {}
    for bits in product(range(2), repeat=N):
        mon = sum(1 << (2*i+b) for i, b in enumerate(bits))
        u[mon], v[mon] = ((1, 0), (0, 1), (-1, -1))[sum(bits) % 3]

    def pair(left, right):
        total = 0
        for i, a in left.items():
            j = top ^ i
            if a and right.get(j):
                total += wedge({i: a}, {j: right[j]})[top]
        return (-1)**n * total

    unit = (-1)**n * 3**(n-1)
    assert pair(u, u) == pair(v, v) == 2*unit and pair(u, v) == unit
    assert not wedge(u, theta) and not wedge(v, theta)
    # The first two rows in u,v are unimodular. Eliminate those coordinates
    # from theta^[n] to compute the third elementary divisor exactly.
    first = sum(1 << (2*i) for i in range(N))
    second = first ^ 3
    assert (u[first], v[first], u[second], v[second]) == (1, 0, 0, 1)
    rows = middle.keys() | u.keys() | v.keys()
    residual = [middle.get(i, 0) - middle[first]*u.get(i, 0)
                - middle[second]*v.get(i, 0) for i in rows]
    assert gcd(*residual) == 3

    # Check compatibility of all Gram bases, including wrong signs.
    roots = [(a, b) for a, b in product(range(-1, 2), repeat=2)
             if a*a + a*b + b*b == 1]
    good, bad = 0, 0
    for (a, b), (c, d) in product(roots, repeat=2):
        if 2*a*c + a*d + b*c + 2*b*d != 1:
            continue
        assert abs(a*d-b*c) == 1
        if all((middle.get(i, 0) - (a+c)*u.get(i, 0)
                - (b+d)*v.get(i, 0)) % 3 == 0 for i in rows):
            good += 1
        else:
            bad += 1
    assert (good, bad) == (6, 6)
    return unit


def check_shells(n):
    shells = {}
    labelled = []
    # Norm <= 36 implies each coordinate has absolute value < 7.
    for a, b in product(range(-6, 7), repeat=2):
        norm = a*a - a*b + b*b
        if not 1 <= norm <= 36:
            continue
        x, y = 1, 0
        for _ in range(2*n):
            x, y = a*x - b*y, b*x + (a-b)*y
        s, t = shells.get(norm, (0, 0))
        shells[norm] = (s+x, t+y)
        if norm == 1 and (a % 3, b % 3) == (1, 0):
            labelled.append((a, b))
    assert labelled == [(1, 0)]
    if n % 3:
        assert set(shells.values()) == {(0, 0)}
    else:
        assert shells[1] == (6, 0)
    return shells[1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active.")
    for n in (2, 3, 4):
        print(f"n={n}: Gram scale {check_lattice(n)}, index 3, "
              f"unit sum {check_shells(n)}, labelled 1")
