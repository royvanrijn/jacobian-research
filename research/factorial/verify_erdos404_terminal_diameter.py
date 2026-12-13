"""Exact 39-site directions at depth 18 and sample Taylor-corrected expansions."""
from math import factorial

P = 257
R = 18
Q = P**R
H = Q//P
L = 38
WEIGHTS = [factorial(L)//factorial(d) for d in range(L, -1, -1)]
SPAN = sum(WEIGHTS)
ACTUAL = [1]
for i in range(1, L+1):
    ACTUAL.append(ACTUAL[-1]*(i-L-1))


def check(test):
    if not test:
        raise ArithmeticError("terminal certificate mismatch")


def decode(value, k):
    """Digits for the positive weights. Reflect alternate signs at the end."""
    digits = []
    x = value
    for d in range(L, 2*k, -1):
        a = (x+d//2) % d - d//2
        if abs(a) > k:
            return None
        digits.append(a)
        x = (x-a)//d
    # For d <= 2*k the remaining signed digits form an integer interval.
    tail = WEIGHTS[len(digits):]
    if abs(x) > k*sum(tail)//tail[0]:
        return None
    # Reconstruct a witness independently of the size test.
    remainder = x*tail[0]
    for w in reversed(tail):
        a = min(k, max(-k, (remainder+w//2)//w))
        digits.append(a)
        remainder -= a*w
    digits[-len(tail):] = reversed(digits[-len(tail):])
    check(remainder == 0 and len(digits) == L+1)
    signed = [(-1)**i*a for i, a in enumerate(digits)]
    check(max(map(abs, signed)) <= k)
    check(sum(a*w for a, w in zip(signed, ACTUAL, strict=True)) == value)
    return signed


def rows():
    # The first 36 digits have radices 38 down to 3. The last three
    # positive weights, in the first of their units, are 1, 2, 2.
    counts = [1]+[0]*(P-1)
    for w in WEIGHTS[:36]:
        counts = [c+counts[(i-w) % P] for i, c in enumerate(counts)]
    offset = sum(ACTUAL[1::2])
    return [sum(counts[(i-offset-j*WEIGHTS[36]) % P] for j in range(6))
            for i in range(P)]


def test_expansions():
    """Exercise exact constant and slope correction when all interior jumps are ordinary."""
    from random import Random
    digits = {0: []}
    for i in [4, 9, 43, 115, 143, 165, 199, 211, 234]:
        for old, sites in list(digits.items()):
            digits[(old+factorial(i)) % P] = sites+[i]
    check(len(digits) == P)
    rng = Random(404)
    for r in [18, 210, 211, 256, 1024, 4096, 10000]:
        low = P**r
        unit = 1
        for ell in range(1, P**2):
            u = ell
            while u % P == 0:
                u //= P
            unit *= u
            if unit >= low:
                break
        check(unit >= low)
        depth = ell//P
        width = (depth+1)*P
        guard = P**depth
        modulus = guard*low
        check(width < P**2 and depth < r and factorial(width-1) >= modulus)
        constants, slopes = [1], [0]
        for i in range(1, width):
            slopes.append(((i-width)*slopes[-1]+constants[-1]) % guard)
            constants.append((i-width)*constants[-1])
        shift = sum((width-2-i)*constants[i] for i in range(1, width-1, 2))
        tests = [0, 1, modulus-1, low-1, low//2]+[rng.randrange(modulus) for _ in range(9)]
        largest = 0
        for target in tests:
            x = (target-shift) % modulus
            c = []
            for i in range(width-1):
                x, v = divmod(x, width-i-1)
                c.append(width-2-i-v if i % 2 else v)
            check(x == 0)
            c.append(0)
            y = -sum(a*b for a, b in zip(c, slopes, strict=True)) % guard
            for i in range(depth):
                start, scale = i*P, P**i
                check(y % scale == 0)
                v = (y//scale)*pow(constants[start]//scale, -1, P) % P
                for j in digits[v]:
                    y -= constants[start+j]
                    c[start+j] += width-start-j-1
                    c[start+j+1] += 1
            check(y % guard == 0 and min(c) >= 0 and max(c) <= 2*width-2)
            largest = max(largest, max(c))
            # Independent Horner evaluation over the truncated polynomial ring.
            value = slope = 0
            for i in reversed(range(width)):
                slope = (value+(i+1-width)*slope) % guard
                value = (c[i]+(i+1-width)*value) % modulus
            check(value == target and slope == 0)
        print("expansion depth, width, guard digits, maximum count", r, width, depth, largest)


if __name__ == "__main__":
    check(factorial(L-1) < Q <= factorial(L))
    check(list(map(abs, ACTUAL)) == WEIGHTS)
    expected = [(7, 0, 1), (8, 1, 3), (9, 66, 109), (10, 437, 253), (11, 2233, 257)]
    for k, wanted, size in expected:
        multipliers = [j for j in range(1, k*SPAN//H+1) if decode(j*H, k) is not None]
        directions = {0} | {sign*j % P for j in multipliers for sign in (-1, 1)}
        check(len(multipliers) == wanted and len(directions) == size)
        if k == 8:
            check(multipliers == [78736])
        print(k, len(multipliers), len(directions), sorted(set(range(P))-directions) if k >= 10 else "")
    counts = rows()
    check(sum(counts) == 6*2**36)
    check((min(counts), max(counts)) == (1604344609, 1604346959))
    print("distinct, least row, greatest row", sum(counts), min(counts), max(counts))
    test_expansions()
