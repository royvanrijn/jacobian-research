"""Replay the disjoint signed shifts at one prescribed 257-adic boundary.

Run with CPython 3.12 from the repository root. No catalogue files are needed.
The finite replay checks the alphabets, the layer counts, sample actual
mask identities and exhausts a pooled class at three small boundaries.
The all-boundary and all-word assertions use the proof.
"""

from fractions import Fraction
from math import factorial

P = 257
RESERVE = (4, 9, 43, 115, 143, 165, 199, 211, 234)
# In each triple the first row gives actual sites. Its digit test is on
# the predecessor weights. The two other rows use their own weights.
TILES = (
    (1, 142, 161, 163, 184, 229, 233, 238, 250, 255),
    (41, 75, 93, 156, 164, 204, 206, 213, 224, 253),
    (0, 14, 60, 64, 71, 186, 208, 220, 237, 246),
    (20, 33, 51, 57, 83, 89, 96, 108, 200, 218),
    (29, 56, 66, 73, 74, 87, 90, 126, 138, 239),
    (27, 39, 48, 72, 80, 125, 154, 190, 226, 240),
    (12, 13, 21, 24, 25, 40, 67, 95, 120, 174),
    (8, 35, 44, 58, 61, 63, 123, 151, 227, 232),
    (30, 31, 99, 159, 175, 196, 201, 241, 247, 254),
    (38, 65, 91, 144, 146, 157, 167, 176, 183, 244),
    (11, 23, 82, 100, 102, 104, 116, 145, 150, 153),
    (37, 53, 70, 79, 128, 148, 209, 243, 245, 249),
    (5, 6, 15, 16, 127, 135, 137, 169, 170, 192),
    (3, 19, 34, 47, 81, 84, 119, 141, 147, 191),
    (17, 103, 109, 113, 114, 133, 168, 171, 185, 235),
    (46, 50, 59, 76, 111, 121, 216, 217, 221, 256),
    (18, 22, 42, 62, 149, 173, 178, 180, 207, 252),
    (2, 10, 36, 101, 110, 124, 182, 205, 228, 251),
    (45, 55, 88, 162, 172, 189, 198, 225, 242, 248),
    (7, 28, 32, 54, 107, 140, 179, 181, 195, 231),
    (52, 77, 92, 106, 129, 131, 139, 158, 177, 222),
    (26, 49, 68, 112, 117, 160, 188, 202, 203, 230),
    (78, 85, 94, 98, 118, 152, 193, 194, 219, 236),
    (69, 132, 134, 155, 166, 197, 210, 212, 214, 215),
)


def alphabet(sites, back=0):
    """One physical mask per digit, optionally reading a predecessor."""
    masks = {0: ()}
    for j in sites:
        assert back <= j < P
        w = factorial(j-back) % P
        for b, mask in list(masks.items()):
            masks.setdefault((b+w) % P, mask+(j,))
    assert len(masks) == P
    return masks


def dimensions():
    use = [j for sites in (RESERVE, *TILES) for j in sites]
    assert len(set(use)) == len(use) == 249
    assert len(TILES) == 24
    alphabet(RESERVE)
    for i, sites in enumerate(TILES):
        alphabet(sites, int(i % 3 == 0))
    reservation = (Fraction(2*P-1, (P-1)**2) + Fraction(8, P**15)
                   + Fraction(1, P**15)/(1-Fraction(192, P)))
    assert reservation < Fraction(8, 1000)
    assert (Fraction(1, 256)+Fraction(8, 1000)+Fraction(1, 192)
            + Fraction(18, 192*P))/(1-Fraction(1, 192)-Fraction(8, 1000)) < Fraction(18, 1000)
    assert 8*(P**232-1) < P**255
    print("24 disjoint 10-site alphabets plus 9 reserve sites")


def replay(n, multiplier):
    """Evaluate every physical weight directly and replay two raw words."""
    r, w = 17, P**2
    assert n >= w and n % P**r == 0
    d = sum((w-1)//P**j for j in (1, 2))
    layers = w//P - 8
    skipped = d+r-layers
    m = layers-r
    assert (d, layers, skipped, m, 8*m-skipped) == (256, 249, 24, 232, 1832)
    mod = P**(d+r)
    a = n + multiplier*P**r
    assert a % P**(r+1) != 0
    weights = [1]
    for j in range(1, w):
        weights.append(weights[-1]*(n-w+j) % mod)
    guard = P**layers
    assert weights[layers*P] % guard == 0
    assert weights[layers*P] % (guard*P)
    scales = [1]
    for _ in range(layers):
        scales.append(P*scales[-1])
    inverse = [pow(weights[l*P]//scales[l], -1, P) for l in range(layers)]

    def pay(target, table):
        total, chosen = 0, []
        for l in range(layers):
            assert (target-total) % scales[l] == 0
            digit = (target-total)//scales[l]*inverse[l] % P
            sites = [l*P+j for j in table[digit]]
            total = (total+sum(weights[j] for j in sites)) % mod
            chosen.extend(sites)
        error = (target-total) % mod
        assert error % guard == 0 and error//guard < P**skipped
        return chosen, error

    fixed, second, reflected = [], [], []
    delta = error = error2 = 0
    for i in range(8):
        raw, left, right = TILES[3*i:3*i+3]
        table = alphabet(raw, 1)
        plus, minus = alphabet(left), alphabet(right)
        outcomes = []
        for phase in (0, 1):
            js = [l*P+j for l in range(m)
                  for j in table[(l*l+37*i+53*phase+11) % P]]
            x = sum(weights[j-1] for j in js) % mod
            v = sum(weights[j] for j in js) % mod
            virtual = sum((w-j+multiplier*P**r)*weights[j-1] for j in js)
            assert (v+virtual-a*x) % mod == 0
            c, e = pay(virtual, plus)
            b, f = pay(-v-sum(weights[j] for j in c), minus)
            outcomes.append((js+c, b, x, e, f))
        positive, negative, x, e, f = outcomes[0]
        other, mirror, y, g, f2 = outcomes[1]
        assert (x-y) % P
        fixed += positive+negative
        second += other+negative
        reflected += positive+mirror
        error += f
        error2 += f2
        assert (sum(weights[j] for j in positive+negative)+f) % mod == 0
        # The error term is essential when the two words have different tags.
        change = sum(weights[j] for j in other)-sum(weights[j] for j in positive)
        delta += change
        assert (change-a*(y-x)+g-e) % mod == 0
        assert (g-e) % mod
    reserve, _ = pay(1234567-sum(weights[j] for j in fixed), alphabet(RESERVE))
    assert (sum(weights[j] for j in second)+error-delta) % mod == 0
    assert (sum(weights[j] for j in reflected)+error2+delta) % mod == 0
    assert (error2-error) % mod
    for mask in (fixed, second, reflected):
        assert len(set(mask+reserve)) == len(mask)+len(reserve)
        assert max(mask+reserve) < layers*P
    assert (sum(weights[j] for j in fixed+reserve)-1234567) % guard == 0
    print("Depth 17, u =", n//P**r if n < mod else "0 mod 257^256",
          "ordinary digits", layers, "free digits", m, "error digits", skipped)


def small(n):
    """At depth two enumerate one joint (coarse, error) class in five triples."""
    r, w = 2, 4*P
    low, mod = P**2, P**5
    a = n if n % P**3 else n + low
    weights = [1]
    for j in range(1, w):
        weights.append(weights[-1]*(n-w+j) % mod)
    inverse = [pow(weights[l*P]//P**l, -1, P) for l in range(3)]

    def pay(target, table):
        total = 0
        for l in range(3):
            assert (target-total) % P**l == 0
            digit = (target-total)//P**l*inverse[l] % P
            total += sum(weights[l*P+j] for j in table[digit])
        assert (target-total) % P**3 == 0
        return total % mod

    rows = []
    for i in range(5):
        raw, left, right = TILES[3*i:3*i+3]
        plus, minus = alphabet(left), alphabet(right)
        row = []
        for js in alphabet(raw, 1).values():
            x = sum(weights[j-1] for j in js)
            v = sum(weights[j] for j in js)
            y = (v+pay(a*x-v, plus)) % mod
            z = pay(-y, minus)
            assert y % low == 0 and (y+z) % P**3 == 0
            row.append((y//low, (y+z)//P**3 % low))
        assert len({y % P for y, t in row}) == P
        rows.append(row)

    # Target both sums zero modulo p^2 in coordinates P_i/p^2, T_i/p^3.
    index = {}
    for y, t in rows[0]:
        for z, u in rows[1]:
            index.setdefault(((y+z) % low, (t+u) % low), []).append(y+z)
    counts = [0]*P
    for y, t in rows[2]:
        for z, u in rows[3]:
            for v, s in rows[4]:
                b = y+z+v
                for c in index.get((-b % low, (-t-u-s) % low), ()):
                    assert (b+c) % low == 0
                    counts[(b+c)//low % P] += 1
    # Compare uniform matching words and uniform distinct positive sums.
    for distinct, law in enumerate((counts, [int(k > 0) for k in counts])):
        corr = [sum(k*law[(j+h) % P] for j, k in enumerate(law)) for h in range(P)]
        numerator = sum(k*k for k in corr)
        denominator = sum(law)**4
        assert all(corr) and sum(corr) == sum(law)**2
        assert (256*numerator < denominator) == bool(distinct)
        print("n", n, "size", sum(law), "difference support", sum(k > 0 for k in corr),
              "collision", numerator, denominator, "pass", 256*numerator < denominator)


if __name__ == "__main__":
    dimensions()
    for u in (1, 2, P, P**256):
        replay(u*P**17, int(u % P == 0))
    for n in (P**2, P**3, P**5):
        small(n)
