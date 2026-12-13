"""Verify the binary alternatives in layers 3 through 10 at depth 18."""

from collections import Counter
from math import gcd
from pathlib import Path

P = 257
Q = P**29
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
BLOCKED = sum(1 << (P*j+i) for j in range(8) for i in ANCHORS)
INPUT = Path(__file__).with_name("erdos404_depth18_earlier_masks.txt")
# Row, initial digit, nonzero step, number of consecutive terms,
# total masks, least lifted support, largest common slope class.
EXPECTED = {
    0: (9661440, 18, 107, 80, 214, 131, 4),
    1: (3105792, 222, 102, 86, 218, 133, 6),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def weights(mu):
    # At mu=0 evaluate the polynomial at zero. No negative factorials.
    a, b = 1, 0
    start = P**18 * mu - 12*P
    out = []
    for i in range(1, 10*P):
        c = start+i
        a, b = c*a % Q, (a+c*b) % P**3
        if i >= 2*P:
            out.append((a, b))
    return out


def evaluate(mask, terms):
    require(0 < mask < 1 << (8*P), "outside the eight layers")
    require(not mask & BLOCKED, "anchor overlap")
    a = b = 0
    while mask:
        bit = mask & -mask
        x, y = terms[bit.bit_length()-1]
        a += x
        b += y
        mask -= bit
    require(b % P**2 == 0, "insufficient derivative valuation")
    return a % Q, b // P**2 % P


def check(mu, masks):
    row, first, step, *_ = EXPECTED[mu]
    require(0 <= row < P**3 and 0 < step < P, "invalid progression")
    terms = weights(mu)
    values = [evaluate(mask, terms) for mask in masks]
    require(all(a % P**28 == P**25 * row for a, _ in values),
            "different lower payments")
    digits = [a // P**28 for a, _ in values]
    require(len(set(digits)) == len(masks), "repeated initial digit")
    run = 0
    for j, z in enumerate(digits):
        if z != (first+step*j) % P:
            break
        run += 1
    slopes = [b for _, b in values]
    supports = [len({(z+v*b) % P for z, b in zip(digits, slopes, strict=True)})
                for v in range(P)]
    largest = max(Counter(slopes).values())
    result = row, first, step, run, len(masks), min(supports), largest
    require(result == EXPECTED[mu], f"unexpected catalogue {mu}: {result}")
    print(mu, result, "minimum at", supports.index(min(supports)))


def independent(masks):
    basis = {}
    for mask in masks:
        while mask:
            i = mask.bit_length()
            if i not in basis:
                basis[i] = mask
                break
            mask ^= basis[i]
        require(mask, "binary linear dependence")


def peak(values, precision):
    require(precision in (28, 29), "unknown parameter domain")
    # For each pivot, collect all parameter balls where any other mask
    # agrees with it. An intersection of nested balls is the smallest one.
    q = P**precision
    best = 0
    for x, y in values:
        balls = Counter()
        for a, b in values:
            g = gcd(b-y, q)
            if (a-x) % g:
                continue
            modulus = q//g
            residue = (x-a)//g * pow((b-y)//g, -1, modulus) % modulus
            balls[modulus, residue] += 1
        for modulus, residue in balls:
            if precision == 29:
                # Restrict to u divisible by P.
                if residue%P:
                    continue
                u = residue
            else:
                # Restrict to u outside the two successful classes.
                u = residue
                while u%P**8 in (0, 1) and modulus < P**8:
                    u += modulus
                if u%P**8 in (0, 1):
                    continue
            count = 0
            k = 1
            while k <= modulus:
                count += balls[k, u%k]
                k *= P
            best = max(best, count)
    return best


def main():
    masks = {mu: [] for mu in EXPECTED}
    for line in INPUT.read_text(encoding="ascii").splitlines():
        mu, code = line.split()
        masks[int(mu)].append(int(code, 16))
    for mu, group in masks.items():
        check(mu, group)
    pooled = masks[0]+masks[1]
    independent(pooled)
    # The polynomial is affine in u at precision 29. Compute both
    # evaluations from scratch to keep the carry across the limbs.
    zero, one = weights(0), weights(1)
    values = []
    for mask in pooled:
        a = evaluate(mask, zero)[0]
        b = (evaluate(mask, one)[0]-a) % Q
        require(b % P**20 == 0, "wrong boundary precision")
        values.append((a, b))
    require(len({a for a, _ in values}) == len(values), "collision at zero")
    maxima = peak(values, 28), peak(values, 29)
    require(maxima == (6, 7), f"unexpected maximum multiplicities {maxima}")
    for k, u, target in [(28, 1+P**7, 6), (29, 184*P**8, 7)]:
        rows = Counter((a+b*u) % P**k for a, b in values)
        require(max(rows.values()) == target, "missing maximum witness")
    print(len(values), "independent masks, maximum row sizes", maxima)


if __name__ == "__main__":
    main()
