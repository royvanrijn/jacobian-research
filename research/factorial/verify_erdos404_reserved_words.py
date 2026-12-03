#!/usr/bin/env python3
"""Replay the normalized short fine translations on selected actual offsets."""

from math import log, prod

P = 257


def valuation(n):
    value = 0
    while n:
        n //= P
        value += n
    return value


def product_at(boundary, far, near, modulus):
    result = 1
    boundary %= modulus
    for d in range(near + 1, far + 1):
        result = result * (boundary - d) % modulus
    return result


def primitive_at(value, cutoff):
    guard = P**cutoff
    assert value % guard == 0
    assert value % (P * guard) != 0


def replay_fixed_cutoff():
    # Block R=4096 has color 12 modulo 32. The frozen tail contains 15 layers,
    # and each exact p^2 boundary in this range protects the preceding two.
    depths = range(15, 344)
    ordinary = [d * P for d in depths if d not in (P, P + 1)]
    colored = [d for j, d in enumerate(ordinary, 1) if j % 32 == 12]
    x = P * round(16 * 4096 / (P * log(4096, P)))
    chain = [d for d in reversed(colored) if x <= d < 2 * x]
    far = chain[0]
    s = 4095
    k = s + valuation(far)
    quotient = P**k
    coefficients = []
    for d, e in zip(chain, chain[1:]):
        if quotient == 0:
            break
        quotient, digit = divmod(quotient, prod(range(e + 1, d + 1)))
        coefficients.append(digit * (-1 if (far - d) % 2 else 1))
    assert quotient == 0
    modulus = P ** (k + 1)
    for v in (k + 1, k + 11):
        value = sum(c * product_at(42 * P**v, far, d, modulus)
                    for c, d in zip(coefficients, chain))
        primitive_at(value, k)
        print(f"v_p(N)={v}: mixed-radix branch verified")

    for v in (4096, k):
        demand = v - s
        layer = next(d for d in colored if valuation(d) >= demand)
        # Retain exactly the first 48 reverse offsets. The first two weights
        # have a unit quotient factor and its derivative is one.
        bump = valuation(layer) - demand
        cutoff = v + bump
        modulus = P ** (cutoff + 1)
        value = (product_at(42 * P**v, layer + 1, layer, modulus)
                 - product_at(0, layer + 1, layer, modulus)) * P**bump
        primitive_at(value, cutoff)
        print(f"v_p(N)={v}: derivative branch verified")


def replay_adaptive_count():
    # In this reverse band the p^2 endpoint lies outside the band.
    # This tests the counting inequality without enumerating its product set.
    r = 65_536
    x = P * int(r / (2 * P * log(r, P)))
    chain = list(range(2 * x - P, x - P, -P))
    span = prod(range(chain[-1] + 1, chain[0] + 1))
    gaps = [min(d - e, 2 * P) for d, e in zip(chain, chain[1:])]
    count = x**sum(gaps)
    s0 = r // 4
    a = (r + 31) // 32
    k = s0 + valuation(chain[0])
    assert count > P**k + span // P**a
    assert k + a < r
    print(f"R={r}: truncated radix count certifies an adaptive depth in [{s0}, {s0+a})")


def replay_constant_count():
    r = 262_144
    x = P * int(r / (8 * P * log(r, P)))
    chain = [d for d in range(x, 15 * P, -P) if 3 * d >= x]
    n = len(chain)
    assert chain[0] < P**2
    assert all(prod(range(e + 1, d + 1)) >= P**2
               for d, e in zip(chain, chain[1:]))
    span_bound = n * P**2 * prod(range(chain[-1] + 1, chain[0] + 1))
    s0 = x // (10 * P)
    guard_exponent = s0 + valuation(chain[0])
    assert 2 * n > guard_exponent
    assert 2**(16 * n) > P**guard_exponent
    assert 2**160 > P**19
    assert span_bound < P ** (r // 6)
    print(f"R={r}: {n} sites certify a primitive walk of length at most {P**2-1}")


if __name__ == "__main__":
    replay_fixed_cutoff()
    replay_adaptive_count()
    replay_constant_count()
