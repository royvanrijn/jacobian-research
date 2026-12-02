#!/usr/bin/env python3
"""Replay the exact cross-block counterexample and its genuine frequencies."""



def main():
    p, r, width, block, tail = 257, 5000, 4010, 4, 2400
    valuations = [0]
    for j in range(1, width):
        factor = width - j
        exponent = 0
        while factor % p == 0:
            factor //= p
            exponent += 1
        valuations.append(valuations[-1] + exponent)

    full = r + valuations[-1]
    modulus = p**full
    height_cap = 64 * width**(block + 1)
    loss = 0
    while p**loss < height_cap:
        loss += 1
    common = full - loss

    genuine = [1]
    for j in range(1, width):
        genuine.append(genuine[-1] * (j - width) % modulus)
    tail_start = (width - tail) // block * block
    divisor = p**valuations[tail_start]
    alpha = pow(genuine[tail_start] // divisor, -1, modulus // divisor)
    genuine = [alpha * weight % modulus for weight in genuine]

    height, kept_edges = 0, 0
    previous = 0
    for j, value in enumerate(genuine):
        cut = p**max(common, valuations[j] + r - 1)
        if j == tail_start:
            surrogate = divisor
        elif j < tail_start and j % block == 0:
            surrogate = (value + cut // 2) % cut - cut // 2
        else:
            surrogate = (j - width) * previous
        if j and (surrogate - (j - width) * previous) % modulus == 0:
            kept_edges += 1
        if j % block and (surrogate - (j - width) * previous) % modulus:
            raise RuntimeError("an internal block ratio changed")
        if (surrogate - value) % cut:
            raise RuntimeError("a coarse digit or retained unit digit changed")
        height += abs(surrogate)
        previous = surrogate
    if 128 * width * height > 3 * modulus:
        raise RuntimeError("surrogate phases exceed the total-height bound")

    tested = width - width // p
    minimum = min(
        sum(modulus <= 4 * (multiplier * weight % modulus) <= 3 * modulus
            for weight in genuine[:512])
        for multiplier in range(1, width + 1)
        if multiplier % p
    )
    if minimum != 215 or kept_edges != 3607 or common != 5006:
        raise RuntimeError("the block counterexample does not match the recorded counts")
    print(f"conductor {p}^{full}, all global weights agree through {p}^{common}")
    print(f"{kept_edges}/{width-1} full recurrence edges preserved")
    print(f"{tested} primitive frequencies, genuine at least {minimum} phases of distance >= 1/4 each")
    print(f"genuine mass <= {tested}*2^-{minimum}; surrogate mass >= {tested}*(1-90/128^2)")


if __name__ == "__main__":
    main()
