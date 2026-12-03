def support(width, precision, boundary):
    modulus = 3**precision
    full = (1 << modulus) - 1
    bits, weight = 1, 1
    for offset in range(width):
        if offset:
            weight = weight*(boundary-width+offset) % modulus
        if weight:
            bits |= ((bits << weight) | (bits >> (modulus-weight))) & full
    return bits, full, modulus


def with_preceding_pair(width, precision, boundary):
    bits, full, modulus = support(width, precision, boundary)
    shift = pow(boundary-width-1, -1, modulus)
    return bits | (((bits << shift) | (bits >> (modulus-shift))) & full), full


def depth_two():
    for u in range(9):
        bits, full, modulus = support(9,4,9*u)
        holes = [i for i in range(modulus) if ((bits>>i)&1)==0]
        if u == 1:
            assert holes == [68,77]
            patched, full = with_preceding_pair(9,4,9*u)
            assert patched == full
        else:
            assert not holes


def depth_three():
    exceptional = []
    for u in range(729):
        bits, full = with_preceding_pair(18,9,27*u)
        if bits != full:
            exceptional.append(u)
    assert len(exceptional) == 22
    assert 1 not in exceptional
    count = 0
    for u0 in exceptional:
        for lift in range(81):
            u = u0 + 729*lift
            bits, full = with_preceding_pair(27,13,27*u)
            assert bits == full
            count += 1
    assert count == 1782
    print("depth 3: 707 successful coarse classes at width 18 and all",
          count,"necessary lifts at width 27")


if __name__ == "__main__":
    depth_two()
    depth_three()
