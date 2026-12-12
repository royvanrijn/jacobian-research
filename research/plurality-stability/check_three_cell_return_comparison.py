"""Exact finite cases and directed scalar margins of the return comparison."""

from itertools import permutations, product

from flint import arb, ctx


def cyclic(i, j):
    return (0, 1, -1)[(j-i) % 3]


def orientation(labels):
    a, b, d = labels
    score = cyclic(a, b) + cyclic(b, d) + cyclic(d, a)
    assert score in (-3, 0, 3)
    return score // 3


def count_orders():
    count = 0
    for order in permutations(range(3)):
        chi = orientation(order)
        for labels in product(range(3), repeat=3):
            a, b, c = map(order.index, labels)
            backward = (a > b) + (b > c) - (a > c)
            opposite = orientation(labels) == -chi
            returned = a == c != b
            assert backward == returned + opposite
            count += 1
    assert count == 162
    for i, j in permutations(range(3), 2):
        pairing = sum(u*v*cyclic((i+a) % 3, (j+b) % 3)
                      for a, u in enumerate((-1, 1))
                      for b, v in enumerate((-1, 1)))
        assert pairing == 3*cyclic(i, j)
    return count


def count_corrections():
    count = 0
    for order in permutations(range(3)):
        chi = orientation(order)
        for ranks in product(range(3), repeat=3):
            if tuple(sorted(ranks)) != ranks:
                continue
            reference = tuple(order[k] for k in ranks)
            for actual in product(range(3), repeat=3):
                changes = [j for j in range(3) if actual[j] != reference[j]]
                for chosen in product((False, True), repeat=len(changes)):
                    charge = 0
                    for j, keep in zip(changes, chosen):
                        if keep:
                            trial = list(reference)
                            trial[j] = actual[j]
                            charge += (orientation(trial) == -chi) - (len(changes)-1)
                    assert charge <= (orientation(actual) == -chi)
                    count += 1
    return count


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    ctx.prec = 160
    one = arb(1)
    r = arb(".899")
    z = arb(".616")
    assert 2*r**2-1 > z
    assert 1-1/(2*r**2) > one/20
    assert (r**2-one*3/4)/r > arb(".06")
    assert (1-2/arb.pi())/2 < one/5
    # RC11. The logarithm of the ratio is positive at the upper bound.
    assert 1/(2+2*z)**2 < arb(".096")
    assert (arb(".15")*z).tanh() > arb(".092")
    log_ratio = ((arb(".15")*arb(".6").exp()+arb(".096"))/arb(".092")).log()
    assert log_ratio > 0
    J = 2+1/z+log_ratio/(2*z)
    assert J < arb("4.76")
    bound = 1+4*(1-z*z)**(3*one/2)*arb("4.76")/arb.pi()
    assert bound < 4
    assert 1+z*z > 5*one/4
    gap = (5*one/8-1/(1+z))*2*r
    assert gap > arb(".009")
    assert arb(".009") > one/500
    print("Order cases", count_orders(), "overlap cases", count_corrections())
    print("RC11 ratio upper bound", bound.upper())
    print("RC9 coefficient lower bound", gap.lower())


if __name__ == "__main__":
    verify()
