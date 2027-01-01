"""Direct counts and the six-bit offset certificate for THETA_THREE_CYCLES.md."""
from itertools import combinations, product
from math import prod

from sage.all import ZZ

from check_code_theta import direct_counts


CORE = (13, 181, 241, 653)
CONTROL = (13, 137, 181, 269)
SAMPLE = (3, 11, 19, 23, 59, 139, 151, 163)


def indices(pool, q):
    return [q * a * b for a, b in combinations(pool, 2)] + [q * prod(pool)]


def pfaffian(row):
    a, b, c, d, e, f = row
    return (a*f + b*e + c*d) % 2


def main():
    for pool in (CORE, CONTROL):
        assert len(set(pool)) == 4
        for p in pool:
            assert ZZ(p).is_prime(proof=True) and p % 4 == 1
            assert ZZ(p).kronecker(431) == -1
    for q in SAMPLE:
        assert ZZ(q).is_prime(proof=True) and q % 4 == 3
        assert all((x**3 - x - 8) % q for x in range(q))
    targets = {n for q in SAMPLE for n in indices(CORE, q)}
    targets.update(indices(CONTROL, 3)[:6])
    targets.update(indices(CONTROL, 19))
    values = direct_counts(sorted(targets))
    print(len(values), "distinct indices, largest", max(values))
    for pool in (CORE, CONTROL):
        # The first bit with the inert auxiliary 3 detects the six old edges.
        assert all(values[n] % 4 == 0 for n in indices(pool, 3)[:6])

    def read(pool, q):
        row = [values[n] for n in indices(pool, q)]
        assert all(c % 4 == 0 for c in row[:6]) and row[-1] % 16 == 0
        print(pool, q, row)
        return tuple((c // 4) % 2 for c in row[:6]), (row[-1] // 16) % 2

    sample = [read(CORE, q) for q in SAMPLE]
    assert {bit for _, bit in sample} == {0, 1}
    offsets = [d for d in product((0, 1), repeat=6)
               if all(pfaffian([a ^ b for a, b in zip(row, d)]) == bit
                      for row, bit in sample)]
    assert offsets == [(0,) * 6]
    print("Surviving offsets", offsets)
    row, bit = read(CONTROL, 19)
    assert pfaffian(row) == 0 and bit == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
