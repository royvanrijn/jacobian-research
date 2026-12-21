"""Finite tests of the two-degree coefficient argument over Z_2.

Run with Python 3. No arithmetic input or Bianchi cohomology data are used.
"""

from functools import lru_cache


@lru_cache(None)
def kernel_generator(i, n):
    """Least positive kernel representative in the reduced resolution."""
    modulus = 2**n
    return next(t for t in range(1, modulus) if t * 2**i % modulus == 0)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    hom = ext = 0
    for i in range(1, 9):
        for n in range(1, 10):
            t = kernel_generator(i, n)
            torsion_generator = 2**i * t // 2**n
            assert t == 2 ** max(n - i, 0)
            assert torsion_generator == 2 ** max(i - n, 0)
            for j in range(1, 9):
                # The chain map for c has entries a,b with 2^i b = 2^j a.
                # Compare the induced kernel map and the map on N[2^n].
                for c in range(2 ** min(i, j)):
                    b = c * 2 ** max(j - i, 0)
                    a = 2**i * b // 2**j
                    on_kernel = t * a % 2**n
                    on_cokernel = b % 2 ** min(j, n)
                    assert 2**j * on_kernel // 2**n == b * torsion_generator % 2**j
                    invisible = on_kernel == on_cokernel == 0
                    assert invisible == (c % 2 ** min(i, j, n) == 0)
                    hom += 1
            for m in range(2**i):
                invisible = t * m % 2**n == 0
                assert invisible == (m % 2 ** min(i, n) == 0)
                # Replacing m by a cohomologous representative changes nothing.
                assert t * (m + 2**i) % 2**n == t * m % 2**n
                ext += 1
    print(f"PASS {hom} cyclic maps, {ext} off-diagonal classes")


if __name__ == "__main__":
    main()
