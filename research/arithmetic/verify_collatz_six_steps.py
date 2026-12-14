"""Exact finite checks for COLLATZ_SIX_STEPS.md. Run with Python 3."""
from itertools import product


def run(x, steps):
    word = []
    for _ in range(steps):
        odd = x % 2
        word.append(odd)
        x = (3*x + 1)//2 if odd else x//2
    return x, tuple(word)


def signed_numerator(word):
    # Evaluate at -1 without requiring the prescribed parities.
    num = -1
    for i, odd in enumerate(word):
        if odd:
            num = 3*num + (1 << i)
    return num


def best(word):
    target = signed_numerator(word)
    return max((u for u in product((0, 1), repeat=len(word))
                if signed_numerator(u) == target), key=sum)


def visitor(b, target, cap):
    # Any source s < b satisfies T^i(s)+1 <= (3/2)^i b. This pruning
    # uses no signed comparison, gain gap or congruence from the theorem.
    stack = [(target, 0)]
    while stack:
        x, d = stack.pop()
        if x < b:
            assert x > 0 and run(x, d)[0] == target
            return x, d
        t = cap-d
        if not t or ((x+1) << t) > b*3**t:
            continue
        if x % 3 == 2:
            stack.append(((2*x-1)//3, d+1))
        stack.append((2*x, d+1))
    return None


def exponent(a, length):
    p, q = 3**(a+1), 2**length
    i = next(i for i in range(p) if (pow(4, i+2, 3*p)-25) % (3*p) == 0)
    j = next(j for j in range(q) if (pow(9, j, 8*q)+7) % (8*q) == 0)
    m = i + p*((j-i)*pow(p, -1, q) % q) if q > 1 else i
    n = 2*m+2
    while n < 9*(length+3)+14:
        n += 2*p*q
    assert (n-44) % 486 == 0
    return n


def check_family():
    total = 0
    for a in range(4, 9):
        for length in range(10):
            n = exponent(a, length)
            assert pow(2, n+2, 3**(a+2)) == 25
            assert (pow(3, n-2, 1 << (length+3))+7) % (1 << (length+3)) == 0
            b = (2**n-13)//9
            assert b.bit_length() == n-3
            y = ((4*b+3) << a)//3**a-1
            assert 0 < y < b and y*3**a < (b << (a+2))
            assert run(y, a+6)[0] == run(b, 4)[0]
            word = (0, 1, 0)+(1,)*length
            assert run(pow(3, n-3, 1 << len(word))-1, len(word))[1] == word
            assert best(word) == word
            total += 1
    return total


def check_delay():
    n = 44
    b = (2**n-13)//9
    y = 16*(4*b+3)//81-1
    assert (b, y) == (1954687338267, 1544444316655)
    assert run(b, 4)[0] == run(y, 10)[0] == 3298534883327
    for h in range(4, 48):
        q = run(b, h)[0]
        assert visitor(b, q, h+5) is None
        assert run(y, h+6)[0] == q
    return 44


def check_collision():
    # A signed competitor really occurs for this exponent class.
    for n in range(530, 530+486*32, 486):
        p = run(pow(3, n-3, 256)-1, 8)[1]
        u = best(p)
        e = sum(u)-sum(p)
        if e > 0:
            b = (2**n-13)//9
            k = n-3-e
            q, w = run(3**(n-3)-1, 8)
            assert w == p and 2**k-1 < b
            assert run(3**k-1, 8) == (q, u)
            assert run(2**k-1, k+8)[0] == run(b, n+8)[0] == q
            return n, p, u
    raise AssertionError("No signed collision in the range")


if __name__ == "__main__":
    print("Sharp deadlines checked", check_delay())
    print("Simultaneous congruence cases", check_family())
    print("Earlier visitor from signed collision", check_collision())
