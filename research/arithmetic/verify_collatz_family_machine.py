"""Binary Collatz family generator, exact suffix lifts and finite checks."""
from argparse import ArgumentParser


# Row is carry. Column is input bit of 3*x+1, least significant first.
# Entry is (output bit of x, next carry).
INVERSE = (((0, 0), (1, 1)), ((1, 2), (0, 0)), ((0, 1), (1, 2)))


def binary_words(limit):
    """Unique binary spellings up to a bit-length cutoff. No orbit guarantee."""
    pending = [("1", 0)]
    while pending:
        w, state = pending.pop()
        yield w
        if len(w) < limit:
            pending.append((w+"0", min(state+1, 2)))
            if state != 1:
                pending.append((w+"1", 0))
            if state == 0 and len(w)+2 <= limit:
                pending.append((w+"01", 0))


def undo(value):
    """Return x if 3*x+1=value has an integral solution, else None."""
    carry, x, i = 1, 0, 0
    while value:
        bit, carry = INVERSE[carry][value & 1]
        x |= bit << i
        value >>= 1
        i += 1
    return x if carry == 0 else None


def children(y):
    yield 2*y
    if y & 1:
        yield 4*y+1
        for e in (1, 2):
            x = undo(y << e)
            if x is not None and x != 1:
                yield x


def parent(x):
    """Inverse of the family generator's edges. Stop before parent(1)."""
    if x == 1:
        raise ValueError("The root has no parent")
    if x % 2 == 0:
        return x//2
    if x % 8 == 5:
        return x//4
    return (3*x+1) >> (1 if x % 4 == 3 else 2)


def levels(depth):
    layer = [1]
    for _ in range(depth+1):
        yield layer
        layer = [z for y in layer for z in children(y)]


def shortcut(n):
    return (3*n+1)//2 if n & 1 else n//2


def suffix(k, x):
    """Find N with the k low bits x, reaching 2**t in k shortcut steps."""
    if k < 1 or not 0 <= x < (1 << k):
        raise ValueError("Use a nonempty binary word")
    y, r = x, 0
    for _ in range(k):
        r += y & 1
        y = shortcut(y)
    if not r:
        return 1 << k, 0
    # Lift the discrete logarithm of y modulo 3**r one ternary digit at a time.
    t, period, mod = (0 if y % 3 == 1 else 1), 2, 3
    for _ in range(1, r):
        mod *= 3
        t = next(t+j*period for j in range(3) if pow(2, t+j*period, mod) == y % mod)
        period *= 3
    while t < y.bit_length():
        t += period
    n = x+((((1 << t)-y)//mod) << k)
    return n, t


def leading_ratio(num, den, head):
    """Return e=floor(log2(num/den)) if the ratio is strictly in this prefix."""
    e = num.bit_length()-den.bit_length()
    if num << max(0, -e) < den << max(0, e):
        e -= 1
    shift = len(head)-1-e
    top, bot = num << max(0, shift), den << max(0, -shift)
    h = int(head, 2)
    if h*bot < top < (h+1)*bot:
        return e


def end_template(head, tail, seed=1):
    """Return fixed data and a sufficient length for the binary end blocks."""
    k, x = len(tail), int(tail, 2)
    y, r = x, 0
    for _ in range(k):
        r += y & 1
        y = shortcut(y)
    m, hops = seed, 0
    modulus = 3**(r+1)
    while True:
        e = leading_ratio(m << k, modulus, head)
        if e is not None:
            break
        for d in range(4, 10):
            z, rem = divmod((m << d)-1, 3)
            if rem == 0 and z % 3:
                m, hops = z, hops+d
                break
        else:
            raise AssertionError("Missing inverse exponent")
    period = 2*3**r
    # Error in N versus its leading term has absolute value < 2**(k+period+2).
    # Margin to either prefix boundary is at least 2**(a+e-len(head)+1)/modulus
    # when e-len(head)+1 <= 0. Use the smaller of this and 2**a/modulus.
    a_min = k+period+3+modulus.bit_length()+max(0, len(head)-1-e)
    return (m, hops, k, x, y, e, modulus, period), a_min+e+1


def instantiate(template, length):
    m, hops, k, x, y, e, modulus, period = template
    a = length-e-1
    residue = (pow(2, a, modulus)*m-3*y) % modulus
    c = next(j for j in range(period) if pow(2, j, modulus) == residue)
    n = x+((((m << a)-(1 << c)-3*y)//modulus) << k)
    return n, k+a+hops


def check(limit):
    if not __debug__:
        raise SystemExit("Enable assertions to run the checks")
    assert sorted(int(w, 2) for w in binary_words(12)) == list(range(1, 4096))
    for carry, row in enumerate(INVERSE):
        for bit, (out, nxt) in enumerate(row):
            assert 3*out+carry == bit+2*nxt
    for y in range(1, 10001):
        assert undo(y) == ((y-1)//3 if y % 3 == 1 else None)
        for z in children(y):
            assert parent(z) == y
    for k in range(1, 11):
        for x in range(1 << k):
            n, t = suffix(k, x)
            assert n % (1 << k) == x
            for _ in range(k):
                n = shortcut(n)
            assert n == 1 << t

    for seed in (1, 5, 7):
        for head in ("1", "10", "101", "111", "1001"):
            for tail in ("0", "11", "101", "0101", "1111"):
                template, lower = end_template(head, tail, seed)
                for length in range(lower, lower+8):
                    n, steps = instantiate(template, length)
                    bits = format(n, "b")
                    assert len(bits) == length and bits.startswith(head) and bits.endswith(tail)
                    for _ in range(steps):
                        n = shortcut(n)
                    assert n == seed
    print("600 prefix/suffix constructions passed.")
    # Store only proved depths. Intermediate parents may exceed the limit.
    depth = {1: 0}
    longest = (0, 1)
    for start in range(2, limit+1):
        path, seen, n = [], set(), start
        while n not in depth:
            if n in seen or len(path) >= 10000:
                raise RuntimeError(f"Uncertified start {start}")
            seen.add(n)
            path.append(n)
            n = parent(n)
        d = depth[n]
        for x in reversed(path):
            assert x in children(n)
            d += 1
            if x <= limit:
                depth[x] = d
            n = x
        if d > longest[0]:
            longest = d, start
    print("All binary suffixes through 10 bits passed.")
    print(f"Generated 1 through {limit}. Maximum depth {longest[0]}, first at {longest[1]}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    opts = parser.add_mutually_exclusive_group()
    opts.add_argument("--spell", type=int, help="all binary words up to this length")
    opts.add_argument("--depth", type=int)
    opts.add_argument("--suffix", help="binary suffix, up to 12 bits for display")
    opts.add_argument("--ends", nargs=2, metavar=("PREFIX", "SUFFIX"))
    parser.add_argument("--length", type=int, help="bit length with --ends")
    opts.add_argument("--check", type=int)
    args = parser.parse_args()
    if args.spell is not None:
        if not 1 <= args.spell <= 16:
            parser.error("Use a spelling limit from 1 to 16")
        for word in binary_words(args.spell):
            print(word, int(word, 2))
    elif args.ends:
        head, tail = args.ends
        if not (head.startswith("1") and 1 <= len(head) <= 8 and
                1 <= len(tail) <= 8 and not (set(head+tail)-set("01"))):
            parser.error("Use 1 to 8 bits per end and leading digit 1")
        template, lower = end_template(head, tail)
        length = lower if args.length is None else args.length
        if not lower <= length <= 100000:
            parser.error(f"Use length between {lower} and 100000 for this template")
        n, steps = instantiate(template, length)
        print(f"All lengths from {lower} are covered by this template.")
        print(f"{n:b} reaches 1 in {steps} shortcut steps")
    elif args.check is not None:
        if args.check < 1:
            parser.error("Use a positive bound")
        check(args.check)
    elif args.suffix is not None:
        s = args.suffix
        if not 1 <= len(s) <= 12 or set(s)-set("01"):
            parser.error("Use 1 to 12 binary digits")
        n, t = suffix(len(s), int(s, 2))
        print(f"{n:b} reaches 2^{t} in {len(s)} shortcut steps")
    else:
        for i, row in enumerate(levels(5 if args.depth is None else args.depth)):
            print(i, *row)
