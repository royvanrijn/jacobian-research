"""Construct common higher bits that synchronize arbitrary lists of low words."""
from argparse import ArgumentParser
from itertools import combinations
from verify_collatz_family_machine import shortcut, end_template, instantiate


def run(x, steps):
    count = 0
    for _ in range(steps):
        count += x & 1
        x = shortcut(x)
    return x, count


def merge(k, xs):
    """Return horizon K, filler bits w, endpoint y and common odd count r."""
    if k < 1 or not xs or not all(0 <= x < (1 << k) for x in xs):
        raise ValueError("Supply k-bit residues")
    states = [run(x, k) for x in xs]
    K, w = k, 0

    def append(i, bits, residue):
        # Prescribe the next low bits of trajectory i, using the odd slope.
        nonlocal states, K, w
        y, r = states[i]
        mod = 1 << bits
        j = (residue-y)*pow(3**r, -1, mod) % mod
        w += j << (K-k)
        K += bits
        updated = []
        for v, q in states:
            z, t = run(v+j*3**q, bits)
            updated.append((z, q+t))
        states = updated

    for other in range(1, len(xs)):
        start = K
        i, j = sorted((0, other), key=lambda h: states[h][1])
        delta = states[j][1]-states[i][1]
        while states[i][1] < states[j][1]:
            a, p = states[i]
            b, q = states[j]
            power = 3**(q-p)
            C = b-power*a
            # Odd C lets the lower count catch up. Otherwise use even
            # except when C has higher valuation than power-1.
            append(i, 1, int(C & 1 or C % (2*((power-1) & -(power-1))) == 0))
        assert K-start <= 7*delta//2
        if states[i][0] > states[j][0]:
            i, j = j, i
        while (gap := states[j][0]-states[i][0]):
            assert gap > 0 and states[i][1] == states[j][1]
            if gap == 1:
                append(i, 3, 4)
            elif gap % 2 == 0:
                append(i, 1, 0)
            else:
                append(i, 2, 1 if gap % 4 == 1 else 2)
            assert 0 <= states[j][0]-states[i][0] < gap
        assert K <= 53*start
        assert all(z == states[0] for z in states[:other+1])
    return K, w, *states[0]


def verify(k, xs, certificate):
    K, w, y, r = certificate
    assert 0 <= w < 1 << (K-k)
    for x in xs:
        for t in (0, 1, 7, 37):
            assert run(x+(w << k)+(t << K), K) == (y+t*3**r, r)


def example():
    xs = list(range(5, 64, 8))
    verify(6, xs, (21, 19200, 3845, 8))
    assert run(3845, 36)[0] == 1
    for x in xs:
        n = (19200 << 6)+x
        assert n == int('100101100000000'+format(x >> 3, '03b')+'101', 2)
        assert all(run(n, j)[0] > 1 for j in range(57))
    # Run the greedy procedure independently of the short example.
    return merge(6, xs)


def check_blocks(M=12):
    """Finite cylinder check. No floating point or asymptotic estimates."""
    from fractions import Fraction
    grid = 1 << M
    sums = [Fraction(0)]*grid
    costs = [Fraction(0)]*grid
    widths = (2, 4, 8, 16, 32)
    marked_sums = {L: [Fraction(0)]*grid for L in widths}
    for i in range(M+1):
        reps = {}
        row = []
        for x in range(1 << i):
            y, q = run(x, i)
            power = 3**q
            num = (y << i)-power*x
            key = q, num % power
            reps[key] = min(num, reps.get(key, num))
            row.append((num, key, power))
        for x in range(grid):
            num, key, power = row[x % (1 << i)]
            dist = (num-reps[key])//power
            assert costs[x] == Fraction(num, power)
            if dist:
                assert run(x+dist, i) == run(x, i)
                assert 3*dist <= sums[x]
            B = Fraction(1 << i, power)
            if not dist:
                for L in widths:
                    if B <= 2*L:
                        marked_sums[L][x] += B
            sums[x] += B
            if run(x, i)[0] % 2:
                costs[x] += B/3
    for L in widths:
        states = [run(x, M) for x in range(grid+2*L)]
        bad = [len(set(states[x:x+2*L])) > 1 for x in range(grid)]
        for x in range(grid):
            if states[x] not in states[x+1:x+L] and sums[x] >= L:
                assert marked_sums[L][x] >= L
            start = x-x % L
            if len(set(states[start:start+L])) > 1:
                assert bad[(x-L) % grid]
    print(grid, "residues checked for widths", widths)


def check():
    if not __debug__:
        raise SystemExit("Checks require assertions")
    check_blocks()
    count = 0
    for k in range(1, 8):
        for xs in combinations(range(1 << k), 2):
            verify(k, xs, merge(k, xs))
            count += 1
    for k in range(1, 4):
        for mask in range(1, 1 << (1 << k)):
            xs = [x for x in range(1 << k) if mask >> x & 1]
            verify(k, xs, merge(k, xs))
    K, w, y, r = example()
    verify(6, list(range(5, 64, 8)), (K, w, y, r))
    print(count, "pairs, 273 subsets, eight interior variations. Greedy horizon", K)
    # Unit replacement, common prefix, recovery by stripping trailing zeros.
    for n in range(1, 1001):
        p = n & -n
        b = n if n % 3 else 4*n+p
        assert b % 3 and b <= 5*n
        if b != n:
            assert run(b//p, 3)[0] == shortcut(n//p)
    total = 0
    for m in range(1, 40):
        if m % 3 == 0:
            continue
        seed = next((d, ((m << d)-1)//3) for d in range(4, 10)
                    if (m << d) % 9 in (4, 7))
        d, odd = seed
        for head in ('1', '101', '111'):
            template, D = end_template(head, format(388, '011b'), odd)
            for length in (D, D+1):
                N, t = instantiate(template, length)
                for i in range(4):
                    assert len(format(N+i, 'b')) == length
                    assert format(N+i, 'b').startswith(head)
                    assert (N+i) % 2048 == 388+i
                    val, q = run(N+i, 11)
                    assert (val, q) == (47+243*(N//2048), 5)
                    val = shortcut(val//(val & -val))
                    assert val//(val & -val) == template[0]
                    assert run(N+i, t+d)[0] == m
                    total += 1
    print(total, "completed paths checked")


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('pattern', nargs='?', help='low binary word, ? varies independently')
    args = parser.parse_args()
    if args.pattern is None:
        check()
    else:
        xs = [0]
        for c in args.pattern:
            if c not in '01?':
                parser.error('expected 0, 1 or ?')
            xs = [2*x+int(b) for x in xs for b in ('01' if c == '?' else c)]
        k = len(args.pattern)
        K, w, y, r = merge(k, xs)
        verify(k, xs, (K, w, y, r))
        print(len(xs), 'variations, horizon', K, 'odd steps', r)
        print('common bits above pattern', format(w, f'0{K-k}b') if K > k else '(empty)')
        print('common endpoint in binary', format(y, 'b'), '+ 3^'+str(r)+' times high part')
