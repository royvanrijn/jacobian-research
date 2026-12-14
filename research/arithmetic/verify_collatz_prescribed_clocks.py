"""Exact finite tests for prescribed Collatz clocks. Standard library only."""
from fractions import Fraction
from itertools import combinations
from math import comb


def trace(x, steps):
    path = [x]
    odds = []
    ordinary = [x]
    for i in range(steps):
        if x % 2:
            odds.append(i)
            x = 3*x+1
            ordinary.append(x)
        x //= 2
        path.append(x)
        ordinary.append(x)
    return path, odds, ordinary


def residue(a, m):
    return a.numerator * pow(a.denominator, -1, m) % m


def words(s, n):
    for cuts in combinations(range(1, s), n-1):
        times = cuts+(s,)
        yield tuple(b-a for a, b in zip((0,)+cuts, times))


def offset(word):
    v = Fraction(0)
    for e in reversed(word):
        v = (1+3*v)/(1 << e)
    return v


def inverse(u, word):
    for e in word:
        u, r = divmod((u << e)-1, 3)
        assert not r and u > 0 and u % 2
    return u


def test_words():
    total = split = even = 0
    for s in range(1, 17):
        for n in range(1, s+1):
            m = 3**n
            seen = set()
            for word in words(s, n):
                beta = offset(word)
                assert 0 < beta <= Fraction(3, 2)**n-1
                u = residue(beta, m)
                assert u % 3
                u += (u % 2)*m  # force an even target
                x = inverse(u, word)
                assert m*x == (u-beta)*(1 << s)
                path, odds, ordinary = trace(x, s)
                assert path[-1] == ordinary[-1] == u and len(ordinary) == s+n+1
                assert tuple(b-a for a, b in zip(odds, odds[1:]+[s])) == word[::-1]
                assert (u, x) not in seen
                seen.add((u, x))
                even += 1
                if n >= 2:
                    a = n//2
                    f, g = word[:a], word[a:]
                    term = Fraction(3**a, 2**sum(f))*offset(g)
                    assert offset(f)+term == beta
                    z = residue(beta, 9*m)
                    assert residue(z-term, 9*m) == residue(offset(f), 9*m)
                    assert (z-residue(term, 9*m)) % 3 != 0
                    split += 1
            assert len(seen) == comb(s-1, n-1)
            total += len(seen)
    return total, split, even


def low_rows(K):
    rows = []
    for p in range(1 << K):
        path, odds, _ = trace(p, K)
        y, r = path[-1], len(odds)
        assert 0 <= y < 3**r
        rows.append((y, r))
    for k in range(K+1):
        L = 1 << k
        for p in range(0, 1 << K, L):
            if all(a == rows[p] for a in rows[p:p+L]):
                yield k, p, *rows[p]


def legal(u, s, n):
    """Prune illegal inverse prefixes. No traversal of all binom(33,16) words."""
    if n == 0:
        if s == 0:
            yield u, ()
        return
    if u % 3:
        for e in range(1, s-n+2):
            v, r = divmod((u << e)-1, 3)
            if not r:
                for x, tail in legal(v, s-e, n-1):
                    yield x, (e,)+tail


def joined(H, N, K, u):
    W = Fraction(1 << H, 3**N)
    s = H-K
    rows = {}
    for k, p, y, r in low_rows(K):
        rows.setdefault(r, {}).setdefault(y, []).append((p, k))
    output = set()
    for r, group in rows.items():
        n = N-r
        if n <= 0:
            continue
        for v, word in legal(u, s, n):
            z, y = divmod(v, 3**r)
            if y not in group:
                continue
            beta = offset(word)
            j = z % 9
            target = u-Fraction(3**n*(y+3**r*j), 1 << s)
            assert residue(beta-target, 3**(N+2)) == 0
            for p, k in group[y]:
                base = p+(z << K)
                assert base > 0 and base % (1 << k) == 0
                assert (base, k) not in output
                output.add((base, k))
                for i in range(1 << k):
                    path, odds, full = trace(base+i, H)
                    assert path[K] == v and path[-1] == full[-1] == u
                    assert len(odds) == N and len(full) == H+N+1
                    assert abs(base+i-W*(u-beta)) < 1 << K
                    if i == 0:
                        assert all(a >= k for a in odds)
                    if i == (1 << k)-1:
                        assert odds[:k] == list(range(k))
    return output


def exhaustive():
    H, K = 16, 8
    table = {}
    for x in range(1, 1 << H):
        path, odds, _ = trace(x, H)
        if K in odds:
            table[x] = path[-1], len(odds), path[K], odds.index(K)
    checked = 0
    for u in (1, 2, 4, 5, 7, 8, 10, 11):
        for N in range(5, 12):
            expected = set()
            for x, entry in table.items():
                if entry[:2] != (u, N):
                    continue
                for k in range(K+1):
                    L = 1 << k
                    if x % L or any(table.get(x+i) != entry for i in range(L)):
                        break
                    expected.add((x, k))
            assert expected == {(x,k) for x,k in joined(H,N,K,u) if x < 1 << H}
            checked += len(expected)
    return checked


def first_hits():
    # Keep both total budgets fixed while changing the last inverse letter.
    H, N, K = 34, 17, 6
    total = blocks = even = 0
    for b in range(1, 121):
        if b % 3 == 0:
            continue
        e = next(i for i in range(3, 9) if (b << i) % 9 in (4, 7))
        u = ((b << e)-1)//3
        for x, k in joined(H-e, N-1, K, u):
            if x <= (b << K):
                continue
            prefix, departures, _ = trace(x, K)
            v, r = prefix[-1], len(departures)
            beta = u-Fraction(v*3**(N-1-r), 1 << (H-e-K))
            if beta > 2 or u <= beta*(1+3*b) or (x*3**N)*4 <= 3*b*(1 << H):
                continue
            for i in range(1 << k):
                path, odds, full = trace(x+i, H)
                assert len(odds) == N and path[-1] == full[-1] == b
                assert min(path[:-1]) > b and min(full[:-1]) > b
                assert Fraction(3,4)*b*(1 << H) < (x+i)*3**N < b*(1 << H)
                total += 1
            blocks += k > 0
            even += k > 0 and b % 2 == 0
    assert even > 0
    return total, blocks, even


if __name__ == "__main__":
    print("words, splits, even targets", test_words())
    print("exhaustive joined rows", exhaustive())
    print("first-arrival paths, nonsingleton rows, even-target rows", first_hits())
