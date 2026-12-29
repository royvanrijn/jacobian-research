"""Pfaffian checks, expander lift and linear-time decoder. Python 3.10+.

lift(s, seed, degree) samples the base Tanner graph. expand and decode work directly
on binary lists in check order. geometry is the separate, polynomial-cost
construction of the fixed adjacency graph and all reading sets as bit masks.
No prime search or coefficient oracle is used in this file.
"""
from collections import deque
from itertools import combinations
from random import Random


def parameters(checks):
    degree = len(checks[0])//2
    if degree not in (4, 12):
        raise ValueError("use the degree 4 or 12 family")
    return degree, 2*degree, degree-1


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b


def lift(s, seed, degree=12):
    """Variable of colour c and slot j has index c*s+j, starting at zero."""
    if s < 1:
        raise ValueError("positive lift size required")
    if degree not in (4, 12):
        raise ValueError("degree must be 4 or 12")
    rng = Random(seed)
    checks = []
    for _ in range(degree):
        cols = []
        for c in range(2*degree):
            col = list(range(c*s, (c+1)*s))
            rng.shuffle(col)
            cols.append(col)
        checks.extend(zip(*cols))
    return checks


def quartets(row, first):
    """first is the first of the fresh partial-sum coordinates."""
    m = len(row)//2-1
    left = row[0]
    for j in range(m):
        right = first+j if j < m-1 else row[-1]
        yield left, row[2*j+1], row[2*j+2], right
        left = right


def layout(checks):
    degree, _, m = parameters(checks)
    n = 2*len(checks)
    blocks = [q for i, row in enumerate(checks)
              for q in quartets(row, n+(m-1)*i)]
    copies = [[] for _ in range(degree*n//2)]
    for j, quad in enumerate(blocks):
        for i, v in enumerate(quad):
            copies[v].append(4*j+i)
    assert all(len(L) == (degree if v < n else 2) for v, L in enumerate(copies))
    links = [(a, b) for L in copies for a, b in zip(L, L[1:])]
    return blocks, copies, links


def valid(checks, word):
    return all(not sum(word[i] for i in row) % 2 for row in checks)


def expand(checks, word, merged=False):
    """Encode the partial parities and, by default, all distinct occurrences."""
    _, _, m = parameters(checks)
    if len(word) != 2*len(checks) or not valid(checks, word):
        raise ValueError("expected a base codeword")
    data = list(word)
    out = []
    for row in checks:
        x = word[row[0]]
        for j in range(m):
            a, b = word[row[2*j+1]], word[row[2*j+2]]
            out.extend((x, a, b, x ^ a ^ b))
            x ^= a ^ b
            if j < m-1:
                data.append(x)
        assert x == word[row[-1]]
    return data if merged else out


def flip(checks, received):
    """Return a base codeword or None on a detected stall. Linear work."""
    degree, _, _ = parameters(checks)
    x = list(received)
    incident = [[] for _ in x]
    bad = []
    for c, row in enumerate(checks):
        bad.append(sum(x[v] for v in row) % 2)
        for v in row:
            incident[v].append(c)
    wrong = [sum(bad[c] for c in ns) for ns in incident]
    # Prioritise the largest score. Ignore stale entries in constant time.
    buckets = [deque() for _ in range(degree+1)]
    for v, score in enumerate(wrong):
        buckets[score].append(v)
    while True:
        score = degree
        while score > degree//2 and not buckets[score]:
            score -= 1
        if score <= degree//2:
            break
        v = buckets[score].popleft()
        if wrong[v] != score:
            continue
        x[v] ^= 1
        for c in incident[v]:
            bad[c] ^= 1
            delta = 2*bad[c]-1
            for u in checks[c]:
                wrong[u] += delta
                if wrong[u] > degree//2:
                    buckets[wrong[u]].append(u)
    return None if any(bad) else x


def erase(checks, received):
    """Degree four. Close the set of suspect variables, then peel erasures."""
    n = len(received)
    incident = [[] for _ in received]
    marked = [False]*len(checks)
    for c, row in enumerate(checks):
        if sum(received[v] for v in row) % 2:
            marked[c] = True
        for v in row:
            incident[v].append(c)
    todo = deque(c for c, mark in enumerate(marked) if mark)
    seen = [0]*n
    while todo:
        for v in checks[todo.popleft()]:
            seen[v] += 1
            if seen[v] == 2:
                for c in incident[v]:
                    if not marked[c]:
                        marked[c] = True
                        todo.append(c)
    x = [None if seen[i] >= 2 else received[i] for i in range(n)]
    todo = deque(c for c, mark in enumerate(marked) if mark)
    while todo:
        row = checks[todo.popleft()]
        unknown = [v for v in row if x[v] is None]
        if len(unknown) == 1:
            v = unknown[0]
            x[v] = sum(x[j] for j in row if j != v) % 2
            todo.extend(incident[v])
    return x if None not in x and valid(checks, x) else None


def decode(checks, received, merged=False):
    """Ties become zero. Outside the guarantee a wrong codeword is possible."""
    degree, _, m = parameters(checks)
    n = 2*len(checks)
    if len(received) != (degree*n//2 if merged else 2*m*n):
        raise ValueError("wrong block length")
    if merged:
        x = received[:n]
    else:
        _, copies, _ = layout(checks)
        x = [int(sum(received[t] for t in L) > degree//2) for L in copies[:n]]
    y = erase(checks, x) if degree == 4 else None
    if y is None:
        y = flip(checks, x)
    return None if y is None else expand(checks, y, merged)


def reduce_row(pivots, x):
    while x and x.bit_length()-1 in pivots:
        x ^= pivots[x.bit_length()-1]
    if x:
        pivots[x.bit_length()-1] = x
    return x


def kernel(rows, universe):
    """Basis on the indicated coordinates, using the highest bit as pivot."""
    P = {}
    for x in rows:
        reduce_row(P, x & universe)
    basis = []
    order = sorted(P)
    for i in bits(universe):
        if i not in P:
            v = 1 << i
            for j in order:
                if (P[j] & v).bit_count() % 2:
                    v |= 1 << j
            basis.append(v)
    return basis


def generator(checks):
    """Start with colour pairs involving the last colour."""
    _, colors, _ = parameters(checks)
    n = 2*len(checks)
    s = n//colors
    block = (1 << s)-1
    rows = [(block << (s*i)) | (block << ((colors-1)*s)) for i in range(colors-1)]
    P = {}
    for y in rows:
        assert reduce_row(P, y) and valid(checks, [(y >> i) & 1 for i in range(n)])
    for v in kernel((sum(1 << i for i in row) for row in checks), (1 << n)-1):
        if reduce_row(P, v):
            rows.append(v)
    return rows


def encode(checks, message, merged=False):
    """Expand a binary message mask in the generator basis. Polynomial setup."""
    rows = generator(checks)
    if not 0 <= message < 1 << len(rows):
        raise ValueError("message outside the generator range")
    mask = 0
    for i in bits(message):
        mask ^= rows[i]
    return expand(checks, [(mask >> j) & 1 for j in range(2*len(checks))], merged)


def mv(A, w):
    """Apply a symmetric matrix to a bit vector."""
    y = 0
    for i in bits(w):
        y ^= A[i]
    return y


def cofactor(A, mask):
    K = kernel((A[i] for i in bits(mask)), mask)
    assert len(K) % 2 == 1
    return K[0] if len(K) == 1 else 0


def pf(A, mask):
    assert mask.bit_count() % 2 == 0
    P = {}
    return int(all(reduce_row(P, A[i] & mask) for i in bits(mask)))


def geometry(checks):
    """Return adjacency rows, supports, probe number and generator labels."""
    degree, colors, m = parameters(checks)
    n = 2*len(checks)
    gen = generator(checks)
    k = len(gen)
    labels = [0]*(degree*n//2)
    for i, row in enumerate(gen):
        for j in bits(row):
            labels[j] |= 1 << i
    blocks, _, _ = layout(checks)
    A = [0]*k

    def vertex(neighbours):
        v = len(A)
        A.append(neighbours)
        for i in bits(neighbours):
            A[i] |= 1 << v
        return v

    # The sum of the first 2b-1 basis rows is the all-one word.
    probe = vertex((1 << (colors-1))-1)
    tags, ties = [], []
    for j in range(m):
        t = []
        b = []
        for pivot in (0, 2*j+1, 2*j+2):
            t.append(vertex(sum(1 << i for i in t)))
            b.append(vertex((1 << pivot) | (1 << t[-1])))
        tags.append(t)
        ties.append(b)
    helpers = {}
    supports = []
    for h, quad in enumerate(blocks):
        j = h % m
        x, y, z, t = quad
        g = [labels[x], labels[y], labels[z]]
        label = g[0] ^ g[1] ^ g[2]
        assert labels[t] in (0, label) and label
        labels[t] = label
        piv = (0, 2*j+1, 2*j+2)
        assert [[(v >> l) & 1 for l in piv] for v in g] == [[1,0,0],[0,1,0],[0,0,1]]
        S = (1 << k)-1
        for i in range(k):
            if i in piv:
                continue
            v = (1 << i) | sum(((u >> i) & 1) << l for u, l in zip(g, piv))
            if v not in helpers:
                helpers[v] = vertex(v)
            S |= 1 << helpers[v]
        for l in range(m):
            count = 3 if l <= j else 1
            for a, b in zip(tags[l][:count], ties[l][:count]):
                S |= 1 << b
                if l != j:
                    S |= 1 << a
        # A separate disjoint edge per base check distinguishes even duplicate rows.
        if j == 0:
            a = vertex(0)
            b = vertex(1 << a)
            marker = (1 << a) | (1 << b)
        S |= marker
        a, b, c = (1 << i for i in tags[j])
        supports.extend((S | a, S | b, S | c, S | a | b | c))
    assert len(set(supports)) == 2*m*n and len(A) <= k+1+6*m+8*m*(k-3)+n
    return A, supports, probe, labels


def verify_geometry(checks):
    A, T, p, labels = geometry(checks)
    blocks, copies, links = layout(checks)
    k = p
    values = []
    for i, quad in enumerate(blocks):
        a, b, c, t = T[4*i:4*i+4]
        s = a & b & c
        assert t == a | b | c and all((v ^ s).bit_count() == 1 for v in (a, b, c))
        assert all(pf(A, v) for v in (s, a | b, b | c, c | a))
        w = [cofactor(A, v) for v in (a, b, c, t)]
        assert w[0] ^ w[1] ^ w[2] == w[3]
        assert [x & ((1 << k)-1) for x in w] == [labels[v] for v in quad]
        assert all((A[p] & x).bit_count() % 2 for x in w)
        values.extend(w)
    # Verify both surviving coefficients and every vanishing coefficient
    # of each long identity via Pf(U-i)=w_i and Pf(U+i)=(Aw)_i.
    for a, b in links:
        assert values[a] == values[b]
        diff = T[a] ^ T[b]
        assert not (values[b] | mv(A, values[b])) & diff
    # Check every input basis direction using the actual reading vectors.
    for i in range(k):
        basis_word = [(w >> i) & 1 for w in values]
        base = [basis_word[L[0]] for L in copies[:2*len(checks)]]
        assert expand(checks, base) == basis_word
    msg = (1 << (k-1)) + 3
    assert encode(checks, msg) == [(w & msg).bit_count() % 2 for w in values]
    assert encode(checks, msg, True) == [(v & msg).bit_count() % 2 for v in labels]
    P = {}
    for x in values:
        reduce_row(P, x)
    assert len(P) == k
    constraints = [sum(1 << i for i in range(t, t+4)) for t in range(0, len(T), 4)]
    constraints += [(1 << a) | (1 << b) for a, b in links]
    P = {}
    for x in constraints:
        reduce_row(P, x)
    assert len(T)-len(P) == k
    print(f"n={2*len(checks)}, k={k}, pool={len(A)}, {len(T)} readings,"
          f" {len(blocks)} quartets, {len(links)} links, factors"
          f" {min(t.bit_count() for t in T)+1}..{max(t.bit_count() for t in T)+1}")


def local_path(A, first, last, probe):
    """Expand a link into four-vertex moves without transmitting intermediate bits."""
    P = 1 << probe
    w = cofactor(A, first)
    assert w and w == cofactor(A, last)
    assert not P & (first | last) and (A[probe] & w).bit_count() % 2
    path = [first]
    while path[-1] != last:
        v = path[-1]
        diff = v ^ last
        i = diff & -diff
        for j in bits(diff ^ i):
            pair = i | (1 << j)
            u = v ^ pair
            if pf(A, u | P):
                assert cofactor(A, u) == w
                h = u & v
                if h == u or h == v:
                    z = w & -w
                    assert pf(A, h ^ z) and pf(A, (h | pair) ^ z)
                    assert not pf(A, h | i) and not pf(A, h | (pair ^ i))
                else:
                    assert not pf(A, h) and not pf(A, v | u)
                    assert pf(A, v | P) and pf(A, u | P)
                path.append(u)
                break
        else:
            raise AssertionError("no exchange")
    assert 2*(len(path)-1) == (first ^ last).bit_count()
    return path


def test_pivots():
    """Exhaust five vertices, including singular readings."""
    edges = list(combinations(range(5), 2))
    total = 0
    for m in range(1 << len(edges)):
        A = [0]*5
        for i in bits(m):
            a, b = edges[i]
            A[a] |= 1 << b
            A[b] |= 1 << a
        rows = {T: cofactor(A, T) for T in range(32) if T.bit_count() % 2}
        for P in range(32):
            if P.bit_count() % 2 or not pf(A, P):
                continue
            assert len({(w & ~P) | (mv(A, w) & P) for w in range(32)}) == 32
            for T, w in rows.items():
                assert not ((w & ~P) | (mv(A, w) & P)) & ~(P ^ T)
                total += 1
        for S in range(32):
            if S.bit_count() % 2:
                continue
            for x, y, z in combinations(bits(31 ^ S), 3):
                a, b, c = 1 << x, 1 << y, 1 << z
                assert (pf(A, S)*rows[S | a | b | c] ^ pf(A, S | a | b)*rows[S | c]
                        ^ pf(A, S | a | c)*rows[S | b] ^ pf(A, S | b | c)*rows[S | a]) == 0
    print(total, "pivot and reading pairs on all 1024 five-vertex graphs")


def test_decoding():
    checks = lift(4, 431)
    x = generator(checks)[-1]
    word = [(x >> i) & 1 for i in range(96)]
    for i in range(96):
        y = word.copy()
        y[i] ^= 1
        assert flip(checks, y) == word
    for merged in (False, True):
        full = expand(checks, word, merged)
        for i in range(len(full)):
            full[i] ^= 1
            received = decode(checks, full, merged)
            full[i] ^= 1
            assert received == full
    print("All single errors on one word at lengths 96, 576 and 2112")
    checks = lift(1024, 431)
    n = 2*len(checks)
    # Force four wrong base decisions by changing exactly half of each
    # selected bit's copies, and separately try dispersed errors.
    word = [1]*n
    x = expand(checks, word)
    _, copies, _ = layout(checks)
    y = x.copy()
    for v in (0, 1, 2, 3):
        for j in copies[v][:6]:
            y[j] ^= 1
    assert decode(checks, y) == x
    z = word.copy()
    for j in Random(431).sample(range(n), n//100):
        z[j] ^= 1
    assert flip(checks, z) == word
    print(f"n={n}: corrected 24 concentrated occurrence errors and {n//100} base errors in separate trials")


def run():
    test_pivots()
    for d, s in ((4, 4), (4, 12), (12, 1), (12, 2), (12, 4)):
        checks = lift(s, 431, d)
        verify_geometry(checks)
        A, supports, probe, _ = geometry(checks)
        links = layout(checks)[2]
        trials = links
        longest = max(len(local_path(A, supports[i], supports[j], probe))-1
                      for i, j in trials)
        print(f"Verified {len(trials)} local paths, maximum {longest} moves")
    test_decoding()
    checks = lift(1024, 431, 4)
    base = [1]*8192
    data = expand(checks, base)
    _, copies, _ = layout(checks)
    for count in (16, 40):
        z = data.copy()
        corrupted = base.copy()
        for i in Random(123).sample(range(len(base)), count):
            corrupted[i] = 0
            for j in copies[i][:2]:
                z[j] ^= 1
        result = erase(checks, corrupted)
        assert result == (base if count == 16 else None)
        assert decode(checks, z) == data
        print(f"n=8192: corrected {2*count} occurrence errors",
              "with peeling" if result is not None else "by flipping after a peeling stall")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run()
