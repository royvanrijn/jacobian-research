"""Finite graph checks for HECKE_SHA_TABLES.md. No arithmetic input required."""
from collections import Counter
from itertools import combinations, product

RIGHT = ((3, 1, 2, 1), (1, 2, 3, 1), (3, 3, 3, 2), (2, 3, 1, 1))
MESSAGES = list(product(range(4), repeat=4))


def check_projections():
    # Binary irreducibles of degrees one to five, including their top bit.
    for d, modulus in enumerate((3, 7, 11, 19, 37), 1):
        q = 1 << d

        def mul(a, b):
            out = 0
            while b:
                if b & 1:
                    out ^= a
                b >>= 1
                a <<= 1
                if a & q:
                    a ^= modulus
            return out

        rows = [[v] + [u ^ mul(i, v) for i in range(q)]
                for u, v in product(range(q), repeat=2)]
        for a, b in combinations(zip(*rows), 2):
            assert len(set(zip(a, b))) == q*q
    print("Pairwise projections over fields of sizes 2 through 32 passed")


def array(message):
    x = [a % 2 for a in message]
    y = [a // 2 for a in message]
    u, v = x[0] ^ x[1], x[2] ^ x[3]
    d, e = x[0] ^ x[2], x[1] ^ x[3]
    sys = [(b, b ^ a) for a, b in zip(x, y)]
    tails = []
    word = [b for pair in sys for b in pair]
    for g, correction in zip(zip(*RIGHT), (0, 2, 3, 1)):
        low = sum(a*b for a, b in zip(g, x)) % 2
        R = (sum(a*c + (a//2)*b for a, b, c in zip(g, x, y)) % 2) ^ x[correction]
        tails.append((R, R ^ low))
        t = sum(a*b for a, b in zip(g, message)) % 4
        word.extend((t//2, (t//2) ^ (t % 2)))
    cross = [[1, u, v, 0, 0]]
    for i, (a, b) in enumerate(((0, 1), (0, 1), (3, 2), (3, 2))):
        cross.append([d if i < 2 else e, tails[a][i % 2], tails[b][i % 2], *sys[i]])
    return cross, word


def colour(z):
    x = [a % 2 for a in z]
    return (x[0] ^ x[1]) + 2*(x[2] ^ x[3])


def bit(block, c):
    return int(bool(c) and bool(block & (1 << (c-1))))


def assignment():
    pairs = list(combinations(range(24), 2))
    options = {c: [(a, b) for a, b in pairs if not c or bit(a, c) != bit(b, c)]
               for c in range(4)}
    assert Counter(map(colour, MESSAGES)) == {c:64 for c in range(4)}
    for size, n in enumerate((144, 216, 252), 1):
        for colours in combinations(range(1, 4), size):
            assert len(set().union(*(options[c] for c in colours))) == n
    owners = {}

    def add(z, seen):
        for pair in options[colour(z)]:
            if pair in seen:
                continue
            seen.add(pair)
            if pair not in owners or add(owners[pair], seen):
                owners[pair] = z
                return True
        return False

    for z in MESSAGES:
        assert add(z, set())
    assert len(owners) == len(MESSAGES)
    return {z: (b, a) if bit(a, colour(z)) else (a, b) for (a, b), z in owners.items()}


def build():
    graph = [[0]*104 for _ in range(104)]
    supports = {}

    def edge(a, b, value):
        graph[a][b] = graph[b][a] = value

    for r, c in product(range(96, 100), range(100, 104)):
        edge(r, c, 1)
    for c, block in product(range(4), range(24)):
        u, v = c % 2, c//2
        for j in range(4):
            edge(96+c, 4*block+j, bit(block, c)*[u, v, 0, 0][j])
            edge(100+c, 4*block+j, [u, u, v, v][j])
    for z, (a, b) in assignment().items():
        M, _ = array(z)
        R = [96+colour(z)] + [4*a+i for i in range(4)]
        C = [100+M[1][0]+2*M[3][0]] + [4*b+i for i in range(4)]
        for i, j in product(range(1, 5), repeat=2):
            edge(R[i], C[j], M[i][j])
        supports[z] = (R, C)
    return graph, supports


def kernel(graph, support):
    A = [[graph[i][j] for j in support] for i in support]
    return [v for v in product(range(2), repeat=len(A))
            if all(sum(a*b for a, b in zip(r, v)) % 2 == 0 for r in A)]


def verify():
    graph, supports = build()
    pairs = [(i, j) for i in range(1, 5) for j in (3, 4)]
    pairs += [(1, 1), (2, 1), (1, 2), (2, 2), (3, 2), (4, 2), (3, 1), (4, 1)]
    private, seen, zero = set(), Counter(), 0
    for z in MESSAGES:
        R, C = supports[z]
        M, word = array(z)
        assert not any(graph[a][b] for a, b in combinations(R, 2))
        assert M == [[graph[i][j] for j in C] for i in R]
        for (i, j), b in zip(pairs, word):
            pair = tuple(sorted((R[i], C[j])))
            private.add(pair)
            support = [R[i], C[j]] + ([R[0], C[0]] if j < 3 else [])
            seen.update(combinations(sorted(support), 2))
            K = kernel(graph, support)
            assert len(K) == 1 << (2*(1-b))
            if not b:
                zero += 1
                # Projection of the plane to the designated pair is invertible.
                assert len({v[:2] for v in K}) == 4
    assert len(private) == 4096 and zero == 2048
    assert all(seen[p] == 1 for p in private)
    for block in range(8):
        probe = (4*block, 4*block+1)
        assert seen[probe] == 0 and len(kernel(graph, probe)) == 4
    print("104 vertices, 4096 readings, 2048 independent plane wedges, 8 probes")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_projections()
    verify()
