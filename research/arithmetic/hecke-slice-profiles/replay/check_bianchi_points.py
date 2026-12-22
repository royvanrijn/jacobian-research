"""Run sage -python check_bianchi_points.py. Inputs from check_bianchi_marks.py.

No marked Galois representation is assumed in the calculation. Check necessary
extension constraints, then a uniform reduction for all their solutions.
"""

import json
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, PolynomialRing, matrix, identity_matrix, block_diagonal_matrix


def read(d):
    path = Path(__file__).resolve().parents[1] / "data/bianchi-marks" / f"minus{d}.json"
    doc = json.loads(path.read_text())
    e = np.array(doc["exponents"])
    assert doc["unit"] == [1] + [0] * (len(e) - 1)
    return e, np.array(doc["products"])


def twist_obstruction():
    # Order of the 431 and dyadic primes is irrelevant.  Work with the
    # actual cubic compositum, including the ideal of ramification index 2.
    from ast import literal_eval
    from subprocess import run

    gp = r"""
f=x^3-x-8; g=x^2-x+2; P=polcompositum(f,g)[1]; B=bnfinit(P,1);
w=nfisincl(g,P)[1];
print([B.disc,B.cyc,bnfcertify(B)]);
for(i=1,4,T=idealprimedec(B,431)[i]; print([T.e,T.f,idealval(B,11+10*w,T),Vec(bnfisprincipal(B,T,0))]))
print(vecsort(Vec(apply(t->lift(t)%8,polrootspadic(g,2,20)))));
print(vecsort(Vec(apply(t->lift(t)%256,polrootspadic(f,2,32)))));
E=ellinit([1,0,0,0,-1]); print([E.disc,ellglobalred(E)[1],ellap(E,2)]);
"""
    proc = run(["gp", "-fqs", "512M"], input=gp, text=True, capture_output=True, check=True)
    assert not proc.stderr, proc.stderr
    a, *rows, o, roots, curve = map(literal_eval, proc.stdout.splitlines())
    assert a == [-63716023, [2], 1]
    assert sorted(rows) == [[1,1,0,[0]], [1,1,1,[0]], [2,1,0,[1]], [2,1,2,[1]]]
    assert [((11+10*i) % 8, i % 2) for i in o] == [(1, 1), (7, 0)]
    assert curve == [-431, 431, -1]
    assert roots == [59, 205, 248]
    for i, j in [(248, 205), (248, 59), (205, 59)]:
        num = i*i - j*j
        p = num & -num
        assert p in [1, 16] and (num // p) % 8 in [1, 7]
    print("-7: tame correction needs a single nonprincipal ramified prime")


def seven():
    e, c = read(7)
    assert e.tolist() == [8] * 4 + [7, 6, 4, 4, 3, 3] + [2] * 5 + [1] * 17
    # 8e6 as a sum of products of bounded torsion elements.
    t = 8*c[6, 6] + 2*c[10, 6] + c[12, 8] + 2*c[11, 8]
    t += sum(c[15, i] for i in [12, 14, 15, 16, 22])
    u = np.eye(32, dtype=int)[6]
    assert not ((t - 8*u) % (1 << e)).any()
    assert ((t - 8*u - c[12, 8]) % (1 << e)).any()
    print("-7: weighted torsion identity for 8e6")


E, C = read(31)
n = len(E)
assert E.tolist() == [7] * 4 + [6, 5, 4, 3, 2, 2] + [1] * 8
P = np.eye(n, dtype=int)
assert np.array_equal(C, C.transpose(1, 0, 2))
assert np.array_equal(C[0], P) and not C[4:, :, :4].any()
assert not (C[1:, 1:, 0] % 4).any()
assert not (C[1:, 1:, :4] % 2).any()
assert C[4, 4, 5] % 2 == 1 and C[4, 5, 5] % 2 == 0
indices = list(combinations_with_replacement(range(1, n), 2))
N = n + len(indices)


def bit(i, j):
    if min(i, j) == 0:
        return 0
    return 1 << (n + indices.index(tuple(sorted((i, j)))))


def row(v, i):
    return sum(bit(h, i) for h in range(1, n) if v[h] % 2)


def carry(a):
    assert not (a % (1 << E)).any()
    return sum(int((a[i] >> E[i]) % 2) << i for i in range(4, n))


def equations():
    # Bit zero of each equation is the constant. Remaining bits are d then f.
    for i in range(5):
        yield 2 << i
    yield (2 << 5) | 1
    for i in range(4, n):
        for j in range(1, n):
            yield carry(C[i, j] << E[i]) << 1
    for i, j, k in product(range(1, n), repeat=3):
        value = carry(C[i, j] @ C[:, k] - C[j, k] @ C[:, i])
        yield (value ^ row(C[i, j], k) ^ row(C[j, k], i)) << 1


def extensions():
    eq = list(equations())
    piv = {}
    for value in eq:
        while value > 1:
            j = value.bit_length() - 1
            if j not in piv:
                piv[j] = value
                break
            value ^= piv[j]
        assert value != 1
    assert N - len(piv) == 24
    for i in [0] + [j for j in range(1, N+1) if j not in piv]:
        v = 1 << i
        for j in sorted(piv):
            if (v & piv[j]).bit_count() % 2:
                v |= 1 << j
        assert all((v & x).bit_count() % 2 == 0 for x in eq)
        if i == 0:
            origin = v
        else:
            v ^= origin
        v >>= 1
        d = np.array([(v >> j) & 1 for j in range(n)])
        assert np.flatnonzero(d).tolist() in [[5, 7, 8, 11, 15], [5, 7, 8, 10, 11, 15]]
        f = np.zeros((n, n), dtype=int)
        for j, k in indices:
            f[j, k] = f[k, j] = int(bool(v & bit(j, k)))
        yield d, f


Y = np.array([4*P[0], *list(2*P[1:5]), P[5]+P[6], 2*P[6], *P[7:10], 2*P[10], *P[11:]])
H = np.array([[2, 0, 0, 2], [0, 1, 0, 6], [0, 0, 1, 5], [0, 0, 0, 8]])


def length(a, bits):
    # Length of the image modulo 2^bits by unit pivots.
    a = a.copy() % (1 << bits)
    size = 0
    while bits:
        while (a % 2).any():
            i, j = np.argwhere(a % 2)[0]
            s = pow(int(a[i, j]), -1, 1 << bits)
            a = (a - s*a[:, j, None]*a[i, None, :]) % (1 << bits)
            size += bits
        bits -= 1
        a //= 2
    return size


def gram():
    products = C[1:, 1:].reshape(-1, n)
    assert length(products, 1) == length(np.vstack([products, Y]), 1) == 11
    assert not (C[12:14, 5:]).any()
    assert not ((16*C[5, 1:]) % (1 << E)).any()
    for i, (d, f) in enumerate(extensions()):
        # Affine in the unknowns, including carries. d10 never enters the
        # four test vectors, and is the only variable additive bit.
        for j, support in [(4, [1, 3, 4]), (8, [2, 3]), (9, [1, 3]), (14, [1])]:
            v = (P[j] << (E[j]-1)) - d[j]*16*P[5]
            a = v @ C.transpose(1, 0, 2)
            assert not (a[1:] % (1 << E)).any()
            t = (v @ f + (a >> E) @ d) % 2
            assert np.flatnonzero(t[1:]).tolist() == [s-1 for s in support]
        assert np.array_equal(f[12, 5:], P[10, 5:])
        assert np.array_equal(f[13, 5:], (P[5]+P[6])[5:])
        w = d * (32 >> E)
        G = Y @ (C @ w + 32*f) @ Y.T % 64
        if not i:
            base = G
        assert np.array_equal(G, base)
        # Second check of the actual witness, independent of the pivots below.
        W = 2*(C @ (w + 8*P[7]) + 32*f)
        W[:4, :4] -= C[:4, :4, :4] @ [0, 23, 15, 2]
        assert W[0, 5] == 2 and length(W, 7) == 32
    changes = [Y @ C[:, :, j] @ Y.T * (64 >> E[j]) % 64 for j in range(6, n)]
    assert not any(t.any() for t in changes[2:])
    for t in [base, *changes[:2]]:
        assert not t[10:].any() and not (t % 4).any()
    print("-31: affine dimension 24, 11 products mod 2, witness image length 32")
    return [matrix(ZZ, (t[:10, :10] // 4).tolist()) for t in [base, *changes[:2]]]

def reduce_pairing():
    Z, A, B = gram()
    R = PolynomialRing(ZZ, names="a,b")
    a, b = R.gens()

    def trim(G, modulus=16):
        return G.apply_map(lambda x: R({p: c % modulus for p, c in R(x).dict().items()}))

    def split(G, i, s):
        assert trim(G[:, i], s).is_zero()
        v = (G[:, i] / s).change_ring(R)
        z = v[i, 0]
        assert trim(matrix(R, [[z-1]]), 2).is_zero()
        inv = sum((1-z)**j for j in range(4))
        T = identity_matrix(R, 10)
        T[:, i] = -inv*v
        T[i, i] = 1
        L = trim(T*G*T.T)
        assert all(not L[i, j] for j in range(10) if j != i)
        return L

    G = split(trim(Z + a*A + b*B), 4, 1)
    assert G[5, 5] == 4 + 8*a + 8*b
    I = identity_matrix(R, 10)
    L = matrix(R, [4*I[5], I[8], I[9] - 2*I[5]])
    T = block_diagonal_matrix(matrix(R, H.tolist()), identity_matrix(R, 6))
    assert trim(L*G*T.T).is_zero()
    assert abs(int(matrix(ZZ, H.tolist()).det())) == 16
    J = trim(L*G)[:, :4]
    rows = []
    for i, t in enumerate([4, 8, 2]):
        assert trim(J[i:i+1], t).is_zero()
        U = trim((J[i:i+1] / t).change_ring(R), 2)
        rows.append([int(x) for x in U.row(0)])
    # Exact constant minor on two columns, plus a third order-two row.
    # Check that the span has length at least four over any residue field.
    assert trim(J[0:1, :] + 2*J[2:3, :]).is_zero()
    assert matrix(GF(2), rows[1:]).rank() == 2
    W = split(trim(T*G*T.T), 5, 4)
    T = identity_matrix(R, 10)
    T[1, 7] = T[2, 7] = 1
    W = trim(T*W*T.T)
    M = matrix(R, [[0, 6+8*a, 2+8*a, 0], [6+8*a, 1+4*a+8*b, 2+8*a, 0],
                   [2+8*a, 2+8*a, -4, 0], [0, 0, 0, 0]])
    small = 8*matrix(R, [[a, b+1], [b+1, b+1]])
    assert W == trim(block_diagonal_matrix(M, W[4:6, 4:6], small, matrix(R, 2, 2)))
    print("Symbolic orthogonal reductions over Z[a,b] modulo 16 passed")


def free_part():
    # The simple unit eigenspace of multiplication by e2/2 on the overorder.
    m = C[:4, :4, :4]
    t = m[2].copy()
    t[0] *= 2
    assert not (t[:, 0] % 2).any()
    t[:, 0] //= 2
    assert not (t % 2).any()
    assert matrix(GF(2), (t//2).tolist()).charpoly().list() == [0, 0, 0, 1, 1]
    F = H @ np.diag([2, 1, 1, 1])
    points = []
    for i, j, k in product(range(0, 64, 2), range(2, 64, 4), range(0, 64, 2)):
        v = np.array([1, i, j, k])
        if not ((m @ v - np.outer(v, v)) % 128).any():
            points.append(tuple(v % 32))
            assert (F @ v % 32).tolist() == [16, 0, 16, 16]
    assert set(points) == {(1, 28, 18, 6)}
    D = (F @ m.transpose(2, 0, 1) @ F.T)[:, *np.triu_indices(4)].T
    V = D @ np.array([[0, 0, 0], [0, 1, 10], [1, 10, 13], [0, 0, 1]])
    assert not (V % [2, 4, 8]).any()
    V //= [2, 4, 8]
    x = np.array([1, 0, 1, 1])
    U = np.column_stack([V, np.outer(x, x)[np.triu_indices(4)]]) % 2
    assert U.T.tolist() == [[0,0,0,0,1,0,0,0,0,0], [0,1,0,0,0,1,0,0,0,0],
                             [1,0,1,0,0,0,0,1,0,0], [1,0,1,1,0,0,0,1,1,1]]
    assert length(U, 1) == 4
    assert (V @ [12, 8, 0] % 16).tolist() == [0,8,8,0,4,8,0,0,0,0]
    assert (8*V[:, 0] % 16).tolist() == [0,0,0,0,8,0,0,0,0,0]
    M = np.array([0,6,2,0,9,2,0,-4,0,0])
    assert ((M - D @ [0,23,15,2] // 2) % 16).tolist() == [0,0,0,0,0,8,0,0,0,0]
    print("Free order: saturated rank four, residual length at least two")


if __name__ == "__main__":
    twist_obstruction()
    seven()
    reduce_pairing()
    free_part()
