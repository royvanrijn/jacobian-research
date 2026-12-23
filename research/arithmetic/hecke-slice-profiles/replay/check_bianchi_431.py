"""Integral Bianchi obstruction at (431) over Q(sqrt(-7)).
Run with sage -python check_bianchi_431.py (Sage 10.9, g++, M4RI).
All input is generated here. The temporary shared library stores one PLUQ
decomposition for all lifts. Each level is checked in the original equations.
"""

import ctypes as ct
import subprocess
import tempfile
from collections import Counter
from pathlib import Path
from time import time

import numpy as np
from sage.all import GF, QQ, PolynomialRing, QuadraticField, block_matrix, matrix
from sage.env import SAGE_LOCAL

PLUQ = r"""// Use a right inverse on the image, extended linearly to all RHS.
#include <m4ri/m4ri.h>
#include <cassert>
#include <cstdint>
static mzd_t *A,*T;
static mzp_t *p,*q;
static int r,n,m;
extern "C" int prepare(int a,int b,const int32_t *s){
 m=a;n=b;
 A=mzd_init(m,n);
 for(int i=0;i<m;i++)for(int j=0;j<4;j++){
    int c=abs(*s++)-1;
    if(c>=0) mzd_write_bit(A,i,c,!mzd_read_bit(A,i,c));
 }
 p=mzp_init(m);q=mzp_init(n);
 r=mzd_pluq(A,p,q,0); T=mzd_init_window(A,0,0,r,r);return n-r;
}
extern "C" void compute(int k,uint8_t *out,const uint8_t *rhs,int ker){
 mzd_t *B=mzd_init(m,k);
 if(ker){
   assert(k==n-r);
   for(int i=r;i<n;i++)mzd_write_bit(B,i,i-r,1);
   for(int i=0;i<r;i++)for(int j=0;j<k;j++)
     mzd_write_bit(B,i,j,mzd_read_bit(A,i,r+j));
 }else{
   for(int i=0;i<m;i++)for(int j=0;j<k;j++)mzd_write_bit(B,i,j,rhs[i*k+j]&1);
   mzd_apply_p_left(B,p);
 }
 auto b=mzd_init_window(B,0,0,r,k);
 if(!ker)mzd_trsm_lower_left(T,b,0);
 mzd_trsm_upper_left(T,b,0);
 if(!ker)for(int i=r;i<n;i++)for(int j=0;j<k;j++)mzd_write_bit(B,i,j,0);
 mzd_apply_p_left_trans(B,q);
 for(int i=0;i<n;i++)for(int j=0;j<k;j++)out[i*k+j]=mzd_read_bit(B,i,j);
 mzd_free_window(b);mzd_free(B);
}
"""


def solver():
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "pluq.so"
        subprocess.run(
            [
                "g++",
                "-x",
                "c++",
                "-O3",
                "-shared",
                "-fPIC",
                "-",
                "-o",
                str(path),
                "-I" + SAGE_LOCAL + "/include",
                "-L" + SAGE_LOCAL + "/lib",
                "-Wl,-rpath," + SAGE_LOCAL + "/lib",
                "-lm4ri",
            ],
            input=PLUQ,
            text=True,
            check=True,
        )
        return ct.CDLL(str(path))


def symbols():
    # Rows (1,r) on each projective line, with 431 coding infinity.
    # D is negation, W is the inversion matrix S. A tied sign gives 2f=0.
    p = 431
    N = (p + 1) ** 2
    v = np.arange(N)
    R, S = v // 432, v % 432
    i = np.array([p] + [pow(i, -1, p) for i in range(1, p)] + [0])

    def trans(x, A, B):
        return np.where(x == p, p, (x + A + B * np.array([42, 390])[:, None]) % p)

    def t(a, b):
        X, Y = trans(np.array([R, S]), a, b)
        return 432 * X + Y

    def d(x):
        return np.where(x == p, p, -x % p)

    D = 432 * d(R) + d(S)
    J = 432 * i[R] + i[S]
    W = D[J]
    rep, idx = np.unique(np.minimum.reduce([v, J, D, W]), return_inverse=True)
    sg = np.where(np.minimum(J, W) < np.minimum(v, D), -1, 1)
    n = len(rep)
    A = t(1, 0)[W]
    B = t(1, -1)[W]
    C = t(0, 1)[W][B]
    assert (A[A[A]] == v).all() and (C[C] == v).all()
    ind = sg * (idx + 1)

    def rows(*x):
        M = np.array(x).T.copy()
        M = np.take_along_axis(M, np.abs(M).argsort(axis=1), axis=1)
        M *= np.sign(M[:, -1:])
        return np.unique(M.astype(np.int32), axis=0)

    L = rows(ind, ind[A], ind[A[A]], 0 * v)
    M = rows(ind, ind[B], ind[C], ind[B[C]])
    I = ind[J] + ind
    U = np.unique(abs(I[I != 0])) // 2
    K = np.column_stack([U, U, U * 0, U * 0])
    H = np.vstack([L, M, K]).astype(np.int32)
    m = len(H)
    print("shape", m, n, len(L), len(M), len(K), flush=True)
    lib = solver()
    now = time()
    k = lib.prepare(m, n, ct.c_void_p(H.ctypes.data))
    print("nullity", k, "time", time() - now, flush=True)

    def solve(rhs=None):
        cols = rhs.shape[1] if rhs is not None else k
        X = np.zeros((n, cols), dtype=np.uint8)
        if rhs is not None:
            rhs = np.ascontiguousarray(rhs, dtype=np.uint8)
        lib.compute(
            cols,
            ct.c_void_p(X.ctypes.data),
            ct.c_void_p(rhs.ctypes.data) if rhs is not None else None,
            int(rhs is None),
        )
        return X

    def err(Y):
        return sum(Y[abs(l) - 1] * np.sign(l[:, None]) for l in H.T)

    assert (m, n, k) == (77774, 46658, 196)
    X = solve()
    assert not (err(X) % 2).any()

    assert np.array_equal(idx[D], idx) and np.array_equal(sg[D], sg)
    assert np.array_equal(idx[W], idx)

    # Freeze columns in increasing order of height. The cokernel errors
    # of frozen columns must participate in all subsequent eliminations.
    def piv(E):
        # Choose independent rows in numpy first.
        A = E.copy()
        rows = []
        for j in range(A.shape[1]):
            z = A[:, j].nonzero()[0]
            if len(z):
                pivot = A[z[0]].copy()
                rows.append(z[0])
                A[z] ^= pivot
        return matrix(
            GF(2), E[rows].tolist(), nrows=len(rows), ncols=E.shape[1]
        ).echelon_form()

    Y = X.astype(np.int32)
    s = np.ones(k, dtype=np.int32)
    for level in range(1, 15):
        E = err(Y) // (1 << s)
        Z = solve(E)
        D = ((E - err(Z)) % 2).astype(np.uint8)
        A = piv(D)
        frozen = list(A.pivots())
        up = list(A.nonpivots())
        print("level", level, "steps", len(up), np.bincount(s), flush=True)
        assert (s[up] == level).all()
        for j in up:
            for i, col in enumerate(frozen):
                if A[i, j]:
                    Y[:, j] += Y[:, col] << (level - s[col])
                    Z[:, j] ^= Z[:, col]
            Y[:, j] += Z[:, j].astype(np.int32) << level
        s[up] += 1
        order = s.argsort(kind="stable")
        s = s[order]
        Y = Y[:, order] % (1 << s)
        assert not (err(Y) % (1 << s)).any()

    assert gf(Y).rank() == 196
    return rep, idx, sg, Y, s


p = 431
K = QuadraticField(-7, "s")
u = (1 + K.gen()) / 2


def pair(a):
    x, y = K(a).list()
    return int(x - y), int(2 * y)


def coeff(a, r):
    x, y = pair(a)
    return (x + r * y) % p


inv = np.array([p] + [pow(i, -1, p) for i in range(1, p)])


def step(A, L):
    def one(l, r):
        a, b, c, d = [coeff(x, r) for x in A.list()]
        h = l != p
        v = h * l + 1 - h
        f = (a * h + c * v) % p
        g = (b * h + d * v) % p
        return np.where(f == 0, p, inv[f] * g % p)

    return 432 * one(L // 432, 42) + one(L % 432, 390)


def decom(alpha):

    yield matrix(K, [[1, 0], [0, alpha]])
    if alpha in QQ:
        residues = [x + y * u for x in range(int(alpha)) for y in range(int(alpha))]
    else:
        residues = range(int(alpha.norm()))
    for a in residues:
        A = matrix(K, [[alpha, -a], [0, 1]])
        x = K(a) / alpha
        while True:
            c, d = x.list()
            h = round(2 * d)
            q = round(c - QQ(h) / 2) + h * u
            yield A * matrix(K, [[1, q], [0, 1]])
            if x == q:
                break
            assert (x - q).norm() < 1
            A = A * matrix(K, [[q, 1], [1, 0]])
            x = 1 / (x - q)


def image(Y, a, sel, idx, sg):

    V = np.zeros((len(sel), Y.shape[1]), np.int32)
    for M in decom(a):
        l = step(M, sel)
        V += sg[l, None] * Y[idx[l], :]
    return V


def gf(A):
    return matrix(GF(2), (A % 2).tolist())


def traces(alpha):
    l = int(alpha.norm())
    if alpha in QQ:
        l = int(alpha)
    return (
        int(not (PolynomialRing(GF(l), "x")([-8, -1, 0, 1])).roots()) if l != 2 else 1
    )


def independent(Y):
    return (
        list(gf(Y[:2500]).T.pivots())
        if gf(Y[:2500]).rank() == Y.shape[1]
        else list(gf(Y).T.pivots())
    )


def operators(*, projected=False):
    rep, idx, sg, Y, s = symbols()
    ops = [
        K(3),
        u,
        1 - u,
        1 + 2 * u,
        3 - 2 * u,
        K(5),
        -1 + 2 * u,
        -5 + 2 * u,
        3 + 2 * u,
        -3 + 4 * u,
        -1 + 4 * u,
        -5 + 4 * u,
        1 + 4 * u,
    ]
    # Column j is computed on the unscaled symbol modulo its own order.
    # Embed the operator by multiplying column j by 256/m[j].
    Y = Y % 256
    s0 = s
    s = np.minimum(s, 8)
    k = Y.shape[1]
    m = 1 << s
    L = independent(Y)
    H = Y[L].astype(np.int64)

    def inverse(H):
        A = np.array(gf(H) ** (-1), dtype=np.int64)
        for i in range(3):
            A = (2 * A - A @ H @ A) % 256
        assert np.array_equal(H @ A % 256, np.eye(len(A)))
        return A

    h = inverse(H)
    T = [(h @ image(Y, a, rep[L], idx, sg)) % m for a in ops]
    for x in T:
        assert not (m[:, None] * x % m).any()
        assert not any(((x @ y - y @ x) % m).any() for y in T)

    E = np.eye(k, dtype=np.int64)
    for X, a in zip(T[:4], ops):
        f = gf(X).charpoly()
        u0 = f.parent().gen() - traces(a)
        b0 = u0 ** f.valuation(u0)
        g = f // b0
        e = g * (g.inverse_mod(b0))
        V = gf(X)
        e0 = e(V)
        # Evaluate an integral polynomial lift, preserve divisibility.
        A = np.zeros_like(E)
        for z in reversed(e.list()):
            A = A @ X % m
            if z:
                A += np.eye(k, dtype=np.int64)
        assert gf(A) == e0
        E = E @ A % m
    for i in range(8):
        E = (E @ E) % m
    assert not ((E @ E - E) % m).any()
    ii = np.array(sorted([k - 1 - int(j) for j in gf(E[:, ::-1]).pivots()]))
    U = E[:, ii]
    mm = m[ii]
    print("block", len(ii), np.bincount(s[ii]))
    rr = np.array(gf(U).T.pivots(), dtype=int)
    V = np.zeros((len(ii), k), dtype=np.int64)
    V[:, rr] = inverse(U[rr])
    V = V @ E % m
    assert not ((U @ V - E) % m).any() and not ((V @ U - np.eye(len(ii))) % mm).any()
    A = [V @ X @ U % mm for X in T]

    assert list(s0[ii]) == [1] * 18 + [2] * 4 + [3] * 2 + [4] * 2 + [7] * 2 + [15] * 4
    assert not (m[:, None] * U % mm).any() and not (mm[:, None] * V % m).any()
    assert all(not C[:-4, -4:].any() for C in A)
    assert gf(A[1] - A[2]).rank() == 18
    if projected:
        # Keep the actual localised symbol columns for further correspondences.
        return A, mm, (rep, idx, sg, Y.astype(np.int64) @ U % mm)
    return (
        A,
        mm,
        np.array([x - traces(a) * np.eye(32, dtype=np.int64) for x, a in zip(A, ops)])
        % 2,
    )


def local_check(rad):
    # Every commuting endomorphism acts by a scalar on the common socle.
    I = matrix.identity(GF(2), 32)
    gens = list(map(gf, rad))
    V = block_matrix([[t] for t in gens]).right_kernel().basis_matrix().T
    C = block_matrix(
        [[I.tensor_product(B) + B.transpose().tensor_product(I)] for B in gens]
    )
    Z = C.right_kernel()
    assert (V.ncols(), Z.dimension()) == (4, 39)
    for x in Z.basis():
        M = matrix(GF(2), 32, 32, x).T
        assert all(M * y == y * M for y in gens)
        assert M * V in (V, 0 * V)


def orders(L, m, bound=8):
    # lift to ambient 2^bound
    a = np.minimum(m, 2**bound)
    B = (np.array(L) * ((2**bound) // a)).reshape(len(L), -1)

    sizes = []
    for i in range(bound):
        q = 2 ** (bound - i)
        while B.size and np.any(B & 1):
            u, v = divmod((B & 1).argmax(), B.shape[1])
            z = B[u] * pow(int(B[u, v]), -1, q) % q
            B = np.delete(B, u, axis=0)
            B = (B - B[:, v, None] * z) % q
            sizes.append(bound - i)
        B >>= 1
    return sizes


def closure(X, m):
    L = [np.eye(len(m), dtype=np.int64)]
    S = [8]
    for A in L:
        for B in X:
            C = A @ B % m
            z = orders(L + [C], m)
            if sum(z) > sum(S):
                L.append(C)
                S = z
    return L, S


def row_basis(Y):
    return Y.reshape(-1, 32, 32)[list(gf(Y.reshape(-1, 1024)).pivot_rows())]


def traces_and_minors(rad):
    # The prime (1-u) has 2u+1 = 7 mod 8. The third and second
    # operators, in that order, give the two dyadic marks.
    R = list(map(gf, rad))
    b, v, t, e, A, zero, c, B, C, D, E, x, j = R
    a = A + x
    y = j + x
    z = t + x + c + y
    h = v + x + c
    G = [a, b, x, y, c, z, h]
    M = [(a + c, 0 * a), (x + c, a + c), (z, x), (y + c, z)]
    N = [(a + b + y + c, 0 * a), (x + y + c, a + b + y + c), (h, x + y), (y + c, h)]
    import itertools

    from sage.all import vector

    def spans(L):
        return matrix(GF(2), [q.list() for q in L]).row_space()

    def prod(M):
        return [i * l + j * k for (i, j), (k, l) in itertools.combinations(M, 2)]

    V3 = spans([i * j * k for i in G for j in G for k in G])
    V2 = spans(
        [i * j for i in G for j in G] + [matrix(GF(2), 32, 32, p) for p in V3.basis()]
    )
    print("ranks", V3.dimension(), V2.dimension())
    assert all(
        vector(GF(2), p.list()) in V2 for p in [e + A + b, zero, B + A, C + A + b, D, E]
    )
    assert all(vector(GF(2), p.list()) in V3 for p in prod(M) + prod(N) + [a * a])
    assert (V2.dimension(), V3.dimension()) == (24, 9)


def verify():
    X, m, rad = operators()
    local_check(rad)
    traces_and_minors(rad)
    L, O = closure(X, m)
    print("image exponents", Counter(O), "length", sum(O))
    assert Counter(O) == {1: 17, 2: 5, 3: 2, 4: 2, 6: 1, 7: 1, 8: 4}
    Q = row_basis(np.array(L))
    assert len(Q) == 32 and gf(Q[:, -4:, -4:].reshape(len(Q), -1)).rank() == 4
    Y = Q % 2
    for target in [31, 24, 9, 0]:
        Y = row_basis((rad[:, None] @ Y) % 2)
        assert len(Y) == target
    # Q generates the entire image by Nakayama. Compute exactly the
    # coefficient lattice for its 2-torsion, by successive inverse images.
    H = (Q * (256 // m)).reshape(32, -1)
    U = np.eye(32, dtype=np.int64)
    for j in range(7):
        assert not (U @ H % (1 << j)).any()
        adj = gf(U @ H // (1 << j))
        P = np.array(adj.left_kernel().basis_matrix(), dtype=np.int64)
        U = np.concatenate([P @ U, 2 * U[list(adj.pivot_rows())]]) % 256
    assert not (U @ H % 128).any()
    Z = gf(U @ H // 128)
    assert Z.rank() == 32
    Y = np.array(Z, dtype=np.int64).reshape(-1, 32, 32)
    assert len(row_basis((rad[:, None] @ Y) % 2)) == 29
    # The four free columns lift through 15, so detect the free restriction.
    J = gf(Y[:, -4:, -4:].reshape(len(Y), -1)).left_kernel().basis_matrix()
    Y = np.array(J * Z, dtype=np.int64).reshape(-1, 32, 32)
    for target in [28, 26, 19, 4]:
        assert len(Y) == target
        Y = row_basis((rad[:, None] @ Y) % 2)
    assert len(Y) == 0
    print(
        "mod 2 ranks 32,31,24,9,0.  Image[2] at precision 8 needs 32-29=3 generators."
    )
    print("Integral 2-torsion needs 28-26=2 generators.")


if __name__ == "__main__":
    verify()
