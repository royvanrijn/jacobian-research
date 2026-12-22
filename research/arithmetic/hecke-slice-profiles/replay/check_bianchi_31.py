"""Integral 431 block over Q(sqrt(-31)), with an optional second relation count.
Run OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_31.py
Use --both to recompute the comparison count at discriminant -7 as well.
Needs GP, Sage 10.9, g++, M4RI and several GB of RAM. No saved matrix input.
"""

import ctypes as ct
import subprocess
import sys
import tempfile
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import check_bianchi_431 as seven
import numpy as np
from sage.all import (
    GF,
    PolynomialRing,
    QuadraticField,
    block_matrix,
    identity_matrix,
    matrix,
    vector,
)

K = QuadraticField(-31, "w0")
w = (1 + K.gen()) / 2


def xy(v):
    a, b = K(v).list()
    return (a - b, 2 * b)


def prod(a, b):
    return (a * K(b).conjugate()).trace()


def centre(a, b):
    return (a / K(b), 1 / K(b).norm())


base = [centre(0, 1)]
M = [matrix(K, [[0, -1], [1, 0]])]
for i, (c, r) in enumerate(
    [
        (3, w + 1),
        (w - 1, 3),
        (w, 3),
        (4, 1 + 2 * w),
        (w - 4, 1 + 2 * w),
        (3 + w, 2 * w - 3),
    ]
):
    for k in (r, -r):
        base.append(centre(k, c))
        t = k if not i else -k
        M.append(matrix(K, [[t, -(1 + t * k) / c], [c, -k]]))
for g in M:
    assert g.det() == 1 and all(a.is_integral() for a in g.list())


def T(z):
    return matrix(K, [[1, z], [0, 1]])


D = matrix(K, [[-1, 0], [0, 1]])
sig = [w / 2, (1 - w) / 2]


def shift(t):
    return t - xy(t)[0].floor() - w * xy(t)[1].floor()


idx = {shift(z): i for i, (z, r) in enumerate(base)}


def near(z, r, a, t):
    x, y = xy(z - a)
    for i in range(-4, 5):
        for j in range(-1, 3):
            b = a + x.floor() + i + (y.floor() + j) * w
            if b != z and (
                (b - z).norm() - r - t <= 0
                or ((b - z).norm() - r - t) ** 2 <= 4 * r * t
            ):
                yield b, t


def corners(z, r):
    ns = [b for a, t in base for b in near(z, r, a, t)] + [
        (z + d, r) for d in (1, -1, w, -w)
    ]
    v = set()
    for j, (a, t) in enumerate(ns):
        for b, u in ns[:j]:
            A, B = prod(a - z, 1), prod(a - z, w)
            C, E = prod(b - z, 1), prod(b - z, w)
            det = A * E - B * C
            if not det:
                continue
            f = a.norm() - t - z.norm() + r
            g = b.norm() - u - z.norm() + r
            x = (f * E - g * B) / det + w * (A * g - C * f) / det
            h = r - (x - z).norm()
            if all((x - p).norm() + h >= v0 for p, v0 in ns):
                v.add((x, h))
    return v


def apply(g, x=None):
    a, b, c, d = g.list()
    u, v = (a, c) if x is None else (a * x + b, c * x + d)
    return u / v if v else None


def geometry():
    # Bound every remaining primitive inequality on the vertices.
    heights = []
    for i, (z, r) in enumerate(base):
        V = corners(z, r)
        assert len(V) >= 3
        for x, h in V:
            if not h:
                assert any((x - s).is_integral() for s in sig)
                continue
            heights.append(h)
            assert 49 * h >= 2
            for a in range(-6, 7):
                for b in [-1, 0, 1]:
                    c = a + b * w
                    if not c or c.norm() * h > 1:
                        continue
                    l, t = xy(c * x)
                    for m in range(l.floor() - 2, l.floor() + 4):
                        for n in range(t.floor(), t.floor() + 2):
                            y = m + n * w
                            if (c * x - y).norm() + h * c.norm() < 1:
                                assert K.ideal(y, c).norm() != 1
    assert min(heights) * 49 == 2


I = identity_matrix(K, 2)
p = 431
N = 432**2
v = np.arange(N, dtype=np.int32)
inv = np.array([p] + [pow(i, -1, p) for i in range(1, p)], np.int32)


def coeff(x, r):
    a, b = xy(x)
    return int((a + r * b) % p)


def step(g, L=v):
    def one(l, r):
        a, b, c, d = [coeff(x, r) for x in g.list()]
        h = l != p
        t = h * l + 1 - h
        f = (a * h + c * t) % p
        u = (b * h + d * t) % p
        return np.where(f == 0, p, inv[f] * u % p)

    return 432 * one(L // 432, 206) + one(L % 432, 226)


def act(g, V):
    return [(sg, g * f, j) for sg, f, j in V]


def neg(V):
    return [(-sg, f, j) for sg, f, j in V]


S = M[0]
edges = {0: [(1, I, 0)]}


def comb(i, j, a, b):
    assert apply(M[i], sig[j] + a) == sig[j] + b
    return [(1, T(a), j + 1), (-1, M[i].inverse() * T(b), j + 1)]


for i, j, a, b in [
    (3, 0, -w, 0),
    (5, 1, 0, w - 1),
    (7, 0, 0, -w),
    (9, 1, 0, w - 1),
    (11, 0, 0, -w),
]:
    edges[i] = comb(i, j, a, b)
    edges[i + 1] = act(D, edges[i])
edges[1] = edges[11] + act(M[12] * T(-1), edges[9])
edges[2] = act(D, edges[1])
rels = [
    edges[0] + act(S, edges[0]) + [],
    edges[0] + act(S * T(-1), edges[0]) + act((S * T(-1)) ** 2, edges[0]),
]
for i in [1, 3, 5, 7, 9, 11]:
    rels.append(edges[i] + act(M[i].inverse(), edges[i if i == 1 else i + 1]))
rels.append(edges[7] + neg(comb(7, 1, w, -1)))
rels.append(
    neg(edges[0]) + edges[6] + act(M[5], edges[0]) + neg(act(S.inverse(), edges[4]))
)


def endpoints(V, ends=()):
    from collections import Counter

    C = Counter()
    for sg, g, j in V:
        C[apply(g)] -= sg
        C[apply(g, ([K(0)] + sig)[j])] += sg
    if ends:
        C[ends[0]] += 1
        C[ends[1]] -= 1
    assert not any(C.values()), C


for i, e in edges.items():
    endpoints(e, [None, base[i][0]])
for e in rels:
    endpoints(e)


def reduction():
    total = 0
    inds = []
    reps = []
    for j, g in enumerate([D] + [T(2 * s) * D for s in sig]):
        J = step(g)
        assert (J[J] == v).all()
        m = np.minimum(v, J)
        if not j:
            A = step(S)
            assert (m[A] == np.minimum(A, J[A])).all()
            sg = np.where(m <= m[A], 1, -1)
            m = np.minimum(m, m[A])
        else:
            sg = 1
        rep, ind = np.unique(m, return_inverse=True)
        inds.append((sg * (ind + total + 1)).astype(np.int32))
        reps.append(rep)
        total += len(rep)
    return total, inds, reps


total, inds, reps = reduction()


def rows(V):
    L = np.array([sg * inds[j][step(g)] for sg, g, j in V], np.int32).T
    # combine cancellations and duplicates in integral equations
    A = np.zeros_like(L)
    I0 = np.arange(N)
    for col in L.T:
        z = A == -col[:, None]
        y = z.any(1)
        A[z] = 0
        A[I0[~y], (A == 0).argmax(1)[~y]] = col[~y]
    A = A[np.any(A, axis=1)]
    if not len(A):
        return A
    A = np.take_along_axis(A, np.abs(A).argsort(axis=1), axis=1)
    A *= np.sign(A[:, -1:])
    return np.unique(A, axis=0)


def equations():
    blocks = []
    for v0 in rels:
        a = rows(v0)
        if len(a):
            print(len(a), np.bincount(np.sum(a != 0, 1)))
            blocks.append(np.pad(a, ((0, 0), (0, 8 - a.shape[1]))))
    return np.unique(np.vstack(blocks), axis=0)


def center_matrix(z):
    i = idx[shift(z)]
    return M[i] * T(base[i][0] - z)


# map ridge intersections
def neighbour(x, h, z, r):
    ns = [b for a, t in base for b in near(z, r, a, t)]
    u = [(p, t) for p, t in ns if (x - p).norm() + h == t]
    assert len(u) == 1
    return u[0]


def cycles():
    for i, (z, r) in enumerate(base):
        v = corners(z, r)
        ns = [b for a, t in base for b in near(z, r, a, t)]
        sides = set()
        for a, t in ns:
            u = frozenset((x, h) for x, h in v if (x - a).norm() + h == t)
            if len(u) > 1:
                assert len(u) == 2
                sides.add(u)
        assert len(sides) == len(v)
        for u in sides:
            (a, _b), (c, _d) = u
            x = (a + c) / 2
            h = r - (x - z).norm()
            q, vv = z, r
            g = I
            C = []
            seq = []
            for j in range(10):
                i0 = idx[shift(q)]
                t = q - base[i0][0]
                seq.append((i0, xy(t)))
                C += act(g.inverse() * T(t), edges[i0])
                L = center_matrix(q)
                g = L * g
                if apply(g) is None:
                    break
                z0 = apply(L)
                x = z0 - (x - q).conjugate() * L[1, 0].conjugate() / L[1, 0]
                assert (x - z0).norm() + h == vv
                q, vv = neighbour(x, h, z0, vv)
            assert apply(g) is None
            endpoints(C)
            yield seq, C


def canonical(e):
    from collections import Counter

    C = Counter()
    for s, g, i in e:
        A, B = apply(g), apply(g, ([K(0)] + sig)[i])
        if i == 0 and str(A) > str(B):
            A, B = B, A
            s = -s
        C[A, B] += s
    return {j: s for j, s in C.items() if s}


def additional_cycles():
    for seq, c in cycles():
        if not canonical(c):
            continue
        # all triangles and quads between principals must be carried by a translate of a listed relation
        found = False
        for s, g, i in c:
            for j, r in enumerate(rels):
                for t, b, h in r:
                    if i != h:
                        continue
                    for u in [I, T(2 * ([K(0)] + sig)[i]) * D]:
                        for l in [I, S] if not i else [I]:
                            v = act(g * u * l * b.inverse(), r)
                            if not canonical(c + v) or not canonical(c + neg(v)):
                                found = True
                                break
                        if found:
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                break
        if not found:
            rels.append(c)
            yield c


def extra_faces(Y, s):
    for C in additional_cycles():
        print("extra", len(C), flush=True)
        V = [sg * inds[j][step(g)] for sg, g, j in C]
        for i in range(0, N, 2048):
            Q = sum(
                np.sign(e[:, None]) * Y[abs(e) - 1]
                for l in V
                for e in [l[i : i + 2048]]
            )
            assert not (Q % (1 << s)).any()


def fold(A):
    J = np.concatenate(
        [np.zeros(1, np.int32)]
        + [abs(inds[k][(r % 432) * 432 + r // 432]) for r, k in zip(reps, [0, 2, 1])]
    )
    assert (J[J] == np.arange(total + 1)).all()
    print("fixed", np.count_nonzero(J == np.arange(total + 1)))

    def norm(A):
        X = np.sort(abs(A), axis=1)
        for i in range(A.shape[1] - 1):
            z = X[:, i] == X[:, i + 1]
            X[z, i : i + 2] = 0
        return np.sort(X, axis=1)

    B = norm(A)
    C = norm(J[abs(A)])

    def sides():
        # retain original orders for lifting, compress redundant rows mod 2
        _, i, idx = np.unique(B, axis=0, return_index=True, return_inverse=True)

        assert np.array_equal(B[i], np.unique(C, axis=0))
        # map to conjugate
        X = np.vstack([B, C])
        _, idx = np.unique(X, axis=0, return_inverse=True)
        JJ = i[idx[len(A) :]]
        assert np.array_equal(B[JJ], C)
        H = np.where((JJ >= np.arange(len(A))) & (idx[: len(A)] != 0))[0]
        assert len(H) * 2 - len(np.where(H == JJ[H])[0]) == len(i) - 1
        rows, cols = H, np.where(J[1:] >= np.arange(1, len(J)))[0] + 1
        inv = np.zeros(len(J), int)
        inv[cols] = np.arange(len(cols)) + 1
        inv[J[cols]] = inv[cols]
        G = inv[B[rows]].astype(np.int32)
        print("folded", G.shape, len(cols), flush=True)
        return rows, JJ[rows], cols, inv, G

    return J, *sides()


alg = r"""
#include<cstdint>
#include<vector>
#include<cassert>
extern "C" int indep(const uint8_t* y,int m,int n,int* ans){
 int w=(n+63)/64; std::vector<uint64_t> b(w*(n+1),0);
 uint64_t *a=&b[n*w];
 int r=0;
 for(int i=0;i<m;i++){
   for(int j=0;j<w;j++)a[j]=0;
   for(int j=0;j<n;j++)a[j>>6]|=uint64_t(y[i*n+j]&1)<<(j&63);
   for(int j=0;j<w;j++){
    while(a[j]){
     int s=j*64+__builtin_ctzll(a[j]); uint64_t *t=&b[s*w];
     if(!t[j]){
      for(int l=j;l<w;l++)t[l]=a[l];
      ans[r++]=i;
      if(r==n)return r;
      goto next;
     }
     for(int l=j;l<w;l++)a[l]^=t[l];
    }
   }
   next:;
 }
 return r;
}
extern "C" void mult(const uint8_t* x,const uint8_t*y,int m,int t,int n,uint8_t* a){
 std::vector<uint8_t> B(256*n);
 for(int j=0;j<t;j+=8){
   int l=(t-j>=8)?8:t-j;
   for(int k=1;k<(1<<l);k++){
    int u=k&(k-1),v=__builtin_ctz(k);
    for(int h=0;h<n;h++)B[k*n+h]=B[u*n+h]^y[(j+v)*n+h];
   }
   for(int i=0;i<m;i++){
    int k=0;
    for(int h=0;h<l;h++)k|=(x[i*t+j+h]&1)<<h;
    if(k) for(int h=0;h<n;h++)a[i*n+h]^=B[k*n+h];
   }
 }
}
"""
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder) / "fast.so"
    subprocess.run(
        ["g++", "-x", "c++", "-O3", "-shared", "-fPIC", "-", "-o", str(path)],
        input=alg,
        text=True,
        check=True,
    )
    fast = ct.CDLL(str(path))


def ptr(x):
    return ct.c_void_p(x.ctypes.data)


def indep(X):
    x = np.ascontiguousarray(X, np.uint8)
    z = np.empty(x.shape[1], np.int32)
    n = fast.indep(ptr(x), *x.shape, ptr(z))
    return z[:n]


def gf(X):
    return matrix(GF(2), (X % 2).tolist(), nrows=X.shape[0], ncols=X.shape[1])


def mul(X, Y):
    x, y = [np.ascontiguousarray(t, np.uint8) for t in (X, Y)]
    assert x.shape[1] == y.shape[0]
    z = np.zeros((len(x), y.shape[1]), np.uint8)
    fast.mult(ptr(x), ptr(y), len(x), len(y), z.shape[1], ptr(z))
    return z


def columns(A):
    J, R, partners, c, _, G = fold(A)
    assert G.shape == (132871, 8) and len(c) == 116859
    # Same PLUQ wrapper as the split -7 checker, now with eight entries per row.
    orig = seven.PLUQ
    assert orig.count("j<4;") == 1
    try:
        seven.PLUQ = orig.replace("j<4;", "j<8;")
        lib = seven.solver()
    finally:
        seven.PLUQ = orig
    k = lib.prepare(len(G), len(c), ptr(G))
    assert k == 616

    def solve(rhs=None):
        cols = rhs.shape[1] if rhs is not None else k
        X = np.empty((len(c), cols), np.uint8)
        if rhs is not None:
            rhs = np.ascontiguousarray(rhs, np.uint8)
        lib.compute(
            cols, ptr(X), ptr(rhs) if rhs is not None else None, int(rhs is None)
        )
        return X

    def value(B, Y):
        ans = np.zeros((len(B), Y.shape[1]), Y.dtype)
        for l in B.T:
            if Y.dtype == np.uint8:
                z = l != 0
                ans[z] ^= Y[abs(l[z]) - 1]
            else:
                ans += Y[abs(l) - 1] * np.sign(l[:, None])
        return ans

    def lift(v, d):
        V = np.empty((len(J) - 1, v.shape[1]), np.uint8)
        V[J[c] - 1] = v ^ d
        V[c - 1] = v
        return V

    def lk(d, t=0):
        y = t ^ value(A[R], lift(np.zeros_like(d), d))
        v = solve(y)
        err = np.vstack([d[J[c] == c], y ^ value(G, v)])
        return lift(v, d), err

    def system():
        K = solve()
        assert not value(G, K).any() and len(indep(K)) == k
        U, E = lk(K)
        L = indep(E)
        Z = gf(E[L])
        p = list(Z.pivots())
        H = np.zeros((k, len(L)), np.uint8)
        H[p] = np.array(Z[:, p].inverse(), np.uint8)
        V = np.array(Z.right_kernel().basis_matrix(), np.uint8)
        print("block", k, len(L), "extra", V.shape, flush=True)
        X = np.hstack([lift(K, np.zeros_like(K)), mul(U, V.T)])
        assert not value(A, X).any() and len(indep(X)) == X.shape[1]

        def sec(rhs):
            x, e = lk(solve(rhs[R] ^ rhs[partners]), rhs[R])
            return x ^ mul(U, mul(H, e[L]))

        return X, sec

    X, sec = system()
    assert X.shape == (233286, 658)
    s = np.ones(658, np.int32)
    Y = X.astype(np.int32)
    for j in range(1, 13):
        # Only height-j errors are new. Retain all earlier independent errors.
        active = np.flatnonzero(s == j)
        B = value(A, np.ascontiguousarray(Y[:, active]))
        assert not (B % (1 << j)).any()
        rhs = np.array((B >> j) & 1, np.uint8)
        del B
        if j == 1:
            Z = sec(rhs)
            E = rhs ^ value(A, Z)
        else:
            U = sec(rhs)
            Z[:, active] = U
            E[:, active] = rhs ^ value(A, U)
        L = gf(E[indep(E)]).echelon_form()
        p, u = list(L.pivots()), list(L.nonpivots())
        assert (s[u] == j).all()
        print("height", j, "up", len(u), np.bincount(s), flush=True)
        for a in u:
            for b, i in enumerate(p):
                if L[b, a]:
                    Y[:, a] += Y[:, i] << (j - s[i])
                    Z[:, a] ^= Z[:, i]
            Y[:, a] += Z[:, a].astype(np.int32) << j
        s[u] += 1
        order = s.argsort(kind="stable")
        s = s[order]
        Y = Y[:, order] % (1 << s)
        Z = Z[:, order].copy()
        E = E[:, order].copy()
    assert not (value(A, Y) % (1 << s)).any()
    return Y, s


@lru_cache(None)
def path(x):
    # [oo,x]
    if x is None:
        return []
    for i, s in enumerate(sig):
        if (x - s).is_integral():
            return [(1, T(x - s), i + 1)]
    good = []
    for i, (z, r) in enumerate(base):
        xx, yy = xy(x - z)
        b0 = round(yy)
        a0 = round(xx + (yy - b0) / 2)
        t = a0 + b0 * w
        d = (x - z - t).norm() / r
        if d < 1:
            good.append((d, i, t))
    assert good, x
    _, i, t = min(good)
    Y = apply(M[i], x - t)
    return act(T(t), edges[i]) + act(T(t) * M[i].inverse(), path(Y))


def mats(q, u):
    if u is None:
        yield matrix(K, [[q, 0], [0, 1]])
        for x in range(q):
            for y in range(q):
                yield matrix(K, [[1, x + w * y], [0, q]])
        return
    for a in range(-int(q**0.5) * 2, int(q**0.5) * 2 + 1):
        for b in range(int(q**0.5) + 1):
            t = a + b * w
            if t.norm() == q and (a + b * u) % q == 0:
                yield matrix(K, [[t, 0], [0, 1]])
                for x in range(q):
                    yield matrix(K, [[1, x], [0, t]])
                return
    lim = int((4 * q) ** 0.5) + 3
    for b in range(1, lim + 1):
        for a in range(-lim, lim + 1):
            for r in [0, 1]:
                if q == 2 and u != r:
                    continue
                t = [w, 1 - w][r]
                delta = 4 * a + b * t
                if (
                    delta.norm() != 4 * q
                    or (4 * a + b * (u if r == 0 else 1 - u)) % q != 0
                ):
                    continue
                g = matrix(K, [[2, t], [-b * t, 2 * (a + 2 * b)]])
                assert g.det() == delta
                y = 0 if q == 2 else ((u if r == 0 else 1 - u) * pow(2, -1, q)) % q
                g = g * T(-y)
                yield g * S
                for x in range(q):
                    yield g * T(x)
                return
    raise ValueError((q, u))


def image(Y, op, sel):
    m = len(Y.T)
    V = np.zeros((len(sel), m), np.int32)
    for j in range(3):
        i0 = sum(len(t) for t in reps[:j])
        y = np.where((sel >= i0) & (sel < i0 + len(reps[j])))[0]
        if not len(y):
            continue
        rows0 = reps[j][sel[y] - i0]
        x = ([K(0)] + sig)[j]
        U = np.zeros((len(y), m), np.int32)
        for g in mats(*op):
            ad = g.adjugate()
            terms = neg(path(apply(g))) + path(apply(g, x))
            endpoints(terms, [apply(g), apply(g, x)])
            for sign, b, t in terms:
                ii = inds[t][step(ad * b, rows0)]
                U += sign * np.sign(ii)[:, None] * Y[abs(ii) - 1]
        V[y] = U
    return V


def involution(Y, which, sel):
    # Normalising matrix of determinant pi and bottom row (431,pi).
    pi = [19 + 2 * w, 21 - 2 * w][which]
    X = np.zeros((len(sel), 16), np.int64)
    for j in range(3):
        off = sum(len(t) for t in reps[:j])
        for k0, index in enumerate(sel):
            if not off <= index < off + len(reps[j]):
                continue
            l = reps[j][index - off]
            row = [l // 432, l % 432]
            x = row[which]
            g = (
                matrix(K, [[pi, 0], [0, 1]])
                if x == 431
                else matrix(K, [[1, int(x)], [0, pi]])
            )
            L = step(g.adjugate(), np.array([l]))[0]
            row[1 - which] = [L // 432, L % 432][1 - which]
            row[which] = 0 if x == 431 else 431
            G = np.array([432 * row[0] + row[1]])
            terms = neg(path(apply(g))) + path(apply(g, ([K(0)] + sig)[j]))
            for sg, b, t in terms:
                i = inds[t][step(b, G)][0]
                X[k0] += sg * np.sign(i) * Y[abs(i) - 1]
    return X


def residual(q, u):
    return int(q == 2 or not (PolynomialRing(GF(q), "x")([-8, -1, 0, 1])).roots())


ops = [
    (3, None),
    (2, 0),
    (2, 1),
    (5, 2),
    (5, 4),
    (7, 3),
    (7, 5),
    (19, 6),
    (19, 14),
    (31, 16),
    (101, 38),
]


def inverse(H):
    A = np.array(gf(H).inverse(), np.int64)
    for _ in range(3):
        A = (2 * A - A @ H @ A) % 128
    assert np.array_equal(H @ A % 128, np.eye(len(A)))
    return A


def operators(Y, s):
    s0 = s
    m = 1 << np.minimum(s, 7)
    k = len(m)
    L = indep(Y)
    H = Y[L].astype(np.int64)
    X = inverse(H) @ image(Y, (3, None), L) % m
    assert not (m[:, None] * X % m).any()
    f = gf(X).charpoly()
    x = f.parent().gen() + 1
    assert f.valuation(x) == 16
    g = f // (x**16)
    print("degree", g.degree(), flush=True)

    # Nonnegative integer products below 658*(27*128)**2 < 2**53.
    def prod(A, B):
        return (A.astype(float) @ B.astype(float)).astype(np.int64) % m

    B = [np.eye(k, dtype=np.int64)]
    for _ in range(26):
        B.append(prod(B[-1], X))
    E = np.zeros_like(X)
    for t0 in reversed(range(0, len(g.list()), 26)):
        E = prod(E, B[-1])
        for i, t1 in enumerate(g.list()[t0 : t0 + 26]):
            if t1:
                E += B[i]
    for i in range(11):
        E = prod(E, E)
    assert not ((prod(E, E) - E) % m).any()
    ii = np.array(sorted([k - 1 - int(j) for j in gf(E[:, ::-1]).pivots()]))
    U = E[:, ii]
    mm = m[ii]
    print("block", len(ii), np.bincount(s0[ii]), flush=True)
    rr = np.array(gf(U).T.pivots(), int)
    V = inverse(U[rr]) @ E[rr] % m
    assert not ((U @ V - E) % m).any() and not ((V @ U - np.eye(len(ii))) % mm).any()
    assert not (m[:, None] * U % mm).any() and not (mm[:, None] * V % m).any()
    W = (Y.astype(float) @ U.astype(float)).astype(np.int64) % mm
    ind = L[list(gf(W[L]).T.pivots())]
    IV = inverse(W[ind])
    A = []
    for op in ops:
        R = IV @ image(W, op, ind) % mm
        assert not (mm[:, None] * R % mm).any() and not R[:-4, -4:].any()
        assert all(not ((R @ B - B @ R) % mm).any() for B in A)
        A.append(R)
    assert not ((A[0] - V @ X @ U) % mm).any()
    assert list(s0[ii]) == [1] * 6 + [2] * 2 + [4] * 2 + [6] * 2 + [13] * 4
    for which in range(2):
        R = IV @ involution(W, which, ind) % mm
        assert not (mm[:, None] * R % mm).any() and not R[:-4, -4:].any()
        assert all(not ((R @ B - B @ R) % mm).any() for B in A)
        assert not ((R @ R - np.eye(16, dtype=np.int64)) % mm).any()
        A.append(R)
    return np.array(A), mm


def run31():
    geometry()
    A = equations()
    assert A.shape == (264380, 8)
    Y, s = columns(A)
    extra_faces(Y, s)
    return operators(Y % 128, s)


# Galois data from the field, before any symbol computation.
def extended_section():
    # Keep one extra direction f before imposing the last linear equation.
    P = PolynomialRing(GF(2), names="a,b,x,y,z,h,f")
    a, b, x, y, z, h, f = P.gens()
    L = [(a + b + f, y), (x, a + b + f), (z, x + f), (y + f, z)]
    R = [(a + f, y + f), (x + f, a + f), (h + f, x + f), (y, h + f)]
    J = P.ideal(
        [i * l + j * k for A in [L, R] for (i, j), (k, l) in combinations(A, 2)]
        + [a * a]
    )
    basis = J.normal_basis()
    assert len(basis) == 32

    def mult(x):
        return matrix(
            GF(2),
            [
                [r.monomial_coefficient(y) for y in basis]
                for r in [J.reduce(x * t) for t in basis]
            ],
        )

    Z = mult(f).left_kernel().basis_matrix()
    assert Z.nrows() == 18
    for target in [13, 7, 0]:
        Z = (
            matrix(GF(2), [row for B in P.gens() for row in Z * mult(B)])
            .row_space()
            .basis_matrix()
        )
        assert Z.nrows() == target
    print("Extended section 32, annihilator ranks 18,13,7,0.")


def field():
    extended_section()
    from ast import literal_eval

    gp = r"""
 f=x^3-x-8; g=x^2-x+8; P=polcompositum(f,g)[1];
 B=bnfinit(P,1);F=bnfinit(g,1);
 print([B.disc,B.cyc,B.tu[1],bnfcertify(B),F.cyc,bnfcertify(F)]);
 w=nfisincl(g,P)[1]; y=nfisincl(f,P)[1];
 U=concat([-1,19+2*w],lift(B.fu));
 res(b,T)={forstep(i=1,7,2,if(idealval(B,b-i,T)>=3,return(i))); error("odd")};
 for(i=1,6,T=idealprimedec(B,2)[i]; print([res(2*w+1,T),res(2*y+1,T),apply(z->res(z,T),U)]));
 signread(b,T)={my(m=idealval(B,b,T)\2);if(nfmodpr(B,b/(-431)^m,T)^215==1,0,1)};
 for(i=1,4,T=idealprimedec(B,431)[i];if(T.e==2,print([nfmodpr(B,w,T),apply(z->signread(z,T),U)])));
 readt(b,T)={if(idealval(B,b,T),error("nonunit"));if(nfmodpr(B,b,T)^((T.p^T.f-1)/2)==1,0,1)};
 for(i=1,9,a=[[3,0],[5,2],[5,4],[7,3],[7,5],[19,6],[19,14],[31,16],[101,38]][i]; q=a[1]; V=select(T->q==3||idealval(B,w-a[2],T)>0,idealprimedec(B,q));print([a,apply(T->[T.f,apply(b->readt(b,T),U)],V)]))
"""
    p = subprocess.run(
        ["gp", "-fqs", "512M"], input=gp, text=True, capture_output=True, check=True
    )
    assert not p.stderr, p.stderr
    data = list(map(literal_eval, p.stdout.splitlines()))
    assert data[0] == [-5534005951, [3], 2, 1, [3], 1] and len(data) == 18
    print("Class groups", data[0], "residues", sorted(data[1:7]))
    P = PolynomialRing(GF(2), names="a,b,x,y,z,h")
    a, b, x, y, z, h = P.gens()

    def lin(bits):
        return sum((q for q, i in zip([a + x + y, b, x, y], bits) if i), P.zero())

    def local(t, mark):
        assert [i for u, i, v0 in sorted(data[1:7]) if u == t] == [1, 3, 7]

        def bits(vals):
            l, m, n = [
                lin([i in vals for i in v0]) for u, _, v0 in sorted(data[1:7]) if u == t
            ]
            return l + n, m + n, n

        e, f, d = bits([3, 7])
        i, j, g = bits([3, 5])
        assert g == b + x + y
        return [(d, f), (e, d), (mark, j), (i, mark)]

    L = local(1, z)
    R = local(3, h)
    assert L == [(a + b, y), (x, a + b), (z, x), (y, z)] and R == [
        (a, y),
        (x, a),
        (h, x),
        (y, h),
    ]
    signs = [lin(v0) for t, v0 in sorted(data[7:9])]
    assert signs == [a + b, a]
    T0 = []
    for (q, u), tt in data[9:]:
        assert [i for i, v0 in sorted(tt)] in ([3], [6], [1, 2])
        T0.append(lin(max(tt)[1]))
    assert T0 == [b, b, b, 0, 0, a + x + y + b, a + x + y, x, y]
    minors = [i * l + j * k for A in [L, R] for (i, j), (k, l) in combinations(A, 2)]
    J = P.ideal(minors + [a * a])
    assert b * b in J and a * a not in P.ideal(minors)
    basis = J.normal_basis()
    assert len(basis) == 18 and [
        sum(t.degree() == i for t in basis) for i in range(4)
    ] == [1, 6, 9, 2]
    print("Graded bound 1,6,9,2.")


def smith(H, n):
    # Rows normalised with pivots 2^s. The row at valuation s has order 2^(n-s).
    mod = 2**n
    V = H.copy() % mod
    B = []
    p = []
    s = []
    for i in range(n):
        while V.size and (V >> i & 1).any():
            a, b = divmod((V >> i & 1).argmax(), V.shape[1])
            z = V[a] * pow(int(V[a, b]) >> i, -1, mod) % mod
            V = np.delete(V, a, axis=0)
            V = (V - (V[:, b, None] >> i) * z) % mod
            B.append(z)
            p.append(b)
            s.append(i)
    return np.array(B), p, np.array(s)


def layers(U, L):
    sizes = []
    while len(L):
        sizes.append(len(L))
        L = (U[:, None] @ L).reshape(-1, *L.shape[1:]) % 2
        L = L[list(gf(L.reshape(len(L), -1)).pivot_rows())]
    return sizes


def kolength(X, s, n):
    # Minimal presentation over Z_2[[six or seven variables]] via H_1(2, variables).
    d = len(s)
    U = np.vstack([np.eye(d, dtype=np.int64)[None, :, :] * 2, X])
    l = len(U)
    t = np.zeros((l * (l - 1) // 2, d, l, d), np.int64)
    for k, (i, j) in enumerate(combinations(range(l), 2)):
        t[k, :, i, :] = U[j].T
        t[k, :, j, :] = -U[i].T
    _, _, e = smith((t * (1 << s)).reshape(-1, d * l), n)
    return int(l * sum(n - s) - (sum(n - s) - 1) - sum(n - e))


def span(X):
    return gf(np.array(X).reshape(len(X), -1)).row_space()


def central(A, m, Q, n):
    # Detect division by two inside the simultaneous commutant.
    N = gf((Q // ((1 << n) // m)).reshape(len(Q), -1)).left_kernel().basis_matrix()
    assert N.nrows() == 4
    H = (np.array(N, dtype=np.int64) @ Q.reshape(len(Q), -1)).reshape(-1, 16, 16) % (
        1 << n
    )
    assert not (H % (2 * ((1 << n) // m))).any()
    B = A * m[:, None] // m
    I = identity_matrix(GF(2), 16)
    D = []
    G = []
    for L, R in zip(A, B):
        D.append(gf(L).tensor_product(I) + I.tensor_product(gf(R.T)))
        C = L @ H - H @ R
        assert not (C % (1 << n)).any()
        G.append(gf((C // (1 << n)).reshape(len(H), -1).T))
    F = block_matrix([[d] for d in D])
    G = block_matrix([[d] for d in G])
    assert (F.rank(), F.augment(G).rank()) == (230, 234)
    print("Commutator ranks", F.rank(), F.augment(G).rank())


def binary_tests(rad, X):
    gens = list(map(gf, rad))
    I = identity_matrix(GF(2), 16)
    V = block_matrix([[t] for t in gens]).right_kernel().basis_matrix().T
    C = block_matrix(
        [[I.tensor_product(B) + B.transpose().tensor_product(I)] for B in gens]
    )
    Z = C.right_kernel()
    assert (V.ncols(), Z.dimension()) == (4, 25)
    for t in Z.basis():
        M = matrix(GF(2), 16, 16, t).T
        assert all(M * B == B * M for B in gens)
        assert M * V in (V, 0 * V)
    assert (gens[1] + gens[2]).rank() == 6
    # Compare the marked linear readings and all initial quadrics.
    R = list(map(gf, X))
    b, u, v, p, q, e, f, c, d, x, y, sign1, sign2 = R
    a = d + x + y
    z = u + b + x + y
    h = v + b + x + y
    B = [b, u, v, d, x, y]
    V2 = span([r * t for r in B for t in B])
    V3 = span([r * t * l for r in B for t in B for l in B])
    assert V2.dimension() == 11 and V3.dimension() == 2
    assert all(
        vector(t.list()) in V2
        for t in [p + b, q + b, e, f, c + d + b, sign1 + a + b, sign2 + a]
    )
    cols = [[(a + b, y), (x, a + b), (z, x), (y, z)], [(a, y), (x, a), (h, x), (y, h)]]
    assert all(
        vector(t.list()) in V3
        for t in [a * a]
        + [i * l + j * k for L in cols for (i, j), (k, l) in combinations(L, 2)]
    )


def verify(A, m, n):
    A = np.asarray(A, dtype=np.int64)
    m = np.array(m, dtype=np.int64)
    mod = 1 << n
    r = len(m)
    I = np.eye(r, dtype=np.int64)
    rad = np.array([X - int(gf(X).is_invertible()) * I for X in A]) % m
    if n == 7:
        assert all(
            not ((L - X + residual(*op) * I) % m).any() for L, X, op in zip(rad, A, ops)
        )
    spherical = rad[:11] if n == 7 else rad
    Q = I[None, :, :] * (mod // m)
    while True:
        H, p, s = smith(Q.reshape(-1, r * r), n)
        Q = H.reshape(-1, r, r)
        B = (spherical[:, None] @ Q).reshape(-1, r, r)
        G, _t, a = smith(np.vstack([Q, B]).reshape(-1, r * r), n)
        if sum(n - a) == sum(n - s):
            break
        Q = G.reshape(-1, r, r)
    expected = [0, 8, 2, 1, 1, 1, 1, 4] if n == 7 else [0, 17, 5, 2, 2, 0, 1, 1, 4]
    assert list(np.bincount(n - s)) == expected
    print("Image multiplicities", expected, "length", sum(n - s))
    assert gf((Q // (mod // m))[:, -4:, -4:].reshape(len(Q), -1)).rank() == 4

    def coords(V):
        V = V.reshape(-1, r * r) % mod
        out = []
        for a, b, z in zip(s, p, H):
            w = V[:, b, None] >> a
            out.append(w)
            V = (V - w * z) % mod
        assert not V.any()
        return np.hstack(out)

    # Coordinates also check that the tame involutions belong to the spherical span.
    X = coords(rad[:, None] @ Q).reshape(len(rad), len(Q), -1).transpose(0, 2, 1)
    Y = (Q >> s[:, None, None]) % 2
    J = gf(Y[:, -4:, -4:].reshape(len(Y), -1)).left_kernel().basis_matrix()
    Z = (np.array(J, dtype=np.int64) @ Y.reshape(len(Y), -1)).reshape(-1, r, r)
    L = layers(X, np.eye(len(Q), dtype=np.int64)[:, :, None])
    U = layers(rad, Y)
    W = layers(rad, Z)
    print("Radical dimensions", L, "finite kernel", U, "integral kernel", W)
    if n == 7:
        assert (L, U, W) == ([18, 17, 11, 2], [18, 12, 3], [14, 9, 3])
        binary_tests(rad, X)
        central(A, m, Q, n)
    else:
        assert (L, U, W) == ([32, 31, 24, 9], [32, 29, 19, 4], [28, 26, 19, 4])
    # Select a minimal set of algebra generators by multiplication on the ring.
    space = span((X[:, None] @ X % 2).reshape(-1, len(s), len(s)))
    gens = []
    for B in X:
        V = space + span([B])
        if V != space:
            gens.append(B)
            space = V
    assert len(gens) == n - 1
    # Truncate the actual cyclic factors of U, keeping its multiplication
    # tables. Recomputing a cohomology image at lower precision could lose classes.
    counts = [kolength(gens, np.maximum(s - n + i, 0), i) for i in range(1, n + 1)]
    assert counts == (
        [13, 14, 14, 14, 14, 15, 15] if n == 7 else [14, 15, 15, 15, 16, 16, 16, 16]
    )
    print("Relation counts by precision", counts)
    count = counts[-1]
    print(
        "Relative embedding dimension",
        len(gens),
        "minimal relations at precision",
        n,
        count,
    )
    assert count == len(gens) + 9


if __name__ == "__main__":
    field()
    verify(*run31(), 7)
    if "--both" in sys.argv:
        a, m7, _ = seven.operators()
        verify(a, m7, 8)
