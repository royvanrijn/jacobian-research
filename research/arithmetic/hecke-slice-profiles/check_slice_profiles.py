#!/usr/bin/env python3
"""Exact checks for the slice-rank results on mod-2 Hecke local factors.

Usage: python3 check_slice_profiles.py [--limit D] [--full]

Only the Python standard library (3.10 or later) and the JSON files in data/ are used.
Every check is an exact computation over F_2 on explicit multiplication tables.  Lines
marked PASS were recomputed here; lines marked RECORDED repeat a stored number that this
run did not recompute.  Random choices use fixed seeds and only supply witnesses: a
functional attaining a rank, or elements known to lie in every tight ideal.

Conventions: basis index 0 is the unit; an element or a functional is an integer bit mask
over basis indices; M[i][j] is the mask of b_i*b_j.  For a functional lam the slice is the
symmetric form B(x,y) = lam(xy).

--limit D   recompute full profiles when dim m^2 <= D (default 16)
--full      recompute every stored profile (several minutes for dimensions 24 and 26)
"""
import argparse
import fractions
import itertools
import json
import os
import random
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
failures = []


def report(name, ok, detail=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("  " + detail if detail else ""), flush=True)
    if not ok:
        failures.append(name)


def recorded(text):
    print("RECORDED  " + text, flush=True)


def load(*parts):
    with open(os.path.join(DATA, *parts), encoding="utf-8") as handle:
        return json.load(handle)


# ---------------------------------------------------------------- linear algebra over F_2

def rank(rows):
    piv = {}
    for v in rows:
        while v:
            h = v.bit_length() - 1
            p = piv.get(h)
            if p is None:
                piv[h] = v
                break
            v ^= p
    return len(piv)


def echelon(vectors):
    """Basis of the span with distinct leading bits, leading bits descending."""
    piv = {}
    for v in vectors:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return [piv[h] for h in sorted(piv, reverse=True)]


def reduced_echelon(vectors):
    """The reduced echelon basis; it depends only on the span."""
    basis = echelon(vectors)
    for a in range(len(basis)):
        lead = basis[a].bit_length() - 1
        for b in range(len(basis)):
            if b != a and basis[b] >> lead & 1:
                basis[b] ^= basis[a]
    return basis


def coords(basis, v):
    """Coordinates of v in an echelon basis with descending leading bits."""
    c = 0
    for k, b in enumerate(basis):
        if v >> (b.bit_length() - 1) & 1:
            v ^= b
            c |= 1 << k
    if v:
        raise ValueError("vector outside the span")
    return c


def parity(x):
    return x.bit_count() & 1


def kernel_of(vectors, images):
    """Basis of the combinations of the vectors whose images cancel, for an additive image map."""
    piv, ker = {}, []
    for tag, img in zip(vectors, images):
        while img:
            h = img.bit_length() - 1
            if h in piv:
                a, b = piv[h]
                img ^= a
                tag ^= b
            else:
                piv[h] = (img, tag)
                break
        else:
            ker.append(tag)
    return ker


def complement(sub, sup):
    """Vectors of sup that extend a basis of span(sub) to a basis of span(sub + sup)."""
    piv = {}
    out = []
    for x, keep in [(v, False) for v in sub] + [(v, True) for v in sup]:
        v = x
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                if keep:
                    out.append(x)
                break
    return out


def intersect(A, B, width):
    """Basis of the intersection of two spans (Zassenhaus)."""
    piv, out = {}, []
    for v in [(a << width) | a for a in A] + [b << width for b in B]:
        while v >> width:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
        else:
            if v:
                out.append(v)
    return echelon(out)


def combine(basis, c):
    out = 0
    while c:
        low = c & -c
        out ^= basis[low.bit_length() - 1]
        c ^= low
    return out


def compose(P, Q):
    """Matrices as lists of columns: the columns of P after Q."""
    return [combine(P, col) for col in Q]


# ---------------------------------------------------------------- algebras

def mul(M, a, b):
    out = 0
    while a:
        low = a & -a
        row = M[low.bit_length() - 1]
        x = b
        while x:
            bit = x & -x
            out ^= row[bit.bit_length() - 1]
            x ^= bit
        a ^= low
    return out


def slice_rank(M, lam, idx=None):
    idx = range(len(M)) if idx is None else idx
    return rank([sum(1 << c for c, j in enumerate(idx) if parity(M[i][j] & lam)) for i in idx])


def structure(M):
    """Invariants of a table, or None if it is not a unital commutative associative local algebra
    whose maximal ideal is spanned by b_1, ..., b_{n-1}."""
    n = len(M)
    if any(len(row) != n for row in M):
        return None
    if any(M[0][i] != 1 << i or M[i][0] != 1 << i for i in range(n)):
        return None
    if n == 1:
        return {"n": 1, "e": 0, "nil": 0, "t": 1, "hilb": [1], "m2": [], "powers": [[]]}
    if any(M[i][j] != M[j][i] or M[i][j] >> n for i in range(n) for j in range(n)):
        return None
    if any(M[i][j] & 1 for i in range(1, n) for j in range(1, n)):
        return None
    for i in range(1, n):
        for j in range(i, n):
            x = M[i][j]
            for k in range(1, n):
                if mul(M, x, 1 << k) != mul(M, 1 << i, M[j][k]):
                    return None
    m = [1 << i for i in range(1, n)]
    powers = [echelon(m)]
    while powers[-1]:
        if len(powers) > n:
            return None                       # the maximal ideal is not nilpotent
        powers.append(echelon([mul(M, a, b) for a in powers[-1] for b in m]))
    dims = [len(p) for p in powers]
    socle_rows = [sum(M[i][j] << (c * n) for c, j in enumerate(range(1, n))) for i in range(1, n)]
    return {"n": n, "e": dims[0] - dims[1], "nil": len(dims) - 1, "t": (n - 1) - rank(socle_rows),
            "hilb": [1] + [dims[k] - dims[k + 1] for k in range(len(dims) - 1)], "m2": powers[1],
            "powers": powers}


def brute_profile(M):
    n = len(M)
    count = Counter(slice_rank(M, lam) for lam in range(1 << n))
    return [count.get(r, 0) for r in range(n + 1)]


def gram_distribution(M, inv, limit):
    """Number of mu in (m^2)^* by the rank of G_mu(x,y) = mu(xy) on m, including mu = 0.
    Returns None when dim m^2 exceeds the limit."""
    n = len(M)
    W = inv["m2"]
    d2 = len(W)
    if d2 > limit:
        return None
    G = [[0] * (n - 1) for _ in range(d2)]
    for a in range(n - 1):
        for b in range(n - 1):
            c = coords(W, M[a + 1][b + 1])
            k = 0
            while c:
                if c & 1:
                    G[k][a] |= 1 << b
                c >>= 1
                k += 1
    dist = Counter({0: 1})
    cur = [0] * (n - 1)
    for step in range(1, 1 << d2):
        g = G[(step & -step).bit_length() - 1]
        cur = [x ^ y for x, y in zip(cur, g)]
        dist[rank(cur)] += 1
    return dist


def profile_from(n, e, dist):
    """The reduction formula: 1 functional of rank 0, 1 of rank 1, 2(2^e-1) of rank 2 and
    2^(e+1) of rank r+2 for each nonzero mu with rank G_mu = r."""
    out = [0] * (n + 1)
    out[0], out[1], out[2] = 1, 1, 2 * (2 ** e - 1)
    for r, c in dist.items():
        c -= r == 0
        if c:
            out[r + 2] += c * 2 ** (e + 1)
    return out


# ---------------------------------------------------------------- algebras with Hilbert function (1,4,3)

GL4 = [g for g in itertools.product(range(1, 16), repeat=4) if rank(list(g)) == 4]
PAIRS = [(i, j) for i in range(4) for j in range(i, 4)]


def canonical_key(M, inv):
    """For m^3 = 0 and Hilbert function (1,4,3) the algebra is determined up to isomorphism by
    the GL_4-orbit of the three-dimensional space of forms mu(vw) on m/m^2.  The key is the
    least reduced echelon basis of that space, inside F_2^10, over all of GL_4(F_2)."""
    if inv["hilb"] != [1, 4, 3]:
        raise ValueError("Hilbert function is not (1,4,3)")
    W = inv["m2"]
    V, seen = [], list(W)
    for i in range(1, len(M)):
        if rank(seen + [1 << i]) > len(seen):
            V.append(1 << i)
            seen.append(1 << i)
    T = [[coords(W, mul(M, V[i], V[j])) for j in range(4)] for i in range(4)]
    P = [[0] * 16 for _ in range(16)]
    for x in range(16):
        for y in range(16):
            v = 0
            for i in range(4):
                if x >> i & 1:
                    for j in range(4):
                        if y >> j & 1:
                            v ^= T[i][j]
            P[x][y] = v
    best = None
    for g in GL4:
        raw = [P[g[i]][g[j]] for i, j in PAIRS]
        key = tuple(sorted(reduced_echelon([sum((raw[r] >> k & 1) << r for r in range(10)) for k in range(3)])))
        if best is None or key < best:
            best = key
    return best


# ---------------------------------------------------------------- tight ideals

def forced_core(M, T, lams):
    """A square-zero ideal J inside every square-zero subspace of m of dimension T that contains the socle,
    over every extension field, with a basis of X = {x in m : x^2 = 0, xJ = 0} modulo J.

    Starting from the socle, two rules are iterated.  An element of X that kills X is added.  If a slice
    restricted to X/J has rank 2(dim X/J - (T - dim J)), its radical is added.  X is a subspace because
    squaring is additive in characteristic 2."""
    n = len(M)
    m = [1 << i for i in range(1, n)]

    def killed(J):
        return kernel_of(m, [mul(M, a, a) | sum(mul(M, a, b) << ((k + 1) * n) for k, b in enumerate(J)) for a in m])

    J = echelon(kernel_of(m, [sum(mul(M, a, b) << (k * n) for k, b in enumerate(m)) for a in m]))
    while True:
        before = len(J)
        X = killed(J)
        J = echelon(J + kernel_of(X, [sum(mul(M, a, b) << (k * n) for k, b in enumerate(X)) for a in X]))
        comp = complement(J, killed(J))
        y, d = len(comp), T - len(J)
        if d > 0:
            pr = [[mul(M, a, b) for b in comp] for a in comp]
            add = []
            for lam in lams:
                rows = [sum(parity(lam & pr[i][j]) << j for j in range(y)) for i in range(y)]
                ker = kernel_of([1 << i for i in range(y)], rows)
                if y - len(ker) == 2 * (y - d):
                    add += [combine(comp, c) for c in ker]
            J = echelon(J + add)
        if len(J) == before:
            return J, comp


def isotropic_subspaces(pr, d, width, cap):
    """All d-dimensional subspaces of F_2^y on which the vector-valued alternating form pr vanishes.
    Each is produced once, by its basis with decreasing lowest bits that is reduced at those bits.
    Candidates come from solving the orthogonality conditions, so every visited node is an isotropic
    subspace.  Returns None if more than cap nodes are visited."""
    y = len(pr)
    found = []
    nodes = 0

    def pairing(j, W):
        out = 0
        for k, w in enumerate(W):
            out |= combine(pr[j], w) << (k * width)
        return out

    def rec(W, pivots, minp):
        nonlocal nodes
        if len(W) == d:
            found.append(W)
            return
        need = d - len(W)
        for p in range(minp - 1, need - 2, -1):
            cols = [p] + [j for j in range(p + 1, y) if j not in pivots]
            ker = kernel_of([1 << j for j in cols], [pairing(j, W) for j in cols])
            lead = [v for v in ker if v >> p & 1]
            if not lead:
                continue
            rest = [v for v in ker if not v >> p & 1] + [v ^ lead[0] for v in lead[1:]]
            for c in range(1 << len(rest)):
                nodes += 1
                if nodes > cap:
                    raise OverflowError
                rec(W + [lead[0] ^ combine(rest, c)], pivots | {p}, p)

    try:
        rec([], frozenset(), y)
    except OverflowError:
        return None
    return found


def quotient_coordinates(J, comp):
    """Coordinates modulo span(J) in the basis comp, or None outside span(J + comp)."""
    piv = {}
    for vec, tag in [(v, 0) for v in J] + [(c, 1 << i) for i, c in enumerate(comp)]:
        while vec:
            h = vec.bit_length() - 1
            if h in piv:
                vec, tag = vec ^ piv[h][0], tag ^ piv[h][1]
            else:
                piv[h] = (vec, tag)
                break

    def coordinates(v):
        tag = 0
        while v:
            h = v.bit_length() - 1
            if h not in piv:
                return None
            v, tag = v ^ piv[h][0], tag ^ piv[h][1]
        return tag

    return coordinates


def pencil_operator(pr, width):
    """For a two-dimensional space of alternating forms on F_2^y with a nondegenerate member w0 and w1 a
    member of least rank among the others: the sorted ranks of the three members, the rank of the operator T
    with w1(x,y) = w0(Tx,y), and whether T^2 = 0.  None if the space is not of that kind."""
    y = len(pr)
    flat = echelon([sum(sum((pr[i][j] >> bit & 1) << j for j in range(y)) << (i * y) for i in range(y))
                    for bit in range(width)])
    if len(flat) != 2:
        return None

    def rows(f):
        return [f >> (i * y) & ((1 << y) - 1) for i in range(y)]

    members = [flat[0], flat[1], flat[0] ^ flat[1]]
    ranks = [rank(rows(f)) for f in members]
    full = [f for f, r in zip(members, ranks) if r == y]
    if not full:
        return None
    G0 = rows(full[0])
    G1 = rows(min((f for f in members if f != full[0]), key=lambda f: rank(rows(f))))
    aug = [G0[i] | 1 << (y + i) for i in range(y)]
    for c in range(y):
        p = next(i for i in range(c, y) if aug[i] >> c & 1)
        aug[c], aug[p] = aug[p], aug[c]
        for i in range(y):
            if i != c and aug[i] >> c & 1:
                aug[i] ^= aug[c]
    inverse = [a >> y for a in aug]
    Tt = [combine(inverse, g) for g in G1]            # rows of G1 * G0^(-1), the transpose of T
    return sorted(ranks), rank(Tt), not any(combine(Tt, r) for r in Tt)


# ---------------------------------------------------------------- 1. orders in Z^4 reduced mod 2

def lattice_algebra(gens):
    """Multiplication table mod 2 of the order with the given Z-basis, componentwise product."""
    n = len(gens)
    F = fractions.Fraction

    def solve(v):
        A = [[F(gens[j][i]) for j in range(n)] + [F(v[i])] for i in range(n)]
        for c in range(n):
            p = next(r for r in range(c, n) if A[r][c] != 0)
            A[c], A[p] = A[p], A[c]
            A[c] = [x / A[c][c] for x in A[c]]
            for r in range(n):
                if r != c and A[r][c] != 0:
                    A[r] = [x - A[r][c] * y for x, y in zip(A[r], A[c])]
        return [A[i][n] for i in range(n)]

    M = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            c = solve([a * b for a, b in zip(gens[i], gens[j])])
            if any(x.denominator != 1 for x in c):
                raise ValueError("not an order")
            M[i][j] = sum(1 << k for k in range(n) if int(c[k]) % 2)
    return M


def presentation(products):
    """Basis 1,a,b,c,d,w1,w2,w3; products maps a pair of generators to the index of a w."""
    M = [[0] * 8 for _ in range(8)]
    for i in range(8):
        M[0][i] = M[i][0] = 1 << i
    name = {"a": 1, "b": 2, "c": 3, "d": 4}
    for key, w in products.items():
        i, j = name[key[0]], name[key[1]]
        M[i][j] = M[j][i] = 1 << (4 + w)
    return M


PRESENTATIONS = {"A": {"aa": 2, "cc": 2, "ad": 3, "bc": 1},
                 "B": {"aa": 1, "bd": 1, "ab": 2, "cd": 2, "ad": 3},
                 "C": {"ad": 1, "bd": 2, "cd": 3}}        # C is F_2[u1,u2,u3]/(u)^2 tensor F_2[d]/(d^2)


def presentation_map(M, gens, products):
    """The images in the table M of the basis 1,a,b,c,d,w1,w2,w3 of a presentation when a,b,c,d go to gens,
    or None unless this is an isomorphism of algebras: a bijective linear map that respects all products of
    basis elements."""
    P = presentation(products)
    name = {"a": 0, "b": 1, "c": 2, "d": 3}
    w = {}
    for key, k in sorted(products.items()):
        w.setdefault(k, mul(M, gens[name[key[0]]], gens[name[key[1]]]))
    images = [1] + list(gens) + [w[1], w[2], w[3]]
    if len(M) != 8 or len(gens) != 4 or rank(images) != 8:
        return None
    if any(combine(images, P[i][j]) != mul(M, images[i], images[j]) for i in range(8) for j in range(8)):
        return None
    return images


# ---------------------------------------------------------------- forms on V and the operators relating them

def gram(M, comp, lam):
    """Rows of the Gram matrix on V, in the basis comp, of the slice of the functional lam."""
    return [sum(parity(lam & mul(M, a, b)) << j for j, b in enumerate(comp)) for a in comp]


def slice_space(M, comp):
    """Echelon basis of the space of all slices restricted to V, as flattened Gram matrices."""
    y = len(comp)
    pr = [[mul(M, a, b) for b in comp] for a in comp]
    return echelon([sum(sum((pr[i][j] >> bit & 1) << j for j in range(y)) << (i * y) for i in range(y))
                    for bit in range(len(M))])


def form_operator(G0, G1):
    """Columns of the operator T with w1(x,y) = w0(Tx,y), for Gram rows G0 of a nondegenerate symmetric form
    w0 and G1 of a symmetric form w1; None if w0 is degenerate."""
    y = len(G0)
    aug = [G0[i] | 1 << (y + i) for i in range(y)]
    for c in range(y):
        p = next((i for i in range(c, y) if aug[i] >> c & 1), None)
        if p is None:
            return None
        aug[c], aug[p] = aug[p], aug[c]
        for i in range(y):
            if i != c and aug[i] >> c & 1:
                aug[i] ^= aug[c]
    inverse = [a >> y for a in aug]
    return [combine(inverse, g) for g in G1]              # rows of G1 * G0^(-1), the columns of T


def twisted(G0, op):
    """Flattened Gram matrix of the form w0(op x, y)."""
    y = len(G0)
    return sum(combine(G0, col) << (i * y) for i, col in enumerate(op))


def in_span(basis, v):
    try:
        coords(basis, v)
    except ValueError:
        return False
    return True


def hyperbolic_model(M, J, comp, w):
    """Checks the witness that V, with its slices, is the module A + A^* over A = F_2[a,b]/(ab, b^2, a^3):
    basis e, ae, a^2 e, be, f, af, z = a^2 f = bg, g with bf = ag = 0; one slice w0 pairs (e,z), (ae,af),
    (a^2 e,f), (be,g) and nothing else; every slice on V is w0(c x, y) with c in the span of 1, a, a^2, b.
    Returns the operators of a and b on V, or None."""
    y = len(comp)
    coordinates = quotient_coordinates(J, comp)
    if y != 8 or (w["a"] | w["b"]) & 1:
        return None
    a = [coordinates(mul(M, w["a"], v)) for v in comp]
    b = [coordinates(mul(M, w["b"], v)) for v in comp]
    e, f, g = (coordinates(w[k]) for k in "efg")
    if None in a + b + [e, f, g]:
        return None
    basis = [e, combine(a, e), combine(a, combine(a, e)), combine(b, e), f, combine(a, f), combine(a, combine(a, f)), g]
    if rank(basis) != 8:
        return None
    to_a = {0: 1, 1: 2, 4: 5, 5: 6}
    to_b = {0: 3, 7: 6}
    if any(combine(a, basis[i]) != (basis[to_a[i]] if i in to_a else 0) for i in range(8)):
        return None
    if any(combine(b, basis[i]) != (basis[to_b[i]] if i in to_b else 0) for i in range(8)):
        return None
    G0 = gram(M, comp, w["functional"])
    pairs = {(0, 6), (1, 5), (2, 4), (3, 7)}
    if any(parity(combine(G0, basis[i]) & basis[j]) != ((i, j) in pairs or (j, i) in pairs)
           for i in range(8) for j in range(8)):
        return None
    space = slice_space(M, comp)
    identity = [1 << j for j in range(8)]
    members = [twisted(G0, op) for op in (identity, a, compose(a, a), b)]
    if len(space) != 4 or rank(members) != 4 or not all(in_span(space, m) for m in members):
        return None
    return a, b


def split_model(M, J, comp, w):
    """Checks the witness that the operators w0^(-1) w, for w a slice on V, form the algebra spanned by
    1, E, T, T^2 with E an idempotent of rank 6, T = w0^(-1) w1 = TE, T^3 = 0, rank T = 4 and rank T^2 = 2.
    Then V = EV + (1+E)V with EV free of rank 2 over F_2[T]/(T^3) and (1+E)V a plane on which the
    operators are scalars.  Returns E and T, or None."""
    y = len(comp)
    G0 = gram(M, comp, w["functional0"])
    T = form_operator(G0, gram(M, comp, w["functional1"]))
    E = form_operator(G0, gram(M, comp, w["functional_idempotent"]))
    if y != 8 or T is None:
        return None
    T2 = compose(T, T)
    if compose(E, E) != E or rank(E) != 6 or compose(T, E) != T or compose(E, T) != T:
        return None
    if rank(T) != 4 or rank(T2) != 2 or any(compose(T, T2)):
        return None
    space = slice_space(M, comp)
    members = [twisted(G0, op) for op in ([1 << j for j in range(8)], E, T, T2)]
    if len(space) != 4 or rank(members) != 4 or not all(in_span(space, m) for m in members):
        return None
    return E, T


def f4_split_model(M, J, comp, w):
    """Checks the witness for level 36191.  Four functionals give slices w0, wZ, wS, wT on V with w0
    nondegenerate and operators Z, S, T.  E = Z^3 is an idempotent of rank 4 with Z = ZE and Z^2 + Z + E = 0,
    so Z generates a field F_4 on EV.  S and T vanish on EV and S^2 = T^2 = ST = 0.  Every slice on V is
    w0(C x, y) with C in the span of 1, E, Z, S, T.  On (1+E)V the classes of e, Se, Te, f, g, Sf are a basis
    with Tg = Sf and Tf = Sg = 0, and w0 pairs e with Sf, Se with f, Te with g and nothing else: the
    module C + C^* over C = F_2[s,t]/(s,t)^2 with its hyperbolic form.  Returns E, Z, S, T, or None."""
    y = len(comp)
    if y != 10:
        return None
    coordinates = quotient_coordinates(J, comp)
    G0 = gram(M, comp, w["functional0"])
    Z = form_operator(G0, gram(M, comp, w["functional_z"]))
    if Z is None:
        return None
    S = form_operator(G0, gram(M, comp, w["functional_s"]))
    T = form_operator(G0, gram(M, comp, w["functional_t"]))
    Z2 = compose(Z, Z)
    E = compose(Z, Z2)
    if compose(E, E) != E or rank(E) != 4 or compose(Z, E) != Z or any(a ^ b ^ c for a, b, c in zip(Z2, Z, E)):
        return None
    if any(any(compose(p, q)) for p in (S, T) for q in (S, T, E)) or any(compose(E, S)) or any(compose(E, T)):
        return None
    space = slice_space(M, comp)
    members = [twisted(G0, op) for op in ([1 << j for j in range(y)], E, Z, S, T)]
    if len(space) != 5 or rank(members) != 5 or not all(in_span(space, m) for m in members):
        return None
    e, f, g = (coordinates(w[k]) for k in "efg")
    if None in (e, f, g) or any(combine(E, v) for v in (e, f, g)):
        return None
    basis = [e, combine(S, e), combine(T, e), f, g, combine(S, f)]
    if rank(basis) != 6 or combine(T, g) != basis[5] or combine(T, f) or combine(S, g):
        return None
    pairs = {(0, 5), (1, 3), (2, 4)}
    if any(parity(combine(G0, basis[i]) & basis[j]) != ((i, j) in pairs or (j, i) in pairs)
           for i in range(6) for j in range(6)):
        return None
    return E, Z, S, T


def operator_algebra(M, comp):
    """Gram rows of a nondegenerate slice w0 on V and a basis, starting with the identity, of the algebra
    generated by the operators w0^(-1) w of all slices w on V.  None if no slice is nondegenerate."""
    y = len(comp)
    space = slice_space(M, comp)

    def rows(f):
        return [f >> (i * y) & ((1 << y) - 1) for i in range(y)]

    def flat(op):
        return sum(col << (j * y) for j, col in enumerate(op))

    w0 = next((f for f in (combine(space, c) for c in range(1, 1 << len(space))) if rank(rows(f)) == y), None)
    if w0 is None:
        return None
    gens = [form_operator(rows(w0), rows(f)) for f in space]
    basis = [[1 << j for j in range(y)]]
    k = 0
    while k < len(basis) <= 12:
        for gen in gens:
            prod = compose(gen, basis[k])
            if rank([flat(op) for op in basis] + [flat(prod)]) > len(basis):
                basis.append(prod)
        k += 1
    return rows(w0), basis


def square_zero_radical_model(M, J, comp):
    """Checks, for level 18097, that the algebra generated by the slice operators on V is F_2 + N with N of
    dimension 3 and N N = 0, and that L0 = N V has dimension 5 and is isotropic for the nondegenerate slice
    w0, hence equal to its own orthogonal complement.  Returns a basis of L0, vectors completing it to a basis
    of V, and the three alternating forms w0(r x, y) on V / L0 for a basis r of N.  None otherwise."""
    y = len(comp)
    found = operator_algebra(M, comp)
    if found is None or y != 10:
        return None
    G0, basis = found
    flats = [sum(col << (j * y) for j, col in enumerate(op)) for op in basis]
    elements = [[combine(flats, c) >> (j * y) & ((1 << y) - 1) for j in range(y)] for c in range(1 << len(basis))]

    def nilpotent(op):
        for _ in range(4):
            op = compose(op, op)
        return not any(op)

    radical = [op for op in elements if any(op) and nilpotent(op)]
    if len(basis) != 4 or len(radical) != 7 or any(any(compose(p, q)) for p in radical for q in radical):
        return None
    chosen = []
    for op in radical:
        if rank([sum(col << (j * y) for j, col in enumerate(r)) for r in chosen + [op]]) > len(chosen):
            chosen.append(op)
    L0 = echelon([col for op in chosen for col in op])
    if len(chosen) != 3 or len(L0) != 5 or any(parity(combine(G0, a) & b) for a in L0 for b in L0):
        return None
    U = complement(L0, [1 << j for j in range(y)])
    forms = [[[parity(combine(G0, combine(r, a)) & b) for b in U] for a in U] for r in chosen]
    if any(F[i][i] or F[i][j] != F[j][i] for F in forms for i in range(5) for j in range(5)):
        return None
    return L0, U, forms


def pfaffians_have_no_common_zero(forms):
    """For three alternating 5 x 5 matrices b1, b2, b3 over F_2: True if the five Pfaffians of order 4 of
    x b1 + y b2 + z b3, quadratic forms in x, y, z, generate an ideal that contains every monomial of degree 3
    or every monomial of degree 4.  Then they have no common zero in the projective plane over the algebraic
    closure, so no nonzero combination of the three forms has rank at most 2 over any extension field."""
    def linear(i, j):
        return {tuple(int(k == v) for v in range(3)) for k in range(3) if forms[k][i][j]}

    def times(p, q):
        out = set()
        for a in p:
            for b in q:
                out ^= {tuple(s + t for s, t in zip(a, b))}
        return out

    pfaffians = []
    for skip in range(5):
        i, j, k, m = [v for v in range(5) if v != skip]
        pfaffians.append(times(linear(i, j), linear(k, m)) ^ times(linear(i, k), linear(j, m))
                         ^ times(linear(i, m), linear(j, k)))
    for degree in (3, 4):
        monomials = [(a, b, degree - a - b) for a in range(degree + 1) for b in range(degree + 1 - a)]
        index = {mono: t for t, mono in enumerate(monomials)}
        lower = [(a, b, degree - 2 - a - b) for a in range(degree - 1) for b in range(degree - 1 - a)]
        products = [sum(1 << index[mono] for mono in times(p, {mono0})) for p in pfaffians for mono0 in lower]
        if rank(products) == len(monomials):
            return True
    return False


def radical_filtration(M, comp):
    """For the algebra generated by the slice operators on V, with radical J: the dimensions of the powers
    of J down to zero, and bases of the subspaces J^i V for the nonzero powers.  None if no slice on V is
    nondegenerate."""
    y = len(comp)
    found = operator_algebra(M, comp)
    if found is None:
        return None
    _, basis = found

    def flat(op):
        return sum(col << (j * y) for j, col in enumerate(op))

    def unflat(f):
        return [f >> (j * y) & ((1 << y) - 1) for j in range(y)]

    def nilpotent(op):
        for _ in range(4):
            op = compose(op, op)
        return not any(op)

    flats = [flat(op) for op in basis]
    elements = [unflat(combine(flats, c)) for c in range(1 << len(basis))]
    radical = [unflat(f) for f in echelon([flat(op) for op in elements if nilpotent(op)])]
    powers = [radical]
    while powers[-1]:
        powers.append([unflat(f) for f in echelon([flat(compose(p, q)) for p in powers[-1] for q in radical])])
    return [len(p) for p in powers], [echelon([col for op in p for col in op]) for p in powers[:-1]]


def slice_algebra(M, comp):
    """For the slices on V with a nondegenerate member w0: the dimension of the space of slices, the dimension
    of the algebra generated by the operators w0^(-1) w, the dimension of its radical and its number of
    idempotents.  None if no slice is nondegenerate or the operators do not commute.  The algebra does not
    depend on the choice of w0."""
    y = len(comp)
    space = slice_space(M, comp)

    def rows(f):
        return [f >> (i * y) & ((1 << y) - 1) for i in range(y)]

    def flat(op):
        return sum(col << (j * y) for j, col in enumerate(op))

    w0 = next((f for f in (combine(space, c) for c in range(1, 1 << len(space))) if rank(rows(f)) == y), None)
    if w0 is None:
        return None
    gens = [form_operator(rows(w0), rows(f)) for f in space]
    if any(compose(p, q) != compose(q, p) for p in gens for q in gens):
        return None
    basis = [[1 << j for j in range(y)]]
    k = 0
    while k < len(basis) <= 12:
        for gen in gens:
            prod = compose(gen, basis[k])
            if rank([flat(op) for op in basis] + [flat(prod)]) > len(basis):
                basis.append(prod)
        k += 1
    nilpotent = idempotent = 0
    for c in range(1 << len(basis)):
        f = combine([flat(op) for op in basis], c)
        op = [f >> (j * y) & ((1 << y) - 1) for j in range(y)]
        idempotent += compose(op, op) == op
        power = op
        for _ in range(4):
            power = compose(power, power)
        nilpotent += not any(power)
    return len(space), len(basis), nilpotent.bit_length() - 1, idempotent


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=16)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    limit = 10 ** 6 if args.full else args.limit

    p1 = brute_profile(lattice_algebra([[1, 1, 1, 1], [0, 2, 0, 0], [0, 0, 1, 1], [0, 0, 0, 2]]))
    p2 = brute_profile(lattice_algebra([[1, 1, 1, 1], [0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 1]]))
    report("orders a=b, c=d and a=b=c mod 2 in Z^4: profiles 1,2,5,4,4 and 1,2,7,6,0",
           p1 == [1, 2, 5, 4, 4] and p2 == [1, 2, 7, 6, 0], f"{p1} {p2}")

    # ------------------------------------------------------------ 2. the two presentations
    A = presentation(PRESENTATIONS["A"])
    B = presentation(PRESENTATIONS["B"])
    invA, invB = structure(A), structure(B)
    report("presentations A and B: local algebras with Hilbert function (1,4,3) and socle dimension 3",
           bool(invA and invB) and invA["hilb"] == invB["hilb"] == [1, 4, 3] and invA["t"] == invB["t"] == 3)
    order = [1, 2, 4, 3, 5, 6, 7]             # w1*, w2*, w3*, (w1+w2)*, (w1+w3)*, (w2+w3)*, (w1+w2+w3)*
    gA = [slice_rank(A, mask << 5, [1, 2, 3, 4]) for mask in order]
    gB = [slice_rank(B, mask << 5, [1, 2, 3, 4]) for mask in order]
    report("Gram ranks 2,2,2,3,4,3,4 for A and 3,4,2,4,3,4,4 for B",
           gA == [2, 2, 2, 3, 4, 3, 4] and gB == [3, 4, 2, 4, 3, 4, 4], f"{gA} {gB}")
    pA, pB = brute_profile(A), brute_profile(B)
    report("profiles 1,1,30,0,96,64,64,0,0 for A and 1,1,30,0,32,64,128,0,0 for B",
           pA == [1, 1, 30, 0, 96, 64, 64, 0, 0] and pB == [1, 1, 30, 0, 32, 64, 128, 0, 0], f"{pA} {pB}")
    keyA, keyB = canonical_key(A, invA), canonical_key(B, invB)
    report("A and B are not isomorphic over F_2", keyA != keyB)
    C = presentation(PRESENTATIONS["C"])
    invC = structure(C)
    keyC = canonical_key(C, invC)
    pC = brute_profile(C)
    report("presentation C: Hilbert function (1,4,3), socle dimension 3, profile 1,1,30,0,224,0,0,0,0",
           invC["hilb"] == [1, 4, 3] and invC["t"] == 3 and pC == [1, 1, 30, 0, 224, 0, 0, 0, 0]
           and keyC not in (keyA, keyB), str(pC))

    def table(n, products):
        M = [[0] * n for _ in range(n)]
        for i in range(n):
            M[0][i] = M[i][0] = 1 << i
        for (i, j), k in products.items():
            M[i][j] = M[j][i] = 1 << k
        return M

    toy1 = table(5, {(1, 2): 3, (2, 2): 4})               # F_2[x,y]/(x^2, m^3): 1, x, y, xy, y^2
    toy2 = table(5, {(1, 1): 3, (1, 3): 4})               # F_2[x,y]/(xy, y^2, x^4): 1, x, y, x^2, x^3
    s1, s2 = structure(toy1), structure(toy2)
    report("F_2[x,y]/(x^2, m^3) and F_2[x,y]/(xy, y^2, x^4): Hilbert functions (1,2,2) and (1,2,1,1), "
           "equal profiles 1,1,6,8,16,0",
           s1["hilb"] == [1, 2, 2] and s2["hilb"] == [1, 2, 1, 1]
           and brute_profile(toy1) == brute_profile(toy2) == [1, 1, 6, 8, 16, 0])

    # ------------------------------------------------------------ 3. the decoded tables
    decoded = load("decoded_gf2_lexdesc.json")
    tables = {(r["Level"], r["Dim"], r["file"]): r for r in decoded}
    inv = {}
    bad = []
    for key, r in tables.items():
        s = structure(r["M"])
        if (s is None or s["n"] != r["Dim"] or s["e"] != r["EmbDim"] or s["nil"] != r["NilO"]
                or s["t"] != 3 or r["GorDef"] != 2 or s["hilb"] != r["hilb"]):
            bad.append(key)
        inv[key] = s
    report(f"{len(tables)} decoded tables: local algebras with the stored dimension, embedding dimension, "
           "nilpotency order, socle dimension 3 and Hilbert function", len(tables) == 153 and not bad, str(bad[:5]))
    if bad:
        return

    small = [key for key in tables if key[1] <= 10]
    wrong = [key for key in small
             if profile_from(key[1], inv[key]["e"], gram_distribution(tables[key]["M"], inv[key], 99))
             != brute_profile(tables[key]["M"])]
    report(f"reduction formula equals enumeration of all functionals on the {len(small)} tables of dimension <= 10",
           len(small) == 85 and not wrong, str(wrong[:5]))

    dist = {key: gram_distribution(tables[key]["M"], inv[key], limit) for key in tables}
    stored = {(r["Level"], r["Dim"], r["file"]): r["profile"] for r in load("profiles_gf2.json")}
    done = [key for key in stored if dist[key] is not None]
    wrong = [key for key in done if profile_from(key[1], inv[key]["e"], dist[key]) != stored[key]]
    report(f"{len(done)} of the {len(stored)} stored profiles recomputed by the reduction formula and equal; "
           "the stored profiles are those of the tables of dimension <= 26",
           len(stored) == 142 and not wrong and set(stored) == {key for key in tables if key[1] <= 26}, str(wrong[:5]))
    if len(done) < len(stored):
        recorded(f"{len(stored) - len(done)} stored profiles with dim m^2 > {limit} not recomputed (use --full)")
    report("no stored profile has an invertible slice", all(p[-1] == 0 for p in stored.values()))

    groups = defaultdict(list)
    for key in stored:
        groups[(key[1], inv[key]["e"], inv[key]["nil"])].append(key)
    shared = {g: keys for g, keys in groups.items() if len(keys) > 1}
    split = {g: keys for g, keys in shared.items() if len({tuple(stored[k]) for k in keys}) > 1}
    same_hilbert = [g for g, keys in split.items()
                    if any(inv[a]["hilb"] == inv[b]["hilb"] and stored[a] != stored[b] for a in keys for b in keys)]
    report("13 groups of profiled tables share (dimension, embedding dimension, nilpotency order); 7 contain more "
           "than one profile, each with two tables of equal Hilbert function and different profiles",
           (len(shared), len(split), len(same_hilbert)) == (13, 7, 7),
           f"{len(shared)} {len(split)} {len(same_hilbert)}")

    # ------------------------------------------------------------ 4. top slice rank
    certs = {(c["level"], c["dim"], c["source_file"]): c for c in load("singular_factor_certificates.json")["certificates"]}
    bad = []
    for key, c in certs.items():
        M = [[int(v, 16) for v in row] for row in c["multiplication_table_hex"]]
        n = len(M)
        lam = int(c["functional_hex"], 16)
        ideal = [int(v, 16) for v in c["ideal_basis_hex"]]
        d = rank(ideal)
        good = key in tables and M == tables[key]["M"]
        good = good and d == len(ideal) == c["ideal_dim"] and all(v & 1 == 0 for v in ideal)
        good = good and all(mul(M, a, b) == 0 for a in ideal for b in ideal)
        good = good and all(rank(ideal + [mul(M, 1 << k, a)]) == d for k in range(1, n) for a in ideal)
        good = good and slice_rank(M, lam) == c["top_slice_rank"] == 2 + 2 * ((n - 1) - d)
        good = good and c["type_bound"] == n - inv[key]["t"] + 1 and c["top_slice_rank"] < c["type_bound"]
        if good and dist[key] is not None:
            good = max(dist[key]) + 2 == c["top_slice_rank"]
        if not good:
            bad.append(key)
    deficits = Counter(c["type_bound"] - c["top_slice_rank"] for c in certs.values())
    report("22 certificates: a square-zero ideal and a functional give equal upper and lower bounds for the top "
           "slice rank, below the type bound by 2 (17 tables), 4 (4) or 6 (1)",
           len(certs) == 22 and not bad and dict(deficits) == {2: 17, 4: 4, 6: 1}, str(bad[:5]))

    rng = random.Random(20261218)
    missing = []
    for key in tables:
        if key in certs:
            continue
        M, s = tables[key]["M"], inv[key]
        bound = s["n"] - s["t"] + 1
        if dist[key] is not None:
            found = (max(dist[key]) + 2 if len(s["m2"]) else 2) == bound
        else:
            found = any(slice_rank(M, rng.getrandbits(s["n"])) == bound for _ in range(20000))
        if not found:
            missing.append(key)
    report(f"top slice rank equals the type bound n - t + 1 for the other {len(tables) - len(certs)} tables",
           len(tables) - len(certs) == 131 and not missing, str(missing[:5]))
    by_file = Counter(key[2] for key in tables)
    deficient = Counter(key[2] for key in certs)
    report("the deficient tables are all 13 from the squarefree-level file and 9 of the 140 from the prime-level file",
           sorted(by_file.values()) == [13, 140] and sorted(deficient.values()) == [9, 13]
           and all(deficient[f] == 13 for f in by_file if by_file[f] == 13), f"{dict(by_file)} {dict(deficient)}")
    top = {key: (certs[key]["top_slice_rank"] if key in certs else key[1] - inv[key]["t"] + 1) for key in tables}
    generic = {(x["Level"], x["Dim"], x["file"]): x for x in load("generic_rank.json")}
    wrong = [key for key in tables if key not in generic or generic[key]["generic"] != top[key] - 2
             or generic[key]["size"] != key[1] - 1 - inv[key]["t"]]
    report("stored generic ranks of the Gram matrix on m/soc equal the top slice rank minus 2 for all 153 tables",
           len(generic) == 153 and not wrong, str(wrong[:5]))

    # ------------------------------------------------------------ 5. the group with Hilbert function (1,4,3)
    eight = sorted(key for key in tables if inv[key]["hilb"] == [1, 4, 3])
    keys8 = {key: canonical_key(tables[key]["M"], inv[key]) for key in eight}
    classes = defaultdict(list)
    for key in eight:
        classes[keys8[key]].append(key[0])
    got = sorted(sorted(v) for v in classes.values())
    report("tables with Hilbert function (1,4,3): isomorphism classes {4481, 27673}, {11321}, {2071, 4087, 4415, 25409}",
           got == [[2071, 4087, 4415, 25409], [4481, 27673], [11321]], str(got))
    level = {key[0]: key for key in eight}
    report("the decoded tables at 4481 and 11321 are isomorphic to the presentations A and B",
           keys8[level[4481]] == keyA and keys8[level[11321]] == keyB)
    report("the decoded tables at 2071, 4087, 4415 and 25409 are isomorphic to the presentation C; the table at "
           "431 has Hilbert function (1,3)",
           all(keys8[level[lv]] == keyC for lv in (2071, 4087, 4415, 25409))
           and [inv[key]["hilb"] for key in tables if key[0] == 431] == [[1, 3]])

    # ------------------------------------------------------------ 6. modular-symbols tables
    files = ["level_431.json", "level_503.json", "ms_431_lattice.json", "ms_503_lattice.json", "ms_2089_lattice.json",
             "msB_2089.json", "ms_4481_lattice.json", "msB_11321.json"]
    bad, matched, summaries = [], Counter(), []
    for name in files:
        for block in load("modular_symbols", name):
            if "M" not in block:              # invariants only: compare what is stored
                match = [key for key in tables if key[0] == block["level"] and key[1] == block["algebra_dim"]]
                if (len(match) == 1 and block["block_dim"] == block["algebra_dim"]
                        and block["hilbert"] == inv[match[0]]["hilb"] and block["socle"] == inv[match[0]]["t"]
                        and block.get("profile") == stored.get(match[0])):
                    summaries.append(name)
                else:
                    bad.append((name, "summary"))
                continue
            s = structure(block["M"])
            if s is None or block["block_dim"] != block["algebra_dim"] != s["n"] or s["hilb"] != block["hilbert"]:
                bad.append((name, block["algebra_dim"]))
                continue
            if s["t"] == 1:
                continue                      # Gorenstein block
            lv = block["level"]
            match = [key for key in tables if key[0] == lv and key[1] == s["n"]]
            same = len(match) == 1 and inv[match[0]]["hilb"] == s["hilb"] and inv[match[0]]["t"] == s["t"]
            if same:
                d1 = gram_distribution(block["M"], s, 99)
                same = d1 == gram_distribution(tables[match[0]]["M"], inv[match[0]], 99)
                same = same and profile_from(s["n"], s["e"], d1) == block["profile"]
                if s["hilb"] == [1, 4, 3]:
                    same = same and canonical_key(block["M"], s) == keys8[match[0]]
            if same:
                matched[lv] += 1
            else:
                bad.append((name, lv))
    report("modular-symbols tables: faithful blocks; the non-Gorenstein block has the Hilbert function, socle "
           "dimension and profile of the decoded table at 431, 503, 2089, 4481 and 11321, and is isomorphic to it "
           "at 4481 and 11321", not bad and sorted(matched) == [431, 503, 2089, 4481, 11321], f"{bad} {dict(matched)}")
    if summaries:
        recorded("stored without a table, invariants and profile equal to the decoded table: " + ", ".join(summaries))
    trap = [b for b in load("modular_symbols", "ms_4481_symbols.json") if b["block_dim"] != b["algebra_dim"]]
    report("the action on integral +1 cuspidal symbols mod 2 at 4481 is not faithful: a block of dimension 8 "
           "carries an algebra of dimension 5", [(b["block_dim"], b["algebra_dim"]) for b in trap] == [(8, 5)])

    # ------------------------------------------------------------ 6b. replayed tables and explicit isomorphisms
    replayed, bad = {}, []
    for name in sorted(os.listdir(os.path.join(DATA, "replay"))):
        if not (name.startswith("ms_replay_") and name.endswith(".json")):
            continue
        rep = load("replay", name)
        lv = rep["level"]
        singular = []
        for block in rep["blocks"]:
            s = structure(block["M"]) if "M" in block else None
            if (s is None or not block["cyclic"] or block["block_dim"] != block["algebra_dim"] or s["n"] != block["block_dim"]
                    or s["hilb"] != block["hilbert"] or s["t"] != block["socle"]):
                bad.append((lv, block.get("block_dim")))
            elif s["t"] > 1:
                singular.append((block, s))
        match = [key for key in tables if key[0] == lv]
        if not rep["commute"] or rep["index_valuation"] >= rep["precision"] or len(singular) != 1 or len(match) != 1:
            bad.append((lv, "record"))
            continue
        block, s = singular[0]
        key = match[0]
        d1 = gram_distribution(block["M"], s, 99)
        same = (s["n"] == key[1] and s["hilb"] == inv[key]["hilb"] and s["t"] == inv[key]["t"]
                and d1 == gram_distribution(tables[key]["M"], inv[key], 99)
                and profile_from(s["n"], s["e"], d1) == block["profile"])
        if same and s["hilb"] == [1, 4, 3]:
            same = canonical_key(block["M"], s) == keys8[key]
        if not same:
            bad.append((lv, "mismatch"))
        replayed[lv] = block["M"]
    report("modular-symbols tables recomputed in this repository: at 431, 503, 2089, 4481 and 11321 every block "
           "with residue field F_2 is cyclic and carries an algebra of its own dimension; exactly one is not "
           "Gorenstein, with the Hilbert function, socle dimension and profile of the decoded table, and "
           "isomorphic to it at 4481 and 11321", not bad and sorted(replayed) == [431, 503, 2089, 4481, 11321],
           f"{bad} {sorted(replayed)}")

    witnesses = load("witnesses.json")
    bad, seen = [], Counter()
    for w in witnesses["presentations"]:
        lv = w["level"]
        if w["source"] == "decoded":
            Mw = tables[level[lv]]["M"] if lv in level else None
        elif w["source"] == "replay":
            Mw = replayed.get(lv)
        else:
            blocks = [b for b in load("modular_symbols", w["file"]) if b.get("hilbert") == [1, 4, 3] and b["level"] == lv]
            Mw = blocks[0]["M"] if len(blocks) == 1 else None
        if Mw is None or presentation_map(Mw, w["generators"], PRESENTATIONS[w["presentation"]]) is None:
            bad.append((w["source"], lv))
        seen[(w["source"], lv, w["presentation"])] += 1
    expected = ([("decoded", lv, "A") for lv in (4481, 27673)] + [("decoded", 11321, "B")]
                + [("decoded", lv, "C") for lv in (2071, 4087, 4415, 25409)]
                + [("originating", 4481, "A"), ("originating", 11321, "B"), ("replay", 4481, "A"), ("replay", 11321, "B")])
    report("explicit isomorphisms with the presentations: generators a,b,c,d in the decoded tables (A at 4481 and "
           "27673, B at 11321, C at 2071, 4087, 4415, 25409), in the retained modular-symbols tables and in the "
           "recomputed ones at 4481 (A) and 11321 (B)", not bad and seen == Counter(expected), f"{bad}")

    # ------------------------------------------------------------ 7. families of tight ideals
    stored_count = {x["Level"]: x["tight_ideals"] for x in load("tight_ideals.json")}
    stored_core = {x["Level"]: x for x in load("forced_core.json")}
    rng = random.Random(4481)
    shape, bad, meet, annihilator, kept = {}, [], None, [], {}
    for key in sorted(certs):
        lv, c, M, n = key[0], certs[key], tables[key]["M"], key[1]
        T = c["ideal_dim"]
        J, comp = forced_core(M, T, [int(c["functional_hex"], 16)] + [rng.getrandbits(n) for _ in range(400)])
        y, d = len(comp), T - len(J)
        pr = [[mul(M, a, b) for b in comp] for a in comp]
        family = isotropic_subspaces(pr, d, n, 300000)
        if (family is None or any(mul(M, a, b) for a in J for b in J + comp)
                or any(mul(M, a, a) for a in comp)):
            bad.append((lv, "enumeration"))
            continue
        common = family[0]
        for W in family[1:]:
            common = intersect(common, W, y)
        members = {tuple(sorted(reduced_echelon(J + [combine(comp, x) for x in W]))) for W in family}
        certificate = tuple(sorted(reduced_echelon([int(v, 16) for v in c["ideal_basis_hex"]])))
        if not (len(family) == len(members) == stored_count[lv] and not common and certificate in members
                and stored_core[lv]["forced_core"] == stored_core[lv]["common_intersection"] == len(J)
                and y == 2 * d):
            bad.append((lv, len(family), len(J), y, d))
        coordinates = quotient_coordinates(J, comp)
        action = [[coordinates(mul(M, 1 << i, v)) for v in comp] for i in range(1, n)]
        if any(col is None for op in action for col in op):
            bad.append((lv, "action"))
            continue
        # the image of m in End(V), as flattened matrices, and its powers
        generators = [op for op in action if any(op)]
        layers = [echelon([sum(col << (j * y) for j, col in enumerate(op)) for op in generators])]
        while layers[-1]:
            layers.append(echelon([sum(col << (j * y) for j, col in enumerate(
                compose(g, [f >> (j * y) & ((1 << y) - 1) for j in range(y)]))) for g in generators for f in layers[-1]]))
        image = tuple([1] + [len(layers[i]) - len(layers[i + 1]) for i in range(len(layers) - 1)])
        kind = "other"
        if d == 0:
            kind = "single"
        elif (y, d) == (2, 1) and image == (1,):
            kind = "pencil"
        elif image == (1,) and (y, d) == (4, 2) and pencil_operator(pr, n) == ([2, 4, 4], 2, True):
            kind = "pencil operator"
        elif len(layers[0]) > 14:
            bad.append((lv, "image too large to enumerate"))
        else:
            for c in range(1, 1 << len(layers[0])):           # every element of the image of m
                f = combine(layers[0], c)
                op = [f >> (j * y) & ((1 << y) - 1) for j in range(y)]
                power = op
                for _ in range(d - 2):
                    power = compose(op, power)                # op^(d-1)
                if rank(power) == 2 and not any(compose(op, power)):
                    kind = "free"
                    break
        shape[lv] = (kind, y, d, len(family)) + (() if kind in ("single", "pencil") else (image,))
        if kind == "other":
            kept[lv] = (M, J, comp, family)
        if lv == 21737:
            meet = sum(1 for a, b in itertools.combinations(family, 2) if intersect(a, b, y))
        if any(len(I) >= T and not any(mul(M, a, b) for a in I for b in I)
               for I in (kernel_of([1 << i for i in range(1, n)],
                                   [sum(mul(M, 1 << i, b) << (k * n) for k, b in enumerate(P)) for i in range(1, n)])
                         for P in inv[key]["powers"] if P)):
            annihilator.append(lv)
    by_count = defaultdict(list)
    for lv, s in shape.items():
        by_count[s[3]].append(lv)
    report("tight ideals over F_2 recounted for the 22 tables: the counts are the stored ones, the forced core is "
           "the common intersection, the certificate ideal is a member and dim V = 2 dim(tight ideal / core)",
           len(shape) == 22 and not bad,
           f"{bad} " + "; ".join(f"{c}: {sorted(v)}" for c, v in sorted(by_count.items())))
    kinds = defaultdict(list)
    for lv, s in sorted(shape.items()):
        kinds[s[0]].append(lv if s[0] in ("single", "pencil") else (lv,) + s[1:])
    report("shapes of V: tight ideal equal to the core at six levels; dim V = 2 with zero action at seven; V free "
           "of rank 2 over F_2[h]/(h^k) for an element h at 21737, 1055, 3639 (k = 2, 3, 4) with 2^(k+1)-1 tight "
           "ideals and image F_2[h]/(h^k); zero action and a pencil operator of square zero and rank 2 at 35401; "
           "at the other five levels no element of m makes V free of rank 2",
           kinds["single"] == [2071, 3471, 4087, 4415, 15641, 25409]
           and kinds["pencil"] == [1727, 2631, 2991, 3095, 4031, 4119, 32009]
           and kinds["free"] == [(1055, 6, 3, 15, (1, 1, 1)), (3639, 8, 4, 31, (1, 1, 1, 1)), (21737, 4, 2, 7, (1, 1))]
           and kinds["pencil operator"] == [(35401, 4, 2, 7, (1,))]
           and kinds["other"] == [(3431, 10, 5, 87, (1, 2)), (18097, 10, 5, 183, (1, 2)), (36191, 10, 5, 115, (1, 2)),
                                  (37087, 8, 4, 45, (1, 1, 1)), (39023, 8, 4, 55, (1, 2, 1))], str(dict(kinds)))
    report("at 21737 nine of the 21 pairs of tight ideals meet outside the core", meet == 9, str(meet))
    report("an annihilator of a power of the maximal ideal is a tight ideal only at 4119 and 32009",
           annihilator == [4119, 32009], str(annihilator))

    # ------------------------------------------------------------ 8. levels 39023 and 37087
    models = witnesses["tight_family_models"]
    M, J, comp, family = kept[39023]
    ops = hyperbolic_model(M, J, comp, models["39023"])
    strata = Counter()
    if ops:
        a, b = ops
        mV = echelon(a + b)                                  # mV
        m2V = echelon(compose(a, a))                         # m^2 V = a^2 V
        strata = Counter((4 - len(intersect(W, mV, 8)), len(intersect(W, m2V, 8))) for W in family)
    report("level 39023: V with its slices is the module A + A^* over A = F_2[a,b]/(ab, b^2, a^3) with the "
           "hyperbolic form twisted by A; the 55 tight ideals split as 3 + 24 + 12 + 16 by the dimension of the "
           "image in V/mV and of the intersection with m^2 V, as in the proposition",
           bool(ops) and len(family) == 55 and strata == Counter({(0, 2): 3, (1, 1): 24, (1, 2): 12, (2, 1): 16}),
           str(dict(strata)))
    M, J, comp, family = kept[37087]
    ops = split_model(M, J, comp, models["37087"])
    good = False
    if ops:
        E, T = ops
        E1 = [col ^ (1 << j) for j, col in enumerate(E)]     # 1 + E
        good = all(len(echelon([combine(E, v) for v in W])) == 3 and len(echelon([combine(E1, v) for v in W])) == 1
                   and rank(list(W) + [combine(E, v) for v in W] + [combine(T, v) for v in W]) == 4 for W in family)
    report("level 37087: the operators relating the slices on V span 1, E, T, T^2 with E an idempotent of rank 6 "
           "and EV free of rank 2 over F_2[T]/(T^3); each of the 45 = 15 * 3 tight ideals is a T-stable subspace "
           "of dimension 3 of EV plus a line of (1+E)V", bool(ops) and good and len(family) == 45)
    M, J, comp, family = kept[36191]
    ops = f4_split_model(M, J, comp, models["36191"])
    good, firsts, seconds = False, set(), set()
    if ops:
        E, Z, S, T = ops
        E1 = [col ^ (1 << j) for j, col in enumerate(E)]
        good = True
        for W in family:
            P1 = reduced_echelon([combine(E, v) for v in W])
            P2 = reduced_echelon([combine(E1, v) for v in W])
            good = (good and len(P1) == 2 and len(P2) == 3 and rank(list(W) + P1 + P2) == 5
                    and rank(P1 + [combine(Z, v) for v in P1]) == 2
                    and rank(P2 + [combine(S, v) for v in P2] + [combine(T, v) for v in P2]) == 3)
            firsts.add(tuple(P1))
            seconds.add(tuple(P2))
    report("level 36191: the slice operators on V span 1, E, Z, S, T with E = Z^3 an idempotent of rank 4, "
           "Z^2 + Z + E = 0, and S, T of square zero on (1+E)V, which is the hyperbolic module over "
           "F_2[s,t]/(s,t)^2; each of the 115 = 5 * 23 tight ideals is a Z-stable plane of EV plus a Lagrangian "
           "submodule of (1+E)V, with 5 and 23 distinct summands",
           bool(ops) and good and len(family) == 115 and len(firsts) == 5 and len(seconds) == 23,
           f"{len(firsts)} {len(seconds)}")
    M, J, comp, family = kept[18097]
    model = square_zero_radical_model(M, J, comp)
    good, strata, planes = False, Counter(), Counter()
    if model:
        L0, U, forms = model
        modulo = quotient_coordinates(L0, U)
        good = pfaffians_have_no_common_zero(forms)
        for W in family:
            image = reduced_echelon([modulo(v) for v in W if modulo(v)])
            good = good and not any(sum(F[i][j] for i in range(5) for j in range(5) if a >> i & 1 and b >> j & 1) & 1
                                    for F in forms for a in image for b in image)
            strata[len(image)] += 1
            if len(image) == 2:
                planes[tuple(image)] += 1
    report("level 18097: the slice operators on V generate F_2 + N with N of dimension 3 and N N = 0, the "
           "subspace N V has dimension 5 and is its own orthogonal complement, and the three alternating forms "
           "on V / N V have Pfaffians of order 4 without common zero over the algebraic closure; the 183 tight "
           "ideals have image of dimension 0, 1, 2 in V / N V for 1, 62 and 120 of them, the images are "
           "isotropic for the three forms, and 15 planes occur, each 8 times",
           bool(model) and good and strata == Counter({0: 1, 1: 62, 2: 120}) and len(planes) == 15
           and set(planes.values()) == {8}, f"{dict(strata)} {len(planes)}")
    M, J, comp, family = kept[3431]
    found = radical_filtration(M, comp)
    strata = Counter()
    if found:
        strata = Counter(5 - len(intersect(list(W), found[1][0], len(comp))) for W in family)
    report("level 3431: the algebra generated by the slice operators on V has radical J with powers of "
           "dimension 5, 2, 1, 0, the subspaces J V, J^2 V, J^3 V have dimension 7, 4, 2, and of the 87 tight "
           "ideals 7 lie in J V and 80 have an image of dimension 1 in V / J V",
           bool(found) and found[0] == [5, 2, 1, 0] and [len(x) for x in found[1]] == [7, 4, 2]
           and strata == Counter({0: 7, 1: 80}), f"{found and found[0]} {dict(strata)}")
    algebras = {lv: slice_algebra(kept[lv][0], kept[lv][2]) for lv in sorted(kept)}
    report("operators relating the slices on V at the five levels: (dimension of the space of slices, dimension "
           "of the generated algebra, dimension of its radical, number of idempotents) is (5,6,5,2) at 3431, "
           "(4,4,3,2) at 18097, (5,5,2,4) at 36191, (4,4,2,4) at 37087 and (4,4,3,2) at 39023",
           algebras == {3431: (5, 6, 5, 2), 18097: (4, 4, 3, 2), 36191: (5, 5, 2, 4), 37087: (4, 4, 2, 4),
                        39023: (4, 4, 3, 2)}, str(algebras))

    print()
    print("ALL PASS" if not failures else "FAILED: " + "; ".join(failures))
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
