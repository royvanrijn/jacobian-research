"""Trace generators for the full effective Bianchi image at level (431).

Run OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_full.py. Rebuilds the
two integral symbol modules. No table of Hecke values or marked map assumed.
"""

from ast import literal_eval
from subprocess import run

import numpy as np
from sage.all import GF, matrix
import check_bianchi_431 as seven
import check_bianchi_31 as b
from check_bianchi_marks import Ring


DETECT = {
    7: [(3, None), (5, None), (11, 5), (11, 7), (23, 10), (37, 9), (37, 29),
        (43, 19), (43, 25), (67, 12), (67, 56), (71, 32), (71, 40), (79, 13)],
    31: [(3, None), (5, 2), (5, 4), (7, 3), (7, 5), (19, 6), (19, 14),
         (47, 22), (47, 26), (67, 31), (67, 37), (71, 27), (101, 38), (101, 64)],
}

GP = r"""
check(d,Z)={
  my(f=x^3-x-8,g=x^2-x+(1+d)/4,P=polcompositum(f,g)[1],B=bnfinit(P,1));
  my(S=concat(apply(p->idealprimedec(B,p),[2,431,d])),L=bnfsunit(B,S));
  my(w=nfisincl(g,P)[1],U=concat(concat([-1],lift(B.fu)),L[1]));
  print([B.cyc,bnfcertify(B),#S,L[5][1],#U]);
  for(i=1,#Z,
    my(p=Z[i][1],a=Z[i][2]);
    if(!isprime(p)||2*431*d%p==0,error("bad prime"));
    my(roots=lift(polrootsmod(g,p)));
    if(if(a==-1,#roots!=0,!setsearch(Set(roots),a)),error("wrong root"));
    my(V=select(t->a==-1||idealval(B,w-a,t)>0,idealprimedec(B,p)));
    my(T=V[1]); if(#V==2&&V[2].f>T.f,T=V[2]);
    if(T.f!=if(a==-1,2,1)*if(#V==1,3,2),error("wrong residue orbit"));
    print(apply(u->if(idealval(B,u,T),error("nonunit"));if(nfmodpr(B,u,T)^((p^T.f-1)/2)==1,0,1),U));
  );
};
"""


def field(d):
    code = GP + "check(%d,%s)\n" % (d, [[p, -1 if a is None else a] for p, a in DETECT[d]])
    proc = run(["gp", "-fqs", "256M"], input=code, text=True, capture_output=True, check=True)
    assert not proc.stderr, proc.stderr
    cert, *rows = map(literal_eval, proc.stdout.splitlines())
    assert cert == [[2 if d == 7 else 3], 1, 12, 1, 15]
    M = matrix(GF(2), rows)
    print("field", d, "S-class number", cert[3], "rank", M.rank(), flush=True)
    assert M.dimensions() == (14, 15) and M.rank() == 14


def check(d, original, m, traces, signs):
    n = 8 if d == 7 else 7
    U = Ring(np.array(original), m, n, [])
    odd = U.odd
    add = np.array(traces)
    signs = np.array(signs)
    all_ops = [*original, *traces, *signs]
    for i, x in enumerate(all_ops):
        assert not (m[:, None] * x % m).any() and not x[:-4, -4:].any()
        assert all(not ((x @ y - y @ x) % m).any() for y in all_ops[:i])
    assert not ((signs @ signs - U.I) % m).any()

    def length(x):
        return int(U.size(U.close(x)[0]))

    sizes = [length(x) for x in (odd, add, np.vstack([odd, add, signs]), U.el,
                                np.vstack([U.el, add, signs]))]
    print(d, "lengths", sizes, flush=True)
    return sizes


def check31():
    base = b.ops[:]
    try:
        b.ops.extend(q for q in DETECT[31] if q not in base)
        A, m = b.run31()
        return check(31, A[:len(base)], m, [A[b.ops.index(q)] for q in DETECT[31]], A[-2:])
    finally:
        b.ops[:] = base


def generator(p, a):
    if a is None:
        return seven.K(p)
    for i in range(-p, p + 1):
        for j in range(p):
            if (i + j * a) % p == 0:
                x = i + j * seven.u
                if x.norm() == p:
                    return x
    raise ValueError((p, a))


def path7(x):
    # Subdivide {infinity,x} into edges represented by unimodular frames.
    A = matrix(seven.K, [[1, 0], [0, 1]])
    while True:
        c, d = x.list()
        h = round(2 * d)
        q = round(c - seven.QQ(h) / 2) + h * seven.u
        yield A * matrix(seven.K, [[1, q], [0, 1]])
        if x == q:
            break
        assert (x - q).norm() < 1
        A *= matrix(seven.K, [[q, 1], [1, 0]])
        x = 1 / (x - q)


def sign7(Y, sel, idx, sg, which):
    pi = [11 + 10 * seven.u, 21 - 10 * seven.u][which]
    assert pi.norm() == 431 and seven.coeff(pi, [42, 390][which]) == 0
    out = np.zeros((len(sel), Y.shape[1]), np.int64)
    for j, l in enumerate(sel):
        row = list(divmod(int(l), 432))
        x = row[which]
        if x == 431:
            g = matrix(seven.K, [[pi, 0], [0, 1]])
            end = seven.K(0)
        else:
            g = matrix(seven.K, [[1, x], [0, pi]])
            end = x / pi
        L = int(seven.step(g.adjugate(), np.array([l]))[0])
        row[1 - which] = divmod(L, 432)[1 - which]
        row[which] = 0 if x == 431 else 431
        for A in path7(end):
            m = seven.step(A, np.array([432 * row[0] + row[1]]))[0]
            out[j] += sg[m] * Y[idx[m]]
    return out


def check7():
    A, m, (rep, idx, sg, Y) = seven.operators(projected=True)
    L = seven.independent(Y)
    H = Y[L]
    J = np.array(seven.gf(H).inverse(), np.int64)
    for _ in range(3):
        J = (2 * J - J @ H @ J) % 256
    assert np.array_equal(J @ H % 256, np.eye(len(m)))
    traces = [J @ seven.image(Y, generator(*op), rep[L], idx, sg) % m for op in DETECT[7]]
    assert np.array_equal(traces[0], A[0]) and np.array_equal(traces[1], A[5])
    signs = [J @ sign7(Y, rep[L], idx, sg, i) % m for i in range(2)]
    return check(7, A, m, traces, signs)


if __name__ == "__main__":
    for d in (7, 31):
        field(d)
    assert check7() == [71, 71, 71, 86, 86]
    assert check31() == [53, 53, 53, 58, 58]
