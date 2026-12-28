"""Trace generators and marked binary quotients of the Bianchi image at (431).

Run OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_full.py. Rebuilds the
two integral symbol modules. No table of Hecke values or marked map assumed.
"""

from ast import literal_eval
from subprocess import run

import numpy as np
from sage.all import GF, matrix, vector
import check_bianchi_431 as seven
import check_bianchi_31 as b
from check_bianchi_marks import Ring, compare_lists, ext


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
    marked(d, original, m, traces, signs)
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


# Compare the actual fourteen operators in T/2, keeping all Smith columns.
# At -31 the two quaternion factors share their central involution.
SPIN = r"""
spin()={
  my(f=x^3-x-8,r=Mod(x,f),u=13-6*r,v=69*r^2+149*r+255);
  my(D=[1,r,(r+r^2)/2],X=matrix(3,3,i,j,trace(u*D[i]*D[j])),
     Y=matrix(3,3,i,j,trace(v*D[i]*D[j])));
  my(P=[-3955,25041,-6686;3420,-22168,6067;-1116,7409,-2077]/31);
  if(norm(u)!=1||norm(v)!=961||matdet(X)!=-431||P~*Y*P!=X||matdet(P)!=1/31,error("isometry"));
  my(h=D*P*X^-1*D~);
  if(h!=(453*r^2+619*r+838)/31,error("trace"));
  my(F=polcompositum(f,x^2-x+8)[1],B=bnfinit(F,1),R=Mod(nfisincl(f,F)[1],F));
  my(q=subst(lift(v),x,R)/B.fu[2]);
  if(subst(lift(u),x,R)!=B.fu[1]||#nfroots(subst(F,x,y),x^2-subst(lift(q),x,y))!=2,error("classes"));
  my(C=nfinit(f),T=idealprimedec(C,31));
  if(vecsort(apply(t->[t.f,idealval(C,v,t)],T))!=[[1,0],[2,1]],error("31"));
  for(i=1,3,
    my(p=[3,5,19][i],z=ffgen(Mod(1,p)*f,'z),t=sqrt(subst(lift(u*v),x,z)));
    if(t^(1+p+p^2)!=31,t=-t);
    if(t^(1+p+p^2)!=31,error("orientation"));
    my(s=subst(lift(h),x,z)*t,G=1+s+s^p+s^(p^2));
    if(G!=[1,3,11][i],error("three-cycle"));
  );
  for(i=1,3,
    my(l=[8,5,3][i]);
    if(subst(f,x,l)%16,error("dyadic root"));
    print([subst(lift(u),x,l)%8,subst(lift(v),x,l)%8,subst(lift(h*31),x,l)*31%4]);
  );
  my(p=431,l=Mod(24,p),m=Mod(-12,p),t=Mod(150,p));
  if((x-l)*(x-m)^2!=Mod(1,p)*f||subst(lift(u*v),x,m)!=t^2,error("431 roots"));
  if(subst(lift(u*v),x,l)!=(31/t^2)^2,error("431 product"));
  if(1+subst(lift(h),x,l)*31/t^2+2*subst(lift(h),x,m)*t!=392,error("431 spin"));
  print([kronecker(392,p),kronecker(lift(13-6*l),p),kronecker(lift(13-6*m),p)]);
};
spin()
"""

KUMMER = r"""
readings(d,Z)={
  my(f=x^3-x-8,g=x^2-x+(1+d)/4,P=polcompositum(f,g)[1],B=bnfinit(P,1));
  my(w=nfisincl(g,P)[1],U=concat([-1,if(d==7,11+10*w,19+2*w)],lift(B.fu)));
  if(d==7,U=concat(U,[lift(nfbasistoalg(B,bnfisprincipal(B,idealpow(B,B.gen[1],2))[2]))]));
  for(i=1,#Z,
    my(p=Z[i][1],a=Z[i][2]);
    my(V=select(t->a==-1||idealval(B,w-a,t)>0,idealprimedec(B,p)));
    my(T=V[1]); if(#V==2&&V[2].f>T.f,T=V[2]);
    if(T.f!=if(a==-1,2,1)*if(#V==1,3,2),error("wrong residue orbit"));
    print([#V==1,apply(u->if(idealval(B,u,T),error("nonunit"));if(nfmodpr(B,u,T)^((p^T.f-1)/2)==1,0,1),U)]);
  );
  for(i=1,4,
    my(T=idealprimedec(B,431)[i]);
    print([nfmodpr(B,w,T),T.e,apply(u->if(nfmodpr(B,u/(-431)^(idealval(B,u,T)/T.e),T)^215==1,0,1),U)]);
  );
};
"""


def gp_rows(code):
    result = run(["gp", "-fqs", "256M"], input=code, text=True, capture_output=True, check=True)
    assert not result.stderr, result.stderr
    return list(map(literal_eval, result.stdout.splitlines()))


def marked(d, original, m, traces, signs):
    U = Ring(np.array(original), m, 8 if d == 7 else 7, [])
    # Original operators are shifted, additional operators and signs unshifted.
    ops = np.vstack([U.el, traces, signs])
    _, M, orders, _ = ext(U, U.close(U.el)[0], ops)
    assert len(orders) == (32 if d == 7 else 18)
    V = list(map(seven.gf, M))
    I = matrix.identity(GF(2), len(orders))
    b = V[0]
    cases = DETECT[d][:]
    actual = V[-16:-2]
    base = M[:len(original)]
    if d == 7:
        x = (I + b) * V[11]
        a = (I + V[4]) * (I + x) + I
        y, c = x + V[12], (I + a) * V[6]
        ns = [x, y, c]
        expected = [(I + a) * (I + b) * (I + y + b * (x + y)), I + a]
    else:
        # check31 passes the two level signs separately.
        base = np.concatenate([base, M[-2:] - np.eye(len(orders), dtype=np.int64)])
        f, X, Y = V[8:11]
        a = (I + f) * (I + Y) * (I + (I + f) * X)**(-1) + I
        x, y = (I + a) * X, Y
        z = x*x
        assert z and y*y == z and not x*y and not a*a and not b*b
        assert all(not z*w for w in V[:len(original)])
        assert gp_rows(SPIN) == [[5, 7, 2], [7, 5, 2], [3, 3, 0], [1, 1, -1]]
        ns = [x, y]
        cases.append((31, 16))
        actual.append(X)
        expected = [(I + a) * (I + b) * (I + b * (x + y)) + z, I + a]
        assert pow(1 - 2*206, 215, 431) == 1 and pow(1 - 2*226, 215, 431) == 430
    compare_lists(U, base)
    products = [r*s for r in ns for s in ns]
    J = matrix(GF(2), [w.list() for g in products for w in [g] + [v*g for v in V[:len(original)]]]).row_space()
    assert J.dimension() == (8 if d == 7 else 1)
    for row in J.basis():
        g = matrix(GF(2), len(orders), row.list())
        assert all(vector(GF(2), (v*g).list()) in J for v in V[:len(original)])

    def matches(diff):
        return vector(GF(2), diff.list()) in J if d == 7 else diff.is_zero()

    rows = gp_rows(KUMMER + "readings(%d,%s)\n" % (d, [[p, -1 if j is None else j] for p, j in cases]))
    assert sorted(rows[-4:]) == ([
        [42, 1, [1, 1, 1, 0, 0]], [42, 2, [1, 1, 0, 1, 0]],
        [390, 1, [1, 0, 1, 0, 0]], [390, 2, [1, 0, 0, 0, 0]],
    ] if d == 7 else [
        [j, e, [1, int(j == 206), e - 1, e - 1]] for j in [206, 226] for e in [1, 2]
    ])
    for (p, j), (rotation, bits), op in zip(cases, rows[:-4], actual, strict=True):
        def bit(value):
            assert value % p
            return int(pow(value, (p-1)//2, p) != 1)

        minus, pi = (1, 431) if j is None else (-1, 11 + 10*j if d == 7 else 19 + 2*j)
        scalar = (I + bit(minus)*a) * (I + bit(pi)*b)
        linear = sum((s for q, s in zip(bits[2:], ns, strict=True) if q), 0*I)
        if d == 7:
            prediction = scalar * (rotation*I + linear)
        else:
            scalar *= I + bit(minus)*(x + y)
            if rotation:
                gamma = {3: 1, 5: 3, 19: 11}[p]
                twist = 31 if j is None else 1 - 2*j
                prediction = scalar + bit(gamma*twist)*z
            else:
                prediction = scalar * (linear + bits[2]*z)
        assert matches(prediction + op), (d, p, j)
    assert all(matches(op + e) for op, e in zip(V[-2:], expected, strict=True))
    print("All 14 traces, discriminant, both signs and dyadic marks:", d,
          "binary length", len(orders) - (J.dimension() if d == 7 else 0), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for d in (7, 31):
        field(d)
    assert check7() == [71, 71, 71, 86, 86]
    assert check31() == [53, 53, 53, 58, 58]
