#!/usr/bin/env python3
"""Scalar toric lines over 431. Python 3, PARI/GP and Singular.

Recompute the field inputs, the leading equations and their isolated
supports. The output labels packets by leading data, not by global
Galois orbits. Slopes are binary polynomial masks in the displayed field.
"""
from functools import reduce
from itertools import product
from operator import xor
import re
import subprocess

from check_selmer_line import COMMON


def run(cmd, src):
    job = subprocess.run(cmd, input=src, text=True, capture_output=True, check=True)
    if job.stderr or "?" in job.stdout or "// **" in job.stdout:
        raise ValueError(job.stderr + job.stdout[:1500])
    return job.stdout


GP = COMMON + r"""
R=select(p->p.e==2,idealprimedec(K,431))[1];
bit(a,P)=1-issquare(nfmodpr(K,a,P));
a=(y^2-1)/4;
E=ellinit([1,0,0,0,-1]);
require(E.disc==-431&&ellap(E,431)==-1&&ellap(E,2)==-1,"old");
require(subst(elldivpol(E,2),x,Mod(a,K.pol))==0,"division polynomial");
{
 my(aa=vector(3,i,subst(a,y,roots[i])),M);
 for(h=0,1,
   M=matrix(3,3);
   for(i=1,3,for(j=1,3,if(i!=j,
     my(t=aa[i]-aa[j],v=t/2^valuation(t,2));
     require(padicprec(v,2)>4,"precision");
     M[j,i]=if(h,if(lift(v)%8==3||lift(v)%8==5,1,0),signbit(t)))));
   for(i=1,3,M[i,i]=sum(j=1,3,M[j,i])%2);
   if(h,require(M==[0,0,0;0,0,0;0,0,0]||M==[0,1,1;1,0,1;1,1,0],"F2 scalar"),
       require(M==[0,0,0;1,0,1;1,0,1],"H2")))
}
Q=[41,61,3837469];
rt=[[7,11,23],[12,19,30],[1178043,3692197,2804698]];
Z=[[-y^2+y+1,-3*y^2-7*y-11,-2*y+5],[-y^2-3*y-3,31*y^2-51*y-35,-12*y^2+20*y+13],[-33*y^2-75*y-19,-313*y^2+221*y+989,1532*y^2-2372*y-2051]];
P=vector(3,j,vector(3,i,select(t->nfmodpr(K,y-rt[j][i],t)==0,idealprimedec(K,Q[j]))[1]));
rd(j,x)=vector(3,i,bit(x/Q[j]^idealval(K,x,P[j][i]),P[j][i]));
{
 require(bit(6*y-13,R)==0&&bit(-1,R)==1,"sign");
 for(j=1,3,
  my(q=Q[j],p=P[j],z=Z[j],r=vector(3,i,subst(a,y,rt[j][i])));
  my(M=matrix(3,3,k,i,if(i==k,0,1-issquare(Mod(r[i]-r[k],q)))));
  for(i=1,3,M[i,i]=sum(k=1,3,M[k,i])%2);
  require(isprime(q)&&q%8==if(j==1,1,5)&&#Set(rt[j])==3,"prime");
  require(M==if(j==1,[1,0,1;0,0,0;1,0,1],[1,0,1;0,1,1;1,1,0]),"F");
  require(rd(j,6*y-13)==[1,1,0],"unit");
  for(i=1,3,
    require(nfeltnorm(K,z[i])==if(i==3,q,-q)&&idealval(K,z[i],p[i])==1,"norm");
    require(bit(z[i],R)==0,"level");
    require(dy(z[i])==if(j==1,[[1,5,3],[5,7,5],[5,3,7]],[[5,5,3],[5,5,3],[5,5,5]])[i],"dyadic"));
  require(vector(3,i,rd(j,z[i]))==if(j==1,[[0,1,1],[0,0,0],[0,1,1]],[[0,1,1],[1,0,1],[1,1,0]]),"self"));
 require(vector(3,i,rd(1,Z[2][i]))==[[0,1,1],[0,0,0],[0,1,1]],"61 to 41");
 require(vector(3,i,rd(2,Z[1][i]))==[[0,0,0],[0,1,1],[0,1,1]],"41 to 61");
 require(vector(3,i,rd(2,Z[3][i]))==[[1,1,0],[0,1,1],[1,0,1]],"to 61");
 require(vector(3,i,rd(3,Z[2][i]))==[[1,0,1],[1,1,0],[0,1,1]],"from 61");
 print("PASS 431, 41, 61, 3837469")
}
/* Three independent elliptic checks. Inputs from Cremona's allcurves,
   17671a1, 17671b1, 26291a1. No rank data used. */
{
 my(A=[[1,1,0,8,-37],[1,1,0,13,-32],[1,0,0,358,-26101]]);
 my(t=[(7*y^2-3*y-8)/8,(7*y^2-5*y-8)/8,(-13*y^2+119*y+8)/8]);
 for(k=1,3,
  my(C=ellinit(A[k]),j=if(k==3,2,1),q=Q[j],i0=if(k==1,3,2));
  require(ellglobalred(C)[1]==431*q&&valuation(C.disc,q)==2,"conductor");
  require(ellap(C,431)==if(k==2,1,-1)&&ellap(C,q)==if(k==3,-1,1),"signs");
  require(subst(elldivpol(C,2),x,Mod(t[k],K.pol))==0,"residual");
  my(u=vector(3,i,subst(t[k],y,roots[i])));
  my(v=vector(3,i,subst(t[k],y,rt[j][i])));
  my(M=matrix(3,3,b,i,if(i==b,0,signbit(u[i]-u[b]))));
  for(i=1,3,M[i,i]=sum(b=1,3,M[b,i])%2);
  require(Set(vector(3,i,Vec(M[,i])))==Set([[0,0,0],line(i0)]),"connected");
  require(#Set(vector(3,i,Mod(v[i],q)))==2,"one collision");
  for(i=1,3,if(i!=i0,require(valuation(v[i]-v[i0],q)==0,"toric"))));
 print("PASS integral halves and signs at 17671a1, 17671b1, 26291a1")
}
"""


def singular(code):
    return run(["Singular", "-q"], code + "\n").strip().splitlines()


# Two simultaneous primes in each repeated piece. A matrix mask stores
# its first column in bits 0 and 1, its second column in bits 2 and 3.
def adj(m):
    return (m & 6) | (m >> 3) | ((m & 1) << 3)


def act(m, u):
    return (m % 4 if u & 1 else 0) ^ (m >> 2 if u & 2 else 0)


def repeated():
    table = [(0, 1, 2, 1, 4), (2, 0, 1, 1, 4), (4, 0, 2, 2, 4),
             (6, 0, 1, 1, 16), (9, 7, 2, 1, 2), (11, 9, 1, 1, 2),
             (13, 9, 2, 2, 2), (15, 6, 1, 2, 6)]
    assert {r for r, *_ in table} == {r for r in range(16) if adj(r) == r}
    for r, c, a, b, size in table:
        assert a in (1, 2) and b in (1, 2)
        C = [[r, c], [adj(c), r]]
        vs = "abcd"
        eq = []
        for i, row in enumerate(C):
            u, v = ["(" + "+".join(
                ["1"] + [x for j, x in enumerate(vs) if row[j//2] >> (2*(j % 2)+t) & 1]
            ) + ")" for t in (0, 1)]
            eq += [f"{vs[2*i]}*{v}+{vs[2*i+1]}*{u}", f"{u}^2+{u}*{v}+{v}^2+1"]
        out = singular("ring R=2,(a,b,c,d),dp;ideal J=" + ",".join(eq) +
                       "; ideal L=std(J);dim(L);vdim(L);")
        assert out == ["0", str(size)]
        for x in [(0, 0), (a, b)]:
            y = tuple(3 ^ act(i, x[0]) ^ act(j, x[1]) for i, j in C)
            assert y == ((3, 3) if not x[0] else x)

        def pair(u, v):
            return int(u != v and v != 0)

        M = [sum(pair(u, act(m, v)) << j for j, (m, v) in enumerate(zip(row, (a, b))))
             for row, u in zip(C, (a, b))]
        assert M == ([2, 1] if r in (0, 9) else [1, 2])
    print("PASS all eight self readings and both points of each repeated piece")


def data(row, signs, scale):
    # All entries are binary sums. Works both for symbolic masks and
    # for evaluated rows over extensions. Modulo scalars at B only.
    s, h, a, b, c, d, e, f = row
    i, j = signs

    def N(x, y, z, t=0):
        return [z ^ t, x ^ z, y ^ z, z ^ t]

    H = N(s, b ^ c, a ^ c ^ d ^ e, h)
    H[0] ^= scale
    B = N(s ^ b ^ c, a ^ c, a ^ s ^ b)
    F = N(s, s ^ a ^ c ^ d ^ f ^ scale, a ^ c ^ d ^ f, i*scale)
    G = N(s ^ scale ^ e ^ f, s ^ scale ^ d ^ f ^ b ^ c, d ^ e ^ b ^ c, j*scale)
    return H, B, [(N(a, b, c), F), (N(d, e, f), G)]


def equations(active, signs, full):
    names = "sh" + ("abc" if active[0] else "") + ("def" if active[1] else "")
    coords = [2 << names.index(x) if x in names else 0 for x in "shabcdef"]
    H, B, at = data(coords, signs, full)

    def form(x):
        return "(" + "+".join([c for j, c in enumerate("1"+names) if x >> j & 1] + ["0"]) + ")"

    def det(x, y):
        return f"{x[0]}*{y[1]}+{x[1]}*{y[0]}"

    def cols(m):
        return [list(map(form, m[i::2])) for i in [0, 1]]

    X = cols(H)
    eq = [det(*X)]
    if full:
        # Projector H, so (1+H) B H vanishes.
        for col in X:
            w = ["(" + "+".join(form(B[2*i+j])+"*"+col[j] for j in range(2)) + ")"
                 for i in range(2)]
            for i in range(2):
                eq.append("+".join(form(H[2*i+j] ^ int(i == j))+"*"+w[j] for j in range(2)))
    else:
        eq.append(form(H[1])+"*"+form(B[2])+"+"+form(H[2])+"*"+form(B[1]))
    for use, (P, F) in zip(active, at):
        if use:
            X = cols(P) + cols(F)
            eq.extend(det(x, y) for i, x in enumerate(X) for y in X[:i])
    return names, ",".join(eq)


def components(active, signs, h, full):
    names, eq = equations(active, signs, full)
    seq = ",".join(names)
    # First leave h free. Prove h^2+h (or h^2) and classify all
    # reduced solutions with a fixed h. In the homogeneous case use
    # the b=1 or f=1 chart, checking its complement separately.
    init = f'LIB "primdec.lib";ring R=2,({seq}),dp;ideal J={eq};'
    init += f'ideal A=std(J);reduce(h^2+{full}*h,A);'
    if not full:
        var = "f" if active[1] else "b"
        init += f"ideal E=std(J+ideal({var}));dim(E);J=J+ideal({var}+1);"
    else:
        init += f"J=J+ideal(h+{h});"
    out = singular(init + f"""
ideal L=std(J);dim(L);vdim(L);list U=minAssGTZ(L);
ring S=2,({seq}),lp;option(redSB);setring R;
int i;
for(i=1;i<=size(U);i++){{
  ideal T=std(U[i]);
  if(dim(T)==0){{
    setring S;ideal Z=fglm(R,T);print(string(Z));kill Z;setring R;
  }}else{{print("family "+string(T));}}
  kill T;
}}
""")
    assert out.pop(0) == "0"
    if not full:
        assert out.pop(0) == "0"
    dim, n = int(out.pop(0)), int(out.pop(0))
    if dim:
        assert full and active == (1, 0) and signs == (0, 0) and h == 1
        assert 'family c,a,h+1,s' in out
        out.remove('family c,a,h+1,s')
        assert singular('ring R=2,(s,h,a,b,c,z),dp;ideal J=' + eq +
                        ',h+1,z*c+1;vdim(std(J));') == ['5']
    elif full:
        assert n == (2 if active == (1, 0) and not signs[0] else
                     26+2*signs[1] if all(active) else 6)
    return sorted(out)


def field(p):
    n = p.bit_length()-1

    def mul(x, y):
        a = 0
        while y:
            if y & 1:
                a ^= x
            x <<= 1
            if x >> n:
                x ^= p
            y >>= 1
        return a

    def inv(x):
        assert x
        t = 1
        for _ in range(n-1):
            t = mul(mul(t, x), mul(t, x))
        assert mul(t, x) == 1
        return t

    return mul, inv


def point(row):
    # Lex bases have one free generator, apart from one compositum
    # of degrees two and three, treated over F_64.
    items = row.split(',')
    polys = [p for p in items if p[1:2].isdigit()]
    if not polys:
        mod = 2
        env = {}
    elif len(polys) == 1:
        poly, = polys
        mod = sum(1 << (0 if t == '1' else int(t[1:] or 1)) for t in poly.split('+'))
        env = {poly[0]: 2}
    else:
        assert set(polys) == {'f2+f+1', 'c3+c2+1'}
        mod = 67
        env = {}
        m, _ = field(mod)
        env['c'] = next(x for x in range(64) if m(m(x, x), x ^ 1) == 1)
        env['f'] = next(x for x in range(64) if m(x, x) == x ^ 1)
    mul, inv = field(mod)

    def ev(t):
        v = 1
        for x, j in re.findall(r'([a-z])(\d*)', t):
            for _ in range(int(j or '1')):
                v = mul(v, env[x])
        return v

    for p in items:
        if p not in polys:
            env[p[0]] = reduce(xor, (ev(t) for t in p.split('+')[1:]), 0)
        assert not reduce(xor, (ev(t) for t in p.split('+')))
    return mod, [env.get(x, 0) for x in 'shabcdef']


def line(mul, inv, *mats):
    images = {(1, mul(y, inv(x))) if x else (0, 1)
              for M in mats for x, y in zip(M[:2], M[2:]) if x or y}
    assert len(images) <= 1
    return next(iter(images), None)


def selmer(active, signs, mod, row, full):
    mul, inv = field(mod)
    H, B, at = data(row, signs, full)
    W = line(mul, inv, H)
    lines = [line(mul, inv, P, F) if use else None for use, (P, F) in zip(active, at)]
    assert W

    def det(x, y):
        return mul(x[0], y[1]) ^ mul(x[1], y[0])

    def mv(M, t):
        return tuple(mul(M[i], t[0]) ^ mul(M[i+1], t[1]) for i in [0, 2])

    assert not det(W, mv(B, W))

    def test(v, chosen):
        H0, _, other = data(v, (0, 0), 0)
        cond = [det(W, H0[1:3])]
        for j, (R, F) in enumerate(other):
            if not active[j]:
                continue
            x, y = R[1:3], F[1:3]
            if signs[j] and full:
                cond.extend(i ^ k for i, k in zip(x, mv(at[j][0], y)))
            else:
                cond.extend([det(chosen[j], x), det(chosen[j], y)])
        return cond

    # Norm-one valuation classes, then the global norm-one unit.
    vs = [[1]+[0]*7]
    for j in range(2):
        if active[j]:
            for u in [[1, 0, 1], [0, 1, 1]]:
                vs.append([0]*(2+3*j)+u+[0]*(3-3*j))

    def nullity(chosen):
        piv = {}
        for v in vs:
            a = test(v, chosen)
            for i in range(len(a)):
                if not a[i]:
                    continue
                if i not in piv:
                    piv[i] = [mul(x, inv(a[i])) for x in a]
                    break
                a = [x ^ mul(y, a[i]) for x, y in zip(a, piv[i])]
        return len(vs)-len(piv)

    if active[1] and not lines[1]:
        assert signs == (1, 0) and row == [1, 1, 1, 0, 0, 0, 0, 0]
        # The first three constraints already kill all but the last
        # two coordinates. On that plane the two local readings coincide
        # and are independent of the first three constraints.
        assert [nullity([lines[0], b]) for b in [(1, 0), (0, 1), (1, 1)]] == [1]*3
        fixed = [test(v, [lines[0], (1, 0)])[:3] for v in vs]
        assert fixed == [[1, 1, 0], [1, 0, 1], [0, 1, 0], [0]*3, [0]*3]
        for j, v in enumerate(vs[3:]):
            P, F = data(v, (0, 0), 0)[2][1]
            assert P[1:3] == F[1:3] == [[0, 1], [1, 0]][j]
        return W, lines, 1
    if active[0] and not lines[0]:
        assert signs == (1, 1) and row == [1, 0, 0, 0, 0, 1, 0, 0]
    return W, lines, nullity(lines)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(run(["gp", "-fq"], GP).strip())
    repeated()
    match = set()
    for active in [(1, 0), (0, 1), (1, 1)]:
        Q = [p for p, use in zip([41, 61], active) if use]
        for i, j, h in product(range(1+active[0]), range(1+active[1]), range(2)):
            signs = (i, j)
            print("Q", Q, "U431", 2*h-1, "added U",
                  [1-2*v for v, use in zip(signs, active) if use])
            for full in [1, 0]:
                if not full and active == (1, 0) and h and not i:
                    assert selmer(active, signs, 2, [0, 1, 0, 1, 0, 0, 0, 0], 1) == (
                        (0, 1), [(0, 1), None], 1)
                    print("  family W=2 L=2 rank=1")
                    continue
                for eq in components(active, signs, h, full):
                    mod, row = point(eq)
                    W, lines, rank = selmer(active, signs, mod, row, full)

                    if mod == 7 and all(active) and i == j == h == 1 and W == (1, 2):
                        if full and lines == [(1, 1), (1, 0)] and rank == 0:
                            match.add(0)
                        if not full and lines == [(1, 3)]*2 and rank == 1:
                            match.add(1)

                    def lab(w):
                        return {(1, 0): "1", (0, 1): "2", (1, 1): "3",
                                None: "?"}.get(w) or "x"+str(w[1])

                    print(" ", "full" if full else "shallow", mod, *row, "=>", lab(W),
                          *(lab(l) for use, l in zip(active, lines) if use), "rank", rank)


    assert match == {0, 1}
    print("PASS joint common connected line, ranks 0 and 1")


if __name__ == "__main__":
    main()
