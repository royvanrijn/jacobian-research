#!/usr/bin/env python3
"""Cubic products at 7223, 5791 and 59471. Run with Python 3.12 and PARI/GP 2.15.4.

Field prediction at 5791 (96daf38ff) before testing the good-prime marks at 179 and 307.
The block, x=T3, u=1+U5791 and the controls 19,43 are known.
Put D_l=T_l+1. All four D_l have linear term x+u. Predict, modulo m^4,

    D_43 D_179 = x^2 + x^3 + u x^2,
    D_43 D_307 = x^2.

The test uses equality up to inversion of the mod-12 classes in the
octic field. The primes are 3 mod 8 and inert in the cubic.
"""

import argparse
import subprocess

FIELD = r"""
{
  P=y^3-y^2-6*y+32;
  a=Mod(-3*y^2+y+39,P);
  A=trace(a); B=trace(1/a);
  R=x^4-2*A*x^2-8*x+(A^2-4*B);
  if(norm(a)!=1 || R!=x^4-158*x^2-8*x-2651,error("quartic"));
  M=polredabs(polcompositum(R,x^2+5791)[1]);
  if(poldegree(M)!=8,error("degree"));
  W=bnfinit(M,1);
  if(W.cyc!=[132] || bnfcertify(W)!=1,error("octic class group"));
  pr=[19,43,179,307,79,163];
  b=vector(#pr,i,
    my(p=pr[i],Q=select(t->t.f==1,idealprimedec(W,p)));
    if(!isprime(p)||p%4!=3||!polisirreducible(Mod(1,p)*P)||#Q!=2,error("probe"));
    my(s=vecsort(vector(2,j,bnfisprincipal(W,Q[j],0)[1]%12)));
    if(!setsearch([[1,11],[5,7]],s),error("class pair"));
    print([p,s]); s[1]);
  if(b[1]==b[2] || b[1]!=b[3] || b[2]!=b[4] || b[5]==b[6],error("prediction"));
}
"""


# Prediction 10d79d8e6. Same two prime names at both levels. The 5791 probe actions at 79 and
# 163 are known. Before the 59471 probe run, predict D79 D163 = D79^2
# there, whereas D79 D163 = D79^2 + D79^3 at 5791. The certificate
# only needs a positive twelfth-power relation in the octic class group.
SECOND_FIELD = r"""
{
  P=y^3-y^2+26*y-88;
  a=Mod(6681116846821*y^2-1349389099077587*y+3758271130585003,P);
  if(norm(a)!=1,error("norm"));
  A=trace(a); B=trace(1/a);
  R=polredabs(x^4-2*A*x^2-8*x+(A^2-4*B));
  if(R!=x^4-19*x^2-32*x+4,error("quartic"));
  M=polredabs(polcompositum(R,x^2+59471)[1]);
  if(poldegree(M)!=8,error("degree"));
  W=bnfinit(M,1);
  pr=[79,163];
  Q=vector(2,i,my(p=pr[i],s=select(t->t.f==1,idealprimedec(W,p)));
    if(!isprime(p)||p%4!=3||!polisirreducible(Mod(1,p)*P)||#s!=2,error("probe"));s);
  found=0;
  for(i=1,2,for(j=1,2,
    v=idealdiv(W,Q[1][i],Q[2][j]);
    e=bnfisprincipal(W,v,0);
    if(e%12!=0,next);
    h=matid(8);
    for(k=1,#e,h=idealmul(W,h,idealpow(W,W.gen[k],e[k]/12)));
    J=idealdiv(W,v,idealpow(W,h,12));
    b=bnfisprincipal(W,J,5);
    if(b[1]!=0||idealhnf(W,nffactorback(W,b[2]))!=J,error("ideal identity"));
    found=1;break(2)));
  if(!found,error("no certificate"));
  print("PASS 59471 ideal ratio is a twelfth power modulo principal ideals")
}
"""


def run_gp(source):
    result = subprocess.run(
        ["gp", "-fqs", "512M"], input=source, text=True, capture_output=True, check=True
    )
    if result.stderr:
        raise ValueError(result.stderr)
    print(result.stdout.strip())


CLASS_7223 = r"""
{
  K=bnfinit(x^2-x+1806,1);
  if(K.disc!=-7223 || K.cyc!=[84] || bnfcertify(K)!=1,error("quadratic field"));
  P=x^3-x^2-2*x-32;
  pr=[7,19,107];
  b=vector(3,i,my(p=pr[i],Q=idealprimedec(K,p));
    if(p%4!=3 || !polisirreducible(Mod(1,p)*P) || kronecker(233,p)!=1 || #Q!=2,error("probe"));
    bnfisprincipal(K,Q[1],0)[1]%4);
  if(b!=[0,2,0],error("C4"));
  print([pr,b])
}
"""

SYMBOLS = r"""
{
  N=5791; M=msinit(N,2,1); d=msdim(M);
  E=Mat(apply(t->Col(t),mseval(M,matid(d))));
  paths=mspathgens(M)[1];
  for(a=matsize(E)[1]+1,#paths,
    if(mseval(M,matid(d),paths[a])!=0,error("extra path")));
  if(matsize(E)[1]>#paths||denominator(E)!=1||matrank(Mod(E,2))!=d,error("symbol lattice"));
  B=Mod(matid(d),2);
  forprime(p=2,5,
    H=mshecke(M,p); if(denominator(H)!=1,error("integrality"));
    T=Mod(H-(p!=3),2); if(p==3,X=T); if(p==2,J=T);
    B=B*matker(T^512*B);
    if(matsize(B)!=[483,if(p==2,17,if(p==3,9,8))],error("primary cut")));
  V=msatkinlehner(M,N);
  if(denominator(V)!=1,error("sign lattice"));
  U=Mod(V+1,2);
  G=[X,U,J]; G=vector(3,i,my(W=matinverseimage(B,G[i]*B));if(B*W!=G[i]*B,error("unstable"));W);
  X=G[1]; U=G[2]; J=G[3];
  if(X*U!=U*X||X^4!=0||U^2!=0||U*X^3!=0,error("presentation"));
  basis=Mat(apply(t->Col(concat(Vec(t))),[X^0,X,U,X^2,U*X,X^3,U*X^2,J]));
  if(matrank(basis)!=8,error("faithfulness"));
  pr=[19,43,179,307,79,163];
  D=vector(#pr,i,
    my(H=mshecke(M,pr[i]),T,A,coords);
    if(denominator(H)!=1,error("probe lattice"));
    T=Mod(H-1,2); A=matinverseimage(B,T*B);
    if(B*A!=T*B,error("probe stability"));
    coords=lift(matinverseimage(basis,Col(concat(Vec(A))))~);
    print([pr[i],coords]);
    if(coords[1..3]!=[0,1,1]||coords[8]!=0||A^2!=X^2,error("linear terms or square")); A);
  C=X^3+U*X^2;
  if(C==0||D[2]*D[1]!=X^2+C||D[2]*D[3]!=X^2+C||D[2]*D[4]!=X^2,error("mixed product"));
  if(D[5]*D[6]!=D[5]^2+D[5]^3||D[5]^3==0,error("same names"));
  print("PASS 5791 products")
}

"""


def symbols_59471():
    from check_59471_symbols import Manin, flat, mul, primary, rank, restrict, shift

    # The single T3 cut and its justification are those of Appendix B.
    M = Manin(59471)
    T = shift(M.hecke(3))
    B = primary(T)
    assert len(B) == 16
    x = restrict(T, B)
    u = restrict(shift(M.fricke()), B)
    t = restrict(shift(M.hecke(2)), B)
    I = [1 << i for i in range(len(B))]
    X = [I, x, mul(x, x), mul(x, mul(x, x))]
    basis = X + [mul(u, a) for a in X[:3]] + [t]
    assert rank([flat(w) for w in basis]) == 8
    for p in (79, 163):
        assert restrict(shift(M.hecke(p)), B) == x
    assert rank(X[3]) == 4 and not any(mul(x, X[3]))
    print("PASS 59471 D79 = D163 = D3, cube rank 4")


def symbols_7223():
    from check_7223_symbols import Composite
    from check_59471_symbols import add, flat, mul, primary, rank, restrict, shift

    M = Composite()
    B = [1 << i for i in range(len(M.free))]
    for p, n in [(3, 176), (7, 48)]:
        T = restrict(shift(M.hecke(p)), B)
        B = mul(B, primary(T))
        assert len(B) == n
    y, t, u, v, a, b, c = [
        restrict(shift(M.hecke(p)), B) for p in (3, 2, 31, 233, 19, 7, 107)
    ]
    I = [1 << i for i in range(len(B))]
    powers = [I]
    for _ in range(6):
        powers.append(mul(powers[-1], y))
    uv = mul(u, v)
    C = [mul(z, w) for z in [I, u, v] for w in powers[:6]] + [uv, mul(y, uv)]
    A = C + [mul(t, w) for w in powers[:4]]
    assert rank(list(map(flat, A))) == 24
    # Compute ideal powers as spans of operators, not images on homology.
    from check_59471_symbols import echelon

    layer = A
    levels = {}
    for i, dim in enumerate((23, 19, 14, 9), 1):
        cols = [mul(g, w) for g in [u, v, t, y] for w in layer]
        pivots, _ = echelon(list(map(flat, cols)))
        layer = [cols[mask.bit_length() - 1] for _, mask in pivots.values()]
        assert rank(list(map(flat, layer))) == dim
        levels[i] = list(map(flat, layer))

    def inside(w, i):
        return rank(levels[i] + [flat(w)]) == len(levels[i])

    assert not inside(u, 2) and all(inside(add(w, u), 2) for w in [a, b, c])
    # T19-1 has genus degree zero, T3 degree one. Both u and v
    # cannot be invariant, since (1+y)*v*y^4 is nonzero.
    high = mul(shift(y), mul(v, powers[4]))
    assert any(high) and a == add(add(u, mul(shift(u), powers[4])), high)
    assert not any(mul(a, a))
    top = mul(u, powers[2])
    assert inside(top, 3) and not inside(top, 4)
    assert mul(a, b) == add(top, mul(u, powers[4]))
    assert inside(add(mul(a, c), top), 4)
    print("PASS 7223 D19^2 = 0, D19 D7 = u(Y^2+Y^4), D19 D107 = uY^2 mod m^4")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--symbols",
        action="store_true",
        help="Run just the separate Hecke calculations.",
    )
    args = parser.parse_args()
    if args.symbols:
        run_gp(SYMBOLS)
        symbols_59471()
        symbols_7223()
    else:
        run_gp(FIELD)
        run_gp(SECOND_FIELD)
        run_gp(CLASS_7223)
