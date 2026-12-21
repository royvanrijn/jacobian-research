#!/usr/bin/env python3
"""Finite Hecke-order inputs for the Manin index argument at 431 (PARI/GP).

Compute in the full operator span on weight two. No modular degrees,
congruence numbers or Jacobian lattices are inputs. With --symbols also
compute the local cohomological congruence groups at 431 and 3879.
"""
import argparse
import subprocess


GP = r"""
M = mfinit([431,2],0);
H = mfheckemat(M,[1..72]);
T = H[3]; P = charpoly(T); F = factor(P);
{
if(poldegree(P)!=36 || !issquarefree(P), error("spectrum"));
if(vector(matsize(F)[1],j,poldegree(F[j,1]))!=[1,1,3,3,4,24], error("orbits"));
R = F[6,1];
if(subst(P,x,1) || subst(P,x,3) || !(subst(P,x,0)%2),error("roots or unit"));
if(valuation(Mod(P,2),x-1)!=4 || valuation(Mod(R,2),x-1)!=2,error("primary rank"));
print("T3: simple, degrees 1 1 3 3 4 24, unit, binary ranks 4 and 2");
}
\\ A cyclic vector identifies operators commuting with T with their values on w.
w = vector(36,i,i)~;
K = matconcat(vector(36,i,T^(i-1)*w));
if(matrank(K)!=36,error("not cyclic"));
A = matconcat(vector(72,n,H[n]*w)); D = denominator(A);
\\ Hensel factor on the two dimensions from the degree-24 orbit.
h = x^2+34*x+129;
if(Mod(R%h,256)!=0 || valuation(poldisc(h),2)!=7,error("quadratic"));
E = 8*K^-1*A;
if(denominator(E)%2==0,error("power denominators"));
remainders = vector(72,n,Polrev(E[,n])%h);
for(n=1,72,if(Mod(remainders[n],8)!=0,error("coefficient order")));
if(Mod(remainders[2]-8*x,16)!=0,error("T2 generator"));
print("quadratic: discriminant valuation 7, T2 = T3 mod 2 in the order");
B = mathnf(D*A,1); C = B[1]; U = B[2][,37..72];
if(D*A*U!=C || denominator(C^-1*D*A)!=1,error("lattice"));
L = vector(72,n,C^-1*H[n]*C);
for(n=1,72,if(H[n]*T!=T*H[n] || denominator(L[n])!=1,error("order")));
levelop = mfheckemat(M,431);
{
forstep(a=1,3,2,
  g=P/(x-a); e=subst(g,x,T)/subst(g,x,a);
  if(e^2!=e || trace(e)!=1 || e*levelop!=(a-2)*e,error("rational line"));
  v=C^-1*D*e*w; c=U*v;
  if(sum(n=1,72,c[n]*H[n])!=e,error("projector expression"));
  print([a,a-2,valuation(denominator(v),2)]);
);
}
\\ Full degree-24 coefficient order and a 2-maximal order in the same basis.
A24 = matconcat(vector(72,n,Vecrev(Polrev(E[,n]/8)%R,24)~));
D24 = denominator(A24); B24 = mathnf(D24*A24)/D24;
basis = nfbasis([R,[2]]);
N24 = matconcat(vector(24,j,Vecrev(basis[j],24)~));
if(denominator(N24^-1*B24)%2==0,error("normalisation"));
print("order and normalisation ",[valuation(matdet(B24),2),valuation(matdet(N24),2)]);
quit
"""

EXPECTED = """T3: simple, degrees 1 1 3 3 4 24, unit, binary ranks 4 and 2
quadratic: discriminant valuation 7, T2 = T3 mod 2 in the order
[1, -1, 1]
[3, 1, 3]
order and normalisation [-9, -11]"""


# Separate test on full relative cohomology, with no rational sign projection.
# At 3879 first take the integral kernel of U3. In both tests the (T5-1)
# primary lattice is found by lifting the kernel of (T5-1)^2 modulo two.
SYMBOLS = r"""
rows(A,v) = vecextract(A~,v)~;
p = charpoly(mfheckemat(mfinit([431,2],0),5)); q = subst(p,x,-x);
if(!issquarefree(p*q) || valuation(Mod(p,2),x-1)!=4,error("T5 spectrum"));
probe(n) = {
  my(M=msinit(n,2), m=msdim(M), E=matid(m), T=mshecke(M,5), K=E);
  my(values=matconcat(vector(m,j,mseval(M,E[,j])~)));
  if(denominator(values)!=1 || matrank(Mod(values,2))!=m,error("symbol lattice"));
  if(n!=431,
    my(U=mshecke(M,3));
    K=matker(U);
    if(denominator(K)!=1 || U*T!=T*U || matrank(Mod(K,2))!=#K,error("U3 kernel"));
    if(matrank(Mod(U,2)^2)+#K!=m,error("U3 primary"));
  );
  my(r=factor(if(n==431,p,q))[6,1], g=if(n==431,p,p*q)/r);
  if(poldegree(r)!=24 || valuation(Mod(r,2),x-1)!=2,error("twisted orbit"));
  my(e=g*lift(Mod(g,r)^-1), d=-valuation(e,2));
  if(e%r!=1 || e%g!=0 || d<=0,error("orbit projector"));
  my(Y=(T-1)^2, Z=Mod(Y*K,2), V=K*lift(matker(Z)), c=#V);
  my(F=vecextract(K,matindexrank(Z)[2]), pi=matindexrank(Mod(V,2))[1]);
  my(C=Mod(matconcat([V,Y*F]),2), piv=matindexrank(C)[1]);
  if(#piv!=#K,error("kernel and image fail to split"));
  my(left=rows(C,piv)^-1);
  \\ V is a graph over the kernel. Correct YV = V*A one binary digit at a time.
  \\ Modulo 2, A vanishes. The correction to V is thus found via Y*F.
  for(i=1,d-1,
    my(YV=Y*V,A=lift(Mod(rows(V,pi)^-1,2^(i+1))*rows(YV,pi)));
    my(R=Mod((YV-V*A)/2^i,2), delta=left*rows(R,piv));
    if(C*delta!=R,error("graph lift"));
    V=V+2^i*F*lift(rows(delta,Str(c+1,"..",#K)));
  );
  my(S=Mod(rows(V,pi)^-1,2^d)*rows(T*V,pi));
  if(Mod(T*V,2^d)!=V*S,error("not T5 stable"));
  my(A=lift(subst(Mod(2^d*e,2^d),x,S)), W=matsnf(A));
  my(exps=select(j->j>0,vector(c,i,d-min(d,valuation(W[i],2)))));
  print([n,m,#K,c,d,exps]);
}
probe(431)
probe(3879)
quit
"""

SMITH = """[431, 73, 73, 8, 8, [1, 1, 3, 3]]
[3879, 865, 576, 16, 12, [2, 2, 4, 4]]"""


def run(code, expected, stack):
    result = subprocess.run(
        ["gp", "-fq", "-s", stack], input=code, capture_output=True, text=True, check=True
    )
    if result.stderr or result.stdout.strip() != expected:
        raise SystemExit(result.stderr + result.stdout)
    print(result.stdout.strip())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--symbols", action="store_true", help="also check both cohomology lattices")
    args = parser.parse_args()
    print("Rational rows are [T3, U431, projector denominator exponent].")
    run(GP, EXPECTED, "256M")
    if args.symbols:
        print("[level, relative rank, rank after U3 cut, block rank, precision, exponents]")
        run(SYMBOLS, SMITH, "1500M")


if __name__ == "__main__":
    main()
