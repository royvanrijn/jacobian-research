#!/usr/bin/env python3
"""Finite Hecke-order inputs for the Manin index argument (PARI/GP).

Compute in the full operator span on weight two. No modular degrees,
congruence numbers or Jacobian lattices are inputs. Check the weak map on
the U431=1 order modulo 64 for the 431*31 example. With --symbols also
compute the local cohomological congruence groups at 431 and 3879.
With --semistable check the seed at 8623 and the newspace at 5603.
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
\\ Restrict to the elliptic line at T3=3 and the quadratic factor.
\\ The lifted factor is checked by exact division modulo 2^20 before
\\ allowing denominators 8 in the Hecke polynomials and 4 in the products.
hh=lift(factorpadic(R,2,20)[1,1]);
if(poldegree(hh)!=2 || Mod(R%hh,2^20)!=0 || Mod(hh-h,256)!=0,error("lift"));
rel=(x-3)*hh; X=x-3; Y=X*(X+2)/2;
coords(f)={
  my(a=subst(f%rel,x,x+3),b=polcoef(a,2),v=[polcoef(a,0),polcoef(a,1)-2*b,2*b]);
  if(denominator(v)%2==0,error("basis"));
  return(Mod(v,64));
};
{
ops=matconcat(vector(3,i,coords(Polrev(E[,[2,19,31][i]]/8))~))~;
if(lift(ops)!=[63,16,21;7,47,52;4,55,36],error("old traces"));
u=Mod(55-3,64); v=(11-ops[1,1]-u*ops[1,2])/ops[1,3]; w0=[1,u,v]~;
if(u^2!=coords(X^2)*w0 || u*v!=coords(X*Y)*w0 || v^2!=coords(Y^2)*w0,error("products"));
if(lift(ops*w0)!=[11,3,32]~,error("weak map"));
print("old T2,T3,T19,T31 mod 64: 11 55 3 32");
}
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
old T2,T3,T19,T31 mod 64: 11 55 3 32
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


SEMISTABLE = r"""
p=8623; K=bnfinit(y^3-5*y-36,1); P=K.pol;
if(!isprime(p)||K.disc!=-p||K.no!=1||!bnfcertify(K),error("field"));
a=Mod((y^2+5*y-4)/8,P);
if(charpoly(a)!=x^3+x^2/4-21*x/2-59/4,error("root"));
u=Mod(2436709379*y^2+5118968891*y-54717071719,P);
if(nfeltnorm(K,u)!=-1||abs(bnfisunit(K,u)[1])!=1,error("unit"));
rr=polrootspadic(P,2,76);
rr=vector(3,i,select(t->lift(t)%512==[165,111,236][i],rr)[1]);
at(z,i)=subst(lift(z),y,rr[i]);
bit(z)=lift(z/2^valuation(z,2))%8;
bits(z)=vector(3,i,bit(at(z,i)));
if(bits(u)!=[3,1,5],error("ordering"));
r=select(t->t.e==2,idealprimedec(K,p))[1];
sq(z)=nfmodpr(K,lift(z),r)^((p-1)/2)==1;
g=-(1+7*a)/4; h=-((1-7/4)*a-7*a^2)/4;
if(!sq(u)||!sq(g)||kronecker(71,p)!=-1||nfeltnorm(K,g)!=-71,error("odd places"));
if(vector(3,i,valuation(at(g,i),2))!=[-4,4,0]||bits(g)!=[3,5,7]||bits(u*g)!=[1,5,3],error("dyadic places"));
L=7*x+256*z;
F=(4*x^3-x^2*L-42*x*L^2+59*L^3)/256;
if(F!=71*x^3+8084*x^2*z+306432*x*z^2+3866624*z^3||!polisirreducible(subst(F,z,1)),error("binary cubic"));
if(subst(subst(F,x,0),z,1)%71==0,error("fixed divisor"));
print("8623: certified class number 1, unit 315, normalized generator 153");
f=charpoly(h); E=ellinit([0,polcoef(f,2),0,polcoef(f,1),polcoef(f,0)]);
E=ellchangecurve(E,[1,203/16,1/2,0]);
if(vector(5,i,E[i])!=[1,1,0,-105,-568]||E.disc!=-p*71^2||ellglobalred(E)[1]!=p*71,error("seed"));
if(ellap(E,p)!=-1||ellap(E,71)!=-1||ellap(E,2)!=1,error("signs"));
A=vector(3,i,at(h,i)); D=matrix(3,3,j,i,if(i==j,0,bit(A[i]-A[j])));
if(matrix(3,3,j,i,if(i==j,0,valuation(A[i]-A[j],2)))!=[0,-2,2;-2,0,-2;2,-2,0],error("precisions"));
if(D!=[0,3,1;5,0,5;7,3,0],error("differences"));
action(b)={
  my(V=matrix(3,3,j,i,if(i==j,0,!!setsearch(b,D[j,i]))));
  for(i=1,3,V[i,i]=sum(j=1,3,V[j,i])%2);
  return(vecextract(V,[3,1],[1,3]));
};
if(action([3,7])!=[1,0;1,0]||action([3,5])!=[0,1;1,0],error("4-torsion"));
print("8623*71: elliptic seed, signs -1 -1, H and F on halves");
\\ The two positive Atkin--Lehner signs in the full newspace.
M=msinit(5603,2,1); N=msnew(M);
R=msatkinlehner(M,431,N); S=msatkinlehner(M,13,N);
V=matrixqz(N[1]*matker(matconcat([R-1;S-1])),2);
F=factor(charpoly(mshecke(M,3,V)));
if(#V!=107||matsize(F)[1]!=2||F[1,1]!=x+1||poldegree(F[2,1])!=106,error("orbits"));
if(F[1,2]!=1||F[2,2]!=1||valuation(Mod(F[2,1],2),x-1)!=2,error("primary ranks"));
print("5603: signs ++, T3 simple, degrees 1 106, binary ranks 1 2");
quit
"""

SEMISTABLE_EXPECTED = """8623: certified class number 1, unit 315, normalized generator 153
8623*71: elliptic seed, signs -1 -1, H and F on halves
5603: signs ++, T3 simple, degrees 1 106, binary ranks 1 2"""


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
    parser.add_argument("--semistable", action="store_true", help="check the squarefree examples")
    args = parser.parse_args()
    print("Rational rows are [T3, U431, projector denominator exponent].")
    run(GP, EXPECTED, "256M")
    if args.semistable:
        run(SEMISTABLE, SEMISTABLE_EXPECTED, "3G")
    if args.symbols:
        print("[level, relative rank, rank after U3 cut, block rank, precision, exponents]")
        run(SYMBOLS, SMITH, "1500M")


if __name__ == "__main__":
    main()
