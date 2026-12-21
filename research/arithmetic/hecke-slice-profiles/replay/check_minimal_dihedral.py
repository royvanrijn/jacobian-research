#!/usr/bin/env python3
"""Companion P9. Check the fields, then bound depths with one T_q each.

Uses PARI/GP 2.15.4. No Hecke tables are inputs. The first calculation
uses only fields and specified units. The second uses rational plus symbols. The last check separates the two
original involutions at composite level before reduction, testing the sign
ranks of Theorem D. It does not compute integral eigensublattice indices.
"""
import json
import subprocess

FIELDS = r"""
{
for(i=1,4,
  N=[1319,2039,7279,4119][i]; q=[3,3,5,5][i];
  p=[x^5-x^4+5*x^3+x^2-6*x-32,x^5-2*x^4-x^3-6*x^2+48*x-32,
     x^5-x^3-44*x^2-4*x-96,x^3-x^2-2*x-24][i];
  u=[(61*x^4-158*x^3-185*x^2+26*x+792)/8,
     (243*x^4-754*x^3-375*x^2+4078*x-2580)/4,
     (18412813*x^4+280708594*x^3-1321012929*x^2+696401122*x-2907181944)/24,
     9941179*x^2-19315057*x-54854791][i];
  n=poldegree(p); K=bnfinit(p,1); Q=bnfinit(quadpoly(-N),1);
  if(!issquarefree(N)||N%8!=7||!polisirreducible(p)||polgalois(p)[1]!=2*n,error("group"));
  if(K.sign[1]!=1||K.disc!=(-N)^((n-1)/2)||!bnfcertify(K)||!bnfcertify(Q),error("field"));
  if(#idealprimedec(K,q)!=1||N%q==0,error("rotation"));
  if(denominator(nfalgtobasis(K,u))!=1||abs(nfeltnorm(K,u))!=1,error("unit"));
  f=nffactor(nfinit(subst(p,x,y)),p)[2,1];
  a=[[1,3,2,4,5],[1,3,2,4,5],[1,4,3,2,5],[1,2,3]][i];
  r=polrootspadic(p,2,70);
  if(#r!=n||poldegree(f)!=2,error("dyadic splitting"));
  v=vector(n,j,subst(u,x,r[a[j]]));
  if(vecmin(vector(n,j,padicprec(v[j],2)))<3,error("unit precision"));
  E=matrix(n,n,j,h,subst(lift(subst(f,x,r[a[h]])),y,r[a[j]]));
  for(j=1,n,for(h=1,n,
     if(padicprec(E[j,h],2)<40,error("edge precision"));
     if((valuation(E[j,h],2)>=40)!=(abs(j-h)==1||abs(j-h)==n-1),error("polygon"))));
  w=apply(b->lift(b)%8,v); e=apply(b->b%4==3,w); g=apply(b->b==3||b==5,w);
  if(vecmax(e)==vecmin(e),error("constant inertia"));
  bits=vector((n-1)/2,h,sum(j=1,n,e[j]*(g[1+(j-1+h)%n]+g[1+(j-1-h)%n]))%2);
  print([N,n,Q.cyc,K.no,w,bits,q]))
}
"""
SYMBOLS = r"""
{
for(i=1,4,
  N=[1319,2039,7279,4119][i]; q=[3,3,5,5][i];
  M=msinit(N,2,1); T=mshecke(M,q);
  if(denominator(T)!=1,error("integrality"));
  A=Mod(T,2); B=if(i==4,A+1,A^2+A+1);
  while(matrank(B*B)!=matrank(B),B=B*B);
  print([N,q,msdim(M)-matrank(B)]))
}
"""


SIGNS = r"""
{
for(i=1,2,
 N=[4119,7279][i]; p=[3,29][i];
 M=msinit(N,2,1); P=msatkinlehner(M,p);Q=msatkinlehner(M,N/p);
 if(P^2!=matid(#P)||Q^2!=matid(#Q)||P*Q!=Q*P,error("signs"));
 total=0;
 forstep(j=1,-1,-2,forstep(l=1,-1,-2,
  K=matker(matconcat([P-j;Q-l]));L=matrixqz(K,2);total+=#L;
  if(#L!=#K||matrank(Mod(1,2)*L)!=#L,error("sign lattice"));
  T=mshecke(M,5,L); if(denominator(T)%2==0,error("operator"));
  A=Mod(1,2)*T; B=if(i==1,A+1,A^2+A+1);
  while(matrank(B*B)!=matrank(B),B=B*B);
  print([N,j,l,#L,#L-matrank(B)])));
 if(total!=#P,error("sum")))
}
"""


def calculate(program):
    run = subprocess.run(["gp", "-fqs", "1024M"], input=program, text=True,
                         check=True, capture_output=True)
    if run.stderr:
        raise RuntimeError(run.stderr)
    return list(map(json.loads, run.stdout.splitlines()))


def main():
    fields = calculate(FIELDS)
    if fields != [
        [1319, 5, [45], 1, [7, 1, 3, 5, 7], [0, 1], 3],
        [2039, 5, [45], 1, [5, 7, 1, 7, 5], [0, 0], 3],
        [7279, 5, [70], 1, [1, 1, 5, 3, 7], [0, 1], 5],
        [4119, 3, [54], 1, [5, 7, 5], [0], 5],
    ]:
        raise ValueError(fields)
    print("PASS field inputs and dyadic readings", fields)
    symbols = calculate(SYMBOLS)
    if symbols != [[1319, 3, 8], [2039, 3, 12], [7279, 5, 16], [4119, 5, 12]]:
        raise ValueError(symbols)
    predicted = []
    for (level, n, [order], _, _, bits, q), (target, prime, dim) in zip(
            fields, symbols, strict=True):
        depth = 2 if any(bits) else 3  # lower bound
        length = 2 * (order & -order) * depth
        if (target, prime, dim) != (level, q, length * (2 if n == 5 else 1)):
            raise ValueError((level, q, dim))
        if level in (4119, 7279):
            # Two original signs. Both quadratic groups have 2-part of order two.
            d = order & -order
            a = (length - 2 * d) // 4
            for j in (1, -1):
                for l in (1, -1):
                    rank = a + (d if j * l == -1 else 0)
                    predicted.append((level, j, l, rank * (2 if n == 5 else 1)))
        print("PASS", level, "T", q, "primary", dim, "depth", depth, "length", length)

    observed = [(N, j, l, rank) for N, j, l, _, rank in calculate(SIGNS)]
    if sorted(predicted) != sorted(observed):
        raise ValueError((predicted, observed))
    print("PASS both original signs, binary dimensions", observed)


if __name__ == "__main__":
    main()
