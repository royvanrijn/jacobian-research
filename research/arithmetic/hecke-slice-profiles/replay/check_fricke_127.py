#!/usr/bin/env python3
"""Rational Hecke and sign checks at 127. Run with Python 3 and PARI/GP.

The proof deduces freeness from the residue module. These checks use
no auxiliary level, no reduction of a rational matrix basis and no
assumption that a pair of eigenforms already agrees modulo two.
"""
import json
import subprocess


GP = r"""
{
  N=127; g=x^3+3*x^2-3;
  f=x^7-3*x^6-12*x^5+39*x^4+26*x^3-128*x^2+64*x+16;
  h=x^3+x^2+1;
  if(!isprime(N)||N%8!=7||kronecker(-N,3)!=-1,error("level or inertness"));
  if(!polisirreducible(Mod(h,2))||Mod(g-h,2)!=0||Mod(f-x^4*h,2)!=0,error("factor"));
  if((f%g)!=82*x^2+136*x-176||valuation(polresultant(g,f),2)!=3,error("depth"));
  if(qfbclassno(-N)!=5,error("class number"));
  F=mfinit([N,2],0);
  T=mfheckemat(F,3);
  if(charpoly(T)!=g*f,error("newspace"));
  V=matker(subst(g,x,T)); J=matker(subst(f,x,T));
  if(matsize(V)!=[10,3]||matsize(J)!=[10,7],error("dimensions"));
  L=[3,5,7];
  d=vector(3,i,my(A=mfheckemat(F,L[i])*V,B=matinverseimage(V,A));
    if(V*B!=A,error("restriction"));matdet(B));
  E=matrix(3,3,i,j,(1-kronecker([-1,2,N][j],L[i]))/2);
  if(matrank(Mod(E,2))!=3,error("quadratic characters"));
  print([d,Vec(apply(v->Vec(v),Vec(E~)))]);
  W=-mfheckemat(F,N);
  if(W*V!=V||W*J!=-J,error("Fricke signs"));
  \\ A nonzero regular differential in genus 10 has at most 18 zeros.
  \\ Rows 0 to 19 therefore detect the integral expansion lattice at 2.
  Q=mfcoefs(F,19);
  A=matrixqz(Q*V,-2); B=matrixqz(Q*J,-2);
  if(matrank(Mod(A,2))!=3||matrank(Mod(B,2))!=7,error("saturation"));
  C=concat(A,B);
  print([matrank(Mod(C,2)),Vec(select(t->t!=0,matsnf(C)))]);
  M=msinit(N,2,1); H=mshecke(M,3); W=msatkinlehner(M,N);
  if(charpoly(H)!=(x-4)*g*f,error("relative symbols"));
  V=matker(subst(g,x,H)); J=matker(subst(f,x,H));
  if(W*V!=V||W*J!=-J,error("symbol signs"));
  print([matsize(V)[2],matsize(J)[2],polresultant(g,f)])
}
"""


def main():
    job = subprocess.run(["gp", "-fqs", "256M"], input=GP, text=True,
                         check=True, capture_output=True)
    if job.stderr:
        raise ValueError(job.stderr)
    results = [json.loads(row) for row in job.stdout.splitlines()]
    if results != [[[3, -1, 3], [[1, 1, 0], [0, 1, 1], [1, 0, 0]]],
                   [7, [2, 2, 2, 1, 1, 1, 1, 1, 1, 1]], [3, 7, -7928]]:
        raise ValueError(results)
    print("PASS 127 newspace determinants and quadratic characters", results[0])
    print("PASS 127 combined sign rank and Smith factors", results[1])
    print("PASS opposite signs by forms and symbols, degrees and resultant", results[2])


if __name__ == "__main__":
    main()
