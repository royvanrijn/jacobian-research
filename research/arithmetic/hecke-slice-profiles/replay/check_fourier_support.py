#!/usr/bin/env python3
"""Check squarefree Fourier indices using the fields alone.

Python 3.12 and PARI/GP 2.15.4. The depths are inputs from the prime
readings. No modular symbols, coefficient counts or density estimates.
"""

import json
import subprocess
from math import prod

# The four sign triples of product one give the quartic on the sums
# of the three signed square roots of the conjugates of -uu.
GP = r"""
{
for(i=1,4,
  N=[431,2351,5791,10487][i];
  P=[y^3-y-8,y^3-y^2+6*y+16,y^3-y^2-6*y+32,y^3-y^2+2*y-40][i];
  K=bnfinit(P,1);
  L=bnfinit(y^2-y+(N+1)/4,1);
  if(!isprime(N)||!bnfcertify(K)||!bnfcertify(L)||K.disc!=-N||L.disc!=-N,error("fields"));
  if(K.no%2==0||#idealprimedec(K,2)!=3,error("hypotheses"));
  uu=K.fu[1]; if(nfeltnorm(K,uu)==1,uu=-uu);
  if(nfeltnorm(K,uu)!=-1||abs(bnfisunit(K,uu)[1])!=1,error("unit"));
  a=-nfelttrace(K,uu); b=-nfelttrace(K,1/uu);
  M=nfinit(x^4-2*a*x^2-8*x+a^2-4*b);
  V=List();
  forprime(p=3,131,
    W=select(v->v.f==2,idealprimedec(K,p));
    bit=0;
    if(#W,bit=(nfmodpr(K,uu,W[1])^((p^2-1)/2)==-1));
    if(bit!=(#idealprimedec(M,p)==1),error("quartic test at ",p));
    if(bit,listput(V,p)));
  print([N,K.no,L.no,Vec(V)]))
}
"""


def main():
    job = subprocess.run(["gp", "-fq"], input=GP, text=True, capture_output=True, check=True)
    if job.stderr:
        raise ValueError(job.stderr)
    cases = [
        # level, cubic and quadratic class numbers, depth, first r-1 primes
        (431, 1, 21, 2, [13]),
        (2351, 1, 63, 3, [13, 29]),
        (5791, 5, 33, 4, [3, 13, 17]),
        (10487, 1, 81, 5, [5, 11, 47, 83]),
    ]
    for row, expected in zip(job.stdout.splitlines(), cases, strict=True):
        level, cubic, quadratic, depth, primes = expected
        n, h, h0, active = json.loads(row)
        if (n, h, h0, active[:depth - 1]) != (level, cubic, quadratic, primes):
            raise ValueError(row)
        print(n, "depth input", depth, "primes", primes, "index", prod(primes))


if __name__ == "__main__":
    main()
