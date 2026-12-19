#!/usr/bin/env python3
"""Separated primes for the fixed-determinant tangent problem. Field data only."""

import json
import subprocess


PROGRAM = r"""
{
  rows=[[37087,x^3-x^2+28*x+128,193,11,1],
        [36191,x^3+41*x-106,257,3,2]];
  for(i=1,#rows,
    N=rows[i][1]; f=rows[i][2]; t=rows[i][3]; q=rows[i][4]; h=rows[i][5];
    if(!isprime(N)||!isprime(q)||!isprime(t)||!polisirreducible(f),error("input"));
    K=bnfinit(f,1);
    if(!bnfcertify(K)||K.disc!=-N||K.cyc!=vector(h,j,2),error("class group"));
    if(#idealprimedec(K,2)!=3||#idealprimedec(K,q)!=1,error("residual system"));
    if(q%4!=3||kronecker(N,q)!=-1||t%8!=1,error("marks"));
    v=idealprimedec(K,t);
    if(#v!=3,error("not split"));
    M=matrix(h,3,a,b,bnfisprincipal(K,v[b],0)[a]);
    if(matrank(Mod(M,2))!=h||Mod(M,2)*[1,1,1]~!=vector(h,j,0)~,error("restriction"));
    print([N,t,q,h,vector(3,j,Vec(M[,j]))]))
}
"""


def main():
    run = subprocess.run(["gp", "-fq", "-s", "128M"], text=True, input=PROGRAM,
                         check=True, capture_output=True)
    if run.stderr:
        raise ValueError(run.stderr)
    for line, expected in zip(run.stdout.splitlines(), (37087, 36191), strict=True):
        level, split, sign, rank, columns = json.loads(line)
        if level != expected:
            raise ValueError(level)
        print(f"PASS {level} sign {sign}, split {split}, "
              f"rank {rank}, class columns {columns}")


if __name__ == "__main__":
    main()
