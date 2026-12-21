#!/usr/bin/env python3
"""Recover the recorded depth by the Hilbert symbol at 59471 using PARI/GP only."""
import json
import subprocess

from check_prime_depth import quartic_symbol

FIELD = r"""
{
N=59471;P=y^3-y^2+26*y-88;
K=bnfinit(P,1);
if(!isprime(N)||!bnfcertify(K)||K.no!=1||K.disc!=-N,error("field"));
u=Mod(-6681116846821*y^2+1349389099077587*y-3758271130585003,P);
if(abs(bnfisunit(K,u)[1])!=1||nfeltnorm(K,u)!=-1,error("unit"));
r=polrootspadic(P,2,200);if(#r!=3,error("places"));
Z=vector(3,j,subst(lift(u),y,r[j]));
if(vecmin(vector(3,j,padicprec(Z[j],2)))<3,error("precision"));
print(vector(3,j,[lift(r[j])%512,lift(Z[j])%8]));
v=select(t->t.e==2,idealprimedec(K,N))[1];
if(nfmodpr(K,u,v)^((N-1)/2)!=1,error("level row"));
forprime(l=3,7,v=idealprimedec(K,l);if(#v!=1,error("residue"));print([l,lift(nfmodpr(K,u,v[1])^((l^3-1)/2))]));
}
"""


def main():
    job = subprocess.run(["gp", "-fqs", "128M"], input=FIELD, text=True,
                         check=True, capture_output=True)
    if job.stderr:
        raise ValueError(job.stderr)
    result = [json.loads(row) for row in job.stdout.splitlines()]
    if result != [[[484, 1], [146, 7], [395, 1]], [3, 2], [5, 1], [7, 6]]:
        raise ValueError(result)
    print("PASS 59471 field and odd traces", result)
    row = quartic_symbol(59471, "x^3-x^2+26*x-88")
    if row[0] != 1 or row[-1] != -1:
        raise ValueError(row)
    print("PASS 59471 depth four", row)


if __name__ == "__main__":
    main()
