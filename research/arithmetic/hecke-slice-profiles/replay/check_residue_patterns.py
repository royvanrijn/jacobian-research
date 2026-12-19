#!/usr/bin/env python3
"""Certify the residue examples and the field inputs of the 345991 prediction.

Python 3.12 and PARI/GP 2.15.4. No Hecke algebra is computed or read.
"""
import json
import subprocess


CASES = [
    (431, "x^3-x-8", 1, 21, 0, 135),
    (2351, "x^3-x^2+6*x+16", 1, 63, 0, 557),
    (5791, "x^3-x^2-6*x+32", 5, 33, 0, 117),
    (3407, "x^3-x^2+10*x+16", 4, 57, 0, 337),
    (37087, "x^3-x^2+28*x+128", 2, 75, 0, 777),
    (2631, "x^3-x^2+14*x-8", 1, 48, 3, 135),
    (3095, "x^3-13*x-28", 1, 48, 3, 557),
    (12599, "x^3+23*x-8", 1, 144, 3, 117),
    (345991, "x^3-x^2+46*x-208", 1, 312, 6, 557),
]


def fields():
    gp = r"""
{
fields=[INPUT];
for(i=1,#fields,
  N=fields[i][1];P=fields[i][2];
  if(!issquarefree(N)||N%8!=7||!polisirreducible(P),error("input"));
  K=bnfinit(P,1);B=bnfinit(x^2-x+(1+N)/4,1);
  if(!bnfcertify(K)||!bnfcertify(B)||K.disc!=-N||B.disc!=-N||#B.cyc!=1,error("groups"));
  r=polrootspadic(P,2,70);u=lift(-norm(K.fu[1])*K.fu[1]);
  if(#r!=3||nfeltnorm(K,u)!=-1||vecmin(vector(3,j,padicprec(subst(u,x,r[j]),2)))<3,error("places"));
  b=bnfisprincipal(B,idealprimedec(B,2)[1],0)[1];m=2^valuation(B.cyc[1],2);
  print([N,K.no,B.cyc[1],b%m,vecsort(vector(3,j,lift(subst(u,x,r[j]))%8))]);
  if(N==345991,
    if(factor(N)[,1]~!=[31,11161]||m!=8||#idealprimedec(K,11)!=1,error("primes"));
    if(#idealprimedec(B,11)!=2||bnfisprincipal(B,idealprimedec(B,11)[1],0)[1]%2!=1,error("generator"));
    v=11161;w=select(z->z.e==2,idealprimedec(K,v))[1];
    if(nfmodpr(K,u,w)^((v-1)/2)==1||bnfisprincipal(B,idealprimedec(B,v)[1],0)[1]%m!=4,error("sign"))))
}
"""
    gp = gp.replace("INPUT", ",".join(f"[{n},{f}]" for n, f, *_ in CASES))
    run = subprocess.run(["gp", "-fq", "-s", "128M"], input=gp, text=True,
                         check=True, capture_output=True)
    if run.stderr:
        raise ValueError(run.stderr)
    for line, (N, _, h, order, c, bits) in zip(run.stdout.splitlines(), CASES, strict=True):
        if json.loads(line) != [N, h, order, c, list(map(int, str(bits)))]:
            raise ValueError(line)
        print("PASS", line)


if __name__ == "__main__":
    fields()
