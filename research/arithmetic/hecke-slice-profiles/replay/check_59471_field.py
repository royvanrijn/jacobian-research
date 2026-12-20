#!/usr/bin/env python3
"""Verify the frozen arithmetic prediction at 59471 using PARI/GP only."""
import json
import subprocess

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
q=Mod(112292624063098985785672874890847598754713481988880279107421060406207152080779413*y^2-484950637587800832898417559703400140815038784756823066725213086697522829682577547*y+473869636688644699340086674222059453989411348427711078630702411928879454768521228,P);
t=Mod(-193686170716171664296230270451572977562082722741369543792719898350003306163*y^2+1750917207496373943671577127232774978718951394972496155088714081582110243545*y-3400387346599059602460525645910089790737563050853491931705781145663803877318,P);
if(q^2+N*u*(t/N)^2!=-4*u,error("norm"));
j=select(k->lift(Z[k])%8==7,[1,2,3])[1];Q=subst(lift(q),y,r[j]);d=sqrt(-Z[j]);
print(vecsort(vector(2,k,my(a=Q+(-1)^k*2*d,v=valuation(a,2));if(padicprec(a,2)<v+3,error("precision"));[v,lift(a/2^v)%8])));
}
"""


def main():
    job = subprocess.run(["gp", "-fqs", "128M"], input=FIELD, text=True,
                         check=True, capture_output=True)
    if job.stderr:
        raise ValueError(job.stderr)
    result = [json.loads(row) for row in job.stdout.splitlines()]
    if result != [[[484, 1], [146, 7], [395, 1]], [3, 2], [5, 1], [7, 6],
                  [[2, 5], [6, 3]]]:
        raise ValueError(result)
    print("PASS 59471 field, odd traces, norm and both signs", result)


if __name__ == "__main__":
    main()
