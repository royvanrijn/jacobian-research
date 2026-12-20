#!/usr/bin/env python3
"""Field-only inputs for the prime-depth theorem. No Hecke or table inputs.

Run with Python 3 and PARI/GP 2.15. The solution of the relative norm
equation is supplied explicitly. Only its verification uses the computer.
"""
import json
import subprocess


GP = r"""
{
for(i=1,2,
  N=[2351,5791][i]; P=[y^3-y^2+6*y+16,y^3-y^2-6*y+32][i];
  other=[y^3-28*y+304,y^3-11*y+118][i];
  if(!isprime(N)||!polisirreducible(P)||nfisisom(P,other)==0,error("field"));
  K=bnfinit(P,1);
  if(!bnfcertify(K)||K.disc!=-N||K.no!=[1,5][i],error("cubic data"));
  uu=Mod([355*y^2-483*y-1657,3*y^2-y-39][i],P);
  coord=bnfisunit(K,uu);
  if(#coord!=2||abs(coord[1])!=1||nfeltnorm(K,uu)!=-1,error("fundamental"));
  r=polrootspadic(P,2,100);
  if(#r!=3,error("places"));
  Z=vector(3,j,subst(lift(uu),y,r[j]));
  if(vecmin(vector(3,j,padicprec(Z[j],2)))<3,error("precision"));
  pattern=vecsort(vector(3,j,lift(Z[j])%8));
  if(pattern!=[[5,5,7],[1,1,7]][i],error("pattern"));
  v=select(t->t.e==2,idealprimedec(K,N))[1];
  if(nfmodpr(K,uu,v)^((N-1)/2)!=1,error("ramified reading"));
  v=select(t->t.f>1,idealprimedec(K,3))[1];
  if(v.f!=[3,2][i]||nfmodpr(K,uu,v)^((3^v.f-1)/2)!=-1,error("trace reading"));
  print([N,K.no,pattern,v.f]);
  if(i==2,
    A=-N*uu; B=-uu;
    q=Mod(3127387867501*y^2+760778295641*y-34446251444344,P);
    t=Mod(-28726707576545*y^2+18734951322471*y+400385744540770,P);
    if(q^2-A*(t/N)^2!=4*B,error("norm"));
    j=select(k->lift(Z[k])%8==7,[1,2,3])[1];
    Q=subst(lift(q),y,r[j]); d=sqrt(-Z[j]);
    bits=vector(2,k,my(a=Q+(-1)^k*2*d,v=valuation(a,2));
      if(padicprec(a,2)<v+3,error("dyadic precision"));
      [v,lift(a/2^v)%8]);
    if(vecsort(bits)!=[[2,5],[8,3]],error("dyadic norm reading"));
    print([lift(r[j])%512,vecsort(bits)])))
}
"""


def main():
    job = subprocess.run(["gp", "-fqs", "128M"], input=GP, text=True,
                         check=True, capture_output=True)
    if job.stderr:
        raise ValueError(job.stderr)
    results = [json.loads(row) for row in job.stdout.splitlines()]
    if results != [[2351, 1, [5, 5, 7], 3], [5791, 5, [1, 1, 7], 2],
                   [174, [[2, 5], [8, 3]]]]:
        raise ValueError(results)
    print("PASS prime fields, units, level and T3 readings", results[:2])
    print("PASS 5791 norm identity, exceptional root and both dyadic bits", results[2])


if __name__ == "__main__":
    main()
