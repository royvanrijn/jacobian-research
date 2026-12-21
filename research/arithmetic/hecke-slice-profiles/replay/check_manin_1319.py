#!/usr/bin/env python3
"""Theorem 20.5. Compute both splitting indices and the coefficient test.

Python 3 and PARI/GP 2.15.4. No precomputed forms, number fields, modular
degrees or Jacobian lattices are inputs. The identification with connected
lattices is the written argument in P4. Use --screen to reproduce the
three additional one-line exclusions in the arithmetic note.
"""
import argparse
import subprocess


GP = r"""
default(nbthreads,1);
need(b,s)=if(!b,error(s));
rows(A,ii)=vecextract(A~,ii)~;
\\ Solve an integral HNF basis change and check the full matrix equation.
coords(C,A)={
  my(n=#C,ii=vector(n,j,my(i=matsize(C)[1]);while(!C[i,j],i--);i));
  my(H=rows(C,ii),B=rows(A,ii));
  forstep(i=n,1,-1,
    if(i<n,B[i,]-=H[i,i+1..n]*B[i+1..n,]);
    B[i,]/=H[i,i]);
  need(denominator(B)==1 && C*B==A,"order coordinates");
  B
};
\\ Return 2e modulo four, with no division inside a modular ring.
twice(J)={
  my(B=lift(subst(Mod(16*proj,32),x,Mod(J,32))));
  need(valuation(B,2)==3,"twice the projector must be integral and primitive");
  B/8
};
ranks(J)={
  my(B=Mod(twice(J),2),t=Mod(J,2),z=(t^2+t+1)^8);
  [#J,#J-matrank(z),matrank(B),matrank(B)-matrank(z*B)]
};
{
  N=1319; need(isprime(N)&&N%12==11,"level");
  M=msinit(N,2,1); V=mshecke(M,3); P=charpoly(V)/(x-4);
  need(type(P)=="t_POL" && poldegree(P)==110 && issquarefree(P*(x-4)),"cuspidal polynomial");
  F=factor(P); phi=x^2+x+1;
  need(vector(matsize(F)[1],i,poldegree(F[i,1]))==[2,2,4,33,69],"orbits");
  r=F[5,1]; h=(x-4)*P/r; proj=h*lift(Mod(h,r)^-1);
  need(proj%r==1 && proj%h==0 && valuation(proj,2)==-4,"projector");
  need(valuation(Mod(P,2),phi)==4 && valuation(Mod(r,2),phi)==2,"primary dimensions");
  ab=(x^2+5*x+3)*(x^2+3*x+5);
  need(Mod(r%ab,8)==0 && gcd(Mod(r\ab,2),phi)==1,"unramified lifts");
  print("T3 degrees 2 2 4 33 69, phi powers 4 and 2, quadratic lifts modulo 8");

  w=(V-4)*vectorv(#V,j,j); v=vector(220); v[1]=w;
  forprime(q=2,220,
    U=mshecke(M,q);
    for(j=1,220\q,if(v[j]!=0,v[q*j]=U*v[j]-if(j%q,0,q*v[j/q]))));
  need(!#select(z->z==0,v),"Hecke recurrence");
  B=matconcat(v); need(denominator(B)==1,"integral columns");
  C=mathnf(B); need(#C==110,"cyclic span");
  T=coords(C,V*C); U2=coords(C,mshecke(M,2)*C);
  rt=ranks(T); need(rt==[110,8,33,2],"order ranks"); print("order ",rt);

  M0=msinit(N,2); J=mshecke(M0,3);
  need(denominator(J)==1 && charpoly(J)==P^2*(x-4),"full relative symbols");
  A=matconcat(vector(#J,j,mseval(M0,matid(#J)[,j])~));
  need(denominator(A)==1 && matrank(Mod(A,2))==221,"saturation on paths");
  rv=ranks(J); need(rv==[221,16,70,8],"relative ranks"); print("relative ",rv);

  \\ Kernel on T/2 of projection to eT/2. A lift u is in the kernel
  \\ precisely when (2e)(u+2v) is zero mod 4 for some integral v.
  Z=twice(T); Z0=Mod(Z,2); H=matker(Z0);
  B1=Mod(Z*lift(H)/2,2);
  K=H*rows(matker(matconcat([B1,Z0])),Str(1,"..",#H));
  need(matrank(K)==41,"projected order rank");
  t=Mod(T,2); b=t^2+t+1; X=matker(b^8); z=Mod(U2,2)-1;
  need(z^8*X==0 && matrank(matconcat([K,t*K,z*K]))==41,"ordinary block and stable kernel");
  tests=apply(Y->matrank(matconcat([K,Y]))-41,[X,b*X,b^2*X,z*X,z^2*X]);
  need(tests==[4,2,0,2,0],"radical");
  print("projected order ",tests);
  print("splitting difference, global and phi ",[rv[3]/2-rt[3],rv[4]/2-rt[4]])
}
quit
"""


SCREEN = r"""
{
  F0=[x^3+x+1,x^3+x^2+1,x^5+x^4+x^2+x+1];
  sizes=[[184,282],[2,256,334],[278,398]];
  for(i=1,3,
    N=[5591,7103,8111][i]; f=F0[i];
    M=msinit(N,2,1); P=charpoly(mshecke(M,3))/(x-4);
    if(!isprime(N)||!polisirreducible(Mod(f,2))||type(P)!="t_POL"||
       !issquarefree(P*(x-4)),error("spectrum"));
    F=factor(P); s=vector(matsize(F)[1],j,poldegree(F[j,1]));
    v=vector(#s,j,valuation(Mod(F[j,1],2),f));
    if(s!=sizes[i] || v!=if(i==2,[0,1,3],[1,3]),error("primary split"));
    print([N,f,s,v]))
}
quit
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--screen", action="store_true", help="also check three larger primes")
    args = parser.parse_args()
    job = subprocess.run(
        ["gp", "-fqs", "768M"], input=GP, text=True, capture_output=True, check=True
    )
    if job.stderr or not job.stdout.endswith("global and phi [2, 2]\n"):
        raise SystemExit(job.stderr + job.stdout)
    print(job.stdout, end="")
    if args.screen:
        job = subprocess.run(
            ["gp", "-fqs", "2G"], input=SCREEN, text=True, capture_output=True, check=True
        )
        if job.stderr or len(job.stdout.splitlines()) != 3:
            raise SystemExit(job.stderr + job.stdout)
        print(job.stdout, end="")


if __name__ == "__main__":
    main()
