#!/usr/bin/env python3
"""Exhaustive reduction of the common linear factor chart over F_5."""
import subprocess

COMPUTATION = r"""
\\ PARI/GP 2.15.4. Every loop is over a finite set specified in the proof.
\\ Count effective divisors of degree three by the Euler factors over A^1.
jacorder(f)={
  my(S=1+z+z^2+z^3, r, b, d);  \\ infinity
  for(k=1,3,
    forvec(c=vector(k,i,[0,4]),
      r=Mod(1,5)*(x^k+sum(i=1,k,c[i]*x^(i-1)));
      if(!polisirreducible(r),next);
      b=Mod(f,r)^((5^k-1)/2);
      d=if(b==0,1,if(b==1,2,0));
      S=lift(Mod(S*(sum(i=0,3\k,z^(i*k)))^d * if(d,1,1+z^(2*k)),z^4))
    )
  );
  polcoef(S,3)-5*polcoef(S,1)
};
relation(f,j)={
  my(Q,G,A,C,N=f*x^2,v=List(),q);
  if(j==108,
    Q=[x^3+x^2+x+4,x^3+x^2+2*x+1,x^3+3*x^2+1];
    G=[x^4+3*x^3+3*x^2+x+1,4*x^4+x^3+4*x^2+x+2,3*x^3+2*x^2+2];
    A=x^3+2*x^2+2*x+2; C=2-x,
    Q=[x^3+2*x^2+3*x+4,x^3+4*x^2+x+1,x^3+x^2+3*x+4];
    G=[4*x^4+3*x+1,x^2+3*x+2,-3*x^4-4*x^3-4*x^2-3*x-1];
    A=3*x^4+2*x^3+x^2+4*x+1; C=3-x
  );
  Q*=Mod(1,5); G*=Mod(1,5);
  forvec(u=[[0,4],[0,4],[0,4]],
    q=Mod(1,5)*(x^3+u[1]*x^2+u[2]*x+u[3]);
    if(issquare(N-q^3),listput(v,q))
  );
  if(Set(Vec(v))!=Set(Q) || #v!=3,error("incomplete cubic list"));
  if(A^2-C^2*f!=-prod(i=1,3,Q[i]),error("relation norm"));
  for(i=1,3,
    if(G[i]^2+Q[i]^3!=N || poldegree(gcd(x*C*G[i],Q[i]))>0 ||
       (x*A-C*G[i])%Q[i]!=0,error("signed divisor"))
  )
};
{
  M=Map();
  forvec(u=[[0,4],[0,4],[0,4]],
    a=Mod(u[1],5); v=Mod(u[2],5); d=Mod(u[3],5);
    if(v==-1 || (v-1)*d!=a*v+3*v^2+2*a+6*v+3,next);
    q1=x^3+a*x^2+(1-v^2-d)*x-1; q2=x^3+d*x^2+(a+d)*x-v^2;
    H=(v^2+v+1)*(x^2+x+1)/(v+1);
    g=(q1^2+q1*q2+q2^2)/H;
    if(type(g)!="t_POL",error("non-polynomial sum"));
    N=((g+H*(q2-q1))/2)^2+q1^3;
    if(N%x^2!=0,error("division by x^2"));
    f=N/x^2;
    if(poldegree(gcd(f,deriv(f)))>0,next);
    j=jacorder(f);
    if(j%27==0,relation(f,j));
    mapput(M,u,j)
  );
  if(Mat(M)!=[[1,0,0],144;[1,1,1],180;[1,1,2],81;[1,1,4],144;[1,2,1],108;[1,3,4],144;[2,3,4],81;[3,0,1],144;[4,3,4],144],print(Mat(M));error("order table"));
  print("PASS nine smooth reductions, orders and both signed relations")
};
"""


def main():
    run = subprocess.run(["gp", "-q", "-f"], text=True, input=COMPUTATION,
                         capture_output=True, check=True)
    if run.stderr or run.stdout.strip() != (
        "PASS nine smooth reductions, orders and both signed relations"
    ):
        raise RuntimeError((run.stdout, run.stderr))
    print(run.stdout.strip())


if __name__ == "__main__":
    main()
