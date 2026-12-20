#!/usr/bin/env python3
"""Theorem 8.3, the two Wiles defects at 2351. Python 3, PARI/GP 2.15.4.

check_prime_depth.py supplies the cubic, depth and T3 parameter. The exact
sign polynomials below give the Newton polygons needed in the paper. As a
second check, use only the integral basis in that proof and compute both
lengths by minors of multiplication matrices, without its differential or
supported-vector formulas. The second test uses Hensel factors, not floats.
"""
import json
import subprocess


GP = r"""
\\ Valuation with v(2)=1, truncated above 16. The quadratic factors
\\ are Eisenstein, so the two coefficient valuations cannot tie.
v(z)=min(min(16,valuation(polcoef(lift(z),0),2)),min(16,valuation(polcoef(lift(z),1),2))+1/2);
coords(h)=concat(Vecrev(lift(h[1]),4),Vecrev(lift(h[2]),2))~;
minors(A)={
  my(m=16);
  forsubset([#A,5],t,m=min(m,v(matdet(vecextract(A,t)))));
  return(m);
}
lengths(f,q,p,s)={
  my(a=Mod(x,p),B=[1,a,a^2,s,s*a,a*subst(q,x,a)/2]);
  my(xx=[Mod(x,f),Mod(x,q)],g=[[1,1],xx,apply(t->t^2,xx),
       [0,2],[0,2*xx[2]],[Mod(x*q/2,f),0]]);
  my(R=matconcat(vector(6,i,coords(g[i]))),R1=R^-1);
  if(valuation(R1,2)<-2,error("basis precision"));
  my(C=matrix(6,6,i,j,R1*coords(vector(2,k,g[i][k]*g[j][k]))));
  my(A=matrix(5,15),n=0,V,U,ph,ps,all);
  \\ In the augmentation ideal use g_i-B_i for i=2,...,6.
  \\ Coordinates of a product are its last five original entries.
  for(i=2,6,for(j=i,6,
    V=C[i,j]; n++;
    if(valuation(V,2)<0||v(sum(k=1,6,V[k]*B[k])-B[i]*B[j])<14,
       error("multiplication table"));
    V[i]-=B[j]; V[j]-=B[i]; A[,n]=vecextract(V,"2..6")));
  ph=minors(A);
  \\ x separates all six eigenpoints. For m = multiplication by x-a,
  \\ m(E)/m(J) = E/(J+Ann J). Subtract the indices in the lattice J.
  U=matrix(5,6,i,j,C[2,j][i+1]-if(i+1==j,a,0));
  for(j=2,6,U[,j]-=B[j]*U[,1]);
  ps=minors(vecextract(U,"2..6")); all=minors(U);
  if(max(ph,max(ps,all))>=10,error("insufficient precision"));
  return([s,poldegree(p),2*min(1,v(a)),2*ph,2*(ps-all)]);
}
{
  M=msinit(2351,2,1); H=mscuspidal(M);
  T=mshecke(M,3,H)-1; W=msatkinlehner(M,2351,H);
  if(#T!=196||W^2!=1||T*W!=W*T,error("cuspidal space"));
  F=vector(2);
  for(i=1,2,
    j=2*i-3; B=matker(W-j); U=matinverseimage(B,T*B);
    if(#B!=[129,67][i]||B*U!=T*B,error("sign restriction"));
    P=charpoly(U);
    if(denominator(P)!=1,error("integrality"));
    k=valuation(Mod(1,2)*P,x);
    if(k!=[4,2][i],error("primary dimension"));
    print([j,#B,vector(k+1,l,polcoef(P,l-1)%64)]);
    if(i==1&&polcoef(P,0)!=0,error("zero root"));
    F[i]=polhensellift(P,[x^k,lift(Mod(1,2)*P/x^k)],2,48)[1]);
  if(valuation(poldisc(F[1]*F[2]),2)!=24,error("separation"));
  for(i=1,2,
    pp=lift(factorpadic(F[i],2,36)[,1]);
    if(valuation(prod(j=1,#pp,pp[j])-F[i],2)<36,error("factor precision"));
    for(j=1,#pp,
      pol=pp[j];
      if(poldegree(pol)<1||poldegree(pol)>2||pollead(pol)!=1,error("degree"));
      if(poldegree(pol)==2&&
        (valuation(polcoef(pol,0),2)!=1||polcoef(pol,1)%2),error("Eisenstein"));
      if(v(subst(deriv(F[i]),x,Mod(x,pol)))>=10,error("Hensel derivative"));
      print(lengths(F[1],F[2],pol,2*i-2))));
}
"""


def main():
    job = subprocess.run(["gp", "-fqs", "512M"], input=GP, text=True,
                         check=True, capture_output=True)
    if job.stderr:
        raise ValueError(job.stderr)
    rows = [json.loads(row) for row in job.stdout.splitlines()]
    if rows[:2] != [[-1, 129, [0, 20, 26, 42, 51]], [1, 67, [22, 40, 7]]]:
        raise ValueError(rows)
    print("PASS W_N, dimension, low coefficients mod 64", rows[:2])
    if sorted(rows[2:]) != [[0, 1, 2, 6, 2], [0, 1, 2, 6, 2],
                            [0, 2, 1, 7, 5], [2, 2, 1, 7, 5]]:
        raise ValueError(rows)
    print("PASS 1+W_N, degree, defect, 2*Phi/e, 2*Psi/e", rows[2:])


if __name__ == "__main__":
    main()
