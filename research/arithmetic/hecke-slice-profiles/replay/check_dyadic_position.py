#!/usr/bin/env python3
"""Check the mixed class at 893751 and three small symbol tests.

Python 3.12 and PARI/GP 2.15.4. No modular symbols at 893751.
The two prime-level controls require T2,T3,W_N and at most T5. At 6527 also use T7.
"""
import json
import subprocess


PROGRAM = r"""
{
  N=893751;P=x^3-x^2+94*x+72;
  if(factor(N)[,1]~!=[3,29,10273]||!issquarefree(N),error("level"));
  K=bnfinit(P,1);Q=bnfinit(x^2-x+(1+N)/4,1);
  if(!bnfcertify(K)||!bnfcertify(Q)||K.disc!=-N||Q.disc!=-N||K.no!=1||Q.cyc!=[504,2],error("groups"));
  u=lift(-norm(K.fu[1])*K.fu[1]);r=polrootspadic(P,2,70);
  if(#r!=3||nfeltnorm(K,u)!=-1||vecmin(vector(3,j,padicprec(subst(u,x,r[j]),2)))<3,error("places"));
  if(vecsort(vector(3,j,lift(subst(u,x,r[j]))%8))!=[5,5,7],error("pattern"));
  pr=[2,23,131,67,10273];
  a=vector(5,i,my(v=pr[i],b=idealprimedec(Q,v));
    if(#b!=if(i==5,1,2)||(#idealprimedec(K,v)!=[3,1,1,1,2][i]),error("splitting"));
    my(t=bnfisprincipal(Q,b[1],0));[t[1]%8,t[2]%2]);
  if(#idealprimedec(K,59)!=2,error("59"));
  w=select(y->y.f==2,idealprimedec(K,59))[1];
  if(nfmodpr(K,u,w)^((59^2-1)/2)==1,error("59 unit"));
  w=select(y->y.e==2,idealprimedec(K,10273))[1];
  if(nfmodpr(K,u,w)^((10273-1)/2)==1,error("10273 unit"));
  print([N,a]);
  for(i=1,2,
    N=[5791,2351][i];P=[x^3-11*x+118,x^3-28*x+304][i];
    P0=[x^3-x^2-6*x+32,x^3-x^2+6*x+16][i];
    if(!isprime(N)||nfisisom(P,P0)==0,error("field identification"));
    K=bnfinit(P,1);Q=bnfinit(x^2+N,1);
    if(!bnfcertify(K)||!bnfcertify(Q)||K.disc!=-N||Q.disc!=-N,error("discriminants"));
    u=lift(-norm(K.fu[1])*K.fu[1]);r=polrootspadic(P,2,70);
    if(#r!=3||nfeltnorm(K,u)!=-1||vecmin(vector(3,j,padicprec(subst(u,x,r[j]),2)))<3,error("unit"));
    bits=vecsort(vector(3,j,lift(subst(u,x,r[j]))%8));
    M=msinit(N,2,1);d=msdim(M);B=Mod(matid(d),2);dims=List();
    E=Mat(apply(t->Col(t),mseval(M,matid(d))));
    paths=mspathgens(M)[1];
    for(a=matsize(E)[1]+1,#paths,if(mseval(M,matid(d),paths[a])!=0,error("extra generator")));
    if(matsize(E)[1]>#paths||denominator(E)!=1||matrank(Mod(E,2))!=d,error("symbol lattice"));
    forprime(p=2,if(i==1,5,3),
      b=if(p==2,1,#idealprimedec(K,p)==1);
      H=mshecke(M,p);if(denominator(H)!=1,error("lattice"));
      T=Mod(H-b,2);if(p==3,T3=T);if(p==2,T2=T);
      W=B;j=1;while(j<=d,V=T*W;if(matrank(V)==matrank(W),break);W=V;j++);
      if(j>d,error("stabilisation"));
      B=B*matker(V);listput(dims,matsize(B)[2]));
    R=matinverseimage(B,T3*B);
    if(B*R!=T3*B,error("unstable"));
    H=msatkinlehner(M,N);if(denominator(H)!=1,error("Fricke lattice"));
    U=Mod(H+1,2);u=matinverseimage(B,U*B);t=matinverseimage(B,T2*B);
    if(B*u!=U*B||B*t!=T2*B||u^2!=0,error("local operators"));
    n=matsize(B)[2]/2;
    W=concat([vector(n,j,R^(j-1)),vector(n-1,j,u*R^(j-1)),[t]]);
    if(matrank(Mat(apply(x->Col(concat(Vec(x))),W)))!=2*n,error("faithfulness"));
    print([N,K.no,Q.no,bits,Vec(dims),vector(5,j,matrank(R^(j-1))),
           vector(n,j,matrank(u*R^(j-1))),#W]));
  N=6527;Q=bnfinit(x^2-x+(1+N)/4,1);
  if(!bnfcertify(Q)||Q.disc!=-N||Q.cyc!=[80]||factor(N)[,1]~!=[61,107],error("D5"));
  if(gcd(bnfisprincipal(Q,idealprimedec(Q,2)[1],0)[1],80)!=5,error("dyadic"));
  if(#idealprimedec(Q,3)!=2||bnfisprincipal(Q,idealprimedec(Q,3)[1],0)[1]%5==0,error("order five"));
  M=msinit(N,2,1);d=msdim(M);B=Mod(matid(d),2);dims=List();
  E=Mat(apply(t->Col(t),mseval(M,matid(d))));
  paths=mspathgens(M)[1];
  for(a=matsize(E)[1]+1,#paths,if(mseval(M,matid(d),paths[a])!=0,error("extra generator")));
  if(matsize(E)[1]>#paths||denominator(E)!=1||matrank(Mod(E,2))!=d,error("symbol lattice"));
  forprime(p=2,7,
    H=mshecke(M,p);if(denominator(H)!=1,error("lattice"));
    T=Mod(H,2);
    if(p<=3,
       if(p==2,T=T-1,T=T^2+T+1);
       W=B;j=1;while(j<=d,V=T*W;if(matrank(V)==matrank(W),break);W=V;j++);
       if(j>d,error("stabilisation"));
       B=B*matker(V);listput(dims,matsize(B)[2]),
       R=matinverseimage(B,T*B);if(B*R!=T*B,error("unstable"));
       if(p==5,U=R,D=R^2+R+1)));
  if(U^2!=D^16||D^2*U!=0||D^18!=0,error("D5 relations"));
  print([N,Vec(dims),matrank(U),matrank(D^2),matrank(D^17)])
}
"""


def main():
    run = subprocess.run(["gp", "-fqs", "512M"], input=PROGRAM, text=True,
                         check=True, capture_output=True)
    if run.stderr:
        raise ValueError(run.stderr)
    mixed, large, small, dihedral = map(json.loads, run.stdout.splitlines())
    level, (c, y, z, v, ram) = mixed
    if not (level == 893751 and y[0] % 2 and y[1] == 0 and z == [0, 1]
            and c[0] in (2, 6) and c[1] == 1 and v == [0, 0] and ram == [4, 0]):
        raise ValueError(mixed)
    if dihedral != [6527, [118, 80], 16, 64, 4]:
        raise ValueError(dihedral)
    print("PASS order-five symbols", dihedral)
    print("PASS field only", mixed)
    for result, expected in [
        (large, [5791, 5, 33, [1, 1, 7], [17, 9, 8], [8, 6, 4, 2, 0], [3, 2, 1, 0], 8]),
        (small, [2351, 1, 63, [5, 5, 7], [7, 6], [6, 4, 2, 0, 0], [2, 1, 0], 6]),
    ]:
        if result != expected:
            raise ValueError(result)
        print("PASS field and sign-plus symbols", result)


if __name__ == "__main__":
    main()
