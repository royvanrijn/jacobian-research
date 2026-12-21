#!/usr/bin/env python3
"""Check the binary Selmer-line examples from equations with PARI/GP.

Run with Python 3 and gp (tested with PARI 2.15). No curve database or
rank input. The output ranks use the local and global proof in the paper.
Matrices of (tau-1)/2 mod 2 have columns indexed by the nonzero points
P_i, in even-sum coordinates. Column i is the Kummer class of P_i
evaluated at local reciprocity of -1.
"""
import subprocess


GP = r"""
require(b,s)=if(!b,error(s));
line(j)=vector(3,i,i!=j);
dy(a)=vector(3,i,lift(subst(a,y,roots[i]))%8);
bits(a)=vector(3,i,dy(a)[i]%4==3);
prepare(f,N,r,u)={
  my(K=bnfinit(f),rs=polrootspadic(f,2,64));
  require(polisirreducible(f)&&K.disc==-N&&isprime(N),"field");
  require(K.no==1&&bnfcertify(K)==1,"class number");
  require(abs(bnfisunit(K,u)[1])==1&&nfeltnorm(K,u)==1,"unit");
  require(#rs==3&&#Set(r)==3,"dyadic splitting");
  roots=vector(3,i,select(t->lift(t)%32==r[i],rs)[1]);
  require(dy(u)==if(N==431,[5,7,3],[3,5,7]),"unit residues");
  return(K)
};
signbit(t)={
  my(b=t/2^valuation(t,2));
  require(padicprec(b,2)>=2&&valuation(b,2)==0,"precision at 2");
  return(lift(b)%4==3)
};
curve(v,N,a,kernel,d,b)={
  my(E=ellinit(v),aa,M,idx,img);
  require(ellglobalred(E)[1]==N&&E.disc==if(N==20623,-503*41^2,-N),"model");
  require(ellap(E,2)==-1&&if(N==20623,ellap(E,41)==1,1),"local signs");
  require(subst(elldivpol(E,2),x,Mod(a,K.pol))==0,"division polynomial");
  aa=vector(3,i,subst(a,y,roots[i]));
  idx=select(i->valuation(aa[i],2)<0,[1,2,3]);
  require(idx==[kernel]&&valuation(aa[kernel],2)==-2,"formal point");
  M=matrix(3,3,j,i,if(i==j,0,signbit(aa[i]-aa[j])));
  for(i=1,3,M[i,i]=sum(j=1,3,M[j,i])%2);
  require(lift(Mod(M,2)*[1,1,1]~)==[0,0,0]~,"linear on V");
  img=Set(vector(3,i,Vec(M[,i])));
  require(img==Set([[0,0,0],line(kernel)]),"inertia image");
  require(d!=[0,0,0]&&vecsum(d)==2,"global line");
  print([N,kernel,d,b,b+(line(kernel)==d)])
};
K=prepare(y^3-y-8,431,[24,13,27],13-6*y);
d=bits(13-6*y);
curve([1,0,0,0,-1],431,(y^2-1)/4,1,d,0)
curve([1,-1,1,-9,-8],431,(3*y^2+7*y)/8,2,d,0)
u=5*y^2+y-9;
K=prepare(y^3-y^2+2*y+8,503,[4,26,3],u);
w=y^2+5*y+5; z=-41*w;
require(subst(x^3-13*x-20,x,Mod((y^2-3*y+2)/2,K.pol))==0,"503 generator");
require(nfeltnorm(K,w)==-41&&nfeltnorm(K,z)==41^4,"41 norms");
require(dy(z)==[7,5,3]&&bits(z)==bits(u),"second global class");
pr=idealprimedec(K,41);
require(#pr==2&&pr[1].f==1&&pr[2].f==2&&pr[1].e==1,"transvection");
require(idealval(K,z,pr[1])==2&&idealval(K,z,pr[2])==1,"independent");
require(subst(K.pol,y,Mod(-9,41))==0,"fixed root");
for(i=1,2,require(nfmodpr(K,[u,w][i],pr[2])^((41^2-1)/2)==1,"split condition"))
d=bits(u);
curve([1,0,0,-210,-1189],503,9*y^2/4-11*y/2+4,3,d,0)
curve([1,1,1,20,36],20623,3*y^2/8+11*y/8-1/2,2,d,1)
E=ellinit([1,0,1,-5,-5]);
require(ellglobalred(E)[1]==2351&&ellap(E,11)%2==0,"2351 model");
require(Mod(elldivpol(E,2)-4*(x+2)*(x+4)*(x+8),11)==0,"Frobenius at 11")
print("2351 at 11: split completely")
"""

EXPECTED = """[431, 1, [0, 1, 1], 0, 1]
[431, 2, [0, 1, 1], 0, 0]
[503, 3, [1, 0, 1], 0, 0]
[20623, 2, [1, 0, 1], 1, 2]
2351 at 11: split completely"""


def main():
    run = subprocess.run(["gp", "-fq", "-s", "256M"], input=GP, text=True,
                         capture_output=True, check=True)
    if run.stderr or run.stdout.strip() != EXPECTED:
        raise SystemExit(run.stderr + run.stdout)
    print("[conductor, connected index, global vector, strict dimension, Selmer dimension]")
    print(run.stdout.strip())


if __name__ == "__main__":
    main()
