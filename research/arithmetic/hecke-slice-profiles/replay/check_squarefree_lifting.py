#!/usr/bin/env python3
"""Fixed norms and squarefree raises of the 431 Selmer planes.

Python 3 and PARI/GP. The optional --descent compares PARI's two-descent
with the four nonsplit predictions. No bound from ellrank enters the proof.
With --box, certify all positive prime values for |m|, |n| <= 100.
"""
import argparse

from check_selmer_line import COMMON, gp


# U and V in descending powers of t. These rationals are proof inputs.
CERT = r"""
u4=Pol([51803553390956251487098529041778189876626639385709230230925017, 112222698071330486966761883645655755874538682400428876485648298, 191305907988340255015427194422111480446141009345202778164928398],y);
v4=Pol([115343285093978532015101663009925996538013180089694848563999160/6541, 249869628825823079445866763294310835642235872713695708025510351/6541, 425952477018956043088432378282279691651014114517085636976792225/6541],y);
u8=Pol([1571085987045455012952016488707244090505/2, 3403463588230838681765900089457490740485/2, 2900940285173116983409461648306400235885],y);
v8=Pol([2200132115977882952195209611481893179138977/7286, 4766174248785332599916441218204975238605713/7286, 4062445957737501064317398239990360438489824/3643],y);
"""

TEST = r"""
f=y^3-y-8;
K=bnfinit(f);
require(K.disc==-431&&K.no==1&&bnfcertify(K)==1,"cubic");
rs=Vec(polrootspadic(f,2,64));
F(a,b)=b^3-a^2*b-8*a^3;
readbits(a,b,q,X,Y,U,V)={
  my(t=Mod(b,q)/a,s=issquare(-a*(3*t^2-1)/8),l=subst(X,y,t),h2=subst(Y,y,t));
  require(subst(f,y,t)==0&&l!=0&&h2!=0&&issquare(l)&&issquare(h2),"local triviality");
  my(w=subst(U,y,t),z=subst(V,y,t)*sqrt(l),d=1-issquare(w+z));
  require((w+z)*(w-z)==h2&&d==1-issquare(w-z),"central sign");
  return([s,d])
};
box(a0,b0,X,Y,U,V,expected)={
  my(c=F(a0,b0)/64,D=1024*431*c^2,A=matrix(2,2),Q=List());
  for(m=-100,100,for(n=-100,100,
    my(a=a0+D*m,b=b0+D*n,q=-F(a,b)/(64*c));
    if(q<2||!isprime(q),next);
    my(v=readbits(a,b,q,X,Y,U,V));
    A[1+v[1],1+v[2]]+=1;
    listput(Q,q)
  ));
  require(#Q==#Set(Q)&&A==expected,"prime box");
  print([a0,A,#Q]);
  return(Set(Q))
};
check431(z,residues)={
  my(pr=idealprimedec(K,431));
  require(#pr==2,"431 places");
  for(i=1,2,
    my(r=nfmodpr(K,z,pr[i]));
    require(r==residues[1]||r==residues[2],"431 residues")
  );
  require((nfmodpr(K,z,pr[1])==residues[1])!=(nfmodpr(K,z,pr[2])==residues[1]),"distinct residues");
  require(apply(t->issquare(Mod(t,431)),residues)==[1,1],"431 squares")
};
run(a0,b0,pr,X,Y,U,V,tests)={
  my(c=F(a0,b0)/64,D=1024*431*c^2,p=pr[#pr],P=idealprimedec(K,p));
  require(abs(c)==prod(i=1,#pr,pr[i]),"old support");
  require(vecsort(apply(t->valuation(b0-a0*t,2),rs))==[0,1,5],"dyadic B");
  require(vecsort(apply(t->valuation((a0*t^2+b0*t)/8,2),rs))==[-2,0,0],"formal point");
  require(nfeltissquare(K,X)==0&&nfeltissquare(K,Y)==0&&nfeltissquare(K,X*Y)==0,"independent");
  require(issquare(nfeltnorm(K,X))&&issquare(nfeltnorm(K,Y)),"norm kernel");
  require((U^2-X*V^2-Y)%f==0,"relative norm");
  require(vecmin(Vec(U))>0&&vecmin(Vec(V))>0,"real signs");
  require((2*c)%lcm(denominator(U),denominator(V))==0,"denominators");
  require(#P==2&&P[2].f==2&&idealval(K,X,P[2])==0&&idealval(K,Y,P[2])==1,"test place");
  for(i=1,#tests,
    my(m=tests[i][1],n=tests[i][2],a=a0+D*m,b=b0+D*n,q=-F(a,b)/(64*c));
    require(q>0&&isprime(q)&&gcd(q,862*c)==1&&(q+1)%(8*431*abs(c))==0,"new prime");
    my(t=Mod(b,q)/a,L=Mod((a*y^2+b*y)/8,f),h=charpoly(L,x)-(x+1)^2/4);
    require(subst(f,y,t)==0&&denominator(h)==1,"integral model");
    my(E=ellinit([1,polcoef(h,2),1,polcoef(h,1),polcoef(h,0)]));
    require(E.disc==-431*(c*q)^2&&ellglobalred(E)[1]==431*abs(c)*q,"semistable conductor");
    require(subst(elldivpol(E,2),x,L)==0&&ellap(E,p)==1&&ellap(E,2)==1,"marks");
    my(v=readbits(a,b,q,X,Y,U,V),s=v[1],d=v[2]);
    require(s==issquare(Mod(-D*(m*b0-a0*n),q)/(8*64*c))&&ellap(E,q)==2*s-1,"split bit");
    require([s,d]==tests[i][3..4],"prediction");
    print([a0,m,n,q,s,d]);
    if(compare&&!s,
      my(ranks=ellrank(E)[1..3]);
      require(ranks[3]==2*d,"descent cross-check");
      print("  PARI ",ranks)
    )
  )
};
z1=31*(y^2+3*y+5);
z2=211*(6*y^2+14*y+23);
z3=1741*(-4*y^2+4*y+13);
x8=(13-6*y)*3643*(-11*y^2+9*y+33);
y8=x8*98299*(15*y^2+17*y+45);
check431(z1*z3,[38,221]);
check431(y8,[164,246]);
run(447,1189,[31,211,1741],z1*z2,z2*z3,u4,v4,[[1,-4,1,0],[8,-5,0,0],[9,9,1,1],[13,2,0,1]]);
run(1439,-507,[3643,98299],x8,y8,u8,v8,[[-5,-3,1,0],[-9,-16,0,0],[-5,-7,1,1],[-15,-16,0,1]]);
print("verified both norms and all eight prime values");
"""


BOX = r"""
q4=box(447,1189,z1*z2,z2*z3,u4,v4,[162,153;168,154]);
q8=box(1439,-507,x8,y8,u8,v8,[140,140;129,136]);
require(#setintersect(q4,q8)==0,"overlap");
"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--descent", action="store_true")
    parser.add_argument("--box", action="store_true")
    args = parser.parse_args()
    main = COMMON + CERT + f"compare={int(args.descent)};\n" + TEST
    print(gp(main + (BOX if args.box else "")))
