#!/usr/bin/env python3
"""Check the binary Selmer-line examples from equations with PARI/GP.

Run with Python 3 and gp (tested with PARI 2.15). No curve database or
rank input. The cycle tests both local components for all 16 subsets.
Use --parity for four split raises (PARI/GP 2.15.4, 5G stack).
Use --semistable for the positive signs at 7327 and 20257 (6G stack).
Use --sha for the two central values, with integer and rational bounds.
Use --pairings for the three planes at 431 twisted by common primes and products.
Use --lifting for the finite algebra of the second pairing, without PARI.
The output ranks use the local and global proof in the paper.
Matrices of (tau-1)/2 mod 2 have columns indexed by the nonzero points
P_i, in even-sum coordinates. Column i is the Kummer class of P_i
evaluated at local reciprocity of -1.
"""
import argparse
import json
import subprocess


COMMON = r"""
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
"""

GP = r"""
d=bits(13-6*y);
curve([1,0,0,0,-1],431,(y^2-1)/4,1,d,0)
curve([1,-1,1,-9,-8],431,(3*y^2+7*y)/8,2,d,0)
/* A four-cycle and a prime with diagonal one. Use the same division
   root as the first 431 curve. Do not use any Selmer rank as input. */
{
  my(Q=[73,79,239,743,7],n=#Q,P,Z,u=13-6*y,a=(y^2-1)/4);
  my(w=[9-4*y,2*y+3,2*y^2+2*y-13,4*y+7,2*y^2+4*y+7],e=[0,1,0,0,1]);
  my(delta=3*a^2+a/2, M, H, J, nr, ct, oddpart);
  require(nfeltnorm(K,delta)==431/16,"division derivative");
  P=vector(n,i,idealprimedec(K,Q[i]));
  Z=vector(n,i,Q[i]*w[i]*u^e[i]);
  for(i=1,n,
    my(q=Q[i],p=P[i],h=nfmodpr(K,delta,P[i][1]));
    require(isprime(q)&&#p==2&&p[1].f==1&&p[2].f==2,"reflection");
    require(nfeltnorm(K,w[i])==q&&nfeltnorm(K,Z[i])==q^4,"global norms");
    require(idealval(K,Z[i],p[1])==2&&idealval(K,Z[i],p[2])==1,"ramification");
    require(bits(Z[i])==[0,0,0],"strict dyadic class");
    require(nfmodpr(K,u,p[2])^((q^2-1)/2)==1,"old class localisation");
    require(h^((q-1)/2)==if(i==5,-1,1),"quadratic obstruction"));
  M=matrix(n,n,i,j,
    my(q=Q[i],aij=Z[j]/if(i==j,q,1),t=nfmodpr(K,aij,P[i][2]));
    require(t!=0,"strip uniformizer");
    t^((q^2-1)/2)!=1);
  require(M==M~&&M[5,5]==1,"reciprocity and diagonal control");
  H=vecextract(M,15,15);
  require(H==[0,1,0,1;1,0,1,0;0,1,0,1;1,0,1,0],"cycle");
  /* Directly test the two local components on every candidate,
     including the empty support and the choice of unit. */
  ct=vector(16);
  for(mask=0,15,
    my(I=select(i->bittest(mask,i-1),[1,2,3,4]),count=0);
    for(sub=0,15,if(bitand(sub,mask)==sub,
      for(l=0,1,
        my(z=u^l*prod(i=1,4,if(bittest(sub,i-1),Z[i],1)),ok=1);
        if(bits(z)!=[0,0,0],next);
        for(k=1,#I,
          my(i=I[k],q=Q[i],m=bittest(sub,i-1));
          if(nfmodpr(K,z/q^(2*m),P[i][1])^((q-1)/2)!=1,ok=0);
          if(nfmodpr(K,z/q^m,P[i][2])^((q^2-1)/2)!=1,ok=0));
        count+=ok)));
    nr=if(mask,#I-matrank(Mod(vecextract(H,mask,mask),2)),0);
    require(count==2^nr,"strict order and nullity");
    ct[mask+1]=nr);
  print("431 cycle, strict dimensions by subset mask: ",ct)
}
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
431 cycle, strict dimensions by subset mask: [0, 1, 1, 0, 1, 2, 0, 1, 1, 0, 2, 1, 0, 1, 1, 2]
[503, 3, [1, 0, 1], 0, 0]
[20623, 2, [1, 0, 1], 1, 2]
2351 at 11: split completely"""


# The search reads existing columns at fresh primes. After constructing
# the new column, test it in the reverse direction at every earlier prime.
SEARCH = r"""
n=#target; u=13-6*y; a=(y^2-1)/4; delta=3*a^2+a/2;
Q=vector(n); Z=vector(n); places=vector(n);
reading(z,P)={
  my(q=P.p,t=nfmodpr(K,z,P));
  require(t!=0,"nonunit at reading");
  return(t^((q^P.f-1)/2)!=1)
};
{
  my(q=1,P,w,z,found);
  for(i=1,n,
    found=0;
    while(!found,
      q=nextprime(q+1);
      if(q>bound,error("search limit exceeded at vertex ",i));
      if(q==2||kronecker(-431,q)!=-1,next);
      P=idealprimedec(K,q);
      require(#P==2&&P[1].f==1&&P[2].f==2,"reflection");
      if(reading(u,P[2])||reading(delta,P[1]),next);
      found=1;
      for(j=1,i-1,if(reading(Z[j],P[2])!=target[i][j],found=0;break)));
    require(isprime(q),"prime");
    w=lift(nfbasistoalg(K,bnfisprincipal(K,P[1])[2]));
    if(nfeltnorm(K,w)<0,w=-w);
    z=q*w;
    if(bits(z)!=[0,0,0],z*=u);
    require(bits(z)==[0,0,0]&&nfeltnorm(K,z)==q^4,"strict class");
    require(idealval(K,z,P[1])==2&&idealval(K,z,P[2])==1,"valuations");
    Q[i]=q; Z[i]=z; places[i]=P);
  print(Q);
  print(vector(n,i,vector(n,j,
    reading(Z[j]/if(i==j,Q[i],1),places[i][2]))));
  print(vector(n,i,vector(3,j,polcoef(lift(Mod(Z[i],K.pol)),j-1,y))))
}
"""


LOCAL_TESTS = r"""
/* Each prime contributes a cubic class z, a dyadic vector and two
   places. Neither the rank transition nor the graph law is an input. */
u=13-6*y;
vertex(q)={
  my(P=idealprimedec(K,q),w,z);
  require(#P==2&&P[1].f==1&&P[2].f==2,"reflection");
  w=lift(nfbasistoalg(K,bnfisprincipal(K,P[1])[2]));
  if(nfeltnorm(K,w)<0,w=-w);
  z=q*w;
  require(nfeltnorm(K,z)==q^4&&idealval(K,z,P[1])==2&&idealval(K,z,P[2])==1,"norm and valuations");
  return([q,P,z,bits(z)])
};
localbit(v,z,m)={
  my(q=v[1],x=nfmodpr(K,z/q^(2*m),v[2][1]),t=nfmodpr(K,z/q^m,v[2][2]));
  require(x!=0&&t!=0,"local unit");
  x=x^((q-1)/2); t=t^((q^2-1)/2);
  require((x==1)==(t==1),"norm on the two local units");
  return(x!=1)
};
state(T)={
  my(n=#T,U=matrix(3,n+1,i,j,if(j==1,bits(u)[i],T[j-1][4][i])));
  my(R=matrix(n,n+1,i,j,localbit(T[i],if(j==1,u,T[j-1][3]),i==j-1)));
  my(H=if(n,matker(Mod(R,2)),Mod(matid(1),2)),J=U*H);
  require(matrank(J)==1,"one global line");
  my(d=select(i->J[i,]==0,[1,2,3]));
  require(#d==1,"line index");
  return([matsize(H)[2]-1,d[1]])
};
"""

TRANSITIONS = LOCAL_TESTS + r"""
{
  my(Q=[[],[73],[73,239],[7],[13],[7,13],[7,73]],n=#Q);
  my(T=vector(n,i,apply(vertex,Q[i])),s=vector(n,i,state(T[i])));
  my(ct=matrix(n,5),v,e,j);
  forprime(q=3,99999,if(kronecker(-431,q)!=-1,next);
    v=vertex(q);
    for(i=1,n,if(setsearch(Set(Q[i]),q),next);
      e=state(concat(T[i],[v]));
      require(abs(e[1]-s[i][1])<=1,"dimension jump");
      if(e[1]!=s[i][1],require(e[2]==s[i][2],"line on jump"));
      j=if(e[1]==s[i][1],e[2]+1,if(e[1]<s[i][1],1,5));
      ct[i,j]++));
  for(i=1,n,print([Q[i],s[i],Vec(ct[i,])]))
}
"""

TRANSITION_COUNTS = [
    [[], [0, 1], [0, 1204, 1153, 1220, 1215]],
    [[73], [1, 1], [2388, 602, 585, 620, 596]],
    [[73, 239], [2, 1], [3578, 303, 294, 317, 298]],
    [[7], [0, 1], [0, 1205, 1204, 1169, 1213]],
    [[13], [0, 2], [0, 1174, 1187, 1237, 1193]],
    [[7, 13], [0, 2], [0, 1223, 1186, 1188, 1193]],
    [[7, 73], [1, 1], [2388, 604, 609, 596, 593]],
]


SHA = LOCAL_TESTS + r"""
/* Q=2^96 integer grid. Enclose Machin's formula and exp(-2 Pi/sqrt(N)).
   The alternating Taylor series brackets the exponential using degrees 5 and 6. */
arctaninv(m)={
 my(s=sum(j=0,31,(-1)^j/((2*j+1)*m^(2*j+1))));
 [s,s+1/(65*m^65)]
};
central(E,N,lo,hi)={
 my(Q=2^96,B=4*sqrtint(N),p=16*arctaninv(5)-4*Vecrev(arctaninv(239)));
 my(h=sqrtint(N*Q^2),l=2*Q*p[1]/(h+1),u=2*Q*p[2]/h);
 my(a=floor(Q*sum(i=0,5,(-u)^i/i!)),b=ceil(Q*sum(i=0,6,(-l)^i/i!)));
 my(A=Q,C=Q,U=0,W=0,z,c=ellan(E,B));
 require(0<l&&l<u&&u<1&&0<a&&a<=b&&b<Q,"positive exponential interval");
 require(ellrootno(E)==1&&ellglobalred(E)[1]==N,"conductor and global sign");
 for(i=1,B,
   A=(A*a)\Q; C=(C*b+Q-1)\Q;
   z=2*c[i];
   U+=floor(z*if(z>0,A,C)/i); W+=ceil(z*if(z>0,C,A)/i));
 z=ceil(4*C*b/(Q-b));
 require(lo*Q<U-z&&W+z<hi*Q,"central interval");
 print([N,B,floor(10^5*(U-z)/Q),ceil(10^5*(W+z)/Q)])
};
pair(Q,W)={
 my(T=apply(vertex,Q),s=state(T));
 require(s==[2,1]&&state([T[1]])==[1,1]&&state([T[2]])==[1,1],"two nonadjacent vertices");
 for(i=1,2,
   my(t=Q[i]*W[i],P=T[i][2]);
   require(nfeltnorm(K,W[i])==Q[i]&&idealval(K,t,P[1])==2&&idealval(K,t,P[2])==1,"support");
   require(bits(t)==[0,0,0],"strict unit");
   for(j=1,2,require(!localbit(T[j],t,i==j),"split line")));
 print([Q,s])
};
pair([79,113],[-12*y^2+8*y+39,2*y^2-14*y+21])
pair([1327,2963],[8*y^2+16*y+31,-2*y^2+6*y+7])
F=ellinit([1,-142,1,-263892,-41639165]);
M=431*1327*2963;
require(F.disc==-431*(1327*2963)^2&&vector(3,i,ellap(F,[431,1327,2963][i]))==[1,1,1],"three split multiplicative places");
r=(567*y^2+1165*y)/8;
require(subst(elldivpol(F,2),x,Mod(r,K.pol))==0,"residual field");
require(vector(3,i,valuation(subst(r,y,roots[i]),2))==[0,0,-2],"third connected line");
central(F,M,669719/100000,669720/100000)
E=ellinit([1,-1,1,-9,-8]);
require(ellglobalred(E)[1]==431&&E.disc==-431&&ellap(E,2)==-1,"base curve");
r=(3*y^2+7*y)/8;
require(subst(elldivpol(E,2),x,Mod(r,K.pol))==0,"base residual field");
require(vector(3,i,valuation(subst(r,y,roots[i]),2)<0)==[0,1,0],"base connected line");
T=elltwist(E,-79*113);
require((-79*113)%8==1&&isprime(79)&&isprime(113)&&isprime(1327)&&isprime(2963),"prime and twist checks");
central(T,431*(79*113)^2,90187/100000,90188/100000)
"""

SHA_EXPECTED = [
    [[79, 113], [2, 1]],
    [[1327, 2963], [2, 1]],
    [1694649331, 164664, 669719, 669720],
    [34346962799, 741316, 90187, 90188],
]


def matrix_state(rows, v):
    """Count classes in each dyadic fibre directly from the two equations."""
    fibres = [0] * 4
    for x in range(1 << len(rows)):
        y = sum(((r & x).bit_count() & 1) << i for i, r in enumerate(rows))
        bit = (v & x).bit_count() & 1
        if not y:
            fibres[bit] += 1
        if y == v:
            fibres[bit + 2] += 1
    k = fibres[0]
    if k & (k - 1) or sorted(fibres[1:]) != [0, 0, k]:
        raise ArithmeticError((rows, v, fibres))
    return k.bit_length() - 1, fibres.index(k, 1)


def check_borders(rows=(), v=0):
    """Try every symmetric matrix and extra row up through size four."""
    n = len(rows)
    b, line = matrix_state(rows, v)
    total = 0
    counts = [0] * 5
    for w in range(1 << n):
        top = tuple(r | (((w >> i) & 1) << n) for i, r in enumerate(rows))
        for z in range(2):
            new = top + (w | (z << n),)
            for e in range(2):
                new_v = v | (e << n)
                h, d = matrix_state(new, new_v)
                if h == b:
                    counts[d] += 1
                elif abs(h - b) == 1 and d == line:
                    counts[0 if h < b else 4] += 1
                else:
                    raise ArithmeticError((rows, v, w, z, e, h, d))
                total += 1
                if n < 3:
                    total += check_borders(new, new_v)
    unit = 1 << (n - b)
    if counts != [(1 << (n + 2)) - 4 * unit] + [unit] * 4:
        raise ArithmeticError((rows, v, counts))
    return total


# The signs are cut over Q. Work on the dual modulo 2^24, so the
# winding functional is a column. Quotient by the images of two high
# powers. The resulting quotient has one coordinate per local degree.
SIGN_METHODS = r"""
E=ellinit([1,0,0,0,-1]);
a=(y^2-1)/4;
require(ellap(E,431)==-1 && ellap(E,3)==1 && ellap(E,5)==1,"old traces");
aa=vector(3,i,subst(a,y,roots[i]));
M0=matrix(3,3,j,i,if(i==j,0,signbit(aa[i]-aa[j])));
for(i=1,3,M0[i,i]=sum(j=1,3,M0[j,i])%2);
require(M0==[0,0,0;1,0,1;1,0,1],"old dyadic projector");

globalrow(q,ell,z)={
  my(P=idealprimedec(K,q),R=select(p->p.e==2,idealprimedec(K,431))[1],
     norm=nfeltnorm(K,z),Z=norm*z,eta=6*y-13,t=dy(z),i);
  require(isprime(q)&&#P==2&&P[1].f==1&&P[2].f==2,"reflection");
  require(nfmodpr(K,eta,P[2])^((q^2-1)/2)==-1,"eligibility");
  require(abs(norm)==q&&idealval(K,z,P[1])==1&&nfmodpr(K,z,R)^215==1,"generator");
  require(t[1]%4==1&&vecsum(bits(z))==1,"normalisation");
  i=select(j->t[j]%4==3,[2,3])[1];
  require(bits(Z)==line(i)&&nfeltnorm(K,Z)==q^4,"global line");
  require(idealval(K,Z,P[1])==2&&idealval(K,Z,P[2])==1,"support");
  require(nfmodpr(K,Z/q,P[2])^((q^2-1)/2)==1,"split condition");
  require(isprime(ell)&&ell%4==3&&kronecker(ell,q)==1&&ellap(E,ell)%2,"probe");
  print([q,t,i,(q+1-ellap(E,q))/2%2,ell,ellap(E,ell)]);
}

parcut(M,L,n,i,ell,extra)={
  my(d=#L,B=2^24,T=mshecke(M,3,L)-1,V=mshecke(M,5,L)-1);
  require(denominator(T)%2 && denominator(V)%2,"unstable");
  T=Mod(1,B)*T~; V=Mod(1,B)*V~;
  require(T*V==V*T,"commutation");
  my(Y=mshecke(M,ell,L)-ellap(E,ell));
  require(denominator(Y)%2,"trace denominator");Y=Mod(1,B)*Y~;
  require(Y*T==T*Y && Y*V==V*Y,"probe commutation");
  my(C=concat(T^(24*d),V^(24*d)));
  if(extra,require(d-matrank(Mod(lift(C),2))==10,"rank before the extra cut");C=concat(C,Y^(24*d)));
  my(rc=matindexrank(Mod(lift(C),2)),
    a=rc[1],b=rc[2],m=d-#a,l=setminus([1..d],Vec(a)),D=vecextract(C,a,b));
  my(J=Mod(lift(Mod(lift(D),2)^-1),B));
  for(z=1,5,J=J*(2-D*J));
  require(J*D==matid(#a),"inverse");
  my(R=vecextract(C,l,b)*J);
  require(R*vecextract(C,a,[1..#C])==vecextract(C,l,[1..#C]),"quotient");
  my(F=vecextract(Y,l,l)-R*vecextract(Y,a,l),detval=-1);
  if(i==1,
    my(W=mseval(M,L,[0,oo])~,Z=vecextract(W,l)-R*vecextract(W,a),
       H=matconcat(vector(m,j,lift(F^(j-1)*Z))));
    detval=min(24,valuation(matdet(H),2)));
  print([n,i,d,m,lift(Mod(1,256)*Vec(charpoly(lift(F)))),detval]);
}

parsigns(q,ell,{positive=0},{extra=0})={
  my(n=431*q,M=msinit(n,2,1),P=msatkinlehner(M,431),Q=msatkinlehner(M,q),
     U=mshecke(M,q));
  forstep(i=1,if(positive,1,-1),-2,
    my(L=matrixqz(matker(matconcat([P-i;Q+1;U-1])),2));
    require(matrank(Mod(1,2)*L)==#L,"sign basis");
    parcut(M,L,n,i,ell,extra));
}
"""

PARITY = SIGN_METHODS + r"""
globalrow(13,3,y^2+y-7)
globalrow(31,19,-5*y^2+3*y+17)
globalrow(43,11,7*y^2+y-35)
globalrow(37,3,-7*y^2+11*y+9)
parsigns(13,3)
parsigns(31,19)
parsigns(43,11)
parsigns(37,3)
"""


PARITY_EXPECTED = [
    [13, [1, 7, 5], 2, 0, 3, 1],
    [31, [1, 3, 5], 2, 0, 19, 5],
    [43, [5, 1, 7], 3, 1, 11, -5],
    [37, [1, 1, 3], 3, 1, 3, 1],
    [5603, 1, 130, 3, [1, 236, 124, 128], 11],
    [5603, -1, 87, 1, [1, 46], -1],
    [13361, 1, 307, 3, [1, 188, 152, 208], 9],
    [13361, -1, 236, 1, [1, 98], -1],
    [18533, 1, 401, 3, [1, 28, 196, 8], 8],
    [18533, -1, 357, 1, [1, 110], -1],
    [15947, 1, 352, 5, [1, 62, 128, 110, 172, 104], 12],
    [15947, -1, 297, 3, [1, 144, 8, 22], -1],
]


def check_parity():
    rows = list(map(json.loads, gp(COMMON + PARITY, "5G").splitlines()))
    if rows != PARITY_EXPECTED:
        raise SystemExit(f"field or modular-symbol data changed: {rows}")
    print("q, x mod 8, connected target i, mu, probe, old trace")
    for row in rows[:4]:
        print(*row)
    print("level, W431, ambient, primary, shift polynomial mod 256, winding valuation (-1 omitted)")
    for row in rows[4:]:
        print(*row)
    # Substitute 2*X for the trace shift and divide out the content.
    # A root with valuation <1 contributes only a constant to the
    # reduction. On the positive sign, beta is the reduced root + mu.
    for field, row in zip(rows[:4], rows[4::2]):
        q, _, _, mu, _, _ = field
        coeff = [c << j for j, c in enumerate(reversed(row[4]))]
        content = min(c & -c for c in coeff if c)
        if content >= 256:
            raise ArithmeticError("insufficient precision")
        bits = 0
        for j, c in enumerate(coeff):
            if (c // content) % 2:
                for k in range(j+1):
                    if (not mu and j == k) or (mu and j & k == k):
                        bits ^= 1 << k
        if bits != {13: 0b1010, 31: 0b1000, 43: 0b1101, 37: 0b111}[q]:
            raise ArithmeticError("unexpected polynomial for the finite slopes")
        print(q, "positive sign: d < e on", row[3]+1-bits.bit_length(),
              "lines, remaining beta polynomial", bin(bits))
    # For q=37 exactly three roots of each sign have valuation 1/3.
    # In ascending degree the two minimal weights of 3*v2(a_i)+i
    # come from i=0,3 on the minus sign and i=2,5 on the plus sign.
    for row, face in zip(rows[-2:], [[2, 5], [0, 3]]):
        weights = [3*((a & -a).bit_length()-1 if a else 8) + i
                   for i, a in enumerate(reversed(row[4]))]
        if [i for i, t in enumerate(weights) if t == min(weights)] != face:
            raise ArithmeticError("cubic face")


SEMISTABLE = SIGN_METHODS + r"""
for(j=1,3, {
  Dold=3*aa[j]^2+aa[j]/2;
  uold=Dold/2^valuation(Dold,2);
  require(padicprec(uold,2)>=3 && lift(uold)%8==[1,1,7][j],"old derivative")
})
globalrow(17,19,19*y^2-y-87)
globalrow(47,3,y^2+3*y-11)
require(valuation(18-ellap(E,17),2)==2,"old depth");
parsigns(17,19,1,1)
parsigns(47,3,1)
"""


def check_semistable():
    rows = list(map(json.loads, gp(COMMON + SEMISTABLE, "6G").splitlines()))
    if rows != [
        [17, [1, 7, 1], 2, 0, 19, 5],
        [47, [5, 5, 7], 3, 1, 3, 1],
        [7327, 1, 164, 6, [1, 64, 246, 102, 128, 32, 16], 15],
        [20257, 1, 437, 4, [1, 148, 222, 204, 168], 10],
    ]:
        raise ArithmeticError(f"squarefree sign data changed: {rows}")
    # Low valuations of the trace shift are the inertia valuations.
    # A single face of horizontal length h and height one accounts for
    # every root of valuation < 1. The other roots have valuation >= 1.
    for field, row, h in zip(rows[:2], rows[2:], (3, 2)):
        level, _, _, n, coeff, winding = row
        val = [(a & -a).bit_length()-1 if a else 8 for a in reversed(coeff)]
        weight = [h*v+i for i, v in enumerate(val)]
        face = [i for i, z in enumerate(weight) if z == min(weight)]
        if face != [n-h, n] or any(v+i < n-h+1 for i, v in enumerate(val)):
            raise ArithmeticError("unexpected Newton polygon")
        print(level, "residues", field[1], "small slopes", h, "x 1/"+str(h),
              "binary primary dimension", h-1, "winding valuation", winding)


def gp(script, stack="256M"):
    run = subprocess.run(["gp", "-fq", "-s", stack], input=script, text=True,
                         capture_output=True, check=True)
    if run.stderr:
        raise SystemExit(run.stderr)
    return run.stdout.strip()


def realize(rows, bound):
    n = len(rows)
    if not n or any(len(row) != n or set(row) - {"0", "1"} for row in rows):
        raise ValueError("expected a square binary adjacency matrix")
    target = [list(map(int, row)) for row in rows]
    if any(target[i][i] or target[i] != list(col)
           for i, col in enumerate(zip(*target))):
        raise ValueError("expected a symmetric matrix with zero diagonal")
    setup = COMMON + f"target={target}; bound={int(bound)};\n"
    primes, matrix, classes = map(json.loads, gp(setup + SEARCH).splitlines())
    if (len(primes) != n or primes != sorted(set(primes)) or
            primes[-1] > bound or matrix != target):
        raise ValueError("constructed primes do not realize the requested graph")
    return dict(primes=primes, adjacency=matrix, classes_in_power_basis=classes)


# Column order is (73,239), (79,743), then the whole cycle.
PAIRING_PRIMES = [19417, 2393, 15193, 7673, 3593, 8849, 36833, 63097]
PAIRINGS = r"""
E=ellinit([1,-1,1,-9,-8]);
require(ellglobalred(E)[1]==431 && E.disc==-431, "base curve");
require(polisirreducible(elldivpol(E,2)), "rational 2-torsion");
Q=[73,79,239,743]; P=concat([431],Q);
D=[Q[1]*Q[3],Q[2]*Q[4],prod(i=1,#Q,Q[i])];
D=apply(d->if(d%4==1,d,-d),D);
require(D==[-17447,58697,-1024086559],"twist signs");
readbits(m)={
  my(bits=vector(3));
  for(i=1,3,
    my(A=elltwist(E,m*D[i]),r=ellrank(A));
    require(ellglobalred(A)[1]==431*(m*D[i])^2,"conductor");
    require(r[2]+r[3]==2 && (r[3]==0 || r[3]==2),"Selmer plane");
    bits[i]=r[3]/2);
  print([m,bits])
};
checkprime(p)={
  require(isprime(p) && p%8==1, "prime and dyadic conditions");
  require(prod(i=1,#P,kronecker(p,P[i])==1), "old primes");
  require(polisirreducible(Mod(1,p)*(x^3-x-8)), "three-cycle");
  readbits(p)
};
setrand(1);
readbits(1);
for(i=1,#L,checkprime(L[i]))
for(i=1,#L,for(j=1,i-1,readbits(L[i]*L[j])))
"""


def check_pairings():
    graph = realize(["0101", "1010", "0101", "1010"], 743)
    if graph["primes"] != [73, 79, 239, 743]:
        raise ArithmeticError("four-cycle vertices changed")
    primes = PAIRING_PRIMES
    script = COMMON + "L=" + json.dumps(primes) + ";\n" + PAIRINGS
    rows = list(map(json.loads, gp(script, "512M").splitlines()))
    values = {m: 4*a+2*b+c for m, (a, b, c) in rows}
    if len(values) != 37 or len(rows) != 37:
        raise ArithmeticError("incomplete pairing data")
    for i, p in enumerate(primes):
        if values[p] != i:
            raise ArithmeticError(f"unexpected pattern at {p}: {values[p]:03b}")
        for q in primes[:i]:
            if values[p*q] != values[p] ^ values[q] ^ values[1]:
                raise ArithmeticError(f"pairing changes fail to add at {p} times {q}")
    print("base and prime twists:", [(p, f"{values[p]:03b}") for p in [1]+primes])
    print("28 two-prime products, all pairing changes additive")


def check_lifting():
    """Finite algebra only. The arithmetic distribution requires the proof."""
    from collections import Counter
    from fractions import Fraction
    from itertools import combinations, product
    from math import comb, prod

    def matrices(s):
        pairs = list(combinations(range(s), 2))
        for mask in range(1 << len(pairs)):
            rows = [0] * s
            for j, (u, v) in enumerate(pairs):
                if mask >> j & 1:
                    rows[u] |= 1 << v
                    rows[v] |= 1 << u
            yield rows

    def radical(rows):
        return tuple(v for v in range(1 << len(rows))
                     if all((v & r).bit_count() % 2 == 0 for r in rows))

    def perfect(s):
        return prod(1 - Fraction(2, 4**j) for j in range(1, s//2 + 1))

    # Count by the actual subspace, without identifying isomorphic radicals.
    counts = {s: Counter(map(radical, matrices(s))) for s in range(0, 7, 2)}
    for s, freq in counts.items():
        for space, count in freq.items():
            a = len(space).bit_length() - 1
            if a % 2 or 1 << a != len(space):
                raise ArithmeticError("unexpected radical dimension")
            observed = Fraction(count * counts[a][(0,)], 1 << (comb(s, 2) + comb(a, 2)))
            scale = Fraction(1, 1 << (comb(s, 2) - comb(s-a, 2)))
            if Fraction(count, 1 << comb(s, 2)) != scale * perfect(s-a):
                raise ArithmeticError(("one flag step", s, space, count))
            expected = scale * perfect(s-a) * perfect(a)
            if observed != expected:
                raise ArithmeticError((s, space, observed, expected))
        print(f"dimension {s}: {len(freq)} marked radicals checked")

    # Restrict every alternating form in dimension four to the cycle planes.
    def bit(rows, x, y):
        return sum((r & y).bit_count() for j, r in enumerate(rows) if x >> j & 1) % 2

    planes = [(1, 4), (2, 8), (1 ^ 4, 2 ^ 8)]
    patterns = Counter(tuple(bit(M, x, y) for x, y in planes) for M in matrices(4))
    if len(patterns) != 8 or set(patterns.values()) != {8}:
        raise ArithmeticError(patterns)
    print("cycle: each triple occurs on 8 of 64 alternating forms")

    # In geometric coordinates W has two copies of V with a relative swap.
    def phi(P, Q):
        return tuple(tuple(((a + sign*b) % 4)//2 for a, b in zip(P, Q))
                     for sign in (1, -1))

    def act(M, x, modulus):
        return tuple((a*x[0] + b*x[1]) % modulus for a, b in (M[:2], M[2:]))

    actions = [M for M in product(range(4), repeat=4)
               if (M[0]*M[3] - M[1]*M[2]) % 2]
    for P in product(range(4), repeat=2):
        for u in product(range(2), repeat=2):
            Q = tuple((a + 2*b) % 4 for a, b in zip(P, u))
            X = phi(P, Q)
            if X != (tuple((a + b) % 2 for a, b in zip(P, u)), u):
                raise ArithmeticError((P, Q, X))
            for M in actions:
                for sign in (1, -1):
                    image = phi(act(M, P, 4), act(M, tuple(sign*b for b in Q), 4))
                    if image != tuple(act(M, v, 2) for v in X)[::sign]:
                        raise ArithmeticError((P, Q, M, sign))
    print(f"isogeny: 64 matched pairs, {2*len(actions)} actions per pair")

    # Reduce on the orthogonal complement of ker(pi), including singular forms.
    # pi retains the two low bits. Pulling back the nonzero plane form
    # changes precisely the first off-diagonal entries.
    def lifts(M):
        return [tuple(v for v in range(x, 16, 4)
                      if not (bit(M, v, 4) or bit(M, v, 8))) for x in range(4)]

    sizes = Counter()
    for M in matrices(4):
        shifted = [M[0] ^ 2, M[1] ^ 1, *M[2:]]
        choices = lifts(M)
        if lifts(shifted) != choices:
            raise ArithmeticError(("orthogonality", M))
        sizes[sum(bool(c) for c in choices)] += 1
        for x, y in product(range(4), repeat=2):
            if not (choices[x] and choices[y]):
                continue
            pairs = list(product(choices[x], choices[y]))
            values = {bit(M, v, w) for v, w in pairs}
            changed = {bit(shifted, v, w) for v, w in pairs}
            delta = bit([2, 1], x, y)
            if len(values) != 1 or changed != {v ^ delta for v in values}:
                raise ArithmeticError(("orthogonal reduction", M, x, y))
    if set(sizes) != {1, 2, 4}:
        raise ArithmeticError(sizes)
    print("orthogonal projection: 64 forms, image sizes", dict(sorted(sizes.items())))

    # Product of the inertia differences on each permutation module.
    # Linearity reduces the test to the geometric basis.
    for d in range(6):
        full = (1 << d) - 1
        for subset in range(1 << d):
            indices = [i for i in range(1 << d) if i & subset == i]
            for i in indices:
                terms = {i}
                for j in range(d):
                    flip = (1 << j) & subset
                    terms = terms ^ {v ^ flip for v in terms}
                expected = set(indices) if subset == full else set()
                if terms != expected:
                    raise ArithmeticError(("inertia", d, subset, i))
    print("inertia differences: all subsets and basis vectors through five pairs")

    # A symmetric test whose edge entries have even row sums must be
    # spanned by squares of indicators of induced even subgraphs.
    def binary_rank(rows):
        pivots = {}
        for v in rows:
            while v:
                i = v.bit_length()
                if i not in pivots:
                    pivots[i] = v
                    break
                v ^= pivots[i]
        return len(pivots)

    graphs = extensions = 0
    for s in range(1, 6):
        coords = [(v, w) for v in range(s) for w in range(v, s)]
        for adj in matrices(s):
            graphs += 1
            equations = [0] * s
            for i, (v, w) in enumerate(coords):
                if adj[v] >> w & 1:
                    equations[v] |= 1 << i
                    equations[w] |= 1 << i
            squares = []
            for z in range(1, 1 << s):
                support = [v for v in range(s) if z >> v & 1]
                if any((adj[v] & z).bit_count() % 2 for v in support):
                    continue
                square = sum(1 << i for i, (v, w) in enumerate(coords)
                             if z >> v & z >> w & 1)
                if any((row & square).bit_count() % 2 for row in equations):
                    raise ArithmeticError(("edge constraint", adj, z))
                squares.append(square)
                # Attach columns e_i + e_last and verify the actual kernel.
                t = len(support)
                augmented = [sum(1 << j for j, w in enumerate(support)
                                 if adj[v] >> w & 1) for v in support]
                for i in range(t - 1):
                    augmented[i] |= 1 << (t + i)
                    augmented[-1] |= 1 << (t + i)
                augmented.extend((1 << i) | (1 << (t - 1)) for i in range(t - 1))
                if (binary_rank(augmented) != 2*t-2
                        or any((row & ((1 << t)-1)).bit_count() % 2 for row in augmented)):
                    raise ArithmeticError(("auxiliary line", adj, z))
                extensions += 1
            if binary_rank(squares) + binary_rank(equations) != len(coords):
                raise ArithmeticError(("symmetric span", adj))
    print(f"zero wedges: {graphs} labelled graphs and {extensions} auxiliary lines")

    # Three independent uniform forms in succession on the surviving planes.
    mass = prod(Fraction(patterns[(b, b, b)], 64) for b in (0, 0, 1))
    if mass != Fraction(1, 512):
        raise ArithmeticError(mass)
    print("cycle: conditional count for three exponent-eight pairs", mass)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--lifting", action="store_true",
                      help="check marked radicals, isogeny, orthogonal reduction, inertia and graph gluing")
    mode.add_argument("--pairings", action="store_true",
                      help="test all eight joint pairing patterns and their products")
    mode.add_argument("--parity", action="store_true",
                      help="compare dyadic lines, signs and winding symbols at 431q")
    mode.add_argument("--semistable", action="store_true",
                      help="test the two squarefree primary groups in companion P5")
    mode.add_argument("--sha", action="store_true",
                      help="certify two Selmer dimensions and two nonzero central values")
    mode.add_argument("--transitions", action="store_true",
                      help="count fresh transvection primes below 100000 at level 431")
    mode.add_argument("--graph", help="comma-separated adjacency rows, e.g. 010,101,010")
    parser.add_argument("--limit", type=int, default=1_000_000,
                        help="largest prime to try in graph mode")
    args = parser.parse_args()
    if args.lifting:
        return check_lifting()
    if args.pairings:
        return check_pairings()
    if args.parity:
        return check_parity()
    if args.semistable:
        return check_semistable()
    if args.sha:
        rows = list(map(json.loads, gp(COMMON + SHA).splitlines()))
        if rows != SHA_EXPECTED:
            raise SystemExit(f"Sha checks changed: {rows}")
        for primes, (b, line) in rows[:2]:
            print(f"{primes}: strict dimension {b}, global line {line}")
        for level, terms, lo, hi in rows[2:]:
            print(f"conductor {level}, {terms} terms: {lo} < 100000 L(1) < {hi}")
        return
    if args.transitions:
        print("Verified symmetric borders:", check_borders())
        rows = list(map(json.loads, gp(COMMON + TRANSITIONS).splitlines()))
        if rows != TRANSITION_COUNTS:
            raise SystemExit(f"transition counts changed: {rows}")
        print("prefix | strict dimension, line | fall, holds by line 1/2/3, rise")
        for prefix, state, counts in rows:
            print(prefix, state, counts, sep=" | ")
        return
    if args.graph is not None:
        try:
            result = realize(args.graph.split(","), args.limit)
        except ValueError as exc:
            parser.error(str(exc))
        print(json.dumps(result))
        return
    result = gp(COMMON + GP)
    if result != EXPECTED:
        raise SystemExit(result)
    if realize(["0101", "1010", "0101", "1010"], 743)["primes"] != [73, 79, 239, 743]:
        raise SystemExit("four-cycle search mismatch")
    print("[conductor, connected index, global vector, strict dimension, Selmer dimension]")
    print(result)


if __name__ == "__main__":
    main()
