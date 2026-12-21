#!/usr/bin/env python3
"""Characteristic-zero sign counts over 431. Python 3 and PARI/GP 2.15.4.

Use plus symbols (one copy per cusp eigenform). Cut the two rational signs
and U_q = -W_q BEFORE taking the joint binary primary dimension. The old
polynomial cannot have a root ±1 on cusp forms. T3 - 1 excludes the rational
cusp boundary and the selected residual system has conductor 431. See the
separate projector identification in check_squarefree_431.py.

With --depths, check the old curve and read T2, T3 and T19 modulo 256 on both
raised lines at 5603 and 13361. Run this separately from the sign counts.
With --new, start instead on PARI's whole cuspidal newspace, without using
U_q. This slower cross-check needs considerably more memory at 15947.
No full or old block dimensions or predicted sign ranks enter the GP code.
"""
import argparse
import json
import subprocess


GP = r"""
binaryshift(M,L,p)={
  my(T=mshecke(M,p,L));
  if(denominator(T)%2==0,error("unstable sign lattice"));
  return(Mod(1,2)*(T-1));
}

globaldegree(M,L)={
  my(T=mshecke(M,2,L),m=denominator(T),
     f=subst(charpoly(m*T),x,m*x)/m^#T);
  if(denominator(f)!=1 || !polisirreducible(f),error("T2 polynomial"));
  return(poldegree(f));
}

countsigns(n)={
  my(M=msinit(n,2,1),H=if(use_new,msnew(M)),
     P=if(use_new,msatkinlehner(M,431,H),msatkinlehner(M,431)),
     Q,U,total=0);
  if(n!=431,
    Q=if(use_new,msatkinlehner(M,n/431,H),msatkinlehner(M,n/431));
    if(!use_new,U=mshecke(M,n/431)));
  forstep(i=1,-1,-2,forstep(j=1,if(n==431,1,-1),-2,
    my(A=if(n==431,P-i,if(use_new,matconcat([P-i;Q-j]),
                                  matconcat([P-i;Q-j;U+j]))),
       K=matker(A),L=matrixqz(if(use_new,H[1]*K,K),2),d=#L,T,V,a,b,g);
    if(!d || d!=#K || matrank(Mod(1,2)*L)!=d,error("sign basis"));
    total+=d;
    T=binaryshift(M,L,3);V=binaryshift(M,L,5);
    if(T*V!=V*T,error("commutation"));
    a=T^d;b=V^d;
    g=if(n==5603 && i==-1,globaldegree(M,L),0);
    print([n,i,if(n==431,0,j),d,d-matrank(a),d-matrank(matconcat([a;b])),g]);
  ));
  if(use_new && total!=#P,error("missing signs"));
}
countsigns(431)
countsigns(5603)
countsigns(15947)
"""


DEPTHS = r"""
require(t,msg)=if(!t,error(msg));
E=ellinit([1,-1,1,-9,-8]); K=bnfinit(y^3-y-8,1);
require(K.disc==-431&&K.no==1&&bnfcertify(K),"cubic");
require(E.disc==-431&&ellglobalred(E)[1]==431&&ellap(E,431)==1,"old curve");
require(ellap(E,2)==-1&&ellap(E,3)==3,"old traces");
a=Mod((3*y^2+7*y)/8,K.pol); H=charpoly(a);
require(H==x^3-3*x^2/4-17*x/2-31/4,"division polynomial");
D0=subst(deriv(H),x,a); r=select(t->t.e==2,idealprimedec(K,431))[1];
require(nfeltnorm(K,D0)==431/16&&idealval(K,D0,r)==1,"derivative norm");
a0=Mod((y^2-1)/4,K.pol); d0=3*a0^2+a0/2;
require(charpoly(a0)==x^3+x^2/4-1 && nfeltnorm(K,d0)==431/16,"other division root");
require(D0==d0*((y^2+5*y+8)/8)^2,"shared derivative class");
require(#idealprimedec(K,3)==1 && #idealprimedec(K,19)==1,"inert probes");
require(kronecker(3,31)==-1 && kronecker(19,31)==1,"probe symbols");
rs=polrootspadic(K.pol,2,64);
roots=vector(3,i,select(t->lift(t)%32==[24,13,27][i],rs)[1]);
at(z,i)=subst(lift(z),y,roots[i]);
unitbit(z)=lift(z/2^valuation(z,2))%8;
units(z)=vector(3,i,unitbit(at(z,i)));
require(units(6*y-13)==[3,1,5],"unit ordering");
require(vector(3,i,valuation(at(D0,i),2))==[0,-4,0]&&units(D0)==[1,1,7],"dyadic derivative");
checkprime(q,w,b)={
  my(P=idealprimedec(K,q),z=Mod(w,K.pol));
  require(kronecker(-431,q)==-1 && isprime(q),"transposition");
  require(abs(nfeltnorm(K,z))==q && idealval(K,z,P[1])==1,"linear prime");
  require(nfmodpr(K,z,r)^215==1 && units(z)==b,"normalization");
  require(nfmodpr(K,6*y-13,P[2])^((q^2-1)/2)==-1,"eligibility");
};
checkprime(13,y^2+y-7,[1,7,5])
checkprime(31,-5*y^2+3*y+17,[1,3,5])
checkline(M,L,n,s)={
  my(d=#L,B=256,T=mshecke(M,3,L)-1,V=mshecke(M,5,L)-1);
  require(denominator(T)%2 && denominator(V)%2,"unstable");
  T=Mod(1,B)*T~; V=Mod(1,B)*V~;
  my(C=concat(T^(8*d),V^(8*d)),rc=matindexrank(Mod(lift(C),2)),
    a=rc[1],b=rc[2],m=d-#a,l=setminus([1..d],Vec(a)),D=vecextract(C,a,b));
  require(m==1,"rank");
  my(J=Mod(lift(Mod(lift(D),2)^-1),B));
  for(z=1,3,J=J*(2-D*J));
  require(J*D==matid(#a),"inverse");
  my(R=vecextract(C,l,b)*J);
  require(R*vecextract(C,a,[1..#C])==vecextract(C,l,[1..#C]),"quotient");
  my(probes=[2,3,19],A=vector(#probes));
  for(i=1,#probes,
    my(ell=probes[i]);
    my(Y=mshecke(M,ell,L));
    require(denominator(Y)%2,"denominator");Y=Mod(1,B)*Y~;
    my(F=vecextract(Y,l,l)-R*vecextract(Y,a,l));
    require(vecextract(Y,l,a)-R*vecextract(Y,a,a)==-F*R,"action");
    A[i]=lift(F[1,1]));
  my(q=n/431,h=valuation(s*(q+1)-ellap(E,q),2));
  require(h>=2 && h<8 && valuation(A[1]+1,2)==h && valuation(A[2]-3,2)==h,"depth");
  print([n,s,h,A]);
};
pair(q)={
  my(n=431*q,M=msinit(n,2,1),P=msatkinlehner(M,431),Q=msatkinlehner(M,q),U=mshecke(M,q));
  forstep(s=1,-1,-2,
    my(L=matrixqz(matker(matconcat([P+1;Q+s;U-s])),2));
    require(matrank(Mod(1,2)*L)==#L,"sign basis");
    checkline(M,L,n,s))
};
pair(13)
pair(31)
"""


def check_depths():
    proc = subprocess.run(
        ["gp", "-fq", "-s", "2400M"], text=True, input=DEPTHS, capture_output=True, check=True
    )
    if proc.stderr:
        raise RuntimeError(proc.stderr)
    rows = [json.loads(line) for line in proc.stdout.splitlines()]
    expected = [
        [5603, 1, 4, [15, 211, 183]], [5603, -1, 2, [59, 7, 211]],
        [13361, 1, 2, [203, 119, 163]], [13361, -1, 2, [139, 119, 227]],
    ]
    if rows != expected:
        raise ArithmeticError(rows)
    print("level Uq depth [a2,a3,a19] modulo 256")
    for row in rows:
        print(*row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--depths", action="store_true", help="check the two signed depths")
    mode.add_argument("--new", action="store_true", help="use msnew instead of U_q")
    args = parser.parse_args()
    if args.depths:
        return check_depths()
    proc = subprocess.run(
        ["gp", "-fq", "-s", "7G" if args.new else "2400M"],
        text=True,
        input=f"use_new={int(args.new)};\n" + GP,
        capture_output=True,
        check=True,
    )
    if proc.stderr:
        raise RuntimeError(proc.stderr)
    print("level W431 Wq ambient T3-primary joint-primary T2-degree-if-tested")
    rows = [json.loads(line) for line in proc.stdout.splitlines()]
    for row in rows:
        print(*row)
    expected = [
        [431, 1, 0, 1, 0],
        [431, -1, 0, 3, 0],
        [5603, 1, 1, 3, 0],
        [5603, 1, -1, 3, 0],
        [5603, -1, 1, 1, 108],
        [5603, -1, -1, 1, 87],
        [15947, 1, 1, 5, 0],
        [15947, 1, -1, 5, 0],
        [15947, -1, 1, 3, 0],
        [15947, -1, -1, 3, 0],
    ]
    if [row[:3] + row[5:] for row in rows] != expected:
        raise ArithmeticError("unexpected sign counts or coefficient degrees")
    print("PASS", "msnew" if args.new else "U_q = -W_q")


if __name__ == "__main__":
    main()
