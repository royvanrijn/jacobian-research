#!/usr/bin/env python3
"""Replay 17831 from integral sign-plus symbols. GP 2.15.4, Python 3.12.

The length and pencil use T3, T17 and W1621. U11 and T2 check the
coefficient operation on the full dual lattice separately. No recovered
multiplication table, unit data or predicted dimension is used to
select the space. The final row tests a quotient of the plus space and the
ordinary coefficient of the degree-one operator. Central restriction
and the derived action are written arguments in HECKE_DYADIC_CLASS.md.
"""
import json
import subprocess

PROGRAM = r"""
flat28(x)=Col(concat(Vec(x)));
span28(gens,c)={my(L=[c^7,c,c^2],A=Mat(apply(flat28,L)),d=0,V,Z);while(d<#L,d++;for(i=1,#gens,V=gens[i]*L[d];Z=matconcat([A,flat28(V)]);if(matrank(Z)>#L,L=concat(L,[V]);A=Z)));L};
rk28(X)=matrank(Mat(apply(flat28,X)));
rowrank28(X)=matrank(Mat(apply(g->g[1,]~,X)));
{
  Q=bnfinit(x^2-x+4458,1);
  if(!bnfcertify(Q)||Q.disc!=-17831||Q.cyc!=[140],error("quadratic field"));
  if(!isprime(1621)||17831!=11*1621,error("level"));
  forprime(q=2,17,
    if(!setsearch([2,3,17],q),next);
    z=idealprimedec(Q,q);
    if(#z!=2||((bnfisprincipal(Q,z[1],0)[1]%7==0)!=(q==2)),error("residue")));
  M=msinit(17831,2,1); d=msdim(M);
  E=Mat(apply(t->Col(t),mseval(M,matid(d))));
  paths=mspathgens(M)[1];
  for(a=matsize(E)[1]+1,#paths,if(mseval(M,matid(d),paths[a])!=0,error("extra generator")));
  if(matsize(E)[1]>#paths||denominator(E)!=1||matrank(Mod(E,2))!=d,error("symbol lattice"));
  E=0;
  H=mshecke(M,3);
  if(denominator(H)!=1,error("integrality at 3"));
  T=Mod(H,2);H=0;A=T^3+T^2+1;
  W=A;j=1;
  while(j<=d,V=A*W;if(matrank(V)==matrank(W),break);W=V;j++);
  if(j>d,error("stabilisation"));
  P=matker(W);
  if(A^j*P!=0,error("primary space"));
  ops=List();
  for(i=1,4,
    H=if(i==2,msatkinlehner(M,1621),mshecke(M,[17,0,11,2][i]));
    if(denominator(H)!=1,error("integrality"));
    V=Mod(H,2);H=0;
    if(T*V!=V*T,error("commutation at 3"));
    D=matinverseimage(P,V*P);
    if(P*D!=V*P,error("unstable primary space"));
    listput(ops,D));
  t=ops[1]^64;
  if(t^3+t^2+1!=0,error("residue field"));
  Y=ops[1]*t^6+1;U=ops[2]+1;B=U+Y^2;
  if(Y^6!=0||U^2!=0||ops[1]*U!=U*ops[1],error("local action"));
  a=Y^5;b=Y^3*B;
  if(Y*a!=0||U*a!=0||Y*b!=0||U*b!=0,error("socle image"));
  print([d,#paths,j,matsize(P)[2],matrank(concat([Y,U])),matrank(concat([Y~,U~]))]);
  print([matrank(a),matrank(b),vector(7,i,matrank(a+t^i*b))]);
  Bp=ops[3]+1+Y^2;
  if(b!=t^6*Y*B*Bp+t^5*a,error("boundary coefficient"));
  C=span28([Y,B,Bp],t);
  J=concat([apply(g->g*B,C),apply(g->g*Bp,C)]);
  J2=concat([apply(g->g*B,J),apply(g->g*Bp,J)]);
  R=apply(g->g*Y^2,J);
  if(rk28(apply(g->g*Y^4,J)),error("square of differential"));
  print([#span28([Y,B,Bp,ops[4]],t),#C,rk28(J),rk28(J2),rk28(R),rk28(concat([R,J2]))]);
  L3=matinverseimage(P,T*P);
  if(P*L3!=T*P||L3^28!=1,error("inverse at 3"));
  D3=L3*L3^27*(1+t^5*ops[1]^2);
  if(D3!=Y^2,error("degree-one coefficient"));
  TJ=apply(g->ops[4]*g,J);
  Dy=apply(g->g*D3,J);
  if(rk28(apply(g->g*D3,J2))||rk28(apply(g->g*B,J2))||rk28(apply(g->g*Bp,J2)),error("second layer"));
  print([rowrank28(C),rowrank28(J),rowrank28(J2),rowrank28(Dy),rk28(concat([J,TJ]))])
}
"""


def main():
    run = subprocess.run(["gp", "-fqs", "4096M"], input=PROGRAM, text=True,
                         check=True, capture_output=True)
    if run.stderr:
        raise ValueError(run.stderr)
    dims, ranks, layers, quotient = map(json.loads, run.stdout.splitlines())
    if dims != [1624, 3245, 3, 48, 42, 42] or ranks != [6, 6, [6, 6, 6, 3, 6, 6, 6]]:
        raise ValueError((dims, ranks))
    if layers != [48, 36, 24, 12, 12, 12]:
        raise ValueError(layers)
    if quotient != [36, 24, 12, 12, 24]:
        raise ValueError(quotient)
    print("PASS first row on C, J, J^2, D3 J and dimension of J+T2 J", quotient)
    print("PASS full, odd, kernel, square, image, sum and boundary coefficient", layers)
    print("PASS 17831 lattice, primary dimension, radical and dual ranks", dims)
    print("PASS Y^5, Y^3 B and pencil ranks over F2", ranks)


if __name__ == "__main__":
    main()
