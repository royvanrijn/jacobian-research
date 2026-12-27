\\ PARI/GP 2.15.4. Finite inputs for ../../QUADRATIC_TEN_ISOGENY.md.
requireTen(ok,msg) = if(!ok,error(msg));

\\ All models have y^2+xy = x^3+a4*x+a6. Verify the rational maps
\\ in the function field, including differential, degree and kernel.
quotientTen(E,P,n) = {
  my(t=ellisogeny(E,P), H=ellinit(t[1]), f=t[2][1], g=t[2][2], h=t[2][3]);
  requireTen(E[1..3]==[1,0,0] && H[1..3]==[1,0,0],"model");
  requireTen(ellisoncurve(E,P) && ellmul(E,P,n)==[0] && P!=[0],"kernel point");
  my(X=f/h^2);
  requireTen(poldegree(numerator(X))==n && poldegree(denominator(X))<n
           && subst(denominator(X),x,P[1])==0,"poles and degree");
  my(d=g^2+f*g*h-f^3-H.a4*f*h^4-H.a6*h^6);
  requireTen(d==polcoef(d,2,y)*(y^2+x*y-x^3-E.a4*x-E.a6),"curve identity");
  requireTen((deriv(f,x)*h-2*f*deriv(h,x))*(2*y+x)==2*g+f*h,"differential");
  requireTen(ellminimalmodel(H)[1..5]==H[1..5],"minimal target");
  [H,t[2]]
};

verifyTen() = {
  my(D=2740223761,E=ellinit([1,0,0,-205713712424839495182187630,
                        1135645897421162263400172079715907730052]));
  my(U=[26776025444,33617521028775622778], T=ellmul(E,U,5), V=ellmul(E,U,2));
  requireTen(ellisoncurve(E,U) && ellminimalmodel(E)[1..5]==E[1..5],"source");
  my(q2=quotientTen(E,T,2), q5=quotientTen(E,V,5));
  my(q10=quotientTen(q2[1],ellisogenyapply(q2[2],V),5));
  my(other=quotientTen(q5[1],ellisogenyapply(q5[2],T),2));
  requireTen(q10[1][1..5]==other[1][1..5] && q10[1][1..5]==[1,0,0,
       1354921745379146376662817020,-37743478934941205796336870451739252269978],"both paths");
  my(curves=[E,q2[1],q5[1],q10[1]]);
  my(S=[2,3,5,7,23,11,17,233,61,1031,19,2039]);
  my(v=[10,10,5,1,2; 5,5,10,2,1; 2,2,1,5,10; 1,1,2,10,5]);
  my(group=[1,1,1,1,2,3,3,3,4,4,5,5], weights=[2,2,2,2,2,1,1,1,1,1,2,2]);
  my(rat=[0,0]);
  for(i=1,4,
    my(H=curves[i],sgn=(-1)^(i+1));
    requireTen(H.disc==sgn*prod(j=1,#S,S[j]^v[i,group[j]]),"discriminant");
    for(j=1,#S, my(p=S[j]);
      requireTen(isprime(p) && H.c4%p && ellap(H,p)==if(group[j]==5,-1,1),"multiplicative type");
      requireTen(kronecker(D,p)==weights[j]-1,"splitting");
      if(i==2 || i==3,
        my(c=elllocalred(H,p)[4]/elllocalred(E,p)[4], l=[2,5][i-1]);
        requireTen(c==l^valuation(c,l),"Tamagawa quotient");
        rat[i-1]+=weights[j]*valuation(c,l)));
  );
  my(K=nfinit(y^2-y+(1-D)/4));
  my(tam=vector(4,i,ellglobalred(ellinit(curves[i][1..5],K))[3]));
  requireTen(tam==[2^19*5^13,2^10*5^13,2^19*5^2,2^10*5^2],"Tamagawa products over K");
  requireTen(tam[1]/tam[4]==250000*10^5,"product balance");
  print("Tamagawa products over K ",tam);
  requireTen(issquarefree(D) && D%4==1 && hilbert(D,D,11)==-1,"norm obstruction");
  requireTen(rat==[-9,-11],"finite Selmer ratios");
  print("Two paths to the same quotient. Finite ratio exponents ",rat);
  my(k=bnfinit(x^2-x+(1-D)/4,1));
  requireTen(k.disc==D && k.cyc==[2,2,2] && bnfcertify(k)==1,"field certification");
  my(rows=[1,2;1,4]);
  for(i=1,2, my(p=[61,1031][i],w=Mod(2,p)^((p-1)/5));
    requireTen(p%5==1 && w!=1 && w^5==1 && w^rows[i,2]==Mod(5,p)^((p-1)/5),"fifth powers"));
  requireTen(matdet(rows)%5,"independent local conditions");
  print("Certified class group ",k.cyc,". Fifth-power rows ",rows);
  my(dim5=sum(j=1,8,weights[j])+1-matrank(Mod(rows,5)));
  my(dual=[-rat[1]+2, -rat[2]+2-1]);
  requireTen(dim5==dual[2] && dual==[11,12],"dual dimensions");
  my(r=5, a=dual[1]-r-2, b=dual[2]-r-1, plus=8-2-4);
  requireTen(2^a*5^b==250000 && (2^a-1)*(5^b-1)==234360
           && (2^a-1)*(5^plus-1)==360,"rank-five counts");
  print("At rank 5: Sha[10] has ",2^a*5^b," elements, ",
        (2^a-1)*(5^b-1)," of period 10, ",(2^a-1)*(5^plus-1)," of those fixed.");
};
iferr(verifyTen(),err,print(err);quit(1));
print("Finite checks passed.");
quit(0);
