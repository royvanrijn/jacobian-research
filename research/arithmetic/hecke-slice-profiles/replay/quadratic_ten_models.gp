\\ PARI/GP 2.15.4. Finite certificates for ../../QUADRATIC_TEN_MODELS.md.
requireModel(ok,msg) = if(!ok,error(msg));
tangentValue(E,P,Q) = {
  my(s=(3*P[1]^2+E.a4-P[2])/(2*P[2]+P[1]));
  Q[2]-P[2]-s*(Q[1]-P[1])
};
fifthValue(E,V,Q) = {
  my(W=ellmul(E,V,2));
  (tangentValue(E,V,Q)/(Q[1]-W[1]))^2*tangentValue(E,W,Q)
};

verifyModels() = {
  my(D=2740223761,L=[11,17,61,233,1031], M=[2,3,5,7,19,23,2039]);
  my(E=ellinit([1,0,0,-205713712424839495182187630,
                        1135645897421162263400172079715907730052]));
  my(U=[26776025444,33617521028775622778],T=ellmul(E,U,5),V=ellmul(E,U,2));
  my(P=[[-722227289056,-35830729908601024222],
        [2664903130832684,137567504528072553639698],
        [4540243357138384/625,77517970914312422207602/15625]]);
  requireModel(ellisoncurve(E,U) && ellisoncurve(E,P)==[1,1,1] &&
        T==[8278725248444,-4139362624222] && V!=[0] && ellmul(E,V,5)==[0],"inputs");
  my(kum=[-187119030,-2415,15,-19]);
  for(i=1,3,requireModel(issquare((P[i][1]-T[1])/kum[i+1]),"Kummer classes"));
  my(line=465913235108012/102530525*(x-P[3][1])-P[3][1]-P[3][2]);
  my(F=x^3+E.a4*x+E.a6-line^2-x*line, h=F/(x-P[3][1]));
  requireModel(poldegree(h)==2 && denominator(h)==1 &&
        poldisc(h)==D*(1043844567539241375000/16820013690841)^2,"trace of P3");
  print("Secant through -P3 has conjugate residual points.");
  requireModel(issquarefree(D) && factor(D)[,1]==L~ && hilbert(D,D,11)==-1,"ramification");
  my(B=16*(3*T[1]^2+T[1]/2+E.a4));
  requireModel(issquare(B/kum[1]) && factor(-B)[,1]==M~,"M and T");
  my(rows=matrix(2,4,i,j,valuation(kum[j],if(i==1,23,5))%2));
  requireModel(rows==[1,1,0,0;1,1,1,0] && valuation(kum[1],2)==1 &&
        !sum(i=2,4,valuation(kum[i],2)),"norm coordinates");

  \\ For x+b*sqrt(D) with x prime to D, reduction at ramified p is x.
  my(A=[466603,88576],b=[13,-1],c=[42,14],scale=[10080,18449]);
  for(i=1,2,
    requireModel(A[i]^2-D*b[i]^2==kum[i+1]*scale[i]^2 &&
         gcd(A[i],D)==1 && gcd(A[i],b[i])==1,"norm identity and primitivity");
    for(j=1,#L,requireModel(kronecker(c[i]*A[i],L[j])==1,"ramified unit"));
    my(n=abs(kum[i+1]*c[i]*scale[i]));
    for(j=1,#M,n/=M[j]^valuation(n,M[j]));
    requireModel(n==if(i==1,1,971) && isprime(971) && D%971,"outside support"));
  my(d=[357,-183,-6651218,D],bits=matrix(4,5,i,j,valuation(d[i],L[j])%2));
  requireModel(bits==[0,1,0,0,0;0,0,1,0,0;0,0,0,1,0;1,1,1,1,1] &&
               matrank(Mod(bits,2))==4,"local failure sets");
  for(i=1,4,
    requireModel(issquarefree(abs(d[i])) && (D*prod(j=1,#M,M[j]))%d[i]==0,"rational support");
    for(j=1,#L,my(p=L[j],u=if(bits[i,j],(d[i]/p)*(D/p),d[i]));
      requireModel(kronecker(u,p)==1,"local square after restriction")));
  print("Norm classes ",kum[2..3],". Local failure rows ",bits);

  my(S=[2,3,5,7,23,11,17,233], pts=concat([U],P));
  my(v=concat(vector(4,i,fifthValue(E,V,pts[i])),[48,170]));
  my(R=matrix(6,#S,i,j,valuation(v[i],S[j])%5));
  requireModel(R==[1,1,1,1,4,2,2,3;1,1,0,2,1,0,4,1;3,4,3,2,0,0,2,3;
                  1,0,0,4,2,1,2,0;4,1,0,0,0,0,0,0;1,0,1,0,0,0,1,0] &&
               matdet(Mod(R[,1..6],5))==Mod(4,5),"fifth-power minor");
  for(i=1,6,
    requireModel(ispower(abs(v[i])/prod(j=1,#S,S[j]^R[i,j]),5),"fifth-power support");
    for(j=1,2,my(p=[61,1031][j]);
      requireModel(Mod(v[i],p)^((p-1)/5)==1,"local fifth power")));
  print("Fifth-power rows ",R);
  for(r=4,5,
    my(n=(2^(9-r)-1)*24,k=(2^(7-r)-1)*24);
    requireModel([n,k,n-k]==if(r==5,[360,72,288],[744,168,576]) &&
                 k/2*2^(r-3)==if(r==5,144,168),"counts");
    print("Rank ",r,": ",k," of ",n," fixed classes descend, ",k/2," curves."));
};
iferr(verifyModels(),err,print(err);quit(1));
print("Finite checks passed.");
quit(0);
