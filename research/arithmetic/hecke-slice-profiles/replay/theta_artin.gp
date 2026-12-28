\\ HECKE_THETA_ARTIN.md. Exact arithmetic in PARI/GP 2.15.4.
require(ok,msg) = if(!ok,error(msg));

\\ Half-count of a binary lattice with a cross term.
binarytheta(a,b,c,N) = {
  my(v=vector(N),d=4*a*c-b^2);
  require(d==243,"binary discriminant");
  forvec(w=[[-sqrtint(4*c*N\d),sqrtint(4*c*N\d)],[-sqrtint(4*a*N\d),sqrtint(4*a*N\d)]],
    my(n=a*w[1]^2+b*w[1]*w[2]+c*w[2]^2);
    if(n && n<=N,v[n]++)
  );
  v/2
};

artin(N) = {
  my(f=binarytheta(1,9,81,N),h=binarytheta(13,63,81,N),b=f-h);
  my(e=vector(N,n,if(n%3,sumdiv(n,d,kronecker(-3,d)))));
  require(f+2*h==e+vector(N,n,if(n%9==0,3*f[n])),"depleted classes");
  my(D=(b-e)/3);
  require(denominator(D)==1 && D==vector(N,n,if(n%3,-h[n])),"divided theta");
  my(forms=mfeigenbasis(mfinit([243,1,Mod(242,243)],0)));
  require(#forms==1 && mfcoefs(forms[1],N)==concat([0],b),"weight one");
  print("binary classes and newform through ",N);
  [e,D]
};

\\ The linear system does not use any input coefficient of R.
inverse(c,e,D) = {
  my(B=19*25^2,H=[1,5,7,11,13,17,19,23,25,29]);
  my(M=matrix(19,19),A=matrix(19,19),g=Ser(concat([0],c[1..B]),q)*Mod(1,3));
  my(X=1-(Mod(1,3)*(1+2*sum(j=1,sqrtint(B\3),q^(3*j^2))+O(q^(B+1))))^4);
  my(rows=concat(concat(vector(10,i,[5,12*i-5]),[[5,139]]),concat(vector(5,i,[7,12*i-5]),[[11,7],[11,19]])));
  for(j=1,19,
    my(F=g*X^(j-1));
    require(serprec(F,q)>B,"series precision");
    M[1,j]=polcoef(F,7);
    for(i=1,18,
      my([p,n]=rows[i]);
      M[i+1,j]=polcoef(F,n*p^2)+(kronecker(-n,p)-1-p)*polcoef(F,n)+if(n%p^2,0,p*polcoef(F,n/p^2))
    );
    for(i=1,19,
      my(t=if(i<=10,7,19),m=H[(i-1)%10+1]);
      A[i,j]=sumdiv(m,d,kronecker(-t,d)*polcoef(F,t*(m/d)^2))
    )
  );
  my(r=vectorv(19,i,if(i==1,1,D[rows[i-1][1]]*c[rows[i-1][2]])));
  my(s=vectorv(19,i,my(m=H[(i-1)%10+1]);if(i<=10,1,-1)*e[m]-D[m]));
  require(matdet(M) && matdet(A),"inversion");
  my(v=M^-1*r);
  require(A*v==s && lift(v)==[2,0,0,0,0,1,1,2,1,0,2,0,0,0,0,0,0,0,2]~,"two inverses");
  print("determinants ",lift(matdet(M))," ",lift(matdet(A)),"   P = ",lift(v))
};

\\ Weight fourteen via 420*d^14*B_14(a/d). Reduction modulo 729
\\ retains two extra factors of 3 for the final division.
control(n,h,z,c0,c) = {
  my(K=bnfinit(x^2+n,1),d=3*n);
  require(n%12==7 && issquarefree(n) && K.disc==-n && isfundamental(d),"input");
  require(K.cyc==[h] && bnfcertify(K)==1 && c[n]==c0,"class and theta");
  my(P=420*d^14*subst(bernpol(14),x,x/d));
  require(denominator(P)==1,"integral polynomial");
  my(v=vector(729,i,subst(P,x,i)%729),a=sum(j=1,d,kronecker(d,j)*v[(j-1)%729+1]));
  require(a%9==0 && Mod(-a/9,81)/(1960*n)==z,"special value");
  print(n," class ",h," c ",c[n]," L mod 81 ",z);
  K
};

positive(c) = {
  my(n=141079,K=control(n,219,54,-27,c));
  my([f,s,r,k]=polcompositum(x^2-3*n,x^3-3,1)[1],F=nfinit(f));
  require(s^2==3*n && r^3==3 && poldegree(f)==6,"real mirror");
  my(B=(a,b)->-21316+763485/2*a+323265/2*a^2+b*(-920-57/2*a-355/2*a^2));
  my(beta=B(r,s),P=idealprimedec(F,3),u=s/r,V=idealfactor(F,beta)[,2]);
  require(V==[3,3,3]~ && #P==1 && P[1][3]==6,"virtual unit");
  require(idealval(F,beta,P[1])==0 && idealval(F,beta-(2+u+2*u^2+u^3)^3,P[1])>=10,"local cube");
  my(z=polresultant(x^3-3,B(x,3))%13);
  require((3*n-9)%13==0 && z==7 && z^4%13!=1,"norm noncube");
  print("mirror Kummer witness ",V,"  norm mod 13 = ",z)
};

negative(c) = {
  my(n=162439,K=control(n,291,0,27,c),a=(1+Mod(x,K.pol))/2,J=idealhnf(K,55,45+a));
  require(idealnorm(K,J)==55 && bnfisprincipal(K,J,0)[1]%3,"quadratic transfer input");
  my([f,s,r,k]=polcompositum(x^2+n,x^3-3,1)[1],F=nfinit(f),w=(1+s)/2);
  require(s^2==-n && r^3==3 && poldegree(f)==6,"imaginary compositum");
  my(beta=2*(-1004359448815-1108098513525*r+902074679925*r^2)+w*(-18972490091+12131960967*r+2090020869*r^2));
  beta/=13614253832152;
  my(P=idealprimedec(F,3),I=idealhnf(F,55,45+w),V=idealfactor(F,idealdiv(F,I,beta))[,2]);
  require(#P==1 && P[1][3]==3 && idealval(F,beta,P[1])==0,"unique prime");
  require(idealval(F,beta-(2+2*r+2*w)^3,P[1])>=5,"local cube");
  require(denominator(V/3)==1,"ideal cube");
  print("extended ideal divided by beta, valuations ",V)
};

run() = {
  my([e,D]=artin(100));
  my(U=[4,0,-2;0,27,0;-2,0,28],V=[7,2,1;2,16,8;1,8,31]);
  my(C=[-1,-4,-2;0,0,-2;-1,0,0]/2,F=[-3,3,0;-1,-2,-1;0,0,-3]/3);
  require(C~*U*C==V && F~*U*F==V && abs(matdet(C)*matdet(F))==1,"isometries");
  my(c=Vec(qfrep(U,162439))-Vec(qfrep(V,162439)));
  inverse(c,e,D);
  positive(c);
  negative(c);
  print("passed")
};
iferr(run(),err,print(err);quit(1));
quit(0);
