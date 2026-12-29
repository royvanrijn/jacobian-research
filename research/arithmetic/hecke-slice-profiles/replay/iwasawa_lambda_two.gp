\\ Exact tests for IWASAWA_LAMBDA_TWO.md. Run from the repository root.
require(ok,msg) = if(!ok,error(msg));

\\ Return H,Y2,Y3 from the action on the certified class group.
layer(n) = {
  my([f,w,z,k]=polcompositum(x^2+n,x^3-3*x+1,3),s=z^2-2-k*w);
  require(poldegree(f)==6 && subst(f,x,s)==0,"sextic polynomial");
  require(subst(lift(w),x,s)==-w && subst(lift(z),x,s)==z^2-2,"generator");
  my(B=bnfinit(f,1),c=B.cyc,d=#c,M=matrix(d,d));
  require(B.disc==-3^8*n^3 && bnfcertify(B)==1,"layer certification");
  for(j=1,d,M[,j]=bnfisprincipal(B,nfgaloisapply(B,lift(s),B.gen[j]),0));
  my(D=matdiagonal(c),T=M^2-matid(d),v=vector(3),lines=[0,0,0]);
  \\ Count characters of exact length j directly, checking the sign.
  forvec(a=vector(d,i,[0,2]),
    if(a*D%3!=0 || a%3==0,next);
    require(a*(M^3+matid(d))%3==0 && a*T^3%3==0,"involution and length");
    lines[if(a*T%3==0,1,if(a*T^2%3==0,2,3))]++
  );
  for(j=1,3,v[j]=3^(d-matrank(Mod(concat(D,T^j),3))));
  require(v==[1+lines[1],1+lines[1]+lines[2],1+vecsum(lines)],"quotients");
  require(lines[2]%6==0 && lines[3]%6==0,"nonic orbits");
  [v[1],lines[2],lines[3]]
};

\\ Weighted sums in the group basis at a fundamental discriminant.
groupbasis(d) = {
  my(e=[0,0,0],l=[0,1,0,2,2,0,1,0]);
  for(j=1,9*d,if(j%3,e[1+l[j%9]]-=j*kronecker(j,d)));
  e/=9*d;
  require(denominator(e)==1,"group basis");
  e
};

\\ Coefficient vector of (1+T)^a times b, modulo (3,T^3).
shiftjet(b,a) = [b[1],b[2]+a*b[1],b[3]+a*b[2]+binomial(a,2)*b[1]]%3;
ell(m) = (m*kronecker(-3,m)%9-1)/3;

\\ Direct divisor sum, including factors at primes of d.
squarejet(d,f,b) = {
  my(v=[0,0,0]);
  fordiv(f,a,fordiv(f/a,r,
    v+=moebius(a)*kronecker(-d,a)*r*shiftjet(b,ell(f)-ell(a)-2*ell(r))
  ));
  v%3
};

supporttest(b) = {
  my([u,v,w]=b);
  my(top=sum(i=0,2,sum(j=0,2,(w+i*v+j*u)%3!=0)));
  my(low=(u!=0)+sum(i=0,2,(v+i*u)%3!=0));
  require(top-2*low==9*(u==0 && v==0 && w!=0),"projective supports")
};

modular() = {
  my(L=4375,U=vector(3,i,mfcoefs(mfEH(4*i+5/2),L,3)));
  my(c=Vec(qfrep([4,0,-2;0,27,0;-2,0,28],L))-Vec(qfrep([7,2,1;2,16,8;1,8,31],L)));
  my(B=vector(L,i,[0,0,0]),fund=0,imprim=0,tests=0);
  require([lift(Mod(4,27)^-13-1),lift(Mod(4,27)^-5-1),lift(Mod(4,27)^-9-1)]==[24,12,0],"specializations");
  forvec(v=[[0,2],[0,2],[0,2]],supporttest(v));
  forstep(n=7,L,12,
    my([D,f]=coredisc(-n,1),d=-D);
    my([x,y,z]=vector(3,i,U[i][n+1]*n^(13-2*i)));
    require(denominator([x,y,z])%3 && Mod(z-c[n],27)==0,"theta sign");
    my(v=[y,(y-c[n])/3,(c[n]+7*x-8*y)/18]);
    require(denominator(v)%3,"divided combination");
    B[n]=lift(Mod(v,3));
    if(f==1,
      fund++;
      my(e=groupbasis(n),a=[vecsum(e),e[2]+2*e[3],e[3]]%3);
      my(h=qfbclassno(-n),raw=(c[n]+n^7*(7*U[1][n+1]-16*h))/9);
      require(Mod(y-2*h,27)==0 && Mod(raw-2*a[3],3)==0,"unbalanced combination");
      require(B[n]==shiftjet(a,2*ell(n)),"balanced digits");
      if(a[1]==0 && a[2]==0,
        require(Mod(raw+sum(j=1,n\9,kronecker(j,n)),3)==0,"endpoint sign")
      );
      if(n==7 || n==31 || n==211 || n==379 || n==907 || n==4027,print([n,a,B[n],lift(Mod(raw,3))])),
      imprim++;
      require(B[n]==squarejet(d,f,B[d]),"square factors")
    )
  );
  forprime(p=5,sqrtint(L\7),
    forstep(n=7,L\(p*p),12,
      my(b=B[n],r=B[n*p*p]+kronecker(-n,p)*b);
      if(n%(p*p)==0,r+=p*B[n\(p*p)]);
      require(r%3==(shiftjet(b,ell(p))+p*shiftjet(b,-ell(p)))%3,"Hecke action");
      tests++
    )
  );
  require(B[43][1]!=0 && B[43*49]==[0,0,B[43][1]],"imprimitive false positive");
  my(s=0);
  forprime(p=5,100,if(p%9!=1 && p%9!=8,s+=if(p%3==2,1/(p^2*(p+1)),1/(2*p*(p+1))+1/(p^4*(p+1)))));
  require(9/16*(s+(1/95+1/97)/12)<1/80,"unsieved threshold");
  require([fund,imprim,tests]==[335,30,30],"modular coverage");
  require(B[31][1]==0 && B[31][2]!=0 && B[31][3]!=0,"false positive off the marks");
  print("modular through ",L,": ",fund," fundamental, ",imprim," imprimitive, ",tests," Hecke tests")
};

example(n,expected) = {
  require(n%12==7 && issquarefree(n),"progression");
  my(K=bnfinit(x^2+n,1),h=K.no,V=layer(n));
  require(K.disc==-n && bnfcertify(K)==1 && V[1]==prod(i=1,#K.cyc,gcd(3,K.cyc[i])),"base certification");
  require(V==expected,"unexpected layer profile");
  my([H,Y2,Y3]=V,S=vector(3,i,sum(j=1,2^(i-1)*n\9,kronecker(j,n))));
  my(e=groupbasis(n),l=[0,1,0,2,2,0,1,0],g=vector(3));
  for(i=1,3,g[1+l[(2^(i-1)*n)%9]]=2*(h-S[i]));
  require(e==g && vecsum(S)==2*h,"three interval sums");
  my(hit=(H+Y2+Y3==9),loss=Y2*(H>=9)+Y3*(H==3)/3);
  require(hit==(S%3==[1,1,1] || S%3==[2,2,2]),"diagonal");
  require(Y2-loss==6*hit*(H==3) && loss==Y2*(S[1]%3==0),"loss");
  my(Z=(2*Y2+(H-1)*(H-3))/12);
  require((Y2/6+(H-1)*(H-3)/48)*(S[1]%3!=0)==hit,"both types");
  require(Z*(S[1]%3!=0)==(H-1)/2*hit,"zero pairs");
  require(((Y2+Y3)==6)==(hit && H==3),"singleton");
  if(n==907,require(Y2==6 && !hit && Y3==18 && S[1]%3==0,"false positive from Y2"));
  print([n,V,S,Z])
};

\\ Masses in 432nds. Each row gives H, G, multiplicity, s, d, k_0.
\\ In each model the mass at H=1 is implicit. J' is immaterial.
model(cyclic,deep,high,expected) = {
  my(rows=concat([[3,1,120-cyclic*2/3,0,0,0],[3,3,60-cyclic/3,0,0,0],
                  [3,1,cyclic*2/3,1,deep,1],[3,3,cyclic/3,1,deep,0]],high));
  my(tot=[243,243,243,243,243,0,0,0,0,0,0,0]);
  for(i=1,#rows,
    my([H,G,m,s,d,k0]=rows[i],k=(3^s-1)/2,Y2=2*H*k,Y3=H*3^s*(3^d-1));
    require(k0<=k && k-k0<=(G-1)/2 && k0<=(H-G)/2,"kernel flags");
    tot+=m*[H,H^2,G,G^2,H*G,H*k0,H*(k-k0),Y2,Y3,(H-3)*Y2,(H+Y2+Y3==9),Y2*(H>=9)+Y3*(H==3)/3]
  );
  require(tot/432==concat([2,6,4/3,22/9,10/3,1/3,1/6,1],expected),"boundary moments")
};

run() = {
  my(data=[[7,[1,0,0]],[31,[3,0,0]],[211,[3,6,0]],[379,[3,6,0]],[907,[3,6,18]],
           [1399,[3,6,0]],[4027,[9,0,0]],[6583,[9,18,0]],[19651,[9,18,54]]]);
  for(i=1,#data,example(data[i][1],data[i][2]));
  model(45,1,[[9,3,6,1,0,1],[9,3,2,1,0,0],[9,9,1,1,0,0]],[15/8,9/4,0,1]);
  model(0,0,[[9,3,5,2,0,3],[9,3,1,1,0,1],[9,3,2,1,0,0],[9,9,1,1,0,0]],[0,6,0,1]);
  model(72,0,[[9,3,8,0,0,0],[9,9,1,0,0,0]],[0,0,3/16,0]);
  modular();
  print("passed nine first layers and three formal distributions")
};
iferr(run(),err,print(err);quit(1));
quit(0);
