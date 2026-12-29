\\ Finite sign and sharpness checks for HECKE_THREE_PRIMARY_PENCILS.md.
require(ok,msg) = if(!ok,error(msg));

\\ D^y Pi acting on columns indexed 0,1,2.
lift_matrix(a,b,e,z) = matrix(3,3,i,j,if((i-1-e*(j-1)-a)%3,0,z^((i-1)*b)));

check_product() = {
  my(z=Mod(x,x^2+x+1),count=0);
  forvec(v=[[0,2],[0,2],[0,1],[0,1],[0,2],[0,2],[0,1],[0,1]],
    my([a,b,i,j,c,d,k,m]=v,e=(-1)^i,o=(-1)^j,f=(-1)^k);
    my(Q=lift_matrix(a,b,e,z),T=lift_matrix(c,d,f,z^o));
    my(U=lift_matrix(a+e*c,b+e*o*d,e*f,z));
    require(matdet(Q)==e && Q*T==z^(-a*e*o*d)*U,"twisted multiplier");
    count++
  );
  require(count==1296,"all ordered pairs")
};

check_sign() = {
  my(P=[-1,-1,1;1,0,0;0,1,0],Z=[0,0,-1;0,-1,0;-1,0,1]/P,W=[0,-1,0;-1,0,1;0,1,-1]/P);
  require(matdet(P)==1 && matdet(x*Z+W)==x^3+x+1,"cubic pencil");
  require([trace(Z),trace(W),trace(Z^2),trace(W^2),trace(Z*W)]==[0,0,0,0,0],"cone");
  require(-trace(Z^2*W^2)==2 && -matdet(Z*W-W*Z)==1,"norm and trace");
  my(w=Mod(x,x^2+31),r=[2,-1-w,-1+w],B=matrix(3,3,i,j,r[i]^(j-1)));
  for(i=1,3,require(lift(r[i]^3+r[i]-1)*Mod(1,9)==0,"root mod nine"));
  require(lift(matdet(B)+w)*Mod(1,9)==0,"orientation");
  my(T=(B~)^-1*P*B^-1);
  require(lift(w^3*T[1,2]*T[2,3]*T[3,1]-(1+w)/2)*Mod(1,9)==0,"forward product");
  require(lift(T[1,2]/T[3,1]-2)*Mod(1,9)==0,"fixed letter");
  my(z=Mod(x,x^3+x-1));
  require(lift(-z-1/(3*z^2+1)-2*z^2)*Mod(1,4)==0,"Frobenius at two");
  require(-1/Mod(2,9)==4 && (2*1-(-1))%3==0 && (2*1-1)%3!=0,"reciprocity sign")
};

check_masses() = {
  my(rows=[1,1,210,32,1;3,1,96,24,0;3,3,48,12,0;9,3,8,0,0;9,9,1,0,0]);
  for(i=1,3,
    my(mu=[1/2,1/3,1/6][i],W=0,V=0,E=0,Q=0,Q1=0,bad=0,N=0);
    for(j=1,5,
      my(H=rows[j,1],G=rows[j,2],m=(H-1)/2,w=[m,(H-G)/2,(G-1)/2][i]);
      for(k=1,3,
        my(mass=rows[j,2+k]/432,J=3^(k-1));
        W+=mass*w;V+=mass*m*w;E+=mass*w*(J-1)/2;
        if(H==3 && w,
          my(zero=mass*(J==1)/2);
          N+=H*zero;Q+=mass-zero;Q1+=(J==1)*(mass-zero);bad+=mass*(J==1)
        )
      )
    );
    require([W,V,E,N,Q,Q1]==mu*[1,3/2,1/6,1,1/2,1/3],"row moments");
    require(Q1/Q==2/3 && bad/(Q+N/3)==4/5 && (bad+V-Q-N/3)/V==8/9,"thresholds")
  )
};

run() = {
  check_product();check_sign();check_masses();
  print("passed: 1296 twisted products, oriented integral pencil at -31, three boundary rows")
};
iferr(run(),err,print(err);quit(1));
quit(0);
