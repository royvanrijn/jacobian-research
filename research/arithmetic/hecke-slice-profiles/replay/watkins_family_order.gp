\\ Controls for (R), (Z), (T) and the conormal rows in HECKE_WATKINS_WILD_TWO.md.
\\ Formal identities over Q(q,r,z,w,l), then integral first jets of toy sections.
entries(A) = [A[1,1], A[1,2], A[2,1], A[2,2]];

relations(X,Y,Z,q,r) = {
  my(U=matid(2));
  concat([[matdet(X)+q, matdet(Y), trace(X*Y)-2*r, matdet(Z)],
          entries(Y*Z-2*Z), entries(Z*Y), entries(Z*X-4*Y),
          entries(X*Z-r*Z-4*(2*U-Y)), entries(q*Z-4*Y*(X-r*U))])
};

jac(v,vars) = matrix(#v,#vars,i,j,deriv(v[i],vars[j]));

transition() = {
  my(g=[1,0;w,1], t=4*l/z, B=z*(q+(r-t)*t)/8);
  my(X=g*[r-t,B;8/z,t]/g, Y=g*[2,l;0,0]/g, Z=g*[0,z;0,0]/g);
  if(relations(X,Y,Z,q,r)!=vector(24),error("chart relations"));
  if(relations(X,Y,2*Z,q,r)==vector(24),error("bad scaling accepted"));
  \\ Pull back the complete intersection volume with q fixed. Compare
  \\ complementary minors at arbitrary w without dividing by the pivot.
  my(A=[x,b;c,r-x], D=[y,d;p,2-y], eqs=[matdet(A)+q,matdet(D),trace(A*D)-2*r]);
  my(pivot=matdet(jac(eqs,[b,y,x])));
  pivot=substvec(pivot,[x,b,c,y,d,p],[X[1,1],X[1,2],X[2,1],Y[1,1],Y[1,2],Y[2,1]]);
  my(minor=matdet(jac([X[2,1],Y[1,2],Y[2,1]],[z,l,w])));
  if(pivot==0 || (2*z*minor)^2!=pivot^2,error("residue transition"));
  print("chart relations and top form ratio 4/z^2 up to sign, bad scaling rejected")
};

section(j,Q,R0,slope) = {
  my(R=R0+slope*(q-Q), X=[x,b;c,R-x], Y=[y,d;p,2-y], Z=[s,z;v,-s]);
  my(vars=[q,x,b,c,y,d,p,s,z,v], vals=[Q,R0,Q/2^j,2^j,2,0,0,0,8/2^j,0]);
  my(eqs=relations(X,Y,Z,q,R));
  if(substvec(eqs,vars,vals)!=vector(24),error("section"));
  my(A=substvec(jac(eqs,vars),vars,vals), sn=vecsort(matsnf(A)));
  sn=select(t->t!=0,sn);
  if(#sn!=6 || vecsort(apply(t->valuation(t,2),sn))!=[0,1,1,1,1,1],error("Smith factors"));
  \\ Independently differentiate the chart and its conjugation orbit.
  my(g=matid(2)+[h,i;k,0]/2, u=Q+2^j*n);
  X=g*[R0+slope*2^j*n,u/2^j;2^j,0]/g;
  Y=g*[2,0;0,0]/g; Z=g*[0,8/2^j;0,0]/g;
  my(coords=[u,X[1,1],X[1,2],X[2,1],Y[1,1],Y[1,2],Y[2,1],Z[1,1],Z[1,2],Z[2,1]]);
  my(W=-Z[1,1]/Z[1,2], chart=[u,Z[1,2],W,Y[1,2]], params=[n,h,k,i]);
  my(B=substvec(jac(coords,params),params,vector(4)));
  if(denominator(B)!=1 || A*B!=matrix(24,4) || matrank(Mod(B,2))!=4,error("saturation"));
  my(det=matdet(substvec(jac(chart,params),params,vector(4))));
  if(valuation(det/(2*vals[9]),2)!=j-3,error("top form on section"))
};

run() = {
  transition();
  my(count=0);
  for(j=1,2,for(a=0,2,for(r0=0,1,for(s0=0,1,
    section(j,2^(j+1)*a,4*r0,1+2*s0);
    count++
  ))));
  print(count," section jets, Smith valuations 0,1,1,1,1,1 and saturated volume valuation j-3")
};
run()
