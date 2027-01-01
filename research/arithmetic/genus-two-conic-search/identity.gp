\\ Verify the branch identity symbolically in Q(a,b)[y]/(y^2-SEaff).
\\ Run via gp -q identity.gp from the generated models directory.
default(parisizemax,1000000000);
\r cplib.gp
\r modellib.gp
test(ident) = {
  read(Str("out/model_",ident,"_raw.gp"));
  read(Str("out/model_",ident,"_red.gp"));
  my(g=vector(3,i,aff(f[i])), w=wsym(f), D=gmul(w,w), T, h, V, k, ratio);
  if(D==[0,0] || matdet(M)==0,error("zero determinant"));
  h=vector(3,i,sum(j=1,3,M[i,j]*g[j]));
  V=matrix(3,7,i,j,[1,0]);
  for(i=1,3, for(j=2,7,V[i,j]=gmul(V[i,j-1],h[i])));
  T=sum(t=1,28, c[t]*gmul(gmul(V[1,1+MON6[t][1]],V[2,1+MON6[t][2]]),V[3,1+MON6[t][3]]));
  k=if(D[1]==0,2,1);
  ratio=simplify(T[k]/D[k]);
  if(!isrational(ratio) || ratio<=0 || !issquare(ratio) || T!=ratio*D, error("identity failed for ",ident));
  print(ident," ",ratio);
}
isrational(u)=type(u)=="t_INT" || type(u)=="t_FRAC";
{my(L=readstr(getenv("IDENTS"))); for(ii=1,#L, test(L[ii]))}
\q
