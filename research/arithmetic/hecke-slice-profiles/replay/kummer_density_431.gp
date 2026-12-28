\\ Run from the repository root with gp -qf -s 128M on this file.
read("research/arithmetic/hecke-slice-profiles/replay/kummer_infinite_431.gp");
{
overlap(l)=
  my(nn,ma,mb,rx,rv,ss,xx,vv,w,sign,op,primary,entries=List(),counts,labels,ww);
  if(gcd(l,6*634*431*530029)>1,return([]));
  nn=traces(l); ma=[l+1-nn[1],l+1+nn[1]]; mb=[l+1-nn[2],l+1+nn[2]];
  if(#select(isprime,concat(ma,mb)),return([]));
  rx=Mod(1,l)*descend(R); rv=Mod(1,l)*descend(S);
  if(poldegree(numerator(rx),s)!=18 || poldegree(numerator(rv),s)!=18,return([]));
  \\ No direction pole, and all nonzero ratio parameters give smooth cubics.
  for(i=1,2,
    my(den=denominator([rx,rv][i]));
    check(!#polrootsmod(den/s^valuation(den,s),l),"no crossing"));
  if(#polrootsmod((27*(e-b*x^2)^2+4*c^3+4*x^4*a^3)^2-64*c^3*x^4*a^3,l),return([]));
  for(j=1,(l-1)/2,
    ss=Mod(j,l); xx=subst(rx,s,ss); vv=subst(rv,s,ss); w=F(xx);
    check(G(vv)==w/ss^6,"translated direction");
    if(!w,next);
    sign=if(issquare(w),1,2);
    op=[ellorder(ellinit([a*w^2,b*w^3]),[w*xx,w^2],ma[sign]),ellorder(ellinit([c*w^2,e*w^3]),[w*vv,w^2/ss^3],mb[sign])];
    listput(entries,concat(sign,op)));
  counts=vector(2,i,#select(k->k[1]==i,Vec(entries)));
  primary=vector(2,i,factor(prod(j=1,2,[ma,mb][i][j]))[,1]);
  \\ Count abscissa parameters with prime-to-r order on a minimizing row.
  labels=vector(2,i,vector(#primary[i],j,
    ww=primary[i][j];
    #select(k->k[i+1]%ww && valuation([ma,mb][i][k[1]],ww)==
      valuation(gcd([ma,mb][i][1],[ma,mb][i][2]),ww),Vec(entries))));
  if(vecmin(concat(labels))==0,return([]));
  [#polrootsmod(F(x),l),ma,mb,counts,labels];
}
{
  expected=[
    [0,[189,159],[189,159],[54,32],[[14,32,54],[13,32,54]]],
    [1,[114,90],[98,106],[19,30],[[28,4,19,30],[27,30,19]]],
    [3,[312,304],[288,328],[71,78],[[5,78,78,71],[12,78,71]]]];
  for(i=1,3,
    l=[173,101,307][i];
    check(isprime(l) && overlap(l)==expected[i],"primary overlaps");
    print("No crossing at ",l,", witnesses ",expected[i][5]));
}
\\ Shifted coordinates X=x-c and q=(u+r)/634. No twist choices needed.
check(ok,label)=if(!ok,error(label));
dup(B)=deriv(B,x)^2/(4*B)-polcoef(B,2,x)-2*x;
p=1315697; c=Mod(-19321,p)/2536; g=3*c; h=3*c^2-139; f=c^3-139*c-634;
J=x^2+g*x+h; A=x*J+f; P=x^3+h*x^2+g*f*x+f^2;
F(v)=subst(A,x,v);
H(v)=subst(P,x,v);
{
tors(B,n)=
  my(Q=B,D=dup(B),vv=[],v);
  for(j=2,n,
    Q=numerator(subst(Q,x,D)); v=Vec(polrootsmod(Q,p));
    check(#v==6*4^(j-2) && poldegree(Q)==2*#v,"division roots");
    vv=concat(vv,v));
  check(#Set(vv)==#vv,"distinct orders");
  Set(vv);
}
{
third(U,V)=
  my(m=(V[2]-U[2])/(V[1]-U[1]),d=V[2]-m*V[1],
     z=(r*g-(3*d+h)*m^2)/(m^3-r)-V[1]-U[1]);
  check(H(m*z+d)==r*F(z),"chord on ratio cubic");
  [z,m*z+d];
}
pair(i)=[roots[i],mates[i]];
{
  check(isprime(p) && f*634*poldisc(A)*poldisc(P)!=0,"good prime");
  roots=polrootsmod(A,p); mates=apply(t->f/t,roots);
  check(#roots==3 && apply(H,mates)==[0,0,0]~,"matching");
  ee=tors(A,4); aa=tors(P,3); e4=tors(A,2); a4=tors(P,2);
  check(#ee==126 && #aa==30 && !setsearch(aa,Mod(0,p)),"full lists");
  n=0;
  for(i=1,#ee,
    s=ee[i];
    check(!s || !setsearch(aa,f/s),"origin correspondence");
    for(j=1,#aa,
      q=aa[j]; den=s*q-f;
      if(!den,next);
      w=(q+subst(J,x,s))/den;
      if(setsearch(aa,f*w),
        n++;
        check(setsearch(e4,s) && setsearch(a4,q),"only order four");
        r=H(q)/F(s);
        check(polresultant(deriv(A,x),polresultant(deriv(subst(P,x,y),y),subst(P,x,y)-r*A,y),x)!=0,"smooth pencil");
        out=third(third(pair(2),pair(3)),third(pair(1),[s,q]));
        check(F(out[1]) && !setsearch(ee,out[1]) && !setsearch(aa,out[2]),"translation exits"))));
  check(n==12,"exceptional pairs");
  print("126 by 30, no boundary match, 12 order-four pairs, all exit.");
  E0=ellinit([1,-1,1,-9,-8]); A0=ellinit([1,1,1,-7139512,-280704426840]);
  check(ellap(E0,2)==-1 && ellap(A0,2)==-1,"traces at two");
  check(ellap(E0,5)==-3 && ellap(A0,19)==3,"small traces");
  for(i=1,2,
    l=[7,13][i];
    check(kronecker(-11,l)==-1 && kronecker(-67,l)==-1,"irreducibility"));
  check(kronecker(-7,3)==-1 && kronecker(-7,5)==-1,"small levels");
  check(gcd(4997*4727,61*8689*8608*60*64*8772)==1 && gcd(4757*4967,61*8689*173760*4*62*60*8690*8688)==1,"template moduli");
  check(gcd(61*8689,8608*173760*60*64*8772*4*62*8690*8688)==1,"old exponents");
  check((8689^2-1)%61 && (61^2-1)%8689,"inertia powers");
}
\\ On the conic XW=1 use [a:1/a:1], on the secant use [v:1:0].
label(a)=1+(1-kronecker(lift((a-bb[1])*(a-bb[2])),l))/2+(1-kronecker(lift((a-bb[1])*(a-bb[3])),l));
{
  l=307; cc=Mod(-19321,l)/2536; ff=cc^3-139*cc-634;
  bb=apply(t->t-cc,polrootsmod(x^3-139*x-634,l));
  check(isprime(l) && #bb==3 && ff && gcd(l-1,13)==1,"split conic");
  mat=matrix(4,4);
  for(i=1,l-1,
    a=Mod(i,l); u=a;
    for(k=1,2,for(j=1,3,
      v=ff/bb[j]; b=-v/a;
      check(matdet([a,1/a,1;b,1/b,1;v,1,0])==0,"residual");
      w=-a*u;
      check(matdet([a,1/a,1;u,1/u,1;w,1,0])==0,"conic chord");
      u=-w/b));
    check(u==a^13/ff^4,"conic power");
    if(prod(j=1,3,(u-bb[j])*(a-bb[j])),mat[label(a),label(u)]++));
  check(mat==[24,17,17,16;18,18,19,21;17,22,16,19;15,17,24,20],"label counts");
  print("Conic transitions at 307: ",mat);
  print("Density-one finite checks passed.");
}
