\\ Rebuild the three finite sets. No modular degrees or ranks are input.
\\ From this directory use gp -fq -s 256M watkins_split_descent.gp < /dev/null
req(b,s)=if(!b,error(s));
unique(v)={req(#v==1,"unique prime");v[1]};
positive(K,a)=if(nfeltnorm(K,a)>0,a,-a);
localtest(E,f,bad)={
  my(K=bnfinit(f,1), d=#bad+1, B=vector(d), primes=vector(d-1), rows=matrix(d,d), sel);
  req(K.disc<0 && K.no==1 && bnfcertify(K),"cubic field");
  B[1]=positive(K,K.fu[1]);
  req(nfeltnorm(K,B[1])==1 && abs(bnfisunit(K,B[1])[1])==1,"fundamental unit");
  my(C=unique(select(P->idealval(K,x,P)==0,idealprimedec(K,2))));
  req(C.f==1 && C.e==1,"connected");
  for(j=1,d-1,
    my(p=bad[j], P=unique(select(z->z.f==1 && nfmodpr(K,deriv(f),z)!=0,idealprimedec(K,p))));
    primes[j]=P;
    my(J=idealdiv(K,p,P),g=bnfisprincipal(K,J,3)[2]);
    B[j+1]=positive(K,nfbasistoalg(K,g));
    req(idealhnf(K,B[j+1])==idealhnf(K,J) && nfeltnorm(K,B[j+1])==p^2,"generator"));
  for(i=1,d,
    rows[1,i]=idealval(K,B[i]-1,C)<2;
    for(j=1,d-1,
      my(p=bad[j], e=valuation(E.disc,p), ns=ellap(E,p)==-1, col=i==j+1);
      req(idealval(K,B[i],primes[j])==0,"unit");
      rows[j+1,i]=if(ns && e%4==0,col,(1-issquare(nfmodpr(K,B[i],primes[j])) + ns*col)%2)));
  sel=d-matrank(Mod(rows,2));
  req(sel==#ell2cover(E),"Selmer check");
  if(ellglobalred(E)[1]==17671,
    req(E.disc==-431*41^2 && bad==[41] && ellap(E,41)==1,"41 data");
    req(rows==if(E[4]==8,[1,1;0,1],[1,0;1,0]),"41 rows"));
  if(ellglobalred(E)[1]==26291,req(ellap(E,61)==-1 && rows==[1,0;1,0],"61 rows"));
  print([ellglobalred(E)[1],E[1..5],Vec(bad),vector(#bad,j,ellap(E,bad[j])),rows,sel]);
  if(ellglobalred(E)[1]==17671 || ellglobalred(E)[1]==26291,print("basis ",B));
  sel
};
seen=Map(); parts=Map(); counts=matrix(2,7); n3=0; shared=List(); dist=vector(4);
check(E,i)={
  my(N=ellglobalred(E)[1],pol,K,t=0,r=0,B=0,k=0,bad=List(),key,h,old,base,D,sel=-1);
  if(N%2==0 || !issquarefree(N) || N>if(i==1,400000,1500000),return());
  if(i==2 && N%431,return());
  pol=x^3+E.b2*x^2+8*E.b4*x+16*E.b6;
  if(!polisirreducible(pol) || issquare(poldisc(pol)),return());
  D=nfdisc(pol);
  if(D%2==0,return());
  my(fa=factor(N)[,1]);
  for(j=1,#fa,
    my(p=fa[j],n=valuation(E.disc,p));
    if(n%2,k++;next);
    if(issquare(Mod(E.disc/p^n,p)),r++,t++;B+=1+valuation(n,2));
    listput(bad,p));
  if(i==1 && t==0 && r==0 && N<=20000,i=3);
  if(i==1 && (t==0 || (t==1 && N>60000)),return());
  key=concat([N],vector(8,j,ellap(E,prime(j+10))));
  if(mapisdefined(parts,[i,key]),
    req(mapget(seen,key)[2]==E[1..5],"within-part trace collision");return());
  mapput(parts,[i,key],1);
  if(mapisdefined(seen,key),
    my(prev=mapget(seen,key));
    req(prev[2]==E[1..5],"cross-part trace collision");
    listput(shared,[prev[1],i,N,E[1..5]]),mapput(seen,key,[i,E[1..5]]));
  if(i==3,n3++;return());
  K=bnfinit(polredbest(pol),1);
  req(bnfcertify(K) && K.disc==D && (i!=2 || D==-431),"field");
  req(ellap(E,2)%2 && #select(p->#idealprimedec(K,p)==3,Vec(bad))==r,"split count");
  h=#select(z->z%2==0,K.cyc);
  base=B+k-1-t-h;old=base>=2*r;
  req(old || r,"missing scalar prime");
  if(r,
    sel=localtest(E,pol,Vec(bad));
    req(sel<=1+h+t+r,"bound");
    if(!old,dist[1+sel]++));
  counts[i,]+=[1,r>0,old,base>=r,old || sel<=B+k+(D>0),base>=0,h==0];
};
{
print(version());
forvec(a=[[0,1],[-1,1],[0,1],[-40,40],[-60,60]],
  my(E=ellinit(a));if(#E && E.disc,check(ellminimalmodel(E),1)));
my(K=nfinit(x^3-x-8));
for(b=0,40,for(c=-40,40,
  if(gcd(b,c)!=1 || (!b && c<0),next);
  my(f=minpoly(nfbasistoalg(K,[0,b,c]~)),E=ellinit([0,polcoef(f,2),0,polcoef(f,1),polcoef(f,0)]));
  check(ellminimalmodel(ellinit(elltwist(E,ellminimaltwist(E,1)))),2)));
print("counts ",counts,"  part 3 ",n3,"  distinct ",#Vec(seen));
print("overlaps ",vecsort(Vec(shared)));
print("residual 27 by Selmer dimension ",dist);
req(counts==[161,2,160,161,161,161,138;67,27,41,44,64,67,67] && n3==288 && #Vec(seen)==513,"counts");
req(dist==[9,12,6,0] && vecsort(apply(z->z[3],Vec(shared)))==[431,431,5603],"overlap or distribution");
my(E=ellinit([1,0,0,358,-26101]));
req(ellglobalred(E)[1]==26291 && E.disc==-431^3*61^2,"control");
req(localtest(E,x^3+E.b2*x^2+8*E.b4*x+16*E.b6,[61])==1,"nonsplit");
}
