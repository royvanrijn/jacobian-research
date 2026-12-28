\\ Exact checks for ABELIAN_THREEFOLD_UNMARKED_UNIFORMITY.md.
\\ The first three points are sent to infinity, zero and one.
bracket(P,Q) = P[1]*Q[2]-P[2]*Q[1];
coordinate(P,i) = bracket(P[i],P[2])*bracket(P[3],P[1]) / (bracket(P[i],P[1])*bracket(P[3],P[2]));

\\ Differentiate the relabelling followed by renormalization, moving
\\ one free coordinate at a time. Use the actual cross ratios throughout.
differential(P,s) = {
  my(d=#P-3,Q=concat([[1,0],[0,1],[1,1]],vector(d,i,[coordinate(P,i+3),1])));
  my(D=matrix(d,d),R);
  for(j=1,d,
    R=Q;
    R[j+3][1] += x + O(x^2);
    R=vector(#P,i,R[s[i]]);
    for(i=1,d,
      my(u=coordinate(R,i+3));
      if(polcoef(u,0,x)!=Q[i+3][1],error("configuration is not fixed"));
      D[i,j]=polcoef(u,1,x);
    );
  );
  D;
}

checktype(e,m) = {
  my(n=e*m,z=Mod(t,polcyclo(e,t)),P,s,D,r,f=8-n,count=0);
  \\ Long orbits with distinct radii, then zero and infinity as needed.
  P=vector(n,i,[(1+(i-1)\e)*z^((i-1)%e),1]);
  if(f>=1,P=concat(P,[[0,1]]));
  if(f==2,P=concat(P,[[1,0]]));
  for(k=1,e-1,
    if(gcd(e,k)>1,next);
    s=vector(8,i,if(i>n,i,1+e*((i-1)\e)+(i-1+k)%e));
    D=differential(P,s);
    r=vector(e,i,5-matrank(D-z^(k*(i-1))*matid(5)));
    if(vecsum(r)!=5 || r[1]!=m-1,error("fixed dimension",e,m,k,r));
    if(e==6 && r!=[0,1,1,1,1,1],error("six-cycle",k,r));
    if(e==7 && r!=[0,0,1,1,1,1,1],error("seven-cycle",k,r));
    if(e==8 && r!=[0,0,1,1,1,1,1,0],error("eight-cycle",k,r));
    if(k==1,print("order ",e,", long orbits ",m,", multiplicities ",r));
    count++;
  );
  count;
}

\\ Test a single unit edge on every stable split. Keep label 8 at
\\ infinity initially. Index 8 becomes finite after inversion at j.
checksplits() = {
  my(count=0);
  for(mask=0,127,
    my(A=vector(8,i,bittest(mask,i-1)),k=vecsum(A));
    if(k<2 || k>6,next);
    my(b=(k-1)-2*binomial(k,2)/7);
    if(b!=[5,8,9,8,5][k-1]/7 || b<binomial(k,2)/21,error("weight",k));
    for(j=1,7,
      my(B=if(A[j],vector(8,i,1-A[i]),A));
      for(i=1,7,for(l=i+1,8,
        if(i==j || l==j,next);
        my(w=A[i]*A[l]-A[i]*A[j]-A[l]*A[j]+A[j]);
        if(w!=B[i]*B[l],error("inversion",mask,j,i,l));
      ));
      count++;
    );
  );
  count;
}

\\ Repeat the differential computation on four- and six-flag components.
flagage(e,m,f) = {
  my(n=e*m,z=Mod(t,polcyclo(e,t)),P,s,D,r,ages=List());
  P=vector(n,i,[(1+(i-1)\e)*z^((i-1)%e),1]);
  if(f==2,P=concat(P,[[0,1]]));
  P=concat(P,[[1,0]]);
  for(k=1,e-1,
    if(gcd(e,k)>1,next);
    s=vector(#P,i,if(i>n,i,1+e*((i-1)\e)+(i-1+k)%e));
    D=differential(P,s);
    r=vector(e,i,#D-matrank(D-z^(i-1)*matid(#D)));
    if(vecsum(r)!=#D,error("missing character",e,m,f,k));
    listput(ages,sum(i=1,e,(i-1)*r[i])/e);
  );
  vecmin(Vec(ages));
}

\\ A split is the bit mask of its side away from 8. Compatible
\\ masks are disjoint or nested. Reorient after every permutation.
orient(a)=min(a,255-a);
moved(a,p)=sum(i=1,8,bittest(a,i-1)*2^(p[i]-1));
compatible(T,a) = {
  for(i=1,#T,
    my(b=T[i],c=bitand(b,a));
    if(a==b || (c && c!=a && c!=b),return(0));
  );
  1;
}

\\ Count even vertices with an odd child. Check also by summing
\\ the genera of the normalized double covers from their odd flags.
toric(T) = {
  my(S=concat(T,[127]),rank=0,genus=0);
  for(i=1,#S,
    my(a=S[i],odd=hammingweight(a)%2,leaves=a,flags=odd);
    for(j=1,i-1,
      my(b=S[j]);
      if(bitand(a,b)!=b,next);
      if(sum(k=j+1,i-1,bitand(b,S[k])==b && bitand(a,S[k])==S[k]),next);
      leaves-=b;
      flags+=hammingweight(b)%2;
    );
    flags+=hammingweight(leaves);
    if(flags%2,error("odd branch total",a,T));
    if(flags,genus+=flags/2-1;rank+=1-odd);
  );
  if(rank+genus!=3,error("rank",T));
  rank;
}

\\ For fixed triples compute the return orders on their labels.
blockorder(a,p) = {
  my(h=1);
  for(i=1,8,if(bittest(a,i-1),
    my(j=p[i],k=1);
    while(j!=i,j=p[j];k++);
    h=lcm(h,k);
  ));
  h;
}

checkmotion(T,p,edges,t,e,weights,tail,main) = {
  my(age=(#T-#permcycles(edges))/2,W=weights/e);
  if(t==0,
    my(A=apply(a->if(hammingweight(a)==3,a,255-a),T));
    if(#A>2 || vecmax(apply(a->abs(hammingweight(a)-3),A)),error("triples",T));
    if(#A==1,
      my(b=255-A[1],h=blockorder(b,p));
      if(h==1 && e>1,return(1));  \\ isolated moving triple
      if(h>1,
        my(f=sum(i=1,8,bittest(b,i-1)*(p[i]==i)));
        if(!((h==2 && f==1) || (h==4 && f==1) || (h==5 && f==0)),return(0));
        age+=main[h];
      ),
      if(bitand(A[1],A[2]),error("intersecting triples",T));
      if(edges[1]==2,age+=1/2,
        for(i=1,2,age+=tail[blockorder(A[i],p)]);
        age+=tail[blockorder(255-A[1]-A[2],p)];
      );
    );
  );
  if(age+14*W/15<1,error("unpaid",T,p,age,W));
  0;
}

checktrees() = {
  my(tail=[0,flagage(2,1,2),flagage(3,1,1)]);
  my(main=[0,flagage(2,2,2),0,flagage(4,1,2),flagage(5,1,1)]);
  if(tail!=[0,1/2,1/3] || main!=[0,1,0,3/2,6/5],error("ages",tail,main));
  my(reps=[[]],shapes=vector(4),labelled=vector(4),aut=vector(4),tails=0);
  for(n=1,5,
    my(candidates=Map(),nextreps=List());
    for(i=1,#reps,for(a=1,126,
      if(hammingweight(a)>=2 && compatible(reps[i],a),
        mapput(candidates,setunion(reps[i],[a]),1);
      );
    ));
    for(k=1,#candidates,
      my(T=Vec(candidates)[k]);
      if(!mapget(candidates,T),next);
      listput(nextreps,T);
      my(t=toric(T),weights=sum(i=1,n,[5,8,9,8,5][hammingweight(T[i])-1]/7));
      my(stab=0);
      forperm(8,p,
        my(U=vector(n,i,orient(moved(T[i],p))),V=Set(U));
        if(mapisdefined(candidates,V),mapput(candidates,V,0));
        if(V!=T,next);
        stab++;
        my(e=permorder(p),edges=Vecsmall(vector(n,i,setsearch(T,U[i]))));
        if(e>15,error("order",p));
        if(t==0 || t==3,tails+=checkmotion(T,p,edges,t,e,weights,tail,main));
      );
      shapes[t+1]++;
      labelled[t+1]+=8!/stab;
      aut[t+1]+=stab;
    );
    reps=Vec(nextreps);
  );
  if(shapes!=[2,8,11,10] || labelled!=[336,3591,14280,21000] ||
     aut!=[864,3288,724,736] || tails!=5,error("tree or action coverage"));
  print("ranks 0..3: shapes ",shapes,", labelled ",labelled,", stabilizers ",aut);
  print("moving triple actions ",tails);
}

\\ Test both signs. The signed pairs force x and y into the
\\ subgroup generated by the proposed spectrum, here in twelfths.
checktails() = {
  my(allowed=Map());
  for(a=0,11,for(b=0,11,
    my(v=[a,-a,a+b,-a-b,a-b,-a+b]);
    mapput(allowed,vecsort(apply(j->j%12,v)),1);
  ));
  forstep(s=0,6,6,
    for(h=2,6,
      if(12%h,next);
      my(v=[s,s,s,s,(s+12/h)%12,(s-12/h)%12]);
      if(mapisdefined(allowed,vecsort(v))!=(h==2),error("tail",s,h));
    );
  );
  print("PASS signed tail exclusions and order-two controls");
}

runchecks() = {
  checktails();
  checktrees();
  my(types=[[2,3],[2,4],[3,2],[4,2],[6,1],[7,1],[8,1]]);
  my(n=sum(i=1,#types,checktype(types[i][1],types[i][2])),c=checksplits());
  if(n!=18 || c!=119*7,error("coverage",n,c));
  print("PASS ",n," generators and ",c," split/inversion cases");
}

iferr(runchecks(),err,print(err);quit(1));
