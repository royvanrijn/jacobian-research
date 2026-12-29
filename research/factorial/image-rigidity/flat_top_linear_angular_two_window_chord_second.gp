\\ Second implementation of the exact part of the chord certificate for the top degrees 24 to 99
\\ (section "The chord between two consecutive orders" of FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md).
\\
\\ Written on 25 December 2026 by a separate agent during the internal second reading of that section. That agent
\\ did not read flat_top_linear_angular_two_window.gp or its output. This is a second implementation inside the
\\ project. It is not an independent replay and not an external review.
\\
\\ What it computes, in exact arithmetic:
\\   A. the closed-walk formula of the proof of the lemma on the traces, symbolically in j, m and D;
\\   B. the traces of W_m^k for D = 24..99 and k <= 16 by products of the tridiagonal matrix with unit vectors,
\\      the interpolating polynomials at the orders 20..21+k, and their agreement with A and with direct traces;
\\   C. the eight sums and the conditions (13), (14) for each D = 24..99;
\\   D. the sixteen sums and the two margins of the proposal;
\\   E. exp(14/93) < 50/43 and the condition on the radius.
\\ It prints the truth value 1 for a statement that holds.
\\
\\ Run:  gp -q -s 2000000000 flat_top_linear_angular_two_window_chord_second.gp
\\ Recorded output: flat_top_linear_angular_two_window_chord_second.txt (PARI/GP 2.15.4).
\\ Changes from the script as it ran in the second reading: this header, and the removal of a block that wrote
\\ the sums to a scratch file for the floating-point scripts, which are not retained. The time lines of the
\\ output differ from run to run.
vj='j; vm='m; vD='D;   \\ priority j > m > D
KK=16;
T00=getabstime();

\\ ---------- A. walk formula of the proof, symbolic in j, m, D ----------
dj(a)=2*('j+a)-2;
ej(a)=-('j+a)*('D*'m+3-'j-a);
pk=vector(KK);
{
  my(L=2*KK+3,c0=KK+2,u,w);
  u=vector(L); u[c0]=1;
  for(t=1,KK,
    w=vector(L);
    for(a=-t,t, w[c0+a]=u[c0+a]*dj(a)+u[c0+a-1]*ej(a)+u[c0+a+1]);
    u=w; pk[t]=u[c0]);
}
ptrunc(i,K)=
{
  my(L=i+K+3, o=i+K+2, u, w, res=vector(K));
  u=vector(L); u[o-i]=1;
  for(t=1,K,
    w=vector(L);
    for(b=max(-i-t,-i-K),min(0,-i+t),
      w[o+b]=u[o+b]*(2*('m+b)-2) + u[o+b-1]*(-('m+b)*('D*'m+3-'m-b)) + if(b+1<=0,u[o+b+1],0));
    u=w; res[t]=u[o-i]);
  res
}
PT=vector(KK\2+1,i,ptrunc(i-1,KK));   \\ PT[i+1][k]
cki(k,i)=subst(pk[k],'j,'m-i)-PT[i+1][k];
TF=vector(KK);
{
  my(okdeg=1,okzero=1,oke=1,totdeg=1);
  for(k=1,KK,
    my(F=sumformal(pk[k],'j), S1, S2=0, c);
    \\ total degree of p_k in (j,m) at most k: test by scaling
    my(pp=subst(subst(pk[k],'j,'j*'x),'m,'m*'x));
    if(poldegree(pp,'x)>k, totdeg=0);
    S1=subst(F,'j,'m)-subst(F,'j,-1);
    if(poldegree(S1,'m)>k+1 || subst(S1,'m,-1)!=0, okdeg=0);
    for(i=0,(k-1)\2,
      c=cki(k,i);
      if(poldegree(c,'m)>k, okdeg=0);
      if(c%(('m+1)*(('D-1)*'m+2))!=0, oke=0);
      for(mm=0,i-1, if(subst(c,'m,mm)!=0, okzero=0));
      S2+=c);
    \\ walks from m-i with i>=k/2 do not reach m+1: c must vanish identically
    for(i=(k-1)\2+1,KK\2, if(cki(k,i)!=0, oke=0));
    TF[k]=S1-S2);
  print("A: total degree of p_k(j,m) <= k: ",totdeg);
  print("A: first sum degree<=k+1 and zero at m=-1; c_{k,i} degree<=k: ",okdeg);
  print("A: c_{k,i} divisible by (m+1)((D-1)m+2), and c_{k,i}=0 for i>=k/2: ",oke);
  print("A: c_{k,i}(m)=0 at integers 0<=m<i (identically in D): ",okzero);
}
{
  my(ok=1,okq=1,ok0=1);
  for(k=1,KK,
    if(TF[k]%('m+1)!=0, ok=0);
    my(q=TF[k]/('m+1));
    if(poldegree(q,'m)>k, okq=0);
    if(subst(q,'m,0)!=(-2)^k, ok0=0));
  print("A: symbolic tr formula divisible by m+1 (generic D): ",ok,"; deg q_k<=k: ",okq,"; q_k(0)=(-2)^k: ",ok0);
  print("A: degrees in m of q_k: ",vector(KK,k,poldegree(TF[k]/('m+1),'m)));
  print("A: degrees in D of q_k: ",vector(KK,k,poldegree(TF[k]/('m+1),'D)));
  print("A: q_1 = ",TF[1]/('m+1),"   q_2 = ",TF[2]/('m+1));
}
print("time A: ",getabstime()-T00," ms");

\\ ---------- B. direct traces for D=24..99 ----------
trW(D,m,K)=
{
  my(tr=vector(K), L=2*K+3, v, w, c0=K+2, i, acc);
  for(j=0,m,
    v=vector(L); v[c0]=1;
    for(t=1,K,
      w=vector(L);
      for(a=-t,t,
        i=j+a;
        if(i<0||i>m, next);
        acc=(2*i-2)*v[c0+a];
        if(i+1<=m, acc+=v[c0+a+1]);
        if(i>=1, acc-= i*(D*m+3-i)*v[c0+a-1]);
        w[c0+a]=acc);
      v=w;
      tr[t]+=v[c0]));
  tr
}
Mset=concat(vector(45,i,i),[200,201,500]);
QK=vector(99);   \\ QK[D][k] = q_k as polynomial in m
{
  my(cnt=0,okval=1,okdeg=1,okdiv=1,okq=1,oksym=1,nchk=0,okl=1);
  for(D=24,99,
    my(TR=vector(#Mset,i,trW(D,Mset[i],KK)), qv=vector(KK));
    for(k=1,KK,
      my(X=vector(k+2,i,19+i), Y=vector(k+2,i,TR[19+i][k]), P, q);
      P=polinterpolate(X,Y,'m);
      cnt++;
      for(i=1,#Mset, nchk++; if(subst(P,'m,Mset[i])!=TR[i][k], okval=0; print("VALUE FAIL D=",D," k=",k," m=",Mset[i])));
      if(poldegree(P,'m)>k+1, okdeg=0);
      if(P%('m+1)!=0, okdiv=0);
      q=P/('m+1);
      if(poldegree(q,'m)>k, okq=0);
      if(P!=subst(TF[k],'D,D), oksym=0; print("SYMBOLIC MISMATCH D=",D," k=",k));
      qv[k]=q);
    \\ ell_1, ell_2 closed forms
    if(qv[1]!='m-2, okl=0);
    if(qv[2]!=2*('m-1)*('m-2)-D*'m^2, okl=0);
    QK[D]=qv);
  print("B: polynomials: ",cnt,"; values checked: ",nchk);
  print("B: interpolant (nodes m=20..21+k) equals direct trace at all m in 1..45,200,201,500: ",okval);
  print("B: degree<=k+1: ",okdeg,"; divisible by m+1: ",okdiv,"; deg q_k<=k: ",okq);
  print("B: equals the symbolic walk formula at this D: ",oksym);
  print("B: q_1=m-2 and q_2=2(m-1)(m-2)-D m^2 (ell_1, ell_2 of the lemma): ",okl);
}
print("time A+B: ",getabstime()-T00," ms");
\\ extra: symbolic formula against direct traces at other D (also non-integer) and small m
{
  my(ok=1,n=0);
  foreach([2,3,7,24,25,62,99,150,5/2,129/4,-3,0],D,
    foreach([1,2,3,4,5,6,7,8,9,17,33],mm,
      my(T=trW(D,mm,KK));
      for(k=1,KK, n++; if(T[k]!=subst(subst(TF[k],'D,D),'m,mm), ok=0; print("FAIL sym D=",D," m=",mm," k=",k)))));
  print("B: symbolic formula = direct trace at 12 values of D (incl. 5/2, 129/4, -3, 0) x 11 small orders: ",ok," (",n," values)");
}
{
  my(ok=1,n=0);
  foreach([24,25,40,62,63,99],D,
    foreach([1000,2000],mm,
      my(T=trW(D,mm,KK));
      for(k=1,KK, n++; if(T[k]!=subst(subst(TF[k],'D,D),'m,mm), ok=0; print("FAIL big D=",D," m=",mm," k=",k)))));
  print("B: symbolic formula = direct trace at D in {24,25,40,62,63,99}, m=1000,2000: ",ok," (",n," values)");
}
print("time ..: ",getabstime()-T00," ms");

\\ ---------- C. the certificate ----------
m0=200; rho=43/50; rhos=849/1000; R=1/rho; h=14/93;
upinvsqrt(D)=my(N=10^40, r=sqrtint(D*N^2)); N/r;
upsqrt16(D)=my(N=10^40); (sqrtint((16*D+1)*N^2)+1)/(4*N);
S0(y,N)=y^N/(1-y);
S1(y,N)=y^N*(N-(N-1)*y)/(1-y)^2;
S2(y,N)=y^N*(N^2-(2*N^2-2*N-1)*y+(N-1)^2*y^2)/(1-y)^3;
{
  \\ check closed forms against partial sums
  my(y=1/3,N=17,e0,e1,e2);
  e0=S0(y,N)-sum(k=N,400,y^k); e1=S1(y,N)-sum(k=N,400,k*y^k); e2=S2(y,N)-sum(k=N,400,k^2*y^k);
  print("C: closed forms of tails vs partial sums (errors): ",e0*1.," ",e1*1.," ",e2*1.);
}
mueta(D)=
{
  my(mu=vector(KK),eta=vector(KK),q,a);
  for(k=1,KK,
    q=QK[D][k];
    a=vector(k+1,jj,-polcoeff(q,k-(jj-1),'m)/(k*D^k));   \\ a[j+1]=a_{k,j}
    mu[k]=D*sum(jj=0,k,abs(a[jj+1])/m0^jj);
    eta[k]=D*sum(jj=1,k,jj*abs(a[jj+1])/m0^jj));
  [mu,eta]
}
\\ eight sums from head vectors and tail constants: mu_k=Cm*y^(k-2)/k, eta_k=Ce*y^(k-2), k>=17
\\ variant=1: 1/k<=1/17 in s1,s2 (upper bound); variant=2: 1/k kept, summed to k=600 plus remainder bound
sums8(mu,eta,Cm,Ce,y,variant)=
{
  my(s=vector(8),N=KK+1,t1,t2);
  s[1]=sum(k=1,KK,mu[k]); s[2]=sum(k=1,KK,mu[k]*R^k); s[3]=sum(k=1,KK,k^2*mu[k]);
  s[4]=sum(k=1,KK,k*mu[k]*R^k); s[5]=sum(k=1,KK,k*mu[k]/rhos^k); s[6]=sum(k=2,KK,k^2*mu[k]/rhos^k);
  s[7]=sum(k=1,KK,k^2*eta[k]); s[8]=sum(k=1,KK,k*eta[k]*R^k);
  if(variant==1,
    t1=Cm/17/y^2*S0(y,N); t2=Cm/17/y^2*S0(y*R,N),
    t1=Cm/y^2*(sum(k=N,600,y^k/k)+S0(y,601)/601);
    t2=Cm/y^2*(sum(k=N,600,(y*R)^k/k)+S0(y*R,601)/601));
  s[1]+=t1; s[2]+=t2;
  s[3]+=Cm/y^2*S1(y,N);
  s[4]+=Cm/y^2*S0(y*R,N);
  s[5]+=Cm/y^2*S0(y/rhos,N);
  s[6]+=Cm/y^2*S1(y/rhos,N);
  s[7]+=Ce/y^2*S2(y,N);
  s[8]+=Ce/y^2*S1(y*R,N);
  s
}
cert(D,s,sigin)=
{
  \\ returns [ok13, okkappa, margin, sigma, kappa, v1, v2, v3, inner]
  my(sig,kap,v1,v2,v3,inner,ok13);
  ok13=(rhos<=rho-(1+R)/(m0+1)) && (s[1]+s[2]<D*h) && (s[4]<D) && (s[5]<D);
  sig=if(sigin, sigin, s[3]/(D-s[4]));
  kap=(R^2-1)*sig/(2*h*rho);
  v1=((1-kap)/2-1/(m0+1))*(1-s[5]/D)/R^2;
  inner=s[6]-(1-2/(m0+1))*rho;
  v2=max(0,inner)/(D*rhos^3);
  v3=(s[7]+sig*s[8])/(2*rho*D);
  [ok13, (1-kap)/2>1/(m0+1), m0/(m0+1)*(v1-v2)-v3, sig, kap, v1, v2, v3, inner]
}
up6(x)=ceil(x*10^6)/10^6;
dn6(x)=floor(x*10^6)/10^6;
MU=vector(99); ETA=vector(99); MARG=vector(99); SS=vector(99); CC=vector(99);
{
  my(allok=1);
  for(D=24,99,
    my(me=mueta(D), ab, e1b, epb, f, Cm, Ce, s, c);
    MU[D]=me[1]; ETA[D]=me[2];
    ab=2/D+2*upinvsqrt(D); e1b=3/D+281/100*upinvsqrt(D); epb=2*upsqrt16(D)/D; f=(4*D+3)/(16*D+1);
    Cm=D*f*epb^2; Ce=D*e1b*ab+D*f*epb^2/17;
    if(!(epb<=ab && ab/rhos<1 && ab*R<1), allok=0; print("tail ratio fails at D=",D));
    s=sums8(me[1],me[2],Cm,Ce,ab,1);
    c=cert(D,s,0);
    SS[D]=s; CC[D]=c; MARG[D]=c[3];
    if(!(c[1] && c[2] && c[3]>0), allok=0; print("CERT FAILS at D=",D));
    if(D==24,
      printf("C: D=24  abar=%.9f  D f eps^2=%.9f  D e1 a + D f eps^2/17=%.9f\n",ab*1.,Cm*1.,Ce*1.);
      my(s2=sums8(me[1],me[2],Cm,Ce,ab,2));
      printf("C: D=24  s1,s2 with 1/k kept (not 1/17): %.12f %.12f ; with 1/17: %.12f %.12f\n",s2[1]*1.,s2[2]*1.,s[1]*1.,s[2]*1.));
  );
  print("C: certificate (13), (1-kappa)/2>1/201, (14) holds for every D=24..99: ",allok);
}
{
  foreach([24,25,26,62,63,99],D,
    my(s=SS[D],c=CC[D]);
    printf("C: D=%d s1..s8 = %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n",D,s[1]*1.,s[2]*1.,s[3]*1.,s[4]*1.,s[5]*1.,s[6]*1.,s[7]*1.,s[8]*1.);
    printf("C: D=%d sigma=%.7f kappa=%.7f v1=%.7f v2=%.7f v3=%.7f v1-v2=%.7f inner(s6-(1-2/201)rho)=%.6f margin=%.7f\n",D,c[4]*1.,c[5]*1.,c[6]*1.,c[7]*1.,c[8]*1.,(c[6]-c[7])*1.,c[9]*1.,c[3]*1.);
    printf("C: D=%d (s1+s2)/D=%.6f vs h=%.6f ; s4/D=%.6f s5/D=%.6f ; (1-kappa)/2=%.6f\n",D,(s[1]+s[2])/D*1.,h*1.,s[4]/D*1.,s[5]/D*1.,(1-c[5])/2*1.));
  my(mn=1,Dm=0,mono=1);
  for(D=25,99, if(MARG[D]<mn, mn=MARG[D]; Dm=D));
  for(D=24,98, if(MARG[D+1]<=MARG[D], mono=0; print("margin not increasing at D=",D)));
  printf("C: least margin over D=25..99: %.7f at D=%d ; margin at 24: %.7f\n",mn*1.,Dm,MARG[24]*1.);
  print("C: margin strictly increasing in D on 24..99: ",mono);
  print("C: margins floor to 6 decimals, D=24..99:");
  print(vector(76,i,dn6(MARG[23+i])*1.));
  my(mxs=0,mxk=0,mninner=10);
  for(D=24,99, mxs=max(mxs,CC[D][4]); mxk=max(mxk,CC[D][5]); mninner=min(mninner,CC[D][9]));
  printf("C: max sigma=%.7f, max kappa=%.7f, min of s6-(1-2/201)rho=%.6f over D=24..99\n",mxs*1.,mxk*1.,mninner*1.);
}
\\ ---------- D. the numbers of the proposal ----------
{
  my(mug=vector(KK),etag=vector(KK),wm=vector(KK),we=vector(KK),s24a,s24b,sga,sgb);
  for(k=1,KK, for(D=25,99, if(MU[D][k]>mug[k], mug[k]=MU[D][k]; wm[k]=D); if(ETA[D][k]>etag[k], etag[k]=ETA[D][k]; we[k]=D)));
  print("D: group maxima of mu_k attained at D=",wm);
  print("D: group maxima of eta_k attained at D=",we);
  s24a=sums8(MU[24],ETA[24],1168/1000,882/100,492/1000,1);
  s24b=sums8(MU[24],ETA[24],1168/1000,882/100,492/1000,2);
  sga=sums8(mug,etag,1168/1000,882/100,492/1000,1);
  sgb=sums8(mug,etag,1168/1000,882/100,492/1000,2);
  print("D: proposal sums rounded up to 6 decimals");
  print("   D=24,  tail 1/17: ",vector(8,i,up6(s24a[i])*1.));
  print("   D=24,  tail 1/k : ",vector(8,i,up6(s24b[i])*1.));
  print("   group, tail 1/17: ",vector(8,i,up6(sga[i])*1.));
  print("   group, tail 1/k : ",vector(8,i,up6(sgb[i])*1.));
  my(note24=[1542155,1917472,3714850,2839654,2907834,4189292,153969,134039]/10^6,
     noteg=[1570501,1954851,3804622,2907069,2976590,4293753,153493,133796]/10^6);
  print("   equal to the table (1/17 variant): D=24 ",vector(8,i,up6(s24a[i]))==note24,"  group ",vector(8,i,up6(sga[i]))==noteg);
  print("   equal to the table (1/k variant):  D=24 ",vector(8,i,up6(s24b[i]))==note24,"  group ",vector(8,i,up6(sgb[i]))==noteg);
  print("   sigma: s3/(D-s4) at D=24: ",(note24[3]/(24-note24[4]))*1.," ; group at D=25: ",(noteg[3]/(25-noteg[4]))*1.);
  \\ margins with the rounded sums of the table and the proposal's sigma
  my(prop(D,s,T,c99)=
     my(K=(R^2-1)*T/(2*h*rho), rad=((1-K)/2-1/201)*(1-s[5]/D)/R^2, ang=(s[6]-c99*rho)/(D*rhos^3), rhs=(s[7]+s[8]*T)/(2*rho*D));
     [200/201*(rad-ang)-rhs, rad, ang, rhs, K]);
  my(p);
  p=prop(24,note24,176/1000,1-2/201); printf("D: D=24 table sums, sigma=.176, factor 1-2/201: margin=%.7f v1=%.7f v2=%.7f v3=%.7f kappa=%.6f\n",p[1]*1.,p[2]*1.,p[3]*1.,p[4]*1.,p[5]*1.);
  p=prop(24,note24,176/1000,99/100);  printf("D: D=24 table sums, sigma=.176, factor .99    : margin=%.7f v1=%.7f v2=%.7f v3=%.7f\n",p[1]*1.,p[2]*1.,p[3]*1.,p[4]*1.);
  p=prop(25,noteg,173/1000,1-2/201);  printf("D: D=25 group sums, sigma=.173, factor 1-2/201: margin=%.7f v1=%.7f v2=%.7f v3=%.7f kappa=%.6f\n",p[1]*1.,p[2]*1.,p[3]*1.,p[4]*1.,p[5]*1.);
  p=prop(25,noteg,173/1000,99/100);   printf("D: D=25 group sums, sigma=.173, factor .99    : margin=%.7f v1=%.7f v2=%.7f v3=%.7f\n",p[1]*1.,p[2]*1.,p[3]*1.,p[4]*1.);
  \\ with exact (unrounded) sums
  p=prop(24,s24a,176/1000,1-2/201); printf("D: D=24 unrounded sums, sigma=.176, 1-2/201: margin=%.7f\n",p[1]*1.);
  p=prop(25,sga,173/1000,1-2/201);  printf("D: D=25 unrounded group sums, sigma=.173, 1-2/201: margin=%.7f\n",p[1]*1.);
  my(mono=1,prev=-1); for(D=25,99, p=prop(D,noteg,173/1000,1-2/201); if(p[1]<prev, mono=0); prev=p[1]; if(noteg[3]/(D-noteg[4])>173/1000, print("sigma .173 too small at D=",D)); if(noteg[6]-(1-2/201)*rho<=0, print("inner not positive")));
  print("D: group margin nondecreasing in D on 25..99: ",mono,"; at D=99: ",prev*1.);
  \\ tail constants
  my(mxa=0,mxm=0,mxe=0,okt=1);
  for(D=24,99, my(ab=2/D+2*upinvsqrt(D), e1b=3/D+281/100*upinvsqrt(D), epb=2*upsqrt16(D)/D, f=(4*D+3)/(16*D+1));
     mxa=max(mxa,ab); mxm=max(mxm,D*f*epb^2); mxe=max(mxe,D*e1b*ab+D*f*epb^2/17); if(epb>ab, okt=0));
  printf("D: max over D=24..99 of abar=%.7f, D f eps^2=%.7f, D e1 a+D f eps^2/17=%.7f ; epsbar<=abar: %d\n",mxa*1.,mxm*1.,mxe*1.,okt);
}

\\ ---------- E. exp(14/93) < 50/43 and the radius condition ----------
{
  my(x=14/93, up=sum(jj=0,24,x^jj/jj!)+x^25/(25!*(1-x)), lo=sum(jj=0,24,x^jj/jj!));
  print("E: exp(14/93) upper bound < 50/43: ",up<50/43,"  (50/43 - upper = ",(50/43-up)*1.,"; lower bound of exp = ",lo*1.,")");
  print("E: rho-(1+R)/201 = ",rho-(1+R)/201," = ",(rho-(1+R)/201)*1.," >= 849/1000: ",rho-(1+R)/201>=rhos, "; rhos>=1/2: ",rhos>=1/2);
  print("E: h/log(R) = ",h/log(R));
}
print("total time: ",getabstime()-T00," ms");
