#!/usr/bin/env python3
"""Replay the two fixed marks and both explicit biquadratic fields.

Python 3 and PARI/GP (tested with 2.15.4). Run without arguments.
The GP code needs no class groups, rank oracle or analytic inputs.
Each line gives the radicands (1 pads a quadratic field), twist of A,
number of negative real symbols and rational primes with negative
product, then the Cassels--Tate bit. Local signs can depend on choices.
"""
import subprocess


CERTIFICATES = r"""
require(b,msg)=if(!b,error(msg));
default(factor_proven,1);
E=ellinit([1,-1,1,-9,-8]); d=-17447;
iv=417; jv=17118; P0=x^3-3*iv*x+jv; ph=Mod(x,P0);
require(d==-73*239&&E.disc==-431&&E.c4==iv&&2*E.c6==jv&&polisirreducible(P0),"curve");
quartic(r)={
 my(k=3*r[2]/4,c=-r[1]/(2*r[2]),e=(iv-c^2)/(12*k),
    l=nfroots(F,x^2-(6*c*iv-8*c^3-jv)/(27*k))[1],g=k*x^4+c*x^2+l*x+e);
 require(12*k*e+c^2==iv&&72*k*c*e-27*k*l^2-2*c^3==jv,"quartic");
 require((4*k*ph-8*k*c)/3==r[1]+r[2]*ph,"class");
 g
};
\\ Norm to the rational cubic, then valuations at its quadratic places.
tracebits(r)={
 my(C=nfgaloisconj(F),u=prod(i=1,#C,subst(lift(r[1]),y,C[i])+subst(lift(r[2]),y,C[i])*x));
 u=Pol(apply(q->lift(Mod(q,F.pol)),Vec(u)));
 require(#C==poldegree(F.pol)&&poldegree(u,y)<=0,"norm");
 u=subst(u,y,0);
 my(B=nfinit(P0));
 vector(2,i,
   my(v=select(q->q.f==2,idealprimedec(B,[73,239][i])));
   require(#v==1,"prime");
   nfeltval(B,Mod(u,P0),v[1])%2)
};
\\ Convert to the absolute polynomial to find m. Check back in F[phi].
square_root(z)={
 my(n=poldegree(F.pol),W=rnfequation(F,P0,1),p=W[1],Y=W[2],X=Mod(x,p)-W[3]*Y);
 my(B=matrix(3*n,3*n,i,j,polcoef(lift(X^((j-1)\n)*Y^((j-1)%n)),i-1)));
 my(b=sum(i=0,2,X^i*subst(lift(polcoef(lift(z),i)),y,Y)),p1=subst(p,x,y));
 my(r=nfroots(nfinit(p1),x^2-Mod(subst(lift(b),x,y),p1))[1]);
 my(a=B^-1*Vecrev(subst(lift(r),y,x),3*n)~);
 my(m=sum(i=0,2,Mod(Polrev(a[i*n+1..(i+1)*n],y),F.pol)*ph^i));
 require(m^2==z&&m!=0,"square root");
 if(nfeltsign(F,polcoef(lift(m),0),1)>0,m,-m)
};
\\ Fisher (4)-(5), projected in the power basis 1, phi, phi^2.
fisher()={
 my(g=gs[1],k=polcoef(g,4),c=polcoef(g,2),l=polcoef(g,1),e=polcoef(g,0),
    H=[Z[1],-4*k*l,(4*ph*c+4*c^2-48*k*e)/18+2*(iv-ph^2)/9]);
 Pol(apply(q->polcoef(lift(q*Z[2]*Z[3]/mm),2),H))
};
val(a,q)=if(a==0,+oo,nfeltval(F,a,q));
local_square(a,q)={
 if(a==0,return(0));
 my(t,v=nfeltval(F,a,q,&t));
 if(v%2,return(0));
 if(q.p==2,require(q.e*q.f==1,"split at 2");return(val(a/2^v-1,q)>=3));
 issquare(nfmodpr(F,t,q))
};
\\ Bounded witness search, never used to conclude non-solubility.
\\ Test small residue representatives and refine root discs in either chart.
search(g,H,q,pi,r,step,depth)={
 if(depth>32,return([]));
 if(local_square(subst(g,x,r),q)&&subst(H,x,r)!=0,return([r]));
 my(f=subst(g,x,r+step*x),v=vecmin(apply(t->val(t,q),Vec(f))),
    l=apply(a->nfmodpr(F,a/pi^v,q),Vec(f)),P=Pol(l),h0=ffgen(l[1]),p=q.p);
 if(q.p==2,
   for(j=0,1,
     if(v%2&&subst(P,x,j)!=0,next);
     if(poldegree(P)==0&&v%2==0&&vecmin(apply(t->val(t,q),Vec(f-polcoef(f,0))))>=v+3,next);
     my(t=search(g,H,q,pi,r+j*step,pi*step,depth+1));if(#t,return(t)));
   return([]));
 if(v%2==0,
   for(i=0,min(q.f-1,p-1),for(j=0,min(90,p-1),
     my(u=i*h0+j,t=subst(P,x,u));
     if(t!=0&&issquare(t),my(z=r+step*nfmodprlift(F,u,q));if(subst(H,x,z)!=0,return([z]))))));
 my(rr=polrootsmod(P,h0));
 for(i=1,#rr,my(z=search(g,H,q,pi,r+step*nfmodprlift(F,rr[i],q),pi*step,depth+1));if(#z,return(z)));
 []
};
\\ Check each finite symbol again by the local unit formula.
symbol(a,b,q)={
 my(A,B,i=nfeltval(F,a,q,&A),j=nfeltval(F,b,q,&B),s);
 if(q.p==2,
   my(u=sum(k=1,7,if(val(a/2^i-k,q)>=3,k,0)),v=sum(k=1,7,if(val(b/2^j-k,q)>=3,k,0)));
   require(u%2&&v%2,"dyadic units");
   s=(-1)^((u-1)*(v-1)/4+i*(v^2-1)/8+j*(u^2-1)/8),
   my(t=nfmodpr(F,(-1)^(i*j),q)*nfmodpr(F,A,q)^j/nfmodpr(F,B,q)^i);
   s=if(issquare(t),1,-1));
 require(s==nfhilbert(F,a,b,q),"Hilbert symbol");s
};
atplace(g,H,b,q)={
 my(pi=nfbasistoalg(F,q[2]),point,gv,hv);
 if(val(pi,q)!=1,pi=q.p);
 require(val(pi,q)==1,"uniformizer");
 for(i=0,1,
   if(i,g=Polrev(Vec(g));H=Polrev(Vec(H)));
   point=search(g,H,q,pi,0,1,0);
   if(#point,
     gv=subst(g,x,point[1]);hv=subst(H,x,point[1]);
     require(local_square(gv,q)&&hv!=0,"finite point");
     return(symbol(b,hv,q))));
 error("no witness above ",q.p)
};
support(t)=if(t==0,[],apply(q->q.p,Vec(idealfactor(F,t)[,1])));
\\ Include every prime ideal in the support of any nonzero coefficient.
\\ Outside this set Fisher Remark 3.3 and good reduction apply.
one(g,H,b)={
 my(S=Set(concat(apply(support,concat([Vec(g),Vec(H),[poldisc(g),b]])))),neg=List(),realneg=0);
 S=setunion(S,[2,3,5,7]);
 for(i=1,F.sign[1],
   my(ok=0);
   for(j=0,500,my(u=(-1)^j*((j+1)\2),t=subst(H,x,u));
     if(t!=0&&nfeltsign(F,subst(g,x,u),i)>0,
       if(nfeltsign(F,b,i)<0&&nfeltsign(F,t,i)<0,realneg++);
       ok=1;break));
   require(ok,"real point"));
 for(i=1,#S,my(v=idealprimedec(F,S[i]),sign=1);
   for(j=1,#v,sign*=atplace(g,H,b,v[j]));
   if(sign<0,listput(neg,S[i])));
 [realneg,Vec(neg)]
};

field_check(u,v,rs,twist,expected)={
 my(poly=if(v==1,y^2-u,y^4-2*(u+v)*y^2+(u-v)^2),t=d*twist);
 require(polisirreducible(poly),"degree");
 for(i=1,2,
   my(a=[u,v][i]);
   require(a>0&&issquarefree(a)&&a%8==1&&gcd(a,19417)==1,"radicand");
   for(j=1,3,require(kronecker(a,[431,73,239][j])==1,"old places"));
   my(primes=factor(a)[,1]);
   for(j=1,#primes,require(polisirreducible(Mod(1,primes[j])*P0),"three-cycle")));
 F=nfinit(poly);rs=subst(rs,y,Mod(y,poly));
 require(apply(tracebits,rs)==[[1,0],[0,1],[1,1]],"trace basis");
 Z=apply(r->r[1]+r[2]*ph,rs);
 mm=square_root(prod(i=1,3,Z[i]));
 gs=apply(quartic,rs);k2=polcoef(gs[2],4);h=fisher();
 \\ After changing phi to t phi, the leading coefficient and projected
 \\ quadratic are k2/t and h(x,t z)/t^2. Discard only square factors.
 require(poldegree(h)==2,"quadratic");
 my(vv=one(t*gs[1],h,t*k2));
 for(i=2,3,require(one(t*gs[i],1,1)==[0,[]],"other quartics"));
 my(bit=(vv[1]+#vv[2])%2);
 require(bit==expected,"pairing");
 print([u,v],"  ",twist,"  ",vv,"  ",bit)
};
{
 for(i=1,2,
   my(a=[19417,2393][i]);
   require(isprime(a)&&a%8==1&&polisirreducible(Mod(1,a)*P0),"mark");
   for(j=1,5,require(kronecker(a,[431,73,79,239,743][j])==1,"marked residue")));
 require(145*785==25*4553&&145*1793==259985,"third subfields");
}

\\ Each certificate consists of three rows [r_i,s_i] for z_i = r_i + s_i phi.
marks={
 [[1492628640*y-47022692128,-27965408*y-7620971680],
  [1116670360*y+77194809224,(-47991392*y-8992546400)/3],
  [-320371822246*y+34179689056478,(-79486321474*y-708850428230)/3]]
};
field_check(2393,1,marks,1,0);
field_check(2393,1,marks,19417,0);
rows={
 [[-365292*y+21273660, -65458/3*y-4401134/3],
  [-3485254403*y+35799543173, -542575055/6*y-4761290023/6],
  [17269303/2*y+300790255/2, -1656847/6*y-16053607/6]]
};
field_check(145,1,rows,19417,0);
rows={
 [[-112652014*y+3230910222, 6014050*y-168186242],
  [-1401056*y+63958572, 224480/3*y-9669916/3],
  [-135941783328*y+3283383877600, 5154930528*y-172964827552]]
};
field_check(785,1,rows,19417,0);
rows={
 [[77549384*y+31085001672, 11072704*y-361110032],
  [39709970586*y+4522448058382, -5074199426/3*y-608935745990/3],
  [-88971030*y+36360979262, -2148998*y+2629970698/3]]
};
field_check(4553,1,rows,19417,0);
rows={
 [[-1442040627/2560*y^3+235380587/8*y^2-27203281017/128*y-3532016907/2, 22631723/1280*y^3-5157075/4*y^2+4991085091/192*y-160991549],
  [8435020279/40*y^3+1616312089/20*y^2-256110035335*y+3142441027264, -2216839723/240*y^3-2531460589/120*y^2+64183787143/6*y-396929708896/3],
  [-36274485001/160*y^3+1154039703/2*y^2+5328300939997/8*y+10113677456968, -189833569/24*y^3-4022366561/10*y^2-6365209837/6*y+186653144288/3]]
};
field_check(145,785,rows,19417,1);
rows={
 [[-506590282*y-612937974, 21385540/3*y-2534331140/3],
  [-20657649878*y+942065902986, -1318973900/3*y+9019965740],
  [36547532224*y+1640702290240, 2909418784/3*y+105081963488/3]]
};
field_check(1793,1,rows,19417,0);
rows={
 [[-22420592329330*y+286885834611765630, 2300936409730/3*y-38713523642449390/3],
  [1091275154683283768*y+935493323544654655992, -28982983274790776/3*y-66104003587866440248/3],
  [72002130142778043042*y+2243959157957964410318, 961253445927521370*y-8588062247112312303614/3]]
};
field_check(259985,1,rows,19417,0);
rows={
 [[8674494058804435/6592*y^3+1002453607969105/8*y^2-824351511714018075/1648*y-272475188365646065/2, -2251309641360095/19776*y^3-41620856679475/8*y^2+232213892887961405/1648*y+21700374629959685/6],
  [35075406686910024/103*y^3-9023464507470256*y^2-90850133511288897024/103*y+33498753981264342016, -2007770349328060/103*y^3+1383395994914872/3*y^2+5319167276133510912/103*y-5072848354962398720/3],
  [1202955715542041873/103*y^3-312044647546412586*y^2-3457280142052720174624/103*y+978804254951201968448, -182230900691154769/309*y^3+47635541247494506/3*y^2+174733596320266667232/103*y-148762438098470130752/3]]
};
field_check(145,1793,rows,19417,0);
print("verified");
"""


if __name__ == "__main__":
    result = subprocess.run(["gp", "-fq", "-s", "512M"], input=CERTIFICATES,
                            capture_output=True, text=True, check=True)
    lines = result.stdout.splitlines()
    if result.stderr or len(lines) != 10 or lines[-1] != "verified":
        raise SystemExit(result.stderr or result.stdout or "Incomplete GP run")
    print(result.stdout, end="")
