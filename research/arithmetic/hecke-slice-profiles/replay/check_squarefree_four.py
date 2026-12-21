#!/usr/bin/env python3
"""Replay the squarefree order-four example above 431.

Run from any directory with Python 3 and PARI/GP. The geometric argument
is in HECKE_SQUAREFREE_FOUR.md. No rank oracle or database is used.
"""
from check_selmer_line import COMMON, SHA, gp


# Reuse the certified cubic data and the central-value interval routine.
SETUP = COMMON + SHA.split("pair(Q,W)=")[0]
CURVE = r"""
E=ellinit([1,-112,1,-218274,-33716537]);
Q=[31,211,1741]; N=431*prod(i=1,#Q,Q[i]);
require(N==4908176711&&E.disc==-N^2/431,"level and discriminant");
require(ellglobalred(E)[1]==N&&ellap(E,431)==-1&&ellap(E,2)==1,"conductor and old sign");
require(ellrootno(E)==1,"root number");
for(i=1,3,require(isprime(Q[i])&&kronecker(-431,Q[i])==-1&&ellap(E,Q[i])==1,"split transvection"));
require(subst(elldivpol(ellinit([1,0,0,0,-1]),2),x,Mod((y^2-1)/4,K.pol))==0,"base cubic");
ax=(447*y^2+1189*y)/8;
require(subst(elldivpol(E,2),x,Mod(ax,K.pol))==0,"residual field");
require(apply(t->valuation(subst(ax,y,t),2),roots)==[0,0,-2],"connected line");
Z=[u,31*(y^2+3*y+5),211*(6*y^2+14*y+23),1741*(-4*y^2+4*y+13)];
T=vector(3,i,[Q[i],idealprimedec(K,Q[i]),Z[i+1],bits(Z[i+1])]);
{
 for(i=1,3,
   my(P=T[i][2],q=Q[i],s=Z[i+1]);
   require(#P==2&&P[1].f==1&&P[2].f==2,"local degrees");
   require(nfeltnorm(K,s)==q^4&&idealval(K,s,P[1])==2&&idealval(K,s,P[2])==1,"cubic column"));
}
M=matrix(3,4,i,j,localbit(T[i],Z[j],i==j-1)); U=matrix(3,4,i,j,bits(Z[j])[i]);
require(M==[1,1,1,1;0,1,1,1;0,1,1,1]&&U==[0,1,0,0;1,1,0,0;1,0,0,0],"strict matrices");
require(state(T)==[1,3]&&matrank(Mod(matconcat([M;U]),2))==3,"strict rank and line");
print("Level ",N,", root +1, strict dimension 1, common line 3");
central(E,N,1403184/100000,1403185/100000)
"""

PENCIL = r"""
ma=[38,73,-98,70;73,6,-3,-133;-98,-3,266,105;70,-133,105,424];
mb=[12,23,-31,22;23,2,-1,-42;-31,-1,84,33;22,-42,33,134];
g=-363*x^4-1454*x^3-801*x^2+2030*x-271;
require(matdet(1741*mb-(550+x)*ma)==1741^2*g,"pencil");
require(polisirreducible(g)&&poldisc(matdet(mb-x*ma))==-2^8*431*(31*211*1741)^2,"smooth fibres");
invs(a,b,c,d,e)=[12*a*e-3*b*d+c^2,72*a*c*e+9*b*c*d-27*a*d^2-27*b^2*e-2*c^3];
require(call(invs,Vec(g))==[E.c4,2*E.c6],"Jacobian");
v=[x,y,2,1]~; h=v~*ma*v; j=v~*mb*v; res=polresultant(h,j,x);
lin=polcoef(h,2,x)*j-polcoef(j,2,x)*h;
require(polsturm(res)==2&&poldegree(lin,x)==1&&poldegree(gcd(res,polcoef(lin,1,x)),y)==0,"real point");
B=nfinit(x^4-2*x^3-2374*x^2-43412*x-10876);
th=Mod((59*x^3-1875*x^2-83054*x-1028)/138666,B.pol);
require(subst(g,x,th)==0&&B.sign==[2,1],"quartic field");
de=Mod((-20422275875822266609*x^3+601558334399489510332*x^2+31975912904117676902400*x+8084594794675444836438)/382,B.pol);
require(nfeltnorm(B,de)==(11*1741)^2&&denominator(nfalgtobasis(B,de))==1,"integral norm-square test");
require(polsturm(charpoly(de),-oo,0)==0,"positive real test");
"""

# Rows of the tangent in the power basis, constant coefficient first,
# with a common denominator of 382. No search for a point on a conic.
TANGENT = (
    (
        -42652677968956627081839325214162477588625833761021379215821637180502424801329962114735275104706446732016920580085191823736541066400840221966843435703472453158288632325447375894234228168866379534,
        -89975123600192475898909766278856528896355928880714299630099010563186733069013574854038550756954139330825723139538386345229306658251864561226648417859409370631968804193374625159109425558582493612,
        -952988762335389905336841607346562297892424491656424580592027901978847076666566124771459241817536316979259121002355656653279657039678732557218203666540732623253872121958873899546372598240675804,
        58333597701149262281758211315030445894517220581522426252343559917807125603469084865606049379154958350766010889325960091270820668315244820877665726996402890590472490040398526730085661765597139,
    ),
    (
        -203687433119762392623426257929546399129299531602092316927481376296967239293642947404199450421497492560806837044822798418827015577460630425813225517758724855528664036142814253364661656932384332404,
        623141565147762374670312877405267680571875774628988361553562348528788714612830010590503494978518473996049319570185724449189925518237337713625249271059594536714615159337283164276201312076193061036,
        12688012456667847236594332818178714760980216397571145034482898131974069862485642150939616111123361398071682938448898211735976079761121953486611329336368051526270765385395772166277082806241331855,
        -419971783142859536578331260813052619283931627202662553403391198656006583713905128859808089863951758226167136278058868140948509663913291049912775120104370687448640546102893325387493528011010190,
    ),
    (
        186126389812080214512582166499493083151521120397213703735823305534049967561864441220854721590083143251203302783862943736475044295931253512151746688175003228629525880266703745523243799394573944060,
        1317540014300175660453279107804050006606084926131360888759858053173748022557060362430231921438415438710626266675124178414435313890515819311003715615645875357745081610502303858775693338327129439764,
        22750426700478689905288401694415513259269739865560555473032879281975324459952278194070703578090723687616938473921409446552938037180715145008790234323689173561954035572359685484005897781436182631,
        -798549476156027395411686739806438506694688089744489486686771645831572267059063524658413957197167776085127093890236409340961513765908702552818164095021580392645498183116280957788741090823296158,
    ),
    (
        -813573718492618394880431048617461832360962901560102867533667840353416389779511221461064520631066271770753778207670786437443628365141154146274779778039288450807954297155296594763110779825669449550,
        -856541539511514118567128276102030745343196723598703709435605942798238365828995109567955085979252331277793697084000873434601550878942150854822246955236425408649169950024568728463620947122087131888,
        -14974847610104230170198370122737610158104564452070986142815824263037727399269134088884519893894780101300084871141442821028200966437214152341286232250741821178781012650789930388171594089944800815,
        530092008537603409516982978066959311429569378007791640450211992588498388106366431297880046963033728462022535906944357010058473842562544270432078491779421103617964666523551498199611234857567193,
    ),
)


def tangent():
    rows = str([list(row) for row in TANGENT])
    return f"rows={rows};ll=vector(4,j,Mod(Polrev(rows[j])/382,B.pol));\n"


SYMBOLS = r"""
cone=1741*mb-(550+th)*ma;
require(matrank(cone)==3,"singular pencil member");
w=matinverseimage(cone,ll~);
require(#w==4&&cone*w==ll~&&ll*w==0,"tangent on rank-three cone");
ic=mathnf(matconcat(apply(t->idealhnf(B,t),ll)));
require(denominator(ic)==1&&matdet(ic)==3*5*11^2,"integral content");
pr(p)=idealprimedec(B,p);
sym(p,z,k)={
 my(P=pr(p),v=ll*z);
 for(i=1,#P,
   require(idealval(B,v,P[i])+2*valuation(2,p)*P[i].e<k*P[i].e,"square class precision"));
 return(prod(i=1,#P,nfhilbert(B,de,v,P[i])))
};
sample(p,z)={
 my(J=matconcat([z~*ma;z~*mb]),f);
 require(z~*ma*z%p==0&&z~*mb*z%p==0&&matrank(Mod(J,p))==2,"smooth odd point");
 for(i=1,5,
    f=[z~*ma*z,z~*mb*z]~;
    z+=p^i*lift(matinverseimage(Mod(2*J,p),Mod(-f/p^i,p))));
 require(z~*ma*z%p^6==0&&z~*mb*z%p^6==0,"lift");
 return(z)
};
odd(p,v,t,h)={
 my(P=pr(p),z=sample(p,v~));
 if(t,for(i=1,#P,require(nfislocalpower(B,P[i],t*de,2),"scalar class")));
 require(sym(p,z,6)==h,"odd symbol");
 print(p,"  ",h)
};
odd(3,[2,2,2,2],-1,-1)
odd(5,[3,1,4,2],0,-1)
odd(11,[5,2,0,2],-1,1)
odd(31,[19,18,30,6],1,1)
odd(211,[160,202,187,161],1,1)
odd(431,[311,259,57,372],-1,1)
p=1741; P=pr(p);
z1=sample(p,[1191,1325,1680,524]~); z2=sample(p,[1536,1377,1715,1263]~);
require(sym(p,z1,6)==1&&sym(p,z2,6)==1&&kronecker(2,p)==-1,"last two symbols");
for(i=1,4,t=[1,2,p,2*p][i];require(!prod(j=1,#P,nfislocalpower(B,P[j],t*(ll*z1)*(ll*z2),2)),"distinct local images"));
print(p,"  1 on two distinct images");
ok(z,m)=(z~*ma*z%(2*m)==0&&z~*mb*z%(2*m)==0);
quadbits=vector(16,i,Col(binary(15+i)[2..5]));
zz=select(z->ok(z,2),quadbits[2..16]);
require(#zz==2&&#pr(2)==1&&pr(2)[1].e==2,"dyadic fibre");
for(i=1,#zz,z=zz[i];require(matrank(Mod(matconcat([z~*ma;z~*mb]),2))==2,"dyadic smoothness"));
for(i=1,2,zz=select(z->ok(z,2^(i+1)),concat(vector(#zz,j,vector(16,h,zz[j]+2^i*quadbits[h])))));
require(Set(apply(z->idealval(B,ll*z,pr(2)[1]),zz))==[0],"dyadic units");
require(#zz==32&&Set(apply(z->sym(2,z,3),zz))==[-1],"all dyadic evaluations");
print("2  -1 on all 32 primitive residues modulo 8");
/* A second dyadic check by the norm conic over O_L / 8. */
red8(a)=nfalgtobasis(B,a)%8;
squares=Set(vector(4096,j,red8(nfbasistoalg(B,Col(digits(4096+j-1,8)[2..5]))^2)));
mult8(a)=Set(apply(t->red8(a*nfbasistoalg(B,t)),squares));
dsq=mult8(de);
failure(a)={
 my(sq=mult8(a));
 return(!#setintersect(squares,Set(apply(t->(red8(a)+t)%8,dsq)))&&
        !#setintersect(dsq,Set(apply(t->(red8(1)-t)%8,sq))))
};
vals=Set(apply(z->red8(ll*z),zz));
require(#squares==112&&#vals==32,"ring modulo eight");
require(Set(apply(t->failure(nfbasistoalg(B,t)),vals))==[1],"primitive dyadic norm conic");
print("No primitive solution of the norm conic modulo 8");
print("Product -1");
"""


if __name__ == "__main__":
    print(gp(SETUP + CURVE + PENCIL + tangent() + SYMBOLS))
