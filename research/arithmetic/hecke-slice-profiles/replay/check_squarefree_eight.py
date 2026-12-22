#!/usr/bin/env python3
"""Certify the exact 2-primary group on the squarefree factor at 154342503767.

SageMath 10.9 with PARI/GP 2.15.4. No tables, rank oracle or predicted BSD order.
The proof of the passage from square classes to a locally soluble cover
is in HECKE_SQUAREFREE_EIGHT.md.
"""
from sage.all import GF, QQ, NumberField, PolynomialRing, matrix, vector
from check_selmer_line import COMMON, SHA, gp


SETUP = COMMON + SHA.split("pair(Q,W)=")[0]
CURVE = r"""
E=ellinit([1,-360,1,301928,-386838623]); Q=[3643,98299]; N=431*prod(i=1,#Q,Q[i]);
require(N==154342503767&&E.disc==-N^2/431&&ellglobalred(E)[1]==N,"conductor");
require(ellrootno(E)==1&&ellap(E,431)==1&&ellap(E,2)==1,"signs");
require(subst(elldivpol(ellinit([1,0,0,0,-1]),2),x,Mod((y^2-1)/4,K.pol))==0,"431");
ax=(1439*y^2-507*y)/8;
require(subst(elldivpol(E,2),x,Mod(ax,K.pol))==0,"residual field");
require(apply(t->valuation(subst(ax,y,t),2),roots)==[0,0,-2],"formal root");
Z=[u,3643*(-11*y^2+9*y+33),98299*(15*y^2+17*y+45)];
T=vector(2,i,[Q[i],idealprimedec(K,Q[i]),Z[i+1],bits(Z[i+1])]);
{
 for(i=1,2,
   my(P=T[i][2],q=Q[i],s=Z[i+1]);
   require(isprime(q)&&ellap(E,q)==1&&kronecker(-431,q)==-1,"transvection");
   require(#P==2&&P[1].f==1&&P[2].f==2,"local degrees");
   require(nfeltnorm(K,s)==q^4&&idealval(K,s,P[1])==2&&idealval(K,s,P[2])==1,"column"));
}
M=matrix(2,3,i,j,localbit(T[i],Z[j],i==j-1)); U=matrix(3,3,i,j,bits(Z[j])[i]);
require(M==[1,1,0;1,1,0]&&U==[0,1,1;1,0,1;1,1,0],"strict matrices");
require(state(T)==[1,3]&&matrank(Mod(matconcat([M;U]),2))==2,"strict dimension and line");
print("Strict dimension 1, common line 3, Selmer dimension 2");
central(E,N,245723/10000,245724/10000)
"""
PENCIL = r"""
ma=[-1267,-93,-155,709;-93,-1947,587,1513;-155,587,372,1792;709,1513,1792,-60];
mb=[613,45,75,-343;45,942,-284,-732;75,-284,-180,-867;-343,-732,-867,29];
g=-972*x^4+1552*x^3-2771*x^2+5740*x-568;
require(matdet(98299*mb+(47559-x)*ma)==98299^2*g,"pencil");
require(polisirreducible(g)&&poldisc(matdet(mb-x*ma))==2^8*E.disc,"quartic");
invs(a,b,c,d,e)=[12*a*e-3*b*d+c^2,72*a*c*e+9*b*c*d-27*a*d^2-27*b^2*e-2*c^3];
require(call(invs,Vec(g))==[E.c4,2*E.c6],"Jacobian");
v=[x,y,1,1]~; h=v~*ma*v; j=v~*mb*v; res=polresultant(h,j,x);
lin=polcoef(h,2,x)*j-polcoef(j,2,x)*h;
require(polsturm(res)==2&&poldegree(lin,x)==1&&poldegree(gcd(res,polcoef(lin,1,x)),y)==0,"real point");
B=nfinit(x^4-1459*x^2-29144*x-162732);
th=Mod((-115*x^3+1608*x^2+144610*x+1361780)/52974,B.pol);
require(subst(g,x,th)==0&&B.sign==[2,1],"quartic field");
require(B.disc==-16*431*3643^2,"good quartic algebra");
/* Bound the twists in every further halving step over this label field. */
default(realprecision,100);
cf=bnfinit(B.pol,1);
require(bnfcertify(cf)==1&&cf.no==2,"quartic class group");
ps=[2,431,3643,98299];
sp=concat(apply(p->idealprimedec(cf,p),ps));
require(#sp==9&&bnfisprincipal(cf,sp[1],0)==[1]~,"class killed at two");
su=bnfunits(cf,sp)[1];
sn=apply(v->nfeltnorm(cf,nffactorback(cf,v)),su);
sb=matrix(5,#su,i,j,if(i==1,sn[j]<0,valuation(sn[j],ps[i-1])%2));
require(#su==12&&matrank(Mod(sb,2))==4,"S-unit norm rank");
print("12 unit bits, 5 scalar bits, 4 norm conditions, at most 16 oriented choices")
cone=98299*mb+(47559-th)*ma;
"""
LIFT = r"""
ll=Mod([-1315344/109*x^3 - 14195152534/109*x^2 - 195327229759/109*x + 104076381586/109, -725129336/109*x^3 - 7354528466/109*x^2 + 96133007262/109*x + 1245054173273/109, -1071932100/109*x^3 - 30273225147/109*x^2 - 268655807290/109*x - 153251726472/109, -1264307652/109*x^3 - 32978023735/109*x^2 - 269756756151/109*x - 788443420427/109],B.pol);
require(matrank(cone)==3,"rank of cone");
require(matdet(matrix(4,4,i,j,polcoef(lift(ll[j]),i-1)))!=0,"no base point");
w=matinverseimage(cone,ll~);
require(cone*w==ll~&&ll*w==0&&ll!=0,"tangent");
a0=Mod((142253556455034200403575314*x^3-2976884240107290232805925048*x^2-145251852922231022332560032349*x-1106209238015807913029114448452)/109,B.pol);
require(nfeltnorm(B,a0)==-2140&&denominator(nfalgtobasis(B,a0))==1,"norm");
ci=mathnf(matconcat(apply(a->idealhnf(B,a),ll)));
require(denominator(ci)==1&&idealnorm(B,ci)==5*7^4*107,"content");
"""

# The four entries in each of aa,bb give the own coefficient and the
# three coefficients (constant first) of the polynomial on the other roots.
WITNESS = r"""
m0=Mod([-7143762257808815043619801886387098206/439298231*x^3 - 332104408621505641365925290006291327033/439298231*x^2 - 5016361833649690995347767982068758236849/439298231*x - 25006465251485191279856248241615745924666/439298231, -5133646230629499264594520738795358367/878596462*x^3 - 119328337363943318651341801199261195052/439298231*x^2 - 3604854989489575122990756125488855753141/878596462*x - 8985065673156261156904589105445303119211/439298231, 0, 68498666970815202218530513777895048283/878596462*x^3 + 1592207891635638496021036132672744686519/439298231*x^2 + 48099878782034636637023669556115875921363/878596462*x + 119888475677250658535417738535564267855861/439298231],B.pol);
aa=Mod([9232433634101111120805635791556726817105631468268901644727212761545/109*x^3 - 193203508356388537002240634002890909029953511333364996994348899873610/109*x^2 - 9427026822732676103961596440273475531560226393304686212619405972293275/109*x - 71794362333716710786887380126412274604463824514781111872499023224527830/109, -10367841696313116724635204072437016749986889500192039522897525781588133/109*x^3 + 20626232379055548160641886736722591507863327994719969970582652484983394/109*x^2 + 9324371540733867858670334167163191047328851375536582133923677357289479563/109*x + 91081370986175454137120316201749657256639860463586728810562956460160904402/109, -801657622109115635197045677969493587578491761020788760812499231642364/109*x^3 - 7659494695670988855825757255106972087029293119491802479253945343137808/109*x^2 + 428366953063203267717009513821658347829590465810563609222278774052904520/109*x + 4971952063005992910755690092929450672244384711103652771799120797496137504/109, 2652441157924366313274961767241991210325042577653036528757420539651/109*x^3 - 746151028969323569095362966316130392582771169462445174254512239557886/109*x^2 - 27143815532670580377576297660353536492084535390139054543495973871147025/109*x - 216963746417383438012107772643264731004001861196378956798649937471844174/109],B.pol);
bb=Mod([32656642439722233844510192555399889945420131049567792694480087623373185/109*x^3 - 683392715348831416461070608684315354692981250894945459373597768605870255/109*x^2 - 33344950683749733437674639270657121653937028505402899725663819127717400625/109*x - 253948515942465426426350995439647410812724600770212684539827408284055008465/109, 11879692903854450570565844812331919541188463331766404942733357726732638501/109*x^3 + 208509787331299643166777153794030583247010242953292308998985813015028656957/109*x^2 - 843290230887359272311775505688898112413163390711548678368062804061747299311/109*x - 90054115158756897272682702168523118771840221185191344084883038541521436469/109, 1559320952146769847481039522279273974903798872980616799917304803871685433/109*x^3 + 39258268241569427229969846852115461036210433452303139534183622235477944501/109*x^2 + 98588158642056257001905528413241377895314447107064090878620936447970471435/109*x - 838986899913766559006294159149360898839305380988719630008566354540724104138/109, 26813425330603828495783478956238704449389781140804747347821097737842178/109*x^3 + 2120434960675621381483462954404514170322585044463597067166589362244272617/109*x^2 + 44510989325481175950419772021789159797498895666738828594720567993686910575/109*x + 248601662159336628043020076160152719602147073508924446413743300790322693903/109],B.pol);
qvec=[0, 81825640076517649991/10, 0, -281271397641666646669/10, 22359096634606706807/5, 289593467425841621203/10, -2739262426347997137, 98140134407598692724/5, 199169227499106639537/10, 98125113977267666807/5];
gamma0=Mod(-464772219791909884946901207459428884265785909364960491846898711808828344099723948767603666805936480150332415703401453941138023/109*x^3 + 9726105489500083226083635972604758804962525594083375915787493946869699030484043587911661336602351421654386183731668433627564972/109*x^2 + 474568283520508446111947307766367773318291988591179729086044631211340940890597376541782056715150042165316694432302477082285143451/109*x + 3614217710398266355359737873974363101574073514593096322397608509861148146392124725713039759286324327326427946221924713395638717537/109,B.pol);
witnesses=[[2, 2, [33, 633559175, 650978678, 93], 22292689/218*x^3 - 166714962/109*x^2 - 27633794237/218*x - 121639755545/109],[431, 1, [49088552931707805288196960503, 65863052957837952273896824658, 80, 342], 1951964150454232675053285359/218*x^3 - 15440640962805543639165999106/109*x^2 - 2353493488113944740636651216207/218*x - 10030592787406784850459072013628/109],[3643, 3643, [1443182554306829167737917863136632796161, 569925173522107026114558190840395712032, 443, 997], 4447100419238838754446209258687290939/218*x^3 - 32440173361566251891707376694086775056/109*x^2 - 5514864542262562244672069058652347361515/218*x - 24886670216257563367578011122818480601240/109],[98299, 2, [1968838511021712996368449264183645895662932535456658709, 8123070228691035842493567754069834519691326186797719880, 3245, 73341], 250233511503470777105208318355789375713483062992742/109*x^3 - 3474357399930940278087506104821990814192612509953158/109*x^2 - 313694283994285073085438937634231857691276592044782781/109*x - 2929705202423546499053735479815541735790965520556652538/109]];
require(nfeltnorm(B,gamma0)==98299^2&&denominator(nfalgtobasis(B,gamma0))==1,"test norm");
require(!polsturm(charpoly(gamma0),-oo,0),"real signs");
for(i=1,4,require(denominator(nfalgtobasis(B,aa[i]))==1&&denominator(nfalgtobasis(B,bb[i]))==1&&denominator(nfalgtobasis(B,41*98299*m0[i]))==1,"coefficient precision"));
quad(z)=sum(i=1,4,sum(j=i,4,qvec[(i-1)*4-(i-1)*i/2+j]*z[i]*z[j]));
xm=Mod(x,B.pol);
evalform(e,v)=e[1]*v+sum(j=2,4,e[j]*(nfelttrace(B,v*xm^(j-2))-v*xm^(j-2)));
symbol(p,b)=my(P=idealprimedec(B,p));prod(i=1,#P,nfhilbert(B,b,gamma0,P[i]));
hensel(p,z,n)={
 my(J=matconcat([2*z~*ma;2*z~*mb]),d=valuation(matdet(mathnf(J)),p));
 require(2*d<n&&!(z~*ma*z%p^n||z~*mb*z%p^n)&&vecmax(z%p),"Hensel input");
 return(n-d)
};
/* Projective scale c for the four roots, and one oriented lift per bad place. */
point(row)={
 my(p=row[1],c=row[2],z=row[3]~,a=Mod(row[4],B.pol),P=idealprimedec(B,p),
    h=if(p==2,14,6),n=hensel(p,z,if(p==2,30,11)),v0=c*(m0*z)/a,
    f=evalform(aa,a)+evalform(bb,v0));
 require(n>=h+4&&denominator(nfalgtobasis(B,a))==1,"point precision");
 require(valuation(nfeltnorm(B,a)-c^2*quad(z),p)>=h&&valuation(c^2*quad(z),p)<h-1,"orientation");
 for(i=1,#P,
   my(t=P[i],e=t.e);
   require(idealval(B,a0,t)<=e&&idealval(B,a,t)<=e,"denominators");
   require(idealval(B,a^2-c*(ll*z)/a0,t)>=(h+2)*e,"square root");
   require((h-3)*e>idealval(B,f,t)+2*idealval(B,2,t),"symbol precision"));
 require(symbol(p,f)==1,"bad sign");
 print("Oriented lift at ",p," with sign +1")
};
require(apply(x->x[1],witnesses)==[2,431,3643,98299],"bad support");
for(i=1,4,point(witnesses[i]))
scalar(p,c)=my(P=idealprimedec(B,p));prod(i=1,#P,nfislocalpower(B,P[i],c*gamma0,2));
require(scalar(431,1)&&scalar(3643,3643),"scalar at the middle places");
classes(p,R,n,sc)={
 my(P=idealprimedec(B,p),u0,R0=vector(#R,i,ll*R[i]~),v);
 for(i=1,#R,
    u0=hensel(p,R[i]~,n);
    for(j=1,#P,require(u0*P[j].e>idealval(B,R0[i],P[j])+2*idealval(B,2,P[j]),"class precision"));
    require(symbol(p,R0[i])==-1,"constant quartic character");
    for(j=1,i-1,for(r=1,#sc,
       v=R0[i]*R0[j]*sc[r];
       require(!prod(k=1,#P,nfislocalpower(B,P[k],v,2)),"distinct classes"))));
 print(#R," quartic images at ",p)
};
require(#idealprimedec(B,2)==2&&vecmin(apply(t->t.e,idealprimedec(B,2)))==2,"no dyadic root");
classes(2,[[63,1033063,28,94781],[91,129323,100,252357],[33,219271,861558,93],[15,507081,686666,75]],20,[1,-1,5,-5,2,-2,10,-10])
require(kronecker(2,98299)==-1,"unit");
classes(98299,[[493441678608268,371811688419973,3245,73341],[573075106215017,266963406397464,16900,25721]],3,[1,2,98299,196598])
"""


def data(name):
    lines = (PENCIL + LIFT + WITNESS).splitlines()
    return next(s for s in lines if s.startswith(name + "=")).split("=", 1)[1][:-1]


def verify_geometry():
    # Use the identical rational data in Sage and in the local GP calculation.
    R = PolynomialRing(QQ, "x")
    pol = R(data("B")[7:-1])
    L = NumberField(pol, "w")
    w = L.gen()
    theta = L(R(data("th")[4:-7]))
    assert R(data("g"))(theta) == 0
    S = PolynomialRing(L, "t")
    t0 = S.gen()
    other = S(pol) // (t0 - w)
    J = S.quotient(other, "t")
    t = J.gen()

    def elt(name):
        return L(R(data(name)[4:-7]))

    def vec(name):
        return vector(L, [L(R(q)) for q in data(name)[5:-8].split(",")])

    def pencil(name):
        return matrix(L, 4, 4, [QQ(x) for x in data(name)[1:-1].replace(";", ",").split(",")])

    def ev(v):
        return sum(t**i * a for i, a in enumerate(v))

    A, B = pencil("ma"), pencil("mb")
    M = 98299*B + (47559-theta)*A
    tangent = vec("ll")
    ell = tangent / elt("a0")
    mu = vec("m0")
    d, e = vec("aa"), vec("bb")
    gamma = elt("gamma0")
    # The four radicands have even vertical orders at every good place.
    content = L.ideal(list(tangent)) / L.ideal(elt("a0"))
    assert all(p.smallest_integer() == 2 or v % 2 == 0 for p, v in content.factor())

    # Compute the linear form nu with mu^2 = ell*nu on the cone.
    col = vector(L, [1/ell[0], 0, 0, 0])
    c = mu[:3]*M[:3, :3].inverse()*mu[:3]
    X = mu.column()*mu.row() - c*M
    nu = 2*X*col - (col*X*col)*ell
    assert 2*X == nu.column()*ell.row() + ell.column()*nu.row()

    def sq(a, b, l, m, n):
        return a*a*l + 2*a*b*m + b*b*n

    own = sq(d[0], e[0], ell, mu, nu)
    other_ell, other_mu, other_nu = [v.apply_map(lambda x: ev(x.list()))
                                      for v in (ell, mu, nu)]
    a, b = ev(d[1:]), ev(e[1:])
    rest = sq(a, b, other_ell, other_mu, other_nu)
    Y = PolynomialRing(L, "z", 4, order="degrevlex")
    z = vector(Y.gens())
    ideal = Y.ideal(z*A*z, z*B*z)
    mon = vector([z[i]*z[j] for i in range(4) for j in range(i, 4)])
    q = vector(L, [QQ(x) for x in data("qvec")[1:-1].split(",")])*mon

    def red(f):
        return Y(f).reduce(ideal)

    def conjugates(v):
        return sum(z[i]*v[i].matrix().change_ring(Y) for i in range(4))

    assert red(q*q) and red((ell*z)*conjugates(other_ell).det() - q*q) == 0
    m = conjugates(rest)
    g0 = 2*((own*z)**2 + (m*m).trace()) - (own*z + m.trace())**2
    g1 = ((d[0]*ell + e[0]*mu)*z)*conjugates(a*other_ell + b*other_mu).det()
    rhs = red(g0*q + 8*g1)

    # Divide by q in the homogeneous coordinate ring. Recover the rank-one
    # representative by linearising the 2 by 2 minors in two unknowns.
    rows = [red(q*u) for u in mon] + [rhs]
    mons = sorted(set(sum([p.monomials() for p in rows], [])))
    relations = matrix(L, [[p.monomial_coefficient(y) for y in mons] for p in rows])
    v = next(r for r in relations.left_kernel().basis() if r[-1])
    f = -(v[:-1]*mon)/v[-1]
    N = matrix(L, 4, 4, lambda i, j: f.monomial_coefficient(z[i]*z[j])/(1 if i == j else 2))

    def minors(M):
        return vector(L, [M[i,j]*M[r,s] - M[i,s]*M[r,j]
                          for i in range(4) for r in range(i)
                          for j in range(4) for s in range(j)])

    def mix(U, V):
        return minors(U + V) - minors(U) - minors(V)

    test = matrix(L, [minors(N), mix(N,A), mix(N,B), minors(A), minors(B), mix(A,B)])
    assert test.rank() == 5
    coeff = test.left_kernel().basis()[0]
    D = N + coeff[1]*A + coeff[2]*B
    assert D.rank() == 1 and red(q*(z*D*z)) == rhs
    print("Oriented product and rank-one norm identities verified")

    # Exclude two zero sheets in a single fibre. The tests for all ordered
    # pairs of distinct roots are over a split residue field.
    k = GF(13873)
    roots = pol.roots(k, multiplicities=False)
    assert len(roots) == 4

    def at(v, y):
        return sum(k(v[j])*y**j for j in range(4))

    Ak = A.apply_map(lambda v: at(v, roots[0]))
    Bk = B.apply_map(lambda v: at(v, roots[0]))
    s = PolynomialRing(k, "s").gen()
    for u in roots:
        def reduce_l(v):
            return at(v, u)

        for j in roots:
            if j == u:
                continue

            def reduce_j(v):
                return sum(reduce_l(v.lift()[i])*j**i for i in range(3))

            row = own.apply_map(reduce_l) - rest.apply_map(reduce_j)
            W = matrix(k, [D.row(0).apply_map(reduce_l), row]).right_kernel().basis_matrix()
            assert W.nrows() == 2
            y = W[0] + s*W[1]
            assert W[1]*Ak*W[1] or W[1]*Bk*W[1]
            assert (y*Ak*y).gcd(y*Bk*y).degree() == 0
    print("No colliding zeros over the norm hyperplane")
    factors = L.ideal(D.list()).factor()
    negative = []
    for prime, v in factors:
        if prime.smallest_integer() in (2, 431, 3643, 98299):
            continue
        assert v % 4 == 0
        if v % 8 and not prime.residue_field()(gamma).is_square():
            negative.append(prime.norm())
    assert sorted(negative) == [5, 191, 109**2]
    print("Negative good symbols at norms 5, 109^2, 191. Global product -1.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(gp(SETUP + CURVE + PENCIL + LIFT + WITNESS, stack="512M"))
    verify_geometry()
