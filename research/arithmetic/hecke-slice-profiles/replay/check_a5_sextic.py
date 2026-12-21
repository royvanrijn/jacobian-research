"""Prime 1628697788147. Run sage -python check_a5_sextic.py with gp on PATH.

See HECKE_ICOSAHEDRAL_FIVE.md for the sextic comparison and the proof
of the explicit bound. PARI's bnf only proposes units and ideal relations.
"""
import json
from itertools import permutations
from subprocess import run

from sage.all import GF, QQ, ZZ, RealIntervalField, matrix, pari, vector
from check_a5_integral import R, roots

p = ZZ(1628697788147)
P = R([12448279680, -219860368, 4125716, -16856, -1, 1])
A = R([-79204608, 40558536, -3355698, 42937, 3121, -1, 1])
I = RealIntervalField(100)


def module():
    """Identify the heart of the six-letter permutation module over F2."""
    from sage.all import SL
    k = GF(4, "a")
    group = list(SL(2, k))
    fives = list({frozenset(g**i for i in range(5))
                  for g in group if g.order() == 5})
    assert len(group) == 60 and len(fives) == 6

    def image(g, i):
        return fives.index(frozenset(g * h * ~g for h in fives[i]))

    def pair(i, j):
        b = [int(a in (i, j)) for a in range(6)]
        return tuple(v ^ b[4] for v in b[:4])

    orbit = [(pair(image(g, 0), image(g, 5)), g.matrix()) for g in group]
    stab = [g for w, g in orbit if w == pair(0, 5)]
    v = next(x for x in k**2 if x and all(g*x == x for g in stab))
    table = {w: g*v for w, g in orbit}
    assert len(table) == 15 and len(set(tuple(x) for x in table.values())) == 15
    assert all(table[w] == g*v for w, g in orbit)
    assert all(table[w] == sum((table[pair(i, 5)] for i in range(4) if w[i]),
                               vector(k, [0, 0])) for w in table)
    print("Six letters, augmentation kernel modulo constants is the natural binary module")


def fields():
    assert p.is_prime() and p % 4 == 3 and P.is_irreducible()
    assert pari(P).nfdisc() == pari(A).nfdisc() == p**2
    assert len(P.real_roots()) == 1 and len(pari(P).polrootspadic(2, 20)) == 5
    assert sorted((int(t[2]), int(t[3])) for t in pari(P).nfinit().idealprimedec(p)
                  ) == [(1, 1), (2, 1), (2, 1)]
    # For each complementary pair take the cycle containing edge 01.
    r = roots(P, 384)
    T = R.change_ring(r[0].parent()).gen()
    poly = T**0
    for u in permutations(range(1, 5)):
        if u[0] > u[-1] or 1 not in (u[0], u[-1]):
            continue
        i = (0,) + u
        poly *= T - (2*sum(r[i[j]]*r[i[j-1]] for j in range(5)) - P[3])**2
    F = R([c.real().unique_integer() for c in poly.list()])
    assert F.degree() == 6 and F.is_irreducible() and A.is_irreducible()
    assert pari(F).nfisisom(pari(A)) != 0
    print("A5, signature (1,2), split at 2, D_p = I_p = C2, sextic verified")


def gp(code):
    result = run(["gp", "-fqs", "1024M"], text=True, capture_output=True,
                 input=f"default(nbthreads,1);\nA={A};\n" + code, check=True)
    if result.stderr:
        raise RuntimeError(result.stderr[:800])
    return result.stdout.strip()


def witnesses():
    data = gp("""
B=bnfinit(A,1);
if(#B.gen!=2 || #B.fu!=3,error("need two ideals and three units"));
G=apply(t->bnfisprincipal(B,idealpow(B,t,2),3)[2],B.gen);
for(i=1,2,if(idealhnf(B,G[i])!=idealpow(B,B.gen[i],2),error("ideal relation")));
for(i=1,3,if(denominator(nfalgtobasis(B,B.fu[i]))!=1||abs(nfeltnorm(B,B.fu[i]))!=1,error("unit")));
U=concat(concat([-1],Vec(B.fu)),apply(t->nfbasistoalg(B,t),G));
M=matrix(0,6);
{
forprime(l=3,17,
  V=idealprimedec(B,l);
  for(i=1,#V,T=V[i];
    if(vecmin(apply(v->idealval(B,v,T)==0,U)),
      M=matconcat([M;Mat(vector(6,j,!issquare(nfmodpr(B,U[j],T))))]))));
}
if(matrank(Mod(M,2))!=6,error("square classes"));
for(i=1,3,print(Vec(lift(B.fu[i]))));
for(i=1,6,print(Vec(B.zk[i])));
""")
    polys = [R(list(reversed([QQ(t.strip()) for t in row[1:-1].split(",")])))
             for row in data.splitlines()]
    assert len(polys) == 9
    print("Six independent square classes including two verified ideal squares")
    return polys[:3], polys[3:]


def embeddings(units):
    rr = roots(A, 24000)
    real = [z for z in rr if z.imag().contains_zero()]
    pts = real + [z for z in rr if z.imag() > 0]
    assert len(real) == len(A.real_roots()) == 2 and len(pts) == 4
    # Interval Newton. The derivative box contains the average derivative
    # on the segment from the midpoint to the enclosed root.
    for j, z in enumerate(pts):
        for _ in range(5):
            c = z.parent()(z.center())
            deriv = A.derivative()(z)
            assert not deriv.contains_zero()
            z = c - A(c)/deriv
        pts[j] = z
    regulator = abs(matrix(I, [[I(abs(u(t)).log()) * w
                                for t, w in zip(pts, [1, 1, 2])]
                               for u in units]).det())
    assert 89980003007 < regulator < 89980003008
    assert regulator/(2*(48*I(2).log())**3) < 1300000
    print("Regulator of unit subgroup", regulator)
    return pts


def gram(pts, basis):
    def lower(t):
        values = [b(t) for b in basis]

        def entry(i, j):
            v = (values[i]*values[j].conjugate()).real()*2**320
            n = ZZ(v.center().round())
            assert abs(v-n) < 1
            return n - 8*int(i == j)

        return str(pari(matrix(ZZ, 6, 6, entry)))

    return "[" + ",".join(lower(t) for t in pts) + "]"


def saturate(units, basis, pts):
    # Use the same witnesses and integral basis as in the regulator calculation.
    output = gp("mm=" + gram(pts, basis) + ";\nXU=" + str(units)
                + ";\nZK=" + str(basis) + ";\n" + """
B=nfinit(A);
if(B.zk!=ZK || ZK[1]!=1,error("basis"));
cells=0;
{
forstep(i=-48,48,4,forstep(j=-48,48,4,
  U=matid(6);
  forstep(k=-48,48,4,
    s=[i,j,k,-(i+j)/2-k];
    H=sum(r=1,4,2^(192-2*s[r])*mm[r]);
    U=U*qflllgram(U~*H*U);
    G=U~*H*U;
    if(abs(matdet(U))!=1 || G!=G~ || vecmin(vector(6,a,matdet(G[1..a,1..a])))<=0,error("form"));
    W=G^-1;
    J=select(a->304*2^512*W[a,a]>=1,[1..6]);
    if(#J>1,error("unresolved box"));
    if(#J==1,
      v=U[,J[1]];
      if(abs(nfeltnorm(B,v))==1 && v!=matid(6)[,1] && v!=-matid(6)[,1],error("short unit")));
    cells++)))
}
print(cells);
powerbasis(l)={
  my(s=lcm(apply(poldegree,factormod(A,l)[,1])),Q=l^2,e=l^s-1,J=Mod(A,Q));
  return(Mat(vector(3,j,my(t=lift(lift(Mod(Mod(XU[j],Q),J)^e)));Colrev((t-1)/l,6))))
};
integralbasis(l)={
  my(e=lcm(apply(t->t.f,idealprimedec(B,l))),N=l^e-1,L=l^2);
  return(Mat(vector(3,j,
    my(t=nfalgtobasis(B,XU[j])%L,w=[1,0,0,0,0,0]~);
    for(i=1,#binary(N),w=nfeltmul(B,w,w)%L;if(bittest(N,#binary(N)-i),w=nfeltmul(B,w,t)%L));
    w[1]--;w/l)))
};
count=0;
{
forprime(l=3,1300000,
  D=if(B.index%l,powerbasis(l),integralbasis(l));
  if(denominator(D)!=1 || matrank(Mod(D,l))!=3,error("saturation at ",l));
  count++)
}
print(count);
""")
    cells, count = map(int, output.split())
    assert cells == 25**3 and count == int(pari(1300000).primepi())-1
    print("Regulator certified:", cells, "boxes and", count, "odd primes")


def residue():
    b = 14
    assert I(b).exp().unique_floor() == 1202604
    powers = json.loads(gp("""
B=nfinit(A);N=1202604;V=List();
{
forprime(q=2,N,
  dec=idealprimedec(B,q);
  for(j=1,#dec,
    n=q^dec[j].f;t=n;m=1;
    while(t<=N,listput(V,[t,m]);t*=n;m++)))
}
print(Vec(V));
"""))
    c = I(p).log()-3*I.euler_constant()-3*I.pi().log()-4*I(2).log()
    assert c < I("20.19")
    main = c*(I(2).log()+(1+I(-b).exp()).log())/b
    gamma = 2*I.pi()**2*(1/I(4)+1/I(3))/b**2
    constant = I(0)
    for i in range(100, 14000):
        x = I(i, i+1)/1000
        if i < 1000:
            constant -= (x/2).tanh()**2/(1000*x)
        else:
            constant += 1/((x/2).cosh()**2*1000*x)
    pole = constant+8*I(-b).exp()/b-I(b).log()
    assert main < I("1.001") and gamma < I(".062") and pole < I(".5")-I(b).log()
    alpha = I(4).log()
    total = I(0)
    for n, m in powers:
        x = I(n).log()
        bound = ((-alpha*x/b).exp()+alpha-1)/(b*(1+1/I(n)))
        total += (1-x*bound)/(n*m)
    cutoff = (8*I.pi()**2*16*89980003007/p).log()
    assert len(powers) == 93121
    assert total < I("5.1") and cutoff > I("4.24")
    assert main+gamma+pole+total < cutoff
    print(len(powers), "prime powers, correction bounded by", total)
    print("Log residue bounded by", (main+gamma+pole+total).upper(), "threshold", cutoff)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    module()
    fields()
    units, basis = witnesses()
    saturate(units, basis, embeddings(units))
    residue()
    print("2 <= sextic 2-rank <= 3, m_V = 1, e(A) = 5")
