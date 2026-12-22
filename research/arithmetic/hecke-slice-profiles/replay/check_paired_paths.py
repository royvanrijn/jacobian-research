"""Exact local certificates for HECKE_PAIRED_PATHS.md.

Python 3 and PARI/GP. No analytic ranks, class-group heuristics or BSD inputs.
"""
from functools import reduce
from operator import xor

from check_selmer_line import COMMON, gp


LOCAL = r"""
E=ellinit([1,-1,1,-9,-8]); u=13-6*y;
g=x^3-3*x^2/4-17*x/2-31/4; a=(3*y^2+7*y)/8;
require(ellglobalred(E)[1]==431 && E.disc==-431,"model");
require(4*g==elldivpol(E,2)&&subst(g,x,Mod(a,K.pol))==0,"division field");
require(valuation(poldisc(g),431)==1,"one double root at 431");
aa=apply(t->subst(a,y,t),roots);
sq(t)={
  my(v=valuation(t,2));
  require(v%2==0&&padicprec(t,2)>=v+3,"dyadic valuation or precision");
  lift(t/2^v)%8
};
xx=[0,2,6]; R=matrix(3,3,i,j,sq(xx[i]-aa[j]));
require(R==[7,5,3;1,5,5;5,5,1],"dyadic Kummer triples");
require(prod(i=1,3,issquare(subst(g,x,xx[i])+O(2^30))),"dyadic points");
require(#Set(vector(8,k,vector(3,j,prod(i=1,3,if(bittest(k-1,i-1),R[i,j],1))%8)))==8,"dyadic independence");
require(bits(u)[2]==1,"unit excluded");
getz(q)={
  my(pp=idealprimedec(K,q),v=lift(nfbasistoalg(K,bnfisprincipal(K,pp[1])[2])));
  require(isprime(q)&&gcd(q,862)==1&&#pp==2&&pp[1].f==1&&pp[2].f==2,"transposition");
  v*=sign(nfeltnorm(K,v))*q;
  if(bits(v)[2],v*=u);
  require(nfeltnorm(K,v)==q^4 && idealval(K,v,pp[1])==2 && idealval(K,v,pp[2])==1,"support");
  require(denominator(nfalgtobasis(K,v))==1&&dy(v)[2]%4==1,"integrality and dyadic condition");
  v
};
bit(q,z)={
  my(t=nfmodpr(K,z,idealprimedec(K,q)[2]));
  require(t!=0,"nonzero evaluation");
  !issquare(t)
};
entry(q,p,z)={
  if(q!=p,return(bit(q,z)));
  my(t=lift(polrootsmod(K.pol,q)[1]));
  (bit(q,z/q)+bit(q,subst(a,y,t)-a))%2
};
w=12+5*y-y^2;
require(nfeltnorm(K,w^2-329)==2027 && isprime(2027),"sextic norm");
rt=sqrt(329+O(2^48));
localcheck(s)={
  my(t=apply(r->subst(w,y,r)+s,roots));
  require(prod(i=1,3,valuation(t[i],2)==0),"dyadic units");
  my(v=prod(i=1,3,t[i]));
  require(sq(v*t[2]*subst(u,y,roots[2]))%4==1,"projected class");
  vector(3,i,sq(t[i]))
};
require(Set([localcheck(rt),localcheck(-rt)])==Set([[7,7,5],[1,1,7]]),"sextic readings");
rungraph(first,last,expected,dense)={
  my(Q=[2027,947,7,47,first,last],Z=apply(getz,Q));
  my(D=vector(3,i,Q[2*i-1]*Q[2*i]));
  require(#Set(Q)==6&&D==[1919569,329,first*last],"radicands");
  for(i=1,3,
    require(D[i]%8==1&&kronecker(D[i],431)==1,"split at original places");
    for(j=1,6,if((j+1)\2!=i,require(kronecker(D[i],Q[j])==1,"split outside own block"))));
  my(M=matrix(6,6,i,j,entry(Q[i],Q[j],Z[j])));
  my(H=matrix(6,6,i,j,abs(i-j)==1));
  H[2,5]=dense; H[5,2]=dense;
  require(M==H,"all oriented graph entries");
  for(mask=1,7,
    my(I=select(i->bittest(mask,(i-1)\2),[1..6]));
    require(matrank(Mod(vecextract(M,I,I),2))==#I,"rational twist matrix"));
  for(i=5,6,
    my(q=Q[i],s=lift(sqrt(Mod(329,q))),v=bit(q,(w+s)*u),v2=bit(q,(w-s)*u));
    require(v==v2,"the two residues agree");
    if(i==6,require(v==expected,"endpoint bit")));
  print(if(dense,"triangular ","path "),Q,"   D = ",D,"   bit = ",expected);
};
rungraph(331,20939,1,0)
rungraph(331,23011,0,0)
rungraph(883,209939,1,1)
rungraph(883,75707,0,1)
"""


def require(condition):
    if not condition:
        raise ArithmeticError("invalid graph identity")


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in basis:
                basis[i] = row
                break
            row ^= basis[i]
    return len(basis)


def inverse(rows, mask):
    """Inverse of a principal submatrix, padded by zeros."""
    n = len(rows)
    active = [i for i in range(n) if mask >> i & 1]
    a = [(row & mask) | (1 << (i+n)) for i, row in enumerate(rows)]
    for i in active:
        j = next(j for j in active if j >= i and a[j] >> i & 1)
        a[i], a[j] = a[j], a[i]
        for j in active:
            if j != i and a[j] >> i & 1:
                a[j] ^= a[i]
    return [a[i] >> n if i in active else 0 for i in range(n)]


def subspaces(r):
    """Unique recursion by intersection with the coordinate hyperplane."""
    if not r:
        yield (0,)
        return
    for sub in subspaces(r-1):
        yield sub
        for v in range(1 << (r-1), 1 << r):
            if all(v <= v ^ t for t in sub):
                yield sub + tuple(v ^ t for t in sub)


def vecmul(m, v):
    return sum(((row & v).bit_count() & 1) << i for i, row in enumerate(m))


def check_leaf_forms(rows, inv):
    """Check (4) on all column pairs for all the quadratic steps."""
    n = len(rows)
    masks = [sum(3 << (2*i) for i in range(n//2) if m >> i & 1)
             for m in range(1 << (n//2))]
    for j, b in enumerate(masks):
        for i in range(j):
            a = masks[i]
            p = [x ^ y for x, y in zip(inv[i], inv[j])]
            mp = [vecmul(rows, x) for x in p]
            require(rank(p) == (a ^ b).bit_count())
            for l, z in enumerate(p):
                require(not z & ~(a | b) and not mp[l] & (a & b))
                for k, w in enumerate(p):
                    form = (mp[l] & w & a & ~b) ^ (z & mp[k] & b & ~a)
                    require(form.bit_count() % 2 == (w >> l & 1))


def check_doublings():
    """Compare (5) with the groups 2^(j-1) D^perp modulo D by enumeration."""
    # Direct sum of hyperbolic planes of exponents two, four and eight.
    from itertools import product
    orders = [2, 2, 4, 4, 8, 8]
    def pack(v):
        return sum(x << (3*i) for i, x in enumerate(v))
    def swap(x):
        return ((x & 21) << 1) | ((x & 42) >> 1)
    def parity(v):
        return sum((x & 1) << i for i, x in enumerate(v))
    def socle(d):
        return pack([m//2 if d >> i & 1 else 0 for i, m in enumerate(orders)])
    # Cache the image of each parity fibre for each power of two.
    images = [[set() for _ in range(64)] for _ in range(3)]
    for v in product(*(range(m) for m in orders)):
        for s in range(3):
            images[s][parity(v)].add(pack([(x << s) % m for x, m in zip(v, orders)]))
    for sub in subspaces(6):
        dual = [v for v in range(64)
                if all((v & swap(t)).bit_count() % 2 == 0 for t in sub)]
        for s in range(3):
            im = set().union(*(images[s][v] for v in dual))
            actual = len(im) // sum(socle(t) in im for t in sub)
            allowed = [t for t in sub if t % (1 << (2*s)) == 0]
            beta = [sum(((x & swap(y) & (3 << (2*s))).bit_count() % 2) << j
                        for j, y in enumerate(allowed)) for x in allowed]
            require(actual * len(allowed)**2 == 1 << (sum(max(0, m.bit_length()-1-s)
                                                           for m in orders) + rank(beta)))


def check_graphs(r, dense):
    n = 2*r
    edges = [(2*i+1, 2*j) for i in range(r) for j in range(i, r)
             if dense or j <= i+1]
    # The internal edge is always present, indices 2i and 2i+1.
    rows = [0]*n
    for i, j in edges:
        rows[i] |= 1 << j
        rows[j] |= 1 << i
    inv = []
    for m in range(1 << r):
        matrix = inverse(rows, sum(3 << (2*i) for i in range(r) if m >> i & 1))
        expected = [0]*n
        for i in range(r):
            for j in range(i, r):
                word = (m >> i) & ((1 << (j-i+1))-1)
                pattern = (1 | (1 << (j-i))) if dense else (1 << (j-i+1))-1
                if word == pattern:
                    expected[2*i] ^= 1 << (2*j+1)
                    expected[2*j+1] ^= 1 << (2*i)
        require(matrix == expected)
        inv.append(matrix)
    check_leaf_forms(rows, inv)
    count = failures = 0
    for sub in subspaces(r):
        if len(sub) == 1:
            continue
        count += 1
        omega = [reduce(xor, (inv[m][i] for m in sub)) for i in range(n)]
        failures += not any(omega)
        if len(sub) == 1 << r:
            require(rank(omega) == 2 and omega[0] == 1 << (n-1))
    require(not dense or not failures)
    return count, failures


def elementary(bit):
    # The two signed edges of the octic step have binary length 8 each.
    common = 4-bit
    lengths = [24, 16-2*common, 2, 0, 0]
    return tuple(a-2*b+c for a, b, c in zip(lengths, lengths[1:], lengths[2:]))


if __name__ == "__main__":
    output = gp(COMMON + LOCAL)
    require(output.count("bit = 0") == output.count("bit = 1") == 2)
    print(output)
    check_doublings()
    print("doubling formula for all 2825 subspaces of the mixed six-dimensional socle")
    for r in range(1, 7):
        a, misses = check_graphs(r, False)
        b, _ = check_graphs(r, True)
        require(a == b)
        print(f"{r} directions, {b} nonzero subspaces, top vanishes on {misses} paths and 0 dense cases")
    require(elementary(1) == (6, 6, 2) and elementary(0) == (10, 4, 2))
    print("multiplicities at 2,4,8 for endpoint bits 1 and 0:", elementary(1), elementary(0))
