"""Finite algebra for HECKE_EQUAL_FOUR.md and HECKE_SHA_EXPONENT.md.

Python 3.12 and PARI/GP 2.15.4. The fields are existence results. No synthetic
matrix in this file is a numerical Selmer calculation on a chosen extension.
"""
from itertools import product
from math import factorial


def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            i = x.bit_length()
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def v2(x):
    return (x & -x).bit_length() - 1 if x else 1000


def smith(A, modulus=1 << 12):
    """Smith valuations over the indicated finite binary DVR quotient."""
    a = [[u % modulus for u in row] for row in A]
    ans = []
    while a:
        v, i, j = min((v2(x), i, j) for i, row in enumerate(a)
                      for j, x in enumerate(row))
        if v >= v2(modulus):
            break
        ans.append(v)
        p = a.pop(i)
        inv = pow(p[j] >> v, -1, modulus)
        p = [(x * inv) % modulus for x in p]
        for row in a:
            d = row[j] >> v
            row[:] = [(x - d * y) % modulus for x, y in zip(row, p)]
            assert row.pop(j) == 0
    return ans


def mobius(a):
    t = list(a)
    for i in range(len(t).bit_length() - 1):
        for j in range(len(t)):
            if j & 1 << i:
                t[j] -= t[j ^ (1 << i)]
    return t


def hadamard(a):
    t = list(a)
    for i in range(len(t).bit_length() - 1):
        for j in range(len(t)):
            if j & 1 << i:
                k = j ^ (1 << i)
                t[k], t[j] = t[k] + t[j], t[k] - t[j]
    return t


def exponent(r, monomials):
    # f/4 = 1 + 2 sum z_D. Invert on characters, then use Walsh inversion
    # directly in the group basis, independently of the valuation proof.
    u = [1 + 2 * sum(j & m == m for m in monomials) for j in range(1 << r)]
    vals = hadamard([pow(x, -1, 1 << (r + 3)) for x in u])
    return r + 2 - min(map(v2, vals))


def denominator_tests():
    for a in range(2):
        matrix = [[4 * (i == j) + 2 * a * (-1)**((i ^ j).bit_count())
                   for i in range(4)] for j in range(4)]
        assert smith(matrix) == ([1, 2, 2, 3] if a else [2] * 4)
    for r in range(1, 16):
        d, k = max((min(2*k, r-k) - v2(factorial(k)), k) for k in range(r+1))
        if r == 1 or d > last:
            blocks = [] if d == 0 else [7 << (3*i) for i in range(k)]
            if blocks and r == 3*k-1:
                blocks[-1] = 3 << (3*(k-1))
        assert exponent(r, blocks) == d + 2
        if r <= 4:
            masks = [u for u in range(1 << r) if u.bit_count() in (2, 3)]
            top = max(exponent(r, [u for u, t in zip(masks, bits) if t])
                      for bits in product(range(2), repeat=len(masks)))
            assert top == d + 2
        last = d
    print("Both degree-four Smith forms, all pair/triple words through r=4,"
          " extremisers through r=15 OK")


def face_tests():
    # Build f directly on the extended cube with the quadratic survival
    # pattern 4 (1-b)(1-c) + 8 times any binary polynomial of degree <= 3.
    r = 5
    n = 1 << r
    pairs = [i for i in range(n) if i.bit_count() == 2]
    triples = [i for i in range(n) if i.bit_count() == 3]
    rows = []
    for m in range(4*n):
        if m.bit_count() > 3:
            continue
        vals = [4 * (j < n) + 8 * (1 + int(j & m == m)) for j in range(4*n)]
        diff = mobius(vals)
        assert all(x % (1 << j.bit_count()) == 0 for j, x in enumerate(diff))
        coeff = [x >> j.bit_count() for j, x in enumerate(diff)]
        B, C, BC = [mobius([x // 8 for x in vals[j*n:(j+1)*n]]) for j in (1, 2, 3)]
        assert all((B[j] + C[j] + BC[j] - coeff[j]//2) % 2 == 0 for j in pairs)
        assert all((B[j] - coeff[j]) % 2 == 0 for j in triples)
        rows.append(sum((coeff[j] >> (3 - j.bit_count()) & 1) << i
                        for i, j in enumerate(pairs + triples)))
    assert rank([u ^ rows[0] for u in rows]) == len(pairs + triples)
    print("Two auxiliary directions, integral differences and 20 independent bits OK")


def tree_test(r):
    # One component. There are two disjoint copies in the construction.
    n = 1 << r
    rows = [0] * (2*n - 1)
    for d in range(1, n):
        w = n - 1 + d
        parent = d ^ (1 << (d.bit_length() - 1))
        for v in (parent, d):
            rows[w] |= 1 << v
            rows[v] |= 1 << w
    kernels = []
    for i in range(n):
        live = 1
        for d in range(1, n):
            if i & (1 << (d.bit_length() - 1)):
                live |= (1 << d) | (1 << (n - 1 + d))
        mat = [a & live for v, a in enumerate(rows) if live >> v & 1]
        z = sum(1 << j for j in range(n) if i & j == j)
        assert z & live == z and all((a & z).bit_count() % 2 == 0 for a in mat)
        assert rank(mat) == len(mat) - 1
        kernels.append(z)
    assert rank(kernels) == n


def pentagon():
    # root,w1,v1,v2,w2 in cyclic order
    rows = [(1 << ((i-1) % 5)) | (1 << ((i+1) % 5)) for i in range(5)]
    supports = [1, 7, 25, 31]
    lines = []
    for live in supports:
        vectors = [z for z in range(1, 32) if z & live == z
                   and all((a & z).bit_count() % 2 == 0 for j, a in enumerate(rows)
                           if live >> j & 1)]
        assert len(vectors) == 1
        lines += vectors
    assert lines == [1, 5, 9, 31] and rank(lines) == 4
    for block, other in [(1, 2), (2, 1)]:
        def evaluate(z):
            return sum(((a & z).bit_count() % 2) << j for j, a in enumerate(rows)
                       if supports[block] >> j & 1 and j)
        assert rank([evaluate(lines[i]) for i in (0, other)]) == 2
        for i in (0, other):
            live = supports[block | i]
            assert live.bit_count() - rank([a & live for j, a in enumerate(rows)
                                            if supports[i] >> j & 1]) == 2
    print("Both pentagon kernels, strict traces and relaxed dimensions OK")


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) % 16 for col in zip(*b)]
            for row in a]


def add(a, b, s):
    return [[(x + s*y) % 16 for x, y in zip(u, v)] for u, v in zip(a, b)]


def action():
    def matrix(f):
        return [[f(i, j) % 16 for j in range(8)] for i in range(8)]
    one = matrix(lambda i, j: int(i == j))
    g = matrix(lambda i, j: (-1)**(i >> 2) * (i == j))
    h = matrix(lambda i, j: (-1)**(i >> 1 & 1) * (i == j) + 8 * (i ^ j == 6))
    pairing = matrix(lambda i, j: (-1)**i * (i ^ j == 1))
    assert mul(g, h) == mul(h, g)
    for a in (g, h, mul(g, h)):
        assert mul(a, a) == one
        assert mul(mul(list(zip(*a)), pairing), a) == pairing
        for s in (-1, 1):
            image = smith(add(one, a, s), 16)
            assert image == [1]*4 + ([3]*4 if a == mul(g, h) else [])
    for s, t in product((-1, 1), repeat=2):
        assert smith(mul(add(one, g, s), add(one, h, t)), 16) == [2, 2]
    print("Integral action mod 16, pairing, six relative and four rational traces OK")



def arithmetic_seed():
    # The roots here are the already ramified primes 73 and 239. Start
    # at E with all ten places unramified. Numbers are in the power basis.
    from check_selmer_line import COMMON, gp
    script = COMMON + r"""
Q=[73,239,4649,16033,24793,90617,595097,3278129,14427977,46439297];
W=[[657,-292,0],[-3107,478,478],[-516039,37192,92980],[-561155,352726,-32066],[22140149,7289142,-8082518],[14226869,-17942166,5255786],[188645749,-120209594,15472522],[-1714461467,-124568902,426156770],[136907073753,-23315610832,-18410098652],[2461282741,-6965894550,4179536730]];
Z=apply(w->Polrev(w,y),W); P=apply(q->idealprimedec(K,q),Q);
E=ellinit([1,-1,1,-9,-8]); a=(3*y^2+7*y)/8; delta=3*a^2-3*a/2-17/2;
require(E.disc==-431&&subst(elldivpol(E,2),x,Mod(a,K.pol))==0,"division root");
M=matrix(10,10);
{
  for(j=1,2,
    my(c=[j,j+2,j+4,j+8,j+6,j]);
    for(k=1,5,M[c[k],c[k+1]]=1;M[c[k+1],c[k]]=1));
  for(i=1,10,
    my(q=Q[i],p=P[i],z=Z[i]);
    require(isprime(q)&&#p==2&&p[1].f==1&&p[2].f==2,"transposition");
    require(nfeltnorm(K,z)==q^4&&idealval(K,z,p[1])==2&&idealval(K,z,p[2])==1,"norm and support");
    require(bits(z)==[0,0,0]&&nfmodpr(K,13-6*y,p[2])^((q^2-1)/2)==1,"strict vertex");
    require(nfmodpr(K,delta,p[1])^((q-1)/2)==1,"split obstruction");
    for(j=1,10,
      my(t=nfmodpr(K,Z[j]/if(i==j,q,1),p[2]));
      require(t^((q^2-1)/2)==(-1)^M[i,j],"edge")));
}
D=vector(2,i,prod(j=1,4,Q[4*i-2+j]));
require(D==[167460775984153177,1307088154233503120719119697],"block products");
{
  for(i=1,2,
    require(D[i]%8==1&&prod(j=1,4,kronecker(D[i],[73,239,431,19417][j])==1),"old places");
    require(prod(j=1,4,kronecker(D[i],Q[4*(3-i)-2+j])==1),"cross splitting"));
  setrand(1);
  for(i=1,3,
    my(d=if(i==3,D[1]*D[2],D[i]),s=ellrank(elltwist(E,-17447*19417*d)));
    require(s[2]==2&&s[3]==0,"two-Selmer and first pairing"));
}
print("Two arithmetic pentagons and three zero first forms OK")
"""
    result = gp(script, "384M")
    if result != "Two arithmetic pentagons and three zero first forms OK":
        raise RuntimeError(result)
    print(result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    denominator_tests()
    face_tests()
    for height in range(1, 9):
        tree_test(height)
    print("Tree kernel incidences and independence through r=8 OK")
    pentagon()
    action()
    arithmetic_seed()
