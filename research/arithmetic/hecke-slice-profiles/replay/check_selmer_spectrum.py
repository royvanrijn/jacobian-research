"""Finite checks for HECKE_SELMER_SPECTRUM.md, using Python and PARI/GP."""
from itertools import combinations, product

from check_selmer_line import COMMON, gp


def require(test):
    if not test:
        raise AssertionError("Selmer spectrum check failed")


def span(rows):
    out = {0}
    for row in rows:
        out.update([x ^ row for x in out])
    return frozenset(out)


def matrices():
    # 2-by-2 matrices in row order, entries in ascending bit positions.
    def mul(x, y):
        return sum((sum((x >> (2*i+k) & 1) * (y >> (2*k+j) & 1)
                        for k in range(2)) % 2) << (2*i+j)
                   for i, j in product(range(2), repeat=2))

    gl = {x for x in range(16) if 9 in {mul(x, y) for y in range(16)}}
    require(len(gl) == 6 and len(span(gl)) == 16)
    for x in set(range(1, 16)) - gl:
        if (x & 1) == x >> 3:
            orbit = {mul(mul(g, x), h) for g, h in product(gl, repeat=2)
                     if mul(g, h) == 9}
            require(len(orbit) == 3 and all(a ^ b in gl for a, b in combinations(orbit, 2)))
    print("ordered bases span all matrices, nilpotent sums invertible")


def selectors():
    tested = 0
    for k in range(6):
        for x, y in product(range(1 << k), repeat=2):
            # Solve T v = last standard vector. The test uses actual row
            # equations, including the empty product k=0.
            rows = [(1 << j) | (((x ^ y) >> j & 1 ^ 1) << (j+1))
                    for j in range(k)] + [1 << k]
            solutions = [v for v in range(1 << (k+1))
                         if all((v & row).bit_count() % 2 == (i == k)
                                for i, row in enumerate(rows))]
            require(len(solutions) == 1 and (solutions[0] & 1) == (x == y))
            tested += 1
    print(tested, "ordered label tests through five bits")


def local_ranges():
    # All Lagrangians for q(u,f) = f(u) in dimension six.
    singular = {x for x in range(64) if ((x >> 3) & x).bit_count() % 2 == 0}
    lag = {w for triple in combinations(singular - {0}, 3)
           if len(w := span(triple)) == 8 and w <= singular}
    require(len(lag) == 30)
    c = frozenset(range(8))

    def meet(x, y):
        return len(x & y).bit_length() - 1

    tested = 0
    for y, yy in product(lag, repeat=2):
        got = set()
        for z in lag:
            codim = meet(z, frozenset(i << 3 for i in range(8)))
            for free in range(codim % 2, 7, 2):
                got.add((free + meet(y, z), free + meet(yy, z)))
        for i, j in product(range(7), repeat=2):
            expected = (i % 2 == meet(c, y) % 2 and j % 2 == meet(c, yy) % 2
                        and abs(i-j) <= 3 - meet(y, yy))
            require(((i, j) in got) == expected)
            tested += 1
    print(tested, "ordered local dimension tests")


EXAMPLE = r"""
E=ellinit([1,-1,1,-9,-8]); u=13-6*y; a=(3*y^2+7*y)/8;
g=x^3-3*x^2/4-17*x/2-31/4;
require(ellglobalred(E)[1]==431 && E.disc==-431,"model");
require(4*g==elldivpol(E,2)&&subst(g,x,Mod(a,K.pol))==0,"division field");
require(valuation(poldisc(g),431)==1,"one double root at 431");
sq(t)={my(v=valuation(t,2));require(v%2==0&&padicprec(t,2)>=v+3,"dyadic precision");lift(t/2^v)%8};
xx=[0,2,6]; R=matrix(3,3,i,j,sq(xx[i]-subst(a,y,roots[j])));
require(R==[7,5,3;1,5,5;5,5,1],"dyadic Kummer triples");
require(prod(i=1,3,issquare(subst(g,x,xx[i])+O(2^30))),"dyadic points");
require(#Set(vector(8,k,vector(3,j,prod(i=1,3,if(bittest(k-1,i-1),R[i,j],1))%8)))==8,"dyadic independence");
require(bits(u)[2]==1,"unit excluded");
P=[41,479,4787]; Q=[1657,353,569]; D=140359756249;
require(D==prod(i=1,3,P[i])*1493 && D%8==1 && kronecker(D,431)==1,"twist");
for(i=1,3,require(isprime(P[i])&&#polrootsmod(K.pol,P[i])==3,"split prime"));
for(i=1,4,q=concat(Q,1493)[i];require(isprime(q)&&polisirreducible(Mod(1,q)*K.pol),"cycle"));
for(i=1,3,require(Q[i]%8==1&&kronecker(Q[i],431)==1,"local square"));
require(matrix(3,3,i,j,kronecker(Q[i],P[j]))==matrix(3,3,i,j,1-2*(i==j)),"labels");
unit_square(t,p)={require(valuation(t,p)==0 && padicprec(t,p)>=1,"unit precision");issquare(t)};
local_check(z,p,q)={
  my(rs=polrootspadic(K.pol,q,8),zz=apply(w->subst(z,y,w),rs),rr=apply(w->subst(a,y,w),rs));
  my(v=apply(w->valuation(w,q),zz));
  if(p!=q,
    for(i=1,3,require(unit_square(zz[i],q),"off block"));return(0));
  require(Vec(vecsort(v))==[0,1,1],"support");
  my(j=select(i->v[i]==0,[1,2,3])[1]);
  for(i=1,3,if(i!=j,require(unit_square(zz[i]/(D*(rr[j]-rr[i])),q),"torsion Kummer")));
  j
};
test_prime(p)={
  my(pp=idealprimedec(K,p),js=List());
  for(j=1,2,
    my(I=idealdiv(K,p,pp[j]),z=lift(nfbasistoalg(K,bnfisprincipal(K,I)[2])));
    z*=sign(nfeltnorm(K,z));if(bits(z)[2],z*=u);
    require(nfeltnorm(K,z)==p^2&&denominator(nfalgtobasis(K,z))==1,"norm and integrality");
    require(dy(z)[2]%4==1,"dyadic image");
    for(i=1,3,if(p==P[i],listput(js,local_check(z,p,p)),local_check(z,p,P[i])));
    print(p,"  ",z)
  );
  require(js[1]!=js[2],"independent inertia")
};
for(i=1,3,test_prime(P[i]));
print("six independent cubic classes");
"""


if __name__ == "__main__":
    matrices()
    selectors()
    local_ranges()
    result = gp(COMMON + EXAMPLE)
    require(result.endswith("six independent cubic classes"))
    print(result)
