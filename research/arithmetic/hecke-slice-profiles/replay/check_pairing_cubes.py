"""Finite tests for HECKE_PAIRING_CUBES.md. Use Python 3.12 and PARI/GP.

The first bits and the second bit at 19417 are arithmetic. The tables
of third bits below are formal. No third descent on a numerical sixteen-curve family is claimed.
"""
from collections import Counter
from itertools import combinations
from math import comb

from check_pairing_graph import BASE
from check_prime_pairing import BASE as PRIME_BASE, LOCAL, PENCIL
from check_selmer_line import check_pairings, gp


def contained(s, mask):
    return s & mask == s


def incidence(n):
    # Bit j of row i encodes whether the j-th monomial contributes at i.
    return [sum(1 << j for j in range(1 << n) if contained(j, i))
            for i in range(1 << n)]


def transform(rows, word):
    return sum(((mask & word).bit_count() % 2) << i
               for i, mask in enumerate(rows))


def four_blocks():
    rows = incidence(4)
    freq = Counter()
    seen = set()
    for vertices in range(0, 1 << 16, 2):  # value at the origin zero
        coeff = transform(rows, vertices)
        assert transform(rows, coeff) == vertices
        fourth = coeff >> 15
        # Independently take two differences and ask for an affine
        # reading in the two remaining directions. Test all six choices.
        for a, b in combinations((1, 2, 4, 8), 2):
            c, d = [z for z in (1, 2, 4, 8) if z != a and z != b]
            second = [sum((vertices >> (i | j)) & 1
                          for j in (0, a, b, a | b)) % 2
                      for i in (0, c, d, c | d)]
            assert sum(second) % 2 == fourth
        if not fourth:
            seen.add(coeff >> 1)
            freq[vertices.bit_count()] += 1
    assert seen == set(range(1 << 14))
    assert freq == Counter({w: comb(15, w) for w in range(0, 16, 2)})
    assert freq[14] == 15
    print("fourth difference zero:", len(seen), "of", 1 << 15,
          "origin-zero tables. Weights:", sorted(freq.items()))


def count_tests():
    for n in range(1, 9):
        rows = incidence(n)
        for t in range(1, n + 2):
            cols = sum(1 << i for i in range(1, 1 << n)
                       if i.bit_count() <= t)
            for i in range(1 << n):
                # Apply the Boolean transform twice on formal columns.
                out = 0
                bits = rows[i]
                while bits:
                    j = (bits & -bits).bit_length() - 1
                    out ^= rows[j] & cols
                    bits &= bits - 1
                assert out == (cols & (1 << i))
            cost = sum(sum(comb(n, d) for d in range(1, h + 1))
                       for h in range(1, t + 1))
            assert cost == sum(max(t + 1 - i.bit_count(), 0)
                               for i in range(1, 1 << n))
            if n == 4 and t <= 4:
                assert cost == (4, 14, 28, 43)[t - 1]
    # Degree-eight field. Pay for full survival to four, followed
    # by the height tests on the face containing the first block.
    assert 28 + sum(1 + i.bit_count() for i in range(8)) == 48
    # Translated face, including its variable origin. One prime
    # per direction suffices, with r+1 on the origin.
    for r in range(1, 9):
        cost = sum(r + 1 + i.bit_count() - max(1, i.bit_count()) + 1
                   for i in range(1 << r))
        assert cost == (r + 2) * (1 << r) - 1
        if r == 3:
            assert cost == 39
    print("incidence identities and two counts of the required tests agree")


QUADRATIC = r"""
f=3593*19417;
require(f==69765281 && isfundamental(f) && f%8==1,"quadratic field");
require(prod(i=1,#P,kronecker(f,P[i])==1),"old places split");
U=curve(3593); W=curve(19417);
require(ellrank(U)[3]==2,"first failure at 3593");
require(ellminimalmodel(elltwist(U,f))[1..5]==ellminimalmodel(W)[1..5],"twist identity");
print("3593, 19417: rational inputs and discriminant ",f)
"""


def quadratic_field():
    result = gp(PRIME_BASE + PENCIL + LOCAL + QUADRATIC)
    if not result.endswith("3593, 19417: rational inputs and discriminant 69765281"):
        raise ArithmeticError(result)
    print(result)


SMITH = r"""
blocks(r,m)={
  my(n=2^r,H=matrix(n,n,i,j,(-1)^hammingweight(bitand(i-1,j-1))),
     T=matrix(2*n,2*n,i,j,if((i+j)%2,0,H[(i+1)\2,(j+1)\2])),M=matrix(2*n,2*n),ex=vector(2*n));
  for(i=1,n,
    my(w=hammingweight(i-1),a=r+1+w+if(m,2*bitand(i-1,1)+w^2,0),
       z=m*(i+3),b=m*(i+5),U=[1,z;b,1+b*z]);
    if(i%2 && m,U=[0,1;1,0]*U);
    if(abs(matdet(U))!=1,error("unit"));
    for(k=1,2,
      ex[2*i-2+k]=a+2*w-r;
      for(l=1,2,M[2*i-2+k,2*i-2+l]=2^a*U[k,l])));
  my(C=T*M*T~/n);
  if(denominator(C)!=1,error("lattice"));
  my(v=matsnf(C),e=vecsort(ex));
  if(vector(2*n,i,valuation(v[2*n+1-i],2))!=e,error("Smith factors"));
  if(!m,print("r=",r,"  exponents ",e))
};
for(r=1,5,for(m=0,2,blocks(r,m)))
print("15 integral character-table tests OK")
"""


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(gp(BASE))
    check_pairings()
    quadratic_field()
    four_blocks()
    count_tests()
    result = gp(SMITH)
    if not result.endswith("15 integral character-table tests OK"):
        raise ArithmeticError(result)
    print(result)
