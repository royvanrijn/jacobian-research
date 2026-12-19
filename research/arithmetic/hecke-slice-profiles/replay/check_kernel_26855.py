#!/usr/bin/env python3
"""Check the field input and the two proposed presentations at 26855.

Uses PARI/GP for the square classes. The algebra check constructs the
abstract regular actions. It uses no modular forms or Hecke tables.
"""
from functools import cache
import json
import subprocess


def require(condition, message):
    if not condition:
        raise ValueError(message)


def square_classes():
    program = r"""
    {
      P=x^3-x^2-30*x-80; Q=x^2-41;
      K=bnfinit(P,1);
      if(K.no!=1 || K.disc!=-26855 || !bnfcertify(K),error("cubic field"));
      eta1=lift(-norm(K.fu[1])*K.fu[1]);
      S=polcompositum(P,Q,1)[1];
      B=bnfinit(S[1],1);
      if(poldegree(S[1])!=6 || B.sign!=[2,2] || B.tu[1]!=2 ||
         B.no!=1 || !bnfcertify(B),error("sextic field"));
      basis=concat([-1],Vec(B.fu));
      if(#basis!=4,error("unit rank"));
      for(i=1,2,
        p=[5,131][i];
        places=idealprimedec(B,p);
        if(#places!=4 || kronecker(41,p)!=1,error("splitting"));
        simple=select(v->v.e==1,places);
        if(#simple!=2,error("simple primes"));
        for(j=1,2,
          v=simple[j]; y=bnfisprincipal(B,v)[2];
          if(v.f!=1 || idealhnf(B,y)!=idealhnf(B,v),error("generator"));
          basis=concat(basis,[nfbasistoalg(B,y)])));
      roots=polrootspadic(S[1],2,300);
      if(#roots!=6,error("dyadic places"));
      rows=vector(6,i,
        my(t=roots[i],a=subst(lift(S[2]),x,t),u=subst(lift(S[3]),x,t),
           e=subst(eta1,x,a));
        if(padicprec(a,2)<8 || padicprec(u,2)<3 || padicprec(e,2)<3,error("labels"));
        [lift(a)%256,lift(u)%8,lift(e)%8,
         vector(8,j,my(y=subst(lift(basis[j]),x,t));
           if(padicprec(y,2)<3 || valuation(y,2)!=0,error("unit"));lift(y)%8)]);
      print([rows, vector(5,i,kronecker(5,[2,3,23,41,131][i])),
                   vector(5,i,kronecker(41,[2,3,23,5,131][i]))])
    }
    """
    rows, chi5, chi41 = json.loads(subprocess.check_output(
        ["gp", "-fq", "-s", "128M"], text=True, input=program))
    require(chi5 == [-1, -1, -1, 1, 1] and chi41 == [1, -1, 1, 1, 1], "genus degrees")
    data = {(x, root): (eta, units) for x, root, eta, units in rows}
    for root in (3, 5):
        eta, units = zip(*(data[x, root] for x in (43, 14, 200)))
        require(eta == (1, 7, 1), "numbering")
        for col in zip(*units, strict=True):
            eps = [u % 4 == 3 for u in col]
            gam = [u in (3, 5) for u in col]
            require(gam[0] == gam[2], "upper Frobenius entry")
            require((gam[1] ^ gam[2]) == (eps[0] ^ eps[2]), "lower Frobenius entry")
        print(f"sqrt(41) = {root} mod 8, residues", *("".join(map(str, r)) for r in units))
    print("PASS certified class numbers 1, dyadic identities and genus degrees")


def presentations():
    # Normal words are X^i z^j, followed optionally by a,b,ab,b^2 or Z.
    # Reduce with b^2 = X^16, so b^2 and its translates use i = 16,17.
    odd = [(i, j, a, b, 0) for a, b in ((0, 0), (1, 0), (0, 1), (1, 1))
           for i in range(18 if a == b == 0 else 2) for j in range(4)]
    words = odd + [(i, j, 0, 0, 1) for i in range(16) for j in range(4)]
    index = {v: 1 << n for n, v in enumerate(words)}
    require((len(odd), len(index)) == (96, 160), "basis sizes")

    @cache
    def normal(i, j, a, b, t):
        if i >= 18 or (i >= 2 and a + b) or (i >= 16 and t):
            return 0
        if a >= 2:
            return normal(i+16, j+2, a-2, b, t)
        if b >= 2:
            return normal(i+16, j, a, b-2, t)
        if j >= 4:
            return normal(i+16, j-4, a, b, t) ^ normal(i+16, j-2, a, b, t)
        if t >= 2:
            return total(normal(i+r, j, a, b, t-1) ^ normal(i+2*r, j, a, b, t-2)
                         for r in (2, 4, 8, 16))
        if t and (a or b):
            # Za = q D ab, Zb = q ab + q D b^2, D=(1+X)(1+z).
            return total(normal(i+r, j+2+s, a, b+1, 0) for r in (0, 1) for s in (0, 1)) ^ (
                0 if a else normal(i, j+2, 1, b, 0))
        return index[i, j, a, b, t]

    def total(terms):
        value = 0
        for term in terms:
            value ^= term
        return value

    def apply(columns, vector):
        result = 0
        while vector:
            bit = vector & -vector
            result ^= columns[bit.bit_length()-1]
            vector ^= bit
        return result

    actions = [[normal(*(x+(i == k) for i, x in enumerate(v))) for v in words]
               for k in range(5)]
    for k, op in enumerate(actions):
        for other in actions[:k]:
            require(all(apply(op, x) == apply(other, y)
                        for x, y in zip(other, op, strict=True)), "commutation")
    # The unit is cyclic, so test relations on it in these commuting actions.
    X, z, a, b, Z = range(5)

    def word(*letters):
        value = 1
        for letter in letters:
            value = apply(actions[letter], value)
        return value

    def qd(*letters):
        return total(word(z, z, *letters, *tail) for tail in ((), (X,), (z,), (X, z)))

    p = word(*([X]*16))
    require(word(X, X, a) == word(X, X, b) == 0, "kernel map")
    require(word(b, b) == p and word(a, a) == word(z, z, b, b), "squares")
    require(word(z, z, z, z) == p ^ word(a, a) and word(a, a), "mixed power")
    require(word(Z, a) == qd(a, b) and word(Z, b) == word(z, z, a, b) ^ qd(b, b), "Z on J")
    require(word(Z, Z) == total(word(Z, *([X]*r)) ^ word(*([X]*(2*r)))
                                for r in (2, 4, 8, 16)), "ordinary equation")
    print("PASS commuting regular actions on 96 and 160 words, including both Z products")


def main():
    square_classes()
    presentations()


if __name__ == "__main__":
    main()
