#!/usr/bin/env python3
"""Auxiliary primes and two real cubic presentations. Python 3.12 and PARI/GP.
No Hecke tables, dimensions, modular symbols or precomputed field rows.
"""
from itertools import combinations, combinations_with_replacement
from math import isqrt, prod
import json
import subprocess


def require(ok, label):
    if not ok:
        raise ValueError(label)


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p)+1))


def auxiliaries():
    # N, coefficients of cubic after the leading 1, subgroup generators, auxiliary prime
    for level, (a, b, c), places, ell in [
        (4481, (0, -17, -8), [4481], 7),
        (11321, (0, -29, -44), [11321], 7),
        (12599, (0, 23, -8), [43], 7),
        (23991, (-1, 28, 96), [3, 11], 131),
        (38519, (-1, 18, 64), [2963], 7),
    ]:
        require(prime(ell) and ell % 4 == 3 and level % ell, "auxiliary prime")
        require(all(prime(p) for p in places) and level % prod(places) == 0, "subgroup")
        require(all((((x+a)*x+b)*x+c) % ell for x in range(ell)), "order three")
        for i in range(1, len(places)+1):
            for subset in combinations(places, i):
                require(pow(-prod(subset), (ell-1)//2, ell) == ell-1, "fixed point obstruction")
        print(f"PASS {level}  primes {places}, auxiliary {ell}")


def field_rows():
    gp = """
    {
      for(i=1,2,
        P=[x^3-17*x-8,x^3-29*x-44][i]; N=[4481,11321][i]; K=bnfinit(P,1);
        if(!isprime(N)||!polisirreducible(P)||K.disc!=N||K.no!=1||!bnfcertify(K),
           error("field"));
        units=concat([-1],lift(K.fu));
        roots=polrootspadic(P,2,70);
        if(#roots!=3||#idealprimedec(K,2)!=3,error("2"));
        val=vector(3,j,vector(3,k,my(y=subst(units[k],x,roots[j]));
          if(padicprec(y,2)<3||valuation(y,2)!=0,error("unit"));lift(y)%8));
        pp=if(i==1,[7,3,17,N],[7,11,23,N]);
        rows=vector(4,j,my(p=pp[j],v=select(z->if(j==4,z.e==2,z.f>1),idealprimedec(K,p))[1],
          pr=nfmodprinit(K,v));
          if(v.f!=[3,2,2,1][j],error("degree"));
          vector(3,k,nfmodpr(K,units[k],pr)^((p^v.f-1)/2)!=1));
        signs=vector(3,j,my(t=floor(10^16*polrootsreal(P)[j])/10^16);
          if(polsturm(P,t,t+1/10^16)!=1,error("root isolation"));
          vector(3,k,if(subst(units[k],x,t)==0||(k>1&&polsturm(units[k],t,t+1/10^16)),error("sign"));
            subst(units[k],x,t)<0));
        if(#Set(vector(3,j,floor(10^16*polrootsreal(P)[j])))!=3,error("intervals"));
        print([N,rows,val,signs])
      )
    }
    """
    lines = subprocess.check_output(["gp", "-q"], input=gp, text=True).splitlines()
    result = list(map(json.loads, lines))
    require([r[0] for r in result] == [4481, 11321], "field output")
    return result


def rank(rows):
    pivots = {}
    for y in rows:
        while y and y.bit_length() in pivots:
            y ^= pivots[y.bit_length()]
        if y:
            pivots[y.bit_length()] = y
    return len(pivots)


def presentation(level, rows, units, signs):
    # Bit vectors for homogeneous polynomials, with linear variables t,a,b,c
    # (or t,p,q,r) indexed by 0,1,2,3 in this order.
    words = {d: list(combinations_with_replacement(range(4), d)) for d in (1, 2, 3)}

    def mul(y, z, degree=1):
        out = 0
        for i, word in enumerate(words[degree]):
            for j in range(4):
                if y >> i & z >> j & 1:
                    out ^= 1 << words[degree+1].index(tuple(sorted(word+(j,))))
        return out

    def e2(v):
        return mul(v[0], v[1]) ^ mul(v[0], v[2]) ^ mul(v[1], v[2])

    def bits(v):
        return sum(x << j for j, x in enumerate(v))

    coords = {0: 0}
    for i, row in enumerate(rows[:3]):
        coords.update({x ^ bits(row): y ^ (2 << i) for x, y in coords.items()})
    require(len(coords) == 8, "basis of formal rows")
    u = coords[bits(rows[3])]
    e = [coords[bits([int(x % 4 == 3) for x in v])] for v in units]
    g = [coords[bits([int(x in (3, 5)) for x in v])] for v in units]
    s = [coords[bits(v)] for v in signs]
    t, a, b, c = 1, 2, 4, 8
    P, Q, R = mul(t, t), mul(t, b), mul(a, b) if level == 4481 else mul(t, c)
    rel = [e2(e), e2(g) ^ P, mul(u, u), e2(s)]
    for i, j in combinations(range(3), 2):
        rel.append(mul(e[i], g[j]) ^ mul(e[j], g[i]) ^ mul(t, e[i] ^ e[j]))
    rel.append(mul(e[0], g[1]) ^ mul(e[0], g[2]) ^ mul(e[2], g[1]) ^ mul(t, e[2]))
    if level == 4481:
        table = [mul(t, a), mul(t, c), mul(b, b), mul(a, a) ^ P, mul(c, c) ^ P,
                 mul(b, c) ^ P, mul(a, c) ^ R]
    else:
        table = [mul(t, a) ^ P, mul(b, c) ^ P, mul(a, a), mul(b, b), mul(c, c),
                 mul(a, b) ^ Q ^ R, mul(a, c) ^ Q ^ R]
    require(u == b and rank(rel) == rank(table) == rank(rel+table) == 7, "quadratics")
    require(rank(rel+[P, Q, R]) == 10, "basis of products")
    require(rank([mul(y, 1 << j, 2) for y in rel for j in range(4)]) == 20, "cubics")
    print(f"PASS {level}  formal rows {rows}, unit residues {units}, signs {signs}")
    print("  quadratic rank 7, cubic rank 20, multiplication table verified")


if __name__ == "__main__":
    auxiliaries()
    for data in field_rows():
        presentation(*data)
