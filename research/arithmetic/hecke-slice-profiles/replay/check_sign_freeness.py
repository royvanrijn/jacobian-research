#!/usr/bin/env python3
"""Sign freeness at 67 and two real cubic presentations. Python 3.12 and PARI/GP.
Level 67 uses a theta calculation. The real cubics use only field data.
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


def level_67():
    """Five neighbour theta series certify T_7 and the lower inputs to the square at 67."""
    from itertools import permutations

    def binary(x, y):
        return x*x+x*y+17*y*y

    def norm(v):
        return binary(*v[:2])+binary(*v[2:])

    def dot(v, u):
        return norm([a+b for a, b in zip(v, u)])-norm(v)-norm(u)

    def theta(p, v):
        require(not norm(v) % (p*p), "isotropic lift")
        if p > 1:
            require(v[1] == 1 and 67 % p, "primitive and good")
        # In (1/p)Z^4, write the vector as x/p. We need x = i*v+p*u
        # and (v,u)=0 mod p. The second coordinate determines i.
        bound = 70*p*p
        b = isqrt(4*bound//67)
        a = isqrt(bound)+b+1
        pairs = [(x, y, binary(x, y)) for y in range(-b, b+1)
                 for x in range(-a, a+1) if binary(x, y) <= bound]
        coeff = [0]*71
        for x, y, left in pairs:
            i = y % p
            if (x-i*v[0]) % p:
                continue
            for z, t, right in pairs:
                if left+right > bound or (z-i*v[2]) % p or (t-i*v[3]) % p:
                    continue
                u = [(s-i*r)//p for s, r in zip((x, y, z, t), v)]
                if dot(v, u) % p == 0:
                    require((left+right) % (p*p) == 0, "integral neighbour")
                    coeff[(left+right)//(p*p)] += 1
        require(coeff[0] == 1, "theta constant")
        return coeff

    def hecke(f, p, n):
        return f[n*p]+(p*f[n//p] if n % p == 0 else 0)

    def det(M):
        result = 0
        for perm in permutations(range(5)):
            inversions = sum(i > j for i, j in combinations(perm, 2))
            result += (-1)**inversions * prod(row[i] for row, i in zip(M, perm))
        return result

    R, S, h23 = [], [], []
    for p, v in [(1, (0, 0, 0, 0)), (2, (0, 1, 2, 1)), (2, (0, 1, 1, 2)),
                 (3, (0, 1, 1, 0)), (5, (0, 1, 2, 11))]:
        a = theta(p, v)
        f = [hecke(a, 2, i)-3*a[i] for i in range(36)]
        R.append(f[1:6])
        h23.append(f[23])
        S.append([hecke(f, 7, i) for i in range(1, 6)])
    require(det(R) == 155648, "five independent forms")
    # Equality at six points suffices for two polynomials of degree at most five.
    for x in range(6):
        lhs = det([[x*a-b for a, b in zip(r, s)] for r, s in zip(R, S)])
        require(lhs == det(R)*(x**5+2*x**4-13*x**3-16*x**2+31*x+22), "T_7 polynomial")
    require(pow(-67, 3, 7) == 6, "auxiliary sign")
    print("PASS 67  det R = 155648, T_7 polynomial reduces to x*(x^2+x+1)^2")
    square_67(R, S, h23, det)


def square_67(R, S, h23, det):
    """Reuse the five forms through 70. No operators at raised levels."""
    from fractions import Fraction

    # A = S R^{-1} acts on columns of coefficients. Keep denominators
    # until both relations have been checked on a characteristic-zero basis.
    def apply(col):
        coords = [Fraction(det([row[:j]+[x]+row[j+1:] for row, x in zip(R, col)]),
                           det(R)) for j in range(5)]
        return [sum(x*y for x, y in zip(row, coords)) for row in S]

    powers = [[row[0] for row in R]]
    for _ in range(4):
        powers.append(apply(powers[-1]))
    # T_2 on the four-dimensional factor of the T_7 polynomial.
    diff = [57*row[1]-sum(x*y for x, y in zip([-10, -75, 2, 8], col))
            for row, col in zip(R, zip(*powers))]
    require(all(x+2*y == 0 for x, y in zip(apply(diff), diff)), "T_2 on quartic")
    p5 = [70, 332, 220, -63, -28]
    p23 = [47, -878, 50, 66, 4]
    require(h23 == [-8, -28, 26, 24, -6], "theta coefficients at 23")
    for p, h in [(p5, [row[4] for row in R]), (p23, h23)]:
        image = [sum(x*y for x, y in zip(p, col)) for col in zip(*powers)]
        require(image == [171*x for x in h], "operator polynomial")
    # On a root of X^2 + X + 1 the residue T_5 = T_7^3 is one.
    # This and T_7 give the two Frobenius orders used in Corollary 7.3.
    require([a % 2 for a in p5] == [0, 0, 0, 1, 0], "T_5 reduces to T_7 cubed")
    require([a % 2 for a in p23] == [1, 0, 0, 0, 0], "T_23 reduces to one")

    # Remainder of p5/171 at a root r with r^2 = b*r + c.
    def at_root(b, c):
        x, y = 0, 0
        for a in reversed(p5):
            x, y = a+c*y, x+b*y
        return Fraction(x, 171), Fraction(y, 171)

    require(at_root(1, 1) == (1, 2) and at_root(-1, 11) == (-3, 0), "T_5 on both lines")
    require(all(prime(q) and q % 8 == 7 for q in (7, 23)), "twist primes")
    require([67*d*d for d in (1, 7, 23, 7*23)] == [67, 3283, 35443, 1736707], "levels")

    def sign(a, q):
        require(a % q, "sign at an unramified prime")
        return 1 if pow(a, q//2, q) == 1 else -1

    require((sign(7, 23), sign(23, 7)) == (-1, 1), "cross signs")
    require((sign(67, 7), sign(67, 23)) == (1, -1), "U_67 signs")
    # Recover the four integral coefficients in the basis 1, v, w, vw.
    # Work in units of the diagonal T_5 for the actual operator tuple.
    a, b = sign(5, 7), sign(5, 23)
    values = (1, a, b, a*b)
    require(values == (1, -1, -1, 1), "T_5 twists")
    columns = [(1, 1, 1, 1), (0, -2, 0, -2), (0, 0, -2, -2), (0, 0, 0, 4)]
    for x, expected in [(values, (1, 1, 1, 1)), ((0, 0, 0, 2), (0, 0, 0, Fraction(1, 2)))]:
        c, d, e, f = x
        coeff = c, Fraction(c-d, 2), Fraction(c-e, 2), Fraction(f-e-d+c, 4)
        require(coeff == expected, "face differences")
        require(tuple(sum(a*b for a, b in zip(coeff, row)) for row in zip(*columns)) == x,
                "evaluation on branches")
    print("PASS 67 x 7^2 x 23^2  T_23 = 1 mod 2, T_5 signs +--+, mixed coefficient T_5")


if __name__ == "__main__":
    level_67()
    auxiliaries()
    for data in field_rows():
        presentation(*data)
