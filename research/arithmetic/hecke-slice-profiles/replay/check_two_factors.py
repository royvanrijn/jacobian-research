#!/usr/bin/env python3
"""Check the two-factor theorem's three field examples (PARI/GP 2.15.4).

The sextic computation needs a unit, not a basis or a class-number claim.
Its relative norm is a cubic unit. The cubic units modulo squares inject
into the dyadic residues, since -1 and eta have independent residue vectors.
No Hecke matrices, theta series or modular symbols are inputs.
"""
import json
import subprocess


def require(condition, label):
    if not condition:
        raise ValueError(label)


PROGRAM = r"""
{
  fields=[[26855,x^3-x^2-30*x-80,16,4,3,41,131],
          [165783,x^3-x^2-48*x-624,4,4,31,73,3],
          [231519,x^3-x^2+58*x-96,16,8,11,337,3]];
  result=vector(#fields,t,
    my(N=fields[t][1],P=fields[t][2],m=fields[t][3],n=fields[t][4],
       ell=fields[t][5],p=fields[t][6],r=fields[t][7],K,B,A,S,w,pr,cls,g,U,T,rr);
    if(!issquarefree(N)||omega(N)!=3||N%8!=7||!polisirreducible(P),error("input"));
    K=bnfinit(P,1); A=bnfinit(x^2-x+(1+N)/4,1);
    if(K.disc!=-N||!bnfcertify(K)||K.no!=1||!bnfcertify(A),error("certification"));
    if(#A.cyc!=2||2^valuation(A.cyc[1],2)!=m||2^valuation(A.cyc[2],2)!=n,error("2-part"));
    if(#idealprimedec(K,2)!=3||#idealprimedec(K,ell)!=1||gcd(2*N,ell)!=1,error("primes"));
    pr=[2,ell,p,r]; cls=vector(4,i,my(v=bnfisprincipal(A,idealprimedec(A,pr[i])[1],0));
      [v[1]%m,v[2]%n]);
    if(!isprime(ell)||!isprime(r)||r%4!=3||p%8!=1||!isprime(p)||N%p||N%r||kronecker(p,ell)!=-1,error("genus character"));
    if(N==165783,
      my(v=bnfisprincipal(A,idealprimedec(A,71)[1],0));
      if(#idealprimedec(K,71)!=1||v[1]%2!=1||v[2]%4!=2||m!=4||cls[1][2]!=2||
         kronecker(73,71)!=1||kronecker(757,71)!=-1||kronecker(757,31)!=-1||
         kronecker(757,73)!=1||kronecker(73,3)!=1||kronecker(757,3)!=1,
         error("named operators")));
    w=lift(-norm(K.fu[1])*K.fu[1]);
    if(nfeltnorm(K,w)!=-1,error("norm"));
    g=vector(2,i,my(u=pr[i+2],h=select(z->z.e==2,idealprimedec(K,u))[1]);
        nfmodpr(K,w,h)^((u-1)/2)!=1);
    S=polcompositum(P,x^2-p,1)[1];
    B=bnfinit(S[1],1);
    if(poldegree(S[1])!=6,error("sextic"));
    U=lift(B.fu[1]*B.fu[3]);
    if(denominator(nfalgtobasis(B,U))!=1||abs(nfeltnorm(B,U))!=1,error("unit"));
    rr=polrootspadic(S[1],2,350);
    if(#rr!=6,error("dyadic places"));
    T=vecsort(vector(6,i,my(t0=rr[i],a=subst(lift(S[2]),x,t0),b=subst(lift(S[3]),x,t0),
            u=subst(U,x,t0),v=subst(w,x,a));
        if(padicprec(a,2)<8||min(padicprec(b,2),min(padicprec(u,2),padicprec(v,2)))<3,
           error("precision"));[lift(a)%256,lift(b)%8,lift(v)%8,lift(u)%8]));
    [N,cls,g,T]);
  print(result)
}
"""


def check(level, classes, symbols, rows):
    m, n, order, expected = {
        26855: (16, 4, (43, 14, 200), (1, 0, 1)),
        165783: (4, 4, (36, 60, 161), (1, 1, 1)),
        231519: (16, 8, (46, 112, 99), (1, 0, 1)),
    }[level]
    c, d, p, r = classes

    def product(i, j):
        return ((i*c[0] + j*d[0]) % m, (i*c[1] + j*d[1]) % n)

    require(len({product(i, j) for i in range(m) for j in range(n)}) == m*n, "basis")
    require(product(m, 0) == product(0, n) == (0, 0), "orders")
    require(product(m//2, 0) == tuple(p) and product(0, n//2) == tuple(r), "involutions")
    require(symbols == [1, 0], "ramified symbols")
    places = sorted({row[1] for row in rows})
    require(len(places) == 2, "quadratic places")
    data = {(x, b): (eta, u) for x, b, eta, u in rows}
    pairs = []
    for b in places:
        eta, units = zip(*(data[x, b] for x in order))
        require(eta == (1, 7, 1), "numbering")
        pairs.append(units)
        e = [int(u % 4 == 3) for u in units]
        g = [int(u in (3, 5)) for u in units]
        bits = e[0] ^ e[2], g[0] ^ g[2], g[1] ^ g[2]
        require(bits == expected, "sextic bits")
    require(tuple(u*v % 8 for u, v in zip(*pairs)) == (7, 1, 7), "relative norm")
    print(f"PASS {level}  classes={classes}  unit={pairs}  bits={expected}")
    print(f"  lengths C,A = {m*n+8*n},{2*m*n+8*n}  "
          f"X^2 rank modulo Y^4 = {8*expected[1]}")


def main():
    results = json.loads(subprocess.check_output(
        ["gp", "-fq", "-s", "128M"], text=True, input=PROGRAM))
    require([r[0] for r in results] == [26855, 165783, 231519], "examples")
    for record in results:
        check(*record)


if __name__ == "__main__":
    main()
