#!/usr/bin/env python3
"""Check the two-factor theorem's four field examples (PARI/GP 2.15.4).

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
          [231519,x^3-x^2+58*x-96,16,8,11,337,3],
          [67802599,x^3-x^2+210*x-3016,4,4,5,113,4027]];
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
    if(N==165783||N==67802599,
      my(l=if(N==165783,71,11),v=bnfisprincipal(A,idealprimedec(A,l)[1],0),
         s=N/(p*r),h=select(z->z.e==2,idealprimedec(K,s))[1]);
      if(#idealprimedec(K,l)!=1||!sum(i=0,1,(v[1]-(-1)^i*cls[1][1])%4==0&&
         (v[2]-(-1)^i*cls[1][2])%4==0),error("first trace prime"));
      if([p%8,r%8,s%8]!=[1,3,5]||nfmodpr(K,w,h)^((s-1)/2)==1,error("other level marks")));
    S=polcompositum(P,x^2-p,1)[1];
    B=bnfinit(S[1],1);
    if(poldegree(S[1])!=6,error("sextic"));
    U=lift(if(N==67802599,B.fu[3],B.fu[1]*B.fu[3]));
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
        67802599: (4, 4, (108, 210, 195), (1, 0, 0)),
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
    # Projection to cubic norm one adds the sum of each triple to all
    # entries. The two orientations must differ by the inertia of -eta.
    local = set()
    for triple in pairs:
        e = tuple(int(u % 4 == 3) for u in triple)
        g = tuple(int(u in (3, 5)) for u in triple)
        local.add((tuple(x ^ (sum(e) % 2) for x in e),
                   tuple(x ^ (sum(g) % 2) for x in g)))
    k, a, b = expected
    # epsilon_2=k, gamma=(b,a,a+b). The common central change
    # epsilon -> epsilon + (1,0,1) is the only remaining ambiguity.
    require(local == {((i, k, i ^ k), (b, a, a ^ b)) for i in [0, 1]},
            "marked dyadic restrictions")
    print(f"PASS {level}  classes={classes}  unit={pairs}  bits={expected}")
    print(f"  lengths C,A = {m*n+8*n},{2*m*n+8*n}  "
          f"X^2 rank modulo Y^4 = {8*expected[1]}")


def main():
    results = json.loads(subprocess.check_output(
        ["gp", "-fq", "-s", "128M"], text=True, input=PROGRAM))
    require([r[0] for r in results] == [26855, 165783, 231519, 67802599], "examples")
    for record in results:
        check(*record)


if __name__ == "__main__":
    main()
