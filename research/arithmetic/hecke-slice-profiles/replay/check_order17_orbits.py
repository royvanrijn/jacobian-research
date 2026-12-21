#!/usr/bin/env python3
"""The two order-17 orbits at 354871, using only field data.

GP 2.15.4 finds candidate units. Neither the degree-17 class number
reported by bnfinit nor its regulator is used. Arithmetic checks certify
the unit index is odd, and Arb certifies that it equals the class number.
Run with Python 3.12 and python-flint 0.9.0.
"""
import json
import subprocess

from flint import acb, arb, arb_mat, ctx, fmpz_poly

PROGRAM = r"""
{
  N=354871;
  p=x^17-x^16+186*x^15-40*x^14+13034*x^13+36958*x^12+465852*x^11
    +3605872*x^10+8543837*x^9+146715163*x^8+179092578*x^7+1032121936*x^6
    +4481239360*x^5+5101669232*x^4+605137056*x^3+55397211776*x^2
    -29138402304*x+62786469888;
  K=nfinit(p);
  if(!polisirreducible(p)||K.disc!=N^8||K.sign!=[1,8]||#nfcertify(K),error("field"));
  if(N!=11*32261||!isprime(32261)||N%8!=7,error("discriminant"));
  Q=bnfinit(x^2-x+(1+N)/4,1);
  if(!bnfcertify(Q)||Q.disc!=-N||Q.cyc!=[476],error("quadratic"));
  prlist=[2,32261,7];
  cls=vector(3,i,bnfisprincipal(Q,idealprimedec(Q,prlist[i])[1],0)[1]);
  if(cls!=[17,238,453],error("class marks"));
  gen=Qfb(35,-13,2536);
  if(qfbpow(gen,476)!=qfbpow(gen,0)||#Set(vector(476,i,qfbpow(gen,i)))!=476,error("generator"));
  print(Vecrev(p));
  print(vector(476,i,Vec(qfbpow(gen,i-1))));
  py=subst(p,x,y);
  f=nffactor(nfinit(py),p)[2,1];
  if(poldegree(f)!=2||p%f||subst(f,x,Mod(y,py))==0,error("two neighbours"));
  f=lift(f);
  rev=substvec(f,[x,y],[y,x]);
  if((rev*Mod(1,py))%(f*Mod(1,py)),error("symmetric graph"));
  if(gcd(K.index,7*32261)!=1,error("index"));
  for(i=0,2,if(gcd(denominator(content(polcoef(f,i))),7*32261)!=1,error("edge denominator")));
  P7=idealprimedec(K,7);
  if(#P7!=1||P7[1].f!=17,error("rotation"));
  h=nfmodpr(K,x,P7[1]);
  if(subst(subst(f,x,h^49),y,h)!=0,error("7 squared"));
  W=bnfinit(p,1).fu;
  if(#W!=8,error("unit count"));
  for(j=1,8,
    if(denominator(nfalgtobasis(K,W[j]))!=1||abs(nfeltnorm(K,W[j]))!=1,error("candidate unit"));
    w=lift(W[j]);den=denominator(content(w));
    print([Vecrev(w*den),den]));
  u=lift(W[1]);
  r=polrootspadic(p,2,240);
  if(#r!=17,error("dyadic places"));
  bits=matrix(17,9,i,j,if(j==9,1,
    my(v=subst(lift(W[j]),x,r[i]));
    if(padicprec(v,2)<3,error("unit precision"));lift(v)\2%2));
  if(matrank(Mod(bits,2))!=9,error("odd index"));
  adj=matrix(17,17,i,j,my(z=subst(subst(f,x,r[j]),y,r[i]));
    if(padicprec(z,2)<128,error("edge precision"));valuation(z,2)>=128);
  if(adj!=adj~||trace(adj)||adj*vector(17,i,1)~!=vector(17,i,2)~,error("adjacency"));
  a=vector(17);s=1;b=0;
  for(i=1,17,a[i]=s;ne=select(j->j!=b&&adj[s,j],[1..17]);b=s;s=ne[1]);
  if(s!=1||#Set(a)!=17,error("polygon"));
  residues=vector(17,i,lift(subst(u,x,r[a[i]]))%8);
  if(residues!=[1,7,5,3,5,5,1,5,5,5,1,1,1,1,3,1,1],error("dyadic unit"));
  q=32261;z=idealprimedec(K,q);roots=[1774,5739,25471,5834,69,8384,3172,24326,6771];
  odd=vector(9,i,my(v=select(t->nfmodpr(K,x,t)==roots[i],z));
    if(#v!=1||v[1].e!=if(i==1,1,2)||v[1].f!=1,error("odd place"));
    if(subst(f,y,Mod(roots[i],q))!=(x-roots[if(i==1,2,i-1)])*(x-roots[min(i+1,9)])*Mod(1,q),error("odd edges"));
    nfmodpr(K,u,v[1])^((q-1)/2)!=1);
  if(odd!=[0,0,0,0,0,1,1,0,0],error("nonsquare bits"));
  ff=factor(Mod(polcyclo(17),2))[,1];
  if(#ff!=2||poldegree(ff[1])!=8||poldegree(ff[2])!=8,error("orbits"));
  /* Orient the path from the unique rational root at each inert prime.
     The two possible starting neighbours give conjugate roots. */
  probes=[23,97,151,3881];
  den=denominator(content(u))*prod(j=0,2,denominator(content(polcoef(f,j))));
  for(k=1,4,
    q=probes[k];
    if(!isprime(q)||kronecker(-N,q)!=-1||K.index*den%q==0,error("inert input"));
    aa=ffgen(ffinit(q,2,'v),'v);
    roots=polrootsmod(p,q);
    if(#roots!=1,error("fixed vertex"));
    a=vector(17);a[1]=lift(roots[1])+0*aa;
    for(i=1,16,
      z=polrootsmod(subst(f,y,a[i]),aa);
      if(#z!=2,error("edge"));
      a[i+1]=z[if(i==1||z[1]!=a[max(1,i-1)],1,2)]);
    if(#Set(a)!=17||subst(subst(f,y,a[17]),x,a[1])!=0,error("cycle"));
    for(i=1,17,if(subst(p,x,a[i])!=0,error("root")));
    for(i=1,8,if(a[i+1]^q!=a[18-i],error("moving pair")));
    bits=vector(8,i,my(v=subst(u,x,a[i+1])^((q^2-1)/2));
      if(v^2!=1,error("unit"));v!=1);
    ans=vector(2,i,my(X=Mod(x,ff[i]));
      [Vec(liftall(minpoly(X+X^16,y))),sum(j=1,8,bits[j]*(X^j+X^(17-j)))!=0]);
    print([q,bits,ans]));
  /* For this field the map on moving bits alone is bijective. */
  values=vector(256,k,vector(2,i,my(X=Mod(x,ff[i]));
    Vec(liftall(sum(j=1,8,bittest(k-1,j-1)*(X^j+X^(17-j)))))));
  if(#Set(values)!=256,error("joint trace map"));
  for(i=1,2,
    X=Mod(x,ff[i]);
    E=sum(j=0,16,(residues[j+1]\2%2)*X^j);
    G=sum(j=0,16,((residues[j+1]^2-1)\8%2)*X^j);
    D=E*E^16;L=E*G^16+G*E^16;
    d=odd[1]+sum(j=1,8,odd[j+1]*(X^j+X^(17-j)));
    if(!D||D^16!=D||L/D==d/D^8,error("cyclic reconstruction hypotheses in Theorem 4.1"));
    print([Vec(liftall(minpoly(X+X^16,y))),Vec(liftall(D)),Vec(liftall(L/D)),Vec(liftall(d/D^8))]))
}
"""

def class_number_times_regulator(forms):
    # Kronecker limit formula, grouped by the exponent modulo 17.
    sums = [arb(0) for _ in range(17)]
    for i, (a, b, c) in enumerate(forms):
        if b*b - 4*a*c != -354871 or a <= 0:
            raise ValueError("form discriminant")
        z = acb(-b, arb(354871).sqrt()) / (2*a)
        sums[i % 17] += z.imag.log()/2 + 2*abs(z.modular_eta()).log()
    result = arb(1)
    for j in range(1, 9):
        weighted = sum(v*(arb(2*i*j)/17).cos_pi() for i, v in enumerate(sums))
        result *= abs(weighted)
    return result


def unit_regulator(poly, units):
    roots = fmpz_poly(poly).complex_roots()
    places = [z for z, m in roots if z.imag > 0 and m == 1]
    if len(places) != 8:
        raise ValueError("complex embeddings")
    entries = []
    for z in places:
        for coeffs, den in units:
            v = acb(0)
            for c in reversed(coeffs):
                v = v*z + c
            entries.append(2*abs(v/den).log())
    return abs(arb_mat(8, 8, entries).det())


def main():
    run = subprocess.run(["gp", "-fqs", "512M"], input=PROGRAM, text=True,
                         check=True, capture_output=True)
    if run.stderr:
        raise ValueError(run.stderr)
    poly, forms, *rows = map(json.loads, run.stdout.splitlines())
    if len(rows) != 14 or len(forms) != 476:
        raise ValueError("GP output")
    with ctx.workprec(3072):
        reg = unit_regulator(poly, rows[:8])
    with ctx.workprec(1024):
        hreg = class_number_times_regulator(forms)
        if not (reg > 0 and abs(reg-hreg) < arb(10)**-150):
            raise ValueError((reg, hreg, reg-hreg))
        print("PASS odd class number, regulator of unit subgroup", reg.str(28))
    orbits = sorted(rows[12:])
    if orbits != [[[1, 0, 0, 1, 1], [1, 1, 0, 0, 1, 0, 1], [], [1, 0, 0, 1, 1, 1, 1, 1]],
                  [[1, 1, 1, 1, 1], [1, 1, 0, 1, 0, 0], [1, 1, 0, 1, 0, 0], [1]]]:
        raise ValueError(orbits)
    expected = [
        (23, "10000010", [1, 1]),
        (97, "00010011", [1, 0]),
        (151, "10000111", [0, 1]),
        (3881, "00000000", [0, 0]),
    ]
    for row, (q, bits, flags) in zip(rows[8:12], expected, strict=True):
        if row[:2] != [q, list(map(int, bits))] or sorted(row[2]) != [
            [orbit[0], flag] for orbit, flag in zip(orbits, flags, strict=True)
        ]:
            raise ValueError(row)
        print("PASS inert prime, moving bits, nonzero unit readings", q, bits, flags)
    print("PASS T7 polynomial, determinant, lambda, b (descending)", orbits)


if __name__ == "__main__":
    main()
