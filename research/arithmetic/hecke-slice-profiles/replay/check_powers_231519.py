#!/usr/bin/env python3
"""Complete the 231519 presentation in coordinates with Y=T_11+1.

Use PARI/GP 2.15.4 and Python 3.12. Run check_two_factors.py for the
input classes. Use exactly the global units of check_lift_231519.py.
No Hecke tables, modular symbols or output from a norm solver are read.
"""
import json
import subprocess

from check_lift_231519 import (PROGRAM, ORDER, coordinates, local, mul,
                               require, units)


# Reuse the two defining polynomials, the unit coefficients and integrality
# checks. Fix the labelling of *all* conjugates at the same dyadic place.
HEADER, mark, _ = PROGRAM.partition("  rr=polroots")
require(mark, "unit definitions")
LEVEL = HEADER + r"""
  B=polcompositum(S[1],x^2+231519,1)[1];
  if(poldegree(B[1])!=24 || !polisirreducible(B[1]),error("degree"));
  LL=nfinit(B[1]); A=subst(lift(a),x,B[2]); Z0=subst(lift(z),x,B[2]); D=B[3];
  C=(Z0^2-849)/48; R=9*D/(C*Z0);
  letters=[A,(1-A)/2+D/(3*A^2-2*A+58),(1-A)/2-D/(3*A^2-2*A+58)];
  vertices=[Z0,R,-Z0,-R];
  if(#Set(letters)!=3||#Set(vertices)!=4,error("distinct"));
  if(sum(i=1,3,subst(P,x,letters[i])!=0)||sum(i=1,4,subst(f,x,vertices[i])!=0),error("roots"));
  found=0; rr=polrootspadic(B[1],2,120);
  for(ii=1,#rr,
    labels=vector(7,i,my(y=subst(lift(concat(letters,vertices)[i]),x,rr[ii]));
      if(padicprec(y,2)<9,error("precision"));lift(y)%if(i<=3,256,512));
    if(labels==[46,112,99,129,81,383,431],found++));
  if(found!=1,error("dyadic labelling"));
  pp=idealprimedec(LL,11);
  for(ii=1,#pp,
    t=pp[ii]; if(t.e!=1||t.f!=12,error("11"));
    print([11,vector(3,i,select(j->nfmodpr(LL,letters[i]^11-letters[j],t)==0,[1,2,3])[1]),
              vector(4,i,select(j->nfmodpr(LL,vertices[i]^11-vertices[j],t)==0,[1,2,3,4])[1])]));
  T=matrix(3,4,i,j,prod(g=1,2,my(w=if(g==1,w1,w2));
    sum(k=0,11,w[2][k+1]*letters[i]^(k%3)*vertices[j]^(k\3))/w[1]));
  for(ii=1,2,
   p=[3,337][ii]; pp=idealprimedec(LL,p);
   if(#pp!=12,error("places"));
   for(jj=1,#pp,
     t=pp[jj]; if(t.e!=2||t.f!=1,error("level decomposition"));
     print([p,vector(4,j,vector(3,i,my(y=nfmodpr(LL,T[i,j],t));if(y==0,error("unit"));y^((p-1)/2)!=1))])))
}
"""


def level_readings():
    run = subprocess.run(["gp", "-fq", "-s", "256M"], input=LEVEL,
                         text=True, capture_output=True, check=True)
    require(not run.stderr, run.stderr)
    results = [json.loads(line) for line in run.stdout.splitlines()]
    require(len(results) == 26 and all(row[0] == 11 for row in results[:2]), "places")
    # The forward 3-cycle on the letters acts by R_*^{-1}. The
    # q-coordinate convention of section 10.3 therefore reverses vertices.
    require(sorted(results[:2]) == [[11, [2, 3, 1], [2, 3, 4, 1]],
                                    [11, [3, 1, 2], [4, 1, 2, 3]]], "orientation")
    return results[2:]


def norm_plane(x, y):
    return mul(x, x) ^ mul(x, y) ^ mul(y, y)


def main():
    table = coordinates()
    order = ORDER[:1] + ORDER[:0:-1]
    require(order == (129, 431, 383, 81), "q order")
    data = units()
    columns = [table[e] + table[g] for e, g in (local(u, order) for u in data)]
    readings = {0: (0, 0, 0, 0)}
    for i, col in enumerate(columns):
        readings.update({m ^ (1 << i): tuple(x ^ y for x, y in zip(v, col))
                         for m, v in readings.items()})
    require([v[1] for v in columns] == [15, 3, 14, 6], "normalising column")
    require(len({v[1] for v in readings.values()}) == 16, "inertia basis")
    K, b, L, G = readings[5]  # uv
    require((K, b, L, G) == (10, 1, 12, 6), "normalised uv")
    require(L == mul(K, G) == norm_plane(L, G), "determinants")
    print("q order", order, "K,L,G", K, L, G)
    rows = level_readings()
    # Check every prime of the splitting field. A sample is given for
    # each v in the paper, in the q order and before scalar removal.
    samples = {3: ["110", "010", "001", "100"], 337: ["010", "100", "100", "001"]}
    for v in (3, 337):
        values, words = [], []
        for p, row in rows:
            if p != v:
                continue
            triples = row[:1] + row[:0:-1]
            words.append(["".join(map(str, w)) for w in triples])
            x, y = table[tuple((a ^ c, b ^ c) for a, b, c in triples)]
            values.append(norm_plane(x, y))
        require(len(values) == 12 and samples[v] in words, "local table")
        require(set(values) == {5 if v == 3 else 15}, "projected determinant")
        power = values[0] ^ ((K ^ mul(1 ^ K, 1 ^ K)) if v == 3 else 0)
        require(power == (10 if v == 3 else 15), "power")
        print(v, "all 12 primes, determinant", values[0], "power", power)
    # E(h)=K G j^2 and E(j)=G hj because X^2 J=0.
    require((mul(K, G), G, L ^ G) == (12, 6, 10), "ordinary action")
    print("PASS both powers and ordinary coefficients in F2[q]/q^4")


if __name__ == "__main__":
    main()
