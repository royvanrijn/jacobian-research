#!/usr/bin/env python3
"""Check the field rows and the homogeneous bound for the length-twelve theorem.

Python 3 and PARI/GP. No input from modular forms or Hecke tables.
"""
from itertools import combinations, combinations_with_replacement
import json
import subprocess


CASES = {
    4799: ("y^3-y^2+4*y+52", 0),
    5591: ("y^3-7*y-58", 1),
    6967: ("y^3+19*y-4", 1),
    7351: ("y^3+y-66", 1),
    10079: ("y^3+11*y-36", 1),
    36791: ("y^3-13*y-76", 1),
}

GP = r"""
test(p,f)={
  my(K=bnfinit(f,1),D=idealprimedec(K,2),P=idealprimedec(K,p));
  if(!isprime(p)||p%8!=7||!polisirreducible(f)||K.disc!=-p||#D!=3||#P!=2,
    error("prime discriminant or splitting"));
  if(!bnfcertify(K)||K.cyc!=[2],error("class group"));
  my(r=select(z->z.e==2,P)[1],b=K.fu[1],A=K.gen[1]);
  b=b*nfeltnorm(K,-b);
  my(z=nfbasistoalg(K,bnfisprincipal(K,idealpow(K,A,2))[2]));
  for(i=0,3,
    my(a=z*b^(i%2)*(-1)^(i\2),t=[-1,a,b]);
    my(bits=(Q,s)->vector(3,j,(1-nfhilbert(K,t[j],s,Q))/2));
    if(sum(j=1,3,bits(D[j],-1)[2])==0,
      if(idealhnf(K,a)!=idealpow(K,A,2)||!issquare(nfeltnorm(K,a))||
         nfeltnorm(K,b)!=-1||idealval(K,r.gen[2],r)!=1,error("Kummer data"));
      print([p,bits(r,r.gen[2]),vecsort(vector(3,j,
        [bits(D[j],-1),bits(D[j],2),bnfisprincipal(K,D[j],0)[1]%2]))])));
}
"""


def fields():
    commands = "".join(f"test({p},{f})\n" for p, (f, _) in CASES.items())
    run = subprocess.run(["gp", "-fqs", "256M"], input=GP + commands,
                         text=True, capture_output=True, check=True)
    if run.stderr:
        raise ValueError(run.stderr)
    rows = [json.loads(line) for line in run.stdout.splitlines()]
    expected = []
    for p, (_, s) in CASES.items():
        expected.append([p, [1, 0, 0], [
            [[1, 0, 0], [0, 0, s], 0],
            [[1, 0, 0], [0, 1, s], 1],
            [[1, 0, 1], [0, 1, 0], 1]]])
    if rows != expected:
        raise ValueError(rows)
    for p, sign, data in rows:
        print("PASS", p, "Cl=C2, sign", sign, "dyadic", data)


def homogeneous():
    # Compare modulo the span of every monomial multiple of the relations.
    rels = ["uu", "uv", "ut", "xv", "xt", "tt+vv", "xxx+vvv"]
    basis = [[""], list("uxvt"), ["ux", "xx", "vv", "tv"],
             ["uxx", "vvv", "tvv"], []]

    def monomials(n):
        return combinations_with_replacement("tuvx", n)

    for n, wanted in enumerate(basis):
        bit = {m: 1 << i for i, m in enumerate(monomials(n))}
        pivots = {}

        def insert(row):
            while row:
                j = row.bit_length()
                if j not in pivots:
                    pivots[j] = row
                    return True
                row ^= pivots[j]
            return False

        for rel in rels:
            terms = rel.split("+")
            if len(terms[0]) <= n:
                for m in monomials(n - len(terms[0])):
                    insert(sum(bit[tuple(sorted(m + tuple(w)))] for w in terms))
        if (len(pivots) + len(wanted) != len(bit) or
                not all(insert(bit[tuple(sorted(w))]) for w in wanted)):
            raise ValueError((n, wanted))
    print("PASS homogeneous quotient", list(map(len, basis)))


def filtered():
    # Compute in the polynomial algebra truncated above degree three.
    # The homogeneous calculation proves fourth-power vanishing.
    mon = [w for i in range(4) for w in combinations_with_replacement("tuvx", i)]
    bit = {w: 1 << i for i, w in enumerate(mon)}

    def terms(words):
        row = 0
        for word in words:
            row ^= bit.get(tuple(sorted(word)), 0)
        return row

    for correction in (False, True):
        square = "tt+vv+tvv" if correction else "tt+vv"
        rels = ["uu", "uv", "ut", "xv", "xt", square, "xxx+vvv"]
        pivots = {}

        def reduce_row(row):
            for j in sorted(pivots, reverse=True):
                if row & (1 << j):
                    row ^= pivots[j]
            return row

        for w in mon:
            for rel in rels:
                row = reduce_row(terms(w + tuple(t) for t in rel.split("+")))
                if row:
                    pivots[row.bit_length() - 1] = row
        squares = {reduce_row(terms(t + t for t in w)) for i in range(5)
                   for w in combinations("tuvx", i)}
        if len(bit) - len(pivots) != 12 or len(squares) != (8 if correction else 4):
            raise ValueError((correction, pivots, squares))
    print("PASS square ranks 2 graded, 3 filtered")


if __name__ == "__main__":
    fields()
    homogeneous()
    filtered()
