#!/usr/bin/env python3
"""Check the two illustrations in Sections 6.3 and 6.4 using PARI/GP 2.15.4.

This reads no Hecke data. The class-character quotient is a written proof.
"""
import json
import subprocess


def require(test, label):
    if not test:
        raise ValueError(label)


def main():
    program = """
    {
      c=29908; n=27*c^2-17^3;
      k=nfinit(x^3-17*x-2*c);
      if(c%56!=4||!issquarefree(n)||k.disc!=-n||#idealprimedec(k,2)!=3,error("family"));
      print([n,Vec(factor(n)[,1])]);
      K=bnfinit(x^3+41*x-106,1);
      if(!bnfcertify(K)||K.disc!=-36191||!isprime(-K.disc)||#idealprimedec(K,2)!=3,error("prime level"));
      if(K.cyc!=[2,2],error("class group"));
      pp=[7,11,23];
      rows=vector(3,i,my(d=idealprimedec(K,pp[i]),v=select(t->t.f==2,d));
        if(#d!=2||#v!=1,error("splitting type"));
        Vec(bnfisprincipal(K,v[1],0)));
      print([K.disc,K.cyc,rows])
    }
    """
    raw = subprocess.run(["gp", "-q"], input=program, text=True, capture_output=True, check=True)
    require(not raw.stderr, raw.stderr)
    (n, factors), (disc, group, rows) = map(json.loads, raw.stdout.splitlines())
    require(n == 24151183615 and factors == [5, 13, 29, 79, 157, 1033], "six primes")
    require(disc == -36191 and group == [2, 2], "cubic field")
    # The first two classes form a basis, independently of PARI's choice of coordinates.
    a, b, d = rows
    require((a[0]*b[1] - a[1]*b[0]) % 2 == 1, "independent classes")
    require([x ^ y for x, y in zip(a, b)] == d, "third class")
    print(f"PASS c=29908, N={n}, factors {factors}, length bound {2**(len(factors)+1)}")
    print(f"PASS disc={disc}, Cl={group}, degree-two primes at 7,11,23 give {rows}")


if __name__ == "__main__":
    main()
