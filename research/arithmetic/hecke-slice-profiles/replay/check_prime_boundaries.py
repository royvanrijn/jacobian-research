#!/usr/bin/env python3
"""Check the two boundaries of the prime-level length formula in Section 8.

Run with Python 3 and PARI/GP. The level 3407 calculation uses relative
homology as in Appendix B. The 23 argument in the text uses only field
data and the dimension. A separate Hecke polynomial checks the refinements.
At 3407 we also check the inputs to Theorem 7.19. The proof that the
cubic vanishes in the universal special fibre is a written argument.
"""
import json
import subprocess

from check_59471_symbols import Manin, add, flat, mul, primary, restrict, shift, divide


GP = r"""
{
  K=bnfinit(x^3-x-1,1);
  print([K.disc,K.no,bnfcertify(K),idealprimedec(K,2)[1].f,mfdim([23,2],1),
         Vec(charpoly(mfheckemat(mfinit([23,2],1),2)))]);
  K=bnfinit(x^3-x^2+10*x+16,1);
  print([K.disc,K.cyc,bnfcertify(K),#idealprimedec(K,2),isprime(3407)]);
  print(vector(5,i,vecsort(apply(v->v.f,idealprimedec(K,prime(i+1))))));
}
"""


# Coordinates of odd valuations in the class group modulo 2. Number
# the split primes by their readings, not by a PARI ordering.
FIELD = r"""
{
  f=y^3-y^2+10*y+16; K=bnfinit(f,1);
  a=Mod(4*y+5,f); b=Mod((-3*y^2+7*y-40)/2,f);
  g=a*b; D=-3407; A=D*g; B=-g;
  C=Mod((-5*y^2+77*y+438)/998,f);
  Q=Mod((3965*y^2+58699*y-23982)/13600744,f);
  W=[-1,a,b];
  clbit=(P->bnfisprincipal(K,P,0)[1]%2);
  bits=((P,d)->vector(3,i,(1-nfhilbert(K,W[i],d,P))/2));
  row=(P->bits(P,nfbasistoalg(K,P.gen[2])));
  print([K.cyc,bnfcertify(K),norm(a),norm(b),C^2-A*Q^2==B]);
  P=idealprimedec(K,2);
  print(vecsort(vector(#P,i,[idealval(K,g,P[i]),idealval(K,C,P[i]),
                              clbit(P[i]),bits(P[i],-1),bits(P[i],2)])));
  P=idealprimedec(K,3407);
  print(vecsort(vector(#P,i,[P[i].e,clbit(P[i]),row(P[i])])));
  forprime(p=5,17, if(p==5||p==17,
    P=select(V->V.f==2,idealprimedec(K,p)); print([#P,row(P[1])])));
  L=idealfactor(K,C);
  print(vecsort(vector(matsize(L)[1],i,[L[i,1].p,L[i,1].f,L[i,2],clbit(L[i,1])])));
}
"""


def field_inputs():
    gp = subprocess.run(["gp", "-fq"], input=FIELD, capture_output=True,
                        text=True, check=True)
    assert not gp.stderr, gp.stderr
    cert, dyadic, tame, five, seventeen, divisors = map(json.loads, gp.stdout.splitlines())
    assert cert == [[4], 1, 1, -16, 1]
    expected = [[4, 0, 1, [1, 0, 0], [0, 1, 1]],
                [0, 3, 0, [1, 0, 0], [0, 0, 0]],
                [0, 3, 1, [1, 0, 1], [0, 1, 1]]]
    assert dyadic == sorted(expected)
    assert tame == [[1, 0, [1, 0, 1]], [2, 0, [1, 0, 0]]], tame
    assert (five, seventeen) == ([1, [0, 1, 0]], [1, [0, 1, 1]])
    assert divisors == [[2, 1, 3, 0], [2, 1, 3, 1], [499, 1, -1, 1]]
    # Odd local parity at primes 1 and 3 over 2 and the unique pole.
    assert (expected[0][2] + expected[2][2] + divisors[-1][-1]) % 2 == 1
    print("3407 norm, dyadic and tame readings, T5, T17, divisor",
          cert, dyadic, tame, five, seventeen, divisors)


def basis(mats):
    keep, pivots = [], {}
    for M in mats:
        w = divide(pivots, flat(M))[0]
        if w:
            pivots[w.bit_length()] = (w, 0)
            keep.append(M)
    return keep


def algebra(gens):
    a = [[1 << i for i in range(len(gens[0]))]]
    while True:
        b = basis(a + [mul(g, x) for g in gens for x in a])
        if len(a) == len(b):
            return a
        a = b


def chains(rows, m, u, t, y, layers):
    x = add(y, restrict(m.hecke(17), rows))
    gens = [u, x, y, t]
    assert all(mul(a, b) == mul(b, a) for a in gens for b in gens)
    identity = [1 << i for i in range(len(rows))]

    def times_y(n, v):
        for _ in range(n):
            v = mul(y, v)
        return v

    starts = [identity, t, u, add(x, times_y(3, identity))]
    lengths = [6, 5, 3, 2]
    strings = [[times_y(i, v) for i in range(h)]
               for h, v in zip(lengths, starts, strict=True)]
    assert len(basis(sum(strings, []))) == 16
    ends = [s[-1] for s in strings]
    assert all(not any(mul(y, v)) for v in ends)
    assert all(not any(mul(g, v)) for g in gens for v in ends[:3])
    assert mul(x, ends[3]) == ends[0]
    assert len(basis(layers[2] + gens)) == 15
    for i, vs in [(2, [u, t, x, y]), (3, [u, t, y])]:
        assert len(basis(layers[i+1] + [times_y(i-1, g) for g in vs])) == len(layers[i])
    assert len(basis([times_y(3, t), times_y(4, identity),
                      times_y(4, t), times_y(5, identity)])) == len(layers[4]) == 4
    assert not any(mul(u, u)) and not any(mul(x, t))
    assert mul(x, x) == mul(x, y)
    assert mul(u, t) == add(times_y(3, t), times_y(4, t))
    assert mul(u, x) == add(mul(u, y), add(times_y(2, x), times_y(4, identity)))
    assert mul(t, t) == add(mul(x, y), add(mul(y, y), times_y(2, t)))
    print("3407 T5 chains", lengths, "socle dimension 3, x*y^2 = y^5 != 0")


def probe(n, inert):
    m = Manin(n)
    rows = [1 << i for i in range(len(m.free))]
    d = {}
    for ell in [3, 5, 7, 11, 13, 2]:
        a = restrict(m.hecke(ell), rows)
        if ell == 2 or ell in inert:
            a = shift(a)
        cut = primary(a)
        rows = mul(rows, cut)
        d = {j: restrict(b, cut) for j, b in d.items()}
        d[ell] = restrict(a, cut)
    u = shift(restrict(m.fricke(), rows))
    t = d.pop(2)
    C = algebra([u, *d.values()])
    A = basis(C + [mul(t, x) for x in C])
    uC = basis(mul(u, x) for x in C)
    uA = basis(mul(u, x) for x in A)
    rad = basis(mul(g, x) for g in [u, *d.values()] for x in C)
    sq = basis(mul(g, x) for g in [u, *d.values()] for x in rad)
    # Close under the indicated shifts including the dyadic mark.
    gens = [u, t, *d.values()]
    assert len(algebra(gens)) == len(A)
    layers = [A]
    while layers[-1]:
        layers.append(basis(mul(g, x) for x in layers[-1] for g in gens))
        assert len(layers[-1]) < len(layers[-2])
    dims = [len(layer) for layer in layers]
    assert dims == [16, 15, 11, 7, 4, 2, 0]
    result = (len(rows), len(A), len(C), len(uC), len(C) - len(uC),
              len(uA), len(rad) - len(sq))
    assert result == (32, 16, 11, 5, 6, 7, 3)
    print(n, "homology, A, C, uC, C/uC, uA, e(C*)", result)
    print("Radical powers", dims)
    chains(rows, m, u, t, d[5], layers)


if __name__ == "__main__":
    gp = subprocess.run(["gp", "-fq"], input=GP, capture_output=True,
                        text=True, check=True)
    assert not gp.stderr, gp.stderr
    small, large, types = map(json.loads, gp.stdout.splitlines())
    assert small == [-23, 1, 1, 3, 2, [1, 1, -1]]
    assert large == [-3407, [4], 1, 3, 1]
    assert types == [[3], [1, 2], [3], [3], [1, 1, 1]]
    print("Certified fields", small, large, types)
    field_inputs()
    probe(3407, {3, 7, 11})
