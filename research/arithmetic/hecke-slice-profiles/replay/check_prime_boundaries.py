#!/usr/bin/env python3
"""Check the two boundaries of the prime-level length formula in Section 8.

Run with Python 3 and PARI/GP. The level 3407 calculation uses relative
homology as in Appendix B. The 23 argument in the text uses only field
data and the dimension. A separate Hecke polynomial checks the refinements.
Neither calculation tests an integral comparison.
"""
import json
import subprocess

from check_59471_symbols import Manin, flat, mul, primary, restrict, shift, divide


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


if __name__ == "__main__":
    gp = subprocess.run(["gp", "-fq"], input=GP, capture_output=True,
                        text=True, check=True)
    assert not gp.stderr, gp.stderr
    small, large, types = map(json.loads, gp.stdout.splitlines())
    assert small == [-23, 1, 1, 3, 2, [1, 1, -1]]
    assert large == [-3407, [4], 1, 3, 1]
    assert types == [[3], [1, 2], [3], [3], [1, 1, 1]]
    print("Certified fields", small, large, types)
    probe(3407, {3, 7, 11})
