#!/usr/bin/env python3
"""Internal full relative-homology check at 3407 and 83591. Python 3.12.

The field inputs and prediction are separate. No saved matrices are read.
Columns over F_2 are encoded as ints. A rank equal to half the cut dimension
certifies that reduction of the integral Hecke algebra acts faithfully.
"""
from functools import reduce

from check_59471_symbols import (Manin, add, divide, flat, mul, primary,
                                 rank, restrict, shift)


def independent(mats):
    basis, pivots = [], {}
    for a in mats:
        r = divide(pivots, flat(a))[0]
        if r:
            basis.append(a)
            pivots[r.bit_length()] = (r, 0)
    return basis


def probe(p, h, inert, primes):
    m = Manin(p)
    rows = primary(shift(m.hecke(3)))
    assert len(rows) == 4*h+12
    ops = {}
    for ell in primes:
        op = restrict(m.hecke(ell), rows)
        ops[ell] = shift(op) if ell == 2 or ell in inert else op
        assert len(primary(ops[ell])) == len(rows)
    u = shift(restrict(m.fricke(), rows))
    t = ops[2]
    v = ops[17] if p == 3407 else ops[7]
    x = add(ops[5], v) if p == 3407 else ops[37]
    y = add(x, v)
    gens = [u, x, v, t]
    assert all(mul(a, b) == mul(b, a) for a in gens for b in gens)
    identity = [1 << i for i in range(len(rows))]
    zero = [0]*len(rows)

    def mon(word):
        return reduce(mul, (dict(u=u, x=x, v=v, t=t, y=y)[c] for c in word),
                      identity)

    def poly(*terms):
        return reduce(add, (mon('v'*j) if j >= 0 else mon('t'+'v'*(-j))
                            for j in terms), zero)

    basis = ([mon('v'*i) for i in range(h+1)] +
             [mon('t'+'v'*i) for i in range(h)] +
             [mon(w) for w in ['x', 'xx', 'u', 'ux', 'uxx']])
    assert len(independent(basis)) == len(basis) == len(rows)//2
    assert mon('uu') == mon('v'*(h+1)) == mon('t'+'v'*h) == zero
    assert mon('xxx') == poly(h) != zero
    if p == 3407:
        assert mon('xyy') == mon('yyyyy') == poly(5)
        assert mon('xv') == mon('xt') == zero
        assert mon('uv') == poly(4, 5) and mon('ut') == poly(-3, -4)
        assert mon('tt') == poly(2, -2)
        starts = [identity, t, u, add(x, poly(3))]
    else:
        assert mon('xyy') == poly(7, -7)
        assert mon('xv') == poly(6, 8, -6)
        assert mon('xt') == poly(7, 9, -5)
        assert mon('uv') == poly(8, -5, -6, -8)
        assert mon('ut') == poly(6, 7, 8, -6, -8)
        assert mon('tt') == poly(2, 4, -2, -4)
        starts = [identity, t, add(u, poly(-4, -5)), add(x, poly(5, -5))]

    chains = []
    for a, length in zip(starts, [h+1, h, 3, 2], strict=True):
        for _ in range(length):
            chains.append(a)
            a = mul(y, a)
        assert a == zero
    assert len(independent(chains)) == len(basis)
    layers = [basis]
    for _ in range(h+1):
        layers.append(independent(mul(g, a) for a in layers[-1] for g in gens))
    dims = list(map(len, layers))
    hilbert = [a-b for a, b in zip(dims, dims[1:])]
    assert dims[-1] == 0 and hilbert == [1, 4, 4, 3]+[2]*(h-3)
    ords = [max(i for i, layer in enumerate(layers)
                if len(independent(layer+[mon(word)])) == len(layer))
            for word in ('xy', 'xyy', 'xxx')]
    assert ords == [2, 5 if p == 3407 else 7, h]
    socle = len(basis)-rank([sum(flat(mul(g, a)) << (i*len(rows)**2)
                                 for i, g in enumerate(gens)) for a in basis])
    sign = len(independent(mul(u, a) for a in basis))
    assert socle == 3 and sign == h+2
    print("PASS", p, "cut", len(rows), "basis", len(basis), "Hilbert", hilbert,
          "orders XY XYY XXX", ords, "sign rank", sign, "socle", socle)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    probe(3407, 5, {3, 7, 11}, [5, 7, 11, 13, 2, 17])
    probe(83591, 9, {3, 13, 17}, [5, 7, 11, 13, 17, 2, 37])
