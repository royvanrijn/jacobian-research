#!/usr/bin/env python3
"""Synthesize two determinant rows from the first norm at 231519.

Run with Python 3 and PARI/GP 2.15.4. The integral basis is a search
coordinate choice. A final check identifies the result in the fixed
power basis. No Hecke matrices, degree-12 unit basis or lifted readings.
"""

import ast
import itertools
import subprocess


FIELD = r"""
{
P=x^3-x^2+58*x-96; Q=x^4-1698*x^2-55647;
S=polcompositum(P,Q,1)[1];
T=polredabs(S[1],1); K=nfinit(T[1]);
a=subst(lift(S[2]),x,T[2]); b=subst(lift(S[3]),x,T[2]);
roots=polrootspadic(T[1],2,120);
tags=vector(12,i,[lift(subst(lift(a),x,roots[i]))%256,lift(subst(lift(b),x,roots[i]))%512]);
if(#roots!=12 || #Set(tags)!=12,error("dyadic places"));
}
"""
# Work up to overall sign. c is the constant and at most four other
# coefficients are +/-1. Only examine unit parts after checking that
# the valuation parity is nonconstant in at least one cubic triple.
SEARCH = r"""
{
print(tags); checked=0;
}
search(v,left,first)=
{
  if(first>2,
    my(y=nfbasistoalg(K,v),C=charpoly(-y),n,w,fac,d,vals,m);
    for(c=-2,2,
      checked++;
      n=abs(subst(C,x,c));
      if(!issquare(n/2^valuation(n,2)),next);
      w=y+c; fac=idealfactor(K,w);
      if(sum(j=1,matsize(fac)[1],(fac[j,1].p!=2)*(fac[j,2]%2)),next);
      d=vector(12,j,subst(lift(w),x,roots[j]));
      m=vector(12,j,valuation(d[j],2));
      if(sum(j=1,12,m[j]>=padicprec(d[j],2)),error("precision"));
      if(!sum(i=1,12,sum(j=1,12,(tags[i][2]==tags[j][2])*((m[i]+m[j])%2))),next);
      vals=vector(12,j,my(u=d[j]/2^m[j]);if(padicprec(u,2)<2,error("unit"));[m[j]%2,lift(u)%4]);
      print([Vec(v)+concat(c,vector(11)),n,vals])
    )
  );
  if(left>0,
    for(j=first,12,
      forstep(signbit=if(first==2,1,-1),1,2,
        v[j]=signbit; search(v,left-1,j+1); v[j]=0
      )
    )
  )
};
search(vector(12)~,4,2);
print(checked)
"""

# Used only AFTER solving for, and minimizing, the two certificates.
CHECK = r"""
{
v=WINNER~; w=nfbasistoalg(K,v);
W=[-2640351222,-94581351,-66584727,-406961790,-23170503,-5317791,
   2403126,72135,39159,205246,16679,2815];
if(w!=sum(i=0,11,W[i+1]*a^(i%3)*b^(i\3))/266709888,error("polynomial"));
if(denominator(charpoly(w))!=1 || abs(norm(w))!=2^29*3^2,error("norm"));
pr=idealprimedec(K,3);
if(vecsort(vector(#pr,i,idealval(K,w,pr[i])))!=[0,0,0,0,0,0,2],error("valuation at 3"));
actual=vector(12,j,my(y=subst(lift(w),x,roots[j]),m=valuation(y,2),u=y/2^m);
  if(padicprec(u,2)<2,error("precision"));concat(tags[j],[m,lift(u)%4]));
print(actual)
}
"""


def require(value, message):
    if not value:
        raise ValueError(message)


def gp(code):
    result = subprocess.run(
        ["gp", "-fq", "-s", "128M"], input=FIELD + code,
        check=True, capture_output=True, text=True,
    )
    require(not result.stderr, result.stderr)
    return [ast.literal_eval(line) for line in result.stdout.splitlines()]


LETTERS = (46, 112, 99)
ROOTS = (129, 81, 383, 431)
# Masks in powers of q. The first norm gives (a,b,l,g) modulo q^2
# and b=1 is fixed exactly. These are formal basis vectors, not solutions.
BASE = (2, 1, 0, 2)
UNKNOWN = [(x, 0, y, z) for x, y, z in
           ((4, 0, 0), (8, 0, 0), (0, 4, 0), (0, 8, 0), (0, 0, 4), (0, 0, 8))]


def derivative(v):
    a, _, ell, g = v
    return (ell ^ (a << 1) ^ (g << 1)) & 15


def pack(bits):
    return sum(bit << i for i, bit in enumerate(bits))


TARGETS = tuple(pack((derivative(v) >> j) & 1 for v in UNKNOWN) for j in (2, 3))


def expand(x, y):
    """Expand using Q = 1 + R U + R^(-1) U^(-1), R(x,y)=(x+y,x)."""
    v = [(0, 0)] * 4
    for degree in reversed(range(4)):
        w = []
        for i, (s, t) in enumerate(v):
            a, b = v[i - 1]
            c, d = v[(i + 1) % 4]
            w.append((s ^ a ^ b ^ d, t ^ a ^ c ^ d))
        w[0] = (w[0][0] ^ ((x >> degree) & 1), w[0][1] ^ ((y >> degree) & 1))
        v = w
    return [(t, s, s ^ t) for s, t in v]


def hilbert(test, order, v, shift):
    a, b, ell, g = [(x << shift) & 15 for x in v]
    e, f = expand(a, b), expand(ell, g)
    total = 0
    for i, z in enumerate(order):
        for j, xi in enumerate(LETTERS):
            parity, odd_part = test[xi, z]
            total ^= (e[i][j] & (odd_part == 3)) ^ (f[i][j] & parity)
    return total


def combine(rows, selector):
    value = 0
    for i, row in enumerate(rows):
        if (selector >> i) & 1:
            value ^= row
    return value


def solve(rows):
    """Eliminate rows, tracking combinations. Never solve for the readings."""
    basis = {}
    for i, x in enumerate(rows):
        mask = 1 << i
        while x:
            k = x.bit_length() - 1
            if k not in basis:
                basis[k] = (x, mask)
                break
            u, v = basis[k]
            x ^= u
            mask ^= v
    selectors = []
    for target in TARGETS:
        x, mask = target, 0
        while x:
            k = x.bit_length() - 1
            if k not in basis:
                return len(basis), None
            u, v = basis[k]
            x ^= u
            mask ^= v
        require(combine(rows, mask) == target, "elimination")
        selectors.append(mask)
    return len(basis), selectors

def main():
    tags, *items, count = gp(SEARCH)
    require(count == 17105 and len(items) == 12, "check GP basis and search")
    require(set(map(tuple, tags)) == set(itertools.product(LETTERS, ROOTS)), "places")
    tests = [dict(zip(map(tuple, tags), vals, strict=True)) for _, _, vals in items]
    print(f"{count} candidates, {len(tests)} admissible tests, target masks {TARGETS}")
    orders = [(x, y, -x % 512, -y % 512)
              for x, y in itertools.permutations(ROOTS, 2) if (x + y) % 512]
    systems = {}
    for order in orders:
        rows = [pack(hilbert(test, order, v, j) for v in UNKNOWN)
                for test in tests for j in (0, 1)]
        rank, selectors = solve(rows)
        require(rank == 6 and selectors, "target outside row span")
        systems[order] = rows
        if order == ROOTS:
            indices = [[i for i in range(len(rows)) if (m >> i) & 1] for m in selectors]
            require(indices == [[2, 3, 8], [0, 1, 2, 10]], "displayed row combinations")
            print("rank", rank, "initial row indices", indices)

    # The full binary problems are solved. Minimize the number of test
    # elements shared by both targets, counting a q-shift at no extra cost.
    # A nonzero target cannot have support zero.
    winners = [i for i in range(len(items))
               if all(solve(rows[2*i:2*i+2])[1] for rows in systems.values())]
    require(len(winners) == 1, "unique single element in this pool")
    i = winners[0]
    vector, norm, _ = items[i]
    print("minimum support 1, vector", vector, "absolute norm", norm)
    [readings] = gp(CHECK.replace("WINNER", str(vector)))
    expected = [
        [xi, z, int(ms[k]), int(us[k])] for k, xi in enumerate(LETTERS)
        for z, (ms, us) in zip(ROOTS, [("400", "331"), ("212", "311"),
                                      ("552", "311"), ("116", "113")])
    ]
    require(sorted(readings) == sorted(expected), "witness table")

    # Only now evaluate the offsets on the known first-norm data.
    for order, rows in systems.items():
        pair = rows[2*i:2*i+2]
        _, selectors = solve(pair)
        rhs = [hilbert(tests[i], order, BASE, j) for j in (0, 1)]
        expected_first = (29, 1) if order[0] in (129, 383) else (25, 0)
        require((pair[0], rhs[0]) == expected_first and (pair[1], rhs[1]) == (4, 1),
                "published restricted rows")
        corrections = [combine(rhs, mask) for mask in selectors]
        # BASE has l+a*g=q^2, so the two base coefficients are (1,0).
        determinant = (1 ^ corrections[0], corrections[1])
        require(determinant == (0, 0), "unexpected determinant")
        print(order[:2], "rows", pair, "offsets", rhs, "determinant", determinant)


if __name__ == "__main__":
    main()
