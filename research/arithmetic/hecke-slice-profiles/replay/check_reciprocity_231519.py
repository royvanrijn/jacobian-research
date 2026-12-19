#!/usr/bin/env python3
"""The Hilbert reciprocity test at 231519, independent of the second norm.

Run check_two_factors.py separately for the cubic and first norm inputs.
Here the input from that step is (kappa, alpha, beta) = (1, 0, 1).
No degree-12 unit, class-group calculation or projected system solve is used.
"""

import ast
import itertools
import subprocess


# The charpoly and absolute norm bound the support. At odd primes above
# 3 and 7 check the valuations individually, including the ramified factors.
GP = r"""
{
P=x^3-x^2+58*x-96; Q=x^4-1698*x^2-55647;
S=polcompositum(P,Q,1)[1];
if(poldegree(S[1])!=12 || !polisirreducible(S[1]),error("degree"));
K=nfinit(S[1]); a=S[2]; b=S[3];
W=[-3941501742, 4788121383, -48901347,
   -1135033266, -94273311, 85603965,
       1265454, -2380455, 96867,
        674738, 54815, -54397];
w=sum(i=0,11,W[i+1]*a^(i%3)*b^(i\3))/133354944;
if(denominator(charpoly(w))!=1,error("integrality"));
if(abs(norm(w))!=2^38*3^14*7^4,error("norm"));
for(j=1,2,
  p=[3,7][j]; l=idealprimedec(K,p);
  vs=vecsort(vector(#l,i,idealval(K,w,l[i])));
  if(vs!=[[0,0,0,2,2,4,6],[0,0,0,0,0,0,4]][j],error("odd valuations"))
);
rs=polrootspadic(S[1],2,150);
if(#rs!=12,error("splitting"));
for(i=1,12,
  t=rs[i]; xx=subst(lift(a),x,t); zz=subst(lift(b),x,t);
  s=subst(lift(w),x,t); v=valuation(s,2); u=s/2^v;
  if(padicprec(xx,2)<8 || padicprec(zz,2)<9 || padicprec(u,2)<3,error("precision"));
  print([lift(xx)%256,lift(zz)%512,v,lift(u)%8])
);
}
"""

LETTERS = (46, 112, 99)
LOCAL = {  # z mod 512 -> valuations and odd parts mod 8 in cubic order
    129: ((2, 4, 6), (5, 1, 5)),
    81: ((6, 4, 0), (1, 1, 5)),
    383: ((2, 5, 3), (1, 7, 1)),
    431: ((5, 1, 0), (7, 5, 7)),
}
MASKS = {  # first two vertices -> four linear forms on a,b,l,g
    (129, 81): (4, 2, 10, 4),
    (129, 431): (6, 2, 8, 6),
    (81, 129): (4, 2, 14, 6),
    (81, 383): (6, 2, 14, 4),
    (383, 81): (7, 2, 10, 7),
    (383, 431): (5, 2, 8, 5),
    (431, 129): (7, 2, 13, 5),
    (431, 383): (5, 2, 13, 7),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_element():
    proc = subprocess.run(
        ["gp", "-fq", "-s", "128M"], input=GP, text=True, capture_output=True, check=True
    )
    require(not proc.stderr, proc.stderr)
    rows = [ast.literal_eval(line) for line in proc.stdout.splitlines()]
    expected = [
        [xi, z, m[i], u[i]]
        for z, (m, u) in LOCAL.items()
        for i, xi in enumerate(LETTERS)
    ]
    require(sorted(rows) == sorted(expected), "dyadic data")


def rotate(pair):
    x, y = pair
    return (x ^ y, x)


def apply_q(v):
    # Q = 1 + R_* U + R_*^{-1} U^{-1}
    out = []
    for i in range(4):
        left = rotate(v[i - 1])
        right = rotate(rotate(v[(i + 1) % 4]))
        out.append(tuple(x ^ y ^ z for x, y, z in zip(v[i], left, right)))
    return out


def vertices(x, y):
    """Expand two q-polynomials on the four vertices by Horner's rule."""
    v = [(0, 0)] * 4
    for i in reversed(range(4)):
        v = apply_q(v)
        v[0] = (v[0][0] ^ ((x >> i) & 1), v[0][1] ^ ((y >> i) & 1))
    return v


def triple(pair):
    x, y = pair
    return (y, x, x ^ y)


def pairing(order, e, f):
    total = 0
    for z, inertia, frobenius in zip(order, e, f):
        m, u = LOCAL[z]
        total += sum(bit * (unit % 4 == 3) for bit, unit in zip(triple(inertia), u))
        total += sum(bit * exponent for bit, exponent in zip(triple(frobenius), m))
    return total % 2


def masks(order):
    result = []
    for j in range(4):
        mask = 0
        for bit in (1, 2, 4, 8):
            v = [0] * 4
            v[j] = bit
            mask |= bit * pairing(order, vertices(*v[:2]), vertices(*v[2:]))
        result.append(mask)
    return tuple(result)


def verify_cancellation(order):
    row = masks(order)
    require(row == MASKS[order[:2]], (order, row))
    require(((row[0] >> 1) ^ (row[3] >> 1) ^ (row[2] >> 2)) & 1 == 0, "A+B+C")
    counts = [0, 0, 0]
    for i, j, k in itertools.product(range(4), repeat=3):
        a, b, ell, g = 2 + 4*i, 1, 4*j, 2 + 4*k
        e, f = vertices(a, b), vertices(ell, g)
        counts[0] += 1
        if pairing(order, apply_q(e), apply_q(f)):
            continue
        counts[1] += 1
        require(ell & 4, "coefficient of q^2")
        if pairing(order, e, f):
            continue
        counts[2] += 1
        product = 0
        for h in range(4):
            if a & (1 << h):
                product ^= g << h
        require(ell == (product & 15), "L1 != K1 G1")
    require(counts == [64, 32, 16], counts)


def main():
    verify_element()
    print("231519: integral Hilbert test, odd valuations and 12 dyadic places verified")
    orders = [(x, y, -x % 512, -y % 512) for x, y in itertools.permutations(LOCAL, 2)
              if (x + y) % 512]
    require(len(orders) == 8, "vertex orders")
    for order in orders:
        verify_cancellation(order)
    print("8 orders: 64 formal readings -> 32 after q -> 16 after both tests")
    print("L1 = K1 G1 in F2[q]/q^4 for every survivor")


if __name__ == "__main__":
    main()
