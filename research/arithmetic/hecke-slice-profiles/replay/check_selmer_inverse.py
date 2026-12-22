"""Finite arithmetic for the inverse Selmer examples. Python 3.12, optional GP.

The counting theorems are written arguments. No random twist samples.
"""
from itertools import product, combinations
from math import isqrt, prod

Q = (41, 97, 337, 353, 433)


def prime(p):
    return p > 1 and all(p % i for i in range(2, isqrt(p)+1))


def symbol(a, p):
    b = pow(a, (p-1)//2, p)
    return b if b < 2 else -1


def trace(p):
    return -sum(symbol(4*x**3 - 3*x*x - 34*x - 31, p) for x in range(p))


def witnesses():
    assert all(prime(q) and q % 8 == 1 and symbol(q, 431) == 1 for q in Q)
    found = {}
    for p in range(3, 5000, 2):
        if p in Q or p == 431 or not prime(p):
            continue
        signs = tuple(symbol(q, p) for q in Q)
        if signs.count(-1) == 1 and signs.index(-1) not in found:
            t = trace(p)
            if t % 2:
                found[signs.index(-1)] = p, t
        if len(found) == len(Q):
            break
    return [found[i] for i in range(len(Q))]


def binary_rank(columns):
    pivots = {}
    for col in columns:
        n = sum((x & 1) << i for i, x in enumerate(col))
        while n:
            j = n.bit_length()
            if j not in pivots:
                pivots[j] = n
                break
            n ^= pivots[j]
    return len(pivots)


def column(points, indices):
    return [prod(x[i] for i in indices) for x in points]


def check_basis(points, basis):
    assert len(set(points)) == len(points) == len(basis)
    assert binary_rank([column(points, m) for m in basis]) == len(points)
    return sum(map(len, basis))


def examples():
    # Coordinates are independent square classes. Check good operator
    # evaluations, including the normalization of all five shifts.
    ops = witnesses()
    print("isolating (prime, trace):", ops)
    bits = list(product(range(2), repeat=5))
    for v in bits:
        m = prod(q for q, x in zip(Q, v) if x)
        for i, (p, t) in enumerate(ops):
            assert (1-symbol(m, p))*t == 2*v[i]*t
    plane = [(0, 0), (1, 0), (0, 1), (1, 1)]
    frame = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    assert check_basis(plane, [(), (0,), (1,), (0, 1)]) == 4
    assert check_basis(frame, [(), (0,), (1,), (2,)]) == 3
    for points, size in [(plane, 8), (frame, 16)]:
        words = {tuple((c + sum(x*y for x, y in zip(v, row))) % 2
                       for v in points)
                 for row in product(range(2), repeat=len(points[0]))
                 for c in range(2)}
        assert len(words) == size
        if size == 8:
            assert all(sum(w) % 2 == 0 for w in words)
            # On a surviving three-space there are three upper entries.
            assert sum(binary_rank(cols) == 3
                       for cols in product(words, repeat=3)) == 168
    basis = [()] + [(i,) for i in range(5)] + [
        m for m in combinations(range(5), 2) if m != (2, 3)] + [(0, 1, 4)]
    for h in range(2):
        if h:
            points = [v for v in bits if v[0]*v[1] ^ v[2]*v[3] == v[4]]
        else:
            points = [v for v in bits if v[0]*v[1] == v[2]*v[3] and
                      (not v[4] or sum(v[:4]) in (0, 1, 4))]
        index = check_basis(points, basis)
        assert index == 26
        for v in points:
            a, b, c, d, e = (2*x for x in v)
            assert a*b+c*d == (2*e + 2*a*b - e*a*b if h else 2*a*b)
        print("configuration", h, "points", len(points), "index valuation", index,
              "coefficient of eab mod 2", h)



def pari_check():
    """Check all levels and full character lattices in a second calculation."""
    import subprocess
    program = r"""
E = ellinit([1,-1,1,-9,-8]);
P = [41,97,337,353,433];
L = [2069,907,197,449,677];
F = 4*x^3-3*x^2-34*x-31;
if(E.disc!=-431 || ellglobalred(E)[1]!=431 || ellap(E,2)!=-1, error("base"));
if(!polisirreducible(Mod(F,3)) || poldisc(F)!=-431*16, error("residual"));
v(a,i) = bittest(a,i-1);
lst(a) = prod(i=1,5,if(v(a,i),P[i],1));
w = vector(5,i,ellap(E,L[i]));
if(w!=[11,3,-15,15,-1],error("base traces"));
{
  for(a=0,31,
    m = lst(a);
    T = if(m==1,E,elltwist(E,m));
    if(ellglobalred(T)[1]!=431*m^2,error("level",a));
    if(vector(5,i,ellap(T,L[i]))!=vector(5,i,w[i]*(1-2*v(a,i))),error("trace",a))
  );
  print("32 levels, 160 traces OK")
}
sixA(a) = v(a,1)*v(a,2)==v(a,3)*v(a,4) && (!v(a,5)||hammingweight(a%16)<=1||a%16==15);
sixB(a) = (v(a,1)*v(a,2)+v(a,3)*v(a,4))%2==v(a,5);
{
  for(k=1,4,
    V = if(k==1,[0,5,6,3],if(k==2,[0,5,6,7],if(k==3,select(sixA,[0..31]),select(sixB,[0..31]))));
    B = matrix(#V,32,i,j,(-1)^hammingweight(bitand(V[i],j-1)));
    H = mathnf(B);
    if(matdet(H)!=2^[4,3,26,26][k],error("index",k));
    print("character lattice ",k," Smith factors ",matsnf(H));
    D = matrix(#V,5,i,j,2*v(V[i],j));
    ab = vector(#V,i,D[i,1]*D[i,2])~;
    if(k<=2,
      if((H^-1*ab%2==0)!=(k==2),error("plane product")),
      x1 = ab+vector(#V,i,D[i,3]*D[i,4])~;
      x2 = vector(#V,i,ab[i]*D[i,5])~;
      if((H^-1*x1)%2!=((k-3)*H^-1*x2)%2 || H^-1*x2%2==0,error("cubic"))
    )
  );
  print("lattices OK")
}
"""
    result = subprocess.run(["gp", "-fq"], input=program, text=True,
                            capture_output=True, check=True)
    if result.stderr or not result.stdout.endswith("lattices OK\n"):
        raise RuntimeError(result.stderr or result.stdout)
    print(result.stdout, end="")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pari", action="store_true", help=pari_check.__doc__)
    args = parser.parse_args()
    examples()
    if args.pari:
        pari_check()
