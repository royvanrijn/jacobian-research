#!/usr/bin/env python3
"""Check the field rows and finite algebra of P6.3, without eigenform data.

Run with Python 3 and PARI/GP. The density argument, the comparison of
lattices and bounds on the number of eigenpoints are written proofs.
"""
from collections import Counter
from itertools import product

from check_selmer_line import COMMON, LOCAL_TESTS, gp


FIELDS = r"""
{
  my(Q=[7,43,47], W=[2*y^2+4*y+7,y^2+y+1,y^2+3*y-11]);
  my(E=ellinit([1,0,0,0,-1]), T=apply(vertex,Q), A=vector(3), M, v);
  my(P=[line(1),line(2),line(3)], G=[P[3],P[3],P[1]]);
  require(E.disc==-431&&ellglobalred(E)[1]==431,"base");
  for(i=1,3,
    my(q=Q[i],a=q*W[i]*u^(i!=2));
    require(isprime(q)&&kronecker(-431,q)==-1&&nfeltnorm(K,W[i])==q,"simple factor");
    require(idealval(K,a,T[i][2][1])==2&&idealval(K,a,T[i][2][2])==1,"support");
    require((q+1-ellap(E,q))%4==2,"trace correction");
    require(bits(a)==(i!=1)*P[2],"inertia bits");
    require(vector(3,j,((dy(a)[j]^2-1)/8)%2)==G[i],"Frobenius bits");
    A[i]=a);
  v=vector(3,i,localbit(T[i],u,0));
  M=matrix(3,3,i,j,localbit(T[i],A[j],i==j));
  require(v==[0,1,1]&&M==matrix(3,3,i,j,1),"matrix");
  for(n=2,3,
    my(S=state(T[1..n]));
    require(S==[n-2,2],"strict rank and line");
    print([Q[1..n],S]))
}
{
  my(R=select(r->r.e==2,idealprimedec(K,431))[1],E=ellinit([1,0,0,0,-1]));
  for(i=1,2,
    my(q=[17,373][i],w=[19*y^2-y-87,-9*y^2-5*y+53][i]);
    my(z=nfeltnorm(K,w),T=vertex(q),a=w*z,B=dy(w));
    require(isprime(q)&&abs(z)==q&&kronecker(-431,q)==-1,"reflection and generator");
    require(nfmodpr(K,w,R)^215==1&&B==[[1,7,1],[5,3,5]][i],"normalisation");
    require(bits(a)==line(2)&&localbit(T,u,0)==1&&localbit(T,a,1)==0,"M,v");
    require((q+1-ellap(E,q))%4==0&&state([T])==[0,2],"diagonal and line");
    require(vector(3,j,((B[j]^2-1)/8)%2)==vector(3,j,i-1),"scalar Frobenius");
    print([q,B,i-1]))
}
{
  my(Q=[37,47],T=apply(vertex,Q),W=[-7*y^2+11*y+9,y^2+3*y-11]);
  my(R=select(r->r.e==2,idealprimedec(K,431))[1],A=vector(2),M,v);
  for(i=1,2,
    my(q=Q[i],x=W[i],z=nfeltnorm(K,x));
    require(isprime(q)&&kronecker(-431,q)==-1&&abs(z)==q,"transvection");
    require(nfmodpr(K,x,R)^215==1&&dy(x)==[[1,1,3],[5,5,7]][i],"normalisation");
    A[i]=x*z*u;
    require(bits(A[i])==line(2),"inertia");
    require(vector(3,j,((dy(A[i])[j]^2-1)/8)%2)==line(1),"Frobenius"));
  M=matrix(2,2,i,j,localbit(T[i],A[j],i==j));
  v=vector(2,i,localbit(T[i],u,0));
  require(M==matid(2)&&v==[1,1]&&state(T)==[0,1],"joint matrix and line");
  print([Q,apply(dy,W),state(T)])
}
"""


def need(condition, message):
    if not condition:
        raise ArithmeticError(message)


def matrices(t):
    bits = [(i, j) for i in range(t) for j in range(i, t)]
    for m in range(1 << len(bits)):
        rows = [0] * t
        for bit, (i, j) in enumerate(bits):
            if m >> bit & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        yield rows


def dot(x, y):
    return (x & y).bit_count() & 1


def systems(rows, v):
    """Vectors are bit masks, with y above the t coordinates of x."""
    t = len(rows)
    delta = sum((r & (1 << i)) for i, r in enumerate(rows))
    solutions = [[], []]
    for xy in range(2 << t):
        x, y = xy % (1 << t), xy >> t
        a = sum(dot(r, x) << i for i, r in enumerate(rows)) ^ (v * y)
        for tag in (0, 1):
            if a == tag * delta:
                solutions[tag].append((xy, y + 2 * dot(x, v)))
    return delta, *solutions


def projectors():
    count = 0
    for t in range(1, 5):
        for rows in matrices(t):
            for v in range(1 << t):
                delta, ker, aff = systems(rows, v)
                lines = {l for _, l in ker if l}
                need(len(lines) == 1 and len(aff) == len(ker), "translate")
                line, = lines
                b = len(ker).bit_length() - 2
                for xy, coeff in aff:
                    y = xy >> t
                    h = ((t + 1) & 1) ^ dot(delta, xy)
                    # Matrix in the P1,P2 basis, represented by its two columns.
                    col = [1 - h + (coeff & 2), y + 2 * h]
                    need(len(set(col + [0])) == 2, "projector rank")
                    image = (col[0] if line & 1 else 0) ^ (col[1] if line & 2 else 0)
                    need(image == (b & 1) * line, "projector on the global line")
                count += 1
    return count


def reading(xy, values):
    out = 0
    for i, g in enumerate(values):
        if xy >> i & 1:
            out ^= g
    return out


def accepted(ker, aff, values):
    line = next(l for _, l in ker if l)
    if any(reading(x, values) != line for x, l in ker if x and not l):
        return False
    return all(reading(x, values) for x, _ in aff)


def scalar_counts():
    """Enumerate both traceless matrices over the two-prime system."""
    delta, ker, aff = systems([3, 3], 2)
    s1, = [xy for xy, line in ker if line == 2]
    base = next(xy for xy, _ in aff if xy < 4)
    # A three-bit mask indexes the basis n1,n2,n3. The identity
    # has mask 7, and the fundamental unit contributes n1+n3.
    counts = Counter()
    degrees = Counter()
    seen = set()
    for cols in product(range(8), repeat=2):
        def full(xy):
            return reading(xy & 3, cols) ^ (5 if (xy >> 2) ^ dot(delta, xy) else 0)

        a, b = full(s1), full(base)
        seen.add((a, b))
        g, g0 = (reading(z, (1, 2, 3)) for z in (a, b))
        if g not in (0, 2):
            counts[3, 3] += 1
        else:
            scalar = int(a in (7, 7 ^ 2))
            need(a == (7 * scalar) ^ g, "scalar splitting at P2")
            # A 5 or a 4 in the last bins is a lower bound.
            counts[4 if scalar else 5, 3 if g or g0 else 4] += 1
            if scalar:
                # The degree of det(p+(beta+Y)l, G(Y)(p+(beta+Y)l))
                # counts full-depth points if the reduction is nonzero.
                # Here l=P2, p=P1, so it reads b21 + b12*(beta+Y)^2.
                keys = set()
                for beta in (0, 1):
                    coefs = ((g0 >> 1) ^ ((g0 & 1) * beta), g >> 1, g0 & 1)
                    keys.add(max((j for j, v in enumerate(coefs) if v), default=-1))
                need(len(keys) == 1, "degree independent of translation")
                degrees[keys.pop()] += 1
    need(degrees == {2: 8, 1: 4, 0: 2, -1: 2}, "depth counts at n=4")
    print("Dimension four, counts by degree (2,1,0,zero polynomial):",
          [degrees[j] for j in (2, 1, 0, -1)])
    need(len(seen) == 64, "independent matrix readings")
    need(counts == {(3, 3): 32, (4, 3): 14, (5, 3): 14, (4, 4): 2, (5, 4): 2},
         "unrestricted b=0 frequencies")
    return counts


def joint():
    """Check the graph formula over every invertible matrix through four vertices."""
    count = 0
    for t in range(1, 5):
        ones = (1 << t) - 1
        for rows in matrices(t):
            delta, ker, aff = systems(rows, ones)
            if delta != ones or len(ker) != 2:
                continue
            base, = [xy for xy, _ in aff if xy < 1 << t]
            direction, = [xy for xy, line in ker if line]
            h = t % 2
            line = 1 ^ (h << 1)
            need(ker == [(0, 0), (base | (1 << t), line)], "relaxed line")
            for cols in product((0, 4, 3, 7), repeat=t):
                # n1+n3 is the unit column, with mask 5.
                G0 = reading(base, cols) ^ (5 * h)
                G = G0 ^ 5
                g, g0 = [reading(v, (1, 2, 3)) for v in (G, G0)]
                R = reading(base, tuple(v & 1 for v in cols))
                S = reading(base, tuple((v & 1) ^ (v >> 2) for v in cols))
                need(g0 == (2*h ^ 3*S) and g == (g0 ^ 2), "projected values")
                if not (h or S):
                    need(g not in (0, line), "full depth")
                else:
                    need(g in (0, line) and g0 not in (0, line), "two full points")
                    need(G == (7*R ^ (1 << (line-1) if g else 0)), "scalar")
                count += 1
    return count


def checks():
    # The two observed matrix pairs have independent x-projections on
    # the enlarged solution space. Enumerate all choices of the new columns.
    sizes = Counter()
    for t in (2, 3):
        _, ker, aff = systems([(1 << t) - 1] * t, (1 << t) - 2)
        need(accepted(ker, aff, (3, 3, 1)[:t] + (2,)), "field example")
        line = next(l for _, l in ker if l)
        for cols in product(range(4), repeat=t):
            values = cols + (2,)
            if accepted(ker, aff, values):
                inside = all(reading(x, values) in (0, line) for x, _ in ker)
                sizes[t-2, inside] += 1
    need(sizes == {(0, False): 4, (0, True): 5, (1, True): 4}, "conditional fractions")
    # In a basis with L first, N(a,b) has off-diagonal entries a,b.
    # Test the polynomial as coefficients, not as a function on F_2.
    for beta in (0, 1):
        possible = 0
        for a, b, c in product(range(2), repeat=3):
            poly = (a ^ (b & beta), c, b)
            possible += any(poly)
            need(not b or poly[2] == 1, "quadratic term")
        need(possible == 7, "seven nonzero reductions")
    return sizes


if __name__ == "__main__":
    print("Added primes, strict dimension and line index")
    print(gp(COMMON + LOCAL_TESTS + FIELDS))
    print("Matrix and vector pairs checked:", projectors())
    print("Graph and local bit choices checked:", joint())
    counts = checks()
    print("Accepted at b=0, full and smaller depth:", counts[0, False], counts[0, True], "of 16")
    print("Accepted at b=1, smaller depth:", counts[1, True], "of 64")
    print("Unfiltered (n capped at 5, m capped at 4) out of 64:", dict(scalar_counts()))
