#!/usr/bin/env python3
"""Projected finite system and one-unit norm test for X^2 J at 231519.

Run with Python 3.12 and PARI/GP 2.15.4. The field assumptions and the
first norm are checked in check_two_factors.py. Here the exact units
are inputs, with integrality checked by characteristic polynomials.
This uses neither modular symbols nor a class group of the degree-12 field.
"""
import json
from itertools import product
from math import prod
import subprocess


PROGRAM = r"""
{
  P=x^3-x^2+58*x-96; f=x^4-1698*x^2-55647;
  if(849^2-337*48^2!=-687*9^2 || nfdisc(f)!=-687*337^2,error("quartic"));
  S=polcompositum(P,f,1)[1];
  if(poldegree(S[1])!=12||!polisirreducible(S[1]),error("degree"));
  a=S[2]; z=S[3];
  if(subst(P,x,a)!=0||subst(f,x,z)!=0,error("coordinates"));
  B0=bnfinit(P,1);
  if(!bnfcertify(B0)||B0.disc!=-231519||B0.no!=1,error("cubic"));
  eta1=lift(-norm(B0.fu[1])*B0.fu[1]);
  if(nfeltnorm(B0,eta1)!=-1,error("cubic unit"));
  /* Two elements in the basis a^i z^j, 0<=i<3 varying fastest. */
  w1=[133354944, [
      -1209114720056277569470020278850960058013033636273495079270394920,
      144689991827153176076415345936950079357045506824361176389264639,
      368042293020563019415974474382915985094447172968483776137496265,
      29068593241107116862414078024890782832450650774900030866121416,
      -3478523955350461632619154537375868524695051803288161987889255,
      -8848185812212383622394352287494715465315629171848659618429781,
      -37593498155037819883125218021818387675834922733348726285350616,
      4498665718463295352015593201729025630817555722397839772552481,
      11443080655738303969553396550653545985151812569048541729068119,
      903793567518756147008160466036471269816045432887350972335864,
      -108153413177895831016842527047090080352633068564882200642489,
      -275105621897776401052785330474244155731293226410727956184779]];
  w2=[66677472, [
      3672511097402788480523679799620292462881,
      38988856520654840564578496352584771103,
      62225720338840011953475317557213266261,
      3292022092014650868316550077547206612821,
      34950439921771882791375149621754854802,
      55778829211246124447419944226354415178,
      -2122587634205763166349743831008241569,
      -22568923496480045561165671305646383,
      -35963649836003220972707538579780549,
      -1902725048274008498525278068374362421,
      -20199844053954790388062715673360930,
      -32239100911358967558239943856290490]];
  U=vector(4,j,my(w=if(j<=2,w1,w2),b=if(j%2,z,-z));
    sum(k=0,11,w[2][k+1]*a^(k%3)*b^(k\3))/w[1]);
  for(i=1,4,if(denominator(charpoly(U[i]))!=1||abs(norm(U[i]))!=1,error("unit")));
  rr=polrootspadic(S[1],2,350);
  if(#rr!=12,error("dyadic places"));
  tab=vector(12,i,my(t=rr[i],u=subst(lift(a),x,t),v=subst(lift(z),x,t),
                     w=subst(eta1,x,u));
    if(padicprec(u,2)<8||padicprec(v,2)<9||padicprec(w,2)<3,error("labels"));
    [lift(u)%256,lift(v)%512,lift(w)%8,vector(4,j,my(y=subst(lift(U[j]),x,t));
      if(padicprec(y,2)<3||valuation(y,2)!=0,error("local unit"));lift(y)%8)]);
  print(vecsort(tab))
}
"""

CUBIC = (46, 112, 99)
ORDER = (129, 81, 383, 431)
ZERO = (0, 0)


def require(condition, label):
    if not condition:
        raise ValueError(label)


def units():
    tab = json.loads(subprocess.check_output(
        ["gp", "-fq", "-s", "128M"], text=True, input=PROGRAM))
    require({(a, z) for a, z, _, _ in tab} == set(product(CUBIC, ORDER)), "places")
    require(all(e == (7 if a == 112 else 1) for a, _, e, _ in tab), "eta")
    return [{z: tuple(next(row[i] for x, b, _, row in tab if (x, b) == (a, z))
                      for a in CUBIC) for z in ORDER} for i in range(4)]


def rotate(v):
    x, y = v
    return x ^ y, x


def add(*vectors):
    return tuple((sum(x for x, _ in col) % 2, sum(y for _, y in col) % 2)
                 for col in zip(*vectors, strict=True))


def Q(v):
    return add(v, [rotate(v[i-1]) for i in range(4)],
               [rotate(rotate(v[(i+1) % 4])) for i in range(4)])


def local(unit, order):
    def read(bit):
        def pair(triple):
            x, y, z = map(bit, triple)
            return x ^ z, y ^ z
        return tuple(pair(unit[b]) for b in order)
    return read(lambda u: u % 4 == 3), read(lambda u: u in (3, 5))


# Elements of S=F2[q]/q^4 are integers with coefficient i in bit i.
def mul(x, y):
    z = 0
    for i in range(4):
        if (y >> i) & 1:
            z ^= x << i
    return z & 15


def coordinates():
    def encode(x, y):
        v = (ZERO,)*4
        for i in reversed(range(4)):
            head = (((x >> i) & 1, (y >> i) & 1), ZERO, ZERO, ZERO)
            v = add(Q(v), head)
        return v
    table = {encode(x, y): (x, y) for x, y in product(range(16), repeat=2)}
    require(len(table) == 256, "S basis")
    return table


def solve_finite(units4, order, table):
    # Each column is (upper/lower inertia, upper/lower Frobenius).
    columns = [table[e] + table[g] for e, g in (local(u, order) for u in units4)]
    solutions = {}
    for mask in range(16):
        k, j, l, g = (0, 0, 0, 0)
        for i, (a, b, c, d) in enumerate(columns):
            if (mask >> i) & 1:
                k, j, l, g = k ^ a, j ^ b, l ^ c, g ^ d
        require(j not in solutions, "inertia map injective")
        solutions[j] = (mask, k, l, g)
    require(solutions[0] == (0, 0, 0, 0), "h component")
    mask, k, l, g = solutions[1]
    require((k & 3, l & 3, g & 3) == (2, 0, 2), "first norm")
    if order == ORDER:
        require(columns == [(10, 3, 4, 14), (2, 15, 4, 6),
                            (12, 2, 8, 4), (12, 10, 8, 4)], "field table")
        require((mask, k, l, g) == (5, 6, 12, 10), "normalisation")
        print("PASS projected linear system", columns, "mask", mask, "k,l,g", (k, l, g))

    # Solve the ordered equations directly for each output coordinate.
    # a,b are the coefficients of hj and j^2 in that coordinate.
    for a, b in ((1, 0), (0, 1)):
        answers = []
        for ph, pj in product(range(16), repeat=2):
            ej = ph ^ mul(a, g)
            pk = mul(k, pj)
            if ph ^ mul(a, l) != mul(k, ej) ^ pk:
                continue
            if pj ^ mul(b, l) ^ pk ^ mul(b, mul(k, g)) != ph:
                continue
            answers.append((ph, pj))
        require(answers == [(0, 0)], "ordinary solution")
    require(l == mul(k, g) and l & 4, "nontrivial cancellation at Y^4")


def norm_test(unit, order):
    # Only one degree-12 unit, no S-coordinate solver or Hecke relation search.
    halves = [tuple(x*y % 8 for x, y in zip(unit[b], unit[512-b], strict=True))
              for b in order[:2]]
    require(tuple(x*y % 8 for x, y in zip(*halves)) == (7, 1, 7), "total norm")
    eps, gam = local(unit, order)
    residue = add(gam, Q(eps))
    second = Q(Q(eps))
    third = Q(second)
    require(second == add(eps, eps[2:]+eps[:2]), "relative norm pairs")
    require(third != (ZERO,)*4, "primitive inertia")
    require(residue in ((ZERO,)*4, second, third, add(second, third)), "span")
    if order == ORDER:
        require(residue == third == ((0, 1),)*4, "third-order correction")
        print("PASS norm halves", halves, "Gamma + Q eps = Q^3 eps", residue)


def main():
    data = units()
    # Match the printed table, including the scalar parts lost on projection.
    triples = [["".join(map(str, u[b])) for b in ORDER] for u in data]
    require(triples == [["551", "557", "133", "733"], ["133", "733", "551", "557"],
                        ["531", "511", "551", "317"], ["551", "317", "531", "511"]],
            "printed residues")
    v = data[2]
    halves = [tuple(x*y % 8 for x, y in zip(v[b], v[512-b], strict=True))
              for b in ORDER[:2]]
    require(halves == [(1, 7, 1), (7, 1, 7)] and
            all(tuple(x*prod(h) % 8 for x in h) == (7, 1, 7) for h in halves),
            "projected adjustment of the first solution")
    table = coordinates()
    orders = [(a, b, 512-a, 512-b) for a, b in product(ORDER, repeat=2)
              if b not in (a, 512-a)]
    require(len(orders) == 8, "cyclic orders")
    for order in orders:
        solve_finite(data, order, table)
    for order in orders:
        norm_test(data[0], order)
    print("PASS X^2 J = 0 through Y^7 in all eight orders")


if __name__ == "__main__":
    main()
