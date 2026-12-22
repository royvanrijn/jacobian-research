#!/usr/bin/env python3
"""Check lower Frobenius coefficients using reciprocity in degree 24.

The default checks the four cases in P2. Use --single-orbit for the
three square classes at each level in P5.5. Use --through-six for q=30253,
where the full elimination gives a lower bound without those classes.

Python 3 + PARI/GP. No modular symbols, prior lengths or norm solutions
are used as inputs. We need necessary relations only: verify the support
of each candidate square class directly, without assuming that bnfinit
has found a complete system of S-units in the large field.
"""

import argparse
import json
import subprocess
from itertools import product

FIELDS = {
    # cubic, fundamental unit, generator of the simple prime
    (431, 17): ("y^3-y-8", "6*y-13", "19*y^2-y-87"),
    (503, 193): ("y^3-13*y-20", "-8*y^2+14*y+83", "5*y^2-11*y-43"),
    (503, 349): ("y^3-13*y-20", "-8*y^2+14*y+83", "-y^2-y+21"),
    (1607, 11): ("y^3+y^2-18*y-40", "363*y^2-611*y-5083", "71*y^2+403*y+607"),
}

ORBIT = {2131: (3, 1), 8447: (7, 0), 38921: (7, 1)}  # exceptional residue and D_0 of A
FIELDS[431, 38921] = ("y^3-y-8", "6*y-13", "3*y^2-7*y-31")
FIELDS[431, 8447] = ("y^3-y-8", "6*y-13", "-9*y^2+13*y+17")
FIELDS[431, 2131] = ("y^3-y-8", "6*y-13", "21*y^2-57*y+25")

FIELDS[431, 30253] = ("y^3-y-8", "6*y-13", "61*y^2-33*y-215")
THIRD = {q: e for q, (e, _) in ORBIT.items()}
THIRD[30253] = 3

GP = r"""
bit(a,t)={my(m=nfmodpr(K,a,t));if(!m,error("nonunit"));m^((t.p^t.f-1)/2)!=1};
res(a,t)=select(i->idealval(K,a-i,t)>=3,[1,3,5,7])[1];
K=bnfinit(P,1);u0=Mod(un,P);x0=Mod(z,P);
{
if(orbit && qfbclassno(-431)!=21,error("quadratic class number"));
if(!isprime(p)||p%24!=23||K.disc!=-p||!bnfcertify(K)||K.no!=1,error("cubic"));
if(nfeltnorm(K,u0)!=-1||abs(bnfisunit(K,u0)[1])!=1,error("unit"));
if(!isprime(q)||kronecker(-p,q)!=-1||denominator(nfalgtobasis(K,x0))!=1||abs(nfeltnorm(K,x0))!=q,error("generator"));
r=select(t->t.e==2,idealprimedec(K,p))[1]; l=select(t->t.f==2,idealprimedec(K,q))[1];
if(!bit(u0,l)||bit(x0,l)||bit(x0,r),error("eligibility"));
dy=idealprimedec(K,2);if(#dy!=3,error("2"));
xs=apply(i->res(x0,select(t->res(u0,t)==i,dy)[1]),[3,1,5]);
exc=2+orbit;
if(xs[1]!=1||xs[5-exc]!=1||!setsearch([3,7],xs[exc]),error("pattern"));
nu=(xs[exc]==3);
if(!orbit&&kronecker(if(p==431,19,3),q)!=1,error("test prime"));
print([xs,select(t->t!=q&&idealprimedec(K,t)[1].f==3,[3,5,7,11,13,19])]);
}
T=polredbest(polcompositum(P,y^2+p)[1]);
Om=nfinit(T);RR=nfroots(Om,subst(P,y,x));
if(#RR!=3||poldegree(T)!=6,error("closure"));
XX=vector(3,i,subst(z,y,RR[i]));U=vector(3,i,subst(un,y,RR[i]));
R1=rnfequation(Om,x^2-lift(XX[2]),1);F1=subst(R1[1],x,y);
OO=nfinit(F1);a=subst(lift(R1[2]),x,Mod(y,F1));b=Mod(y,F1)-R1[3]*a;
R2=rnfequation(OO,x^2-lift(subst(lift(XX[3]),y,a)),1);F2=subst(R2[1],x,y);
tt=subst(lift(R2[2]),x,Mod(y,F2));dt=Mod(y,F2)-R2[3]*tt;
red=polredbest(F2,1);Q=red[1];t1=subst(lift(tt),y,red[2]);
om=subst(lift(a),y,t1);sb=subst(lift(b),y,t1);sd=subst(lift(dt),y,red[2]);
into(a)=subst(lift(a),y,om);
if(poldegree(Q)!=24||!polisirreducible(Q)||subst(T,y,om)||sb^2!=into(XX[2])||sd^2!=into(XX[3]),error("radicals"));
L=bnfinit(Q,1);S=concat(idealprimedec(L,2),idealprimedec(L,q));SU=bnfunits(L,S)[1];
DT=select(t->t.p==2 && t.e==1,S);
DR=select(t->t.p==2 && t.e==2,S);
QT=select(t->t.p==q && t.e==1,S);
if([#DT,#DR,#QT]!=[8,8,4],error("splitting"));
sdy(a,t)=idealval(L,a-1,t)>=2;
qr(a,t)={my(v=lift(trace(nfmodpr(L,a,t))));if(!v,error("trace"));v>q/2};
DT=vector(8,i,select(t->1+sdy(sb,t)+2*sdy(sd,t)+4*sdy(into(U[2]),t)==i,DT)[1]);
QT=vector(4,i,select(t->1+qr(sb,t)+2*qr(sd,t)==i,QT)[1]);
if(!vecmin(apply(t->idealval(L,into(XX[1]),t)==1,QT)),error("q fibre"));
ram(t)={my(i=if(idealval(L,sb-1,t)==1,2,3));[i,idealval(L,into(U[1])-1,t)==2,idealval(L,if(i==2,sd,sb)-1,t)>=4]};
print(apply(ram,DR));
modtwo(f)={my(m=f);m[,2]=apply(t->t%2,m[,2]);nfbasistoalg(L,nffactorback(L,m))};
{
for(i=1,#SU,
 a0=modtwo(SU[i]);if(!a0,error("zero"));
 J0=idealhnf(L,a0);
 for(j=1,#S,t=S[j];J0=idealdiv(L,J0,idealpow(L,t,idealval(L,a0,t))));
 if(!idealispower(L,J0,2),error("odd valuation away from 2q"));
 row=vector(28+8*orbit);
 for(j=1,8,
  w=idealval(L,a0,DR[j]);row[20+j]=w%2;
  if(orbit,
   pi0=1+if(ram(DR[j])[1]==2,sb,sd);
   if(idealval(L,pi0,DR[j])!=1,error("ramified uniformiser"));
   row[28+j]=(idealval(L,a0-pi0^w,DR[j])==w+1)
  );
  t=DT[j];v=idealval(L,a0,t);
  row[j]=((idealval(L,a0/2^v-1,t)==1)+nu*v)%2;row[j+8]=v%2
 );
 for(j=1,4,
  t=QT[j];v=idealval(L,a0,t);
  row[16+j]=(nfmodpr(L,a0/q^v,t)^((q^2-1)/2)!=1)
 );
 print(row)
)
}
"""

BIT = (0, 1)
C = (0, 1, 1, 0)
OFFSETS = tuple(product(range(4), repeat=3))


def field(p, q):
    P, u, z = FIELDS[p, q]
    job = subprocess.run(
        ["gp", "-fqs", "512M"],
        input=f"orbit={int(p == 431 and q in THIRD)};p={p};q={q};P={P};un={u};z={z};\n" + GP,
        text=True, capture_output=True, check=True,
    )
    if job.stderr:
        raise ValueError(job.stderr)
    info, ram, *rows = [json.loads(s) for s in job.stdout.splitlines()]
    if sorted(map(tuple, ram)) != list(product((2, 3), BIT, BIT)):
        raise ArithmeticError("ramified places")
    width = 36 if p == 431 and q in THIRD else 28
    if not rows or any(len(row) != width or not set(row) <= set(BIT) for row in rows):
        raise ArithmeticError("bad local row")
    if width == 36 and info[0] != [1, 1, THIRD[q]]:
        raise ArithmeticError("wrong dyadic residues")
    print(p, q, "residues and inert primes in test list", info, "rows", len(rows))
    return ram, rows


def inertia(n, offsets, constants=(0, 0, 0)):
    # Root bits at the three split fibres have independent unknown origins.
    values = []
    for origin, t in zip(offsets, constants):
        for label in range(4):
            i = label ^ origin
            b, d = i & 1, i >> 1
            values.append({3: C[i], 4: 0, 5: b*d ^ t*C[i], 6: C[i]*(d ^ t)}[n])
    return values


def force(ram, rows, through_six=False):
    # Each integer stores simultaneous evaluations against all test classes.
    cols = [sum(x << i for i, x in enumerate(col)) for col in zip(*rows)]

    def pair(values, start=0):
        total = 0
        for x, col in zip(values, cols[start:]):
            if x:
                total ^= col
        return total

    def split(h, frob):
        return pair(h[:8] + frob + h[8:])

    def initial(lower, upper, trace):
        return pair([upper ^ (1-j)*(lower ^ trace) for i, j, s in ram], 20)

    cubic = [(o, l, b) for o in OFFSETS for l, b in product(BIT, repeat=2)
             if split(inertia(3, o), [l]*8) == initial(l, b, 0)]
    print("  degree 3 (lower, upper)", sorted({t[1:] for t in cubic}))
    assert cubic and {l for o, l, b in cubic} == {0}
    fourth = [(l, b, a) for l, b, a in product(BIT, repeat=3)
              if pair([l]*8, 8) == initial(l, b, a)]
    print("  degree 4 (lower, upper, scalar)", fourth)
    assert fourth and all(l or not a for l, b, a in fourth)
    if all(l for l, b, a in fourth):
        return 4

    def next_layer(n, o, upper, link):
        # Four base values for the ramified pairs. At n=5 there is one
        # extra equation from the global tangent cocycle.
        rhs = set()
        for r in product(BIT, repeat=4):
            for l in BIT:
                if link and r[1] ^ r[2] != l ^ upper*C[o[0]]:
                    continue
                rhs.add((pair([r[2*(i-2)+j] ^ s*upper for i, j, s in ram], 20), l))
        for t in product(BIT, repeat=3):
            h = inertia(n, o, t)
            for l in BIT:
                f = [l ^ upper*c for c in inertia(3, o)[:8]]
                if (split(h, f), l) in rhs:
                    yield l

    def fifth(link):
        return {(o, l) for o, _, b in cubic for l in next_layer(5, o, b, link)}

    five = fifth(True)
    print("  degree 5 if fourth zero, before/after conjugation constraint",
          sorted({l for o, l in fifth(False)}), sorted({l for o, l in five}))
    if not five:
        assert any(l for l, b, a in fourth)
        return 4
    assert all(not l for l, b, a in fourth)
    if all(l for o, l in five):
        return 5
    assert all(not l for o, l in five)
    six = {l for o, _ in five for _, b, _ in fourth for l in next_layer(6, o, b, False)}
    print("  degree 6", sorted(six))
    if through_six:
        # Only the q=30253 test. The additional conjugation row changes
        # the answer in degree five, and the degree-six system is nonempty.
        assert {l for _, l in fifth(False)} == set(BIT)
        assert six == {0}
        return None
    assert six == {1}
    return 6


def witness(rows, wanted):
    """Express a specified row as a product of the checked square classes."""
    pivots = {}
    for i, row in enumerate(rows):
        v, mask = row, 1 << i
        while v:
            k = v.bit_length()
            if k not in pivots:
                pivots[k] = (v, mask)
                break
            u, combination = pivots[k]
            v ^= u
            mask ^= combination
    v, mask = wanted, 0
    while v:
        if v.bit_length() not in pivots:
            return None
        u, combination = pivots[v.bit_length()]
        v ^= u
        mask ^= combination
    check = 0
    indices = []
    for i, row in enumerate(rows):
        if mask >> i & 1:
            check ^= row
            indices.append(i + 1)
    if check != wanted:
        raise ArithmeticError("row reduction")
    return indices


def one_orbit(q):
    """Three products of S-units in P5.5. No assumption on S-class ranks."""
    ram, rows = field(431, q)
    # First 8 columns are split inertia coefficients, next 8 valuations,
    # then 4 q symbols, 8 ramified valuations and 8 ramified unit bits.
    def encode(bits):
        return sum(x << i for i, x in enumerate(bits))

    # For A the split inertia bit is constant across both fibres.
    # B needs constancy within each fibre only. Both kill the q symbols.
    def a_row(row):
        return encode([sum(row[20:28]) % 2,
                       sum((1-j)*t for t, (_, j, _) in zip(row[20:28], ram)) % 2,
                       sum(row[8:16]) % 2] + row[16:20]
                      + [row[i] ^ row[0] for i in range(1, 8)])

    def b_row(row):
        return encode([sum(row[20:28]) % 2] + row[16:20]
                      + [row[i] ^ row[i-i%4] for i in range(8)])

    e, d0 = ORBIT[q]
    a = witness(list(map(a_row, rows)), (d0 << 1) | ((1-d0) << 2))
    b = witness(list(map(b_row, rows)), 1)
    # C has exactly two odd split valuations in one fibre. Changing
    # one radical sign interchanges them. Its other 34 bits are zero.
    all_rows = list(map(encode, rows))
    for k in range(8):
        for flip in (1, 2):
            c = witness(all_rows, (1 << (8+k)) | (1 << (8+(k ^ flip))))
            if c is not None:
                if not a or not b:
                    raise ArithmeticError("missing A or B")
                print("Class products, one-based PARI indices", {"A": a, "B": b, "C": c})
                print("C split valuations at", k, k ^ flip, "(zero-based)")
                print(f"At {431*q}: A has D_0={d0}, P5.5 gives j >= {8-(e == 3)*d0}")
                return
    raise ArithmeticError("missing C")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--single-orbit", action="store_true")
    modes.add_argument("--through-six", action="store_true")
    args = parser.parse_args()
    if args.through_six:
        ram, rows = field(431, 30253)
        # Only P2 columns. The eight extra ramified unit bits are unused.
        if not __debug__ or force(ram, [row[:28] for row in rows], through_six=True) is not None:
            raise ArithmeticError("expected vanishing through degree six")
        print("At 13039043: j >= 8 by field arithmetic")
        raise SystemExit
    if args.single_orbit:
        for q in ORBIT:
            one_orbit(q)
        raise SystemExit
    for case in FIELDS:
        if case[0] == 431 and case[1] in THIRD:
            continue
        n = force(*field(*case))
        print("  first nonzero", n, "length", 4*(n+3))
        assert n == {(431, 17): 4, (503, 193): 4, (503, 349): 5, (1607, 11): 6}[case]
