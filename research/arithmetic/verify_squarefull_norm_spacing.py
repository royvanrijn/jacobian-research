"""Exact controls for quadratic norm spacing and the two-factor obstruction.

Requires Python 3 and PARI/GP. No input files or network access.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt, prod
from subprocess import run


def squarefree(a):
    i = 2
    while i*i <= a:
        if a % (i*i) == 0:
            return False
        i += 1
    return True


def samples():
    # Build the third term independently from its three factors.
    targets = {}
    for d, r, b in product((1, 2, 3, 5, 6, 7), range(1, 7), range(1, 301)):
        if squarefree(d*b) and gcd(d, r) == 1:
            n = d*b**3*r*r
            assert n not in targets
            targets[n] = (d, r, b)
    fields = [(s, t) for s, t in product(range(1, 9), repeat=2)
              if s*t > 1 and squarefree(s*t)] + [(1, 23), (1, 229)]
    for s, t in fields:
        for d1, d2 in product(range(1, s+1), range(1, t+1)):
            if s % d1 or t % d2:
                continue
            b1, b2 = s//d1, t//d2
            for u, v in product(range(1, 61), repeat=2):
                if gcd(d1, u) != 1 or gcd(d2, v) != 1:
                    continue
                q1, q2 = d1*b1**3*u*u, d2*b2**3*v*v
                if gcd(q1, q2) != 1:
                    continue
                for sigma in (1, -1):
                    q3 = q1+sigma*q2
                    if abs(q3) in targets:
                        d3, r, b3 = targets[abs(q3)]
                        yield (-sigma*s*t, s, d1, d2, d3, r, 1 if q3 > 0 else -1,
                               gcd(b3, 2), u, v, b3)
    # Two positive generator cubes in each sign, including a nontrivial
    # j-divisibility check at 5 outside the small enumeration.
    for D, a in product((-5, 5), (22, 24)):
        yield (D, 1, 1, 1, 1, 1, 1, 1, a*(a*a+75*D), 3*a*a+25*D, a*a-25*D)


# GP uses x for the polynomial whose roots are sought and y for sqrt(D).
# In each batch the key fixes the field, coefficients, signs and parity.
# F records classes by residual ideal. reps chooses one generator reference
# for each (residual ideal, class). Compare the unit coordinates modulo
# cubes with direct factorization of x^3-alpha/alpha' for each pair.
GP = r"""
ck(z) = if(!z, error("failed exact check"));
onefield(D, batches) = {
  my(K=bnfinit(y^2-D,1), z=Mod(y,y^2-D), h=1);
  ck(bnfcertify(K)==1);
  for(i=1,#K.cyc, if(K.cyc[i]%3==0, h*=3));
  if(h>1, counts[1]++);
  for(n=1,#batches,
    my(batch=batches[n], key=batch[1], rows=batch[2]);
    my(s=key[1], d1=key[2], d2=key[3], d3=key[4], r=key[5], tau=key[6], e=key[7]);
    my(b1=s/d1, b2=abs(D)/s/d2, M=s*e^3*d3*r^2, F=Map(), reps=Map(), data=List());
    for(i=1,#rows,
      my(u=rows[i][1], v=rows[i][2], b=rows[i][3]/e, a=d1*b1^2*u+b2*v*z);
      ck(norm(a)==tau*M*b^3 && gcd(b,2*D)==1);
      my(A=idealhnf(K,b,a), f=idealdiv(K,idealhnf(K,a),idealpow(K,A,3)));
      ck(idealnorm(K,A)==b && idealnorm(K,f)==M && denominator(f)==1);
      ck(idealmul(K,f,idealpow(K,A,3))==idealhnf(K,a));
      my(c=bnfisprincipal(K,A,0), k=[f,c], ref, unit, cls);
      if(!mapisdefined(F,f),mapput(F,f,[]));
      cls=setunion(mapget(F,f),[c]); mapput(F,f,cls); ck(#cls<=h);
      if(!mapisdefined(reps,k),mapput(reps,k,[a,A]));
      ref=mapget(reps,k);
      my(g=bnfisprincipal(K,idealdiv(K,A,ref[2]),3));
      ck(g[1]==0*g[1]);
      unit=bnfisunit(K,a/ref[1]/nfbasistoalg(K,g[2])^3);
      ck(#unit==1+(D>0));
      unit[#unit]=unit[#unit]%gcd(3,K.tu[1]);
      unit=unit%3;
      if(c!=0*c, counts[2]++);
      if(e==2, counts[3]++);
      if(gcd(b,r)>1, counts[4]++);
      if(tau<0, counts[5]++);
      for(j=1,#data,
        my(prev=data[j]);
        if(prev[1]!=f, next);
        my(ap=prev[4], bp=prev[5], roots=nfroots(K,x^3-a/ap));
        ck((#roots>0)==(c==prev[2] && unit==prev[3]));
        if(c!=prev[2], counts[6]++; next);
        if(!#roots, counts[7]++; next);
        counts[8+(D>0)]++;
        if(#roots==3, counts[10]++);
        for(k0=1,#roots,
          my(G=bp*roots[k0], l=2*polcoef(lift(G),0), j0=2*polcoef(lift(G),1));
          ck(denominator(nfalgtobasis(K,G))==1 && norm(G)==b*bp);
          ck(idealhnf(K,G)==idealmul(K,A,idealdiv(K,idealhnf(K,bp),prev[6])));
          ck(G^3==a*conj(ap)/(tau*M) && denominator(l)==1 && denominator(j0)==1);
          ck(j0!=0 && j0%(b1*b2/gcd(3,b1*b2))==0);
          ck(j0*(3*l^2+D*j0^2)*tau*e^3*d3*r^2==8*b1*b2*(v*prev[7]-u*prev[8]));
          ck((G-conj(G))^2==D*j0^2);
          if(b1*b2/gcd(3,b1*b2)>1, counts[11]++);
          if(j0%2!=0, counts[12]++);
          if(D<0, ck(4*b*bp>=abs(D)*j0^2), ck(l^2>4*b*bp))
        )
      );
      listput(data,[f,c,unit,a,b,A,u,v])
    );
    ck(#F<=numdiv(M))
  )
};
counts=vector(12);
"""


def check_norms(program=GP):
    groups = defaultdict(lambda: defaultdict(list))
    for D, s, d1, d2, d3, r, tau, e, u, v, b3 in samples():
        assert squarefree(abs(D)*d3*b3) and gcd(d3, r) == 1
        groups[D][(s, d1, d2, d3, r, tau, e)].append([u, v, b3])
    commands = [program]
    for D, batches in sorted(groups.items()):
        entries = [[list(k), rows] for k, rows in sorted(batches.items())]
        commands.append(f"onefield({D},{entries});")
    commands.append('print(counts)')
    result = run(["gp", "-q", "-f"], text=True, capture_output=True,
                 input="\n".join(commands)+"\n", check=True)
    if result.stderr:
        raise RuntimeError(result.stderr[:1200])
    counts = [int(n) for n in result.stdout.strip()[1:-1].split(",")]
    print("fields, batches, samples", len(groups), sum(map(len, groups.values())),
          sum(len(rows) for batches in groups.values() for rows in batches.values()))
    print("fields with 3-torsion, nonprincipal ideals, even b3, overlap, negative norm", counts[:5])
    print("different class, different unit coset, imaginary pairs, real pairs", counts[5:9])
    print("three roots, nontrivial modulus, odd j", counts[9:])
    assert len(counts) == 12 and min(counts) > 0


def negative_controls():
    for name, old, new in [
        ("omit class", "(c==prev[2] && unit==prev[3])", "(unit==prev[3])"),
        ("omit unit", "(c==prev[2] && unit==prev[3])", "(c==prev[2])"),
        ("charge 3", "j0%(b1*b2/gcd(3,b1*b2))", "j0%(b1*b2)"),
        ("exclude half integers", "ck(j0!=0", "ck(j0%2==0 && j0!=0"),
    ]:
        assert GP.count(old) == 1
        try:
            check_norms(GP.replace(old, new))
        except RuntimeError as err:
            if "failed exact check" not in str(err):
                raise
            print("rejected", name)
        else:
            raise AssertionError(name)


def symbol(a, p):
    return pow(a, (p-1)//2, p) == 1


def check_packing():
    # A finite instance only. Use both colors and a fixed increasing order.
    primes = [p for p in range(100000, 110001) if p % 24 == 17 and
              all(p % j for j in range(2, isqrt(p)+1))]

    def cliques(prefix, rest, color):
        if len(prefix) == 6:
            yield prefix
        elif len(prefix)+len(rest) >= 6:
            for i, p in enumerate(rest):
                yield from cliques(prefix+(p,), [q for q in rest[i+1:]
                                                  if symbol(q, p) == color], color)

    used, rows = set(), []
    n = 0
    for color in (True, False):
        for row in cliques((), primes, color):
            n += 1
            triples = set(combinations(row, 3))
            if used & triples:
                continue
            used.update(triples)
            rows.append(row)
            a, b, c, u, v, w = row
            q = (a**3*u*u, b**3*v*v, 2*c**3*w*w)
            assert q[2] > 2*max(q[:2]) and (q[2]-q[1]-q[0]) % 24 == 0
            assert symbol(2*b*c, a) and symbol(2*a*c, b) and symbol(-a*b, c)
            for i, p in enumerate(row):
                j, k = (i+1) % 3, (i+2) % 3
                assert symbol((-1 if i % 3 == 2 else 1)*q[j]*q[k], p)
    freq = Counter(p for row in rows for p in row)
    pair_mass = sum(len(set(a) & set(b)) for a, b in combinations(rows, 2))
    assert 2*pair_mass + 6*len(rows) == sum(f*f for f in freq.values())
    assert len(rows) > 1 and len(used) == 20*len(rows)
    assert all(len(set(a) & set(b)) <= 2 for a, b in combinations(rows, 2))
    assert all(gcd(prod(a), prod(b)) <= 110000**2 for a, b in combinations(rows, 2))
    print("primes, monochromatic sets, packed rows, pair mass", len(primes), n, len(rows), pair_mass)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check_norms()
    negative_controls()
    check_packing()
