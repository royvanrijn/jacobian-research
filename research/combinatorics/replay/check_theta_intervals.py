"""Exact controls for THETA_INTERVALS.md. Run from the root with Python 3 and gp."""
from collections import Counter
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "arithmetic/hecke-slice-profiles/replay"))
from check_selmer_line import COMMON, LOCAL_TESTS, gp


# Check the affine fields by splitting explicit quartics, independently
# of the discriminant argument. Bit 0 refers to the first data prime.
FIELDS = r"""
D=[13,73,137,829,941]; V=apply(vertex,D);
Z=apply(v->v[3]*u^v[4][2],V);
column(v)=sum(i=1,#D,localbit(v,Z[i],0)*2^(i-1));
{
my(R=List(),Q=List(),X,L=0,skip=0);
for(i=1,#D,
  require(isprime(D[i]) && D[i]%4==1 && kronecker(D[i],431)==-1,"data prime");
  require(bits(Z[i])[2]==0,"dyadic class");
  for(j=1,#D,if(i!=j,require(!localbit(V[i],Z[j],0),"data edge"))));
forprime(p=3,8192,
  if(kronecker(p,431)!=-1,next);
  if(p<=4096 && p%4==1 && !setsearch(Set(D),p),listput(R,[p,column(vertex(p))]));
  if(p>4096 && p%4==3,listput(Q,p)));
X=vector(#Q,j,column(vertex(Q[j])));
for(mask=1,2^#D-1,
  my(I=select(i->bittest(mask,i-1),[1..#D]));
  my(z=lift(prod(i=1,#I,Mod(Z[I[i]],K.pol))),P=prod(i=1,#I,D[I[i]]));
  my(a=nfelttrace(K,z),b=(a^2-nfelttrace(K,z^2))/2);
  require(nfeltnorm(K,z)==P^4,"norm");
  my(f=x^4-2*a*x^2-8*P^2*x+a^2-4*b,disc=poldisc(f));
  my(g=nfsplitting(f),h=polcompositum(g,x^2+1));
  require(poldegree(g)==24 && #h==1 && poldegree(h[1])==48,"degree");
  my(eta=(vecsum(bits(z))>0));
  require(abs(nfdisc(g))==2^(24*eta)*(431*P)^12,"quartic splitting field");
  require(abs(nfdisc(h[1]))==2^48*(431*P)^24,"compositum");
  L+=eta;
  for(j=1,#Q,
    if(disc%Q[j]==0,skip++;next);
    my(bit=hammingweight(bitand(mask,X[j]))%2);
    require(#polrootsmod(f,Q[j])==2*(1-bit),"affine fixed points")));
print([Vec(R),X,L,skip])
}
"""


def span(vectors):
    result = {0}
    for v in vectors:
        result |= {a ^ v for a in result}
    return result


def test_pool(rows, columns):
    """Choose one witness per available column, then prune the list."""
    first = {}
    for p, v in rows:
        first.setdefault(v, p)
    planes = [{x for x in range(32) if (x & v).bit_count() % 2 == 0}
              for v in range(1, 32)]
    pool = set(first)
    assert 0 in pool
    for v in sorted(pool - {0}, reverse=True):
        trial = pool - {v}
        if all(span(trial & h) == h for h in planes):
            pool = trial
    assert len(pool) == 16
    for v in range(32):
        basis = []
        if v:
            for a in sorted(pool & planes[v - 1]):
                if a not in span(basis):
                    basis.append(a)
        else:
            basis = sorted(pool)[:4]
        assert len(basis) == 4 and len(set(basis)) == 4
        for x in columns:
            full = len(span([*basis, x])) == 32
            assert full == bool((v & x).bit_count() % 2)
    print("Auxiliary primes", sorted(first[v] for v in pool))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows, columns, ramified, skipped = json.loads(gp(COMMON + LOCAL_TESTS + FIELDS))
    counts = Counter(columns)
    assert (ramified, skipped) == (16, 0)
    print("31 fields and composita, ramified at 2 before adjoining i", ramified)
    print("Frobenius comparisons", 31 * len(columns) - skipped, "skipped", skipped)
    print("Pattern counts", [counts[x] for x in range(32)])
    assert set(counts) == set(range(32)) and len(columns) == 109
    assert min(counts.values()) == 1 and max(counts.values()) == 8
    test_pool(rows, columns)


if __name__ == "__main__":
    main()
