"""Exact balanced-box occupancy counts. Run with Python 3 and g++ from the root."""
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
import os


def primes(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def candidates(T,width):
    # For each ordered d_i,d_j,d_k take the y_i,y_j and r_k projections
    # of the three allowed single term lists. Require pairwise gcd one
    # among the exposed labels too. Do not impose the additive equation.
    lo = T//width
    X = T**5
    cap = isqrt(X//(lo+1)**5)
    sf=[n for n in range(1,T+1) if prod(primes(n))==n]
    divs=[n for n in sf if n<=cap]
    masks={n:sum(1<<r for r in range(lo+1,T+1) if gcd(n,r)==1)
           for n in sf if n>lo}
    @lru_cache(None)
    def terms(e,f):
        ys,rs=[],0
        for y in sf:
            if y<=lo or y%e or gcd(y,f)!=1: continue
            lim=min(T,isqrt(X//(f*f*y**3)))
            if lim<=lo: break
            m=sum(1<<r for r in range(lo+1,lim+1) if gcd(e*f,r)==1)
            if m:
                ys.append(y)
                rs|=m
        return ys,rs
    total=primitive=0
    for i in divs:
        for j in divs:
            if j<i or i*j>cap or gcd(i,j)>1: continue
            for k in divs:
                if j*k>cap: break
                if gcd(i*j,k)>1: continue
                A,_=terms(i,j*k)
                if not A: continue
                B,_=terms(j,i*k)
                if not B: continue
                _,R=terms(k,i*j)
                if R:
                    n=sum((masks[s]&masks[t]&R).bit_count() for s in A for t in B if gcd(s,t)==1)
                    if i*j*k==1: primitive=n
                    total+=n*(1+(i!=j))
    return total,primitive


def brute(T):
    # Independent route for small boxes. Enumerate square-full entries
    # directly, add them, then undo the common square and test minimality.
    lo, X = T//8, T**5
    entries = {}
    for y in range(lo+1,T+1):
        if any(y % (p*p)==0 for p in range(2,isqrt(y)+1)):
            continue
        for x in range(lo+1,isqrt(X//y**3)+1):
            entries[x*x*y**3] = y,x
    keys = sorted(entries)
    answer = set()
    for i,a in enumerate(keys):
        for b in keys[i+1:]:
            if a+b>X:
                break
            if a+b not in entries:
                continue
            g = gcd(a,b)
            d = isqrt(g)
            if d*d!=g or prod(primes(d))!=d:
                continue
            row = []
            for n in (a,b,a+b):
                y,x = entries[n]
                e = gcd(y,d)
                r,rem = divmod(x,d//e)
                if rem or not lo<r<=T or gcd(e,r)!=1:
                    break
                row.append((n//g,y,r,e))
            if len(row)==3 and prod(t[3] for t in row)==d:
                answer.add(tuple(row))
    return answer


def divisors(labels):
    base = set(p for _,s,u,_ in labels for n in (s,u) for p in primes(n))
    ds = [1]
    for p in sorted(base):
        ds += [p*v for v in ds]
    return prod(base),ds


def filters(row,T):
    w = row[2][0]
    H = w*prod(t[3] for t in row)**2
    W = prod(t[1] for t in row)
    m = min([W]+[W//s*e*u for _,s,u,e in row])
    # eta = 1/250 and X=T^5, nominal scale.
    passes_first = m**25 >= T**62
    # Also bound all X >= H and all 0 < eta < 1/200 together.
    if m**200 < H**99:
        assert not passes_first
        return False,False
    L,ds = divisors(row)
    if passes_first:
        B = max(v for v in ds if v**25 <= T**62)
        assert T*L**100 <= (w*w*B)**50
    B = max(v for v in ds if v**200 <= H**99)
    # m^(1/99) * (L/w)^2 / B < 7/20 whenever test 1 can hold.
    assert m*(20*L*L)**99 < (7*w*w*B)**99
    return passes_first,True


def measure(T,width,rows):
    ordered = []
    first = flexible = 0
    for row in rows:
        a,b,c = row
        q,y,r,e = zip(*row)
        d = prod(e)
        if min(y+r)<=T//width:
            continue
        assert max(y+r)<=T and q[0]+q[1]==q[2] and q[0]<q[1]
        assert gcd(q[0],q[1])==1 and d*d*q[2]<=T**5
        for n,s,u,f in row:
            assert s%f==0 and n*f*f==s**3*u*u
            assert gcd(u,f)==1 and prod(primes(s))==s and gcd(n,d//f)==1
        ordered.extend([row,(b,a,c)])
        fixed,possible = filters(row,T)
        first += 2*fixed
        flexible += 2*possible
    for k in range(3):
        i,j = [u for u in range(3) if u!=k]
        # Even the projection dropping d_i and d_j is injective here.
        freq = Counter((row[i][1],row[j][1],row[k][3],row[k][2]) for row in ordered)
        assert len(freq)==len(ordered)
    eligible,prim_eligible = candidates(T,width)
    primitive = sum(all(t[3]==1 for t in row) for row in ordered)
    print(T,width,len(ordered),eligible,primitive,prim_eligible,first,flexible,flush=True)


def parse(text):
    rows = []
    for line in text.splitlines():
        terms = tuple(map(int,line.split()))
        assert len(terms) == 12
        rows.append(tuple(terms[i:i+4] for i in range(0,12,4)))
    assert len(set(rows)) == len(rows)
    return rows


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    unique = set()
    with TemporaryDirectory() as work:
        exe = Path(work)/"scan"
        src = Path(__file__).with_name("squarefull_balanced_scan.cpp")
        run(["g++","-std=c++17","-O3","-march=native","-Wall","-Wextra","-Werror",
             "-fopenmp",str(src),"-o",str(exe)],check=True)
        env = dict(os.environ)
        env.setdefault("OMP_NUM_THREADS","10")
        print("T width ordered candidates primitive primitive_candidates test1 possible1")
        for T in (32,48,64,96,128,192,256,384,512,768,1024):
            rows = parse(check_output([str(exe),str(T),"8"],text=True,env=env))
            if T<=48:
                assert set(rows)==brute(T)
            unique.update(rows)
            for width in (2,4,8):
                measure(T,width,rows)
        print("unique up to summand order",len(unique))


if __name__=="__main__":
    main()
