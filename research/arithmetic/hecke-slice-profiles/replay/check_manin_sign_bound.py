#!/usr/bin/env python3
"""Manin index at odd primes through 4751 and odd squarefree levels through 1000. Python 3 and PARI/GP 2.15.4.

The first pass uses rational modular symbols, with no integral lattice.
The second constructs the Hecke and absolute symbol lattices independently.
Running with --exact-only omits the coverage check. No downloaded data.
"""
import argparse
import ast
import concurrent.futures
import math
import hashlib
import subprocess


COMMON = r"""
default(nbthreads,1);
need(b,s)=if(!b,error(s));
"""

SCREEN = r"""
screen(n)={
  my(M=msinit(n,2,1),T=mshecke(M,2),W=msatkinlehner(M,n),B,U,Z,F,v,L,t);
  need(W^2==1 && W*T==T*W,"Fricke");
  \\ The relative boundary is a single minus line with T2=3.
  forstep(s=1,-1,-2,
    B=matker(W-s);
    if(#B<6,next);
    U=matinverseimage(B,T*B);
    t=denominator(U);
    Z=subst(charpoly(t*U),x,t*x)/t^#B;
    if(s==-1,Z=Z/(x-3));
    need(type(Z)=="t_POL" && denominator(Z)==1 && poldegree(Z)==#B-(s==-1),"sign polynomial");
    v=valuation(Mod(Z,2),x-1);if(v<6,next);
    F=factor(Z);
    L=vector(#F[,1],i,[F[i,2],valuation(Mod(F[i,1],2),x-1)]);
    print([n,s,v,L]));
  print([n])
};
composite(n)={
  my(M=msinit(n,2,1),T=mshecke(M,2),W,B,U,Z,F,v,L,t,fs=Vec(factor(n)[,1]),D=mseisenstein(M)[1],S,eps,rr,c);
  W=apply(p->msatkinlehner(M,p),fs);
  for(j=0,2^#fs-1,
    eps=vector(#fs,i,(-1)^bittest(j,i-1));
    S=matconcat(apply(i->(W[i]-eps[i])~,vector(#fs,k,k)))~;
    B=matker(S);if(#B<6,next);
    U=matinverseimage(B,T*B);
    t=denominator(U);rr=#B+#D-matrank(matconcat([B,D]));
    Z=subst(charpoly(t*U),x,t*x)/t^#B/(x-3)^rr;
    if(poldegree(Z)<6,next);
    if(type(Z)!="t_POL" || denominator(Z)!=1 || poldegree(Z)!=#B-rr,error("sign polynomial"));
    v=valuation(Mod(Z,2),x-1);if(v<6,next);
    F=factor(Z);
    L=vector(#F[,1],i,[F[i,2],valuation(Mod(F[i,1],2),x-1)]);
    print([n,j,v,L]));
  print([n])
};
for(i=1,#ns,if(isprime(ns[i]),screen(ns[i]),composite(ns[i])))
"""

EXACT = r"""
rows(A,ii)=vecextract(A~,ii)~;
coords(C,A)={
  my(n=#C,ii=vector(n,j,my(i=matsize(C)[1]);while(!C[i,j],i--);i));
  my(H=rows(C,ii),B=rows(A,ii));
  forstep(i=n,1,-1,
    if(i<n,B[i,]-=H[i,i+1..n]*B[i+1..n,]);
    B[i,]/=H[i,i]);
  need(denominator(B)==1 && C*B==A,"order coordinates");
  B
};
\\ Size of the image of 2^t e on L/2^t, in binary logarithms.
cost(H,E)={
  my(t=-valuation(E,2),m,B);
  if(t<=0,return(0));m=2^t;
  B=lift(subst(Mod(m*E,m),x,Mod(H,m)));
  #H*t-valuation(matdet(mathnfmodid(B,m)),2)
};
combo(M,a)=sum(j=1,#a,a[j]*mshecke(M,js[j]));
exact(n)={
  my(M=msinit(n,2,1),T=mshecke(M,2),V,P,F,a,ev,w,v,C,R,E,K,J,co,cv,Z,U,L,
    fs=Vec(factor(n)[,1]),b=prod(j=1,#fs,fs[j]+1)\6,D=mseisenstein(M)[1],A);
  \\ On a composite level include U_p at every bad prime to separate old translates.
  \\ The seed only chooses trial operators. Simplicity is checked over Q.
  js=if(#fs==1,primes(8),Set(concat(fs,primes(5))));
  setrand(n);
  for(i=1,8,
    a=if(#fs==1,vector(i,j,1),if(i==1,vector(#js,j,1),vector(#js,j,random(9)+1)));
    V=combo(M,a);ev=charpoly(matinverseimage(D,V*D));P=charpoly(V)/ev;
    if(issquarefree(P) && poldegree(gcd(P,ev))==0,break));
  need(type(P)=="t_POL" && issquarefree(P) && poldegree(gcd(P,ev))==0,"simple");
  F=factor(P)[,1];
  A=P;
  if(#fs>1,
    A=msnew(M)[1];A=matinverseimage(A,V*A);
    A=subst(charpoly(A*denominator(A)),x,x*denominator(A))/denominator(A)^#A;
    need(P%A==0 && poldegree(A)==mfdim([n,2],0),"new factors"));
  \\ Keep the cyclic span itself, without saturating its image in the ambient space.
  w=(T-3)*vectorv(#V,j,j);v=vector(b);v[1]=w;
  forprime(q=2,b,
    U=mshecke(M,q);
    for(j=1,b\q,if(v[j]!=0,v[q*j]=U*v[j]-if(n%q==0||j%q,0,q*v[j/q]))));
  need(!#select(z->z==0,v),"Hecke recurrence");
  C=mathnf(denominator(v)*matconcat(v));need(#C==poldegree(P),"cyclic span");
  Z=coords(C,V*C);
  \\ Full relative symbols. On the dual, take the saturated boundary annihilator.
  M=msinit(n,2);J=combo(M,a);
  need(denominator(J)==1 && charpoly(J)==P^2*ev,"relative");
  L=matconcat(vector(#J,j,mseval(M,matid(#J)[,j])~));
  need(denominator(L)==1 && matrank(Mod(L,2))==#J,"saturation");
  K=mseisenstein(M)[1];need(#K==#D && charpoly(matinverseimage(K,J*K))==ev,"boundary");
  K=matrixqz(matker(K~),2);need(#K==#J-#D && matrank(Mod(K,2))==#K,"absolute");
  J=matinverseimage(K,J~*K);need(denominator(J)==1,"absolute action");
  for(i=1,#F,
    R=F[i];if(poldegree(R)<3 || A%R!=0,next);
    E=(P/R)*lift(Mod(P/R,R)^-1);
    need(E%R==1 && E%(P/R)==0,"orbit projector");
    co=cost(Z,E);cv=cost(J,E);
    print([n,poldegree(R),co,cv]));
  print([n])
};
for(i=1,#ns,exact(ns[i]))
"""

# Each triple gives degree, c_e(T), c_e(H). Include both small positive controls.
EXPECTED = {
    431: [(3,0,0),(3,3,6),(4,4,8),(24,10,22)],
    433: [(3,4,8),(15,15,30),(16,15,30)],
    563: [(3,4,8),(3,4,8),(9,9,18),(31,15,30)],
    1319: [(4,0,0),(33,33,66),(69,33,70)],
    1321: [(3,5,10),(49,49,98),(56,55,110)],
    1433: [(51,51,102),(65,52,104)],
    2089: [(6,6,12),(67,70,140),(91,79,160)],
    2341: [(3,6,12),(86,89,178),(100,97,194)],
    2393: [(3,8,16),(85,85,170),(110,93,186)],
    2593: [(4,8,16),(102,102,204),(109,102,204)],
    2843: [(3,6,12),(104,104,208),(129,108,216)],
}
CONTROLS = {431, 1319}
COMPOSITES = [
    183, 249, 285, 305, 329, 339, 371, 393, 399, 411, 413, 435, 445, 451,
    469, 483, 485, 493, 505, 533, 537, 545, 555, 565, 581, 583, 609, 615,
    623, 633, 663, 665, 681, 685, 687, 689, 697, 699, 705, 707, 745, 753,
    771, 777, 779, 791, 793, 795, 805, 843, 849, 861, 865, 885, 895, 897,
    901, 903, 905, 913, 915, 917, 939, 943, 969, 979, 985, 987,
]
EXTRA = {799: (17,30,62), 1727: (39,65,132)}


def gp(args):
    code, levels = args
    script = COMMON + "\nns=" + str(levels) + ";\n" + code + "\nquit\n"
    proc = subprocess.run(["gp", "-fqs", "3G"], input=script, capture_output=True, text=True)
    if proc.returncode or proc.stderr:
        raise RuntimeError((levels, proc.stderr))
    rows = [ast.literal_eval(line) for line in proc.stdout.splitlines()]
    if [r[0] for r in rows if len(r) == 1] != levels:
        raise RuntimeError("Incomplete computation at " + str(levels))
    return [r for r in rows if len(r) != 1]


def sieve(pool):
    primes = [p for p in range(11, 4752) if all(p % i for i in range(2, math.isqrt(p)+1))]
    composite = [n for n in range(15, 1001, 2)
                 if n not in primes and all(n % (i*i) for i in range(2, math.isqrt(n)+1))]
    levels = primes + composite
    jobs = [(SCREEN, levels[i:i+4]) for i in range(0, len(levels), 4)]
    pairs = []
    for rows in pool.map(gp, jobs):
        for p, sign, total, pieces in rows:
            # Even a repeated rational factor may be divided between orbits.
            possible = {0}
            for multiplicity, weight in pieces:
                for _ in range(multiplicity):
                    possible |= {v + weight for v in possible}
            if max(possible) != total:
                raise RuntimeError((p, sign, pieces))
            if any(3 <= v <= total-3 for v in possible):
                pairs.append((p, sign))
    if (len(primes) != 636 or len(composite) != 236
            or {p for p, _ in pairs if p in primes} != set(EXPECTED)-CONTROLS
            or sorted({p for p, _ in pairs if p in composite}) != COMPOSITES):
        raise RuntimeError(pairs)
    print(len(primes), "primes, surviving signs", [v for v in pairs if v[0] in primes])
    print(len(composite), "composites,", len(COMPOSITES), "survive", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--exact-only", action="store_true")
    args = parser.parse_args()
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        if not args.exact_only:
            sieve(pool)
        levels = list(EXPECTED) + list(EXTRA) + COMPOSITES
        records = []
        for p, rows in zip(levels, pool.map(gp, [(EXACT, [p]) for p in levels])):
            triples = sorted(tuple(r[1:]) for r in rows)
            print(p, triples, flush=True)
            if p in COMPOSITES:
                records.extend((p, *row) for row in triples)
            if any(r[0] != p for r in rows) or (p in EXPECTED and triples != EXPECTED[p]):
                raise RuntimeError((p, triples))
            if any(h % 2 or not 0 <= h//2-t <= 2 for _, t, h in triples):
                raise RuntimeError("Check splitting lengths")
            if p not in EXPECTED:
                positive = [row for row in triples if row[2] > 2*row[1]]
                wanted = EXTRA.get(p, (19,34,70) if p == 943 else None)
                if positive != ([wanted] if wanted else []):
                    raise RuntimeError((p, positive))
        digest = hashlib.sha256(repr(sorted(records)).encode()).hexdigest()
        print(len(records), "composite survivor orbits", digest)
        if digest != "9cc18604d23baa2a593d8de573fbfb13e116e4bcebb28be2490f80f16dc026f9":
            raise RuntimeError("Composite splitting lengths changed")


if __name__ == "__main__":
    main()
