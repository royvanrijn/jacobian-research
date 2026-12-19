#!/usr/bin/env python3
"""Check the genus examples from fields alone, and the finite-field rank exception.

Python 3.12 and PARI/GP 2.15.4. No modular symbols or Hecke tables.
"""
import json
from math import comb
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_slice_profiles import brute_profile, structure  # noqa: E402


# N, cubic, h(cubic), invariant factors of Cl(-N), residues of norm -1 unit.
CASES = [
    (431, "x^3-x-8", 1, [21], [1, 3, 5]),
    (6167, "x^3-x^2-14*x-32", 1, [66], [1, 3, 5]),
    (3471, "x^3-x^2+6*x-24", 1, [30, 2], [1, 3, 5]),
    (41615, "x^3-x^2+20*x-160", 1, [54, 2, 2], [1, 3, 5]),
    (361335, "x^3+27*x-692", 1, [54, 2, 2, 2], [1, 3, 5]),
    (5447, "x^3-x^2-14*x+40", 1, [60], [1, 1, 7]),
    (7223, "x^3-x^2-2*x-32", 1, [84], [5, 5, 7]),
    (13823, "x^3-x^2+22*x+16", 2, [132], [3, 3, 7]),
    (14351, "x^3-x^2-20*x-92", 1, [144], [5, 5, 7]),
]


def require(test, label):
    if not test:
        raise ValueError(label)


def fields():
    inputs = ",".join(f"[{n},{f}]" for n, f, *_ in CASES)
    program = """
    default(parisize,200000000);
    {
      cases = [INPUTS];
      for(i=1,#cases,
        N=cases[i][1]; P=cases[i][2];
        if(N%8!=7 || !issquarefree(N) || !polisirreducible(P),error("level or polynomial"));
        K=bnfinit(P,1); Q=bnfinit(x^2-x+(1+N)/4,1);
        if(K.disc!=-N || Q.disc!=-N || !bnfcertify(K) || !bnfcertify(Q),error("fields"));
        roots=polrootspadic(P,2,70);
        if(#roots!=3 || #idealprimedec(K,2)!=3,error("2 not split"));
        unit=lift(-norm(K.fu[1])*K.fu[1]);
        vals=vector(3,j,subst(unit,x,roots[j]));
        if(vecmin(vector(3,j,padicprec(vals[j],2)))<3,error("precision"));
        res=vecsort(vector(3,j,lift(vals[j])%8));
        pp=factor(N)[,1]~; m=#pp;
        R=matrix(m,m,a,b,if(a==b,0,kronecker((-1)^((pp[a]-1)/2)*pp[a],pp[b])==-1));
        for(b=1,m,R[b,b]=vecsum(R[,b])%2);
        print([N,K.no,Q.cyc,res,pp,matrank(Mod(R,2))])
      )
    }
    """.replace("INPUTS", inputs)
    result = subprocess.check_output(["gp", "-q"], input=program, text=True)
    for line, (level, _, h, cyc, residues) in zip(result.splitlines(), CASES, strict=True):
        n, h3, group, units, primes, rank = json.loads(line)
        require((n, h3, group, units) == (level, h, cyc, residues), f"field data at {level}: {line}")
        d = len(primes) - 1
        four_rank = sum(c % 4 == 0 for c in group)
        require(d == sum(c % 2 == 0 for c in group) and rank == d - four_rank, f"genus at {n}")
        if rank == d and len(set(units)) == 3 and h3 % 2:
            hilbert = [comb(d, i) + (3 * comb(d, i-1) if i else 0) for i in range(d+2)]
            require(sum(hilbert) == 4 * (1 << d), "Hilbert series")
            print(f"{n}: rank {rank}, theorem predicts H={hilbert}, n={sum(hilbert)}, "
                  f"maximum={2 << d}, deficit={(2 << d)-2}")
        else:
            require(rank == 0 and four_rank == 1, "rank-deficient control")
            print(f"{n}: 4-rank 1, no square-zero direction detected by the even twist")


def finite_exception():
    # 1,x,y,z,s,t with x^2=s, y^2=t, z^2=s+t. Then adjoin e with e^2=0.
    B = [[0] * 6 for _ in range(6)]
    for i in range(6):
        B[i][0] = B[0][i] = 1 << i
    B[1][1], B[2][2], B[3][3] = 16, 32, 48
    A = [[B[i % 6][j % 6] << (6 * (i // 6 + j // 6)) if min(i, j) < 6 else 0
          for j in range(12)] for i in range(12)]
    for table, expected in ((B, 4), (A, 9)):
        require(structure(table) is not None, "ring structure")
        profile = brute_profile(table)
        maximum = max(i for i, count in enumerate(profile) if count)
        require(sum(profile) == 1 << len(table) and maximum == expected, "finite-field maximum")
        print(f"F_2 dimension {len(table)}: maximum {maximum}, counts {profile}")


if __name__ == "__main__":
    fields()
    finite_exception()
