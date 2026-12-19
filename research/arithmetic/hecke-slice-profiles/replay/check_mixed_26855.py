#!/usr/bin/env python3
"""The first two-factor field and two theta witnesses at 26855.

Python 3.12 and PARI/GP 2.15.4. No modular symbols or saved Hecke matrices.
The mixed equality and the tensor obstruction are written proofs.
"""
import json
from math import isqrt
from pathlib import Path
import subprocess

from check_arithmetic_lower_bound import (
    apply, check_level, check_prefix, det, gram, matrix, mm, neighbours, require, vectors,
)


A = [(4, 0, 0, 0), (0, 4, 0, 0), (2, 2, 2, 0), (2, 1, 0, 1)]
PLACES = [(41, 11), (131, 28)]
BOUND = 5544
MASK = (
    "43d9000000000000000000000000000000000078ab82fa9dc25136963c6b3a6c52d5f8100000"
    "0000000000000000000000000000000000000000000000000000000000000000000000000000"
    "00000000000000000000000000000000000000000000000000017afeccd359ec5c16551a6163"
    "4dc3ae2300000000000000000000000000000000041c0cd4b20362e9e52aa5a7d305e8998700"
    "0000000000000000000000000000000000000000000000000000000000000000000000000000"
    "000000000000000000000611d189b49356441e9d5c7f7288e5a8da0000000000000000000000"
    "00000000000312a737dccbb0b57849b853b95b3712ab449bedcd56a80032d61234f8450f52bb"
    "f1d92093cab9af87e63c4d982808fff8e2539a792aea29cb2c9a21ddd5303b86d20000000000"
    "00000000000000000000000054501080d622b2742d04023f0c0a6fb444ce8c1eff97cd13a98f"
    "ee19e0656cdfe7df54b615f1e39cb84fe36cd45179ec03bdbb2c449628142999523e0a0c4739"
    "50a9"
)

# Separate test, found after the original mixed-power prediction.
FOURTH_MASK = (
    "3000000000000000000000000000000000670896a9326aab6035cb51fdedb361115000000000"
    "0000000000000000000000000000000000000000000000000000000000000000000000000000"
    "000000000000000000000000000000000000000000000003008622726b15fc7cc94e82143364"
    "6bf20000000000000000000000000000000000a2a6067b8bf3bddd687c82c5c796225d000000"
    "0000000000000000000000000000000000000000000000000000000000000000000000000000"
    "0000000000000000055be0f0a9461665f8ee7dd8318b77109900000000000000000000000000"
    "00000002efa562bdb3c14e80976f1eab3e4d4a95291dc759262b17d911822b6415bd8558e380"
    "c57f3dd6d62a807b7ac183cabac18103ff849eac8d63b99f7986bd7fa4ab7a60000000000000"
    "000000000000000000003cf44b8abfe647d3ddb0a7370a73a3de74ffed9a730c358037c316cc"
    "c1872d365cf1ae9710c5911229410eed53ad25bf65c8d006e9f622042eb2acf9924710ec68fe"
)


def fields():
    prediction = json.loads((Path(__file__).resolve().parents[1] /
                             "data/pilot/prediction_26855.json").read_text())
    require(prediction["level"] == 26855 and prediction["coordinates"] ==
            {"w": "T_23 + 1", "z": "T_3 T_23^4 + 1"} and
            prediction["prediction"] == "w^16 z^2 = z^6 != 0", "committed test")
    program = """
    {
      candidates=0; ranktwo=0; three=0; possible=[];
      forstep(N=7,26855,8,
        if(!issquarefree(N)||omega(N)<3,next); candidates++;
        k=bnfinit(x^2-x+(1+N)/4,1); if(!bnfcertify(k),error("quadratic"));
        if(#select(z->z%4==0,k.cyc)!=2,next); ranktwo++;
        if(k.no%3,next); three++;
        c=bnfisprincipal(k,idealprimedec(k,2)[1],0);
        idx=select(j->k.cyc[j]%3==0,vector(#c,j,j));
        if(#idx>1||c[idx[1]]%3==0,possible=concat(possible,[N]))
      );
      N=26855; k=bnfinit(x^2-x+6714,1);
      if(!bnfcertify(k)||k.cyc!=[48,4],error("class group"));
      pp=[2,3,23,5,41,131];
      cl=vector(6,j,my(pr=idealprimedec(k,pp[j])[1],v=bnfisprincipal(k,pr,0));
        if(pr.f!=1,error("residue degree"));[v[1]%16,v[2]%4]);
      P=x^3-x^2-30*x-80; K=bnfinit(P,1);
      if(!polisirreducible(P)||K.disc!=-N||K.index!=2||!bnfcertify(K)||K.no!=1,error("cubic"));
      roots=polrootspadic(P,2,70);
      if(#roots!=3||#idealprimedec(K,2)!=3,error("2"));
      unit=lift(-norm(K.fu[1])*K.fu[1]);
      vals=vecsort(vector(3,j,my(y=subst(unit,x,roots[j]));
        if(padicprec(y,2)<3,error("unit"));lift(y)%8));
      rows=vector(3,j,my(p=pp[3+j],pr=select(v->v.e==2,idealprimedec(K,p))[1]);
        concat([p%4==3,nfmodpr(K,unit,pr)^((p-1)/2)!=1],
          vector(3,i,kronecker(if(i==j,-N/p,pp[3+i]),p)==-1)));
      if(#idealprimedec(K,3)!=1||#idealprimedec(K,23)!=1,error("cubic Frobenius"));
      print([candidates,ranktwo,three,possible,cl,vals,rows])
    }
    """
    total, two, three, possibles, cl, vals, rows = json.loads(
        subprocess.check_output(["gp", "-q"], input=program, text=True))
    require((total, two, three, possibles) == (704, 24, 10, [26855]), "minimality")
    require(vals == [1, 1, 7] and rows == [[0, 1, 0, 0, 0]]*2 + [[1, 0, 0, 0, 1]], "rows")

    def mult(a, i):
        return [i*a[0] % 16, i*a[1] % 4]

    def plus(a, b):
        return [(a[0]+b[0]) % 16, (a[1]+b[1]) % 4]

    c, d, r, p5, p41, p131 = cl
    require(mult(c, 16) == mult(d, 4) == [0, 0] and
            len({tuple(plus(mult(c, i), mult(d, j))) for i in range(16) for j in range(4)}) == 64,
            "basis")
    require(r in [mult(c, i) for i in range(1, 16, 2)], "23 generates the line of 2")
    require(mult(c, 8) == p41 and mult(d, 2) == p131 and plus(p41, p131) == p5, "ramified")
    print(f"PASS {total} levels, {two} of 4-rank two, {three} with 3-torsion, possible {possibles}")
    print(f"PASS projected classes {cl}, residues {vals}, rows {rows}")


def restrict(C, q, t, X):
    col = [tuple(y-2*x for x, y in zip(*matrix(row, t, 5))) for row in C]
    v = [(g if X == q else f+g*X) % q for f, g in col]
    j = next(i for i, x in enumerate(v) if x)
    inv = pow(v[j], -1, q)
    K = [tuple((q if i == j else -v[i]*inv % q) if h == j else int(i == h)
               for h in range(4)) for i in range(4)]
    require(det(K) == q and all(sum(x*y for x, y in zip(row, v)) % q == 0
                               for row in K), "index and kernel")
    return mm(K, C)


def counts():
    for q, t in PLACES:
        require((t*t+2) % q == 0, "root")
    for i in range(42):
        C = restrict(A, 41, 11, i)
        for j in range(132):
            check_level(gram(restrict(C, 131, 28, j), 2, 5, 1), 26855)
    inv = [[0]+[pow(i, -1, q) for i in range(1, q)] for q, _ in PLACES]
    rows = [0]*BOUND
    for (a, b, c, d), num in vectors(A, 2, 5, 16*BOUND):
        bit = 1 << (num//16)
        f = (c-11*d-2*(a+11*b)) % 41
        g = (a-11*b+10*(c+11*d)) % 41
        i = -f*inv[0][g] % 41 if g else 41 if f else -1
        f = (c-28*d-2*(a+28*b)) % 131
        g = (a-28*b+10*(c+28*d)) % 131
        j = -f*inv[1][g] % 131 if g else 131 if f else -1
        if i >= 0 and j >= 0:
            rows[132*i+j] ^= bit
        else:
            for x in range(42) if i < 0 else [i]:
                for y in range(132) if j < 0 else [j]:
                    rows[132*x+y] ^= bit
    return rows


def operator(s):
    # Use the same norm similarity at both auxiliary places.
    perms = []
    planes = []
    for q, t in PLACES:
        group = []
        isotropic = []
        for _, M, plane in neighbours([(1, A)], 0, 2, 5, q, t, s):
            perm = []
            for X in range(q+1):
                a, b = [(v if X == q else u+v*X) % q for u, v in M]
                perm.append(b*pow(a, -1, q) % q if a else q)
            group.append(perm)
            isotropic.append(plane)
        planes.append(isotropic)
        perms.append(group)
    require(planes[0] == planes[1], "matching substitutions")
    cols = []
    for i in range(42):
        for j in range(132):
            col = 0
            for u, v in zip(*perms, strict=True):
                col ^= 1 << (132*u[i]+v[j])
            cols.append(col)
    return cols


def target():
    vals = [0, 1]
    for n in range(2, BOUND+1):
        p = next((d for d in range(2, isqrt(n)+1) if n % d == 0), n)
        k = n//p
        if k == 1:
            vals.append(int(53710 % p == 0 or all((((x-1)*x-30)*x-80) % p for x in range(p))))
        else:
            vals.append((vals[p]*vals[k]) ^ (vals[k//p] if 53710 % p and k % p == 0 else 0))
    return sum(c << i for i, c in enumerate(vals))


def certificate():
    rows = counts()
    T, S = operator(3), operator(23)
    check_prefix(T, rows, 3, BOUND)
    check_prefix(S, rows, 23, BOUND)

    def z(x):
        return apply(T, apply(S, apply(S, apply(S, apply(S, x))))) ^ x

    # Apply (T_3-4)/2 to the signed theta sum. The rows already count half.
    x = apply(T, int(MASK, 16))
    y = z(z(x))
    for _ in range(16):
        y ^= apply(S, y)
    F = target()
    require(F & 2 and F.bit_count() == 1691 and apply(rows, y) == F, "nonvanishing")
    # a^2 = (U_131 + T_3^2)^2 = 1 + T_3^4.
    # This second mask is applied to the same integral cusp forms.
    mask = int(FOURTH_MASK, 16)
    require(mask.bit_length() <= len(rows), "fourth-power mask range")
    g = apply(T, mask)
    fourth = g
    for _ in range(4):
        fourth = apply(T, fourth)
    require(apply(rows, fourth ^ g) == F, "nonzero T_3^4 + 1")
    print("PASS (T_3^4 + 1) sends the second witness to F through 5544 (1691 odd coefficients)")
    print("PASS w^16 z^2 sends the witness to F through 5544 (1691 odd coefficients)")


if __name__ == "__main__":
    fields()
    certificate()
