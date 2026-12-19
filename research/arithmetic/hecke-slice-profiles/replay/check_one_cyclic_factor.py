#!/usr/bin/env python3
"""Check the fields and the two arithmetic witnesses for the order-32 case.

PARI/GP 2.15.4, Python 3.12. Run directly from the repository root.
No Hecke tables, modular symbols or precomputed Fourier coefficients.
"""
import json
from math import isqrt
from pathlib import Path
import subprocess

from check_arithmetic_lower_bound import (
    apply, check_level, check_prefix, det, gram, matrix, mm, operator, require, vectors,
)


# Least significant bit first, 2964 lines for slope 2 then 2964 for slope 3.
MASKS = [
    (
        "9800000000000000000000000000709e96933b5204c576fe6e2db14b29518d3b7c7209e5e078"
        "2b04a939789ec85cf6ef6df0e749ef3d5d857f555129558304b9995562322ed4bf58231fd9f6"
        "4a3f98d1904e291099f2ada812d376a8373788d3552e3d09cb43c290651fd629c185dc8a1096"
        "646f94b9cb4c8d4dae179d58e9c67042b2d5a251fbe31c250b5ac9b022090e0c0f65aca1b883"
        "466984bd79bf87fa21bf814ebe75f2cc8cf0a6f1aba679d66abb8cfb34d87d409de3bd404c17"
        "c07fa61b90592477b5ad29ae9230823b1be3bb367dc25b34e41c0e241074ecb4003249e6e09e"
        "b2014f1b481f880dcf240e014fd11da3782990b3671fa57773673a7f7bc50f92c12bc0b27874"
        "5b6a622e17c64c2e0ae4222dbf7811168bd968ada86771c860f770db81f6cb09801e2694f887"
        "cddace6f4846fc5590e6fd8a83b64cc2b427c0f66c0eb13cca508267eaff3e5b4d0b4326d364"
        "43f8e3742c5026bb5782db422c3f82cfd80b5c3069c089ab8b50ce1b1a8"
    ),
    (
        "a00000000000000000000000008318095b2636e1f8ec53e5c3089a5125cacd40d55be99c7480"
        "4f9e86fbc8be1f87009a6192a92ccd169d21a474ab7fe64a58e5e59f1bcbf7f09f8c712cf70b"
        "3ed7cdfc88b4ff1d0981eb75a7b0435b7ae4ad7c432568782443213f74f88f78cc6c7b846036"
        "8ed7842907d728f60bbd8576fb6ba24086e5284d902e84372689cf7b5f001489f7cc3fa4304a"
        "5a3f83cc6607e6af4f6b931f859e9a9ce4fbb559ddb843675bf19bd4e0b24538d679dc25e892"
        "7035c6205caee7f3fafb10420ceba2e385e0139c88a7c76c59e9287a27c91916ca5b231c9fea"
        "94564d8e95073b66706edeab6fd395d7ef99d3aed7e589267d275e897a3ec54d5e7158b7d535"
        "3cc3b248451d052189fe657e08ae102fb1f6da4b1bbd720ca25035ff742e703a98cc37e8807e"
        "2107d7ea2419ed2eea003de98854185b432c202ac2376fa63402f6514d1c2a0ce3349c0eb1e8"
        "25567d0f8d67bdf7083e022435a1796bebd7e73f1c774ac9b71c654cf9"
    ),
]


def fields():
    program = """
    default(parisize,200000000);
    {
      cases=[[12599,x^3+23*x-8],[23991,x^3-x^2+28*x+96],[38519,x^3-x^2+18*x+64]];
      for(i=1,#cases,
        N=cases[i][1]; P=cases[i][2];
        if(N%8!=7 || !issquarefree(N) || !polisirreducible(P),error("level or polynomial"));
        K=bnfinit(P,1); Q=bnfinit(x^2-x+(1+N)/4,1);
        if(K.disc!=-N || Q.disc!=-N || !bnfcertify(K) || !bnfcertify(Q),error("fields"));
        roots=polrootspadic(P,2,70);
        if(#roots!=3 || #idealprimedec(K,2)!=3,error("2 not split"));
        et=lift(-norm(K.fu[1])*K.fu[1]);
        vals=vector(3,j,subst(et,x,roots[j]));
        if(vecmin(vector(3,j,padicprec(vals[j],2)))<3,error("precision"));
        res=vecsort(vector(3,j,lift(vals[j])%8));
        m=2^valuation(Q.cyc[1],2);
        if(m/gcd(m,bnfisprincipal(Q,idealprimedec(Q,2)[1],0)[1])!=m,error("2 class"));
        pp=factor(N)[,1]~; d=#pp;
        if(N==38519,pp=[2963,13]);
        ss=vector(d,j,my(pr=select(v->v.e==2,idealprimedec(K,pp[j]))[1]);
                     nfmodpr(K,et,pr)^((pp[j]-1)/2)!=1);
        rows=vector(d,a,concat([pp[a]%4==3,ss[a]],
          vector(d,b,kronecker(if(a==b,-N/pp[a],pp[b]),pp[a])==-1)));
        good=[];
        if(N==38519,
          if(K.index!=2 || (et!=-9*x^2-5*x+41 && Mod(et*(-9*x^2-5*x+41),P)!=1),
             error("chosen unit or index"));
          for(j=1,3,
            p=[3,5,37][j]; v=select(z->z.f>1,idealprimedec(K,p))[1];
            pr=nfmodprinit(K,v); uu=[-1,et,2963,13];
            good=concat(good,[[v.f,vector(4,a,nfmodpr(K,uu[a],pr)^((p^v.f-1)/2)!=1)]])
          )
        );
        print([N,K.no,Q.cyc,res,pp,rows,good])
      )
    }
    """
    pred = json.loads((Path(__file__).resolve().parents[1] /
                       "data/pilot/prediction_38519.json").read_text())
    output = subprocess.check_output(["gp", "-q"], input=program, text=True)
    cases = [(12599, 1, [144]), (23991, 13, [48, 2]), (38519, 7, [288])]
    for line, case in zip(output.splitlines(), cases, strict=True):
        n, h, group, units, pp, rows, good = json.loads(line)
        require((n, h, group) == case and units == [1, 1, 7], f"fields {n}")
        span = {0}
        for row in rows:
            v = sum(x << j for j, x in enumerate(row))
            span |= {w ^ v for w in span}
        require(len(span) == 1 << len(pp), f"level rows at {n}")
        print(f"PASS {n}  Cl(-N)={group}, cubic h={h}, primes={pp}, level rows={rows}")
        if n == 38519:
            require(rows == [[1, 1, 1, 0], [0, 1, 0, 0]], "level rows")
            require([f for f, _ in good] == [3, 3, 2], "splitting")
            require([row for _, row in good] == [rows[0], [0, 0, 1, 1], rows[1]], "rows")
            bits = {str(p): "".join(map(str, row)) for p, (_, row) in zip((3, 5, 37), good)}
            require(bits == pred["good_rows"], "committed rows")
            hilbert = [1, 4, 5, 3] + [2]*29 + [1]
            require(pred["hilbert_function"] == hilbert and
                    (pred["dimension"], pred["socle_dimension"], pred["maximum_slice_rank"])
                    == (sum(hilbert), 3, sum(hilbert)-4), "committed invariants")


def line_checks(A, m, p, q, t, slope):
    # The kernel of (-slope,1) M(x) X modulo q in coefficient coordinates.
    coeff = [tuple(y-slope*x for x, y in zip(*matrix(row, t, p))) for row in A]
    for X in range(q+1):
        v = [(g if X == q else f+g*X) % q for f, g in coeff]
        pivot = next(j for j, x in enumerate(v) if x)
        inv = pow(v[pivot], -1, q)
        K = [tuple((q if i == j else -v[i]*inv % q) if j == pivot else int(i == j)
                   for j in range(4)) for i in range(4)]
        require(det(K) == q and all(sum(x*y for x, y in zip(row, v)) % q == 0
                                   for row in K), "line kernel")
        check_level(gram(mm(K, A), m, p, 1), p*q)


def counts(A, m, p, q, t, bound):
    inv = [0] + [pow(x, -1, q) for x in range(1, q)]
    rows = [[0]*(q+1) for _ in range(2)]
    common = [0, 0]
    for (a, b, c, d), num in vectors(A, m, p, 16*bound):
        bit = 1 << (num//16)
        u, v, w, z = a+t*b, p*(c+t*d), c-t*d, a-t*b
        for i in range(2):
            f, g = (w-(2+i)*u) % q, (z+(2+i)*v) % q
            if g:
                rows[i][-f*inv[g] % q] ^= bit
            elif f:
                rows[i][q] ^= bit
            else:
                common[i] ^= bit
    return [[v ^ c for v in group] for group, c in zip(rows, common)]


def witnesses():
    p, q, m = 13, 2963, 2
    A = [(4, 0, 0, 0), (0, 4, 0, 0), (2, 2, 2, 0), (2, 1, 0, 1)]
    t = next(x for x in range(q) if (x*x+m) % q == 0)
    bound = (p+1)*(q+1)//6
    require(p*q == 38519 and bound == 6916, "level and bound")
    values = [0, 1]
    for n in range(2, bound+1):
        r = next((d for d in range(2, isqrt(n)+1) if n % d == 0), n)
        k = n//r
        if k == 1:
            values.append(int(2*p*q % r == 0 or all((((x-1)*x+18)*x+64) % r for x in range(r))))
        else:
            values.append((values[r]*values[k]) ^ (values[k//r] if 2*p*q % r and k % r == 0 else 0))
    target = sum(c << n for n, c in enumerate(values))
    require(target.bit_count() == 1843, "residual eigenform")
    for slope in (2, 3):
        line_checks(A, m, p, q, t, slope)
    groups = counts(A, m, p, q, t, bound)
    T = {s: operator([(1, A)], m, p, q, t, s) for s in (3, 5, 37)}
    for rows in groups:
        for s in T:
            check_prefix(T[s], rows, s, bound)

    def w(x):
        return x ^ apply(T[5], x)

    for i, mask in enumerate(MASKS):
        bits = int(mask, 16)
        left = right = 0
        for rows in groups:
            # H=(T_3-4)Theta/2. The rows already count one sign.
            x = apply(T[3], bits & ((1 << (q+1))-1))
            bits >>= q+1
            y = w(x)
            z = apply(T[37], y)
            right ^= apply(rows, z ^ apply(T[3], z))
            for _ in range(32):
                y = w(y)
            left ^= apply(rows, y)
        require(bits == 0 and (left, right) == ((target, 0), (0, target))[i], f"witness {i+1}")
    print(f"PASS 38519  (F,0) and (0,F) through {bound}, {target.bit_count()} odd coefficients")


if __name__ == "__main__":
    fields()
    witnesses()
