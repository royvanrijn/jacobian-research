#!/usr/bin/env python3
"""Orbit averages and exact companion symbols for level 5603.

Run with Python 3, python-flint 0.9 and PARI/GP 2.15.4. Proof, tail and
the roles of the irreducibility and Gross-Zagier inputs are in
HECKE_DYADIC_CONVERSE.md. No Selmer converse used.
"""
import json
import subprocess
from flint import arb, ctx

GP = r"""
f=mftraceform([5603,2]);
row(n)={
  my(v=vector(4,j,mfcoef(f,n*[1,13,431,5603][j])));
  print([n,(v[1]+v[3]-v[2]-v[4])/4,(v[1]+v[3]+v[2]+v[4])/4,
         vector(4,j,kronecker([1,5,13,8][j],n))]);
}
for(n=1,420,row(n))
M=msinit(5603,2,-1);H=msnew(M);P=msatkinlehner(M,431,H);Q=msatkinlehner(M,13,H);
checkpiece(j)={
  my(K=matker(matconcat([P+1;Q-j])),x1=H[1]*K[,1],
     D=if(j==1,[-91,-395,-1027,-632],[-91,-79,-1027]));
  for(i=1,#D,my(d=D[i],s=sum(a=1,-d-1,kronecker(d,a)*mseval(M,x1,[a/(-d),oo])));
    print([d,j,#K,s]));
}
checkpiece(1);checkpiece(-1)
print(vector(4,j,kronecker(-79,[2,5,13,431][j])))
"""


def main():
    ctx.prec = 160
    run = subprocess.run(["gp", "-fq", "-s", "512M"], input=GP, text=True,
                         capture_output=True, check=True)
    if run.stderr:
        raise RuntimeError(run.stderr)
    data = [json.loads(row) for row in run.stdout.splitlines()]
    assert len(data) == 428 and data[-1] == [1, 1, 1, 1]
    coeff = data[:420]
    assert [row[0] for row in coeff] == list(range(1, 421))
    assert coeff[0][1:3] == [108, 87]
    assert coeff[12][1:3] == [-108, 87]
    tau = [0] * 2001
    for divisor in range(1, 2001):
        for k in range(divisor, 2001, divisor):
            tau[k] += 1
    comp = {}
    for d, j, degree, symbol in data[420:-1]:
        assert degree == {1: 108, -1: 87}[j] and symbol
        comp[d, j] = symbol
        print("symbol", d, j, symbol)
    assert all((-91, j) in comp for j in [1, -1])
    for h, d in enumerate([1, 5, 13, 8]):
        # A ramified twist of Steinberg of conductor exponent one
        # at 13 has exponent two. At 2 or 5 twist unramified GL(2).
        conductor = 5603 * d * d // (13 if d == 13 else 1)
        beta = 2 * arb.pi() / arb(conductor).sqrt()
        for i, j in enumerate([1, -1]):
            degree = coeff[0][i + 1]
            sign = {1: j, 5: -j, 13: -1, 8: -j}[d]
            value = arb(0)
            for n, a, b, chars in coeff:
                x = beta * n
                weight = (-x).exp() if sign == 1 else x.expint(1)
                value += 2 * (a, b)[i] * chars[h] * weight / (degree * n)
            tail = 4 * (-2001 * beta).exp() / (1 - (-beta).exp())
            tail += sum(2 * tau[n] * (-n * beta).exp() / arb(n).sqrt()
                        for n in range(421, 2001))
            if sign == -1:
                assert (-79 * d, j) in comp
                tail /= 421 * beta
            print(d, degree, sign, "average partial", value.str(10),
                  "tail bound", tail.str(8))
            assert value > tail
    print("PASS 5603: (0,1), (1,0), (1,1), (1,0), (0,0) at 1,5,13,8,-91")


if __name__ == "__main__":
    main()
