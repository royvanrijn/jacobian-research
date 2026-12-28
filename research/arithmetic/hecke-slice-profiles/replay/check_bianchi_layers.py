"""Small-extension local corrections at 431 over Q(sqrt(-31)).

Run sage -python check_bianchi_layers.py (Sage 10.9, PARI/GP 2.15.4).
The matrix converts *differences* from a reference lift, not absolute defects.
"""

from ast import literal_eval
import json
from pathlib import Path
from subprocess import run

import numpy as np
from sage.all import GF, ZZ, matrix, vector
from check_bianchi_full import DETECT


GP = r"""
localrows(L)={
  my(f=x^3-x-8,g=x^2-x+8,P=polcompositum(f,g)[1],M=bnfinit(P,1));
  my(r=Mod(nfisincl(f,P)[1],P),o=Mod(nfisincl(g,P)[1],P),pi=19+2*o);
  my(S=concat(apply(p->idealprimedec(M,p),[2,431,31])),B=bnfsunit(M,S));
  my(z=166+96*r+44*r^2+o*(11+7*r+3*r^2),
     w=-182144295+97425486*r-6122862*r^2+o*(-42619712-24236305*r+20282807*r^2));
  my(U=concat(concat(concat([-1],lift(M.fu)),B[1]),[z,w,(13-6*r)*o*pi]));
  if(!bnfcertify(M)||M.no!=3||B[5][1]!=1||#S!=12||#U!=18,error("S-units"));
  my(T,p,j,ord=t->apply(u->idealval(M,u,t)%2,U));
  for(i=1,#L,
    p=L[i][1];j=L[i][2];
    my(V=select(t->j<0||idealval(M,o-j,t)>0,idealprimedec(M,p)));
    T=V[1];if(#V==2&&V[2].f>T.f,T=V[2]);
    if(T.f!=if(j<0,2,1)*if(#V==1,3,2),error("orbit"));
    if(p==31,
      if(#V!=2||T.f!=2,error("exceptional"));
      print(ord(select(t->t.f==1,V)[1])); print(ord(T)));
    my(R=if(p==31,2*o-1,1));
    print(apply(u->my(h=u/R^idealval(M,u,T));if(idealval(M,h,T),error("unit"));
      if(nfmodpr(M,h,T)^((p^T.f-1)/2)==1,0,1),U)));
  for(i=1,2,j=[206,226][i];
    T=select(t->t.e==2&&idealval(M,o-j,t)>0,idealprimedec(M,431))[1];
    if(idealval(M,r+12,T)!=1,error("level uniformiser"));
    print(ord(T));
    print(apply(u->my(a=idealval(M,u,T),h=u/(r+12)^a);
      (a+if(nfmodpr(M,h,T)^215==1,0,1))%2,U)));
  for(e=0,1,for(i=1,3,j=[0,5,3][i];
    my(V=select(t->idealval(M,o-e,t)>0&&idealval(M,r-j,t)>=3,idealprimedec(M,2)));
    if(#V!=1,error("dyadic labelling")); print(ord(V[1]))));
};
"""


def binary(s):
    return vector(GF(2), [int(i) for i in s])


def corrections():
    primes = [[p, -1 if a is None else a] for p, a in DETECT[31]] + [[31, 16]]
    proc = run(["gp", "-fqs", "256M"], input=GP + "localrows(%s)\n" % primes,
               capture_output=True, check=True, text=True)
    assert not proc.stderr, proc.stderr
    rows = matrix(GF(2), list(map(literal_eval, proc.stdout.splitlines())))
    assert rows.dimensions() == (27, 18)
    good, local = rows[:14], rows[14:]
    assert good[:, :15].rank() == 14
    change = good[:, :15].solve_left(local[:, :15])
    assert change * good == local and change.rank() == 13
    assert change.right_kernel().basis() == [binary("00000110000011")]
    # The three omitted cocycles in (16), (17), (20).
    assert local[:, 15:] == matrix(GF(2), [
        binary("0011101111000"), binary("0100101000000"), binary("0010100111000")
    ]).transpose()
    assert good.column(17) == binary("00100111100000")
    # A missing mixed term passes both tame traces and all 31 inertia checks
    # but changes exceptional trace, first sign and all three even-place bits.
    assert change * good.column(17) != binary("0"*13)
    for row in change:
        print("".join(str(b) for b in row))
    print("Rank 13. All three corrections agree with the direct local readings.")


# Each entry is an additive character, evaluated at successive precisions.
CHARACTERS = [
    [0, 53, 24, 45, 9, 8, 16, 16, 32],
    [11, 11, 4, 7, 17, 23, 4, 20, 24, 16, 16, 16, 0, 0, 0, 16],
    [13, 7, 11, 14, 6, 1, 9, 0, 8, 0, 8, 0, 0, 0, 0, 0, 0, 8],
    [0, 2, 1, 3, 0, 0, 1, 3],
    [0]*8 + [1],
    [0]*9 + [1],
]


def pairings(P, orders):
    e = np.eye(18, dtype=np.int64)
    chars = np.array([v + [0]*(18-len(v)) for v in CHARACTERS])
    J = np.array([4*e[4], 2*(e[5]+e[6]), 4*e[6], 2*e[7], 2*e[8], 2*e[9]])
    for powers, sizes in [
            ([3, 2, 3, 2, 2, 2], [6, 12, 8, 8, 12, 12]),
            ([4, 3, 4, 3], [9, 18, 16, 18]),
            ([5, 4], [15, 24]), ([6, 5], [23, 30])]:
        lines = []
        for v, power, size in zip(chars, powers, sizes):
            n = 1 << power
            assert not (v*orders % n).any()
            A = matrix(ZZ, (P @ v % n).tolist())
            H = A.stack(n*matrix.identity(ZZ, 18)).row_module(ZZ).basis_matrix()
            assert abs(H.det()) * 2**size == n**18
            assert not (2*J @ v % n).any()  # annihilates the next ideal
            lines.append((J @ v % n // (n//2)).tolist())
        assert matrix(GF(2), lines).rank() == len(sizes)
        print("Separating lengths", sizes)
        J = 2*J


def short_quotients(P):
    """Exclude all new mod-four functionals of quotient length below 12."""
    totals = [0, 0, 0]
    for mask in range(1 << 10):
        parity = np.array([(mask >> j) & 1 for j in range(10)] + [0]*8)
        line = (parity[5] ^ parity[6], *parity[7:10])
        if line == (0, 0, 0, 0):
            continue
        totals[0] += 1
        M = matrix(GF(2), (P @ parity % 2).tolist())
        rank = M.rank()
        if 2*rank >= 12:
            continue
        totals[1] += 1
        # The second Smith digit is a binary form on ker M.
        K = np.array(M.right_kernel().basis_matrix(), dtype=np.int64)
        T = np.einsum("ai,bj,ijk->abk", K, K, P)
        assert not (T @ parity % 2).any()
        base = (T @ parity // 2) % 2
        span = matrix(GF(2), (T.reshape(-1, 18) % 2).tolist()).column_space()
        smallest = 18
        for delta in span:
            totals[2] += 1
            X = base ^ np.array(delta, dtype=np.int64).reshape(base.shape)
            smallest = min(smallest, 2*rank + matrix(GF(2), X.tolist()).rank())
        if line == (1, 1, 0, 0):
            assert smallest >= 8
        else:
            assert smallest >= 12
    print("Nonzero restrictions, low-rank cases, second digits", totals)


def quotient_tests():
    table = Path(__file__).parent.parent / "data/bianchi-marks/minus31.json"
    data = json.loads(table.read_text())
    assert data["exponents"] == [7]*4 + [6, 5, 4, 3, 2, 2] + [1]*8
    P = np.array(data["products"], dtype=np.int64)
    pairings(P, 1 << np.array(data["exponents"]))
    short_quotients(P)


if __name__ == "__main__":
    corrections()
    quotient_tests()
