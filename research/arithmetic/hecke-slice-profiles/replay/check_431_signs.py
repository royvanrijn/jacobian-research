#!/usr/bin/env python3
"""Characteristic-zero sign counts over 431. Python 3 and PARI/GP 2.15.4.

Use plus symbols (one copy per cusp eigenform). Cut the two rational signs
and U_q = -W_q BEFORE taking the joint binary primary dimension. The old
polynomial cannot have a root ±1 on cusp forms. T3 - 1 excludes the rational
cusp boundary and the selected residual system has conductor 431. See the
separate projector identification in check_squarefree_431.py.

With --new, start instead on PARI's whole cuspidal newspace, without using
U_q. This slower cross-check needs considerably more memory at 15947.
No full or old block dimensions or predicted sign ranks enter the GP code.
"""
import argparse
import json
import subprocess


GP = r"""
binaryshift(M,L,p)={
  my(T=mshecke(M,p,L));
  if(denominator(T)%2==0,error("unstable sign lattice"));
  return(Mod(1,2)*(T-1));
}

globaldegree(M,L)={
  my(T=mshecke(M,2,L),m=denominator(T),
     f=subst(charpoly(m*T),x,m*x)/m^#T);
  if(denominator(f)!=1 || !polisirreducible(f),error("T2 polynomial"));
  return(poldegree(f));
}

countsigns(n)={
  my(M=msinit(n,2,1),H=if(use_new,msnew(M)),
     P=if(use_new,msatkinlehner(M,431,H),msatkinlehner(M,431)),
     Q,U,total=0);
  if(n!=431,
    Q=if(use_new,msatkinlehner(M,n/431,H),msatkinlehner(M,n/431));
    if(!use_new,U=mshecke(M,n/431)));
  forstep(i=1,-1,-2,forstep(j=1,if(n==431,1,-1),-2,
    my(A=if(n==431,P-i,if(use_new,matconcat([P-i;Q-j]),
                                  matconcat([P-i;Q-j;U+j]))),
       K=matker(A),L=matrixqz(if(use_new,H[1]*K,K),2),d=#L,T,V,a,b,g);
    if(!d || d!=#K || matrank(Mod(1,2)*L)!=d,error("sign basis"));
    total+=d;
    T=binaryshift(M,L,3);V=binaryshift(M,L,5);
    if(T*V!=V*T,error("commutation"));
    a=T^d;b=V^d;
    g=if(n==5603 && i==-1,globaldegree(M,L),0);
    print([n,i,if(n==431,0,j),d,d-matrank(a),d-matrank(matconcat([a;b])),g]);
  ));
  if(use_new && total!=#P,error("missing signs"));
}
countsigns(431)
countsigns(5603)
countsigns(15947)
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--new", action="store_true", help="use msnew instead of U_q")
    args = parser.parse_args()
    proc = subprocess.run(
        ["gp", "-fq", "-s", "7G" if args.new else "2400M"],
        text=True,
        input=f"use_new={int(args.new)};\n" + GP,
        capture_output=True,
        check=True,
    )
    if proc.stderr:
        raise RuntimeError(proc.stderr)
    print("level W431 Wq ambient T3-primary joint-primary T2-degree-if-tested")
    rows = [json.loads(line) for line in proc.stdout.splitlines()]
    for row in rows:
        print(*row)
    expected = [
        [431, 1, 0, 1, 0],
        [431, -1, 0, 3, 0],
        [5603, 1, 1, 3, 0],
        [5603, 1, -1, 3, 0],
        [5603, -1, 1, 1, 108],
        [5603, -1, -1, 1, 87],
        [15947, 1, 1, 5, 0],
        [15947, 1, -1, 5, 0],
        [15947, -1, 1, 3, 0],
        [15947, -1, -1, 3, 0],
    ]
    if [row[:3] + row[5:] for row in rows] != expected:
        raise ArithmeticError("unexpected sign counts or coefficient degrees")
    print("PASS", "msnew" if args.new else "U_q = -W_q")


if __name__ == "__main__":
    main()
