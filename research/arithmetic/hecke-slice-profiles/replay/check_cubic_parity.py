#!/usr/bin/env python3
"""Cubic obstruction inputs at 3407 and 83591. Python 3 and PARI/GP 2.15.4.

Only number fields enter. The bit columns are ordered as -1, a, eta.
The real place is checked by the signs of the norms.
"""
import json
import subprocess


GP = r"""
test(p,f,aa,hh,L)={
  my(K=bnfinit(f,1),a=Mod(aa,f),h=Mod(hh,f),V=idealprimedec(K,2));
  my(U=idealprimedec(K,p),r=select(z->z.e==2,U)[1]);
  my(bit=(P)->bnfisprincipal(K,P,0)[1]%2);
  my(t=[-1,a,h],bits=(P,s)->vector(3,i,(1-nfhilbert(K,t[i],s,P))/2));
  my(row=(P)->bits(P,P.gen[2]),J=idealfactor(K,h),pc=0);
  print([p,isprime(p),K.disc,K.cyc,bnfcertify(K),#V,#U]);
  print([nfeltnorm(K,a),nfeltnorm(K,h),abs(bnfisunit(K,a)[1]),vector(#U,i,bit(U[i])),row(r)]);
  for(i=1,matsize(J)[1],if(J[i,2]%2,error("odd valuation"));
    pc+=bit(J[i,1])*(J[i,2]/2));
  print(vecsort(vector(#V,i,[bits(V[i],-1),bits(V[i],2),bit(V[i])])));
  print([pc%2,(pc+sum(i=1,#V,bit(V[i])*bits(V[i],-1)[3]))%2]);
  for(i=1,#L,my(B=idealprimedec(K,L[i]),P=select(z->z.f>=2,B));
    if(#P,print([L[i],P[1].f,row(P[1])]),print([L[i],1,[]])));
}
test(3407,y^3-y^2+10*y+16,4*y+5,(y^2-5*y-8)/2,[5,17])
test(83591,y^3-y^2-4*y+224,-465505976*y^2-3089502044*y-1864816787,(-289*y^2+2013*y-10852)/4,[3,5,7,11,13,17,37])
"""


def main():
    job = subprocess.run(["gp", "-fqs", "256M"], input=GP, text=True,
                         check=True, capture_output=True)
    if job.stderr:
        raise ValueError(job.stderr)
    rows = [json.loads(row) for row in job.stdout.splitlines()]
    for p, traces in [
        (3407, [[5, 2, [0, 1, 1]], [17, 2, [0, 1, 0]]]),
        (83591, [[3, 3, [1, 0, 1]], [5, 1, []], [7, 2, [0, 1, 0]],
                 [11, 1, []], [13, 3, [0, 0, 0]], [17, 3, [0, 0, 0]],
                 [37, 2, [0, 0, 1]]]),
    ]:
        expected = [[p, 1, -p, [4], 1, 3, 2], [1, -16, 1, [0, 0], [1, 0, 0]],
                    [[[1, 0, 0], [0, 0, 0], 0], [[1, 0, 0], [0, 1, 0], 1],
                     [[1, 0, 1], [0, 1, 0], 1]], [0, 1], *traces]
        if rows[:len(expected)] != expected:
            raise ValueError(rows)
        print("PASS", p, "C4, tame and dyadic rows, half-ideal and obstruction",
              rows[3], "good rows", traces)
        del rows[:len(expected)]
    if rows:
        raise ValueError(rows)


if __name__ == "__main__":
    main()
