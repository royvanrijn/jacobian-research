#!/usr/bin/env python3
"""P3.3, the ordinary coefficients of three derived correspondences at 2351.

Python 3 and PARI/GP 2.15.4. The reduction of the cohomology operation to
these matrices is a written proof. check_prime_depth.py verifies the field
and unit, and check_wiles_2351.py identifies the T3 block and the defects.
This calculation uses neither the inert trace criterion nor the predicted
defects to select the Tq valuations.
"""
import json
import subprocess


GP = r"""
require(ok,msg)=if(!ok,error(msg));
{
  my(P=x^3-x^2+6*x+16,h=355*x^2-483*x-1657,Q=[13,47,163]);
  require(norm(Mod(h,P))==-1,"unit norm");
  for(i=1,#Q,
    my(q=Q[i],R=polrootsmod(P,q),a,b);
    require(isprime(q)&&#R==1&&poldisc(P)%q,"splitting");
    a=R[1]; b=-1/subst(h,x,a);
    print([q,valuation(q-1,2),lift(a),lift(b),kronecker(lift(b),q)]));
  my(M=msinit(2351,2,1),H=mscuspidal(M),X=mshecke(M,3,H)-1);
  my(W=msatkinlehner(M,2351,H),Y=apply(q->mshecke(M,q,H),Q));
  require(#X==196&&W^2==1&&W*X==X*W,"plus cuspidal symbols");
  for(i=1,#Y,require(Y[i]*W==W*Y[i]&&Y[i]*X==X*Y[i],"commutation"));
  forstep(j=-1,1,2,
    my(B=matrixqz(matker(W-j),2),U=matinverseimage(B,X*B),n=#B);
    require(n==if(j==-1,129,67)&&W*B==j*B&&B*U==X*B&&valuation(U,2)>=0,"sign lattice");
    my(k=valuation(Mod(1,2)*charpoly(U),x));
    require(k==if(j==-1,4,2),"T3 primary multiplicity");
    \\ Modulo 64, U^(6*k) kills the zero-primary part and maps
    \\ the complement onto itself. Choose a basis of its image
    \\ modulo 2 from columns and complete it by standard vectors.
    my(C=lift((Mod(1,64)*U)^(6*k)),I0=matid(n),rc=matindexrank(Mod(1,2)*C));
    my(missing=setminus(Set([1..n]),Set(Vec(rc[1]))),S=vecextract(I0,Vec(missing)));
    my(G=concat(vecextract(C,Vec(rc[2])),S));
    require(#S==k&&valuation(matdet(G),2)==0,"completion");
    my(Z);
    Z=vecextract(I0,Str("^1..",n-k),"..")*G^-1;
    require(Z*S==1&&valuation(Z*C,2)>=6,"quotient projection");
    for(i=1,#Y,
      my(V=matinverseimage(B,Y[i]*B),A);
      require(B*V==Y[i]*B&&valuation(V,2)>=0,"integrality");
      A=lift(Mod(1,64)*Z*V*S);
      require(valuation(Z*V-A*Z,2)>=6,"factorisation");
      print([j,Q[i],Vecrev(lift(Mod(1,64)*charpoly(A)),k+1)])));
}
"""


def main():
    job = subprocess.run(["gp", "-fqs", "640M"], input=GP, text=True,
                         check=True, capture_output=True)
    if job.stderr:
        raise ValueError(job.stderr)
    rows = [json.loads(row) for row in job.stdout.splitlines()]
    if rows[:3] != [[13, 2, 3, 7, -1], [47, 1, 33, 23, -1], [163, 1, 119, 131, 1]]:
        raise ValueError(rows)
    if rows[3:] != [
        [-1, 13, [16, 36, 22, 26, 1]], [-1, 47, [16, 60, 26, 62, 1]],
        [-1, 163, [16, 0, 40, 32, 1]], [1, 13, [46, 44, 1]],
        [1, 47, [42, 24, 1]], [1, 163, [4, 20, 1]],
    ]:
        raise ValueError(rows)
    print("PASS q, v2(q-1), linear root, norm on quadratic factor, symbol", rows[:3])
    print("PASS W_N, q, characteristic coefficients from constant term mod 64", rows[3:])


if __name__ == "__main__":
    main()
