#!/usr/bin/env python3
"""Finite HG8 control. Run with Python 3 and PARI/GP on PATH."""
import json
from pathlib import Path
import subprocess

from verify_mordell_one_prime_points import ray, verify_norm


# The displayed unit is used only via exact operations in the cubic field.
# Certifying an odd-order upper group suffices even if the units have index > 1.
COMPUTATION = r"""
default(parisizemax,500000000);
{
  q=2213; R=5*71*q; a=2*R^2;
  F=[19,257,2633,32003];
  if(3*prod(j=1,4,F[j])!=1+a || !vecmin(apply(isprime,F)),error("factorization"));
  b=bnfinit(x^3-a,1);
  if(b.no%2!=1 || bnfcertify(b,1)!=1,error("odd order bound"));
  u=b.fu[1]*norm(b.fu[1]);
  if(norm(u)!=1 || denominator(nfalgtobasis(b,u))!=1,error("unit"));
  v=lift((3-x)*u-(1+x^2)^2);
  if(vecmin(vector(3,j,3*valuation(polcoef(v,j-1),2)+j-1))<7,error("dyadic image"));
  H=matrix(4,3,i,j,
    z=[-71,5*q,subst(lift(u),x,-1)][j];
    c=kronecker(lift(Mod(z,F[i])),F[i]);
    if(!c,error("zero residue"));
    c<0);
  if(H!=[0,0,1;1,1,1;0,1,0;1,0,0],error("character matrix"));
  T=vectorv(4,i,kronecker(F[i]*if(F[i]%8==1,1,3),5)<0);
  if(T!=[1,1,1,0]~ || matdet(concat(H,T))%2!=1,error("extra condition"));
  print("PASS odd class number, norm-one unit, dyadic image and both ranks");
}
"""


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run = subprocess.run(["gp", "-q", "-f"], text=True, input=COMPUTATION,
                         capture_output=True, check=True)
    assert run.stdout.strip() == (
        "PASS odd class number, norm-one unit, dyadic image and both ranks"
    ), (run.stdout, run.stderr)
    print(run.stdout.strip())
    q = 2213
    assert ray.allowed(q) and q % 9 == 8 and 355*q == 785615
    data = json.loads(Path(__file__).with_name(
        "mordell_one_prime_point_certificates.json").read_text())
    a5, coeffs = verify_norm(data["pair_norm"])
    values = {ray.pair_symbol(q, a5, coeffs, -5, negative_s=s, inverse_zeta=z)
              for s in (False, True) for z in (False, True)}
    assert values == {0} and data["reference"]["entry"] == 2
    print("PASS q=2213, norm (47), all four symbols zero, fixed entry 2")


if __name__ == "__main__":
    main()
