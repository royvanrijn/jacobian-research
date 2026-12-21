#!/usr/bin/env python3
"""The seven radical operators on the real plus lattice of P3.f.

Run with Python 3 and PARI/GP 2.15.4. No files are read. This checks the
coefficient matrices only. The derived comparison is a written proof.
"""
import subprocess

GP = r"""
flat(U)=Col(concat(Vec(U)));
{
  if(!polisirreducible(Mod(x^3-x-8,5)),error("Frobenius at five"));
  M=msinit(431,2); Id=matid(msdim(M));
  L=matconcat(vector(#Id,j,mseval(M,Id[,j])~));
  if(denominator(L)!=1||matrank(Mod(L,2))!=73,error("saturation"));
  C=msstar(M); F=mshecke(M,5);
  if(C^2!=Id||C*F!=F*C,error("conjugation"));
  K=matker(Mod(F-Id,2)^8); Y=matimage((C+Id)*K);
  if(#K!=8||#Y!=4||(C-Id)*Y!=0,error("real signs"));
  B=apply(i->mshecke(M,i),[2,3,13]);
  for(i=1,3,
    U=B[i]; if(C*U!=U*C||U*F!=F*U,error("commutation"));
    if(i<3,B[i]=U-Id));
  for(i=1,3,for(j=1,3,if(B[i]*B[j]*Y!=0,error("products"))));
  if(matrank(matconcat(apply(flat,[Y,B[1]*Y,B[2]*Y,B[3]*Y])))!=4,error("operator span"));
  r=vector(7,j,matrank(sum(i=1,3,bittest(j,i-1)*B[i])*Y));
  if(r!=[2,2,2,2,1,1,1],error("ranks"));
  print([#K,#Y,r])
}
quit
"""


if __name__ == "__main__":
    job = subprocess.run(
        ["gp", "-fqs", "256M"], input=GP, text=True, capture_output=True, check=True
    )
    if job.stderr or job.stdout.strip() != "[8, 4, [2, 2, 2, 2, 1, 1, 1]]":
        raise SystemExit(job.stderr + job.stdout)
    print(job.stdout, end="")
