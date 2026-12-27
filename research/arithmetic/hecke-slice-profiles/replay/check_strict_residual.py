"""Dyadic descent for HECKE_CYCLOTOMIC_MAIN_CONJECTURE.md.

Python 3.12.3 and PARI/GP 2.15.4. Enumerate squareclasses, without
using any modular symbols, elliptic curve database or Selmer ranks.
"""
import subprocess


SCRIPT = r"""
require(b,s)=if(!b,error(s));
P=x^4-4*x^2+2;

strict(v,N,cyc,s,old)={
  my(E=ellinit(v),F=16*subst(elldivpol(E,2),x,x/4),C,L,pi4,a,pr,U,
     g=0,count=0,base=0);
  require(E.disc==-N && N%2 && issquarefree(N) && ellglobalred(E)[1]==N,
          "negative squarefree discriminant and conductor");
  require(ellap(E,2)%2 && polisirreducible(F),"ordinary with S3 image");
  forprime(q=3,N,if(N%q==0,g+=2^valuation((q^2-1)/8,2)));
  require(g==old,"number of old odd places in the tower");

  C=polcompositum(P,F,1);
  require(#C==1 && poldegree(C[1][1])==12,"compositum");
  C=C[1]; pi4=C[2]; a=2+pi4;
  require(subst(P,x,pi4)==0 && subst(F,x,C[3])==0,"subfields");
  L=bnfinit(C[1],1);
  require(L.sign==[4,4] && L.cyc==cyc && bnfcertify(L)==1,"class group");
  pr=idealprimedec(L,2);
  require(#pr==s && vecsort(apply(w->w.e*w.f,pr))==if(s==3,[4,4,4],[4,8]),
          "dyadic degrees");
  if(#cyc,
    require((cyc==[2] || cyc==[4]) &&
            vecmax(apply(w->bnfisprincipal(L,w,0)[1]%2,pr))==1,
            "a dyadic prime generates the class group"));
  require(abs(nfeltnorm(L,a))==8,"norm of the cyclotomic step");
  for(i=1,#pr,require(!nfislocalpower(L,pr[i],a,2),"nontrivial next step"));

  \\ Use square-equivalent representatives of the factored two-units.
  U=apply(t->nfbasistoalg(L,nffactorback(L,t[,1],lift(Mod(t[,2],2)))),
          bnfunits(L,pr)[1]);
  require(#U==8+s,"two-unit dimension");
  for(mask=0,2^#U-1,
    my(z=prod(j=1,#U,if(bittest(mask,j-1),U[j],1)),sq=1,ok=1);
    for(j=1,#pr,
      if(!nfislocalpower(L,pr[j],z,2),
        sq=0;
        if(!nfislocalpower(L,pr[j],z*a,2),ok=0;break)));
    base+=sq; count+=ok);
  require(base==1 && count==2,"local kernels before and after the step");
  print(N," | ",s," | ",2^#U," | ",base," | ",count," | ",g," | ",g+s-1)
};

strict([1,1,0,0,-1],307,[],2,1);
strict([1,-1,1,-9,-8],431,[4],3,4);
strict([1,0,0,0,1],433,[2],2,4);
strict([1,-1,0,2,-1],503,[4],3,2);
strict([1,0,1,1,-1],537,[4],2,2);
strict([1,1,0,-2,-3],741,[4],2,3);
print("six strict residual tests passed")
"""


def replay(script=SCRIPT):
    run = subprocess.run(["gp", "-fq", "-s", "256M"], input=script, text=True,
                         check=True, capture_output=True)
    lines = run.stdout.splitlines()
    if run.stderr or len(lines) != 7 or lines[-1] != "six strict residual tests passed":
        raise ArithmeticError(run.stderr or "incomplete GP output")
    return run.stdout


if __name__ == "__main__":
    print(replay(), end="")
