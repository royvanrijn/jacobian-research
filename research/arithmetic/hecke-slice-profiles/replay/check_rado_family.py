"""Finite ordinary tests for HECKE_RADO_FAMILY.md, Python 3.12.3, PARI/GP 2.15.4.

Use --algebraic-only for the classical Selmer invariants without modular symbols.
No curve database, analytic approximation or value of a period is used.
"""
import argparse
import subprocess


SCRIPT = r"""
require(b,s)=if(!b,error(s));
P=x^4-4*x^2+2;

symboltest(E,N,prime,Y0,bits,d)={
  my(M,Z,B,paths,vals,w);
  M=msinit(N,2);
  Z=matker(mshecke(M,2)-ellap(E,2));
  if(prime,
    require(isprime(prime) && N%prime,"second good prime");
    Z=Z*matker((mshecke(M,prime)-ellap(E,prime))*Z));
  require(matsize(Z)[2]==2,"joint Hecke space");
  B=Z*matker((msstar(M)-1)*Z);
  require(matsize(B)[2]==1,"plus symbol");
  paths=mspathgens(M)[1];
  vals=vector(#paths,i,mseval(M,B[,1],paths[i]));
  require(msissymbol(M,vals),"relations on all generators");
  B=B[,1]/content(vals);
  require(abs(mseval(M,B,[oo,0]))==Y0,"base value on primitive line");
  w=vector(4,j,my(a=lift(Mod(5,16)^(j-1)));
      (mseval(M,B,[oo,a/16])-mseval(M,B,[oo,a/8]))%2);
  require(w==bits,"measure mod (2,t^4)");
  require(valuation(sum(j=1,4,Mod(w[j],2)*(1+x)^(j-1)),x)==d,
          "finite degree comparison")
};

ordinarytest(v,N,prime,Y0,bits,cyc,s,h)={
  my(E=ellinit(v),C,L,pi4,u,pr,f,other,U,W,J,H,d,F);
  require(E.disc==-N && N%2 && issquarefree(N) && ellglobalred(E)[1]==N,
          "negative squarefree minimal discriminant and conductor");
  require(ellap(E,2)%2 && polisirreducible(elldivpol(E,2)),"ordinary and S3");

  \\ Scale the division abscissa by four to use a monic polynomial.
  F=16*subst(elldivpol(E,2),x,x/4);
  require(pollead(F)==1 && denominator(F)==1,"integral cubic");
  C=polcompositum(P,F,1);
  require(#C==1 && poldegree(C[1][1])==12,"compositum");
  C=C[1];pi4=C[2];u=C[3]/4;
  require(subst(P,x,pi4)==0 && subst(elldivpol(E,2),x,u)==0,"subfields");
  L=bnfinit(C[1],1);
  require(L.sign==[4,4] && L.cyc==cyc && bnfcertify(L)==1,"class group");
  pr=idealprimedec(L,2);
  require(#pr==s,"dyadic decomposition");
  if(#cyc,
    require(#cyc==1 && vecmax(apply(t->bnfisprincipal(L,t,0)[1]%2,pr))==1,
            "dyadic generator of cyclic 2-group"));
  f=select(t->idealval(L,u,t)<0,pr);
  other=select(t->idealval(L,u,t)>=0,pr);
  require(#f==1 && f[1].e==4 && f[1].f==1,"unique formal coordinate");

  \\ Only squareclasses matter, even for very large factored generators.
  U=apply(t->nffactorback(L,t[,1],lift(Mod(t[,2],2))),bnfunits(L,pr)[1]);
  require(#U==8+s,"2-unit rank including torsion");
  W=concat([pi4],vector(5,i,1+pi4^[1,3,5,7,8][i]));
  J=matrix(6,6,i,j,nfhilbert(L,W[i],W[j],f[1])<0);
  H=matrix(6,#U,i,j,prod(k=1,#other,nfhilbert(L,W[i],U[j],other[k]))<0);
  require(matrank(Mod(J,2))==6 && matrank(Mod(H,2))==h,"Hilbert ranks");
  d=1+(#U-5)-h;
  require(1<=d && d<4,"quartic algebraic bound");
  if(algebraicOnly,
    print(N," | ",cyc," | ",s," | ",h," | ",d),
    symboltest(E,N,prime,Y0,bits,d);
    print(N," | ",Y0," | ",bits," | ",cyc," | ",s," | ",h," | ",d))
};

ordinarytest([1,1,0,0,-1],307,0,2,[1,1,1,1],[],2,3);
ordinarytest([1,-1,1,-9,-8],431,3,2,[0,1,0,1],[4],3,5);
ordinarytest([1,0,0,0,1],433,0,0,[0,1,0,1],[2],2,4);
ordinarytest([1,-1,0,2,-1],503,3,2,[1,0,1,0],[4],3,5);
ordinarytest([1,0,1,1,-1],537,5,2,[1,0,1,0],[4],2,4);
ordinarytest([1,1,0,-2,-3],741,5,2,[1,1,1,1],[4],2,3);
if(algebraicOnly,print("six algebraic tests passed"),print("six finite comparisons passed"))
"""


def replay(script, *, algebraic_only=False):
    mode = f"algebraicOnly={int(algebraic_only)};\n"
    run = subprocess.run(["gp", "-fq", "-s", "256M"], input=mode + script, text=True,
                         check=True, capture_output=True)
    expected = "six algebraic tests passed" if algebraic_only else "six finite comparisons passed"
    lines = run.stdout.splitlines()
    if run.stderr or len(lines) != 7 or lines[-1] != expected:
        raise ArithmeticError(run.stderr or "incomplete GP output")
    return run.stdout


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--algebraic-only", action="store_true",
                        help="skip modular symbols and report N, class group, s, h, d")
    args = parser.parse_args()
    print(replay(SCRIPT, algebraic_only=args.algebraic_only), end="")
