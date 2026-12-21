"""Check of the characteristic-three inertia planes in P7.

Run with Python 3 and PARI/GP. The printed columns are N, h(K), h(F),
local unit rank, dimension of the inertia plane and quadratic rank.
Only the quadratic and quintic class groups require certification.
The default uses no modular forms. Use sage -python with --symbols for
a separate check of the depth at 8699 on three Hecke operators.
"""

import subprocess


GP = r"""
require(ok,s)=if(!ok,error(s));
sl(t)=[t[1],t[2];t[3],-t[1]];
ad(g)=matrix(3,3,i,j,my(m=g*sl(matid(3)[,j])*g^-1);if(i==1,m[1,1],if(i==2,m[1,2],m[2,1])));
comp(g,h)=subst(lift(h),x,g);
power(g,n)=if(n,comp(g,power(g,n-1)),Mod(x,g.mod));
rot(g)=power(g,5)==Mod(x,g.mod)&&g!=Mod(x,g.mod);
ref(g)=power(g,2)==Mod(x,g.mod)&&g!=Mod(x,g.mod);
quads(h,f,t,s,z)={my(H=t*h[1]+s*h[2],F=t*f[1]+s*f[2],m=(F+z)*H);
  [matdet(H),matdet(F)+z^2,m[1,1],m[1,2],m[2,1],m[2,2]]~};
test(N,P,Q,expected)={
  my(K=y^2-y+(N+1)/4, b=bnfinit(K,1), d=bnfinit(Q,1), E=bnfinit(P,1));
  require(isprime(N)&&N%12==11&&polisirreducible(P)&&poldegree(P)==10,"input");
  require(poldegree(Q)==5&&polisirreducible(Q)&&nfisincl(K,P,1)!=0&&nfisincl(Q,P,1)!=0,"fields");
  require(E.disc==(-N)^5&&b.disc==-N,"discriminants");
  require(bnfcertify(b)&&bnfcertify(d)&&b.no==35&&d.no==1,"class groups");
  /* The first five places correspond to rotations and the last
     five to a rotation followed by the chosen reflection. */
  my(G=apply(z->Mod(z,P),nfgaloisconj(E)),a=select(rot,G)[1],b0=select(ref,G)[1]);
  require(#G==10&&comp(b0,comp(a,b0))==power(a,4),"dihedral");
  my(L=vector(10,i,comp(power(a,(i-1)%5),if(i<=5,Mod(x,P),b0))));
  require(#Set(L)==10,"enumeration");
  my(W=idealprimedec(E,3),q=W[1]);
  require(#W==10,"split");
  my(ideals=apply(g->nfgaloisapply(E,lift(g),idealhnf(E,q)),L));
  my(J=apply(I->select(v->idealval(E,I,v)==1,W)[1],ideals));
  require(#Set(J)==10&&J[1]==q,"local order");
  /* E's bnf gives candidate elements only. The following ideal
     equalities certify them. No class number or index from E is used. */
  my(Z=idealpow(E,q,7),y0=nfbasistoalg(E,bnfisprincipal(E,Z)[2]),U=E.fu);
  require(idealhnf(E,y0)==Z&&#U==4&&vecprod(apply(v->idealhnf(E,v)==matid(10),U)),"elements");
  /* The local logarithm sends 4 to 1. Remove the uniformizer
     before applying it to the generator of q^7. */
  my(B=matrix(5,10,i,j,
    my(t=if(i<=4,U[i],y0/if(j==1,3^7,1)));
    my(w=nfmodpr(E,(t^2-1)/6,J[j]));
    select(k->w==k,[0,1,2])[1]));
  require(matrank(Mod(B[1..4,],3))==4,"unit image");
  my(u=ffgen(Mod(1,3)*(x^2+x-1),'u),r=[0,-1;1,u],s=[0,1;1,0]*u^0);
  require(r^5==1&&s^2==1&&s*r*s==r^4,"residual matrices");
  my(M=vector(10,i,ad(r^((i-1)%5)*s^((i-1)\5))));
  my(T=vector(5,i,sum(j=1,10,B[i,j]*M[j])));
  my(H=matker(matconcat(T[1..4]~)));
  require(matsize(H)==[3,2],"inertia plane");
  my(F=-T[5]*H/7,h=vector(2,i,sl(H[,i])),f=vector(2,i,sl(F[,i])));
  /* Determinant cone and the twist on the inertia plane. */
  my(dis=trace(h[1]*h[2])^2-4*matdet(h[1])*matdet(h[2]));
  require(dis^4==1,"two distinct rational null lines");
  my(D=r-r^-1);
  require(D*r==r*D&&D*s==-s*D&&matdet(D)!=0,"quadratic intertwiner");
  my(L0=matinverseimage(H,ad(D)*H));
  require(H*L0==ad(D)*H&&matdet(L0)==-1&&L0^2==1,"reflection on plane");
  /* Compare the two quadratic forms on the traceless plane.
     At 8699 the Frobenius determinant survives on each null line. */
  my(dirs=concat([[0,1]],vector(9,i,[1,(i-1)%3+((i-1)\3)*u])));
  my(nulls=select(t->matdet(sl(H*t~))==0,dirs));
  require(#nulls==2,"isotropic directions");
  if(N==8699,require(vecprod(apply(t->matdet(sl(F*t~)),nulls))!=0,"mark square"));
  /* Compare the two printed maps as a single graph. PARI can choose
     another initial prime, rotation or reflection. Allow conjugation,
     a change of basis on the plane and coefficient Frobenius. */
  my(hp=[2*u+2,2;1,0;0,1],fp=if(N==8699,[1,u+1;2*u+2,2*u+1;u,u+1],[1,2*u+1;u,u+1;2,1]));
  my(match=H==hp&&F==fp,elts=apply(t->t[2],dirs[2..10]));
  if(!match,
    forvec(v=vector(4,i,[1,9]),
      my(e=matrix(2,2,i,j,elts[v[2*i+j-2]]));
      if(matdet(e)==0,next);
      my(c=ad(e),graph=matconcat([c*H;c*F]));
      for(j=0,1,
        my(target=apply(x->x^(3^j),matconcat([hp;fp])));
        if(matrank(matconcat([graph,target]))==2,match=1;break(2)))));
  require(match,"printed inertia and Frobenius maps");
  if(N==8699,
    my(V0=[[1,1]~,[1,u+2]~],t0=[u,2*u+1]);
    for(i=1,2,
      my(h0=sl(hp*V0[i]),f0=sl(fp*V0[i]));
      require(h0!=0&&matdet(h0)==0&&(f0+t0[i])*h0==0,"correction")));
  /* Values on e_i and e_i+e_j detect all six coefficients. */
  my(V=[[1,0,0],[0,1,0],[0,0,1],[1,1,0],[1,0,1],[0,1,1]]);
  my(A=Mat(apply(t->quads(h,f,t[1],t[2],t[3]),V)));
  require(matrank(A)==expected,"quadratic rank");
  print([N, b.no, d.no, matrank(Mod(B[1..4,],3)), matsize(H)[2], matrank(A)])
};
test(1031,x^10+19*x^8-79*x^7+334*x^6-217*x^5+654*x^4-307*x^3+369*x^2-126*x+81,x^5-14*x^3-33*x^2-14*x-3,6);
test(8699,x^10+4*x^8+928*x^6+10547*x^4+143852*x^2+139184,x^5+7*x^3-42*x^2+19*x-12,4);
"""


def main():
    job = subprocess.run(
        ["gp", "-fq", "-s", "512M"], input=GP, text=True, capture_output=True, check=True
    )
    if job.stderr or job.stdout.splitlines() != [
        "[1031, 35, 1, 4, 2, 6]",
        "[8699, 35, 1, 4, 2, 4]",
    ]:
        raise SystemExit(job.stderr or f"Unexpected output: {job.stdout}")
    print(job.stdout, end="")


def symbols_8699():
    """Separate replay on relative plus symbols. Requires SageMath."""
    from sage.all import DirichletGroup, GF, ModularSymbols, PolynomialRing

    k = GF(3)
    chi = DirichletGroup(8699, k)([k(-1)])
    assert chi(-1) == chi(2) == -1 and chi(3) == 1
    x = PolynomialRing(GF(5), "x").gen()
    assert (x**5 + 7*x**3 - 42*x**2 + 19*x - 12).is_irreducible()
    space = ModularSymbols(chi, 3, sign=1, base_ring=k)

    def restrict(matrix, basis):
        images = basis * matrix
        result = basis.solve_left(images)
        assert result * basis == images
        return result

    dims = [space.dimension()]
    basis = None
    for p in (2, 3, 5):
        T = space.hecke_matrix(p)
        if basis is not None:
            T = restrict(T, basis)
        power = {2: lambda: T, 3: lambda: T - 1, 5: lambda: T*T + T - 1}[p]()
        while True:
            Z = power.left_kernel_matrix()
            # Row conventions. Stop when image and kernel are complementary.
            if power.stack(Z).rank() == power.nrows():
                break
            power = power * power
        basis = Z if basis is None else Z * basis
        dims.append(basis.nrows())
    Y = restrict(space.hecke_matrix(3), basis) - 1
    ranks = [(Y**i).rank() for i in (1, 2, 3)]
    assert dims == [1450, 44, 14, 12] and ranks == [8, 4, 0]
    print("8699 plus symbol cuts", dims, "ranks of powers of T3-1", ranks)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--symbols", action="store_true", help="also check 8699 with Sage")
    args = parser.parse_args()
    main()
    if args.symbols:
        symbols_8699()
