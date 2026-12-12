"""Exact interpolation certificate for slope separation. Python 3 and SymPy 1.14."""
import sympy as S
x,A=S.symbols("x A")
t,w=S.symbols("t w")
def chi(d,r):
    f=x-x**d/d+A*(x-S.S.Half)**r
    return S.Poly(S.resultant(S.diff(f,x),f-t,x),t,A,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1]
def test(d,r):
    f=chi(d,2);g=chi(d,r)
    n=d-1;v=S.Rational(n,d)
    beta=A-S.S.Half-(-S.S.Half)**d/d
    print('start',d,r,'sizes',len(f.terms()),len(g.terms()),flush=True)
    # Interpolate in A, taking exact remainder at the n-th roots of unity.
    # B bounds the A-degree by homogeneity of the Sylvester determinant.
    h=g.as_expr().subs(t,beta+v*w-t)
    degA=S.degree(h,A)
    B=n*(f.degree(A)+degA)
    print("B",B,flush=True)
    p=S.Poly(h,t,w,A,domain=S.QQ).clear_denoms(convert=True)[1]
    out=[]
    for j in range(B+1):
        left=f.eval(A,j)
        right=p.eval(A,j)
        if left.degree()!=n or S.degree(right.as_expr(),t)!=n:
            raise ValueError("Specialization changed the t-degree")
        res=S.Poly(S.resultant(left.as_expr(),right.as_expr(),t),w)
        residues=[0]*n
        for (i,),val in res.terms():residues[i%n]+=val
        out.append(residues)
    common=0
    for vlist in zip(*out):
        P=0; base=S.Poly(1,A,domain=S.QQ)
        while vlist:
            P+=base*vlist[0]
            m=B+1-len(vlist)
            base=base*S.Poly((A-m)/(m+1),A,domain=S.QQ)
            vlist=[b-a for a,b in zip(vlist,vlist[1:])]
        common=S.gcd(common,P)
        if common.degree()==0:break
    if common.monic().as_expr().expand() != (((A-S.Rational(1,d))**n).expand() if r==d else S.Integer(1)):
        raise ValueError((d,r,common.as_expr()))
    print(d,r,S.factor(common.as_expr()),flush=True)
if __name__=="__main__":
 for d in range(6,10):
    for r in range(2,d+1,2):test(d,r)
