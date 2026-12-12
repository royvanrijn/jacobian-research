"""Exact regression tests for elliptic_coprimality.tex. Python 3 and SymPy.
All polynomial arrays use increasing degree. Keep assertions enabled.
Use only the original recurrence to compute the test input (coordinates 1,X).
"""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import zip_longest
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions for the checks")

def v2(n):
    n=abs(int(n))
    if n==0:raise ValueError("valuation of zero")
    return (n & -n).bit_length()-1

def d(j):return j+v2(factorial(j))

def polyadd(*terms):
    return [sum(r) for r in zip_longest(*terms,fillvalue=0)]

def mul(a,q,j=0):return [0]*j+[x*q for x in a]

def rows(N):
    W=[([1],[0]),([1],[-2])]
    for k in range(N-1):
        pair=[]
        for i in [0,1]:
            y=polyadd(mul(W[k+1][i],2),mul(W[k][i],3),mul(W[k][i],-6*(2*k+1),1),
                      mul(W[k-1][i],4*k,1) if k else [],
                      mul(W[k-2][i],-36*k*(k-1),2) if k>=2 else [])
            assert all(t==0 for t in y[(k+2)//2+1:])
            pair.append(y[:(k+2)//2+1])
        W.append(tuple(pair))
    return W

def lag(j):
    return [Q(factorial(2*j)*(-3)**(j-i),factorial(2*i)*2**(j-i)*factorial(j-i)
                                    *2**j*factorial(j)) for i in range(j+1)]

def reciprocal(a,n):
    return [Q(x,2**(j+n)*factorial(n)) for j,x in enumerate(a)][::-1]

def coords(a,basis):
    a=a[:]; n=len(a)
    out=[Q(0)]*n
    for i in range(n-1,-1,-1):
        b=basis[i]
        t=a[i]/b[-1]
        assert t.denominator%2==1
        out[i]=t
        for j,c in enumerate(b):
            a[j]-=t*c
        assert a[i]==0
    return out

def jacobi(col):
    z=[Q(0)]*(len(col)+1)
    for i,x in enumerate(col):
        z[i+1]+=2*(i+1)*x
        z[i]+=3*(4*i+1)*x
        if i:z[i-1]+=9*(2*i-1)*x
    return z

def check_cyclic(P,Qcol):
    # Quotient by P, then successively apply x-1 to Q.
    n=len(P)-1
    assert P[n].numerator%2==1 and Qcol[n].numerator%2==0
    assert Qcol[n-1].numerator%2==1
    def quotient(a):
        t=a[-1]/P[-1]
        return [v-t*w for v,w in zip(a[:-1],P[:-1])]
    z=quotient(Qcol)
    # Reduction mod 2 of the Jacobi action, with the last coefficient checked.
    col=[w.numerator%2 for w in z]
    for j in range(n):
        assert col[n-1-j] and not any(col[n-j:])
        nxt=jacobi(col)
        assert nxt[-1]%2==0
        col=[int((u-v)%2) for u,v in zip(nxt,col)]
    assert not any(col)

def check_rows(N=128,R=70):
    W=rows(N)
    base=[lag(n) for n in range(N//2+2)]
    for j in range(N//2+1):
        r=polyadd(mul(base[j+1],2*(j+1)),mul(base[j],3*(4*j+1)),
                  mul(base[j-1],9*(2*j-1)) if j else [])
        assert r==[0]+base[j]
    t=sp.symbols('t')
    vals=[]
    for k,(a,b) in enumerate(W):
        n=k//2
        assert len(a)==len(b)==n+1
        # Exact change to 1,s, where s=1-2X.
        g=mul(b,Q(-1,2))
        f=polyadd(a,mul(g,-1))
        c=[coords(reciprocal(u,n),base) for u in (f,g)]
        if k%2:c.reverse()
        if n:check_cyclic(*c)
        if 2<=k<=R:
            # Standard resultant adjusted to the common padded degree n.
            A,B=[sp.Poly.from_list(z[::-1],gens=t,domain='ZZ') for z in (a,b)]
            r=abs(int(A.resultant(B)))
            if A.degree()<n:r*=abs(int(B.LC()))**(n-A.degree())
            if B.degree()<n:r*=abs(int(A.LC()))**(n-B.degree())
            assert r
            actual=v2(r)
            prediction=n*n+n+n*d(n)-sum(d(i) for i in range(n))
            assert actual==prediction,(k,actual,prediction)
            vals.append(actual)
    print("Original recurrence, Laguerre coordinates and cyclic columns checked through k =",N)
    print("Padded Sylvester valuations checked independently through k =",R)
    print("v2 for k=2,3,...,13:",vals[:12])

def airy(N=100000):
    a=b=c=0
    A=[0];B=[0];C=[0]
    for j in range(1,N+1):
        a+=2-v2(3*j)-v2(3*j-1)
        b+=2-v2(3*j)-v2(3*j+1)
        c+=2-v2(3*j)-v2(3*j-2)
        A.append(a);B.append(b);C.append(c)
        r=j//2
        expected=(B[r]+1,A[r+1]+v2(r+1)-1,A[r]+2) if j%2 else (C[r],A[r],A[r])
        assert (a,b,c)==expected and a>=1 and b>=0 and c>=1
    print("Airy coefficient valuation identities checked through j =",N)


def deformations(N=24):
    """Check selected shapes in the final paragraph of the draft."""
    t=sp.symbols('t')
    for a,c in [(sp.Integer(5),sp.Integer(2)),(sp.Rational(1,3),sp.Rational(-1,5)),(sp.Integer(3),sp.Integer(0))]:
        W=[sp.Matrix([1,0]),sp.Matrix([1,-2])]
        for j in range(N-1):
            q=2*W[j+1]+(4*c-1-6*(2*j+1)*t/a)*W[j]
            if j>=1:q+=j*(12/a-8)*t*W[j-1]
            if j>=2:q-=36*j*(j-1)*t**2/a**2*W[j-2]
            W.append(q.expand())
            n=(j+2)//2
            A,B=[sp.Poly(p,t,domain="QQ") for p in W[-1]]
            r=A.resultant(B)
            if A.degree()<n:r*=B.LC()**(n-A.degree())
            if B.degree()<n:r*=A.LC()**(n-B.degree())
            num,den=sp.fraction(r)
            assert v2(num)-v2(den)==n*n+n+n*d(n)-sum(d(i) for i in range(n))
        print(f"Deformation a={a}, c={c}: padded resultant checked through k={N}")

def test_translation(M=12):
    """Check the cubic translation coefficientwise for both parities."""
    x=sp.symbols('x')
    # Represent a polynomial in 1,X by its two coefficients.
    N=[sp.Matrix([1,0]),sp.Matrix([0,1])]
    for k in range(2,2*M+2):
        N.append(N[k-2] if k==2 else (N[k-2]+(k-2)/(2*x)*N[k-3]).expand())
    # exp{2x(Z-Z^2+2Z^3/3)}
    scalar=[sp.S.One]
    for j in range(M):
        scalar.append((2*x*(scalar[j]-(2*scalar[j-1] if j else 0)+
                                   (2*scalar[j-2] if j>1 else 0))/(j+1)).expand())
    for e in [0,1]:
        C=[]
        for j in range(M+1):
            B=sp.zeros(2,1)
            for m in range((j+1)//2,j+1):
                coef=(2*x)**m/factorial(m)*comb(m,j-m)*(-1)**j
                B+=coef*(N[m]-2*e*N[m+1])
            if e and j:
                for m in range(j//2,j):
                    B-=2*(2*x)**m/factorial(m)*comb(m,j-1-m)*(-1)**(j-1)*N[m]
            C.append(B.expand())
            lhs=sp.zeros(2,1)
            rhs=sp.zeros(2,1)
            for i in range(j+1):
                lhs+=comb(j,i)*(-1)**(j-i)*(N[i+j]-2*e*N[i+j+1])
                rhs+=scalar[i]*C[j-i]
            assert ((2*x)**j/factorial(j)*lhs-rhs).expand()==sp.zeros(2,1)
            for q in (rhs[0]+rhs[1]/2,-rhs[1]/2):
                poly=sp.Poly(q.expand(),x,domain="QQ")
                assert poly.degree()<=j
                assert all(sp.denom(k)%2 for k in poly.all_coeffs())
    print("Cubic translation and coefficient integrality checked to order",M,"in both parities")

if __name__=="__main__":
    airy()
    check_rows()
    deformations()
    test_translation()
