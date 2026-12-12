"""Independent finite checks for elliptic_vertical_edge.tex. Python 3 and SymPy.
Exact arithmetic only. Run with assertions enabled.
The argument for all k is in the paper. These tests are regression checks.
"""
from functools import lru_cache
from math import comb, factorial
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions for the checks")
X,Y,H,S = sp.symbols("X Y H S")
R = sp.Rational
half = R(1,2)
x0 = -half
top = half-X
def test_shapes(A,c,N=10,L=4):
    # Work in X, Y directly, retaining both sloped fluxes as polynomials.
    q = A*Y**2-X**3+3*c*X
    g = q.subs(Y,top).expand()
    b = q.subs({X:x0,Y:0})
    assert b == R(1,8)-3*c/2
    assert g.subs(X,x0)==b+A and g.subs(X,half)==-b
    u=2*H/A
    def DX(P): return (H*sp.diff(P,X)+3*(c-X**2)*P).expand()
    def DY(P): return (H*sp.diff(P,Y)+2*A*Y*P).expand()
    # Check the two vector identities from the differential system.
    assert (q-DX(X/3)-DY(Y/2)-2*c*X+5*H/6).expand()==0
    assert (X*q-DX((X**2-2*c)/3)-DY(X*Y/2)-2*c**2+7*H*X/6).expand()==0
    assert -(X/3).subs(X,x0)==R(1,6)
    assert -((X**2-2*c)/3).subs(X,x0)==(2*c-R(1,4))/3
    assert (q.subs(X,x0)-DY(Y/2)-b+H/2).expand()==0
    # Polynomial integrals on T by t=1/2-X, |Y|<=t. No Stokes in this part.
    @lru_cache(None)
    def mon(i,j):
        if j%2:return sp.S.Zero
        return sum(2*half**(i-a)*(-1)**a*comb(i,a)*R(1,(j+1)*(a+j+2))
                   for a in range(i+1))
    @lru_cache(None)
    def taylor(i,j,n):
        return sum(co*mon(i+d,j+e) for (d,e),co in qpow[n])/factorial(n)
    @lru_cache(None)
    def slope(i,n):
        return sum(co*R(1,2**(d+i)*(d+i+1)) for (d,),co in gpow[n]
                   if (d+i)%2==0)/factorial(n)
    @lru_cache(None)
    def vertical(n):
        return sum(comb(n,j)*A**j*b**(n-j)*R(2,2*j+1) for j in range(n+1))/factorial(n)
    qpow=[(sp.Poly(q,X,Y)**j).terms() for j in range(N+L+4)]
    gpow=[(sp.Poly(g,X)**j).terms() for j in range(N+L+4)]
    def divide(marker):
        # Direct Y and X Stokes divisions, independent of the Hermite formula.
        C=sp.expand(marker)
        V=sp.S.Zero
        while sp.degree(C,Y)>0:
            deg=sp.degree(C,Y)
            v=sp.Poly(C,Y).LC()*Y**(deg-1)/(2*A)
            C=(C-DY(v)).expand()
            V+=v
        Q=C
        U=sp.S.Zero
        while sp.degree(C,X)>1:
            deg=sp.degree(C,X)
            v=-sp.Poly(C,X).LC()*X**(deg-2)/3
            C=(C-DX(v)).expand()
            U+=v
        a=C.coeff(X,0)
        b1=C.coeff(X,1)
        # normal times arclength is (1,+1) and (1,-1) in the X parameter
        flux=(2*U+V.subs(Y,top)-V.subs(Y,-top)).expand()
        assert (marker-C-DX(U)-DY(V)).expand()==0
        return a,b1,U,Q,flux
    def check_series(marker,a,b1,U,flux):
        # Check each Laurent coefficient through z^L, including all negative powers.
        terms = sp.Poly(marker,X,Y).terms()
        bound=N+1
        series={n:sp.S.Zero for n in range(-bound,L+1)}
        for (i,j),d in terms:
            for n in range(L+1):series[n]+=d*taylor(i,j,n)
        for coeff,fn in [(a,lambda n:taylor(0,0,n)),(b1,lambda n:taylor(1,0,n)),
                         (-H*U.subs(X,x0),vertical)]:
            for (p,),d in sp.Poly(coeff,H).terms():
                for n in range(L+p+1):series[n-p]-=d*fn(n)
        for (i,p),d in sp.Poly(H*flux,X,H).terms():
            for n in range(L+p+1):series[n-p]-=d*slope(i,n)
        assert not any(series.values()),[(n,y) for n,y in series.items() if y]
    W=[]
    for k in range(N+1):
        marker = (1-2*X-2*Y)**k
        a,b1,U,Q,flux=divide(marker)
        Qk=sum(comb(k,2*j)*sp.factorial2(2*j-1)*(-u)**j*S**(k-2*j)
               for j in range(k//2+1))
        assert (Qk.subs(S,1-2*X)-Q).expand()==0
        P=(-R(3,4)*U).subs(X,(1-S)/2)
        assert (Qk-a-b1*(1-S)/2-(S**2-2*S+1-4*c)*P-4*A*u*sp.diff(P,S)/3).expand()==0
        assert (-H*U.subs(X,x0)-4*H*P.subs(S,2)/3).expand()==0
        assert sp.gcd(sp.gcd(sp.Poly(a,H),sp.Poly(b1,H)),sp.Poly(P.subs(S,2),H)).degree()==0
        val0=sum(d*taylor(i,j,0) for (i,j),d in sp.Poly(marker,X,Y).terms())
        assert val0 == R(2*4**k,(k+1)*(k+2))
        check_series(marker,a,b1,U,flux)
        W.append(sp.Matrix([a,b1]))
        if A==c==1 and k>=2:
            j=k-2
            t=H/3
            old=2*W[j+1]+(3-6*(2*j+1)*t)*W[j]
            if j: old+=4*j*t*W[j-1]
            if j>=2:old-=36*j*(j-1)*t**2*W[j-2]
            assert (W[k]-old).expand()==sp.zeros(2,1)
    # Check the full flux formula for the interior derivatives as well.
    for i in [0,1]:
        C=q*X**i
        check_series(C,*divide(C)[:3],divide(C)[4])
    print(f"A={A}, c={c}: exact Stokes, direct Laurent coefficients through z^{L}, "
          f"zero-scale integral, 3-coordinate gcd and system verified for k=0..{N}")

def test_exception():
    # A genuine failure of the two-coordinate test in the enlarged family.
    y=4+2*sp.sqrt(6)
    A=9*y/(2*(10-y))
    h=3*y/8
    u=2*h/A
    P=S**2+2*S+y-3
    Q=S**4-6*u*S**2+3*u**2
    L=(S**2-2*S-3)*P+8*h*sp.diff(P,S)/3
    assert (Q-L).expand().simplify()==0
    assert P.subs(S,2)==5+y
    assert A.is_positive and h.is_positive
    print("A genuine double zero at k=4 for c=1, A =",sp.simplify(A),
          "and h =",sp.simplify(h),".  P(2) =",sp.simplify(P.subs(S,2)))

if __name__=="__main__":
    for A,c in [(sp.S.One,sp.S.One),(sp.Integer(3),R(1,2)),(R(2,3),R(5,3))]:
        test_shapes(A,c)
    test_exception()
    print("All checks passed.")
