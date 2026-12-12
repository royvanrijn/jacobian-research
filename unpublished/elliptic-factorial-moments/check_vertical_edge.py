"""Exact finite checks for the elliptic triangle formulas. Python 3 and SymPy.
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


def test_resonant_system():
    c, w = sp.symbols("c w")
    d = 3*c-R(1,4)
    phase = d-w**3+3*c*w
    slope_prim = (w/3, (w**2-2*c)/3)
    homogeneous = sp.zeros(2, 2)
    for i, primitive in enumerate(slope_prim):
        remainder = (w**i*(phase-d)-H*sp.diff(primitive,w)
                     -sp.diff(phase,w)*primitive).expand()
        assert sp.Poly(remainder,w).degree() <= 1
        for j in range(2):
            homogeneous[i,j] = remainder.coeff(w,j)
    interior = sp.Matrix([[-5*H/6,2*c],[2*c**2,-7*H/6]])
    assert homogeneous - interior == H*sp.eye(2)/2

    interior_prim = (X/3, (X**2-2*c)/3)
    flux = [sp.expand(2*primitive + X**i*top).subs(X,w+1).expand()
            for i,primitive in enumerate(interior_prim)]
    flux = [sp.rem(poly,w**2-c,w) for poly in flux]
    trace_free = sp.Matrix([[poly.coeff(w,j) for j in range(2)] for poly in flux])
    assert trace_free == sp.Matrix([[R(1,6),-R(1,3)],[R(1,6)-5*c/3,-R(1,6)]])
    assert sp.trace(trace_free) == 0
    assert phase.subs(w,-half) == -(R(1,8)-3*c/2)
    endpoint = sp.Matrix(slope_prim)
    assert endpoint.subs(w,-half) == sp.Matrix([-R(1,6),(R(1,4)-2*c)/3])
    assert endpoint.subs(w,-half)-endpoint.subs(w,-3*half) == sp.Matrix([R(1,3),-R(2,3)])
    residue = [-R(5,6),-R(7,6)]
    slope_residue = [-R(1,3),-R(2,3)]
    assert [a-b for a in residue for b in slope_residue] == [
        -R(1,2),-R(1,6),-R(5,6),-R(1,2)]
    print("A=3: exact slope twist, trace-free interior forcing and endpoint forcing verified.")

def test_widened_valuation_range():
    from itertools import product

    u, r = sp.symbols("u r")
    count = 0
    examples = [(1,R(3,8),False), (3,R(3,4),False), (1,R(5,4),False),
                (3,R(9,4),True), (R(5,3),R(17,4),True)]
    for A,c,even_only in examples:
        eta = 1-4*c
        theta = 4*A*u/3
        for a,j,k in product(range(4), repeat=3):
            degree = j+k
            if even_only and degree%2:
                continue
            coeff = sp.Poly((1+r)**j*(1-r)**k,r)
            assert coeff.nth(2*(degree//2))%2 == 1
            q = sum(coeff.nth(2*l)*sp.factorial2(2*l-1)*(-u)**l*S**(degree-2*l)
                    for l in range(degree//2+1))
            remainder = sp.Poly((2-S)**a*q,S,domain=sp.QQ[u])
            primitive = sp.S.Zero
            while remainder.degree() >= 2:
                term = remainder.LC()*S**(remainder.degree()-2)
                primitive += term
                remainder -= sp.Poly((S**2-2*S+eta)*term+theta*sp.diff(term,S),
                                     S,domain=sp.QQ[u])
            coordinates = [remainder.nth(0),remainder.nth(1),primitive.subs(S,2)]
            assert sp.gcd_list(coordinates,u,polys=True).degree() == 0
            count += 1
    print(f"{count} exact marked coefficient gcd checks in the widened valuation range passed.")

def test_power_triangles():
    """Work directly in X,Y, with H the reciprocal scale."""
    from math import prod
    w = sp.Symbol("w")
    shapes = markers = 0
    for d in range(3, 13):
        p = X-X**d/d
        for i in range(d-1):
            quotient, rest = sp.div(p*X**i, p.diff(X), X)
            assert rest == R(d-1,d)*X**((i+1)%(d-1))
            assert quotient.diff(X) == R(i+1,d)*X**i
            if i == 0:
                assert -quotient.subs(X,-half) == R(1,2*d)
        for r in range(2,d+1,2):
            for A in [sp.Integer(2), R(3,2)]:
                g = (p+A*(X-half)**r).expand()
                if d == 3:
                    assert g.diff(X).subs(X,A).expand() == 1+A*(A-1)
                else:
                    assert sp.degree(sp.rem(g,g.diff(X),X),X) >= 2
                if d%2 == 0:
                    # Match the leading half of a candidate polynomial square.
                    m = d//2
                    normalized = g/g.coeff(X,d)
                    root = X**m
                    for i in range(m-1,-1,-1):
                        root += (normalized-root**2).expand().coeff(X,m+i)*X**i/2
                    assert sp.degree((normalized-root**2).expand(),X) > 0
                shapes += 1

    # Compare transverse projection with literal elimination of monomials,
    # then take the gcd of every surviving X coordinate and vertical primitive.
    for d,r,A in [(3,2,2),(4,2,2),(4,4,2),(5,4,2),(6,6,2),(7,6,2),
                  (8,4,3),(8,8,2),(9,6,2)]:
        for a,j,k in [(0,0,0),(1,1,1),(2,3,4),(1,4,4),(2,r,2*r+1),
                      (0,0,2*d),(2,0,2*d+1),(1,r+1,r+1)]:
            N = j+k
            marker = sp.Poly((1+2*X)**a*(1-2*X+2*Y)**j*(1-2*X-2*Y)**k,Y)
            direct = [sp.S.Zero for _ in range(r)]
            for (degree,), coefficient in marker.terms():
                if degree%2:
                    continue
                while degree >= r:
                    degree -= r
                    coefficient *= -H*(degree+1)/(r*A)
                direct[degree] += coefficient
            c = sp.Poly((1+w)**j*(1-w)**k,w)
            last = 2*(N//2)
            assert c.nth(last)%2 == 1
            coords = []
            for b in range(0,r,2):
                predicted = sum(c.nth(i)*prod(range(b+1,i+1,r))*
                                (-2**r*H/(r*A))**((i-b)//r)*(1-2*X)**(N-i)
                                for i in range(b,N+1,r))
                assert (direct[b]-2**b*(1+2*X)**a*predicted).expand() == 0
                # X^(d-1+t) = X^t + H*t*X^(t-1) - D_X(X^t).
                coeff = sp.Poly(direct[b],X,domain=sp.QQ[H]).as_dict()
                terms = [coeff.get((i,),sp.S.Zero) for i in range(a+N+d)]
                edge = sp.S.Zero
                for i in range(len(terms)-1,d-2,-1):
                    t = i-d+1
                    edge += terms[i]*(-half)**t
                    terms[t] += terms[i]
                    if t:
                        terms[t-1] += H*t*terms[i]
                coords.extend(terms[:d-1]+[edge])
            assert sp.gcd_list(coords,H,polys=True).degree() == 0
            markers += 1
    print(f"Higher powers: {shapes} slope and {markers} marked reduction/gcd cases passed.")


if __name__=="__main__":
    for A,c in [(sp.S.One,sp.S.One),(sp.Integer(3),R(1,2)),(R(2,3),R(5,3))]:
        test_shapes(A,c)
    test_exception()
    test_resonant_system()
    test_widened_valuation_range()
    test_power_triangles()
    print("All checks passed.")
