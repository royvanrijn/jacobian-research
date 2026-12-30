"""Symbolic controls for the integral adjugate and the ordered arc pair."""

import sympy as sp

from verify_four_braid_bands import A, B, C, I, d, equal, t

if not __debug__:
    raise SystemExit("Assertions are required.")

P = 1+t
D = P*(1+t**2)
G = sp.Matrix([[P, -1, 0], [-t, P, -1], [0, -t, P]])
h = (A*B)**3
delta = (A*C*B)**2
q = I[:, 0]
a, b = A[:2, :2], B[:2, :2]


def zero(expr):
    assert sp.cancel(expr) == 0


def power(matrix, eigenvalue):
    identity = sp.eye(matrix.rows)
    return identity + (eigenvalue-1)*(identity-matrix)/P


def jones(M, N, w):
    return t**((w+1)//2)*(t**2+d+t**-2+d*M.trace()+N.trace())/P


def clean(M):
    return M.applyfunc(sp.cancel)


def check_obstructions():
    p, j = sp.symbols("p j")
    E = A.inv()*B*C
    F = a.inv()*b*a
    W = power(A, p)*power(C, p)
    L = clean(W.inv()*E*W*B.inv())
    N = clean(power(a, p**-2)*F*power(a, p**2)*b.inv())
    zero((I-L).det())
    zero((I-L*B).det()-D/t)
    zero((I-L*B.inv()).det()-D/t**2)
    w = sp.Matrix([[t**2*(p-1)/P, 1, -(p*t+1)/P]])
    v = G.adjugate()*w.T.subs({t: 1/t, p: 1/p}, simultaneous=True)
    equal(w*L, w)
    equal((I-L).adjugate(), v*w/t)
    zero(v[1]/t-P)
    am, bm = a.subs(t, -1), b.subs(t, -1)
    Wm = sp.eye(2)+2*j*(am-sp.eye(2))
    Nm = Wm.inv()*am.inv()*bm*am*Wm*bm.inv()
    zero(Nm.trace()-2-(2*j+1)**2)
    defect = -(p-1)*(p+t)*(t-1)*(p*t+1)*(p*t**2-1)*(t**2+t+1)/(p**2*t**3*P**3)
    zero(jones(L*B.inv(), N*b.inv(), -1)-1-defect)
    zero(jones(L*B, N*b, 1)-1)
    # A second obstruction keeps the full folded pair of the trivial model.
    W = A**-3*C*B.inv()*C**3*B.inv()*A
    W2 = a**-3*a*b.inv()*a**3*b.inv()*a
    L = clean(W.inv()*E*W*B)
    N = clean(W2.inv()*F*W2*b)
    zero((I-L).det())
    zero((I-L*B).det()-D)
    zero((I-L*B.inv()).det()-D/t)
    equal(b.inv()*N*b, a*b**-2*a*b**2)
    equal((b.inv()*N*b).subs(t, -1), sp.Matrix([[-5, 4], [-4, 3]]))
    assert (L*B).trace().subs(t, 2) == sp.Rational(3503, 128)
    assert (N*b).trace().subs(t, 2) == -sp.Rational(21, 2)
    assert jones(L*B, N*b, 3).subs(t, 2) == sp.Rational(7939, 64)
    print("Both essential crossing constructions and the matching fold passed")


def check_arcs():
    y = sp.Symbol("y")  # (-t)^b with b the arbitrary integer in (6)
    x = (1-y)/P
    Y, Z = C, h*C*h.inv()
    for r, f in ((0, Z.inv()), (1, Y.inv())):
        u = 2*r
        g = B**(1-u)*A**(1-u)
        equal(g*B, A*g)
        W = power(B, y*t**u)
        L = clean(g*A**(u-1)*W*C*W.inv()*g.inv())
        R = power(B, y)*delta*h**(r-1)*A**(1-2*u)*power(A, 1/y)
        equal(L, R*f)
        N = clean(t**(3*r)*power(b, y)*a**(-2*u)*power(a, 1/y))
        equal(N, g[:2, :2]*a**(u-1)*W[:2, :2]*a*W[:2, :2].inv()*g[:2, :2].inv())
        v = L*q
        equal(v, t**(1-r)/y * sp.Matrix([0, x, 1]))
        z = clean(L.inv())*q
        F3 = sp.cancel(sp.Matrix.hstack(q, v, z).det())
        if r:
            zero(F3+x*(1-y*t**2)/(P*y**2*t))
            equal(z.subs(y, 1), I[:, 2])
        else:
            zero(F3.subs(y, -t)+t**2)
            g2 = B.inv()*A.inv()
            equal(g2*B, A*g2)
            equal(R*Y.inv(), g2*A*W*C.inv()*W.inv()*g2.inv())
        pair = (G*v)[0]
        zero(d*pair+(G[:2, :2]*N)[0, 0]-P*t**(-r))
        K = (I-L).adjugate().trace()/t**r
        zero(K-d-1-(N.trace()/t**r-t**r-t**-r)/d)
        bar = lambda f: f.subs({t: 1/t, y: 1/y}, simultaneous=True)
        rhs = K*(d+1-pair*bar(pair))-(d-1)*(2*(d+1)-bar(P)*pair-P*bar(pair))
        zero(F3*bar(F3)-rhs)
    V = sp.Matrix.hstack(I[:, 2], h*I[:, 2]/t)
    equal(V.T.subs(t, 1/t)*G*V/P, sp.Matrix([[1, d-2], [d-2, 1]]))
    E = V.T.subs(t, 1/t)*G*power(B, y)*delta*h.inv()*V/x
    equal(E, sp.Matrix([[1, t**2], [(x-(t-1)*(t**4-1))/(t**2*x), 1]]))
    # The two phase corrections fix the plane projectively.
    V = sp.Matrix.hstack(q, B*I[:, 2])
    equal(C.inv()*h*C*V, t**3*V)
    S = sp.Matrix.hstack(q, B**2*I[:, 2], sp.Matrix([1, P, 1]))
    equal(A.inv()*C.inv()*B.inv()*A**-2*B.inv()*S, -S*sp.diag(1, 1, -1)/t**2)
    print("Two symbolic twist models, Gram norms, phase corrections and projection table passed")


def check_orbit():
    c = d-1
    Y = sp.diag(-t, 1)
    Z = sp.Matrix([[1-c, -c*(t-1)], [1-1/t, c-1]])
    E = sp.diag(1, -1)
    S = sp.Matrix.hstack(I[:, 1], sp.ones(3, 1), sp.Matrix([t, t-1, -1]))
    equal(S.T.subs(t, 1/t)*G*S/P, sp.diag(1, 1, c))
    L = A*B**4*C*B**-4
    N = a*b**4*a*b**-4
    assert N.subs(t, -1) == sp.Matrix([[-11, -2], [-16, -3]])
    frame = sp.Matrix.hstack(I[:, 1], L[:, 1], L.inv()[:, 1])
    zero(frame.det()+(t-1)**2*(t**2+1)/t**6)
    F = Z*Y*Z
    zero(F[0, 0]-1+P*(1-c)**2)
    zero(F[1, 0]-(t-1)*(t**3+1)/t**2)
    assert sp.Poly(sp.cancel(t**2*F[0, 0]), t, modulus=2).is_irreducible
    zero((Z*Y.inv()*Z)[0, 0]-F[0, 0].subs(t, 1/t))
    zero((Z*Y.inv()*Z)[1, 0]-F[1, 0]/t)
    R0 = E*F*E
    D0 = sp.diag(P, 1)

    def degrees(entry):
        num, den = sp.fraction(sp.cancel(entry))

        def ends(poly):
            powers = sp.Poly(poly, t).monoms()
            return powers[0][0], powers[-1][0]

        upper, lower = ends(num)
        high, low = ends(den)
        return upper-high, lower-low

    for R, pair in ((Z, (1, -1)), (R0, (3, -2)), (Z*R0, (4, -3))):
        assert {degrees(entry) for entry in D0.inv()*R*D0} == {pair}
    R = (-t)**14*Y**-35*R0
    equal(R.T.subs(t, 1/t)*sp.diag(1, c)*R, sp.diag(1, c))
    zero(R.det()-t**-6)
    U = clean(S*sp.diag(1, R)*S.inv())
    for entry in U:
        denominator = sp.Poly(sp.fraction(entry)[1], t)
        assert denominator.is_monomial and denominator.LC() == 1
    equal(U*B, B*U)
    equal(U.subs(t, 1), I)
    equal(U.subs(t, -1), I)
    print("Trace -14 frame, word test, span-four sign and integral isometry passed")


if __name__ == "__main__":
    check_obstructions()
    check_arcs()
    check_orbit()
