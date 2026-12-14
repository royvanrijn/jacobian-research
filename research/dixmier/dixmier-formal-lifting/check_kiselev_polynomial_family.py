"""Exact Laurent–Ore calculation for the polynomial family in K1–K3.

Python 3.12, standard library. The formulas and all inputs are below.
Use X=x, Y=2-3xq, V=3x^2 p+(2-6xq)z, H=h. Each key (i,j,k,l)
represents x^i Y^j V^k h^l, with coefficients on the left of V.
"""
from fractions import Fraction as F
from math import comb


class Poly(dict):
    def __add__(self, other):
        out = Poly(self)
        for key, coeff in as_poly(other).items():
            out[key] = out.get(key, 0) + coeff
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = Poly()
        for (i, j, k, l), c in self.items():
            for (u, w, a, b), d in as_poly(other).items():
                factor = c*d
                for r in range(k+1):
                    if not factor:
                        break
                    key = (i+u+r, j+w, k+a-r, l+b+r)
                    value = out.get(key, 0) + comb(k, r)*factor
                    if value:
                        out[key] = value
                    elif key in out:
                        del out[key]
                    # [V,x^u Y^w] = 3h(u-w)x^(u+1)Y^w.
                    factor *= 3*(u+r-w)
        return out

    def __rmul__(self, other):
        return as_poly(other)*self

    def __pow__(self, n):
        if n < 0:
            ((i, j, k, l), c), = self.items()
            assert c == 1 and k == l == 0
            return term(i*n, j*n)
        out = term()
        for _ in range(n):
            out = out*self
        return out


def term(i=0, j=0, k=0, l=0):
    return Poly({(i, j, k, l): F(1)})


def as_poly(c):
    return c if isinstance(c, Poly) else (Poly({(0, 0, 0, 0): F(c)}) if c else Poly())


x, y, V, h = term(1), term(j=1), term(k=1), term(l=1)
r = x*y
q = F(1, 3)*x**-1*(2-y)


def bracket(U, W):
    return U*W-W*U


def d0(U):
    """Commutator with D0 by the Leibniz rule, including the power of h."""
    dx = h*(3-y)*F(1, 2)
    dy = h*(2-y)*(1-y)*x**-1*F(1, 2)
    dv = F(9, 2)*h*q*V
    powers = [Poly()]
    for k in range(max((m[2] for m in U), default=0)):
        powers.append(powers[-1]*V+V**k*dv)
    out = Poly()
    for (i, j, k, l), c in U.items():
        out += c*(i*dx*term(i-1, j, k, l) + j*dy*term(i, j-1, k, l)
                  + term(i, j, 0, l)*powers[k])
    return out


def polynomial_form(U):
    """Substitute Y=2-3xq. Keys now use q in the second slot."""
    out = Poly()
    for (i, j, k, l), c in U.items():
        assert min(j, k, l) >= 0
        for a in range(j+1):
            value = c*comb(j, a)*2**(j-a)*(-3)**a
            key = i+a, a, k, l
            out[key] = out.get(key, 0) + value
    out = Poly({key: value for key, value in out.items() if value})
    assert all(min(key) >= 0 for key in out)
    return out


def operators():
    # Kiselev, sections 1–3. The lower-order h terms are explicit.
    b = 1-F(15, 4)*y**2+F(9, 8)*y**3-F(99, 32)*y**2*(y-2)**2
    I = sum(c*term(j=j+1)*F(1, j+1) for (i, j, k, l), c in b.items())
    K = b-F(1, 3)*r**2*V
    H = K-F(1, 2)*h*r**3*y**-1
    Z = y**-1*(H**2-1)
    A = Z**2+24*K
    B = Z*A+12*H*Z+216*y
    S = r**-2*(A-24)
    T = F(1, 5184)*r**-1*B
    f = 9*y-F(5, 2)*r*x**-1*(2-y)*(1-y)
    P = F(1, 5)*r**-4*(-F(1, 3)*r**2*f*V+9*y*b-15*I-Z
                         -4*r**3*S*T+144*r*T+4*h*r**3)
    return S, T, P


def check():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    S, T, P = operators()

    def d(U):
        return d0(U)+bracket(P, U)

    assert bracket(V, x) == 3*h*x**2 and bracket(V, y) == -3*h*r
    assert bracket(r, S) == bracket(r, T) == Poly()
    assert bracket(S, T) == h
    assert d(r) == h and d(S) == d(T) == Poly()
    expected = {"r": (2, 3, 0, 0), "T": (363, 45, 6, 6),
                "D-D0": (1225, 68, 10, 10), "S": (112, 26, 4, 4)}
    for label, U in (("r", r), ("T", T), ("D-D0", P), ("S", S)):
        form = polynomial_form(U)
        bound = max(i+j+3*k for i, j, k, l in form)
        order = max(k for i, j, k, l in form if l == 0)
        assert (len(form), bound, order, max(m[3] for m in form)) == expected[label]
        print(label, "terms in x,q,V,h", len(form), "spatial bound", bound,
              "classical V degree", order, "max h in coefficients", max(m[3] for m in form))

    # Perturb one bracket, add a spurious pole, and check noncommutative order.
    assert bracket(S, T+r*T) != h
    assert d(T)+bracket(x, T) != Poly()
    assert (V*y)**2 != V**2*y**2
    try:
        polynomial_form(P+x**-1)
    except AssertionError:
        pass
    else:
        raise AssertionError("Spurious pole was missed")


if __name__ == "__main__":
    check()
