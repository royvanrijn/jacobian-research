"""LT15. Exact Frobenius checks at 79, using SageMath 10.9 (sage -python)."""
from itertools import combinations

from sage.all import GF, QQ, ZZ, PolynomialRing, matrix
from verify_long_two_branches import ROWS
from verify_long_twist_obstructions import CUBICS, ap, sf, spectrum, x
from verify_long_even_and_sextics import third_trace

p = 79
Fp = GF(p)
Fp2 = GF(p**2, 'w')
R = PolynomialRing(Fp, 'x')
z = PolynomialRing(Fp2, 'z').gen()


def coefficients(F, g):
    """Characteristic polynomial of the single-step matrix before Frobenius twists."""
    assert F.degree() in (2*g+1, 2*g+2) and F.is_squarefree()
    H = F**((p-1)//2)
    return matrix(F.base_ring(), g, lambda i, j: H[p*(j+1)-(i+1)]).charpoly()


def new_factor(F, g):
    """Full Frobenius polynomial, using an integral-at-p lift for point counts."""
    assert F.degree() == 2*g+2 and F.denominator() % p
    data = spectrum(F, p)
    assert data is not None
    a, b = data
    if g == 2:
        P = x**4-a*x**3+b*x**2-p*a*x+p**2
    else:
        assert g == 3
        t = third_trace(R(F), p)
        c = ZZ(QQ(t-a**3+3*a*b)/3)
        P = x**6-a*x**5+b*x**4-c*x**3+p*b*x**2-p*p*a*x+p**3
    assert R(P) == R(coefficients(R(F), g))*R.gen()**g
    assert P[g] % p and P % (x**2+p)
    return tuple(ZZ(P[j]) for j in range(2*g-1, g-1, -1))


def pair_norms(h, A, B, r):
    # z = a/(x-r). Use the integral product alpha*s even when 79 divides alpha.
    alpha = Fp2(A[2])
    q = z**2-alpha
    n = r*z**2+Fp2(A[1])+alpha*r
    assert n.gcd(q) == 1 and alpha*n**2+Fp2(A[1])*n*q+Fp2(A[0])*q**2 == z**2*(n-r*q)**2

    def pull(F):
        d = F.degree()
        return sum(Fp2(F[j])*n**j*q**(d-j) for j in range(d+1))

    H, G = pull(h), pull(B)
    assert H.degree() == 10 and G.degree() == 4 and (H*G).is_squarefree()
    roots = G.roots(multiplicities=False)
    assert len(roots) == 4
    norms = []
    for u, v in combinations(roots, 2):
        F = H*(z-u)*(z-v)
        # Constant coefficient is minus the determinant. Norm removes the sign.
        d = coefficients(F, 5)[0]
        assert d and d.norm() == d**(p+1)
        norms.append(int(d.norm()))
    return sorted(norms)


def main():
    assert CUBICS[0](x-120) == x*(x-120)*(x+8)
    assert R(CUBICS[0]).is_squarefree() and ap(p) == 0
    assert len(ROWS) == 3
    for i, (h, r, A) in enumerate(ROWS):
        B = 315*x*x-10*x+175 if i == 0 else 119*x*x+3850
        t, a, b = [(3, 70, 230), (25, 210, 735), (25, 420, 735)][i]
        t, a, b = (QQ(v)/(17 if i == 0 else 11) for v in (t, a, b))
        assert A(t) == a*a and B(t) == b*b and h(t) and Fp(a*b*(t-r))
        assert sf(B.discriminant()) == (-551 if i == 0 else -374)
        s, = (A//(x-r)).roots(multiplicities=False)
        assert sf(B(r)*B(s)) == [30, 33, 89][i]
        f, rem = (h*A).quo_rem((x-r)**2)
        assert not rem and (f*B*(x-r)).is_squarefree()
        u = 6 if i == 0 else 11
        v = -B[1]/B[2]-u
        assert Fp(u-v) and R(B) == R(B[2]*(x-u)*(x-v))
        # Lift the chosen residue of u only for the reduction at this split prime.
        C = (x-r)*(x-u)/((t-r)*(t-u))
        assert C(t) == 1 and Fp((t-r)*(t-u))
        S, rem = (h*C).quo_rem((x-r)**2)
        O = f*C
        assert not rem and R(O).degree() == (7 if i == 2 else 8)
        pair = new_factor(S, 2), new_factor(O, 3)
        assert pair == [((-8, 62), (-8, 109, -752)), ((-6, -2), (6, 77, 436)),
                        ((-2, 142), (0, 61, 192))][i]

        # Remove the known copies of E on the original four characters mod p.
        old = []
        for F, m in zip((h, f, h*B, f*B), (2, 1, int(i != 0), int(i == 0)), strict=True):
            L = coefficients(R(F), F.degree()//2-1)
            assert L.valuation() == m
            old.append(int(L[m]))
        assert old == [[1, 16, 60, 30], [1, 71, 32, 4], [1, 6, 32, 16]][i]
        norms = pair_norms(h, A, B, r)
        assert norms == [[38, 52, 71, 71, 71, 71], [9, 31, 32, 32, 32, 32],
                         [2, 13, 13, 45, 45, 76]][i]
        print('Row', i+1, 'new', pair, 'old', old, 'pair norms', norms, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
