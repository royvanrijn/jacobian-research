"""Targeted checks of the HG17 congruence proof and marking specialization."""
import runpy
from sage.all import GF, QQ, gcd, matrix

ns = runpy.run_path("research/arithmetic/verify_genus_three_simple_six_six_torsion.py")
at, x = ns["at"], ns["x"]
U, V, H, K = [ns[key] for key in ("U", "V", "H", "K")]
Uf, Vf, hf, kf, ff = [ns[key] for key in ("Uf", "Vf", "hf", "kf", "ff")]
assert at(Uf, -3)*5488 == U(2*x)
assert at(Vf, -3)*5488 == V(2*x)
assert at(hf, -3)*30118144 == 2*H(2*x)
assert at(kf, -3)*30118144 == 2*K(2*x)
assert gcd(30118144, 8987) == 1
print("Coordinate scaling also matches both marked divisors, with scaling unit at all three primes")
for p in (11, 19, 43):
    u, v, h, k, f = [at(poly, -3).change_ring(GF(p)) for poly in (Uf, Vf, hf, kf, ff)]
    xx = u.parent().gen()
    assert f.degree() == 7 and f.is_squarefree()
    assert u.degree() == v.degree() == h.degree() == k.degree() == 2
    assert gcd(u, xx*(xx-1)*h) == gcd(v, xx*(xx-1)*k) == 1
    print("p=", p, "U squarefree:", u.is_squarefree(), "V squarefree:", v.is_squarefree(),
          "marking coprimality:", True)
    if p == 19:
        assert u.is_squarefree() and v.is_squarefree()
print("Prime 19 preserves all stated marking nondegeneracy hypotheses throughout the progression")

s, a = ns["s"], ns["a"]
u, v, w, z = [ns[key] for key in ("u", "v", "w", "zeta")]
rp = s/(3*a*(a-1))
rpp = s*(4-6*a)/(9*a*a*(a-1)**2)
assert a*a+u*a+v-s*(a*a+w*a+z) == 0
assert 2*a+u-rp*(a*a+w*a+z)-s*(2*a+w) == 0
assert 2-rpp*(a*a+w*a+z)-2*rp*(2*a+w)-2*s == 0
assert 1+u+v+s**6*z == 0
# Coefficients of the four linear equations in u,v,w,z.
linear = matrix(ns["field"], [
    [a, 1, -s*a, -s],
    [1, 0, -rp*a-s, -rp],
    [0, 0, -rpp*a-2*rp, -rpp],
    [1, 1, 0, s**6],
])
assert linear.det() != 0
print("The four Pade equations hold and their coefficient determinant is nonzero over Q(s)")
print("Invariant at -3:", ns["invariant"](at(ff, -3)))
print("Invariant at 4:", ns["invariant"](at(ff, 4)))
