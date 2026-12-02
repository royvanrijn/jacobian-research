"""Exact local-model and graph certificates; SageMath 10.9.

Run from the canonical repository root:
    sage -python research/arithmetic/verify_genus_three_local_component_obstructions.py

The semistable-model, Neron-group and global-injection arguments are in
GENUS_THREE_LOCAL_COMPONENT_OBSTRUCTIONS.md. Computation does not replace
those arguments or establish global three-torsion from local torsion.
"""
from hashlib import sha256
from pathlib import Path
from sage.all import (QQ, ZZ, GF, PolynomialRing, HyperellipticCurve, matrix,
                      diagonal_matrix, ones_matrix, prod, gcd)

SOURCES = {
    "dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf":
        "f46f20a4adf8215c566252779a3b4b9028890df36013c7b747fcec2c0313f3a5",
    "bosch-lutkebohmert-raynaud-neron-models-jacobian-excerpt.pdf":
        "e8eb81456de5f9d4ff5ff88e8823c65b617e51ebe5ed4ae509521c313bdde728",
}
for name, digest in SOURCES.items():
    assert sha256((Path(__file__).parent/"sources"/name).read_bytes()).hexdigest() == digest

R = PolynomialRing(QQ, "x")
x = R.gen()
lengths = [3, 6, 9, 12]
factors = [(x-i)**2-5**n for i, n in enumerate(lengths)]
F = prod(factors)
P = prod(x-i for i in range(4))
assert F.degree() == 8 and F.is_monic() and F.is_squarefree()
assert F.change_ring(GF(5)) == P.change_ring(GF(5))**2
assert P.change_ring(GF(5)).is_squarefree()
for i, n in enumerate(lengths):
    hi = prod(factors[j] for j in range(4) if j != i)
    ai = prod(i-j for j in range(4) if j != i)
    assert factors[i] == (x-i)**2-5**n
    assert hi(i) % 5 == ai*ai % 5 != 0
    assert hi.change_ring(GF(5)) == (P//(x-i)).change_ring(GF(5))**2
    # These are precisely the unit-square conditions for Hensel's lemma
    # in Z_5[[x-i]]. The actual formal coordinate change is written proof.
    assert 2*ai % 5
assert F.leading_coefficient() == 1  # two smooth rational points at infinity
print("Stable double cover: squarefree generic fibre; two rational components and 4 split nodes")
print("Completed node equations: uv=-5^n for n=3,6,9,12; thicknesses certified by unit-square controls")

M = diagonal_matrix(ZZ, lengths[:3])+lengths[3]*ones_matrix(ZZ, 3)
assert M == matrix(ZZ, [[15, 12, 12], [12, 18, 12], [12, 12, 21]])
D = diagonal_matrix(ZZ, [3, 3, 150])
left = matrix(ZZ, [[1, 0, 0], [-22, -10, 1], [528, 239, -24]])
right = matrix(ZZ, [[-3, 44, 92], [-2, 10, 21], [6, -65, -136]])
assert abs(left.det()) == abs(right.det()) == 1
assert left*M*right == D
determinant = sum(prod(lengths[j] for j in range(4) if j != i)
                  for i in range(4))
assert determinant == M.det() == 1350
assert ZZ(determinant).valuation(3) == 3
assert M.change_ring(GF(3)).rank() == 0
assert [ZZ(d).valuation(3) for d in D.diagonal()] == [1, 1, 1]
print("Weighted cycle pairing SNF: diag(3,3,150), determinant 1350, 3-primary (C3)^3")

# Independent presentation using the fully resolved, unit-length graph.
# Each of the four stable edges is subdivided into n_i ordinary edges.
edges = []
next_vertex = 2
for n in lengths:
    path = [0]+list(range(next_vertex, next_vertex+n-1))+[1]
    next_vertex += n-1
    edges.extend(zip(path, path[1:]))
assert next_vertex == 28 and len(edges) == 30
laplacian = matrix(ZZ, next_vertex)
for a, b in edges:
    laplacian[a, a] += 1
    laplacian[b, b] += 1
    laplacian[a, b] -= 1
    laplacian[b, a] -= 1
reduced = laplacian.matrix_from_rows_and_columns(list(range(27)), list(range(27)))
smith = reduced.smith_form()[0].diagonal()
assert sorted(smith) == [1]*24+[3, 3, 150]
assert len(edges)-next_vertex+1 == 3
print("Resolved graph: 28 rational components, 30 nodes, Betti rank 3; Laplacian gives same SNF")

# The identity component has split torus reduction of rank three. The
# reduction group has order 4^3; its multiplication-by-3 map is bijective.
k5 = GF(5)
assert {a**3 for a in k5 if a} == {a for a in k5 if a}
assert gcd(3, 4**3) == 1
print("Identity reduction (F5*)^3 has order 64, so [3] is bijective there and on J0(Q5)")
print("Written lifting lemma yields J(Q5)[3^infinity] = J(Q5)[3] = (C3)^3")

# The sharp split-banana necessary condition is an exact symbolic matrix
# fact. Check every residue vector over F_3, not just a finite range of
# positive integer examples.
for a in range(3):
    for b in range(3):
        for c in range(3):
            for d in range(3):
                pairing = diagonal_matrix(GF(3), [a, b, c])+d*ones_matrix(GF(3), 3)
                assert (pairing.rank() == 0) == (a == b == c == d == 0)
assert (diagonal_matrix(GF(3), [0, 0, 0])+ones_matrix(GF(3), 3)).rank() == 1
print("All 81 length residue classes: local 3-rank 3 iff every thickness is divisible by 3")

# Local 3-torsion does not imply a global rational 3-torsion class.
p = 13
fp = F.change_ring(GF(p))
assert fp.degree() == 8 and fp.is_squarefree()
C = HyperellipticCurve(fp)
expected = x**6-2*x**5-x**4-4*x**3-13*x*x-338*x+2197
assert R(C.frobenius_polynomial().list()) == expected
counts = []
for n in (1, 2, 3):
    field = GF(p**n, name="b")
    ff = F.change_ring(field)
    # Even degree and square leading coefficient: two points at infinity.
    counts.append(2+sum(1 if not ff(t) else (2 if ff(t).is_square() else 0)
                        for t in field))
assert counts == [12, 164, 2172]
sums = [0]+[p**n+1-counts[n-1] for n in (1, 2, 3)]
cc = [QQ(1)]
for n in (1, 2, 3):
    cc.append(-sum(cc[n-i]*sums[i] for i in range(1, n+1))/n)
reconstructed = (x**6+cc[1]*x**5+cc[2]*x**4+cc[3]*x**3
                 +p*cc[2]*x*x+p*p*cc[1]*x+p**3)
assert reconstructed == expected and expected(1) == 1840
assert ZZ(expected(1)).valuation(3) == 0
print("Good reduction at 13: direct counts (12,164,2172), #J(F13)=1840; J(Q)[3]=0")
print("PASS: semistable-model controls, component SNFs, local lifting controls, and global rejection")
