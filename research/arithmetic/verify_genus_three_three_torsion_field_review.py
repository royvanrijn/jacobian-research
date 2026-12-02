"""Separate internal review implementation of the fixed HG1 3-torsion field.

Run from the canonical repository root with SageMath 10.9:
    sage -python research/arithmetic/verify_genus_three_three_torsion_field_review.py

Developed before reading the main field calculation/checker. It imports neither
that checker nor its outputs. Exact tower coordinates, Galois actions, subgroup
closures, fixed spaces and finite-field examples are derived here. This remains
internal AI review in the same Sage environment, not external independent review
or formal verification. All constants are in source; it writes no files.
"""
from collections import Counter, deque
from sage.all import (QQ, GF, PolynomialRing, QuadraticField, EllipticCurve,
                      matrix, block_diagonal_matrix, identity_matrix,
                      prime_range)

k = QuadraticField(-3, "s")
s = k.gen()
zeta = (s-1)/2
R = PolynomialRing(k, "t")
L1 = k.extension(R.gen()**3-2, "u")
u = L1.gen()
T = PolynomialRing(L1, "t")
L = L1.extension(T.gen()**3-5, "v")
v = L.gen()
u, s, zeta = L(u), L(s), L(zeta)
assert L.absolute_degree() == 18
hs = [QQ(3)/2, -QQ(3)/4, -QQ(7)/6]
thetas = [3*u*u, QQ(3)/2*v, (u*v)**2/3]
curves, bases = [], []
for i, (h, theta) in enumerate(zip(hs, thetas)):
    b = h+1
    assert theta**3 == 2*(27*b-4*h**3)
    E = EllipticCurve(L, [0,h*h,0,2*h*b,b*b])
    P = E(0, -b)
    Q = E(-6*b/(theta+2*h), s*b*theta/(theta+2*h))
    assert 3*P == 3*Q == E(0) and Q[0] != 0
    assert -6*b/Q[0]-2*h == theta
    if i in (0, 2):
        Q = -Q
    nine = [a*P+b*Q for a in range(3) for b in range(3)]
    assert len({tuple(point) for point in nine}) == 9
    curves.append(E)
    bases.append((P, Q))


def automorphism(element, a, b, eps):
    """tau_(a,b) c^((1-eps)/2) in the explicit tower basis."""
    ans = L(0)
    ui, vi = zeta**a*u, zeta**b*v
    for j, cj in enumerate(L(element).list()):
        for i, dij in enumerate(L1(cj).list()):
            bs = k(dij).list()
            bc = L(bs[0] if bs else 0)
            if len(bs) > 1:
                bc += eps*bs[1]*s
            ans += bc*ui**i*vi**j
    return ans


def forms(a, b):
    return [a % 3, b % 3, (a+b) % 3]


group = [(a,b,eps) for a in range(3) for b in range(3) for eps in (1,-1)]
unit = (0,0,1)


def mul(g, h):
    a,b,e = g
    aa,bb,ee = h
    return ((a+e*aa) % 3, (b+e*bb) % 3, e*ee)


F3 = GF(3)
matrices = {}
for g in group:
    a,b,eps = g
    blocks = []
    for E, (P,Q), f in zip(curves, bases, forms(a,b)):
        image = E([automorphism(c,a,b,eps) for c in Q])
        assert image == eps*Q+eps*f*P
        assert E([automorphism(c,a,b,eps) for c in P]) == P
        blocks.append(matrix(F3, [[1,eps*f],[0,eps]]))
    matrices[g] = block_diagonal_matrix(blocks)
assert len({tuple(M.list()) for M in matrices.values()}) == 18
for g in group:
    for h in group:
        assert matrices[mul(g,h)] == matrices[g]*matrices[h]
print("Degree 18 tower and all explicit elliptic torsion basis actions verified")

I = identity_matrix(F3, 6)
element_dims = Counter(int(6-(M-I).rank()) for M in matrices.values())
assert element_dims == {3:11, 4:6, 6:1}
print("Element fixed-space counts:", dict(element_dims))


def closure(gens):
    found = {unit}
    queue = deque([unit])
    while queue:
        g = queue.popleft()
        for h in gens:
            z = mul(g,h)
            if z not in found:
                found.add(z)
                queue.append(z)
    return frozenset(found)


subgroups = {frozenset([unit])}
queue = deque(subgroups)
while queue:
    H = queue.popleft()
    for g in group:
        if g not in H:
            HH = closure(list(H)+[g])
            if HH not in subgroups:
                subgroups.add(HH)
                queue.append(HH)
assert len(subgroups) == 28
subgroups = sorted(subgroups, key=lambda H:(len(H),sorted(H)))
records = []
directions = [(1,0),(0,1),(1,1),(1,2)]
for n,H in enumerate(subgroups):
    fixed_matrix = matrix(F3, [row for g in H for row in (matrices[g]-I).rows()])
    d = 6-fixed_matrix.rank()
    assert d in (3,4,6)
    if d == 4:
        assert len(H) == 3
    if d == 6:
        assert H == frozenset([unit])
    if len(H)==1:
        label="L=Q(zeta,u,v)"
        field_generators=[zeta,u,v]
    elif len(H)==18:
        label="Q"
        field_generators=[L(1)]
    elif len(H)==9:
        label="k=Q(zeta)"
        field_generators=[zeta]
    elif len(H)==2:
        a,b,eps=next(g for g in H if g!=unit)
        label=f"Q(zeta^{(-a)%3}u,zeta^{(-b)%3}v)"
        field_generators=[zeta**(-a)*u,zeta**(-b)*v]
    else:
        r,ss=next((r,ss) for r,ss in directions
                  if all((r*a+ss*b)%3==0 for a,b,eps in H if eps==1))
        if len(H)==3:
            label=f"k(cuberoot({2**r*5**ss}))"
            field_generators=[zeta,u**r*v**ss]
        else:
            a,b,eps=next(g for g in H if g[2]==-1)
            j=(-(r*a+ss*b))%3
            label=f"Q(zeta^{j}u^{r}v^{ss})"
            field_generators=[zeta**j*u**r*v**ss]
    stabilizer=frozenset(g for g in group if all(
        automorphism(elt,*g)==elt for elt in field_generators))
    assert stabilizer == H
    records.append({"id":n, "field":label, "subgroup_order":len(H),
                    "field_degree":18//len(H), "torsion_dimension":int(d),
                    "elements":sorted(H)})
summary = Counter((r["field_degree"],r["torsion_dimension"]) for r in records)
assert summary == {(18,6):1,(9,3):9,(6,4):3,(6,3):1,(3,3):12,(2,3):1,(1,3):1}
covers=[]
for i,H in enumerate(subgroups):
    for j,K in enumerate(subgroups):
        if H < K and not any(H < HH < K for HH in subgroups):
            covers.append([i,j])
assert len(covers) == 78
print("All 28 intermediate fields, (degree,dimension) multiplicities:", dict(summary))
print("Explicit generator stabilizers identify all 28 fields; all 78 lattice covers verified")

# The generalized dihedral group has only one nontrivial quadratic character:
# all order-three translations are killed and complex conjugation maps to -1.
# An independent quadratic character supplies an element acting by -I; the
# cyclotomic character gives the following full-rank fixed-space constraints.
twist_constraints=matrix(F3, [row for g in group
    for row in (g[2]*matrices[g]-I).rows()])
assert twist_constraints.rank() == 6 and (-I-I).rank() == 6
print("Every nontrivial rational quadratic twist has zero rational 3-torsion")

# Explicit direct finite-field controls for all three dimensions.
examples={}
for p in prime_range(7,2000):
    if p % 3 == 2:
        pred=3
    else:
        zeros=sum(pow(n,(p-1)//3,p)==1 for n in (2,5,10))
        pred=3+zeros
    if pred in examples:
        continue
    actual=0
    for h in hs:
        h=GF(p)(h)
        E=EllipticCurve(GF(p),[0,h*h,0,2*h*(h+1),(h+1)**2])
        count=sum(3*P==E(0) for P in E.points())
        assert count in (3,9)
        actual += 1 if count==3 else 2
    assert actual==pred
    examples[pred]=int(p)
    if len(examples)==3:
        break
assert set(examples)=={3,4,6}
print("Direct finite-field examples by dimension:", examples)
print("PASS: internal independent derivation of field, representation, lattice and densities")
