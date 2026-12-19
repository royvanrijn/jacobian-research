# The position of the dyadic class in the quadratic class group

[Paper, §§11–12](../../unpublished/hecke-blocks/main.tex) · [PDF](../../unpublished/hecke-blocks/hecke-blocks.pdf) · [Field and theta certificate](hecke-slice-profiles/replay/check_index_two_14351.py) · [Stored table comparison](hecke-slice-profiles/replay/check_index_two_tables.py)

Write \(P\) for the 2-primary part of the imaginary quadratic class
group and \(c\) for the projection of the class of a prime above 2.
In the weight-two cubic setting let \(C\) denote the algebra generated
by good odd traces and \(A=C[T_2]\) the full ordinary block over
\(k=\mathbb F_2\). The dihedral quotient contributes \(|P|\) to
\(C\) and \(2|P|\) to \(A\). The position of \(c\) matters for
everything beyond these contributions.

## Arbitrary complementary factors

**Theorem (Arbitrary complementary factors).**

Take a cubic field of
negative odd squarefree discriminant \(-N\) split at 2, of odd class
number and with a norm \(-1\) fundamental unit having residues
\(1,7,1\) in the chosen order. Suppose \(P=\langle c\rangle\times Q\)
with \(m=|c|\ge4\). Require a subset of the level primes whose
quadratic classes multiply to \(c^{m/2}\) and at an odd number of
whose ramified cubic places the unit is nonsquare. The group \(Q\)
may have any cyclic elementary divisors \(n_i\). Then
\[
  \dim C=|P|+8|Q|,\qquad \dim A=2|P|+8|Q|,\qquad t(A)=3 .
\]
The finite linear system of [§10](HECKE_TWO_CYCLIC_FACTORS.md)
extends by one prescribed trace per complementary generator and
determines both presentations. The [refined finite-flat ordinary
comparison](HECKE_DEFORMATION_COMPARISON.md) is an integral
isomorphism for this family, including the two-factor case.

The proof is in Theorem 11.1. In the notation of §10 the kernel
\(J\) in \(C\) is stable under \(T_2\). Its cube vanishes. Its two
layers have bases \(h,j\) and \(hj,j^2\) over
\(L=k[X,Y_i]/(X^2,Y_i^{n_i})\). Here \(X=1+1/\operatorname{tr}(FR)\),
and \(1+Y_i\) is the trace at an inert cubic prime giving the
chosen generator of the corresponding cyclic factor of \(Q\).
Thus the coefficient algebra for the layers has length \(2|Q|\).

The proof uses the upper bound also on deep finite quotients of
the refined deformation ring modulo 2. Products of level involutions
aligned with a basis of \(P[2]\) act freely on \(A\) and on the
dihedral quotient separately. Splitting over their group algebra
gives freeness of \(J\). The first sign shift identifies the two
layers. For each of the remaining factors of order at least four,
pass to invariants and test freeness for the half-power of its
squared trace parameter. Reducing modulo the other parameters gives
full Jordan blocks. Lifting a basis and comparing dimensions extends
freeness one variable at a time. The type bound forces rank two.
This proves equality in the deformation bound. The proof does not
assume that freeness passes to arbitrary ideals.

## Index two in a cyclic group

**Theorem (Three possible lengths).**
Keep the negative odd squarefree discriminant, splitting of 2 and
odd cubic class number. Suppose \(P=C_m,\ m\ge8,\ |c|=m/2\),
and a norm \(-1\) fundamental unit has residues \(1,7,1\) or
\(5,7,5\). Require a level prime with nontrivial ramified class
and nonsquare residue of this unit at the ramified cubic place.
For a good odd prime \(\ell\) inert in the cubic field whose
projected class generates \(P\), set \(Y=T_\ell+1\).
The odd kernel \(J\) is stable under \(T_2\), with cube zero.
Write \(r=\dim Y^3J^2\). Then
\[
 r\in\{0,1,2\},\quad
 \dim C=m+8+4r,\quad \dim A=2m+8+4r,\quad t(A)=3 .
\]
For \(r=2\) the refined integral comparison is an isomorphism.

The proof is in [Theorem 12.1](../../unpublished/hecke-blocks/main.tex).
Use \(F\) or \(F(I+H)\) to make the first-order Frobenius scalar.
The dyadic trace has order four in \(Y\). The ordered equations
bound \(Y^8J\) by \(\mathfrak m_C^2J^3\). The sign square is
\(Y^m\) and \(m\ge8\) now forces \(J^3=0\). Splitting over the sign
algebra makes \(J\) free over it. Its shift identifies the layers.
The socle bound forces two Jordan blocks on \(J^2\). Interleaving
the invariant chains for \(Y^2\) with their \(Y\)-multiples gives
length two or four for each chain. This leaves exactly the stated
three choices.

### Field-only prediction at 345991

For \(x^3-x^2+46x-208\), \(N=345991=31\cdot11161\),
the [field checker](hecke-slice-profiles/replay/check_residue_patterns.py)
certifies \(h_K=1\), residues \(5,5,7\), quadratic class group
\(C_{312}\), \(m=8\), \(|c|=4\), the sign at 11161 and generator
at 11. The theorem permits 24, 28 or 32. Before any Hecke
computation for this example the prediction is **32**, equivalently
that \(Y^3hj,Y^3j^2\) are independent. This is unverified.
The independence proof at 14351 uses separate witnesses.

## Level 14351

**Theorem (Level 14351).**

For \(x^3-x^2-20x-92\), put \(Y=T_3+1\).
Here \(P=C_{16}\) and \(|c|=8\). The odd and full kernels coincide.
Their common cube is zero and each successive layer is free of
rank two over \(k[Y]/Y^4\). Thus \(\dim C=32\) and \(\dim A=48\).
The same refined integral comparison is an isomorphism. The
positive-genus invariant algebra \(B\) has length 24, embedding
dimension four and second socle dimension eight. Both algebras
\(B,A\) have type three and their maximum slice ranks are 20 and
40 over every field extension.

The [one-factor theorem](HECKE_ONE_CYCLIC_FACTOR.md) requires
a generator and unit residues \(1,1,7\). The residues \(5,7,5\)
at 14351 give equal off-diagonal first-order inertia and Frobenius
readings. Changing the Frobenius lift to \(F(I+H)\) removes this
term. The dihedral trace \(c+c^{-1}\) has order four in \(Y\)
because \(c\) is a square with exponent 6 in \(C_{16}\).
The ordered equations give \(Y^4J\subseteq\mathfrak m_CJ^2\).
The sign at 113 gives a square equal to \(Y^{16}\) and forces
the cube to vanish. These bounds give at most eight dimensions
per layer, hence at most 48 in the full block.

The lower bound uses the two operators
\[
              Y^{19},\qquad Y^3T_7(T_{11}+T_3^2).
\]
They belong to \(Y^3J^2\). The stored table suggested this pair.
Two sums of cuspidal projections of positive quaternary theta series
give images \((f,0),(0,f)\) for the residual eigenform \(f\).
The field and theta checker verifies the lattice conditions and
Hecke substitutions and compares through coefficient 2432.
Theorem 12.2 gives the cusp calculation and applies Rouse §2 and
Stein Theorem 9.18 for theta transformation and Sturm comparison.
There is no modular-symbol input to this certificate.
Independence gives dimension eight for \(J^2\), and the free
sign action identifies it with \(J/J^2\).

With \(q=Y^2\), \(I=B\cap J\) and \(Z\) the ordinary coordinate
for the changed lift, the second socle is
\(I^2+\langle qh,qj,q^6Z,q^7Z\rangle\). A zero-product
subspace of dimension 14 and a rank-20 restriction give the sharp
rank in \(B\). The free basis \(1,Y\) doubles both certificates.

## Comparison of the three tables

The following is a finite computation on the named operator tables.
The first checker verifies the field hypotheses separately. The
second checker identifies the quotients by their generators and
dimensions and checks the ordinary equation, products and rank
certificates. Put \(J_A=AJ_C\) for the extension of the odd kernel.
The character defining \(B\) has conductor \(233,601,113\)
respectively.

| Level | Cubic class number | Orders of P and c | Unit residues | \(\dim J_C,\dim J_A\) | \(\dim J_C^2,\dim J_A^2\) | \(\dim J_A^3\) | Rank in \(B\) / type bound |
|---:|---:|---:|---|---:|---:|---:|---:|
| 7223 | 1 | 4, 2 | 5, 5, 7 | 16, 16 | 8, 8 | 4 | 8 / 10 |
| 13823 | 2 | 4, 2 | 3, 3, 7 | 40, 44 | 30, 32 | 24 | 22 / 24 |
| 14351 | 1 | 16, 8 | 5, 5, 7 | 16, 16 | 8, 8 | 0 | 20 / 22 |

At 7223 the numerical agreement with the one-factor length formula
coexists with a nonzero cube. At 13823 the odd kernel is not an
ideal of the full block. In all three tables the [second-socle
certificate](HECKE_SLICE_PROFILES.md) attains the extra deficit of
two. Recovering the first two rows from the fields and predicting
the extra deficit more generally remain open.

Run from the repository root with Python 3.12 and PARI/GP 2.15.4.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_index_two_14351.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_index_two_tables.py
```

Internal proofs and replays only. No independent review or formal verification.
