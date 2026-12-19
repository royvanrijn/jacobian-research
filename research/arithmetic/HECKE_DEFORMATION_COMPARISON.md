# Residual signs and an integral deformation comparison

The [paper](../../unpublished/hecke-blocks/hecke-blocks.pdf) gives the full
proofs in §§2–3 and 5–7. The [source](../../unpublished/hecke-blocks/main.tex)
specifies the lattices, the row computation and every local equation.
The claims below have internal written proofs. Independent review of
the new deformation argument remains outstanding.

## From a residual representation to a sign group

**Corollary (Residual representations).**

Suppose a good system occurs in
weight two at odd squarefree level \(N\ge5\) with trivial character,
including a choice of residual \(T_2\). Suppose the odd traces are those
of an absolutely irreducible representation over a finite field of
characteristic two with determinant one, unramified at 2 and of
conductor \(N\). On the full block the conclusions of the
[residual sign criterion](HECKE_ATKIN_LEHNER_FREENESS.md) hold for
all level involutions if the cyclotomic kernel modulo \(4N\) acts
absolutely irreducibly. Otherwise the image permutes two lines.
If the resulting quadratic discriminant \(D_0\) is positive use all
involutions. For negative \(D_0\) use any subgroup avoiding
\(|D_0|\). Scalar Frobenius at 2 is allowed.

In the first case each cyclotomic coset spans the matrix algebra,
so the sign conditions can be imposed with nonzero trace. In the
second case the sign conditions can be made compatible with a
diagonal coset precisely for the stated subgroups. The kernel
contains a nonscalar diagonal element, giving a nonzero trace in
that coset. Chebotarev gives auxiliary primes and ramification at
the level primes forces newness. See Corollary 2.2.

## Even weights and exact divisors

**Theorem (Even weights and exact divisors).**

Let \(N\ge5\) be odd.
Take a good residual system on the weight \(2h\ge2\) cusp lattice
of \(\Gamma_0(N)\) in characteristic two. Let \(H\) be a subgroup
of exact divisors of \(N\) containing no square other than 1.
Require a good prime \(l>3\) congruent to 3 modulo 4 with
\(X_1(Nl)\) of genus at least two, \((-d/l)=-1\) for each
\(1\ne d\in H\), and nonzero residual \(T_l\). In weight two at
nonsquarefree level also require a good odd prime \(s\equiv1\bmod N\)
with nonzero residual \(T_s\). Then the good summand is free over
the residue group ring of \(H\), with equal sign multiplicities.
If every lift is new at every level prime and \(H\) uses only
primes occurring once, this gives freeness by multiplication on
the unique full reduced algebra.

At a cusp the truncated denominator valuation changes from \(v\)
to \(a-v\) at \(p^a\parallel d\). Some \(a\) is odd. For \(h>1\)
the cusp bundle of \(h\)-fold differentials with poles of order at
most \(h-1\) descends along the free cover. Riemann–Roch gives
freeness, and the trace composite is \(l^{1-h}T_l\). In weight two
use the residue-removal step before projection. At repeated primes
the newspace equation \(U_p=0\) does not identify a sign.
See Theorem 3.4, including the failure of the trace test alone in
characteristic three at level 67.

## The refined deformation problem

**Theorem (Integral comparison).**

Let the cubic field have odd
squarefree discriminant \(\pm N\) and split completely at 2.
Use its natural two-dimensional residual representation and the
integral ordinary weight-two full Hecke factor \(\mathcal T\).
Take strict equivalence classes of lifts unramified outside \(2N\)
and infinity with cyclotomic determinant \(\chi\) and inertia
trace 2 at every level prime. At 2 require the underlying finite
module to be finite flat over \(\mathbf Z_2\) in the sense of
generic fibres. Include a unit \(\alpha\) lifting 1, giving an
unramified character \(\psi\) with this arithmetic Frobenius value.
For every \(g,h\) at 2 impose

\[
 \operatorname{tr}\rho(g)=\chi(g)\psi(g)^{-1}+\psi(g),\qquad
 (\rho(g)-\chi(g)\psi(g)^{-1}I)(\rho(h)-\psi(h)I)=0 .
\]

The representing ring \(R\) surjects onto \(\mathcal T\), with
\(\alpha\) mapping to the unit root at 2. For every allowed \(H\)
of Theorem 1.1 and multiplicity \(M\) on \(J_1(N)\), the vector
space \(R/2R\) has dimension at least \(2M|H|\). For the
unrestricted fixed-determinant problem without the parameter the
bound is \(M|H|\), also for framed lifts. The comparison map for
the specified refined problem is an **integral isomorphism** at
[4481 and 11321](HECKE_ATKIN_LEHNER_FREENESS.md), under the
[elementary hypotheses](HECKE_GENUS_AND_SLICES.md) of Theorem 6.1
and under the [one higher cyclic factor hypotheses](HECKE_ONE_CYCLIC_FACTOR.md)
of Theorem 7.1.

Theorem 7.2 uses absolute irreducibility for global representability
and subquotient closure for the local finite-flat condition.
The trace ring together with the unit generates every Artinian
quotient modulo 2. The trace pairing and the embedded flat trace
module give the same row bound as on the modular side. The local
quadrics then bound the two real examples and the elementary case.
In the remaining case remove \(d-1\) square-zero shifts. The
cyclic trace quotient has length \(m\). Its kernel \(J=(a,b)\)
satisfies \(w^2J\subset\mathfrak n J^2\) for the trace radical
\(\mathfrak n\), and \(J^3=w^m J\subset\mathfrak n^2 J^3\)
since \(m\ge4\). Thus \(J^3=0\). Each of \(J/J^2,J^2\) has
length at most four, and the ordinary unit preserves \(J\).
This gives the upper bound \(2^{d-1}(2m+8)\) without a grading
on the deformation ring. The modular lower bounds force equality.
Torsion-freeness of the target and Nakayama lift the isomorphism
from the special fibre. The resulting obstruction to formal
smoothness concerns the refined problem only.

The local ordered equation has a quadratic term depending only
on the first-order cochains and the extra parameter. Section 5.4
explains why this contains information beyond the unrestricted
global cup class. The opening matrices are the annihilator of
the local quadrics once completeness is proved.

The [two-factor case at 26855](HECKE_MIXED_PRODUCT.md#integral-comparison-at-26855)
also satisfies the refined comparison. Its length is 160. The lower
bound uses two signs acting on the dihedral kernel.

## Changing one ramification condition

**Theorem (One additional prime).**

Fix an absolutely irreducible two-dimensional representation of
\(G_{\mathbb Q}\) over a finite field \(k\) of characteristic two,
cyclotomic determinant for the lifts, and \(q\equiv7\bmod8\) prime
with unramified residual representation and nonzero Frobenius trace.
Take a representable strict deformation problem unramified at \(q\).
Keep all other conditions, including any refinement, invariant under
the order-dividing-two twists through \(\mathbb Q(\sqrt{-q})\) over
every Artinian coefficient ring. Allow arbitrary ramification at \(q\).
Then the quotient on imposing unramifiedness is
\[
 R_+=R_0[v]/(v^2+2v)\longrightarrow R_0,\qquad v\longmapsto0 .
\]
This holds also after taking images on all integral characteristic-zero
points with the stated twist stability and nonempty point set.

In weight two with trivial character at odd prime level \(N\ne q\),
fix a full residual block with this representation. Take the block
at \(Nq^2\) agreeing away from \(q\), including at 2 and \(N\),
with residual \(U_q=0\). The integral full Hecke orders have
\(\mathcal T_+=\mathcal T_0[v]/(v^2+2v)\), compatibly with the
quotient onto the \(U_q=0\) old part and the Galois comparison.
For every prime \(l\ne q\) the upper operator is the lower one
times \(1+v\) if \((l/q)=-1\), and unchanged otherwise.

The proof is in [§7.2](../../unpublished/hecke-blocks/main.tex).
In a Frobenius eigenbasis the tame relation kills both off-diagonals
of inertia over Artinian rings. Its eigenvalues have order dividing
the 2-part of \(q-1\), hence are equal by the determinant condition.
If \(g\) lifts Frobenius and \(\tau\) is a tame generator, then
\(1+v=\operatorname{tr}(\tau g)/\operatorname{tr}(g)\).
Global quadratic reciprocity supplies a twist removing this inertia
and trivial at 2.

The diagram in the introduction describes the integral order.
Write \(B=\mathcal T_0\) and \(A_0=B/2B\). The precise claim is
\[
 \mathcal T_+=B\times_{A_0} B,\qquad
 a+bv\longmapsto(a,a-2b).
\]
Here are the two steps that identify this order.

1. For the primitive system the prime-to-2 conductor exponent at
   \(q\) is zero or two. In the first case only the simple zero
   root of \(X(X^2-a_q X+q)\) contributes to the localisation.
   In the second case the eigenvalue at \(q\) is zero. Twisting
   by the quadratic character modulo \(q\) interchanges the types
   and squares to the identity on the kernel of \(U_q\).
   This gives one depleted old line and one twisted new line per
   lower eigenform.
2. On those lines the operators away from \(q\) have pairs
   \((H_l,(l/q)H_l)\), hence agree in \(A_0\). Conversely choose
   \(g\) with trivial quadratic character. Chebotarev gives both
   \((T_q,T_q)\) and \((T_q,-T_q)\) in the upper order. The first
   is a unit. Division recovers \((1,-1)\), which removes the
   twist signs and recovers the diagonal \(B\). Every congruent
   pair is \((x,x)+(0,-2)(b,b)\) for \(x,b\in B\).

The branches after inverting 2 have \(v=0,-2\). The class of
\(v=(0,-2)\) survives reduction of the order because its half
\((0,-1)\) fails the congruence. The same calculation gives
\(vx\ne0\) modulo 2 for every \(x\notin 2B\).

The integral kernel is free of rank one over the old algebra with
\(I^2=2I\). Modulo 2, the degree \(j\ge1\) part for the induced
radical filtration is \(v(\mathfrak m_0^{j-1}/\mathfrak m_0^j)\).
Thus each old cotangent direction produces an independent mixed
quadratic. Requiring only inertia trace two instead gives
\(R_0[v]/(v^2,2v)\). Its characteristic-zero points lose the
additional direction while its special fibre retains it.

This mechanism uses quadratic reciprocity and the known lower
blocks. It does not use higher norm or Hilbert-symbol certificates.
The order restriction matters. At \(q\equiv1\bmod4\) the local
inertia matrix with diagonal \(1+x,(1+x)^{-1}\) modulo \(x^3\)
is allowed for diagonal Frobenius after splitting. The first
nonscalar term occurs in degree two. Global realisation of this
term is a separate problem.

### Cubic at 4481

**Corollary (Changing the condition at 7 for the cubic at 4481).**

The refined comparison at 4481 and its relaxation at 7 give
the full integral blocks at 4481 and 219569 with the specified
upper localisation. The cubic is irreducible modulo 7. The
new special fibre has length 16 and Hilbert function \((1,5,7,3)\).
For the lower coordinates of Theorem 5.1 the four new quadratic
classes are \(vt,va,vb,vc\). In the canonical splitting
\(T_3^++T_3^0=vb\) modulo 2 since \((3/7)=-1\).
Here \(a=T_7^0-1\) uses the recovered old trace. The upper
\(U_7\) is zero.

### Nondihedral system at 67

**Corollary (An A5 system at 67).**

Fix either residual system of Corollary 3.3 over \(\mathbb F_4\).
The image is \(A_5\). With cyclotomic determinant, trace two
on inertia at 67, crystallinity of weights 0 and 1 at 2 and
ramification allowed only at \(2,67,\infty\), take the image
of the deformation ring in the product over all integral
characteristic-zero points. Compare with the same point quotient
allowing ramification also at 7. These characteristic-zero point quotients are the integral full
blocks at 67 and 3283 with the specified upper localisation. The reduction
of the quotient is
\[
 \mathbb F_4[u,v]/(u^2,v^2)\longrightarrow
 \mathbb F_4[u]/u^2,\qquad u=U_{67}-1,\quad v\longmapsto0 .
\]
Thus the upper radical square is generated by \(uv\ne0\).

The proof in §7.3 excludes a dihedral image by checking all three
possible quadratic fields. Modularity identifies the lift points.
The two lower \(T_7\) roots over either chosen residual root differ
by exactly twice a unit. Thus the good traces already generate the
full integral order of congruent pairs. This comparison leaves open
the kernel of passage to the point quotient at 67.

### Proof inputs and replay

- [Khare and Wintenberger II](sources/khare-wintenberger-serre-ii.pdf),
  Corollary 7.5, gives auxiliary-level module freeness and coinvariants
  in their Taylor–Wiles setting. Here both the scalar inertia and the
  fixed-character Hecke order at square level are computed directly.
- [Carayol](sources/carayol-hilbert-galois-1986.pdf), §0.7,
  Theorem A, gives compatibility away from the coefficient prime.
  We use it at the auxiliary prime \(q\ne2\) in the conductor
  formulation of Darmon, Diamond and Taylor, Theorem 3.1(d).
- [Darmon, Diamond and Taylor](sources/darmon-diamond-taylor-fermat.pdf),
  Theorems 1.22, 1.27 and 3.1(a)–(e), give old translates,
  bad-prime coefficients, determinants and conductors away from 2.
- [Tung](sources/tung-1908.06174v3.pdf), Theorem A, applies to the
  odd irreducible lifts with distinct weights and modular nonsolvable
  reduction. [Saito](sources/saito-hilbert-0612077.pdf), Theorem 1
  over the degree-one base, gives the local compatibility
  needed to read the level at 2. These results are used for points.
- [Milne, ANT](sources/milne-ant308.pdf), Theorem 4.3, and
  [Milne, CFT](sources/milne-cft403.pdf), Theorems 0.4 and 0.8,
  give the class group bound and unramified quotient.
- The [small checker](hecke-slice-profiles/replay/check_ramification_7.py)
  uses Python 3.12 from the repository root. Run
  `python3 research/arithmetic/hecke-slice-profiles/replay/check_ramification_7.py`.
  It verifies the local signs, the elementary norm certificates, the
  factorisation of the polynomial in Corollary 3.3 and the predicted
  layer counts. The lower inputs are from the
  [existing sign and cubic proofs](HECKE_ATKIN_LEHNER_FREENESS.md).
  No modular forms or multiplication tables are computed or read.

## Separate regular-action calculation

The [operator checker](hecke-slice-profiles/replay/check_opening_operators.py)
reads the stored [4481](hecke-slice-profiles/data/replay/hecke_mod2_4481.json.gz)
and [11321](hecke-slice-profiles/data/replay/hecke_mod2_11321.json.gz)
PARI actions. In the bases of §5.6 it verifies every radical product
and the following six elements.

| Level | \(T_2\) | \(T_3\) | \(T_7\) | \(T_{11}\) | \(T_{17}\) | \(T_{23}\) |
|---|---|---|---|---|---|---|
| 4481 | \(1+t\) | \(b\) | \(1+a\) | \(1+a\) | \(c\) | \(0\) |
| 11321 | \(1+t\) | \(0\) | \(1+p\) | \(q\) | \(1+t^2\) | \(r\) |

[Reproduction instructions](../../unpublished/hecke-blocks/README.md)
include regeneration from modular symbols. The two-line locus is at
4481 and the one-line locus at 11321. This check uses the same PARI
implementation as the stored data. None of the three results above
uses this numerical check.
