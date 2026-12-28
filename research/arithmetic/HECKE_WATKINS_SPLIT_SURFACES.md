# Watkins divisibility for modular surfaces with two distinct residual systems

Let \(f\) be a normalized weight-two newform of trivial character and
exact level \(N\). Write \(J=J_0(N)\), \(\pi:J\twoheadrightarrow A=A_f\)
for its optimal quotient, \(K=\mathbf Q(a_n(f))\), \(d=[K:\mathbf Q]\),
and \(\mathcal O_f=\mathbf Z[a_n(f)]\). Identify \(J\) with its dual by
the canonical principal polarization. Put
\[
             \lambda=\pi\pi^\vee:A^\vee\longrightarrow A,\qquad
             m_f=\sqrt{\deg\lambda}.
\]
The main case is a simple modular surface with real quadratic \(K\).
The proof works for arbitrary \(d\) when the same separation holds.

**Theorem (Split Watkins bound with the stated modularity inputs).**

Suppose \(N\) is even and squarefree, \(2\) splits completely in \(K\),
and the residual Galois representations at its \(d\) dyadic primes are
absolutely irreducible and pairwise nonisomorphic. Use the specified
[modularity inputs](#finiteness-and-modularity) below. Then
\[
 v_2(m_f)\ \ge\ \dim_{\mathbf F_2}\operatorname{Sel}_2(A/\mathbf Q)
          + d(\omega(N)-1)-\sum_i\nu_i
 \ \ge\ \operatorname{rank}_{\mathbf Z}A(\mathbf Q).                 \tag{1}
\]
Here \(\omega(N)\) counts the prime divisors. The bit \(\nu_i\) is one
exactly when \(a_2(f)=-1\) and the \(i\)-th dyadic monodromy coefficient
is even, as defined [below](#toric-periods-and-local-points). In particular
\(2^{\operatorname{rank}A(\mathbf Q)}\mid m_f\) for the real quadratic surfaces under these
hypotheses. There is no assumption on real connectedness, component
numbers, or the ramification of the residual systems at 2.

This is a proposed internal proof. For the general statement it uses
the October 2026 Fontaine–Mazur preprint (FM), including its propagation
and finiteness inputs. If **each** residual system is ramified at 2,
Allen's Theorem 3.2 suffices in place of FM. The geometric comparison
and the finite calculation below are independent of both preprints.
No assertion here requires the full elliptic Watkins theorem, Tang's
rational torsion input, or the additive cases.

[Dummigan–Krishnamoorthy (DK), pp. 503–504, 519–521](https://www.sciencedirect.com/science/article/pii/S0022314X12002703)
assume even squarefree level, absence of rational two-torsion, connected
real locus, odd component group orders at bad primes and odd discriminant
of the eigenvalue order. Their Hypothesis 12.1 identifies a fixed-sign
deformation ring with a restricted Hecke order and assumes a local complete
intersection. Corollary 12.3 gives \(2^{R-d}|W'|^d\) as a divisor for
\(R=\operatorname{rank} A(\mathbf Q)\) and \(W'\) the kernel of the
Atkin–Lehner sign character, with the rank-zero convention there.
They allow residue degrees greater than one. In the overlap, (1) gives
at least \(R+d(\omega(N)-1)\), since odd component orders force all
\(\nu_i=0\). We use a quotient retaining all signs, with the
determinantal defect included. No extra Atkin–Lehner divisor is
multiplied into (1).

## The integral polarization comparison

Let \(T\) be the **full** \(\mathbf Z_2\)-Hecke order of level \(N\)
including every \(U_p\), and \(e_f\) the rational projector on the
entire orbit. Let \(D=\mathcal O_f\otimes\mathbf Z_2\). For any
augmented order \((T',\phi:T'\to\mathbf Z_2)\) put
\[
 \eta(T',\phi)=\phi(\operatorname{Ann}_{T'}\ker\phi),\qquad
 L(T',\phi)=\ell_{\mathbf Z_2}(\mathbf Z_2/\eta(T',\phi)).
\]
Write \(\phi_i\) for evaluation at \(f\) in the \(i\)-th embedding
and \(T_i\) for the completion at \(\mathfrak m_i=\ker(\phi_i\bmod 2)\).

**Proposition (Separate integral lengths).**

For \(4\nmid N\), complete splitting and distinct residual eigensystems
give \(D=\prod_i\mathbf Z_2\). Writing \(e_i\) for the resulting
coordinate idempotents and \(l_i=L(T_i,\phi_i)\), one has
\[
 e_i\ker(\lambda)[2^\infty](\overline{\mathbf Q})
       \simeq (\mathbf Z/2^{l_i}\mathbf Z)^2
 \quad\text{as groups},\qquad v_2(m_f)=\sum_i l_i.                \tag{2}
\]
In particular, for any augmented surjections \(T_i\twoheadrightarrow C_i\)
one has \(v_2(m_f)\ge\sum_i L(C_i,\phi_i)\), using the induced
augmentations on the right.

*Proof.* The image of \(D\) in \(\mathbf F_2^d\) separates coordinates.
For the Galois hypotheses this follows already from good Frobenius
traces by Chebotarev and Brauer–Nesbitt, since the determinants agree.
For fixed \(i\), multiply elements taking value 1 at \(i\) and 0 at
one other coordinate, one factor for each other coordinate. This gives
the \(i\)-th basis vector. Nakayama applied to the cokernel in
\(\mathbf Z_2^d\) proves the assertion integrally. Thus even the
index of the eigenvalue order at two needs no separate hypothesis.

The finite complete algebra \(T\) splits into its local factors.
Inside \(T_i[1/2]\), \(e_f\) cuts out just the single factor
\(\mathbf Q_2\) of \(\phi_i\), with complementary algebra \(H_i\).
This follows from the newform decomposition at exact level and the
distinct \(\mathfrak m_i\). The complementary algebra can include old
translates. The augmentation kernel spans \(0\times H_i\), so its
annihilator is \(T_i\cap(\mathbf Q_2\times0)\), also when \(H_i\)
has nilpotents. Projecting onto \(\mathbf Z_2\) identifies the quotient
by the sum of the two intersections with
\(\mathbf Z_2/\eta(T_i,\phi_i)\). This is precisely the local
congruence module of the **orbit**.

Use [Česnavičius, arXiv:1703.02951v3, §5.1, Lemma 5.5, Definition 5.6 and Theorem 5.15](sources/cesnavicius-manin-semistable.pdf#page=19).
The level condition is \(2^2\nmid N\) and every completed eigenvalue
order is the DVR \(\mathbf Z_2\). The theorem equates this congruence
number with the square root of the order of the corresponding primary
part of \(\pi^\vee(A^\vee)\cap\ker\pi\). Indeed Proposition 5.8
expresses the possible discrepancy by a Lie cokernel, and Proposition
5.13 gives the opposite divisibility over a DVR. Optimality makes
\(\pi^\vee\) a closed immersion, identifying this intersection with
\(\ker\lambda\). The Hecke action is self-adjoint on its perfect
alternating pairing, so the primary parts are orthogonal with perfect
restrictions. Each lies in a copy of \((\mathbf Q_2/\mathbf Z_2)^2\),
by rank two of the local Tate lattice. A finite abelian 2-group of
rank at most two with a perfect alternating pairing has equal invariant
factors (pair a generator of maximal order with a partner of that
order). This proves (2), including \(l_i=0\). Finally annihilators of
augmentation kernels map into the corresponding annihilators under a
surjection, so the ideal can only grow in the quotient. \(\square\)

### What fails if the two reductions coincide

There is an exact correction even without separation. For a split
quadratic field let \(\widetilde D=\mathbf Z_2^2\) and
\[
 D=\{(a,b):a-b\in2^h\mathbf Z_2\},\qquad
 I=\operatorname{image}_D(T\cap e_f T[1/2]).
\]
The description of \(D\) follows by subtracting diagonal scalars.
The two axis intersections of \(I\) are the individual congruence
ideals \(2^{l_i}\mathbf Z_2 e_i\) in the normalization,
by the same rational annihilator calculation. Let
\(I_0=\bigoplus_i2^{l_i}\mathbf Z_2 e_i\), and \(g=\ell(I/I_0)\).
Projection on the first coordinate modulo its axis is injective on
\(I/I_0\), and multiplication by \(2^he_i\in D\) shows that the
quotient is killed by \(2^h\). Thus \(0\le g\le h\). By indices
and [Česnavičius, Corollary 5.9](sources/cesnavicius-manin-semistable.pdf#page=21),
for \(4\nmid N\)
\[
 v_2(m_f)=l_1+l_2-h-g+
     \ell_{\mathbf Z_2}\operatorname{coker}
       (\operatorname{Lie}\mathcal J\to\operatorname{Lie}\mathcal A)_{\mathbf Z_2}.
                                                                    \tag{3}
\]
Here the Lie map is on Néron models. Indeed the orbit congruence
module is \(D/I\) and \(\ell(\widetilde D/I_0)=l_1+l_2\).
For the algebraic test \(T=D\) alone, \(I=D\), \(l_1=l_2=g=h\),
and the orbit congruence length is zero despite both axis lengths
being \(h\). This explains why adding two augmentation lengths at a
shared residual system would be unsafe. Under separation \(h=g=0\)
and the Lie correction vanishes. No comparison of global exponents
alone would imply (2).

## Toric periods and local points

Fix \(i\), suppress it temporarily, and write \(V=e_i A[2]\),
\(s=\dim_{\mathbf F_2}e_i\operatorname{Sel}_2(A/\mathbf Q)\).
The covariant lattice \(e_iT_2 A\) has rank two over \(\mathbf Z_2\),
cyclotomic determinant and good Frobenius traces \(\phi_i(T_\ell)\).
These are the weight-two modular representations of \(f\).
The image on \(V\) is \(S_3\). A subgroup of \(\mathrm{GL}_2(\mathbf F_2)\)
of order one or two fixes a vector, and a cyclic group of order three
splits over \(\mathbf F_4\).

For every \(p\mid N\) put \(a_p=a_p(f)\in\{1,-1\}\).
Use [DK, Lemmas 3.1–3.4 and 4.1](https://www.sciencedirect.com/science/article/pii/S0022314X12002703),
including \(p=2\). Both \(A\) and its dual are purely toric. With
\(X=X_A\), \(Y=X_{A^\vee}\) the character lattices, the period map
\(q\) and the normalized valuation give
\[
 0\longrightarrow Y\xrightarrow{q}\operatorname{Hom}(X,\overline{\mathbf Q}_p^\times)
 \longrightarrow A(\overline{\mathbf Q}_p)\longrightarrow0,\qquad
 b=\operatorname{ord}_p q:Y\longrightarrow X^*=\operatorname{Hom}(X,\mathbf Z).
\]
The two lattices \(Y,X^*\) have unramified action by the same sign
\(\psi_p(\operatorname{Frob}_p)=a_p=-w_p\), since the Atkin–Lehner
operator on characters is minus Frobenius. The constructions are
functorial, with dual action on the period lattice. The cokernel of
\(b\) is the geometric component group. After tensoring the lattices
with \(\mathbf Z_2\), their \(e_i\)-parts are free of rank one
(the rational lattices are one-dimensional over \(K\)).
Let \(n_p=n_{ip}\in\mathbf Z_2\setminus\{0\}\) represent \(e_i b\)
in bases. Its valuation is independent of the choices. In particular
the definition of \(\nu_i\) in (1) uses \(n_{i2}\), separately for
each \(i\).

The projected Tate extension has submodule \(\mathbf Z_2(1)\psi_p\)
and quotient \(\mathbf Z_2\psi_p\). Untwisting gives a Kummer class
with valuation coordinate \(n_p\). Indeed, modulo \(2^a\), lift a
period generator by taking \(2^a\)-th roots of its torus coordinates.
The resulting cocycle is the Kummer cocycle of those coordinates,
with valuation matrix \(b\bmod 2^a\). The two signs cancel on
\(\operatorname{Hom}(Y,X^*)\). Equivalently, in integral lattice
bases the periods have rational coordinates since Frobenius acts by
the same sign on source and target. Apply the idempotent and change
bases **modulo each \(2^a\)** before passing to the limit. This uses
no action of a general 2-adic scalar on an individual local point.
For odd \(p\), a pro-two tame generator acts with off-diagonal entry
\(n_p\) times a unit because units have unramified prime-to-\(p\)
roots. Modulo two write
\(\bar\rho=1+c_p N_v\), where \(v\) generates the toric line,
\(N_v(x)=\langle x,v\rangle v\) for the determinant form, and \(c_p\)
is the reduced Kummer character.

**Lemma (The quotient of a local Kummer class).**

For a point of \(A(\mathbf Q_p)\) the projected half-point cocycle
in \(V\), mapped to the period quotient \(V/\mathbf F_2v\), is
unramified. It vanishes when \(a_p=1\) or \(n_p\) is odd. At an odd
prime with \(n_p\) odd the class in \(H^1(\mathbf Q_p,V)\) is
unramified.

*Proof.* Lift the point to a torus element \(x\) and write
\(\sigma x/x=q(y_\sigma)\) in the Galois action on the torus.
Then \(y\) is a continuous \(Y\)-cocycle. Taking a square root of
\(x\) shows that the period quotient of the half-point cocycle is
\(y\bmod 2Y\), before projecting. On the subgroup fixing the sign,
\(y\) is a continuous homomorphism from a compact group to a discrete
free abelian group, hence zero. For negative sign, \(x\) is rational
over the unramified quadratic extension in split torus coordinates.
For an element \(\sigma\) in the other coset, valuation gives
\(b(y_\sigma)=-2\operatorname{ord}_p(x)\), with integral right-hand
valuation vector before multiplying by two. Project and reduce
modulo two. An odd \(n_p\) forces the projected bit to vanish.
This proves the assertion even in residue characteristic two.

At an odd prime with odd coefficient, the class thus has a toric
representative \(\theta v\). The inertia restriction of \(\theta\)
is zero or \(c_p|_{I_p}\) since there is just one nonzero binary
inertia character and \(c_p\) is ramified. In the latter case
subtract the coboundary of a vector outside the line. \(\square\)

At good odd primes the Kummer conditions are unramified by finite
étaleness of multiplication by two on the abelian scheme. All local
conditions are \(\mathcal O_f\)-stable, so the lemma applies on the
projected Selmer group. It replaces the use of a single Tate parameter
for an elliptic curve.

## The bound at one embedding

Divide the odd primes of \(N\) into \(P\) (odd \(n_p\)), \(Q\)
(even \(n_p\) with transvection residual Frobenius), and \(R_0\)
(even \(n_p\) with scalar residual Frobenius). Write \(k,t,r\) for
their sizes and \(j=\#\{p\in Q:a_p=-1\}\). For \(p\in Q\cup R_0\)
put \(m_p=v_2(n_p)\). For \(p\in R_0\) let \(a(p)\) be the largest
\(a\) such that inertia is trivial and Frobenius is \(a_p I\) on
\(e_i A[2^a]\). Then \(1\le a(p)\le m_p\).

One has \(k\ge1\). Otherwise the \(S_3\)-field would be unramified
away from 2 and its dyadic image has order at most two by the toric
description. Over its quadratic subfield the cubic extension would
be everywhere unramified, also at infinity by odd degree. The only
possibilities for that subfield are \(\mathbf Q(i),\mathbf Q(\sqrt2)\)
and \(\mathbf Q(\sqrt{-2})\), all of class number one by Minkowski.
This contradicts class field theory.

**Proposition (Augmented bound on one dyadic factor).**

For this embedding and the modularity input specified below,
\[
 l_i\ \ge\ s+k+t-j-\nu_i+\sum_{p\in Q}m_p+
                     \sum_{p\in R_0}(m_p+a(p)-1)
      \ \ge\ s+\omega(N)-1-\nu_i.                                 \tag{4}
\]
Only the corresponding residual representation needs to be ramified
at 2 to use the Allen alternative for this factor.

We give the transfer in detail. It uses the deformation calculation
of the [even squarefree proof](HECKE_WATKINS_SEMISTABLE.md#the-even-conductor-bound)
with a modular rank-two lattice as augmentation. It does not assert
that this lattice comes from a rational elliptic curve.

### Presentation

Take strict deformations over \(\mathbf Z_2\) of the indicated
binary representation, determinant \(\chi\) cyclotomic, unramified
outside \(S=\{2,\infty\}\cup P\cup Q\cup R_0\), trace zero at complex
conjugation. Include the following marks.

* At 2 take an unramified sign \(\alpha\) and the
  [three-matrix chart](HECKE_WATKINS_SEMISTABLE.md#the-signed-dyadic-condition).
  After untwisting, the three matrices \(X_j=\rho'(g_j)-1\) have
  traces \(\chi(g_j)-1\) and all columns have pairwise zero minors.
  The \(g_j\) are dual to \(-1,5,2\) in Kummer theory. The proof by
  cocycle evaluation works on Artin rings and uses only the ordered
  extension above. In particular the augmentation is in the chart.
  At nonscalar residue there is a common image line with a unit
  pivot. At scalar residue the entry ideal at our point is \((2)\)
  because \(\chi(g_1)-1\) has valuation one.
* At \(P\), in the basis \(((\rho(\tau)-1)y,y)\) for fixed \(y\)
  with the first vector nonzero residually, prescribe inertia
  \(1+E_{12}\) and upper triangular Frobenius with diagonal
  \((p/U_p,U_p)\), \(U_p^2=1\).
* At \(Q\cup R_0\) take the [full marked factors](HECKE_SCALAR_RAISES.md#the-local-factor-with-the-frobenius-root)
  \(L_p\) with \(P_p=\rho(\tau)-1\), \(M_p=U_p^{-1}\rho(F)-1\),
  \(\delta_p=U_p^2-1\). Impose vanishing minors on \([P_p\ M_p]\),
  traces \(0,p/U_p^2-1\), and \(\delta_p P_p=0\). The toric extension
  satisfies these with \(U_p=a_p\). The full factor is flat Gorenstein
  of relative dimension three. Its old quotient by the inertia entries
  and new quotient by \(\delta_p\) are flat Cohen–Macaulay of that
  dimension. These are local calculations, independent of the global
  level hypotheses in the scalar raising theorem.

Call the strict ring \(C\), and let \(B=C/(\delta_p:p\in Q\cup R_0)\).
The [integral equation count](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order)
is unchanged. To specify the count, first keep one global frame. With
\(g\) the kernel dimension of restriction of \(Z^1(\operatorname{ad}^0 V)\)
to all places of \(S\) and \(z\) the indicator of scalar complex
conjugation, the ambient relative dimension before the real equation
and the sign squares at \(P\) is
\[
             D_0=4+3(t+r)+4k+2+z+g .
\]
The prescribed framed charts already give representations at two
and at \(Q\cup R_0\). After the \(z\) real equations the sole local
defects on a small pushout are \((U_p^2-1)E_{12}\) at \(P\).
The dual global invariant space is one-dimensional, generated modulo
scalars by an order-three matrix (conjugation by a reflection adds
\(I\), and the centralizer is scalar). It pairs to one with every
such \(E_{12}\), so reciprocity saves one of the \(k\) squares.
For functionals killing the squares the kernel on \(H^2\) and
cokernel on \(Z^1\) have total dimension at most \(g+3(|S|-1)+1\),
by the [relative obstruction argument](HECKE_WATKINS_LOCAL_DEFECT.md#finiteness-and-the-integral-comparison).
All marks are already prescribed in this test. Removing the frame
costs three equations. Thus
\(z+(k-1)+g+3(|S|-1)+1+3=D_0\).
The ambient product is flat Cohen–Macaulay. Finiteness modulo two
therefore makes these equations, together with the element 2,
a system of parameters and hence a regular sequence. Replacing any subset of the full odd factors by
the new factors gives the same dimension and a quotient still finite
modulo two, hence the same parameters work.

### Finiteness and modularity

In the strict ring traces and marks generate. A binary first-order
lift with constant traces is conjugate to the original representation.
Indeed four residual group matrices span the matrix algebra by absolute
irreducibility. The perfect trace pairing recovers their multiplication
table and every group matrix in that basis. The resulting algebra
isomorphism reducing to the identity is inner by lifting matrix units.
The marks recover all remaining data. Complete Nakayama gives the
assertion. Odd marks satisfy \(U_p^2-\operatorname{tr}(F_p)U_p+p=0\),
and the dyadic mark squares to one.

We need finiteness of \(C/2\) and modularity of the points of \(C[1/2]\).
There are two ways to obtain these inputs.

1. If \(c_2\) is ramified, use
   [Allen, Lemma 2.2 and Theorem 3.2](https://patrick-allen.github.io/research/watkins.pdf#page=10)
   with \(F=\mathbf Q\), trivial finite determinant character, the set
   \(S\) above and \(T_{\rm Allen}=\{2,\infty\}\). The dyadic residual
   image has order two and is ramified. The unit pivot gives the
   required stable summand and unramified quotient over the entire
   marked chart. The form \(f\) supplies the ordinary weight-zero
   automorphic lift since \(a_2=\pm1\). Forgetting the marks and all
   odd restrictions maps Allen's ring into \(C\), which is finite over
   its image by trace generation and the monic equations. The two
   conclusions of his theorem now suffice. This uses neither his
   complete intersection assertion nor the très ramifiée hypothesis
   of his §4.
2. In general use [FM, 6 October 2026, revision 4eaee875](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf).
   The target \(e_iV_2 A\) is odd, regular de Rham, with determinant
   \(\chi\), and absolutely irreducible by reduction. Its connected
   algebraic monodromy contains an infinite unipotent subgroup from
   \(P\). If solvable it would fix the unique invariant line of this
   subgroup, which would then be globally stable by normality.
   Thus the target meets FM §2. Use \(f\) itself as the cuspidal seed.

   A positive-dimensional special fibre gives a varying trace over
   a characteristic-two power series DVR by normalization of a curve
   quotient and monicity of the marks. Use the unmarked case of
   FM §§6.1 and 7.2–7.4. One may take a cyclic totally real field
   \(F\) of degree \(D_F=2^n>u+4\), where \(u=\omega(N)-1\), split
   completely at 2, with each allowed odd prime inert. Indeed choose
   an auxiliary prime outside \(S\) splitting in
   \(\mathbf Q(\zeta_{2^{n+1}},2^{1/2^n})\) and making those odd
   primes nonsquares. The multiquadratic field they generate by
   square roots is disjoint from this splitting field by odd
   ramification, so Chebotarev applies. Use the degree \(2^n\)
   cyclotomic subfield of auxiliary prime conductor. Total ramification
   there gives disjointness from the residual field. No allowed odd
   places need to be added for restriction. With no marks, the
   inequalities (39) hold and the residual fibre is a single frame
   orbit. These are the field and chart properties needed in
   FM Lemmas 7.3–7.4.

   More explicitly, base change the seed and transfer to the definite
   algebra over \(F\) as in FM §7.4. Cuspidality persists by regularity.
   The completed central character is \(\chi^2\), agreeing residually
   with the trivial character. Multiplication on definite functions by
   \(\chi\circ\operatorname{nrd}\) realizes it, with unit values trivial
   modulo two and no new tame ramification. FM Propositions 4.1 and
   4.4 give a supported trace component of dimension at least
   \(1+2D_F\). Imposing characteristic two and residual Frobenius
   traces at the \(u\) odd places leaves dimension at least
   \(2D_F-u>D_F\). FM Lemmas 3.8–3.9 give a curve with generic image
   not virtually solvable and finite images at those places. A stable
   lattice puts it through the same residual framed point as our curve.
   FM Lemma 7.4, using Theorem 5.1, gives potential pro-modularity
   on every component there. Its intersection bound after forgetting
   the frame and imposing the odd traces is \(2D_F-4-u>D_F\).
   This step does not assume our characteristic-two curve contains
   a modular characteristic-zero point.

   After the further base change, the local dyadic pseudorepresentations
   are constant because the signed trace is \(\psi_2(1+\chi)\)
   and the determinant is \(\chi\). The normalization twist is trivial
   modulo two. FM Proposition 4.2 gives finiteness over the local
   pseudo-bases, forcing constant restricted traces. For a finite
   Galois closure of degree \(b\), the trace of \(\sigma^b\) is monic
   of degree \(b\) in the trace of \(\sigma\) at fixed determinant.
   This contradicts variation. Finally FM Theorem 1.1 applies at each
   characteristic-zero point. The dyadic chart gives an unramified
   sign twist of an extension of \(1\) by \(\chi\), hence a semistable
   representation of cyclotomic exponents \(0,1\) by
   [Brinon–Conrad, Lemma 8.3.9 and Examples 9.2.8–9](https://math.stanford.edu/~conrad/papers/notes#page=125).
   The residue ensures absolute irreducibility, and the determinant
   gives oddness. The weights and determinant force weight two and
   trivial character with no Tate twist.

### From the full Hecke order to the augmented ring

Use [Saito, *Automorphic forms and ℓ-adic representations 4*, Theorem 1](https://www.ms.u-tokyo.ac.jp/~t-saito/talk/luminy.pdf)
for local compatibility, including monodromy, over \(\mathbf Q\).
Parallel weight two qualifies and the discrete-series proviso is for
even field degree. In the covariant convention the unramified quotient
at a special prime has arithmetic eigenvalue \(U_p\). Equivalently
in the dual convention this is the geometric eigenvalue on the kernel
of monodromy. A crystalline dyadic point would have good trace
\(\pm3\), impossible by the weight-two Weil bound. Thus the dyadic
exponent is one, with the marked sign. At odd primes, nonzero
nilpotent gives conductor exponent one with the prescribed sign,
and zero gives an unramified point. At \(P\) inertia is nontrivial,
excluding CM. The good traces and marks therefore occur at level \(N\).

Here it matters that the Hecke relations hold on the entire generic
algebra. Work in a geometric local Artin factor of \(C[1/2]\).
At old primes \(\delta_p\) is a unit since an old root \(\pm1\)
would give trace \(\pm(p+1)\). Inertia is consequently trivial on
the factor. At new odd primes some inertia entry is a unit, fixing
the sign and allowing the basis with inertia \(1+E_{12}\). Signs
at 2 are also constant. In a successive square-zero layer the
variation of the underlying representation defines an adjoint
class unramified at odd primes. At 2 a trace pivot recovers the
line. Straighten it compatibly with the previous layer. The difference
comes from the upper \(K'(1)\) over the coefficient field \(K'\).
Infinitesimal diagonal conjugation changes it by a multiple of the
original extension. Its valuation coordinate is nonzero by
noncrystallinity. Thus one may take a unit Kummer class, which maps
into \(H^1_f\) by the same Brinon–Conrad calculation. The global
class vanishes by [Newton–Thorne, Theorem B(1)](https://arxiv.org/pdf/1912.11265v3#page=2)
for non-CM regular algebraic cuspidal \(\mathrm{GL}_2/\mathbf Q\)
at 2. Induction makes the underlying representation constant up
to conjugation.

The remaining old roots satisfy their quadratic equations. On the
two translates at an omitted \(p\), \(U_p\) has columns
\((a_p(g),-p)^t,(1,0)^t\) for the corresponding primitive form \(g\).
The translates indexed by subsets of omitted primes are independent
by initial terms. Applying squarefree monomials in the \(U_p\) to
the translate of largest index gives a basis, realizing the tensor
product of the quadratic algebras even for repeated roots. Hence
every Hecke relation holds on each Artin factor. Flatness descends
the relations to \(C\), and good Frobenius traces generate the
traces by Chebotarev and closedness. We obtain augmented surjections
\[
                        T_i\twoheadrightarrow C\twoheadrightarrow B.
\]
Only the forward maps are needed.

### Counting the Selmer directions

Write \(L(C),L(B)\) for the augmented lengths. First use only \(B\).
Put \(c=c_2\) and \(b_0=s-j-\nu_i+k+t+2r\). The local lemma
permits us to kill the period projection at every prime in \(Q\)
and at 2 at total cost at most \(j+\nu_i\), one unramified bit
per possible loss. The projection is unchanged by a coboundary.

Use linear cocycle representatives and the equivariant section
\(x\mapsto I+N_x\) for \(x\ne0\), zero at zero, of
\(\operatorname{ad}^0 V\to V\). In a symplectic basis the quotient
takes the two off-diagonal entries. The section is linear since the
three nonzero \(N_x\) sum to \(I\). Add an arbitrary scalar character
\(\lambda_0\) unramified outside \(S\) and write the variation as
\((1+\xi Z)\bar\rho\), \(\xi^2=0\).

* At \(P\) the plane class is unramified. After a local coboundary the
  inertia variation is scalar times the inertia matrix, preserving
  trace two in the binary tangent. The inertia pivot recovers the
  prescribed basis and the tame relation forces the sign square.
  At infinity trace zero follows from the cocycle identity for
  the involution (at a transvection the variation commutes with it).
* At \(q\in Q\) the plane cocycle has form \(\theta_q v\).
  Prescribe \(\lambda_0|_{I_q}=\theta_q|_{I_q}\). The inertia
  derivative is then a multiple of \(N_v\) and Frobenius trace
  variation is zero, precisely the allowed variations in the
  cyclic basis \(e,Fe\) of the transvection chart. The derivative
  of \(U_q+q/U_q\) vanishes. At \(R_0\) the minors have zero linear
  part and the determinant gives the trace constraints.
  All \(t+r\) signs here are free to first order.
* The global scalar characters have basis the classes of \(-1,2\)
  and all odd bad primes. The \(t\) independent prescriptions leave
  \(k+r+2\) dimensions. Thus before the dyadic variables and strict
  conjugacy we have at least \(b_0+2\) dimensions.

At two \(Z=(\theta+\lambda_0)I+\theta N_v\). For \(c\ne0\) introduce
the line slope \(l\) and sign derivative \(a\). The only condition is
\(\theta+\lambda_0=a u_{\rm nr}+l c\), where \(u_{\rm nr}\) is
the binary unramified character. The shear varies both diagonals by
\(l c\), and the remaining upper variation \(\theta+l c\) is a
character, realized by the three free upper entries. This costs at
most three conditions. The sign is recorded and then \(l\) is unique.
For \(c=0\) there is one free mark and all the chosen \(dX_j\)
are upper triangular. Strict conjugacy loses at most one dimension
since trace-zero coboundaries were removed by the direct splitting
and choice of representatives, and the full matrix space modulo
trace-zero has dimension one. This gives a tangent subspace of
dimension at least \(b_0+2[\,c=0\,]\).

### Defect and odd cuts

The augmented cotangent \(\Phi_B=\ker\phi_i/(\ker\phi_i)^2\) in
\(B\) has finite length by the preceding generic calculation. Restore
the trace equations as parameters. The singular factors are two-by-four
rank-one cones of depths \(a(p)\) at \(R_0\) and a two-by-six cone
of depth one when \(c=0\). These depths are the valuations of the
entry ideals in the actual lattice. The
[determinantal cut calculation](HECKE_WATKINS_LOCAL_DEFECT.md#defect-of-a-determinantal-presentation)
and its [six-column form](HECKE_WATKINS_SEMISTABLE.md#the-five-dyadic-rows)
give
\[
             \ell\Phi_B-L(B)=2\sum_{R_0}a(p)+4[\,c=0\,].
\]
Indeed for \(h\) columns and depth \(a\) the \(h-1\) pivot rows are
divisible by \(2^a\). The top Tor comparison wedges the same unscaled
rows with the parameter differentials, making the defect invariant
under a regular change of cut. On the distinct-slope cut the cotangent
length is \((h-1)a\) and the annihilator evaluates to \((2^a)\).

Divide the three odd pivot rows per cone by \(2^{a(p)-1}\), which
keeps them zero modulo two. At scalar two, in the toric basis write
the top row as \(2w\) with \(w_1\) a unit. Dividing the five pivot
rows by two gives \(w_1dY_j-w_jdY_1\) for the bottom variations
in columns \(j=2,\ldots,6\). The chosen directions have
\(dY_1=dY_3=dY_5=0\). Thus at most three dimensions are lost.
The determinant valuation is at least the binary nullity after
division plus the powers removed, giving
\[
 \ell\Phi_B\ge b_0+3\sum_{R_0}(a(p)-1)+4[\,c=0\,],\qquad
 L(B)\ge s+k+t-j-\nu_i+\sum_{R_0}(a(p)-1)\ge s .
\]
This already suffices for rank divisibility.

For the refinement, take the intermediate quotients with any subset
of odd cuts imposed. The [nonprincipal cut proof](HECKE_WATKINS_SPLIT_PRIMES.md#the-exact-formula)
applies to the common parameters above. For clarity, multiplication
by \(\delta_p\) embeds the local old factor into the full one with
new cokernel. Modulo common local parameters the full factor is Artin
Gorenstein, so the annihilator of the inertia entries has the length
of the old factor and equals the image of this embedding. Thus
multiplication by the list of inertia entries embeds the new factor
into copies of the full one with a unit maximal minor over the local
parameter base. The cokernel is free over that base. Tensoring with
the other factors gives a maximal Cohen–Macaulay cokernel, so the
global parameters and \(2^{m_p}\) preserve injectivity. This is the
annihilator condition of the cut lemma. The inertia entries evaluate
to \((n_p)\) by the projected period calculation. Removing the cut
therefore adds exactly \(m_p\) to the length. Consequently
\[
                 l_i\ge L(C)=L(B)+\sum_{Q\cup R_0}m_p .
\]
Now \(m_p\ge1\) and \(j\le t\), proving (4). \(\square\)

## Adding the factors

The Kummer injection and the \(\mathcal O_f\)-action give
\[
 A(\mathbf Q)/2A(\mathbf Q)\hookrightarrow\operatorname{Sel}_2(A/\mathbf Q)
       =\bigoplus_i e_i\operatorname{Sel}_2(A/\mathbf Q).
\]
There are no rational points of order two by irreducibility.
In fact the free part tensored with \(\mathbf Z_2\) is a product
of free \(\mathbf Z_2\)-modules of rank
\(\dim_K(A(\mathbf Q)\otimes\mathbf Q)\), as seen after inverting 2.
Summing (4) via (2) proves (1), since \(k\ge1\) for each factor
and \(\nu_i\le1\). For \(d=2\) this counts two copies of the
**\(K\)-rank**, or one copy of the ordinary rank. \(\square\)

## A surface at level 318

**Computation (Unequal lengths for a split pair).**

At \(318=2\cdot3\cdot53\) take the unique new orbit with
\(P(a_5)=0\), \(P(X)=X^2-X-4\). It has \(K=\mathbf Q(\sqrt{17})\),
\(a_7=1-a_5\), \(a_2=a_3=a_{53}=1\). Order the primes by
\(a_5\bmod2=0,1\). Each system has trace one at either 7 or 5.
Hence both images contain an element of order three. An image of
order three alone is impossible. It would have trivial inertia at
every bad prime by the toric description, hence give an everywhere
finite-unramified cubic field. Thus both images are \(S_3\) and
the trace at 5 separates them.

| Integral lattice | Rank | Nonunit Smith factors of the quotient by the two rational summands intersected with the lattice | Dyadic exponents by prime |
|---|---:|---|---|
| Full Hecke order | 51 | \(104,4\) | \(2,3\) |
| Image on newforms | 9 | \(4,4\) | \(2,2\) |
| Cuspidal cohomology, both signs | 102 | \(104,104,4,4\) | \(2,3\) |

The polarization has type \((4,104)\), giving \(m_f=416\) and
\(v_2(m_f)=5\). Taking the maximum would give only 3. Restricting
to newforms loses a power of two on the second factor. As a separate
deduction with the inputs of (4), the first factor has \(s_1=0\),
so the \(K\)-rank is zero. No rank computation enters the table.

**Method.** The [checker](hecke-slice-profiles/replay/watkins_surface_318.gp)
uses exact rational matrices. By the
[Agashe–Stein Sturm generation theorem](sources/agashe-stein-hecke-generation-sturm.pdf)
the \(T_n\) through \(318(1+1/2)(1+1/3)(1+1/53)/6=108\)
span the order additively. Under the coefficient duality they are
the rows of the coefficient matrix (the additional constant row is
zero). Column Hermite form on its transpose gives a basis, also
after restriction to the new space. Multiplication by \(T_5\) acts
by the transpose of its cusp-form matrix. The other calculation uses
[PARI's mslattice and mspetersson](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Modular_symbols.html#mslattice)
on the full cuspidal subspace. In weight two this is integral parabolic
cohomology, equivalently \(H^1(X_0(N)(\mathbf C),\mathbf Z)\)
since homomorphisms to \(\mathbf Z\) kill elliptic stabilizers and
the parabolic condition kills cusp loops. The pairing is checked
alternating and unimodular, with \(T_5\) self-adjoint.

For each integral matrix \(C\) of \(T_5\), concatenate saturated bases
of the rational kernel and image of \(P(C)\) into \(B_0\).
The kernel has rank two on both orders and four in cohomology,
lies in the new part, and \(B_0\) is invertible over \(\mathbf Q\).
Thus the two summands isolate exactly this orbit and its complement.
On cohomology, optimality identifies the first saturated summand
with \(\pi^*H^1(A,\mathbf Z)\) since the map on homology is onto.
The restricted intersection form represents \(\pi\pi^\vee\) under
duality, up to sign. Its Smith factors give the stated type and
agree with the lattice quotient. On each quotient \(P(C)=0\) and
the 2-part is killed by 8. The roots modulo 8 are 4 and 5, so
\(5-C,C-4\) project onto the two parts. Their image exponents are
read off from the dyadic denominators of \(B_0^{-1}(5-C)\) and
\(B_0^{-1}(C-4)\). The Smith factors and exponent sums check the
lengths separately.

Replay from the repository root with PARI/GP 2.15.4.

~~~sh
cd research/arithmetic/hecke-slice-profiles
gp -fq -s 256M replay/watkins_surface_318.gp </dev/null | cmp data/watkins_surface_318.txt -
~~~

The [retained output](hecke-slice-profiles/data/watkins_surface_318.txt)
matched on internal replay. Swapping the expected full-order depths
was rejected. This single example tests the integral comparison,
without testing the general deformation argument.

## Scope of verification

The argument uses the specific rank-two deformation calculations
linked above and the stated external inputs. The split comparison
also works at odd levels, but the deformation proof here uses
multiplicative two. A nonsplit dyadic factor need not have the binary
equivariant section used in the tangent count. For coincident residual
systems (3) measures the loss, and integral Selmer splitting may also
fail. Neither case is covered by (1).

Independently check the projected period cocycle at 2, the unmarked
application of FM and the strict parameter count with all odd marks.
The [separate elliptic audit](HECKE_WATKINS_ELLIPTIC_AUDIT.md) has
a narrower scope. There is no external review or formal verification
of (1).
