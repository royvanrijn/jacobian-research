# The 3-spin presentation in genus two

Work on complex stacks with rational coefficients. Write
\(X_n=\mathcal M^{\rm ct}_{2,n}\), \(S_n\) for its decorated tree
algebra and \(F_n^{\rm rel}\) for the image of Pixton's 3-spin ideal.
Use \(T_n=S_n/F_n^{\rm rel}\) and write \(J_n\) for the span in \(T_n\)
of the trees with two elliptic vertices. Degrees of rings are codimensions.
A graph denotes the gluing push, with no division by its automorphisms
unless indicated.

**Theorem P1 (Compact type).** For every \(n\ge0\), the maps
\[
           T_n \longrightarrow R^*(X_n)
                  \longrightarrow RH^{2*}(X_n)
\]
are isomorphisms. Here the middle ring is tautological Chow, and the
last is the image in cohomology. The dimension in each degree is (11)
below, including the full contribution from the radical.

This settles the compact-type equality in
[Canning–Larson–Schmitt (CLS), v2, Conjecture 5](https://arxiv.org/pdf/2607.02249)
in genus two. The other equality in that conjecture, for stable curves,
fails in genus two. We determine its precise range in P5 below.
The distinction is essential because the counterexample of
[Canning–Kong–Pandharipande–Petersen–Pixton–Schmitt (CK), v1, Theorems 1.2–1.3](https://arxiv.org/pdf/2611.17536)
consists entirely of graphs killed on passage to trees.

The issue in passing from the [genus-two kernel proof](GENUS_TWO_GORENSTEIN_KERNEL.md)
to this presentation is that a Chow relation need not be available in
\(T_n\). We obtain a relation on *separating* trees by reducing
\(b_{12}b_{13}b_{14}\) two ways. The two reductions differ on the
normalization, even after identifying double cuts. This supplies the
two missing dimensions at four markings. An independent polarization
of the double ramification relation gives the six-mark Pfaffian.
Neither step uses a computed relation rank. In particular the symmetry
used in [CLS, p. 8, footnote 3](https://arxiv.org/pdf/2607.02249)
does not give a rank bound for \(T_4^3\).

## The operations

We use [Pixton, thesis, §§5.2–5.4, Proposition 5.4](https://websites.umich.edu/~pixton/papers/tautological.pdf)
for the ideal of vertex insertions and its stability under forgetful
and gluing maps in both directions. See also CK §7.1. The inclusions
of ideals giving the two surjections in P1 are as in CLS §1.3.
For genus zero and one we use CLS Corollary 12 and its proof, including
the result on stable genus one. The underlying undecorated genus-one
presentation is [Petersen, v2, pp. 2–6, Theorems 1.1, 1.3 and 1.4](https://arxiv.org/pdf/1205.1586).
[Pandharipande–Pixton–Zvonkine (PPZ), v3, §3.6](https://arxiv.org/pdf/1303.1043)
give WDVV and identify the four-point genus-one equation with Getzler's
modulo the elementary relations. Decorations reduce to undecorated
strata by CLS Theorem 14 in these genera. Indeed degree \(e\) requires
\(e+1\) rational vertices in genus zero and \(e\) in genus one, hence
at least \(e\) edges even for non-trees.

A common refinement of a graph with a circuit still has a circuit.
Adding a leg and stabilizing after forgetting a leg preserve the first
Betti number, including when subdividing or contracting an edge.
A separating gluing adds the Betti numbers, and a refinement along a
specified separating edge with a circuit has a circuit on some factor.
Thus products, forgetting in both directions and separating gluings in
both directions descend to trees and preserve the induced ideals.
For a pullback to a product we mean the sum of the factor ideals.
In particular, for forgetful maps \(P,Q\) and any strata class \(\alpha\),
\[
                z\longmapsto Q_*(\alpha P^*z)                    \tag{1}
\]
preserves 3-spin relations. On a cut tree adding a leg sums the two
choices of side with the respective forgetful pullbacks. Multiplication
restricts the multiplier to the cut by the graph product, including
the normal factor \(-\psi_+-\psi_-\) at a shared edge. Forgetting
ordinary marks pushes on the two sides with the cut flags retained.
Both elliptic sides stay stable. These formulas follow by distinguishing
the cut in the common refinements and then removing that distinction.
They prove the compatibility of (1) with gluing and show that \(J_n\) is
an ideal stable under the forgetful operations.

For clarity about vertex truncation, the graph identities can first be
expanded with formal decorations. In one pullback a previously discarded
vertex term of degree above its dimension could become admissible only
in top degree on the enlarged vertex. In positive genus it still vanishes
on compact type by CLS Theorem 14. Indeed a stable tree of genus \(g>0\)
with \(m\) legs has at most \(g-2+m\) rational vertices by summing
valences, whereas degree \(e\) requires at least \(e-g+1\).
In genus zero use actual Chow and Corollary 12. Under a forgetful push
at a stable vertex dimension and degree both drop by one. At a contracting
trivalent vertex only the unit contributes. Thus the usual calculations
with the forgetful and projection formulas are valid in the indicated quotient.
In particular \(T_0^{\ge2}=0\). We use \(D\) for the
unordered separating divisor of \(X_0\), half the gluing push, also
pulled back to any number of markings. Put \(t=\kappa_1(X_0)\).
The compact part of \(R^1_{2,\varnothing}\) in PPZ notation is
\(60t-84D\), so \(t=7D/5\).

## Explicit quadratic lifts

Let \(D_I\) be a rational-tail divisor with label set \(I\), \(|I|\ge2\).
Set
\[
 K_i=\psi_i-\sum_{I\ni i}D_I,\qquad
 d_{ij}=\sum_{I\supseteq\{i,j\}}D_I,\qquad
 a_i=K_i/2,\qquad b_{ij}=d_{ij}-a_i-a_j .
\]
The first two classes pull back from one and two marks. On \(D_I\)
all the \(K_i\) for \(i\in I\) become the class \(K_*\) at the root
attachment, \(d_{ij}=-K_*\) for two labels inside, and \(d_{ik}=d_{*k}\)
for \(k\) outside. Indeed the strict subtails separating \(i\) from
the tail flag \(r\) sum to \(\psi_i+\psi_r\) on the tail, and those
containing both \(i,j\) sum to \(\psi_r\). Combine these genus-zero
identities with the normal factor and the strict supertails. In particular
\(d_{ij}^2=-K_i d_{ij}\), \(K_i d_{ij}=K_j d_{ij}\).

We give representatives on separating graphs for four quadratic
expressions. These formulas are in \(T\), before quotienting by \(J\).
For \(m=1,3\) let \(E_m\) be the sum of **only**
the two-elliptic trees in the PPZ relation \(R^2_{2,1^m}\)
[Definitions 0.1–0.2, pp. 6–8](https://arxiv.org/pdf/1303.1043).
Both satisfy \(3\cdot2>1+m\). This is an explicit short graph sum.
For each such tree with \(e=1,2\) edges take degree \(2-e\) of
the product of
\[
 1+60\zeta_v\kappa_1(v),\qquad \zeta_v+84\psi_i,\qquad
 60\zeta_v\zeta_w-84
 +32760(\zeta_v\psi_v+\zeta_w\psi_w)
 -27720(\zeta_v\psi_w+\zeta_w\psi_v)
\]
over vertices, legs and edges respectively. The last two \(\psi\)'s
are evaluated on the incident half-edges. Reduce \(\zeta_v^2=1\),
take the coefficient of \(\prod_v\zeta_v^{g(v)-1}\) and divide by
the graph automorphism order.

Use \(W_i=K_i^2,\ U_{ij}=K_iK_j,\ P_{ij}=K_i d_{ij}\) and
\(C_{ij}=P_{ij}-U_{ij}/2\). On three marks let
\(Q_i=K_i d_{jk}\) for the complementary pair,
\(T=D_{123},\ H_0=K_1T,\ \delta=d_{12}d_{13}\).
Here and below sums over pairs count each once. Put
\[
 L=\delta+\sum P_{ij}-\tfrac12\sum Q_i
                   -\tfrac14\sum U_{ij}+\tfrac58\sum W_i .
\]
Then the equations providing the representatives are
\[
\begin{aligned}
 51840 W_i &= E_1+8640t K_i,\\
 82944 L &= E_3+8640t\left(\sum K_i+2\sum d_{ij}-4T\right),\\
 3 C_{12} &= \pi_*(\psi_3 L)-\tfrac{23}{8}(W_1+W_2)
              +t\left(\tfrac12d_{12}+\tfrac14(K_1+K_2)\right),
                                                               \tag{2}
\end{aligned}
\]
where \(\pi\) forgets 3. Use the preceding right sides recursively,
replacing \(t\) by \(7D/5\). This produces separating representatives
without any choice of a solution of a relation matrix.

Here is the expansion verifying (2). In the one-vertex term the
polynomial for \(m=1,3\) is
\[
 1800\kappa_1^2-25920\kappa_2+5040\kappa_1\sum\psi_i
             +7056\sum_{i<j}\psi_i\psi_j-32760\sum\psi_i^2 .
\]
The first two coefficients come from
\(60^2(\kappa_1^2+\kappa_2)/2-27720\kappa_2\).
For one mark substitute \(\kappa_1=t+K_i,\ \kappa_2=W_i\).
For three use
\[
 \psi_i=K_i+d_{ij}+d_{ik}-T,\quad
 \kappa_1=t+\sum K_i+\sum d_{ij}-T,\quad
 \kappa_2=\sum W_i+\sum P_{ij}+\delta .
\]
These follow by adding one mark at a time using
\(\kappa_j=\pi^*\kappa_j+\psi_{\rm new}^j\).
In multiplying use \(d_{ij}T=-H_0,\ T^2=-2H_0-\delta\) and
\(D_{ij}T=\delta+H_0\), independent of the pair by the point relation
on \(\overline{\mathcal M}_{0,4}\). In particular all \(d_{ij}d_{ik}\)
are the same. The coefficients away from \(t\) and \(E_3\) are

| Trees | \(\sum W\) | \(\sum U\) | \(\sum P\) | \(\sum Q\) | \(\delta\) | \(H_0\) |
|---|---:|---:|---:|---:|---:|---:|
| One vertex | −51840 | 20736 | −58824 | 32832 | −27504 | −18720 |
| Pair tail | 0 | 0 | −24120 | 8640 | −57240 | −10800 |
| Triple tail | 0 | 0 | 0 | 0 | −9000 | 18720 |
| Nested tails | 0 | 0 | 0 | 0 | 10800 | 10800 |

For a pair tail \(ij\), the attaching mark \(*\) and remaining label
\(k\) on the root give \(3600\kappa_1+5040\psi_k-27720\psi_*\).
For the triple tail the root gives \(-5040\kappa_1+32760\psi_*\)
and the rational factor contributes
\(60(60+3\cdot84)-27720=-9000\) times a point. Each chain
has coefficient \(60^2\). Adding the \(t\)-terms gives the second
right side of (2) besides \(E_3\), and the table sums to \(-82944L\).

For the last equality of (2), applying \(\pi_*(\psi_3\,\cdot)\) to
\(\delta,\sum P,\sum Q,\sum U,\sum W\), respectively, gives
\[
 -P_{12},\quad 6P_{12},\quad 4P_{12}+t d_{12},\quad
 6U_{12}+W_1+W_2+t(K_1+K_2),\quad 5(W_1+W_2).
\]
Indeed \(\psi_3\) kills the two pair tails containing 3 and integrates
to one on the triple tail. Thus \(\pi_*\psi_3=4\),
\(\pi_*(\psi_3 K_3)=t+K_1+K_2\) and
\(\pi_*(\psi_3 K_3^2)=\kappa_2(X_2)-P_{12}=W_1+W_2\).
Substitution gives the stated formula.

In particular the four differences in the curve-power presentation are
\[
\begin{aligned}
 a_i^2 &= W_i/4,\\
 S_{ij}:=a_i b_{ij} &= C_{ij}/2-W_i/4,\\
 b_{ij}^2+4a_i a_j &=-3C_{ij}+(W_i+W_j)/4,\\
 R_{123}:=b_{12}b_{13}-a_1 b_{23}
   &=L-\tfrac32(C_{12}+C_{13})-C_{23}+W_1/4-\tfrac58\sum W_i .
                                                               \tag{3}
\end{aligned}
\]
These identities follow by expanding \(b\). Denote the separating
representatives obtained from (2) by hats, with relabelling understood.

## The space of separating tuples

We recall precisely what we need from the earlier proof. Write \(F_n=C[n]\)
for the smooth-curve fibre, \(A_n^j=H^j(F_n)\), \(G=\operatorname{Sp}(H^1(C))\).
Over the ordered split curve \(E\cup E'\) let \(Y_n\) be the fibre,
with \(H=(\mathrm{SL}_2\times\mathrm{SL}_2)\rtimes S_2\) acting on
cohomology by monodromy and interchange. Use \(q=2d-2,\ r=2n+2-2d\).
Let \(U_n^q\) denote the \(H\)-fixed part of the \(V_{2,2}\)-isotypic
part of \(A_n^q\), where \(V_{l,k}\) has symplectic highest weight
\((l,k)\). The notation \(U_{ij}\) above is only for the product of two
\(K\)'s.

A tuple assigns to each ordered cut \(I|I^c\) a product class (or sum
of products) of degree \(d-1\) on the two elliptic factors with their
attaching flags. Impose invariance under swap. Its image in \(J_n^d\)
is half the sum of the gluing pushes. To pass from a separating tree
to a tuple, choose any path edge, cut it and add both orders, with
multiplicities. This includes coinciding orders at \(n=0\).
The associated functional on \(H^r(Y_n)^H\) is
\[
             \beta\longmapsto
           \sum_I\int_{Y_{n,I}} z_I\,\beta|_{Y_{n,I}}.             \tag{4}
\]
There is no half in (4). Here \(Y_{n,I}\) is the corresponding component
of the normalization with the elliptic curves fixed.

In this convention there are surjections
\[
 {\cal D}_n^d:=(H^r(Y_n)^H)^\vee
       \xrightarrow{\Phi_T} J_n^d
       \longrightarrow J_{n,\mathrm{Chow}}^d,\qquad
 \ker({\cal D}_n^d\to J_{n,\mathrm{Chow}}^d)=\iota U_n^q ,
 \quad
 \iota(w)(\beta)=\int_{F_n}w\,\mathrm{sp}(\beta).                 \tag{5}
\]
The rightmost space is the span of separating pushes in actual Chow.
The last kernel and the injectivity of \(\iota\) are the
[exact sequence after G5](GENUS_TWO_GORENSTEIN_KERNEL.md#dimension-comparison).
Here \(\mathrm{sp}\) is special-to-nearby specialization. That sequence
was proved for actual classes independently of any completeness assertion.

The new factorization through \(J_n^d\) follows as follows.
On each factor the compact-type 3-spin quotient identifies with the
invariants on the elliptic fibre by CLS Corollary 12 and
[Petersen, v4, Proposition 3.1(i) and Remark 3.2](https://arxiv.org/pdf/1310.7369).
Use Künneth before taking swap invariants. By
[the normalization calculation in G5](GENUS_TWO_GORENSTEIN_KERNEL.md#relations-on-the-separating-boundary),
(4) is onto the dual and its kernel is spanned by differences of
pushes from double intersections. For nested cuts \(I\subsetneq J\)
the middle component has the labels \(J\setminus I\) and both flags
and has genus zero. The lifts of its classes and those on the outside
elliptic components are therefore well defined modulo the factor
3-spin ideals. Pushing along either cut and then gluing gives literally
the same tree. This proves the first arrow of (5). In particular one
can prove a relation by an equality of functionals *before gluing*.
Equality only in the final Chow space would not suffice.

## Four markings

**Lemma P2 (Separating relation).** Let \(M=14|23,\ N=13|24,\ P=12|34\).
For \(M=1l|jk\) define the tuple
\[
  Z_M=\widehat R_{1jk}\, b_{1l}+\widehat S_{1l}\, b_{jk}
\]
by pulling to four labels and restricting the multipliers to each cut.
Define \(Z_N,Z_P\) by the same rule. Denote by \(\Delta_M^\partial\)
the separating representative of the paired Abel–Jacobi difference
[G5, (18)](GENUS_TWO_GORENSTEIN_KERNEL.md#the-four-mark-relation-before-pushforward)
for the pairs of \(M\). In \({\cal D}_4^3\) one has
\[
       \Delta_M^\partial=-\tfrac23(2 Z_M-Z_N-Z_P),\qquad
                    \Phi_T(\Delta_M^\partial)=0.                 \tag{6}
\]
The three representatives span \(\iota U_4^4\).

**Proof.** By (2)–(3) the glued class of every \(Z\) in \(T_4\) is
\[
 (b_{1j}b_{1k}-a_1 b_{jk})b_{1l}+a_1 b_{1l} b_{jk}
                  =b_{12}b_{13}b_{14}.
\]
Thus \(Z_M-Z_N\) already gives a 3-spin relation and lies in the
kernel in (5). We identify its functional, keeping track of the scalar.

Contract a component to the corresponding product of elliptic curves
by recording the positions of the labels relative to the flags. Write
\(h_{ij}=[\mathrm{diag}_{ij}]-p_i-p_j\) on a single elliptic curve
power, with \(p_i\) the origin class. This is its degree \((1,1)\)
Künneth tensor. Evaluate a tuple by pushing to these powers and
taking degree one at every label. These tests are well defined on
(4). Indeed they pair with pullbacks from \((E\cup E')^4\), using
\(H^1(E\cup E')=H^1(E)\oplus H^1(E')\). A tensor specifying a side
for each label restricts to zero on every other component. Pair with
invariant tests by averaging, or use perfect duality on invariants.
The contractions are birational on each component.

These tests detect \(\iota U_4^4\). Under specialization the two
elliptic planes give \(H^1(C)\), since the node is separating.
For example one may take cycles away from the node in a smoothing,
which give symplectic bases on both sides. The maps forgetting to
one label commute with specialization. All copies of \(V_{2,2}\)
in degree four at four labels lie in the pullback of
\(H^1(C)^{\otimes4}\) by the weight bound in
[G3](GENUS_TWO_GORENSTEIN_KERNEL.md#the-projection-and-all-its-multiplicities).
Duality there is perfect by the degree-one map to \(C^4\).
The multiplicity space, with the odd Künneth signs, is the two-dimensional
\(S^{(2,2)}\) by G3. Thus each transposition has a one-dimensional
negative eigenspace on \(\iota U_4^4\).

Let \(c,c_0\) be the coefficients of \(h_{23}\) after pushing
\(\widehat R_{123}\) to elliptic powers on \(1|23\) and
\(\varnothing|123\), respectively. We claim
\[
                            c-c_0=1/2.                            \tag{7}
\]
Here is a direct computation from (2). The \(W_i\) terms cannot
supply \(h_{23}\), and among the \(C\)'s only \(C_{23}\) can, with
identical coefficient on these two cuts. The term in \(t\) in \(L\)
also contributes equally, since only \(d_{23}\) contributes to this
projection. The triple tail contracts to codimension two or is absent.
In \(E_3\) an edge between the elliptic vertices contributes its constant
\(60\zeta_v\zeta_w\) on \(1|23\) and \(-84\) on \(\varnothing|123\)
when the decoration contributing \(h_{23}\) is on the side of \(23\).
The coefficient from that side is \(60+2\cdot84\). In fact each
of \(\kappa_1,\psi_2,\psi_3\) contributes one diagonal, while the
flag cotangent class and \(\psi_1\) contribute none. This follows by
successively forgetting to the flag on the elliptic factor. A collision
of two moving points contributes once, and collisions of three points
or of two with the flag contract to codimension at least two.
The linear edge terms involve only flag classes. With a second edge
only a pair tail \(23\) contributes, adding \(60\) to the same factor
by the parity at its trivalent vertex. A bridge puts a label at
the origin and cannot contribute this diagonal. Hence the difference
is \((60+84)(60+168+60)/82944=1/2\), proving (7).
This calculation is unchanged by double-cut differences, which here
are supported on collisions with the flag.

For a matching \(M\), let \(A_M\) be the sum of the two tensors
\(h_{14}h_{23}\) with both pairs on the same elliptic curve, \(B_M\)
the sum with the pairs on opposite curves, and \(T_M=A_M+B_M\).
Use the analogous notation for the other matchings. Let \(e\) be the
coefficient of \(h_{14}\) in \(\widehat S_{14}\) on \(14|\varnothing\).
The degree-one-at-each-label tensor of \(Z_M\) is
\[
                  (c_0+e)A_M+(c+e)B_M .
\]
Indeed \(b_{ij}\) supplies \(h_{ij}\) on the same side and has no
such term across the cut. In using this rule one must check exceptional
divisors. Retain just \(i,j\) and the flag on their side.
The two-label tail there is the proper transform of a diagonal on
the elliptic square with fixed origin. Its pullback \(d_{ij}\)
to all labels already includes the strict supertails. It differs
from the total pullback of the diagonal by divisors over \(x_i=x_j=0\). After multiplication by a
divisor, their push is zero or supported on that codimension-two
center, which misses the other labels. The rest follows by projection
formula. Likewise an exceptional divisor pulled from three labels
has image of codimension at least two involving at most those three
labels, and cannot contribute. This also explains why the coefficients
of the pulled-back tuples are the original ones.

On the same tests the tensor for \(\Delta_M^\partial\) is
\[
                 A_M-\tfrac25 T_M+\tfrac15(T_N+T_P).              \tag{8}
\]
Indeed the two first-factor zero products in G5 (18) give \(A_M\).
The subtracted term is \(2(\theta_1\theta_2-\eta_{12}^2/4)/5\)
for differences \(x_1-x_4,x_2-x_3\). On each elliptic plane the
pair part of the mixed divisor is
\(-h_{12}+h_{13}+h_{42}-h_{43}\), up to overall sign.
Its square contributes twice the other two matchings, including
the terms with different planes. All products use the graded
Künneth convention. The difference pullback of theta gives the
diagonal on each plane. This proves (8).

By G5 (18)–(20), \(\Delta_M^\partial\) maps to zero in Chow, so
it too is in \(\iota U_4^4\). The transposition interchanging 3 and
4 negates both \(Z_M-Z_N\) and \(\Delta_M^\partial-\Delta_N^\partial\).
Compare the coefficients on \(B_M-B_N\) minus those on \(A_M-A_N\).
These coordinates are unambiguous. The former tensors are supported
on different assignments from the latter, and two distinct elliptic
pairings on four positions are independent, as is seen by evaluating
on symplectic basis vectors. By (7) the difference is \(1/2\) for the
first vector and by (8) it is \(-1\) for the second. The negative
eigenspace is a line, so
\(\Delta_M^\partial-\Delta_N^\partial=-2(Z_M-Z_N)\).
The sum of the three \(\Delta^\partial\)'s is zero by invariance
and the absence of a trivial summand in \(S^{(2,2)}\).
This gives (6), and irreducibility gives the spanning assertion.
In particular the proof uses the Chow kernel to identify a specific
linear combination of 3-spin consequences, without inferring the
vanishing of that combination in \(T_4\) from Chow.

## Six markings

**Lemma P3 (Pfaffian).** Let \(O_{ij}\) be the sum of the unordered
elliptic cuts separating \(i\) from \(j\). It pulls back from two
labels. In \(T_6\) one has
\[
  \sum_{\text{perfect matchings }M\text{ of }[6]}
            \prod_{ij\in M}\left(b_{ij}+\tfrac35D-\tfrac12O_{ij}\right)
                 =0 .                                           \tag{9}
\]
In particular the sum of the fifteen products of the uncorrected
\(b_{ij}\)'s is zero modulo \(J_6\). The plus signs incorporate
the odd Künneth degrees.

**Proof.** We use the untwisted double ramification relations.
[Clader–Janda, v3, Theorems 1.2 and 1.5, (6)–(9) and §6](https://arxiv.org/pdf/1601.02871)
place their degree \(>g\) terms in the **3-spin ideal**.
To check the precise lift, start with one negative entry and
\(\sum A_i=0\). Their §6.1 takes the constant term of \(r^{-g}C^r_{g,n}\)
in the strata algebra. In §§5.1–5.3 the vertex factors on a tree
contribute \(\prod r^{g(v)}=r^g\), cancelling this prefactor, with
a unique assignment of residues. At a half-edge the residue \(w\)
is congruent to \(\pm A_I\) for the corresponding cut. For large \(r\)
it is a fixed integer or that integer plus \(r\). In their (17) the
coefficient of \(z^k\) in \(\log (R_C^r)^{-1}\) involves
\(r^{2k}B_{k+1}(w/r)\), with \(B\) the Bernoulli polynomial.
This is divisible by \(r^{k-1}\), and at \(k=1\) the log coefficient
has constant term \(A_I^2/2\). The unit translation has zero constant
term. Thus the legs give \(\exp(A_i^2\psi_i/2)\) and each edge gives
\((1-\exp(A_I^2(\psi_++\psi_-)/2))/(\psi_++\psi_-)\),
graph by graph. Consequently the degree-three tree relation in genus
two is \(H(A)^3/6=0\), where
\[
 H(A)=\tfrac12\left(\sum_i A_i^2\psi_i
                   -\sum_{\text{one-edge trees }e} A_{I_e}^2[e]\right),
 \qquad A_I=\sum_{i\in I}A_i .
\]
Here we have positive marking count, and each edge is counted once.
The exponential expansion is formal in the strata algebra. A split
of nonzero weight occurs at most once in a tree. Two path edges
giving the same unordered partition would have either no intervening
labels, impossible by stability, or all labels between them, giving
weight zero. Rational tails have their genus-zero side distinguished.
A tree with all edge weights nonzero has no automorphism fixing the
labels, since each terminal branch contains a label. Repeated
use of a single edge gives powers of its normal class, producing the edge
series in (7) of Clader–Janda, and distinct compatible edges give their
tree. Their argument in §6 first treats one negative weight. Positive
integral values for all but the last weight are Zariski dense on the
sum-zero hyperplane after the last is filled in. The tree expression is
polynomial there, so all coefficients lie in the same rational ideal
(extension to complex scalars is faithful). No twisted version is needed.

Use twelve labels \(i,i'\), \(1\le i\le6\), of weights \(x_i,-x_i\).
For \(i\ne j\) the negative of the \(x_ix_j\) coefficient of \(H\) is
\[
 L_{ij}'=d_{ij}+d_{i'j'}-d_{ij'}-d_{i'j}
       +\sum_{I|I^c}
          (\mathbf 1_I(i)-\mathbf 1_I(i'))
          (\mathbf 1_I(j)-\mathbf 1_I(j'))[I|I^c],
\]
where the sum uses unordered elliptic cuts. Each factor pulls back from
its own four labels. Taking the squarefree coefficient of the cubic
divided by six gives the negative of the matching sum in the \(L_{ij}'\).
Multiply by \(\prod a_{i'}\) and forget the primed labels. By (1) this
is a 3-spin consequence. For each matching the projection formula allows
one to treat the two primed labels of one pair at a time.

In detail, for forgetting \(u\) with all other labels retained,
\[
       \pi_*a_u=1,\quad \pi_*(a_u d_{iu})=a_i,\quad
                       \pi_*a_u^2=t/4 .
\]
The first follows from the dualizing degree. In the second only the
two-label tail pushes dominantly, with \(K_u=K_i\) there. For the third
one may check in Chow by CLS Corollary 13 in the target degree one.
The universal curve maps with degree one to the pullback of \(X_1\)
over \(X_0\) by stabilization. Apply projection formula and flat base
change to \(K_u^2\). The same formulas hold with a primed label as
\(i\), giving \(d_{ij}-a_i-a_j+t/4\) from the four diagonal terms.
For the cut term, over a fixed target cut the four choices of sides
of \(i',j'\) each have integral \(1/4\) against \(a_{i'}a_{j'}\).
Indeed the dualizing class has degree one on each elliptic side,
and the two positions vary independently on the dense configuration
locus. Equivalently push one at a time with the flags retained.
Only the assignment opposite to each respective unprimed partner has
nonzero coefficient. Its sign is positive for partners \(i,j\) on
the same side and negative otherwise. Thus the cut term gives
\(D/4-O_{ij}/2\). Using \(t=7D/5\) yields (9).

## Passage to every marking count

**Lemma P4 (The two bounds).** Smooth restriction identifies
\(T_n/J_n\) with \((A_n^{2*})^G\). For \(1\le d\le n+1\)
the kernel of \(\Phi_T\) in (5) equals \(\iota U_n^q\).

First work modulo \(J_n\). The only positive vertex has genus two.
At a vertex carrying decorations of degree \(e\ge2\) apply CLS
Theorem 14 there and glue. Each surviving term introduces at least
one new edge. Iterating terminates by stability. Genus-zero
decorations reduce to strata. In degree one on the genus-two root
use \(\kappa_1=t+\sum_i K_i+\sum_I(|I|-1)D_I\) by successive
forgetting. The \(t\)-term lies in \(J\). Root decorations lift via
one representative for each attached tail, by the restriction rules
above (2). In detail a root \(K\) lifts from that representative
and a root tail divisor lifts from the union of its label blocks.
The latter inserts a transverse compatible edge. Intersecting the
distinct tail divisors gives the original undecorated tree, since
each edge is distinguished by its set of labels. This proves generation
by \(K_i,D_I\).

Eliminate \(D_{\{i,j\}}\) by \(d_{ij}\). The remaining tail subsets are
nested or disjoint, and the coefficient in the point and diagonal
variables needs only one representative per maximal block, including
singleton blocks. The straightening in
[G4, (13)](GENUS_TWO_GORENSTEIN_KERNEL.md#lifting-the-rational-tail-relations)
uses only the restriction rules above and incompatibility of splits.
Explicitly, for a block \(I\) with \(b\) children, including singletons,
choose a tree \(\tau\) on one representative per child. Then
\[
 \prod_{\substack{J\text{ child}\\ |J|>1}}D_J
       \prod_{ij\in\tau}
        \left(d_{ij}-\sum_{L\supseteq I}D_L\right)=0.            \tag{10}
\]
Indeed each selected tail must contain both incident children and
miss some label of \(I\). By compatibility and connectedness one
maximal selected tail would contain all the children. Solving for
\(D_I^{b-1}\) times the child product decreases the exponent vector
lexicographically in order of increasing subset size. Hence positive
exponents satisfy \(1\le e_I\le b-2\) in the resulting span.

By (3) and (9) all the relations of
[Tavakol, v1, Theorem 1.3 and Lemma 1.5](https://arxiv.org/pdf/1101.5242)
hold among the coefficients modulo \(J_n\), pulled back from their
own labels. His perfect pairing gives the same presentation in
cohomology, since the top point product has degree one.
For a forest with \(c\) roots its coefficient space therefore has
dimension at most \(\dim H^{2d-2\sum e_I}(C^c)^G\) by
[Petersen–Tommasi, v1, Propositions 4.1–4.2](https://arxiv.org/pdf/1210.5761).
Summing gives \(\dim(A_n^{2d})^G\) by
[Li, v2, Theorem 4.2](https://arxiv.org/pdf/math/0611459).
The decomposition is equivariant since it uses relative diagonals,
Chern classes and the boundary of the configuration compactification.
Restriction surjects by Petersen–Tommasi, so the bound is sharp.

For the other assertion start with \(\Delta_M^\partial\) of P2.
Apply (1) with \(P,Q\) retaining respectively four old and \(n\)
new labels, and \(\alpha\) of codimension \(d+1\).
Every resulting tuple glues to zero in \(T_n\). On the components
we may compute with ordinary classes because the two elliptic
factors already have complete presentations. In particular any
strata lift of a tautological multiplier gives its usual restrictions
there. By [G5, (18)–(20)](GENUS_TWO_GORENSTEIN_KERNEL.md#the-four-mark-relation-before-pushforward)
the resulting functional is \(\iota(T_\alpha w_M)\), where
\(\Delta_M^\partial=\iota(w_M)\) and \(T_\alpha\) is the corresponding
smooth-fibre map \(A_4^4\to A_n^q\).

To recall why the formula applies, the split insertion on the abelian
power is a single class restricting to all components. It extends
topologically along a transverse disk by smooth proper base change
for the abelian family. The test \(\beta\) in (4) extends after
shrinking the disk by proper base change. Multiply by \(\alpha\)
and the two pullbacks. The sum of integrals on the components equals
the nearby integral because the central fibre has multiplicity one
on each cut (the smoothing parameter is the product along the path).
The nearby integral is \(\int_{F_n}T_\alpha(w_M)\,\mathrm{sp}(\beta)\).
This is a calculation of the functional. Its vanishing after formal
gluing was proved by (1) and (6).

Every \(G\)-map in these degrees occurs. Fibre duality represents it
by an invariant on \(F_4\times F_n\). Pull this back along the proper
degree-one map from \(F_{4+n}\), and lift by Petersen–Tommasi.
The cohomological degree is \(4+q=2(d+1)\), and projection formula
recovers the specified map, as in G3 (10). By semisimplicity, maps
supported on \(V_{2,2}\) alone take the nonzero \(w_M\) to all of
\(U_n^q\), since this irreducible has one \(H\)-fixed line.
Hence \(\ker\Phi_T\) contains \(\iota U_n^q\), and (5) gives the
reverse inclusion.

## Dimension comparison

Write \(B_n^j=\ker(H^j(Y_n)\xrightarrow{\mathrm{sp}} A_n^j)\) and
\(M_{n,a}^j=\operatorname{Hom}_G(V_{2a,2a},A_n^j)\).
The specialization is surjective, \(B_n^r\) is dual up to twist to
\(B_n^{2d}\), and \(A_n^r\) to \(A_n^q\), by
[Petersen, v4, Theorem 2.1](https://arxiv.org/pdf/1310.7369)
and [G2, (3)–(5)](GENUS_TWO_GORENSTEIN_KERNEL.md#the-fibre-and-the-separating-divisor).
The \(H\)-fixed lines occur precisely for \(V_{2a,2a}\), \(a\ge0\).
Using P4 now gives
\[
\begin{aligned}
 \dim T_n^d
  &=\dim(A_n^{2d})^G+\dim H^r(Y_n)^H-\dim M_{n,1}^{q}\\
  &=\dim(A_n^{2d})^G+\dim(B_n^{2d})^H+\dim(A_n^q)^G
                  +\sum_{a\ge2}\dim M_{n,a}^{q}.                \tag{11}
\end{aligned}
\]
This is exactly the all-markings formula
[G2, (6)](GENUS_TWO_GORENSTEIN_KERNEL.md#the-socle-pairing)
from Petersen, Theorems 3.4 and 5.1 and Remark 3.5. In particular the
terms with \(a\ge2\) have not been removed by a duality assumption.
In degree zero there is just the unit, and above \(n+1\) use the
tree bound from CLS Theorem 14. With out-of-range groups zero,
(11) covers these cases and \(n=0\) as well. The surjections of P1
are therefore isomorphisms.

## The stable spaces

**Corollary P5 (Stable range).** For \(n\ge0\), on \(\overline{\mathcal M}_{2,n}\) the joint equality
\(R^d_{\rm FZ}=R^d=RH^{2d}\) holds exactly when \(d\) lies outside
\([9,n-5]\). In particular all degrees satisfy the equality for \(n\le13\).
This gives the genus-two case of [Canning–Kong–Pandharipande–Petersen–Pixton–Schmitt
(CK), v1, Question 1.8](https://arxiv.org/pdf/2611.17536).
The failure in the interval concerns the map to cohomology. It leaves open
whether the 3-spin relations are complete for Chow there.

Put \(Z=\overline{\mathcal M}_{2,n}\), \(N=\dim Z=n+3\), and
\(U=\mathcal M^{\rm ct}_{2,n}\). Degree zero is immediate.
For \(d\ge1\), by compact-type completeness, every
cohomological relation on \(Z\) is, modulo 3-spin, a push along
\(\xi:\overline{\mathcal M}_{1,n+2}\to Z\) joining the last two marks.
Indeed its image in the tree algebra is the image of a stable 3-spin
relation. Subtraction leaves only graphs with a cycle, each obtained
by cutting and rejoining a nonseparating edge. Average the lift under the
interchange of the flags. By the stable genus-one input to CLS, Corollary
12, that lift modulo 3-spin is determined by its class in
\(H^{2d-2}(\overline{\mathcal M}_{1,n+2})^{S_2}\).

Use [Bergström–Wennink, v2, §§2–2.1, (1)](https://arxiv.org/pdf/2603.26962),
the weight spectral sequence for \(U\subset Z\). Suppress twists.
In row \(2d\) the last three terms are
\[
  \bigoplus_\Gamma
  \left(H^{2d-4}(\overline{\mathcal M}_\Gamma)
                  \otimes\det E(\Gamma)\right)^{\operatorname{Aut}\Gamma}
  \longrightarrow H^{2d-2}(\overline{\mathcal M}_{1,n+2})^{S_2}
  \xrightarrow{\xi_*} H^{2d}(Z),
\]
where \(\Gamma\) runs through bridgeless graphs with two edges. There
are only the double loop on a rational vertex and two parallel edges
between a rational and a genus-one vertex. All even cohomology on the
associated products is tautological by Keel and Petersen, since
the genus-zero factors have no odd cohomology. The first arrow takes
the difference of the two gluings, averaging over target flags.
Each such difference lifts by tautological representatives and pushes
to zero in the strata algebra, since the two orders give the same graph.
Thus exactness at the middle term suffices for stable completeness.

Middle homology is \(\operatorname{gr}^W_{2d}H^{2d-1}(U)\). Its dual,
up to twist, is
\(\operatorname{gr}^W_{2N-2d}H_c^{2N-2d+1}(U)\).
By [CK, Propositions 4.5, 4.7, 4.9 and 4.10](https://arxiv.org/pdf/2611.17536),
the latter can receive contributions only from full-support local
systems of type \(V_{a,a}\), \(a\ge7\), in base degree three.
The support on the separating divisor gives nothing in that weight.
The fibre degree is \(q=2n+4-2d\), so the
[forest tensor bound in G2](GENUS_TWO_GORENSTEIN_KERNEL.md#the-fibre-and-the-separating-divisor)
and fibre duality give
\(14\le2a\le\min(n,q,2n-q)\). This forces \(9\le d\le n-5\).

Conversely, start with the class \(Q\) of CK, Definition 1.1 and
Theorems 1.2–1.3, a pure graph sum in codimension nine on
\(\overline{\mathcal M}_{2,14}\) vanishing in cohomology and outside
3-spin. Add \(n-14\) markings by ordinary pullback for the first
\(n-5-d\) steps and by \(\psi_{\rm new}\pi^*\) for the other \(d-9\).
Both operations preserve cohomological vanishing and reflect 3-spin
membership. Indeed, for \(m\) old markings,
\(\pi_*(\psi_{\rm new}\pi^*x)=(2+m)x\), and multiplication and
forgetful pushforward preserve 3-spin. For these graph sums the formula
also follows directly. Bare pullbacks add legs to undecorated graphs.
At later steps every correction to an old cotangent class lies on a
trivalent rational component carrying the new mark and is killed by
\(\psi_{\rm new}\). Pushing the remaining terms gives the sum of
\(2g(v)-2+n(v)\) over the vertices, namely \(2+m\).
This constructs the claimed failure in every indicated degree.

## Scope of verification

This is an internal written proof. Its comparison with the earlier
Chow argument uses the exact sequence following G5, with the same
dependency on the specialization and normalization arguments there.
The low-degree expansions, the two tests in (7)–(8), the cut weights
in (9) and the stable degree range have had internal algebraic checks.
No numerical rank computation supplies the all-markings step.
Independent review should reconstruct the representative (2), check
the half-sum in (4)–(6), the constant term and projections in (9),
and the stable weight differential. No independent specialist review,
formal verification, publication or priority determination is claimed.
