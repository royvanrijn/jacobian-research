# Real restriction in all degrees and a modular complex at two

At 431 the strict derived deformation ring has **eight** binary
dimensions in degree three. The ordinary sign bar detects four.
The other four can be seen by distinguishing a sum of lifts of
a modular simplex from its product in the central stabiliser.

There are two different comparisons here. In
[Galatius–Venkatesh, (15.1) and Theorem 15.2](https://arxiv.org/pdf/1608.07236v3#page=123)
the two actions on homology raise and lower degree. Their §13.1(7)
excludes congruences. [Cai, Theorem 3.32](https://arxiv.org/pdf/2108.13135v1#page=45)
allows congruences under patching hypotheses at an odd prime
and identifies a graded Tor algebra. Neither statement identifies
two rings of operators moving degrees in the same direction.

At two a literal graded isomorphism with the usual derived Hecke
algebra, or even its image on modular group cohomology in P3.1,
is impossible here. Every degree-one element of the homotopy of
a simplicial commutative ring squares to zero. The two shuffles
cancel already on representing cycles. The normalised degree-one
Hecke label has nonzero square, indeed all its powers survive by
[central restriction](HECKE_DYADIC_CLASS.md#the-full-derived-hecke-image-on-group-cohomology).
On the effective group the opposite problem occurs. No positive
degree operation survives the localisation.

## The comparison

Use the strict pointed determinant fibre **before** gluing in
[P3.4](HECKE_PRIME_DEPTH.md#the-real-contribution-after-fixing-the-determinant),
with its transverse frame, discrete marked finite conditions,
variable tame signs, residual complex conjugation a transvection
and finite classical special fibre. In particular we are in weight
two, with trivial character, minimal odd squarefree conductor
\(N>4\), absolutely irreducible residual representation trivial
at two and transvection inertia at the conductor primes. Let
\(k\) be the finite trace field, \(W=W(k)\), \(T=\pi_0 R_*\)
and \(A=T/2\). Write \(C=\langle c\rangle\) for the real Galois
group. For a pointed simplicial set \(S\) let
\(\widetilde{\mathbb Z}[S]\) be the free simplicial abelian group
with the basepoint set to zero. Put
\[
 X=\widetilde{\mathbb Z}[BC], \qquad
 s:X\longrightarrow BC,\qquad
 \sum n_i[\sigma_i]\longmapsto\sum n_i\sigma_i .
\]
The right hand side uses the abelian group structure on the
nerve. The singleton \(i:BC\to X\) is a section as spaces.

**Theorem (Real homotopy and the two actions).**

1. As an algebra over the real factor, with the choice of
   splitting in P3.4,
   \[
     R_*\simeq T\widehat\otimes_W^{\mathbf L} W[X],
     \qquad X\simeq\prod_{j\ge0}K(\mathbb Z/2,2j+1).
     \tag{1}
   \]
   Here the group algebra has multiplication induced by addition.
   Real restriction and multiplication give the graded ring
   \(\pi_*R_*=T\otimes_W H_*(X,W)\) with Pontryagin product.
   Derived reduction gives \(A\otimes_k H_*(X,k)\).
   The comparison with the ordinary real sign bar is induced by
   \(s\), projection to the first factor. In particular
   \[
        \pi_3 R_*=(T/2T)^2
            \longrightarrow T/2T
   \]
   is split surjective with kernel \(T/2T\). This is its first
   nonzero kernel.
2. Suppose also that \(T\) is the full Hecke order and there is
   a prime \(p\mid N\) with \(p\equiv3\bmod4\). On the modular
   complex of formal sums of lifts defined below, the image of
   ordinary Hecke operators and fibre translations is canonically
   \[
     \mathcal P_* = A\otimes_k H_*(X,k)
       \simeq\pi_*(R_*\otimes_W^{\mathbf L}k).
     \tag{2}
   \]
   The opposite action by the lifted labels below, cup products
   and Steenrod operations on **labels**, has algebra
   \[
     \mathcal D^* = A\otimes_k H^*(X,k)
          =\operatorname{Hom}^{\rm gr}_A(\mathcal P_*,A).
     \tag{3}
   \]
   The dual is taken degree by degree with convolution for the
   diagonal. For a primitive label \(\alpha\), write \(D_\alpha\)
   for cap and \(P_x\) for translation by the homology class \(x\).
   The compatibility formula in characteristic two is
   \[
       D_\alpha P_x+P_xD_\alpha=P_{\alpha\frown x}.
       \tag{4}
   \]
   The complex uses the modular group and its centre. It does
   not impose a second plus sign on a signed lattice.
3. Under the hypotheses of part 2, on the original modular
   group homology the unique raising
   action with the usual degree zero and (4) for the normalised
   degree-one cap, using \(\alpha=s^*z\), factors through
   \(1\otimes s_*\). Its image is the divided-power algebra over
   \(A\) dual to \(A[z]\). Thus (1) specifies exactly how much
   the ordinary comparison loses under this compatibility law.

The extra hypotheses of part 2 hold in particular for the
prime-level family of the first failed lift, including 431.
The operations in (2)–(3) use a different space from ordinary
modular cohomology. The construction is an enlargement of the
classifying-space correspondences. It gives no identification
with the whole smooth Ext algebra.

## Computing the real factor

Let \(Y\) represent pointed derived characters of \(C\) at the
trivial character. P3.4 gives the splitting over
\(Z=W\otimes_Y^{\mathbf L}W\). We compute this pushout by its
functor, avoiding an inference from tangent dimensions alone.

For a simplicial Artinian test algebra \(B\), mapping out of \(Z\)
loops the pointed character space at the constant map. Loops
commute with pointed mapping spaces and homotopy fibres. By
[Galatius–Venkatesh, Definition 5.1 and Lemma 5.2](https://arxiv.org/pdf/1608.07236v3#page=59)
the result is
\[
     \operatorname{Map}_*(BC,\mathbb G_m(B)).
     \tag{5}
\]
Reduction to \(k\) adds no condition here because \(BC\) is
connected and \(k^\times\) is discrete. Use derived points of
the group scheme, based at 1. In simplicial degree \(n\), the
coproduct of a copy of \(W[t,t^{-1}]\) for every nonbasepoint
of \((BC)_n\), with augmentation \(t=1\), represents the
corresponding tuple of units. These coproducts are derived ones
by flatness over \(W\). Their realisation is precisely \(W[X]\).
Indeed the degeneracies include subsets of the Laurent variables,
and realisation of the simplicial diagram of discrete rings is
computed by the diagonal. Equivalently take a simplicial cofibrant
replacement levelwise before taking the diagonal, which preserves
degreewise weak equivalences. Mapping out takes this realisation
to the limit computing (5).

For clarity about the comparison map, the character on \(W[C]\)
sends \(g\) to its basis unit. The pushout
\(W\otimes_{W[C]}^{\mathbf L}W=W[BC]\) has the bar path between
its augmentations. On that character this path carries \(g\)
to the one-simplex \([g]\) of the group of units. It is
multiplicative since \([g][h]=[gh]\) in simplicial degree one.
This is the universal path by the two-sided bar construction
(the middle copy in bar degree one, with both faces augmented).
Under (5) its adjoint factors through the basis units
\(BC\subset W[BC]^\times\). The resulting map \(BC\to BC\)
induces the identity on the fundamental group, by the path just
described, hence is the identity up to pointed homotopy. Its
extension to the free group algebra is \(W[s]\). This identifies
the map from real character truncation, not just some projection
having the correct dimension in degree one.

By [Dold–Kan, Stacks 019D, Theorem 14.24.3](https://stacks.math.columbia.edu/tag/019D),
normalisation of \(X\) is computed by reduced chains modulo
degeneracies. There is one nondegenerate string \((c,\ldots,c)\)
in each degree \(n>0\). Its boundary is multiplication by \(2\)
for even \(n\) and zero for odd \(n\), since all interior faces
are degenerate. The complex is the direct sum of the pairs
\(\mathbb Z[2j+2]\xrightarrow{2}\mathbb Z[2j+1]\).
Project each odd term modulo two. This gives (1) as a weak
equivalence of simplicial abelian groups. Only finitely many
terms appear in any simplicial degree. The first projection is
\(s\), since on normalised chains \(BC\) itself is \(\mathbb Z/2\)
in degree one. The singleton section need not preserve multiplication.

Here completion does not introduce new homotopy. Use the product
model \(X'\) in (1). Its group algebra is equivalent to \(W[X]\)
because homology with \(W\)-coefficients respects the equivalence.
Each simplicial degree of \(W[X']\) is finite free over \(W\).
Its reduction modulo \(2^m\) has local degree-zero homotopy
\(W/2^m\) and finite homotopy in each degree. Take these reductions
and their Postnikov truncations for a pro-Artinian model. For a
truncated test algebra the truncations eventually do not affect
mapping spaces. Reduction of the source is derived base change
from \(W\) to \(W/2^m\). The extra space of choices of a path
from \(2^m\) to zero in the test algebra is eventually nonempty
and contractible in the filtered colimit. Indeed \(2^m\) is a
regular equation over \(W\) and transition multiplies path
differences by two, nilpotent on every homotopy group of the
test algebra. Conversely the reductions recover homology by
inverse limit since chains are degreewise finite free and the
finite homology systems satisfy Mittag–Leffler. Flatness of \(T\)
now gives the two homotopy formulas. Multiplication from \(T=\pi_0\)
and real restriction is independent of the chosen splitting.

Only \(BC\) and \(K(\mathbb Z/2,3)\) contribute through degree
three. The cyclic resolution gives \(H_1,H_2,H_3\) of \(BC\)
over \(W\) equal to \(W/2,0,W/2\). The second factor is
2-connected with \(H_3=W/2\) by Hurewicz. This proves part 1.

## A space built from the modular correspondence

Write \(\Gamma=\Gamma_0(N)\), \(\Delta=\{\pm I\}\),
\(\bar\Gamma=\Gamma/\Delta\). Use the map of nerves
\(B\Gamma\to B\bar\Gamma\). Over a simplex \(\sigma\) of the
target take the set
\[
  \left\{\sum_{\tilde\sigma\mapsto\sigma} n_{\tilde\sigma}
       [\tilde\sigma] : n_{\tilde\sigma}\in\mathbb Z,\
       \sum n_{\tilde\sigma}=1\right\}.
 \tag{6}
\]
Faces and degeneracies act on every lift, adding coefficients
on coincidence. This defines a simplicial set \(\mathscr M\)
before any Galois or Hecke localisation. A simplex of the original
modular group gives a singleton in (6). There is also a map
back by taking the affine sum in the torsor of lifts under
\(B\Delta\). It is well-defined because the coefficients sum to one.

The lower right entry modulo \(p\), followed by the quadratic
character, is a retraction \(\Gamma\to\Delta\). Here and below
we fix this splitting. In particular
\[
  \mathscr M=B\bar\Gamma\times\widetilde{\mathbb Z}[B\Delta].
\]
Subtract the basis element of the neutral lift in each fibre
to get these coordinates. The two maps just defined are \(i,s\)
on the second factor. Identify \(C\to\Delta\) by the cyclotomic
sign, \(c\mapsto-I\). This is an isomorphism of groups used on
the nerves. Complex conjugation on the curve and the central
automorphism of an elliptic curve are different operations.

For the usual diagonal representatives of \(T_l,U_l\), both
legs on the intersection subgroup preserve the splitting. This
follows since diagonal conjugation leaves the two diagonal entries
unchanged. Thus the correspondence on (6) is the effective modular
correspondence times the identity, with transfer on the effective
finite-index leg. Equivalently use covers of classifying spaces for
the subgroup maps. The same description holds for the two maps
between (6) and \(B\Gamma\).

Localise the effective homology at the full ordinary system.
It is concentrated in degree one. Indeed the effective group
has no involution by the prime \(p\equiv3\bmod4\), so the modular
tree gives a length-one resolution over \(k\). Degree zero
and the cusps disappear at a non-Eisenstein system. For example
at squarefree level the good operators act by \(l+1\) on the
cusps and some good residual trace is nonzero. Denote the
remaining homology by \(V\). It is the reduction of the localised
compact homology and is faithful over \(A\), by the odd-level
saturation argument of [P3.d](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex).
In detail a Hecke endomorphism killing two-torsion factors through
multiplication by two. Saturation at the odd level, then projection
to the block, gives faithfulness after reduction.

The Künneth map now gives \(V\otimes_k H_*(X,k)\), starting
in degree one. Addition of reduced fibre sums defines a simplicial
action of \(X\). On chains take the shuffle followed by this
addition. It commutes with the indicated Hecke correspondences.
On homology these are exactly translations in the Pontryagin
algebra. An element \(\sum a_j\otimes x_j\) with independent
\(x_j\) is detected on \(V\otimes1\) by faithfulness of \(V\).
This gives (2). The splitting of P3.4 was used to prove an
isomorphism on homotopy. No choice of its equations enters
the operators.

## From the actual labels to the dual action

Use binary cochains and extend scalars to \(k\). Write \(z\)
for the degree-one class of \(B\Delta\). For \(n>0\) the
normalised cocycle \(z^n\) is the product of the \(n\) bits
of a bar string. On \(X\) define
\[
        \alpha_n\left(\sum m_i[\sigma_i]\right)
                =\sum m_i z^n(\sigma_i) \pmod 2 .
 \tag{7}
\]
Linearity of the faces proves this is a cocycle. It is primitive
for addition and \(i^*\alpha_n=z^n\), with \(\alpha_1=s^*z\).
This also tests compatibility with **higher tangent classes**.
On \(k\oplus k[n]\), (5) linearises to pointed maps
\(BC\to K(k,n)\). The class of \(z^n\) gives the unit-valued
map \(1+z^n\). On the group algebra the resulting map to the
square-zero summand evaluates a basis unit on (7), since multiplying
units adds their square-zero parts. Thus the whole positive tangent
of the real loop factor is realised with its actual evaluations.

Here is how to obtain (7) from a good Hecke prime. Take
\(r\equiv3\bmod4\) with nonzero residual trace as in P3.1.
At the intermediate group \(\Gamma_0(Nr)\) take the quadratic
lower right entry character at \(r\), denoted by \(\theta_r\)
in additive notation. Extend the cocycle \(\theta_r^n\) on
the **single correspondence** to (6) by summing its values
with the indicated coefficients. Its restriction to the fibre
is \(\alpha_n\). Indeed the neutral lift over the basepoint is
the identity and \(\theta_r(-I)=1\). Every component of positive
effective degree contributes zero when cupped with the effective
degree-one input, since even at \(Nr\) effective cohomology above
one vanishes. Pullback, cup and transfer therefore give \(T_r\)
times cup by \(\alpha_n\). Divide by the invertible \(T_r\)
on the block. The same argument applies after taking a Steenrod
operation on the binary label, by naturality of restriction.
Scalar extension follows this step.

In (1) the projection to \(K(\mathbb Z/2,n)\) for odd \(n\)
has fundamental class \(\alpha_n\). Indeed the Dold–Kan
projection is the additive cocycle evaluating to one on the
unique nondegenerate string in degree \(n\). By
[Serre, §8, Théorème 2](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/Serre-SESM.pdf#page=6)
the full cohomology is polynomial on
\[
   \mathrm{Sq}^{I}\alpha_n,\qquad
   n\ge1\text{ odd},\qquad I\text{ admissible},\quad e(I)<n .
 \tag{8}
\]
Include the empty sequence. For nonempty \(I=(i_1,\ldots,i_b)\)
the positive entries satisfy \(i_j\ge2i_{j+1}\) and
\(e(I)=i_1-\sum_{j>1}i_j\). The formula for the product of
spaces is degreewise finite. Each generator is primitive by
naturality and additivity. Dually the homology in (2) is a
tensor product of divided-power algebras, one for each generator.
In particular its series over \(A\) is
\(\prod_{n,I}(1-t^{n+\sum i_j})^{-1}\).

Cup and transfer on cohomology transpose to cap and the ordinary
action on homology. These operators detect all coefficients by
pairing a fixed degree down to \(V\otimes1\). This proves (3).
The dual over \(A\) is important since the coefficient algebra
can be non-Gorenstein. Pulling \(\alpha\) back by addition
gives \(\alpha\otimes1+1\otimes\alpha\) for a primitive class.
Capping a translated cycle proves (4).

## The ordinary quotient and its kernel

The summation map gives the quotient of (2) acting on
\(V\otimes H_*(B\Delta,k)\), with normalized cap \(D\) dual
to \(z\). Write \(\gamma_j\) for the dual of \(z^j\).
There \(D\gamma_j=\gamma_{j-1}\), with \(\gamma_{-1}=0\).
Naturality of cap gives (4) with \(D\) on the left and
\(s^*z\) capping \(x\) on the right. Conversely let two actions
satisfy this rule and agree in degree zero. Induct on the degree
of \(x\), then on the input degree. The difference of their
values is killed by \(D\), which is injective above the bottom
degree. This proves uniqueness. Taking the input in the bottom
degree proves that the kernel is exactly
\[
   A\otimes \ker(s_*:H_*(X,k)\to H_*(B\Delta,k)).
\]
It is the ideal of the positive classes from factors of index
\(n\ge3\) in (1). Thus no compatible action of this kind on
ordinary modular group homology detects those factors. The
quotient acts by
\(\gamma_i\gamma_j=\binom{i+j}i\gamma_{i+j}\), dual to the
polynomial algebra generated by the ordinary degree-one label.
This proves part 3. This uniqueness uses the specified cap law,
not just a comparison of dimensions.

The first missing operator has a short formula. Put
\[
       b=i_*\gamma_1\,i_*\gamma_2,\qquad
       h=i_*\gamma_3+b .
\]
Then \(s_*b=\gamma_3\) and \(s_*h=0\). In the bases
\((\alpha_1^3,\alpha_3)\) and \((b,h)\) the pairing is the
identity. Indeed \(\alpha_3\) is primitive and detects the
singleton, and \(\alpha_1^3\) factors through \(s\).
The translation \(P_h\) sends every bottom class \(v\) to
\(v\otimes h\). The lifted cubic cap recovers \(v\), whereas
three ordinary caps give zero. In degree three the issue is
the order of operations, taking the cube before summing the
values of a label or after summing them.

## Scope of the geometric detection

The strict real factor itself can be detected even when the
coefficient comparison is unknown or no \(p\mid N\) supplies the
splitting. Here are the details distinguishing these two issues.

Choose an auxiliary good \(l\equiv3\bmod4\) with nonzero residual
trace. There are infinitely many by P3.1. Use (6) at \(Nl\)
with the splitting from \(l\). For the two effective degeneracy
maps \(\alpha,\beta\) to level \(N\), in cohomology
\(\beta_*\alpha^*=T_l\) by the double-coset definition, with the
legs ordered accordingly. Hence pullback by \(\alpha\) on the
chosen lower system has left inverse \(T_l^{-1}e_{\mathfrak m}\beta_*\),
where \(e_{\mathfrak m}\) projects onto that system before inversion. The effective lower cohomology is concentrated
in degree one by P3.1. The central inflation in degree one there
is an isomorphism after localisation. Indeed a class restricts
trivially to the centre by the invertible \(T_l\) calculation
of P3.1. Thus the effective lower space is nonzero.

Take this retract on the effective coordinate, leaving the
fibre unchanged. It is defined by a projection on cohomology,
or in the derived category of complexes of \(k\)-vector spaces.
There is no assertion of a strict simultaneous cochain projector.
On this copy of the lower space we can transport every ordinary
operator by composing with the inclusion and left inverse on the
effective factor. Labels at a further good \(r\ne l\) give the
same normalised caps, since the two degeneracies commute with
\(T_r\). Consequently all the real translations and all tangent
readings (7) are detected, with no plus condition. With only the
surjection from \(T\) to the classical order, the action uses
its image on the modular coefficient space. Faithfulness of
the **real** homology follows already by acting on a nonzero
bottom vector. Faithfulness for the entire ring in (2) requires
faithfulness in degree zero. The choice of auxiliary retract
need not be canonical.

Thus the geometric detection question has a positive answer
on a complex built from the central fibres of the modular
correspondences. If one insists on the original modular group
complex with the usual degree-one cap, part 3 gives an obstruction.
More broadly, an identification of all chain-level Hecke operations
with a global spectral Hecke algebra is not established here.

## Changing level

**Corollary (The same real factor after level raising).**

Suppose complex conjugation is a transvection and the base meets
the [scalar raising theorem](HECKE_SCALAR_RAISES.md). Add any
finite set \(Q\) of good primes of residual trace zero once each.
At each take the **discrete** framed marked full, old or new
local input of that theorem, including on the new side both
signs. Keep the original variable signs. For the strict derived
problem with these inputs, (1) holds with \(T\) the corresponding
integral image. On full blocks the geometric construction above
applies with the raised level in place of \(N\). For the mixed
images one can take the corresponding quotient of the graded
translation algebra on the full block. We do not infer saturation
of a projected new homology lattice from this operation.

To check the derived assertion, repeat the relative tangent
calculation of [P3.d](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex)
over the completed product of the framed dyadic ring, the
added discrete framed local inputs and \(Z\). In particular
one does **not** count a singular new ring as a hypersurface.
Each additional fixed input removes its tangent complex from
the source, leaving the unrestricted framed fixed-determinant
local target. Its difference of tangent dimensions in degrees
zero and one is three by the local Euler characteristic away
from two. The global difference does not change. Restriction
in higher degrees still has just the real term. Surjectivity
in tangent degree one follows by exactly the original tame
obstructions. An invariant class of a matrix \(B\) modulo
scalars gives \(gBg^{-1}-B=d_g I\). This character is unramified
at every added prime because the residual representation is.
If zero on the original tame inertia it is unramified at
all finite primes and hence trivial, and then \(B\) is scalar.
The original variable signs supply the functionals on that
inertia as in P3.d.

The relative tangent is therefore in degrees zero and one with
dimensions \(g,g+4+3|Q|\). After adjoining \(g\) variables the
same relative cell argument gives \(g+4+3|Q|\) equations.
They can be chosen over the discrete product with variables,
since \(\pi_0Z=W\). That flat Cohen–Macaulay product has relative
dimension \(g+4+3|Q|\) by the local calculations. Its classical
special fibre after the equations is finite by the integral
comparison for the chosen conditions. Hence two and the equations
are parameters and the cut away from \(Z\) is discrete. This
proves the asserted splitting. The local **input** has changed
in this argument. Keeping a derived fibre in place of one of
these discrete finite conditions is a different problem.

## The first lost classes at 431

Here \(A\) has binary dimension four. In degree three the
translation algebra therefore has dimension eight, mapping to
four on the ordinary bar. Take \(r=3\) for the labels. The
cubic \(x^3-x-8\) is irreducible modulo three, so \(T_3\) is
a unit. The missing four operations are \(P_h\) followed by
\(1,T_2-1,T_3-1,T_{13}\). Their coefficient independence follows
from the [plus calculation at 431](HECKE_PRIME_DEPTH.md#the-real-contribution-after-fixing-the-determinant),
which already detects all four on a subspace. The cubic label
on the single \(T_3\) correspondence lifted by (7) and normalised
by \(T_3^{-1}\) separates these operations from the old copy.

Run the [coefficient checker](hecke-slice-profiles/replay/check_real_sign_431.py)
with Python 3 and PARI/GP 2.15.4, and the [bar checker](hecke-slice-profiles/replay/check_real_bar.py)
with Python 3.12 from the repository root, assertions enabled.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_real_sign_431.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_real_bar.py
~~~

Through simplicial degree four the finite product model is
\(BC\times K(\mathbb Z/2,3)\). In the second factor use
3-cocycles on the ordered simplex, with the single relation
that the five face values in degree four sum to zero. On
1, 2, 4, 16 and 256 simplices in degrees zero through four
the boundary matrices give binary homology dimensions
\(1,1,1,2\) through degree three. The two test cocycles give
the identity matrix against \(b,h\). These checks concern the
finite models and coefficients. The representation of the
derived functor, geometric action and all-degree formula are
written arguments.
