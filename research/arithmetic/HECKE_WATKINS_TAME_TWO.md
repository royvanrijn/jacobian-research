# The order-three dyadic type and its quadratic twists

**Theorem (Tame cubic inertia and its twists).**

Let \(E/\mathbf Q\) have global image \(S_3\) on \(V=E[2]\), and
potentially good reduction of semistability defect 3 or 6 at 2.
With the inputs of the [additive argument](HECKE_WATKINS_ADDITIVE.md),
including FM, and the integral lift in [§14.1](../../unpublished/watkins/main.tex), one has
\[
                    v_2(m_E)\ge s(E)+\beta-1 .
\]
Here \(\beta\) is computed on the target as in
[the dyadic test](HECKE_WATKINS_ADDITIVE.md#a-sufficient-local-inequality).
In particular \(\beta\ge\omega(M)\ge1\) for the odd part \(M\) of the
conductor. This is an internal proof. The projective generator and
integral lattice calculations in particular need independent review.

We give the chart at order three. The key is that the type at maximal
compact level is the **sign** of \(\mathrm{GL}_2(\mathbf F_2)\).
Reduction identifies its coinvariants with the spherical ones, even
on the entire projective envelope. On a reducible residual block this
gives a lattice of rank two. One still has to let the lattice vary to
obtain the framed chart.

| Local image on \(V\) | Framed chart | \(\gamma\) | \(c\) |
|---|---|---:|---:|
| \(S_3\) | smooth | 0 | 2 |
| Unramified \(C_3\) | hypersurface | 1 | 3 |
| Unramified \(C_2\) | hypersurface | 1 | 3 |
| Ramified \(C_2\) | smooth | 0 | 2 |

## Local models and the Weil extension

Use [Dembélé–Freitas–Voight, Table 1, Theorem 6.1.4 and §6.6](https://jvoight.github.io/articles/inertial-types-042325.pdf#page=3).
At conductor exponent two the inertia characters are the two
nontrivial cubic characters, and monodromy is zero. Frobenius swaps
the lines. With determinant value \(d\) at the chosen Frobenius its
matrix in a suitable eigenbasis is
\(\left(\begin{smallmatrix}0&-d\\1&0\end{smallmatrix}\right)\).
Thus in the weight-two convention with determinant value 2 its
square is \(-2I\). This fixes the whole WD representation, including
the unramified ambiguity. In particular every potentially crystalline
lift here is absolutely irreducible, since a stable line would give a
WD line. With trivial central character the conductor new line
transports to the invariants of \(K(1)\), the kernel of reduction of
\(K=\mathrm{GL}_2(\mathbf Z_2)\). Indeed conjugating \(K_0(4)\) by
\(\operatorname{diag}(2,1)\) gives precisely \(K(1)\). By [CNS §3.1](sources/cesnavicius-neururer-saha-manin-degree.pdf)
the space is one-dimensional, with no Iwahori invariants by
minimality. Indeed scalar units enlarge their \(K_1\) to \(K_0\)
and act trivially. This gives the sign of
\(\mathrm{GL}_2(\mathbf F_2)\simeq S_3\).

Here is a short way to classify the residual possibilities. Put
\(\pi^3=2\). The curve has good reduction over \(\mathbf Q_2(\pi)\)
by the inertia criterion, since its inertial kernel cuts out the
unique tame cubic extension over the maximal unramified field.
A minimal equation over \(\mathbf Q_2\) can be chosen with
\(v_2(a_i)\ge ik/3\), where \(v_2(\Delta)=4k,\ k=1,2\).
Indeed the scale to a good equation has \(\pi\)-valuation \(k\)
by the discriminant transformation. Take scale \(\pi^k\) by a unit
change. Write the change as
\(x=\pi^{2k}x'+r,\ y=\pi^{3k}y'+s\pi^{2k}x'+t\).
Over the
Galois closure any two conjugate good equations are related by an
integral change with unit scale. Thus differences of \(r,s\) have
valuations at least \(2k,k\) in \(\pi\), and
\(t'-t-s(r'-r)\) has valuation at least \(3k\) for conjugate
translations. Average the three triples over the cubic embeddings.
The same inequalities hold relative to the average by linearity,
so it still gives a good equation. Its translations are rational
and integral. To see integrality directly, a negative valuation of
\(s\) forces \(v(r)=2v(s)\) from the transformed \(a_2\), then
\(v(t)=3v(s)\) from \(a_6\). In the \(a_4\) formula the term
\(3r^2\) has strictly lowest valuation (including against \(2st\)),
which is impossible. Integral \(s\) forces integral \(r,t\) in
turn. This gives the claimed bounds before scaling. Minimality
excludes \(k\ge3\).

Write the resulting completed square as
\(y^2=x^3+C x^2+D x+B_0\), with \(s_0=a_1/2,\ t_0=a_3/2\),
\(C=a_2+s_0^2,\ D=a_4+2s_0t_0,\ B_0=a_6+t_0^2\).
Good reduction after scaling forces \(a_3/\pi^{3k}\) a unit since
the scaled \(a_1\) vanishes in the residue field and the reduction
would otherwise be singular. Thus \(v_2(t_0)=k-1\).
Depress the cubic to \(f=x^3+Ax+B\) by translating by \(-C/3\).

* For \(k=1\), \(B\equiv1\bmod4\) and \(A\equiv0,3\bmod4\)
  for \(s_0\) even, odd respectively. The two separable cubics
  modulo two give respectively unramified \(C_2,C_3\).
* For \(k=2\) and \(s_0\) even, \(8\mid A,\ B\equiv4\bmod16\).
  The root \(r\) over \(L=\mathbf Q_2(\pi)\) has
  \(r=-\pi^2(1+O(\pi^5))\) by substitution and Hensel. This is
  the \(S_3\) case. For odd \(s_0\), before depressing,
  \(C\equiv1\bmod4,\ D\equiv4\bmod8,\ B_0\equiv4\bmod16\).
  There is a simple unit root. The other roots have valuation one
  and cannot be unramified. Substituting \(x=2z\) and dividing by
  four forces \(z\equiv1\bmod2\) over an unramified ring, but then
  the result is 2 modulo four. This gives ramified \(C_2\).

## The two compact types

Work with cyclotomic determinant and trivial central character,
the integral block used again in the compact-open test.
Use the block of the residual semisimplification and coefficients
\(O\) unramified, splitting the residual characters and simples,
with residue field \(k_0\). For the scalar block take just the
Steinberg projective \(P'\), for the other blocks take the entire
basic projective generator \(P'\). Let
\[
 C_\sigma=(P'\otimes_O\sigma)_K,\qquad \sigma=1,\ \mathrm{sgn},
\]
with closed coinvariants. We use [Paškūnas–Tung (PT), §§4.1–2,
4.4, 5.2, Propositions 4.18, 6.6, 6.9, 6.11, Theorem 6.3 and (20)](https://arxiv.org/pdf/2104.08948v2).
In particular these modules are \(O\)-torsion free by compact
projectivity on restriction to \(K\) with central character (PT
§5.2, following (17), or lift maps to the discrete dual through
multiplication by 2). They agree modulo 2 as modules for the
endomorphism ring, including the central pseudodeformation action.

Here are the actions and duals used in the pairing. Set
\(E'=\operatorname{End}(P')\), acting on the left on \(C_\sigma\).
For a stable Banach lattice \(\Theta\) its compact dual
\(\Theta^d\) has contragredient group action, and
\(\operatorname{Hom}(P',\Theta^d)\) is a right \(E'\)-module
by precomposition. Write \(R^{\rm ps}\) for the fixed-determinant
local pseudo ring and \(d=2\) in the supersingular block,
\(d=1\) otherwise. PT Proposition 4.18 and Theorem 6.3 give
a surjection of \(R^{\rm ps}\)-algebras
\[
  R^{\rm ps}[[G_{\mathbf Q_2}]]/J
       \longrightarrow M_d((E')^{\rm op}).                      \tag{CH}
\]
Here \(J\) imposes Cayley–Hamilton for the universal trace
and determinant \(\chi\). Indeed our \(P'\) is PT's \(P'_{\mathfrak B}\),
the sum over the noncharacter simples. By the proof of
Proposition 4.18 its modified Colmez module is free of rank
\(d\) as a left \(E'\)-module. The target of Theorem 6.3 is
the algebra of endomorphisms commuting with that left action,
which explains the opposite ring. On this module Proposition
6.6 identifies the central action of \(T^{\rm ps}(g)\) with
\(g+\chi(g)g^{-1}\), exactly the trace relation in (CH).
In particular if \(U\) is a left \(E'\)-module free over a
commuting coefficient ring \(B\), then (CH) acts on \(d\) copies
of \(\operatorname{Hom}_B(U,B)\). Precomposition with a left
endomorphism gives the opposite action, without inverting
Galois elements.

For a weight-two lift \(V\) with irreducible Weil parameter,
PT Propositions 6.9 and 6.11 and
[Colmez–Dospinescu–Paškūnas (CDP), Theorems 1.1 and 1.3 and Corollary 1.2](https://webusers.imj-prg.fr/~pierre.colmez/PCD.pdf#page=2) give the nonordinary completion
\(\Pi\) at its central trace. Both correspondences send a
uniformizer to geometric Frobenius under reciprocity.
Indeed PT §4.4 dualizes the Galois representation of CDP and
twists by \(\zeta\chi\) for central character \(\zeta\).
This gives back the representation by the determinant pairing
since its determinant is \(\zeta\chi\). Here \(\zeta=1\),
and CDP's filtration jumps \(0,-1\) give \(a=0,k=1\), hence
trivial algebraic factor. In comparing with the period calculation above
one dualizes the period module there. This commutes with the
unramified sign twist. We label signs by the smooth induction
for this convention.

**Lemma (The character on the compact dual).**
Let \(\theta\) be a continuous Galois character over \(K'[s]/s^n\)
for a finite coefficient field \(K'\). Under geometric reciprocity,
upper unnormalised continuous induction of
\((\theta^{-1},\theta)\) has modified Colmez character
\(\theta^{-1}\), including the nilpotent part.

*Proof.* See [(Dual), pp. 27–28](../../unpublished/watkins/watkins.pdf#page=27).
For the pair \((\psi_1,\psi_2\varepsilon^{-1})\) the
[proof of PT Proposition 6.9](https://arxiv.org/pdf/2104.08948v2#page=28)
prints \(\psi_2\) for the modified character. This is the
unmodified one by [Colmez, Theorem 0.10(iii)](https://webusers.imj-prg.fr/~pierre.colmez/kirilov.pdf#page=13)
on the residue field. The modified character is \(\psi_1\) as
in [PT §§4.4–5](https://arxiv.org/pdf/2104.08948v2#page=18).
The central trace in the proposition is symmetric and unchanged.

Rescale the nilpotent variable using compactness of the image
and reduce to \(C=(O_{K'}/\pi^m)[s]/s^n\). Pair by the top
coefficient divided by \(\pi^m\). On the chart with bottom
row \((-1,z)\), the affine action on dual measures is
pushforward by \(z\mapsto az+b\) times \(\theta(a)^{-1}\).
In [Colmez §§III.3 and IV.1](https://webusers.imj-prg.fr/~pierre.colmez/kirilov.pdf#page=94)
take a finite generating submodule giving a standard presentation.
Its translates indexed by disks outside the integral subtree
have a uniform level on \(\mathbf Z_2\), by the other chart
at infinity and the common upper stabilizer. Thus a power
of translation minus one on disk measures lands in \(D_W^+\).
Localize at translation minus one. The injection is an
isomorphism by length, since each residual induction contributes
one by Theorem IV.2.13 and Proposition IV.4.17. This gives
the rank-one étale module for \(\theta^{-1}\). The Tate
dual and PT's dual followed by cyclotomic twist cancel.
The identification respects reduction by restriction of
measures, so passes to the limit. The noncharacter Hom on the
compact lattice reads precisely this action by PT Proposition
4.10 and the proof of Proposition 4.18. \(\square\)

**Lemma (A filtered line in upper induction).**
Take a representation \(V\) crystalline over a cyclotomic
extension with jumps \(-j-1,j\), \(j\ge0\), determinant
\(\varepsilon=x|\cdot|\) where \(x\) is the identity character.
Let \(\alpha,\beta\) be the semisimplified smooth Weil characters.
Assume distinct inertia or crystallinity with \(j=0\) and
interior slopes. The polynomial sections of upper induction
of \((\delta_2,\delta_1\varepsilon^{-1})\), where
\[
  \delta_1=\beta x^{j+1},\qquad \delta_2=\alpha x^{-j}
\]
and \(\beta\) has smaller or equal slope, have a universal
unitary completion of central trace \(\operatorname{tr}V\).

*Proof.* See [(Order), pp. 28–29](../../unpublished/watkins/watkins.pdf#page=28).
Use [Berger, Theorems II.2.6, III.2.4 and V.2.3](https://numdam.org/item/AST_2008__319__13_0.pdf)
on **all** filtered modules, retaining the coefficient action.
By Theorem II.1.2 and Definitions II.2.2–4 a line with
character \(\eta\) and jump \(h\) gives the Robba basis
\(t^{-h}e\), since this has the required filtration-zero
lattices at every sufficiently high cyclotomic level. Thus
its character is \(\eta x^{-h}\). The \(\beta\)-eigenline
has the lower jump by weak admissibility. In the interior
a splitting would give a stable line of jump \(j\). The
extension of \(\delta_2\) by \(\delta_1\) is therefore
nonsplit and unique up to isomorphism by CDP §3.3.1.
[CDP, Theorem 3.23(a)](https://webusers.imj-prg.fr/~pierre.colmez/PCD.pdf#page=25)
applies even for \(\alpha=\beta\). The special ratio
\(\beta/\alpha=|\cdot|\) is excluded. PT Proposition 6.9(2)
and the determinant pairing give the trace. At an endpoint
the subline is admissible. Interpolation on the integral
disk and its translates bounds any equivariant map by the
supremum norm. The completion is the continuous induction
and the preceding lemma gives its central trace via (CH).
\(\square\)

**The lattice pairing.** Return to weight two.
There is a nonzero equivariant map \(f:P'\to\Theta^d\) for a
lattice in \(\Pi\). Over a finite coefficient extension extend
\(P'\) by scalars and take the dual over the new DVR.
Projectivity and the Hom formula persist by adjunction,
with the extended envelope detected on its simple cosocle. Indeed
the full generator detects it by PT (20). If the Steinberg
summand alone missed it in the scalar block, exactness and
projectivity would leave only character factors in every
finite-length quotient of the compact lattice. Their modified
Colmez functor vanishes by PT §4.4, contradicting
\(\check{\mathbf V}(\Pi)=V\). For any compact type lattice
\(L\) in the smooth representation, scale its embedding
\(i:L\to\Theta\) and use
\[
                       p\otimes l\longmapsto f(p)(i(l)).
\]
This pairing descends to diagonal coinvariants, kills the
central character relations by precomposition, and is nonzero
since the annihilator of the image of \(f\) in \(\Pi\) is a
proper closed invariant subspace. This proves
nonvanishing for the permutation sign at cubic inertia
and for the spherical vector at crystalline points of
interior slopes in weight two.

### Spherical calculation

Let \(T\) act on \(C_1\) by the transpose of the usual spherical
double coset on invariants, the sum over the three neighbours.
Modulo 2 the dual consists of the \(K\)-fixed vectors of the
injective envelope killed by 2. Each lies in a finite-length smooth
subobject with finite-dimensional invariants, so \(T\) acts locally
finitely. For any eigenvalue \(a\), the kernel of \(T-a\) there is
computed by Hom from
\(\mathrm{c\!-\!Ind}_{KZ}^G1/(T-a)\), by reciprocity, into that
injective envelope. Here \(G=\mathrm{GL}_2(\mathbf Q_2)\), \(Z\)
its centre. Use [Colmez, Theorem III.3.2, Remark III.3.4 and
Proposition III.3.5](https://webusers.imj-prg.fr/~pierre.colmez/kirilov.pdf#page=85)
for the Barthel–Livné and Breuil classification, and PT §4.1.
At \(a=0\) the quotient is the supersingular simple, at 1 it has
one character and one Steinberg, and at other nonzero values it
is the principal series with unramified values \(a,a^{-1}\) in
one order. Thus for our chosen projectives the kernel has dimension
one for each relevant eigenvalue and zero otherwise. The same
calculation for the \(j\)-th power has dimension \(j\) by exactness,
since \(T-a\) on compact induction is injective by the outermost
sphere in the tree. These generalized eigenspaces exhaust the dual
after splitting, so \(C_1/2\) is free of rank one over each relevant
\(k_0[[T-a]]\), taking the direct sum for two distinct roots.

This description lifts integrally. For each relevant root
let \(\tilde a\) be its Teichmüller lift. Powers of
\(\prod_a(T-\tilde a)\) kill each vector of the discrete dual,
first on the part killed by two, then by induction on its
order. Thus \(C_1\) is a module over the completion of \(O[T]\)
at two and this product, namely \(\prod_a O[[T-\tilde a]]\).
Lift the generator on each branch. Compact Nakayama gives
surjectivity, and a relation would be divisible successively
by every power of two by torsion freeness. Each branch is
therefore free of rank one. The action of \(E'\) commutes
with \(T\) and so is by scalars on each branch.

**Two curves determine the supersingular disk.**
Here the only residual root is zero. Let \(D\) be the reduced
flat unframed crystalline closure. At any coefficient point
both covariant slopes are strictly between \(-1\) and zero.
Indeed an endpoint would give a Galois line by admissibility,
impossible by residual irreducibility. Apply (Order) with \(j=0\).
On the constant spherical vector the two upper triangular
representatives with diagonal \((2,1)\) each contribute
\(\alpha(2)\), and the one with diagonal \((1,2)\) contributes
\(2\beta(2)\). Thus the pairing evaluates central series at
\[
             T=2(\alpha(2)+\beta(2))
               =\alpha(2)^{-1}+\beta(2)^{-1}.                \tag{Sat}
\]
This is exactly the Frobenius trace on the dual periods of
§5, even at a repeated root.

For \(E_0,E_1\) of [the Kummer calculation](HECKE_WATKINS_RAMIFIED_TWO.md#supersingular-chart-and-its-kummer-line) the arguments are
\(0,-2\) by point counting.

For clarity we only use the order-four comparison in that
calculation. On \(G_L\) in the basis starting with \(v\),
let \(\xi\) be the residual upper entry and \(Z\) the
difference cocycle \((\rho_1\rho_0^{-1}-I)/2\bmod 2\).
By fixed determinant \(\operatorname{tr}Z=0\), so
\[
  (\operatorname{tr}\rho_1-\operatorname{tr}\rho_0)/2
               =\xi Z_{21}\pmod 2 .
\]
Both characters are nonzero, \(\xi\) by the transposition and
\(Z_{21}\) by the nonsquare class \(1+\pi^5\bmod\pi^6\).
Since two proper subgroups cannot cover a group, some
element has both values one. Its central trace series
takes values distinct modulo four at two arguments in \(2O\). Its
linear term is a unit. Thus \(R^{\rm ps}\to O[[T]]\) is onto
by formal inversion.

Traces generate \(D\). Indeed choose four group elements
giving a residual matrix basis. The perfect trace pairing
determines coordinates and multiplication from traces of
products. Equal traces thus give conjugate lifts by lifting
matrix units. Apply this to tangent vectors.
By (Sat) the kernel of the spherical action vanishes at
every crystalline point. Hence \(O[[T]]\) surjects onto \(D\).

To see injectivity take any \(a\in2\mathbf Z_2\). Use a crystalline
filtered module over \(\mathbf Q_2\) of jumps \(-1,0\) with Frobenius
polynomial \(X^2-(a/2)X+1/2\). Both slopes are \(-1/2\),
so no rational line is stable. Any filtration line gives
weak admissibility. Berger [Theorem V.2.1](https://numdam.org/item/AST_2008__319__13_0.pdf#page=21)
gives a crystalline representation, of determinant
\(\varepsilon\) by the filtered determinant. By (Order) it
has a spherical vector of eigenvalue \(a\) in its completion.
Scale this vector to have nonzero reduction. It generates
a nonzero quotient of \(\mathrm{c\!-\!Ind}_{KZ}^G1/(T)\)
there, hence the supersingular simple itself. Thus PT (19)
and Proposition 6.9 put the representation in our residual
block. Residual absolute irreducibility identifies the
residual representation from its trace. This gives points
of \(D\) at infinitely many arguments, proving injectivity
by Weierstrass preparation. In particular
\(C_{\mathrm{sgn}}/2=C_1/2\) as central modules on this
entire special fibre. The operator \(T_2\) needed in
§12 is the integral coordinate \(T\) itself.

**Ordinary spherical lines.**

For each nonzero root we can read the central action from
ordinary principal series. Take \(u\in O^\times\) reducing to
\(a\), with \(u^2\ne1\). Use continuous unnormalised induction
from the upper triangular subgroup, with unramified characters
of values \(u^{-1},u\) at 2 in that order. On the constant
compact-picture vector the spherical sum has eigenvalue
\[
  t_u=u+2u^{-1},\qquad
  \begin{pmatrix}2&j\\0&1\end{pmatrix}\ (j=0,1),\quad
  \begin{pmatrix}1&0\\0&2\end{pmatrix}
\]
by the three displayed right translates. Each of the first
two contributes \(u^{-1}\), and the last contributes \(u\). Since the inducing characters differ,
the representation is absolutely irreducible by the proof of
PT Proposition 6.9(1).
The dual of its integral lattice receives a nonzero map from
\(P'\). Indeed reduction of the lattice gives the corresponding
smooth induction, since locally constant functions on the
projective line lift in the compact picture. Its dual contains
the required simple as a constituent, including the Steinberg
constituent at \(a=1\). Projectivity gives a nonzero map
into the reduced dual and lifts it to the integral dual.
The evaluation pairing above is therefore nonzero on the
spherical vector, even if its reduction vanishes.

With \(\mu_u\) unramified of value \(u\) at geometric
Frobenius, the parameters in PT Proposition 6.9(1) are
\(\psi_1=\mu_u^{-1}\), \(\psi_2=\chi\mu_u\), since the second
inducing character is \(\psi_2\chi^{-1}\). Thus the central
trace at \(g\) of geometric degree \(n\) is
\[
                        u^{-n}+\chi(g)u^n .
\]
This is a power series in \(u-\tilde a\). On the Teichmüller
factor use the residue character, and on the principal unit
use binomial expansion with the two-adic component of \(n\).
The evaluation is supported on the \(a\)-branch and evaluates
its scalar series at \(T=t_u\). This substitution is an
isomorphism of disks, since \(1-2u^{-2}\) is a unit.
Equality at infinitely many \(u\) gives equality of power
series by Weierstrass preparation. In particular modulo two,
with \(t=a+X\) the reduction of \(T\), we have on the whole
branch
\[
                       T^{\rm ps}(g)=t^n+t^{-n}.
\]
More precisely (Dual) identifies the character on the
functional with \(\mu_u^{-1}\). Precomposition acts on the
map from \(P'\) in the evaluation pairing. Hence by the same
substitution the action (CH) reduces to \(t^{-n}\), giving
trivial inertia and geometric Frobenius \(t^{-1}\).

Consequently, for a Frobenius lift \(F\), put \(S=T^{\rm ps}(F)-s_0'\)
where \(s_0'\) is 0 for scalar residue and a lift of 1 for \(C_3\).
Modulo two, \(S=t+t^{-1}-\bar s_0'\). The scalar branch is free
quadratic over \(k_0[[S]]\) by \(S=X^2/(1+X)\), and Frobenius
acts cyclically by multiplication by \(t^{-1}\).
The two distinct branches have distinct Frobenius characters
already at the closed point and are each free of rank one over
\(k_0[[S]]\), since \(1-a^{-2}\ne0\).

It follows that \(C_{\mathrm{sgn}}\) is free of rank
two over \(B=O[[S]]\), again by compact lifting and torsion freeness.
The action of inertia reduces to the identity over the **entire**
\(B/2\).

### From the compact modules to trace disks

**A matrix identity.**
We will use (CH) in two ways. For an absolutely irreducible
trace it gives a matrix algebra. For an unramified pair we
will keep the two roots together, even where they coincide.

In a finite algebra obtained from (CH), group elements span
over the base. Indeed the target is finite over \(R^{\rm ps}\)
by PT Corollary 6.4, and group elements span modulo its maximal
base ideal by density. Apply Nakayama before base change.

Suppose first that the base is a field and the trace and
determinant come from an absolutely irreducible representation
\(\rho\). After splitting, form the simultaneous image of
the group algebra in our algebra and in \(M_2\) via \(\rho\).
For \(a\) in this image put \(a^*=\operatorname{tr}(\rho(a))-a\).
Then
\[
             (ab)^*=b^*a^*,\qquad a^*a=\det(\rho(a)).            \tag{P}
\]
Indeed \(g^*=D(g)g^{-1}\) for the prescribed determinant \(D\),
so the first identity follows by linearity. For the second,
the diagonal terms are clear and each mixed term
\(g^*h+h^*g=\operatorname{tr}(\rho(g^*h))\) is scalar.
Read the scalar in the matrix factor.

If \(\rho(x)=0\), then \((xa)^*=-xa\), giving \(xa=a^*x\).
Applying this to \(xab\) in two ways gives \((ab-ba)x=0\).
Choose \(a,b\) mapping to the opposite matrix units by absolute
irreducibility. Then \(ab-ba\) maps to
\(\operatorname{diag}(1,-1)\), so is a unit by (P), even in
characteristic two. Thus \(x=0\). The simultaneous image is
\(M_2\) and so is every nonzero quotient.

**What the spherical module sees.**
Let \(A=k_0[[s]]\) be the special fibre of the crystalline disk
in the supersingular case. In the other two cases take the
unramified trace disk of determinant one with \(s=S\) and
Frobenius trace \(\tau=s+\bar s_0'\). The map
\(R^{\rm ps}\to A\) is onto in each case by the spherical
calculation. Write \(H=E'\otimes_{R^{\rm ps}}A\).

**Lemma (Simple spherical fibres).**
At every geometric point of \(\operatorname{Spec}A\), with field
\(\Omega\), every simple right \(H_\Omega=H\otimes_A\Omega\)-module
\(S\) satisfies
\[
           S\otimes_{H_\Omega}(C_1\otimes_{R^{\rm ps}}\Omega)
                     \ne 0 .                                     \tag{K1}
\]

*Proof.*
In the supersingular case reduce (CH) at \(s=0\). Its target
\(M_2((H/sH)^{\rm op})\) is nonzero since \(C_1/2\) is free
of rank one over \(A\). By (P) it has dimension four. Nakayama
gives \(A\twoheadrightarrow H\), and the free line makes the
map injective. This proves (K1) on that disk.

On either unramified disk, (CH) acts on \(S\) through
\(H_\Omega^{\rm op}\). Every inertia element squares to one
by its trace and determinant. The image of inertia is
therefore abelian and the differences \(i-1\) are commuting
square-zero operators. They have a common nonzero kernel.
Indeed on a minimal nonzero subspace stable under all of them,
each kernel is nonzero and stable, hence the whole subspace.
The common kernel is Galois stable by normality of inertia.
Group elements span the algebra, so simplicity makes inertia
trivial on \(S\).

The quotient of \(H^{\rm op}\) killing inertia is generated by
Frobenius \(F\). This holds modulo \(s\) by density since the
unramified group is procyclic, then over \(A\) by Nakayama.
Thus \(S\) is a character given by a root of
\(Z^2+\tau Z+1\). On \(C_1/2\) inertia acts trivially
and both roots occur by the spherical calculation.
On the scalar branch use the cyclic vector \(1\), on the two
distinct branches use \((1,1)\). Evaluation on this vector
identifies \(C_1/2\) with the regular module of
\(A[Z]/(Z^2+\tau Z+1)\), since both are free of rank two.
The tensor in (K1) is thus \(S\) itself, even at the double root.
\(\square\)

**The integral structure of the special fibre.** The following stronger calculation describes the nilpotent ideal and its sharp exponent. The compact-open test below uses only (K1).

**Lemma (Spherical quotient).**

On the entire disk the left \(H\)-module \(C_1/2\) is the
regular module of a quotient \(H/J\). In the supersingular case
\(H=A\) and \(J=0\). On the unramified disks,
\[
   H/J\simeq A[Z]/(Z^2+\tau Z+1),\qquad
                   J^3=0,\qquad \tau J^2=0 .                    \tag{K}
\]
Here \(Z\) acts by Frobenius and \(J\) is generated by inertia
differences \(i-1\).

*Proof.*
The supersingular case and the identification of the regular
quotient by inertia were proved in the simple module argument.
On the unramified disks calculate in \(H^{\rm op}\) by (CH). Write \(F\) for
Frobenius and \(n_i=i-1\) for inertia. Then
\[
           n_i^2=0,\qquad n_i n_j=n_j n_i,\qquad
                           F n_i=n_i F^{-1}.
\]
Indeed every inertia element squares to one by its trace,
so inertia is abelian in this algebra. Subtract the trace
relations of \(Fi\) and \(F\) for the last equality.
Now \(n_i n_j\) commutes with \(F\), but it also equals
\(n_{ij}-n_i-n_j\), so
\[
                 \tau n_i n_j=(F+F^{-1})n_i n_j=0.
\]
Since group elements span and conjugation preserves inertia,
we can move any intervening group element past a difference.
Thus \(\tau J^2=0\).
This gives \(J^2=0\) at distinct residue.

At scalar residue \(H^{\rm op}/sH^{\rm op}\) has group image of exponent
two, since all traces vanish. Choose two inertia elements \(B,C\)
and \(F\) over \(-1,5,2\) by local reciprocity. They generate
this image since the three classes generate
\(\mathbf Q_2^\times/\mathbf Q_2^{\times2}\). Nakayama therefore makes
\(B,C,F\) algebra generators over \(A\). In both cases the
quotient by inertia differences is generated by \(F\), since
the unramified quotient is procyclic and the algebra is
finite over the complete base. In the scalar case
killing just \(n_B,n_C\) already leaves an algebra generated
by \(F\).

The spherical calculation kills all inertia differences on
\(C_1/2\). Thus each quotient acts there, using the right
action of the opposite ring. The composite
from \(A[Z]/(Z^2+\tau Z+1)\) through the quotient to
\(C_1/2\), given by evaluating on a cyclic vector, is an
isomorphism. Indeed both ends are free of rank two.
On the scalar branch \(F\) multiplies by \(1+X\) or its
inverse, so 1 is cyclic. On the two distinct branches take
\((1,1)\), since the two values differ by a unit. This proves the description of \(H/J\), also on
taking opposites. At scalar residue it gives \(J=(n_B,n_C)\).
In words in \(F,n_B,n_C\), move every Frobenius factor
to the right, inverting it at every crossing. A word with
three differences now repeats one of the two commuting
square-zero factors. Thus \(J^3=0\). At \(s=0\) the quotient
itself is the dual numbers, with \((Z-1)^2=0\).
\(\square\)

**What remains at the scalar point.**
Put \(\Delta=\mathbf Q_2^\times/\mathbf Q_2^{\times2}\) and
\(\Lambda=k_0[\Delta]\), with \(G\) acting by determinant.
The eight square classes explain both the cube in (K)
and the exact action on the omitted character quotient.

Act on columns \([x:1]\) and by inverse pullback on
functions. Dualizing locally constant functions on the
projective line gives \(0\to \mathcal S\to I\to k_0\to0\), with \(\mathcal S\) the Steinberg dual.
For \(L=\mathrm{SL}_2(\mathbf Q_2)\),
\(\operatorname{End}_L(\mathcal S)=k_0\) and \(I^L=0\).
Indeed the indicator of \(\mathbf Z_2\) generates modulo constants.
Translations and scaling by powers of four give all balls
of even depth, and subdivision gives the rest. Upper translations
by \(\mathbf Z_2\) and lower unipotents with entry in \(2\mathbf Z_2\)
fix just its line. Each fixes a point, so invariance modulo
constants implies actual invariance, and the two orbits are \(\mathbf Z_2\)
and its complement. This proves the endomorphism assertion.
An invariant functional vanishes on the indicator by subdivision
into four translates of \(4\mathbf Z_2\), hence on all balls and
by \(x\mapsto-1/x\) also on the complementary indicator.

The diagonal module \(W=\mathcal S\otimes_{k_0}\Lambda\) has eight
factors \(\mathcal S\) by the augmentation filtration, but just one
in its cosocle. Indeed a map to \(\mathcal S\) amounts by the
endomorphism assertion to a translation-invariant functional
on \(\Lambda\). Thus \(P'\) surjects onto \(W\). The multiples
of this map identify \(\operatorname{Hom}(P',W)\) with \(\Lambda\)
by faithfulness and the dimension count from projectivity.
Each multiple lifts
through the surjection by projectivity. Thus precomposition
gives \((E')^{\rm op}\twoheadrightarrow\Lambda\).
By (CH) each Galois element acts by a unit of augmentation
one, whose square is one. Hence all pseudo-traces vanish.
We have
\(\Lambda\twoheadrightarrow(H/sH)^{\rm op}\twoheadrightarrow\Lambda\),
the first map by the exponent-two calculation. Thus \(J^2\)
has basis \(n_B n_C,F n_B n_C\) over \(k_0\). They span by
(K) and the word calculation and are independent modulo \(s\).

Any natural endomorphism of the identity on the block killing \(W\) kills \(I\otimes_{k_0}\Lambda\).
Indeed its image is a quotient of \(\Lambda\), hence fixed
by \(L\), and the middle term has no such vectors.
It therefore kills the quotient \(\Lambda\) as well.

Now let \(M\) denote the sign module for cubic inertia, or
one of the two modules \(C_\eta\) of [the edge calculation (E)](HECKE_WATKINS_WILD_TWO.md#a-signed-compact-calculation-at-conductor-eight). All we use
is its freeness of rank \(2/d\) over \(B=O[[s]]\), with
\(s\) coming from \(R^{\rm ps}\), and the nonzero pairing for
every lift of the specified type and sign. In the supersingular
case take \(s\) lifting the spherical coordinate. In the other cases
take \(s=S\) as above. Freeness for cubic inertia follows from
the spherical calculation by reduction and lifting a basis.

Here are starting points in every block. The entries are the
cubics on the right of a Weierstrass equation \(y^2=f(x)\).
\[
\begin{array}{c|ccc}
 &\text{scalar semisimplification}& C_3 & S_3\\ \hline
 n=2&x^3+1 & x^3-x+1 & x^3+4\\
 n=3&x^3+2x+1 & x^3+x-1 & x^3-4x+4
\end{array}
\]
These are the equidistant and ramified cases of
[the dyadic triples](HECKE_WATKINS_WILD_TWO.md#exact-support-of-the-local-triples). In the last column the root valuation
is \(2/3\). In the first two columns reduction gives respectively
one root and none over the binary field, with unit cubic
discriminant. At exponent three twisting by 5 supplies the
opposite sign. We need one point per residual
**semisimplification**, not one per residual lattice.

Fix one such point and initially keep its residual matrices.
Its fixed-determinant framed germ is smooth of dimension four
in characteristic zero by [the period argument](HECKE_WATKINS_STRICT.md#a-strict-comparison-using-a-canonical-class) with [Kisin, Corollary 2.7.7 and Theorem 3.3.8](https://doi.org/10.1090/S0894-0347-07-00576-0). All lifts
here are absolutely irreducible since their Weil representations
are irreducible. A stable line would be potentially crystalline
and give a Weil line by exactness. Infinitely many distinct traces occur, allowing
finite coefficient extensions. Indeed if only finitely many
occurred, every trace would be constant on the component through
the point by reducedness and density. Here and below coefficient
points are dense after inverting two, by complete local Noether
normalization on horizontal primes. A trace-preserving variation
is inner. Four group matrices giving a basis have invertible
trace pairing, so the traces determine all coordinates and
structure constants. Varying the basis then gives a derivation
of the matrix algebra, hence an inner one. This would give at
most three tangent directions.

For any lift of the prescribed type, let \(L\) be its coefficient
field with the corresponding map \(R^{\rm ps}\to L\). The
pairing says \(M_L=M\otimes_{R^{\rm ps}}L\ne0\). By (CH),
\(d\) copies of the field dual of \(M_L\) form a module over
the two-by-two matrix algebra just computed. Thus
\[
                 2\ \le\ d\dim_L M_L\ \le\ d\operatorname{rank}_B M=2 .
\]
The right inequality comes from first specializing only \(s\).
Equality says that imposing the remaining trace equations
kills nothing. In particular different traces have different
values of \(s\).

It follows that the whole centre coming from \(R^{\rm ps}\)
acts by scalars over \(B\). For each element the off-diagonal
entries and diagonal differences vanish at infinitely many
values of \(s\) in the open unit disk, hence vanish by Weierstrass
preparation. The image is \(B\) since it contains the parameter
and is closed. On \(d\) copies of the \(B\)-dual we obtain a
continuous representation \(\rho_0\) of rank two. Its trace
and determinant have the prescribed values by the same density
argument, since at each of these points it is the unique simple
matrix module.

Finally take the framed deformation ring at the reduction of
\(\rho_0\) itself. The equations for the reduced flat closure
of the chosen type and sign map to zero in \(B\). Indeed at
the infinitely many parameters above the representation is
isomorphic over the coefficient field to the lift used to
produce the parameter, so these equations vanish regardless
of the change of lattice. They vanish identically by Weierstrass
preparation. Thus every coefficient point of the disk has the
required type and sign. This proves the converse using only
the original pairing and one smooth germ.

At absolutely irreducible residue the unframed ring for the
type and sign is this disk. Traces determine the unframed lift
over local rings by the matrix basis and lifting matrix units.
The parameter is a trace-ring element, so the disk gives a
closed immersion. Every coefficient point lies on it, which
proves equality by reducedness and density. Its
binary tangent is the crystalline tangent by the equality of the central
actions modulo two. Framing adds three variables. In the other
two cases the disk has unramified reduction on the entire
special fibre, with cyclic Frobenius even at the closed point.
These conclusions hold after unramified splitting extension.
The framed closures descend by their Galois-stable point
condition.

## Varying the framed lattice

Write \(\rho_0(i)=1+2D_i\) for inertia. We verify there is a
\(\tau\) such that, with \(D=D_\tau\),
\[
                         1,F_0,D,F_0D
\]
is a basis of \(M_2(B)\). It suffices to make the check at one
elliptic specialization of the block. The lattice at an unramified
elliptic section is stable under every \(D_i\) as is the lattice
of \(\rho_0\). If the asserted basis holds on the elliptic lattice,
these operators generate its full matrix ring, so any other such
lattice is homothetic to it. This justifies using that lattice to
prove the basis assertion. Work over \(\mathbf Z_2\) in the examples
before extending coefficients.

* Use \(y^2=x^3+1\) for scalar semisimplification. For the fixed
  point at \(r=-1\), in a basis starting with this point the lower
  left entry of \(D_i\bmod2\) is the character of
  \(\sqrt{f'(r)}=\sqrt3\) on inertia. This follows by permuting
  the two cyclic order-four subgroups over the point, as in the
  [supersingular Kummer computation](HECKE_WATKINS_RAMIFIED_TWO.md#supersingular-chart-and-its-kummer-line).
  Choose \(\tau\) nontrivial on this root. Then \(D_\tau\) moves
  the unique residual Frobenius line, giving the basis by triangular
  multiplication. Moreover all \(D_i\bmod2\) at the closed point
  belong to the same copy of \(\mathbf F_4\), since inertia commutes
  with the order-three automorphism over the unramified quadratic
  field. Thus \(D_i\bmod2\) there is a combination of \(1,D\),
  and \(\operatorname{tr}D=1\bmod2\) by the cyclotomic determinant.
* Use \(y^2=x^3+3x+1\) for unramified \(C_3\). Both examples have
  good reduction over the cubic by scaling after translating the
  singularity (for this one put \(x=X+1,\ y=Y+X+1\), giving
  \(a_2=2,\ a_4=4,\ a_6=4\)). Their discriminant valuation is
  four. If all \(D_i\) commuted with Frobenius modulo two, their
  lower entries at the three conjugate points in conjugate bases
  would agree. For a root \(r\), the class \(f'(r)\) is represented
  by \(3(1-2r/(r+1)^2)\). Its coefficient of 2 after subtracting
  1 is nonrational modulo two, since \(\bar r\) has degree three.
  Thus the conjugate classes differ even on inertia (a square
  congruent to 1 modulo two over an unramified ring is 1 modulo
  four). Choose a noncommuting \(D_\tau\). Its two off-diagonal
  entries in an eigenbasis are conjugate and nonzero, proving the
  assertion.

Put \(H_0=2D,\ t=\operatorname{tr}H_0,\ u=\operatorname{tr}(F_0H_0)\),
\(q=\det H_0\). Thus \(t,u\in2B,\ q\in4B\). For ramified \(C_2\)
choose \(F\) lifting Frobenius with nontrivial residual image,
possible by multiplying by inertia. In every case here the framed
matrices \(F',H=\rho(\tau)-1\) have equations
\[
 \operatorname{tr} F'=S+s_0',\quad \det F'=\chi_{\rm cyc}(F),\quad
 \operatorname{tr} H=t,\quad \operatorname{tr}(F'H)=u,\quad \det H=q.
 \tag{T}
\]
Complete at the elliptic residue. These are sufficient. In fact
\(1,F_0,H_0,F_0H_0\) span an order containing the image of
\(\rho_0\), since it contains \(2M_2(B)\) and inertia is trivial
modulo 2. Substitution of \(F',H\) respects multiplication, by
Cayley–Hamilton and its polarization for the mixed product.
This defines continuous matrices for every group element (division
by 2 on \(2B\) is continuous). In particular
\[
 \rho(i)-1=2a_i+2b_i F'+(w_i+z_i F')H,\qquad
 D_i=a_i+b_iF_0+(w_i+z_iF_0)D .
 \tag{I}
\]
The chosen elliptic lattice satisfies these identities by generic
conjugacy. All coefficient points of the required type satisfy
them by the same trace argument. Conversely, after inverting 2 the
order is the full matrix ring and all solutions at fixed \(S\)
are conjugate.

To justify density on this chart, choose a fixed cyclic vector for
\(F'\). Its image provides two smooth variables and in the resulting
basis \(F'\) is companion. The two linear trace equations on \(H\)
eliminate two entries with unit determinant. On their homogeneous
kernel modulo 2 the determinant is the binary norm form
\(x^2+\bar S_F xy+y^2\), where \(\bar S_F\) denotes the trace of
\(F'\) in characteristic two. Indeed the kernel there is spanned
by the two coefficient matrices of
\(\left(\begin{smallmatrix}x&y\\y+\bar S_F x&x\end{smallmatrix}\right)\)
in the companion basis
\(F'=\left(\begin{smallmatrix}0&1\\1&\bar S_F\end{smallmatrix}\right)\)
modulo two. The determinant equation is monic up to a unit in
one variable, and gives flatness over \(B\) with the other variables
by preparation at the zero residue of \(H\). At nonzero residue
the residual \(F'\) is a transvection and \(H=1+F'\) modulo the
maximal ideal. Here the derivative with respect to the trace
parameter is a unit. The residual determinant equation still
has order two in \(x\) with \(y\) and \(S\) fixed, so preparation
works here too. The generic chart is smooth by the matrix algebra
description (with conjugations modulo scalars). To see directly that
the potentially crystalline ideal vanishes on it, at the elliptic
point the closed immersion of the reduced Kisin locus has equal
generic dimension and therefore contains the germ. For the whole
chart, the special-fibre norm polynomial in the transvection case
is irreducible over \(k_0((S))\) by the ramified quadratic
\(X^2+SX+S\). In the distinct case the equation in the Frobenius
eigenbasis is \(bc=4v(S)\) for a unit \(v\), by the two unit
off-diagonal entries of \(D\). This is a domain by the
\((2,b,c,S)\)-graded initial form \(bc-\bar v(0)2^2\), with 2
interpreted as a graded variable. In the zero transvection case
the special-fibre domain assertion also follows by embedding the
monic quotient over \(k_0[[S,y]]\) in its quadratic fraction-field
extension (the \(y\)-adic valuation retains the nonsplit residue
extension). The nonzero transvection case is smooth. Thus the
chart is a domain in each case and equality at the germ suffices.
This proves (T) is the desired flat Cohen–Macaulay quotient of
relative dimension four, with no mark.

## Saturation and Kummer conditions

Write \(W=W_2\) as in (9). For a hypersurface after the smooth
eliminations, the index exponent is the common valuation of the
gradient (the minimum of entry valuations), by the one-step
resolution. In dimension counts the Kummer-domain dimension is
\((7+d_2)-(1+d_2)=6\), since the local plane cohomology has
dimension \(2+2d_2\). Thus \(c=2\) plus the dimension of the image
of \(W\) in plane cohomology modulo Kummer. Full framing
coboundaries have zero plane class by the calculation in the
[supersingular proof](HECKE_WATKINS_RAMIFIED_TWO.md#supersingular-chart-and-its-kummer-line).

1. For \(S_3\) the smooth chart has the crystalline special fibre, hence
   its projected tangent is the good supersingular line. The
   point with \(x=5\) in the depressed model exists since
   \(f(5)\equiv1\bmod8\). The square-norm representative
   \(5-r\) is \(1+\pi^2\bmod\pi^6\). Divide successively by the squares of
   \(1+\pi,\ 1+\pi^2\) to obtain \(1+\pi^5\bmod\pi^6\).
   This is exactly the nonzero class of that proof. Hence \(c=2\).
2. In the ramified transvection case (T) is smooth with
   \(dS=0\bmod2\). Remove a framing change to hold \(F'\) fixed.
   The variation of \(H\) is in the span of \(1,N\), with
   \(N=\bar F'-1\). In (I) at the residue \(z_i=0\) and
   \(\bar\rho(i)=1+w_i N\). Thus the variation is that of a
   representation through the order-two inertia image upon restriction to inertia. More explicitly write
   \(dH=xI+yN\). The cocycle on inertia is
   \(w_i(xI+(y+x)N)\). Its plane projection on inertia is
   \((y+x)w_i v\) for \(v\) spanning the fixed line. On \(F\)
   it is zero. This last distinction matters since \(\bar F'\ne1\).
   Subtracting a coboundary leaves \(y+x\) times the unramified character times
   \(v\). This unramified plane class is Kummer. Indeed in the
   pre-depression model the rational root is odd and the other
   two are even in the valuation ring. The formal point with
   parameter 2 has \(4x\equiv1-4C\equiv5\bmod8\) by the short
   expansion with quadratic coefficient \(C\). Its rational
   coordinate \(4(x-r)\) is square. In the ramified quadratic
   factor it gives the unramified nonsquare 5 since the other
   roots have valuation one. These are precisely the coordinates
   of the unramified character times \(v\), by pairing with
   the three points. Thus \(c=2\).
3. At an unramified transvection \(H=2D\) in a suitable integral
   basis. The last row of (T) after elimination is divisible in
   differential by 2. Dividing by 2 gives the linear form
   \(\operatorname{tr}(\operatorname{adj}D\,dH)\bmod2\) with no
   \(dS\) term, since \(q\in4B\) and the particular solutions
   of the linear trace constraints can be taken even. The form
   takes value 1 on \(I\) and 1 on \(N\), so \(\gamma=1\).
   Varying \(S\) with \(dH=0\) gives only an unramified class by
   (I). This is Kummer since the formal point at 2 has coordinates
   \(4(x-r_j)\equiv 1-4r_j\bmod8\) up to a common unit
   \(4x\equiv1\bmod4\), and the quadratic root reduces to a
   primitive cube root of unity with residue trace one. Hence
   its class in the unramified quadratic factor is unramified
   nonsquare. The \(dH=I+N\) direction gives the nontrivial
   fixed-line class \(w_i v\) on inertia by (I). It cannot be Kummer
   modulo the unramified line. Pairing with \(v\) kills this
   direction, while the two Kummer generators, the formal point
   and \(v\), have independent pairings (the formal point gives
   the unramified nonsquare at the rational root in the depressed
   model, and \(v\) gives \(f'(r)\equiv3\bmod4\)).
   In the formal-point calculation \(4x\equiv1\bmod8\) in the
   depressed short model by \(x=t^{-2}+O(t^2)\).
   Thus \(c=3\).
4. At unramified \(C_3\), \(bc=4v(S)\) has gradient of depth one
   and the saturated off-diagonal variation is the pair of
   off-diagonal entries of \(D\bmod2\), up to a common factor.
   The trace variation is unramified and has zero plane class.
   By (I) the remaining inertia variation is the projection of
   \(D_i\bmod2\) off the Frobenius centralizer. Pairing at \(r\)
   therefore gives the character of \(-f'(r)\) on inertia. Indeed
   the part removed is in \(\mathbf F_4\) with trace the bit of
   \(-1\) by the determinant, and either element of trace one
   moves every binary line. Meanwhile a point with \(x=0\) or
   \(4\) has square ordinate since \(B\equiv1\bmod4,\ A\) odd.
   Its Kummer coordinate is \(-r\bmod4\). Neither \(-r\) nor
   \(f'(r)/r\) is a square modulo four. For the former the unique
   square root modulo two is \(r^2+r\), and for the latter it is
   \(1+r^2\). Squaring and using \(r^3=-3r-1\bmod4\) verifies
   the failures. Thus the nonzero Kummer line misses that direction,
   giving \(c=3\). The root labeling here is the one for the
   actual elliptic lattice, justified by the full matrix basis
   above.

## Global comparison and twisting

Use the [equation count and FM propagation](HECKE_WATKINS_ADDITIVE.md#the-equation-count)
with this dyadic factor and no mark at 2. At \(U=\varnothing\)
use the deferred sign argument of (9). At two the residual trace lies
on the crystalline special fibre for supersingular residue and on the
unramified trace disk otherwise. The same compact modules give
a lower bound on the size of the starting component and a
finite test at the end of propagation.

### From classical vectors to the integral action

**Lemma (Definite forms at trivial centre).**

Over a totally real field of even degree split at two, take the
[inverse cyclotomic determinant](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison).
At any fixed tame level the compact dual of definite forms before
localization is finite free over sufficiently small determinant-one
congruence subgroups. The completed good Hecke algebra is reduced
and torsion free with finitely many residual factors. Each is a
quotient of the corresponding global pseudo-ring. Regular cuspidal
packets with distinct smooth dyadic inertia characters of order
four give a dense span.

*Proof.* See [§11.1, from the lattice through interpolation](../../unpublished/watkins/main.tex)
for the argument adapted from FM Proposition 4.1. On the finitely
many compact orbits the projective stabilizers are finite. A small
determinant-one subgroup acts freely with open orbits.

Take an order-four character \(\eta\) of the dyadic units trivial
on \(-1\) and put \(\nu=\eta^2\). Test at \(K_0(8)\) with
\(\nu(a)\eta^{-1}(\det)\) for first diagonal entry \(a\).
After twisting, the two operators in (Eight) have product two
since \(\nu(5)=-1\). This injects the test into unipotent
coinvariants, giving principal series with unit characters
\(\eta,\eta^{-1}\) before twisting. Multiply the compact test
by algebraic coefficients of trivial centre. The adjoint entries
separate points modulo scalars and the compact test entries
have no common zero. This proves density after averaging.
Use [Badulescu–Renard, Theorem 18.1(a)](https://arxiv.org/pdf/0905.4143v1#page=44)
in both directions. The original [Jacquet–Langlands discussion of
Theorem 16.1](https://publications.ias.edu/sites/default/files/automorphic-forms-on-gl2_rpl_9.pdf#page=268)
only sketches this direction. Use [BLGGT, Theorem 2.1.1](https://arxiv.org/pdf/1010.2561v4#page=33)
and [Corollary 1.2 of their local comparison](https://arxiv.org/pdf/1105.2242v1#page=6).
Distinct inertia suffices to upgrade the semisimplified comparison
at two, including weight two.

The completed algebra acts faithfully on this span. The closed
graph of its Frobenius values has singleton fibres by the classical
traces, giving an integral determinant by the coefficient identities
on the same tests. Its image contains the Hecke generators.
This proves the assertion. \(\square\)

**Lemma (The two inducing characters).**

For the regular packets just constructed let \(V=\rho_v\varepsilon\)
at weight \(2j+2\), with jumps \(-j-1,j\). Let \(\alpha,\beta\)
be its two Weil characters. In upper unnormalised induction
the locally algebraic representation has a unitary completion
to which every classical map into completed forms extends.
Its central trace is \({\rm tr}(V)\) in the convention of PT.

*Proof.* In [§11.1](../../unpublished/watkins/main.tex) the
smooth inducing pair is \((\alpha,\beta|\cdot|^{-1})\)
by removal of the half twist and conversion to upper
unnormalised induction. The algebraic factor contributes
\(a^{-j}d^j\) on the diagonal. Thus the filtered line lemma
in [the two compact types](#the-two-compact-types)
applies. This supplies the comparison of FM pp. 27–28.
\(\square\)

**Lemma (Integral product comparison).**

Use the completed forms and residual factors just constructed.
Use the preceding completion calculation and the indicated
results of Paškūnas–Tung (PT). Then the residual summand
belongs to the product of the specified blocks. The identities
(Act) and (Prod) below hold integrally. This gives the part
of Proposition 4.2 needed at both ends of propagation.

Shrink tame level to remove tame characters. With trivial
centre the function model and its Hecke operators extend by
scalars. Start with the unramified \(O\) of
the spherical calculation, splitting the residual blocks.

Write \(W\) for the integral forms in a residual Hecke
summand, \(M\) for the Pontryagin dual of \(W[1/2]/W\)
and \(\mathbb T\) for its Hecke algebra. At \(v\mid2\) take the full projective
generator \(P_v\), with \(E_v=\operatorname{End}(P_v)\).
For the local pseudo-ring \(R_v\) with determinant
\(\varepsilon\) use the map \(R_v\to Z(E_v)\) of PT
Theorem 1.2, (1). Its restriction to \(P'\) gives (CH)
by PT Corollary 6.4 and Proposition 6.6. For \(g\) in
the local Galois group our assertion on \(M\) is
\[
           T_v^{\rm ps}(g)=\varepsilon(g)T_{\rm glob}(g),
                                                               \tag{Act}
\]
where the right side uses the interpolated Hecke trace above.
This includes the scalar block with its character.

On the dense span from (Eight) apply the preceding lemma.
PT Proposition 6.9 allows a finite coefficient extension with
the original block centre acting. The residual semisimplification
selects our block.

A classical map extends from this completion. Scale it to
send a stable lattice into the integral forms and take
\(O\)-linear coordinates in the coefficient extension.
Thus we have bounded maps \(f:\Theta\to W\) intertwining
the source action on the left of (Act) with the target action
on the right. Indeed the scalar identity holds on the dense
classical subspace of the completion before taking coordinates.
The reductions of \(\Theta\) are locally finite in this block
by PT §6.2, (19).

The images need not span \(W\) integrally. Given \(y\in W\)
and \(n>0\), density gives a finite direct sum of these maps
and a common denominator \(2^r\) with
\[
             2^r y\equiv f(x)\pmod {2^{n+r}W}.
\]
Here one may project any finite extension back onto \(O\)
fixing 1, which is primitive. Inside \(W/2^{n+r}W\), the
cyclic span of this class at \(v\) is a quotient of the finite-length span of \(x\) modulo
\(2^{n+r}\). It belongs to the block and the actions agree
on it by naturality. Multiplication by \(2^r\)
embeds \(W/2^nW\) in that larger quotient. This proves both
assertions at every depth, hence on the compact dual. No
choice of a common lattice for the classical packets is needed.

#### One place at a time
Let \(R,E_{\rm loc},P\) denote the completed products over
\(O\) of \(R_v,E_v,P_v\). We claim
\[
 M\simeq L\widehat\otimes_{E_{\rm loc}}P,\qquad
 L\text{ finite over }R\text{ and finite faithful over }\mathbb T .
                                                               \tag{Prod}
\]
Use the integral equivalence of PT §4.1 and the paragraph
before Corollary 6.7. It takes the compact dual of a
locally finite object to a compact right \(E_v\)-module
by \(\operatorname{Hom}(P_v,-)\). Its inverse tensors with
\(P_v\). Let \(L\) be the result of applying these Hom
functors to \(M\) successively.

To iterate, work first on smooth duals. A vector generates
a quotient of the tensor of its one-place cyclic spans,
by commutation of the actions. Filtering these spans gives
only tensors of split simples as factors, by right exactness.
Such tensors are simple. Indeed the orbit span of a tuple
of independent vectors of a split simple is the whole
direct sum, since any proper submodule would give a scalar
linear relation. This lets us isolate a pure tensor.

On smooth duals the equivalence is exact and preserves
filtered unions. It sends a simple tensor to the tensor of
the remaining factors, since the basic generator sends the
one-place simple to a line and the other factors are unions
of finite vector spaces.
Thus each finite-length filtration above gives one for the
remaining factors. Their actions stay smooth by taking the union of
their open-subgroup invariants before applying the functor.
The same argument with open ideals preserves continuity of
the earlier algebra actions. Conversely, in
\(X\widehat\otimes_{E_v}P_v\) a continuous functional
factors through a finite \(O\)-quotient in the second variable.
Evaluation at lifts of its generators embeds the span under
the remaining groups into finitely many copies of \(X^\vee\).
Thus the inverse also preserves the required local finiteness
and blocks. The unit and counit respect commuting actions by
naturality. This proves the product equivalence and the
isomorphism in (Prod). Regrouping the tensors with any
\(P_v\) last shows that (Act) acts on \(L\) by the same
central element, by balancing. Indeed either grouping represents
the same continuous balanced multilinear maps.

There are finitely many residual simples, each of finite
multiplicity in the smooth socle by admissibility. A map
from a simple is detected on one compact-fixed generator.
Thus the maximal semisimple quotient of \(L\) is finite. Indeed
modulo the sum of the local radicals the algebra is a product
of copies of \(k_0\), and that sum is nilpotent in every
finite continuous quotient, since the ideals commute and
each has nilpotent image. Compact Nakayama gives finiteness
over \(E_{\rm loc}\), hence over \(R\) by PT Corollary 6.4.
Restricting the global pseudocharacter and twisting by
\(\varepsilon\) gives \(R\to\mathbb T\). With determinant fixed,
traces generate, so (Act) identifies the two \(R\)-actions on
\(L\). The same generators suffice over \(\mathbb T\), and
faithfulness follows from the equivalence. In particular
\(\mathbb T\) is finite over \(R\) inside
\(\operatorname{End}_R(L)\).

### The size of a Hecke component

**Lemma (Growth on a Hecke component).**

Use the integral product comparison and the definite forms above
over a totally real field of even
degree \(d_A\) split at two, in the blocks of the spherical
calculation. For the ring \(D\) of each irreducible component
of the residual Hecke summand over the coefficient DVR \(O\)
with uniformizer \(\pi\), we have
\[
                       \dim(D/\pi)\ge2d_A .
\]
This gives the bound of FM Proposition 4.4 in these blocks,
since \(\pi\) is regular. It also checks the dimension input
to (17) on p. 37 of FM before the enhancement and framing.
The patching argument of Theorem 5.1 remains an external input.

**Proof.** Indeed let \(H_n\) be the principal subgroup of level
\(2^n\) in \(\mathrm{SL}_2(\mathbf Z_2)\). On each smooth residual
simple over the residue field \(k\),
the space fixed by \(H_n\) has dimension \(O(2^n)\).
By [the spherical calculation](#spherical-calculation) it suffices to check this on the
vertex module of the lattice tree modulo \(T-a\), with
\(T\) adjacency. At \(a=1\) summing coefficients gives the
trivial quotient since the valency is three. Its kernel is
therefore Steinberg, so the bound passes to it.

For \(n\ge1\) divide out the \(H_n\)-stable span of the root
and its three neighbours.
This costs at most four dimensions of invariants and separates
the three branches, since every remaining relation stays in
one branch. In each branch choose coordinates identifying its
level \(j\ge1\) with \(2\mathbf Z_2/2^j\mathbf Z_2\) by reduction of lines.
The upper shear \(u\) translating by two acts transitively. Put \(X=u-1\)
and write \(v_j\) for the vertex at zero. Its two children
differ by \(u^{2^{j-1}}\), so
\[
             v_{j-1}=a v_j-X^{2^{j-1}}v_{j+1}\qquad(j\ge2).
\]
Thus the span of each finite initial segment is generated over \(k[X]\)
by its last two levels, one vertex from each. The kernel of
\(X^b\) has dimension at most \(2b\) by rank-nullity, since
the cokernel is generated by two elements over \(k[X]/X^b\).
Take the union and use \(u^{2^{n-1}}\in H_n\), whose
difference from the identity is \(X^{2^{n-1}}\).
For \(d_A\) factors the tensor description above gives
\(O(2^{nd_A})\) on every finite-length object by left exactness.

By freeness before localization, \(M\) is a summand of a finite free
module over \(O[[H_c^{d_A}]]\) for \(c\) sufficiently large.
Modulo the Hecke maximal ideal \(M\) has finite length in
the product block. Indeed exactness takes the quotient by
its finitely many generators to the same quotient of \(L\),
finite-dimensional by (Prod).

Choose a Hecke element vanishing on all other components
and nonzero on ours by reducedness and prime avoidance. Its action is
nonzero by faithfulness. If the operator is \(\Theta\), choose
\(j\) maximal with \(\Theta M\subset\pi^jM\). The image \(N\) of
\(\pi^{-j}\Theta\) modulo \(\pi\) is then a nonzero submodule of \(M/\pi\) acted on by
\(D/\pi\), since the component prime killed the operator
already before division. Here reduction is taken on the
operator acting on the compact summand. In particular
\(N\) is both a quotient of \(M/\pi\) and a submodule of it.
The chosen scalar division is possible because \(M\) is
torsion free and complete and the action was nonzero.

Let \(I\) be the augmentation ideal of
\(k[[H_c^{d_A}]]\), with \(k=O/\pi\). Its graded ring is
polynomial in \(3d_A\) variables. Indeed successive congruence
quotients are the trace-zero matrices in each factor and
squaring identifies successive layers for \(c\ge2\). Thus
lifts of a basis generate, and commutators lie two layers
deeper, generated by fourth powers. In the finite group
algebra modulo level \(c+t\), the graded ring is therefore
commutative, generated in degree one with \(2^t\)-th powers
zero. Its dimension equals the group order \(2^{3td_A}\)
by nilpotence of the augmentation ideal. Hence there are
no further relations. These finite quotients compute each
fixed degree for large \(t\), since the kernel is generated
by differences of \(2^t\)-th powers.

Consequently \(\dim_k(N/I^b N)\) grows at least as \(b^{3d_A}\).
Multiply one nonzero vector by monomials up to degree
\(b-1\) minus its initial degree in the ambient free module.
Their initial forms are independent since the polynomial
ring is a domain. In the other direction
let \(J\) be generated by \(r=\dim D/\pi\) parameters.
The quotient \(N/JN\) has finite length in the block since
its maximal-ideal layers are quotients of sums of the
residual quotient of \(M\). Each Hecke layer
\(J^iN/J^{i+1}N\) is a quotient of one copy per monomial
of degree \(i\) of this module. Modulo \(I^b\) each copy
has dimension \(O(b^{d_A})\) by the invariant bound, since
\(I^b\) contains the differences from level
\(c+\lceil\log_2 b\rceil\) by powering. Finally
\(J^{Cb}N\subset I^bN\) for a fixed \(C\), since \(J\)
acts nilpotently on the finite space \(N/IN\) and commutes
with \(I\).
Counting monomials of degree less than \(Cb\) gives
\(3d_A\le r+d_A\), as claimed. \(\square\)

The [finite test](../../unpublished/watkins/verification/types.py)
constructs the binary matrices underlying the four adjacency
quotients over \(\mathbf F_4\). For each depth from two through
ten it imposes just the interior relations after killing the
first two spheres (distances zero and one). It checks generation
by the last two levels and takes the further quotient by
translation differences. The [Lean lemma](../../unpublished/watkins/lean/Watkins.lean)
bounds the kernel of \(X^b\) on any finite span generated
modulo \(X\) by two vectors. Neither check supplies the
representation-theoretic inputs.

### A single compact-open test
We detect support at finite level, letting the dyadic
parameters vary independently. Compare [Unrestricted pro-modularity at the prime two, Lemmas 3.3–3.6](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Unrestricted-pro-modularity-at-the-prime-two-October-6-2026/two-adic-promodularity.pdf).

Use (Act) and (Prod) on the final field, where two again
splits completely. The cyclotomic twist in (Act) disappears
in characteristic two.

**Lemma (Independent trace disks).**
At each dyadic place take a disk \(R_v\twoheadrightarrow
A_v=k_0[[s_v]]\) of the simple spherical fibres lemma. Put
\(B=k_0[[s_v:v\mid2]]\) and let \(\mathcal I\) be the
product of the subgroups \(K_0(2)\) upper triangular modulo
two in \(K=\mathrm{GL}_2(\mathbf Z_2)\). Then
\[
  \operatorname{Supp}_B(L\otimes_R B)
       =\operatorname{Supp}_B(M_{\mathcal I}\otimes_R B).
\]
In particular \(\mathbb T\otimes_R B\) is finite-dimensional
over \(k_0\).

**Proof.**
At a geometric point of \(\operatorname{Spec}B\) with field
\(\Omega\), put
\[
 N=L\otimes_R\Omega,\qquad
 U_v=E_v\otimes_{R_v}\Omega,\qquad
 C_v=(P_v)_{K_0(2)}\otimes_{R_v}\Omega .
\]
Write \(U,C\) for the tensor products of \(U_v,C_v\) over
\(\Omega\). Then
\[
                 M_{\mathcal I}\otimes_R\Omega\simeq
                         N\otimes_U C .                         \tag{Sph}
\]
Start with (Prod) over the integral rings. Each \(E_v\) is
finite over \(R_v\) by PT Corollary 6.4. Modulo the maximal
ideal of \(R_v\) the generator thus has finite length, with
admissible smooth dual. Compact Nakayama gives finiteness of
\((P_v)_{K_0(2)}\) over \(R_v\). Take a finite presentation
of \(L\) over \(E_{\rm loc}\) and apply closed coinvariants.
On each copy of \(P\) we impose the relations one factor
at a time. This gives the completed product of the local
coinvariants. Finite presentations over the \(R_v\) now give
ordinary tensors on the fibre. Only right exactness was used.

It suffices to show \(S\otimes_{U_v}C_v\ne0\) for every simple
right \(U_v\)-module \(S\). Indeed any nonzero \(N\) has a
simple quotient, a tensor product of local simples. The sum
of the local radicals extended to \(U\) is nilpotent and the
quotient is a product of matrix algebras over \(\Omega\).

First suppose the residue is scalar and \(s_v=0\). By the
same presentation argument and the integral equivalence
before PT Corollary 6.7, the test on a simple
gives the coinvariants of the corresponding compact simple,
extended from \(k_0\) to \(\Omega\). These are the duals of
the invariants in the trivial and Steinberg representations.
Both are nonzero. For Steinberg use the indicator of the
fibre of infinity under reduction of the projective line.
It is fixed by \(K_0(2)\) and nonconstant.

Everywhere else we can use \(K\). Let \(e\) select \(P'\)
in \(P_v\). Outside the scalar block \(e=1\). In the scalar
block \(P'\) omits the character, so we must show that this
omission is harmless where \(s_v\ne0\).

Put \(D=E_v\otimes_{R_v}A_v\). We claim
\[
                               s_v^2\in DeD .
\]
For \(j\ge1\) take the right module \(D/(DeD+s_v^jD)\).
Its compact object has finite length with only trivial factors
by PT §4.1 and the same integral equivalence. The perfect group \(\mathrm{SL}_2(\mathbf Q_2)\)
acts trivially, since its image lies in the group of upper
unitriangular matrices. By determinant and the trivial central
character, the action factors through
\(\Lambda=k_0[\mathbf Q_2^\times/\mathbf Q_2^{\times2}]\).

Now the central Frobenius trace acts on \(\Lambda\) by
multiplication by an element of augmentation zero, since
it kills the trivial quotient. This element squares to zero
in characteristic two. By naturality the square of the trace
therefore kills every finite \(\Lambda\)-module, each a
quotient of copies of \(\Lambda\). On our object the trace
is \(s_v\). This proves the claim by separatedness of the
finite \(A_v\)-module \(D/DeD\).

Thus \(e\) is full in \(U_v\) wherever we are using \(K\).
Inserting \(1=\sum_i a_i e b_i\) gives
\[
 S\otimes_{U_v}C_v\simeq Se\otimes_{eU_ve}eC_v
    \twoheadrightarrow Se\otimes_{eU_ve}
                  (C_1\otimes_{R_v}\Omega)\ne0.
\]
Indeed \(Se\) is simple and nonzero by fullness,
\(eC_v\) surjects onto the spherical coinvariants of \(P'\),
and the last tensor is nonzero by (K1).

Finally \(M_{\mathcal I}\) is finite over \(O\) by freeness before
localization, since \(\mathcal I\) contains the small
uniform subgroups there. Its tensor with \(B\) is supported
at most at the closed point. Every point of
\(\mathbb T\otimes_R B\) lies over the support on the left
by finite faithfulness and Nakayama. The algebra is finite
over \(B\), proving the assertion.

Return to [the propagation argument in Section 11](../../unpublished/watkins/watkins.pdf). Since two splits completely,
the local traces factor through the indicated disks,
giving a map from \(B\) to the normalized curve ring. At a
geometric generic point, support gives a Hecke eigensystem
with this restricted trace. The two maps agree on \(R\)
by (Act), so the trace takes values in a finite
field by the lemma. Yet restriction preserves variation. A fixed
positive power of every group element belongs to the subgroup,
and in determinant one the trace of that power is a monic
polynomial in the trace. This contradiction proves finiteness
by complete Nakayama.

### Generic comparison

At characteristic-zero points FM Theorem 1.1 and local compatibility
give the specified representation at 2, where \(U_2=0\). For the
infinitesimal check Kisin's finite-algebra condition makes the
self-extension crystalline over a finite Galois extension. Its
adjoint class dies with \(B_{\rm cris}\) already over \(\mathbf Q_2\)
by restriction and corestriction in characteristic zero. In the
CM case the permutation character on the inducing lines is trivial
on dyadic inertia since the auxiliary-prime inertia image has order
three. The CM field is therefore unramified at 2 and
[Newton–Thorne, Theorem 5.4](https://arxiv.org/pdf/1912.11265#page=41)
applies in both cases. This gives exactly the
[generic comparison, including the old roots](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison).
The augmented surjection follows by flatness and trace generation.
Now \(\epsilon=0\) and \(c-\gamma=2\), giving the result by (9).

For defect six take the order-three base \(F\) by twisting by
\(-4,8\) or \(-8\) as in DFV. In the determinant argument for
\(F\) use the Selmer classes of the target, killing localization
at 2 at cost at most \(1+d_2\le2\). At odd primes the twist is unramified. The test at \(Q\)
uses the toric pairing on the target and therefore costs at most
the target \(j\). The toric line is unchanged and the base chart
allows the sign variation. Either real localization is allowed. The
new dyadic test costs at most the table value on the retained
subspace. The [integral lift](../../unpublished/watkins/main.tex)
gives oddness of the base constant directly in this transitive case
(compare [Tang v1, Proposition 2.6](https://hexagonmath.org/pdf/2611.00285v1#page=10)). Both dyadic local
squared-coefficient series are 1. Thus the same unfolding gives
\[
 v_2(m_E)-v_2(m_F)\ge n_E-2+
    (v_2(\Delta_E)-v_2(\Delta_F))/6 .
\]
At \(n_E=4\) the last term is nonnegative by congruence modulo
12 and \(v_2(\Delta_F)=4,8\). At \(n_E=6\) it is at least
\(-1\). This covers the localization cost. In this application
\(\beta\) uses the base depths and the target count \(j\) of
nonsplit primes in \(Q\). In fact \(a(p)\) is unchanged because
Frobenius and the multiplicative sign change together. Thus this
is precisely the target \(\beta\). \(\square\)
