# The order-three dyadic type and its quadratic twists

**Theorem (Tame cubic inertia and its twists).**

Let \(E/\mathbf Q\) have global image \(S_3\) on \(V=E[2]\), and
potentially good reduction of semistability defect 3 or 6 at 2.
With the inputs of the [additive argument](HECKE_WATKINS_ADDITIVE.md),
including FM, and for the twist step Tang v1 Proposition 2.6, one has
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

Work first with determinant cyclotomic and trivial compact central
character, before the simultaneous normalization twist in FM §4.2.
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
by precomposition. The fixed-determinant Cayley–Hamilton
algebra maps onto \((E')^{\rm op}\)
outside the supersingular case. Thus on a free coefficient dual
of \(C_\sigma\) the left Galois matrices are transposes, without
inverting the group elements. This preserves traces.

For an absolutely irreducible lift \(V\) in question,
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
proper closed invariant subspace. In particular use \(L\)
itself here, including when it has dimension two. This proves
nonvanishing for the sign of the permutation action at cubic
inertia and for the spherical line on the supersingular
crystalline disk of [Khare–Wintenberger II,
§3.2.3](sources/khare-wintenberger-serre-ii.pdf) (KW).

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

For supersingular residue this lifts to \(C_1=O[[T]]\) as module
by compact Nakayama and torsion freeness. The central action is by
scalars in this ring. We show that its image is the KW disk,
without needing a normalization for the spherical eigenvalue.
Each KW point with \(\lambda\in2O\) gives a nonzero pairing
which is an eigenfunctional for \(T\), say of eigenvalue
\(t_\lambda\), since the smooth spherical line has dimension
one. In fact \(t_\lambda\in2O\). It is small since a polynomial
over \(O\) with unit constant term is invertible on \(O[[T]]\)
(use the minimal polynomial, scaled to be integral, if
\(|t_\lambda|\ge1\)). It belongs to \(\operatorname{Frac}O\)
because after finite Galois extension every conjugate completion has
the same parameter \(V\) by PT Proposition 6.11. By CDP
Theorem 1.3(i) the smooth spherical representation giving that
completion is determined by the period module via classical
local Langlands. Thus all conjugate eigenvalues agree.

Lift \(\lambda\) to the central pseudo ring by trace generation
at absolutely irreducible residue, and let \(f(T)\) be its
action. The continuous eigenfunctional evaluates power series
at \(t_\lambda\), so \(f(t_\lambda)=\lambda\). Already \(\lambda=0,2\)
force the linear coefficient to be a unit, since otherwise the
two values would agree modulo four. Thus \(f\) is an integral
parameter by formal inversion. In this parameter every central
element agrees with its KW image on \(2O\), hence identically.
Consequently \(C_{\mathrm{sgn}}/2\) is cyclic over the central
ring with exactly the KW special fibre as annihilator locus,
including scheme structure.

For the other two blocks we give details of the Galois action
modulo 2. Write \(t=a+X\) for the varying unit eigenvalue of the
spherical sum and \(B_X=k_0[[X]]\). Use smooth unnormalised induction
of the unramified pair \(t,t^{-1}\) on \(k_0((X))/B_X\), ordered
so that the spherical sum acts on the constant compact-picture
vector by \(t\) (two cosets have the other value). Its compact
dual has projective-generator module, restricted to our corner,
free of rank one over \(B_X\). Reduction at \(X=0\) has the
indicated constituent once, and the assertion follows by exactness
as in the [scalar-block calculation](HECKE_WATKINS_LOCAL_DEFECT.md#the-split-imaginary-case-and-characteristic-two-support).
The central pseudo is the unramified pair throughout. Explicitly
lift the pair to inverse unramified characters over \(O[[X]]\)
using the Teichmüller lift of \(a\). As in that calculation the
compact picture and exactness commute with coefficient quotients.
For a characteristic-zero specialization let the ordered
unramified lifts be \(u,u^{-1}\). The continuous induction
has PT Proposition 6.9(1) parameters
\(\psi_1=u,\ \psi_2=\chi u^{-1}\), since its second entry is
\(\psi_2\chi^{-1}\). At a dense set with distinct inducing
characters this gives central trace \(u+\chi u^{-1}\), hence
the identity holds over the power series ring.
Reduction removes this correction. The corner action therefore
gives an unramified character on the rank-one module, since over
the fraction field the two roots are distinct and the
Cayley–Hamilton identity for \(g\) and Frobenius times \(g\)
forces one of the two characters.

More precisely there is a balanced pairing of this rank-one
generator module with the \(T\)-branch of \(C_1/2\) into \(B_X\).
Compose a map from \(P'\) to the compact dual of the induction
with evaluation on the constant compact-picture vectors. Their
coefficient module has compact dual \(B_X\) via the coefficient
of \(X^{-1}\). Evaluation kills the other branches and identifies
the transpose of \(T\) with multiplication by \(t\), hence is
\(B_X\)-linear on the branch. Precomposition on the generator
module transfers to the given endomorphism on \(C_1/2\).
The pairing is nonzero by projective generation in the distinct
case. If the Steinberg projective missed all their translates,
the generated smooth subobject would have only character factors
and would be trivial on \(\mathrm{SL}_2\). Translating the constant
vector by \(\operatorname{diag}(2,1)\) gives different values on
the two Iwahori disks for a coefficient not killed by \(t-t^{-1}\),
contradicting this. Since both modules on the branch are free of
rank one, agreement after inverting \(X\) proves the stated
unramified action before inverting it.

Consequently, for a Frobenius lift \(F\), put \(S=T^{\rm ps}(F)-s_0'\)
where \(s_0'\) is 0 for scalar residue and a lift of 1 for \(C_3\).
Modulo two, \(S=t+t^{-1}-\bar s_0'\). The scalar branch is free
quadratic over \(k_0[[S]]\) by \(S=X^2/(1+X)\), and Frobenius
acts cyclically by multiplication by \(t\) or its inverse.
The two distinct branches are each free of rank one over
\(k_0[[S]]\), since \(1-a^{-2}\ne0\). Their Frobenius
characters are different already at the closed point. Indeed
the two orders of induction give the two different simples.
In PT §4.4 their compact duals go to the two different
characters, and the proof of PT Proposition 4.18 identifies
this action by tensoring the right simple with the free
rank-one modified Colmez module of the generator. It follows that \(C_{\mathrm{sgn}}\) is free of rank
two over \(B=O[[S]]\), again by compact lifting and torsion freeness.
The action of inertia reduces to the identity over the **entire**
\(B/2\).

### From the compact modules to trace disks

Take the 2-torsion-free reduced closure of the framed potentially
crystalline points of the specified type and determinant, using
[Kisin, Corollary 2.7.7 and Theorem 3.3.8](https://doi.org/10.1090/S0894-0347-07-00576-0).
Its characteristic-zero local dimension at the elliptic point is
four. Indeed the unrestricted dimension is five, and the varying
determinant divided by the fixed one is unramified by weight and
type. Locally in characteristic zero take its unique square root
near 1 and untwist, splitting off one disk. There are infinitely
many distinct traces. Otherwise the generic locus would be covered
by finitely many dimension-three frame orbits, by absolute
irreducibility. Equivalently a constant trace infinitesimal deformation
is inner by the matrix-basis argument, whereas the smooth fixed
determinant germ has dimension four. We use here that after inverting
2 the power series quotients are Jacobson with coefficient-field
closed points, as also follows by complete local Noether normalization
on each horizontal prime.

In the supersingular case the central action on the sign module
is cyclic by lifting from modulo 2. Thus the quotient by its
annihilator has special fibre \(k_0[[\lambda]]\), so is a quotient
of a one-variable \(O\)-disk. It supports the infinitely many
traces just obtained, forcing equality by Weierstrass preparation.
The actual potentially crystalline unframed quotient equals this
disk, by trace generation and the same density. It is smooth, and
its binary tangent is exactly the KW tangent. Framing adds three
variables.

In the two remaining blocks use the free rank-two module above.
At each indicated central point the quotient of its fibre at the
corresponding \(S\) by the central character relations is nonzero.
It has dimension at least two by the Cayley–Hamilton identities.
Indeed at an absolutely irreducible pseudo the group algebra
quotient by these identities is the full two-by-two matrix algebra.
One can see this by using an element with distinct eigenvalues,
sandwiching the identities as in the scalar-block calculation, and
using a nonzero product of opposite off-diagonal entries to identify
the two off-diagonal spaces with lines. Hence the fibre already has
the specified scalar action and the dual Galois representation there
is the one with this trace. In particular distinct traces have
distinct \(S\). Density now proves the centre acts by scalars over
\(B\), with an actual representation \(\rho_0\) on the \(B\)-dual
having that trace and cyclotomic determinant. In the distinct case
this also shows that both residual Frobenius roots occur. In both
cases \(F_0=\rho_0(F)\) is cyclic modulo the maximal ideal.
All constructions with split coefficients can be tested after
unramified extension. The framed reduced closure itself descends
since the point condition includes all coefficient extensions and
is Galois stable.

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

1. For \(S_3\) the smooth chart has the KW special fibre, hence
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
use the deferred sign argument of (9). In the supersingular block
the special-fibre trace is on the KW special fibre, so the
[compact coinvariant exclusion](HECKE_WATKINS_RAMIFIED_TWO.md#supersingular-support-in-completed-forms)
applies. At either transvection it is the unramified scalar-block
pseudo by the trace disk, exactly the hypothesis of the
[ordinary exclusion](HECKE_WATKINS_LOCAL_DEFECT.md#the-split-imaginary-case-and-characteristic-two-support).
For distinct characters the same exclusion has the following
simplification. Over the putative curve the two unramified roots
are distinct even residually. If the local pseudo is constant
use FM Proposition 4.2 directly. Otherwise complete at the residual
value of one root and pass to its Laurent series field. PT
Proposition 4.18 and Theorem 6.3 apply to the **full** generator.
The two Frobenius projectors in the specialized Cayley–Hamilton
algebra have scalar corners with square-zero off-diagonal radical,
as in the ordinary exclusion. Both simples occur by the two
unramified inductions above (their reductions are different simples
of the basic algebra). Equivalently the two distinct characters
of the corner specialize the two Frobenius roots, as seen on
\(C_1/2\). Thus a simple quotient of the product module at the
curve gives the same map from a product of inductions on the
Laurent-series field modulo its ring of integers into torsion
forms, by clearing denominators. The disk generators are Iwahori
fixed and divisible by all powers of the trace minus its residual
value, impossible by admissibility. Hence the global special fibre
is finite in every case.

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
subspace. By [Tang v1, Proposition 2.6](https://hexagonmath.org/pdf/2611.00285v1#page=10)
the optimal base Manin constant is odd, hence so is the base
constant by the odd isogeny argument of (4). Both dyadic local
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
