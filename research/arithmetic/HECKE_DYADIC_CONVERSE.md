# A dyadic converse for a modular factor

At level \(5603=431\cdot13\), two congruent newforms have opposite
signs at 13. Both have \(W_{431}=-1\). Their coefficient fields have
degrees \(108,87\), in order of \(W_{13}=+1,-1\), but both chosen
completions are \(\mathbb Q_2\). The rational rank distribution after
a common quadratic twist, in this order, are

| Rational ranks | Density from the converse | Local condition |
|---|---:|---|
| \(0,0\) | \(1/28\) | \(13\mid d\), common sign positive |
| \(0,87\) | \(13/28\) | \(13\nmid d\), first sign positive |
| \(108,0\) | \(13/28\) | \(13\nmid d\), first sign negative |
| \(108,87\) | \(1/28\) | \(13\mid d\), common sign negative |

[Five certified twists](#all-four-pairs-at-level-5603) realise all
four rows without the converse. The assertions about density allow
an exceptional set of density zero. The
[degree calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
and [P11.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
already give the table for *Selmer coranks* after dividing the two
columns of ranks by 108 and 87. The [rank transfer](HECKE_BSD.md)
now gives these ranks and analytic orders using finiteness and an
auxiliary ordinary prime. What follows retains a separate approach
to a converse directly at two. None of its three proposed estimates
is needed for the rank table.

This note isolates the arithmetic replacements in the irreducible
proof of the [7 October 2026 elliptic converse](sources/openai-goldfeld-two-converse-2026-10-07.pdf),
denoted by G below. It gives a proof of the implication from three
explicit interpolation estimates and a proposed derivation of those
estimates. The argument below reduces **simultaneous Heegner
derivatives** to a calculation before character evaluation, and
compares determinants without choosing compatible bases. This is
a research proof proposal. We record the implication separately
from the application of G's interpolation arguments to projected
coefficients. The latter requires an audit before it can serve as
an independent proof by dyadic methods.
G, Theorem 9.1, has an elliptic curve in its hypothesis. Neither
restriction to a degree-one place nor projection of the conclusion for
an elliptic curve gives a theorem for the two factors above.

## What has to be held fixed

Let \(f\) be a primitive weight-two form of odd squarefree level \(M\)
and trivial character with coefficient field \(L\), ordinary at
\(\lambda\mid 2\), with \(L_\lambda=\mathbb Q_2\) and full residual
image \(\mathrm{GL}_2(\mathbb F_2)\). Fix a complex embedding and an
extension of the valuation at \(\lambda\) to the algebraic numbers,
normalised by \(v(2)=1\). Take the isogenous model with full
\(\mathcal O_L\)-action as in P11.1. Write \(e_\lambda\) for the integral
idempotent in \(\mathcal O_L\otimes\mathbb Z_2\). For any initial
quadratic twist, including one ramified at \(2M\), let \(g\) be the
primitive twist, \(N\) its conductor, \(A\) the corresponding twist
of the model, and put
\[
 T=e_\lambda T_2A,\qquad V=T/2,\qquad D=T[1/2]/T.
\]
Thus \(T\) has rank two over \(\mathbb Z_2\) and cyclotomic determinant.
Twisting does not change \(V\). The coefficient field stays \(L\)
by twisting back and strong multiplicity one. The abelian variety of
\(g\) is isogenous over \(\mathbb Q\) to \(A\) by the twist identity
on Tate modules. Use the same convention for further twists.

We use the parity statement of P11.1 for the *original* ordinary
form and the product character. The proof below needs no assertion
of ordinarity for \(g\). Constants may depend on \(g\), even on the
chosen initial discriminant. Subsequent twists \(h\) are odd
fundamental discriminants prime to \(2N\) with prescribed unit
squareclasses at a fixed support. Include the parameter 1.

Write \(c(h)\) for the corank of the projected discrete Kummer
Selmer group and \(s(h)\) for the length of its quotient by its
maximal divisible subgroup. Write \(r(h)\) for the \(L\)-dimension
of the rationalised Mordell–Weil group. Then
\[
 c(h)=r(h)+\operatorname{corank}_{\mathbb Z_2}
                   \Sha(A^{(h)}/\mathbb Q)[\lambda^\infty].
\]
This says nothing about the order of the finite quotient. Put
\(t_q=\dim V^{\mathrm{Fr}_q}\) and \(w(h)=\frac12\sum_{q\mid h}t_q\).
The three Frobenius types identity, transposition, three-cycle have
\(t_q=2,1,0\). Denote by \(\mathcal L(h)\) the central value times the
quadratic Gauss sum divided by a fixed Shimura period for the sign of
\(h\), with the usual fixed weight-two period factor absorbed. We only
compare like signs, so fixed changes of period have bounded cost.

## One place at every precision

**Lemma (Projected Kummer conditions).**
Over a finite extension \(F\)
of a nonarchimedean local field of characteristic zero, the complex
\(U_F=(e_\lambda A(F)^\wedge_2)[-1]\) maps into
\(R\Gamma(F,T)\) and is its own exact orthogonal condition for the
determinant pairing. This remains true under derived reduction modulo
\(2^a\). The assertion applies to every quadratic twist.

**Proof.** The dual abelian variety has the dual integer action. Its
projected Tate lattice is \(T^\vee(1)\). A polarisation identifies the
two rational representations compatibly with the actions, since the
Hecke field is totally real and self-adjoint. One can use the
polarisation from the new component, clearing a fixed isogeny.
On the chosen two-dimensional summand its alternating form is a
nonzero rational multiple of the determinant pairing.

For either lattice the integral Kummer group is the full preimage
of the rational finite subspace. Indeed its quotient in integral
cohomology is a Tate module, hence torsion-free. A rational isogeny
takes rational Kummer spaces to each other, and scaling that map to
the determinant isomorphism therefore identifies the **integral**
Kummer images. This step avoids inverting a polarisation degree on
torsion. Since \(H^0(F,T)=0\), truncation gives the asserted map.
Derived reduction has degree zero the torsion of the point module
killed by \(2^a\), and degree one its quotient by \(2^a\). The former
maps isomorphically to invariants and the latter injects as the
finite Kummer image. Local Tate duality for the variety and its dual
now gives exact annihilators. As in G, Lemma 13.2, the composite
\(U_F\otimes^{\mathbf L}U_F\to\mathbb Z_2[-2]\) is null since its
ordinary bilinear form vanishes. The induced map from the quotient
complex to the shifted dual is an isomorphism modulo two, hence an
isomorphism integrally. This gives the local condition with its
duality map, including the torsion in degree zero on reduction.

At a good odd \(q\) ramified in a twist, inertia contains \(-1\)
on the twisted lattice. Its invariants on the divisible module are
precisely \(V\). Halving a fixed \(x\in V^{\mathrm{Fr}_q}\) in
\(T/4\) gives Kummer inertia \(x\), so the inertia map of the local
condition is an isomorphism onto this fixed space. The second
coordinate of the lift is determined by the matrix modulo four.
An unramified change of twist changes it by \(x\) modulo Frobenius
coboundaries. Pairing with \(y\) therefore adds \(\det(x,y)\).
This is zero on a transposition line. At a good unused prime the
length of local torsion is
\[
 v\big(\det(1-\chi_h(q)\mathrm{Fr}_q\mid T)\big)
      =v(1-\chi_h(q)a_q(g)+q).
\]
Using the order of the whole reduction here would count other
dyadic places.

## A replacement for the isogeny calculation

For \(K=\mathbb Q(\sqrt{k})\) imaginary of odd fundamental
discriminant split at \(2N\), use either of the two configurations
in G, §3.2. In genus data \(k=hh_*\), the factors are coprime,
\(e=h_*\) and the ring conductor \(c=1\). In ring data
\((k,h)=1,\ e=h,\ c=|h|\). All the discriminants used are prime
to \(2N\), square factors in twist parameters are discarded, and
\(t_v=\dim V^{\mathrm{Fr}_v}\) at good places of \(K\).
Let \(s_K(e)\) denote the analogous finite length over \(K\).

**Proposition (One-place conductor correction).**
If the sum of
the two rational Selmer coranks is bounded, then
\[
 s_K(e)+\sum_{q\mid c}\sum_{v\mid q}t_v
 =s(e)+s(ek)+\sum_{q\mid k}t_q+2\sum_{q\mid c}t_q+O_g(1). \tag{1}
\]
The error may depend on the corank bound. It is independent of
the number of ramified primes. No BSD formula is used.

**Proof.** Put \(T_1=T^{(e)}\oplus T^{(ek)}\) and
\(T_2=\operatorname{Ind}_{K}^{\mathbb Q}T^{(e)}|_{G_K}\).
The sum and difference matrix gives an injection \(T_1\to T_2\)
with cokernel \(V\). The reverse matrix composes to multiplication
by two. On local point modules use the corresponding restriction
and signed restriction, with trace and signed trace in reverse.
Use Shapiro on the induced side.

Use the compact Selmer cone of G (13.1), with the projected Kummer
conditions at all finite places in the support \(S\) of \(2Nkc\),
omitting the real condition. Use degrees through two for the length
count. Here are details concerning truncation at two.

* The first group is compact Selmer up to a bounded real correction.
  Its torsion is bounded by global torsion, which injects locally at
  two. The free rank is the corank. Indeed for large \(a\), degree one
  after derived reduction has length \(a\,c_{\rm Sel}+s_{\rm Sel}+O(1)\).
  The finite-level Kummer sequence identifies it with the \(2^a\)
  torsion of discrete Selmer up to global torsion and the real condition.
  Both discrepancies are bounded by the fixed local modules. The
  universal coefficient sequence thus also gives
  \(\ell H^2_{\rm tors}=s_{\rm Sel}+O(1)\).
* Above two in cohomological degree the errors are bounded in each
  degree used. In degree three the cokernel of global-to-local
  \(H^2\) is bounded by dual global torsion by Poitou–Tate, and
  higher global cohomology comes from real places. In degree two
  the free ranks are bounded too. After inverting two, the matrices
  identify both complexes, and on the imaginary side duality
  identifies the ranks in degrees one and two. Thus the maps on
  free lattices cost bounded index by the composites.
* In the cone of the comparison write \(\chi\) for alternating
  length in degrees through two, including negative degrees. Its
  value is \(s_K(e)-s(e)-s(ek)+O(1)\), by the preceding bounds
  and the long exact sequence. For a map of lattices use length
  of cokernel minus length of kernel. Terms at the truncation
  boundary cost \(O(1)\) by the degree-three bound.

Apply the same count to the diagram defining the two Selmer cones.
Its global comparison cone is \(R\Gamma(G_{\mathbb Q,S},V)\).
Its truncated Euler characteristic is bounded independently of
\(S\). Adjoining a good odd prime adds the unramified cohomology
of \(V(-1)\) shifted by one, of Euler characteristic zero.
The full local comparison cone is \(R\Gamma(\mathbb Q_q,V)\),
also of Euler characteristic zero at odd \(q\). These counts for
the diagram can be added through degree two with bounded error,
since the local complexes have no degree three and global degree
three is bounded. The local point comparisons at \(2N\) cost
\(O_g(1)\), by finite local types and the composites.

At other primes the local point modules are finite and placed in
degree one. Thus the contribution is the sum of the two rational
lengths **minus** the sum of the lengths over \(K\). At \(q\mid k\)
one rational character is ramified and the good module over \(K\)
has the same residue Frobenius as the good rational module. This
leaves \(t_q\). At \(q\mid c\) both rational characters ramify,
leaving \(2t_q-\sum_{v\mid q}t_v\). This proves (1).

In genus data (1) retains a term of size \(2w(h)\) even with
unboundedly many prime factors. A bounded exponent for the kernel
and cokernel of the isogeny alone would not have justified discarding
their lengths.

## Projecting the Heegner construction

Let \(y_c\) denote the image of the pointed CM divisor of conductor
\(c\) in \(A(H_c)\) for the ring class field \(H_c\). Use one fixed
map \(X_0(N)\to J_0(N)\to A\), after an integer multiplier to
eliminate the images of cuspidal differences. Write \(P_c(e)\)
for its **sum** weighted by \(\chi_e\) restricted to \(G_K\). It
belongs after twisting to \(A^{(e)}(K)\). We omit the two imaginary
fields with extra units. In the genus case the character is
unramified. In the ring case its conductor is \(c\), by the norm on
local units at every \(q\mid c\).

### Heights and indices

Use the first formula of [Cai–Shu–Tian, Theorem 1.1](sources/cai-shu-tian-explicit-waldspurger.pdf#page=3)
for the **individual newform component** in the Jacobian. Every
prime of \(N\) splits, \((kc,N)=1\) and \((k,c)=1\). There is no
shared-prime or variable unit factor. Quadratic induction factors
the Rankin L-function. For a fixed real embedding \(\iota\) the
height on that summand is therefore a fixed positive multiple of
\[
 c\sqrt{|k|}\,
       [L(g\otimes\chi_e,s)L(g\otimes\chi_{ek},s)]'_{s=1}.
\]
Transport the height via the fixed isogeny on the new component.
The eigenspace projection is taken after tensoring the rational
Mordell–Weil space over \(L\) with \(\mathbb R\) by \(\iota\).
A nonzero \(L\)-vector stays nonzero. Positive definiteness on the
real space gives torsion exactly when this derivative vanishes.
The height of \(aP\) on this component is \(\iota(a)^2\) times
that of \(P\), for \(a\in L\). Taking the sum of the heights over
all embeddings would lose this identity.

When the contributing rational twist has coefficient rank one,
write \(j(P)\) for the valuation of the coefficient of \(P\) in
the completed free line, using its integral lattice. The maps
identifying the line over \(K\) and over \(\mathbb Q\) cost at
most one in valuation, by their composites. The identical
height on points identified over the algebraic closure can be
used for both twists. Thus for an odd simple-zero twist \(h\) and
nonvanishing partners \(h_*,hk\) we get
\[
 2j(P_{|h|}(h))-2j(P_1(h_*))=v(\mathcal L(hk))+O_{g,h_*}(1). \tag{2}
\]
Indeed the ratio of conductor and discriminant factors is
\(\sqrt{|hk|}/\sqrt{|h_*|}\). The derivative and the regulator
cancel before taking a valuation. In the reverse genus comparison
with \(h_*\) fixed of analytic rank one,
\[
 2j(P_1(h_*))=v(\mathcal L(h))+O_{g,h_*}(1). \tag{3}
\]
For (3) divide by the formula for one fixed nonzero instance on
the same line. This avoids assigning a dyadic valuation to a
transcendental regulator. The variable scalar in each ratio lies
in \(L^\times\) by the common rational line.

### Image and local division

The image on \(T\) is open. Indeed the original representation
has an infinite unipotent inertia subgroup at a Steinberg prime of
\(M\), by local compatibility. There is such a prime since weight
two at level one is empty. A finite-index subgroup of this inertia
survives twisting. A conjugate gives a different fixed line by
irreducibility. In the basis of these two lines the Lie algebra
contains both off-diagonal directions, hence their bracket. The
cyclotomic determinant supplies the fourth dimension. Equivalently
use [Kato (12.8.2)](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=108)
and the determinant. This argument also verifies non-CM by
monodromy.

Choose \(\gamma\) with scalar action \(u\in1+4\mathbb Z_2\),
\(u\ne1\). If \(\tau\) is complex conjugation,
\(\gamma^2\tau\gamma^2\tau^{-1}\) fixes every ring class field
in question and all quadratic characters. Indeed \(\gamma^2\)
is in every quadratic subgroup and conjugation inverts each
ring class group. It acts by \(u^4\), so \(2^b\) kills the
projected torsion in every such field for \(b=v(u^4-1)\).
This is a simultaneous bound even when the ring class number is
unbounded.

**Lemma (Division in the projected derivative).**
The integral
division and finite-to-singular calculation of G (13.15)–(13.20)
works with \(a_\ell(g)\in\mathcal O_{L,\lambda}^{\wedge}\).
One may make a single descent multiplication for the entire
derivative conductor. For each new inert derivative prime the
finite coordinate becomes zero and the singular coordinate is
Frobenius times the preceding finite coordinate, up to orientation,
at any prescribed retained precision.

**Proof.** In the point calculation work in
\(A(\overline{\mathbb Q})\otimes_{\mathcal O_L}\mathcal O_{L,\lambda}^{\wedge}\)
with discrete action. Its \(2^a\)-torsion is \(T/2^aT\), by
flatness, and multiplication by \(2^a\) is onto. Invariants over
any number field \(H\) are
\(A(H)\otimes_{\mathcal O_L}\mathcal O_{L,\lambda}^{\wedge}\).
To see this take a filtered union of finite Galois extensions of
\(H\) and use flatness for the finitely many kernel equations at
each stage. Reduction at a chosen good prime commutes with the
tensor operation. This discrete module permits division points
and reduction in the same calculation. Completing the entire
divisible group by inverse limits of quotients would give zero.

For a finite set \(I\) of derivative primes use the product of
the operators \(D_\ell=\sum_{i=1}^{\ell}i\sigma_\ell^i\), with
\(\sigma_\ell\) a generator of the relative cyclic factor of
order \(\ell+1\). These factors form a direct product by the ring
class exact sequence. The trace and reduction relations are
\(\operatorname{Tr}_\ell Y=a_\ell X,\ \widetilde Y=F_\ell\widetilde X\),
where \(X,Y\) include the other derivatives and \(F_\ell\) denotes
arithmetic Frobenius on the reduction. These are the CM
correspondence relations before projection, followed by the fixed
map. They hold for each translate with the place transported.
Take \(\ell+1,a_\ell\) divisible by \(2^{a+1}\) at \(\lambda\).
The identity
\((\sigma_\ell-1)D_\ell=\ell+1-\operatorname{Tr}_\ell\)
gives invariance of the derivative Kummer class modulo \(2^a\).
Both the obstruction and ambiguity of descent are killed by
\(2^b\) by inflation–restriction. Descend \(2^b\) times the
class, then multiply by \(2^b\) to remove ambiguity. Apply this
once to the whole product group.

For local Kummer descent at \(2N\) the extensions are unramified.
The successive formal kernel quotients are copies of the residue
field, cohomologically trivial by normal bases. Pass to the limit
of finite quotients and use Lang's theorem on connected reduction.
Thus the restriction kernel in local \(H^1(F,A)\) is killed by
the exponent of the geometric component group. Formation of the
Néron model commutes with unramified extension. The finitely many
local types therefore cost one more fixed integer, also after
projection. At other good places away from the conductor and
derivatives the condition is unramified.

Absorb all multipliers into \(X,Y\). For a division point
\(2^a Z=D_\ell Y\) and a descent cocycle \(b'\) agreeing upstairs
with the Kummer cocycle, put
\[
 U=(\sigma_\ell-1)Z-b'(\sigma_\ell),\qquad
 U_0=\frac{\ell+1}{2^a}Y-\frac{a_\ell}{2^a}X .
\]
The crossed identity puts \(U\) in the upper field. Crucially,
\(U_0\) also belongs to its projected point module, even when
\(a_\ell/2^a\notin\mathcal O_L\). Their difference is upper-field
torsion killed by \(2^b\). Reduce and write \(2^a Q=\widetilde X\).
The old finite and new singular coordinates, to precision \(a-b\),
are respectively
\[
 (a_\ell F_\ell-(\ell+1))Q,\qquad
 (a_\ell-(\ell+1)F_\ell)Q .
\]
Indeed inertia fixes reduction and \(F_\ell^2-a_\ell F_\ell+\ell=0\)
on the projected torsion. For a division point of a reduced
point the same polynomial holds on the projected reduction over
\(\overline{\mathbb F}_\ell\), which is a union of torsion groups.
The second coordinate is \(F_\ell-a_\ell\) times the first.
The new finite coordinate vanishes since the derivative reduces
to \(\ell(\ell+1)F_\ell\widetilde X/2\), divisible by \(2^a\)
**over the quadratic residue field**. The additional bit on
\(\ell+1\) is necessary. A change of tame generator introduces
only units. Apply this calculation to every factor before the
finite weighted trace. Restriction, corestriction, reduction and
the map from the finite class group ring to the character ring
commute with projection. There is no division by the group order.
This proves the finite-level assertion with bounds independent
of \(|I|\).

In using the lemma after a transfer the decomposition group acts
on a sum of point classes. The argument in
[Simultaneous localisation](#simultaneous-localisation-before-taking-characters)
below proves the required formula for that sum independently of
the rank argument.

### The forward implication needed here

For \(L(g\otimes\chi_e,1)\ne0\), all the conjugate central values
are nonzero by algebraicity and equivariance (or Kato's period
formula). [Kato, Corollary 14.3](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=120)
applied over \(\mathbb Q\) gives corank zero. For the other direction
of the forward input, the following argument uses only the chosen
place. It is included to avoid imposing an odd auxiliary coefficient
prime on a rank-one theorem.

**Proposition (A nonzero character point).**
In the two configurations
above, if the product has a simple central zero, its two rational
factors have projected Selmer coranks zero and one in the same order as
their analytic orders. The simple-zero factor has coefficient rank one.

**Proof.** Write \(T'=T^{(e)}\) and \(C\) for the action of complex
conjugation on it. The nonzero character point over \(K\) gives a
nonzero class \(P\) in the rational projected Kummer Selmer group
over \(K\). Indeed any nonzero rational point vector over \(L\)
stays nonzero at \(\lambda\). Restriction and the two traces split
this group rationally into the two rational Selmer groups. The
nonvanishing factor has corank zero, so all classes have the same
conjugation sign \(\epsilon\). This group is the compact Selmer
group tensored with \(\mathbb Q_2\). Suppose there is an independent
class \(Q\). Use integral multiples and absorb the fixed derivative
multiplier in \(P\).

Here are details of the two-prime detection argument. On the common
kernel \(H\subset G_K\) of the Tate representation and the fixed
ring class and quadratic data the restrictions of \(P,Q\) are
homomorphisms. Their joint image contains an open lattice in
\(T'\oplus T'\). Indeed restriction is injective rationally by the
central scalar above, and passing to a further finite-index subgroup
preserves the span. A proper stable subspace would give a scalar
linear dependence by absolute irreducibility over \(K\). The image
is compact. On \(H\), evaluation at \((\tau h)^2\) is
\((1+\epsilon C)\) times evaluation at \(h\) on each class.
Choose \(h\) so the first evaluation is nonzero and the second zero.

At arbitrarily large precision \(n\), choose an inert good
\(\ell\) with Frobenius \(\gamma\) agreeing with \(\tau h\) on
the indicated finite data including the class evaluations. Use
precision larger than \(n\) by the fixed descent losses and the
extra bit for the switch. Thus \(P\) localises to a vector \(v\)
of fixed finite valuation on the \(\epsilon\)-line, and \(Q\) has
zero localisation modulo \(2^n\). The one-prime derivative \(P_\ell\)
has singular value \(s\) equal to a unit times \(Cv\). In this
calculation the untwisted and twisted Frobenius differ by a sign.
Use a tame inertia generator \(i\) at that place, so \(P_\ell(i)=s\).

Choose \(h'\in H\) giving a fixed nonzero evaluation for
\((1+\epsilon C)Q(h')\). Put \(w=\gamma h'\). Take \(g_0\in G_K\) with image \(B\)
such that \(Bs\) has nonzero projection to the opposite eigenline.
One fixed \(B\) suffices up to units, by openness. Set
\(i'=g_0 i g_0^{-1}\). The two candidate Frobenius elements for a
second inert prime are \(w,wi'\). On their squares the evaluations
of \(Q\) agree and give the prescribed nonzero vector on the
\(\epsilon\)-line, since \(Q\) is unramified at \(\ell\).

For the cocycle \(z=P_\ell\) on \(G_K\), the difference on these
squares is, modulo the retained precision,
\[
 z(wi'w^{-1})+z(i')
       = C B C^{-1}\ell s+Bs=(1-\epsilon C)Bs .
\]
Indeed \(w^2\) is Tate-trivial at this precision.
Conjugating an inertia element in the Tate kernel by an element
of \(G_K\) transports its value by that element's matrix. Thus
\(h'\) disappears and \(\gamma i\gamma^{-1}\) has value
\(\ell s\) by the tame relation. Conjugating \(i\) by \(g_0\)
is essential. Using \(i\) itself gives zero. The opposite projection
now has valuation bounded independently of \(n\), including the
factor two from the projector.

Realise either candidate by a second prime \(m\) by Chebotarev,
including the finite cocycle data of \(P_\ell\) and their conjugates.
These choices can be made after \(\ell\). The singular value at
\(m\) of the two-prime derivative is the finite value of \(P_\ell\)
transported by Frobenius up to a unit. For at least one choice its
determinant against the localisation of \(Q\) is nonzero modulo
\(2^n\) for large \(n\). This contradicts global reciprocity for
\(Q\) and that derivative. At \(\ell\) the first class is zero,
at \(m\) finite against singular gives precisely that determinant
up to a unit, and elsewhere the local conditions annihilate one
another. At any fixed relaxed prime dividing \(c\), multiply the
derivatives first by a bounded power of two if needed. Rational
local cohomology there vanishes by inertia \(-1\), so finite
\(H^1\) has bounded exponent by the integral coefficient sequence.
This multiplier is fixed before \(n\) grows. In forming both
derivatives one can start \(\ell\) at arbitrarily higher precision,
then specify \(m\) to that precision and reduce both comparisons
to \(n\). Hence the rational group over \(K\) has dimension one.
The point already accounts for this dimension. This proves the
assertion.

In particular, once a simple zero of an individual twist is known,
one can pair it with a nonvanishing twist of the opposite infinity
sign and matching unit classes at the bad primes. For a fixed
initial \(g\) use the parameter \(1\) and an imaginary discriminant
split at \(2N\). The projected primary group is then finite. No
full-Sha assertion at the other places is needed.

## A precise reduction of the converse

The following three estimates specify the proposed extension of G.
We record the exact scope needed so the geometric and Iwasawa
questions can be checked separately. For a fixed \(g\), put
\[
 \Lambda=\mathbb Z_2[[t]],\quad O=\widehat{\Lambda_{(2)}},
 \quad G_b=(\mathbb Z/2)^b .
\]
A cube consists of \(h_x=\prod_q(q^*)^{l_q(x)}\) with distinct
good odd primes, \(q^*=(-1/q)q\), linear activation forms on
\(\mathbb F_2^b\) and the local classes of 1 at \(2N\infty\).
In particular \(h_0=1\).

* **Genus estimate.** For a fixed partner \(h_*\) and simple
  product in genus data,
  \(2j(P_1(h_*))\ge 2w(h)+s(h)-O_{g,h_*}(1)\), omitting fields
  meeting the residual field. The implied constant must be
  independent of the number of primes in \(h\).
* **Cyclotomic determinant.** Suppose \(c(1)=0\), all nonzero
  vertices have nonzero central value and \(v(q^2-1)\) is bounded
  for the added primes. There are \(u_x\in\Lambda[1/2]\), with
  \(u_0(0)=0\) if the base central value vanishes, and
  \[
       v(u_x(0))\le v(\mathcal L(h_x))-2w(h_x)-s(h_x)+O(1)
                  \qquad(x\ne0).
  \]
* **Heegner determinant.** In ring data fix \(k\) within each
  cube, allowing it to vary between cubes. Assume bounded
  \(\omega(k)\), projected base Selmer corank one over \(K\)
  with bounded finite quotient, and each new prime split in \(K\)
  or of type \(t_q=0\). Suppose every nonzero vertex has simple
  product. There are \(u_x\in\Lambda[1/2]\), with \(u_0(0)=0\)
  if the base derivative vanishes, and
  \[
      v(u_x(0))\le 2j(P_{|h_x|}(h_x))-4w(h_x)-s(h_x)-s(kh_x)+O(1)
                  \qquad(x\ne0).
  \]

In both determinant estimates require \(F,D'\in O[G_b]\) with
\(D'_x=F_x u_x\) at each sign character, \(F_0\in\Lambda\),
\(v(F_0(0))\) bounded above, and all \(F_x\bmod 2^m\) supported
in Laurent degrees at least \(-L(m)\). These bounds and all
errors must be independent of \(b\) and the added support.
No Laurent bound on \(D'\) is needed.

**Theorem (Dyadic converse under the three estimates).**
For the
specified initial twist, assume the genus estimate and the
determinant estimate of its sign. Then
\[
 c(1)\in\{0,1\}\quad\Longrightarrow\quad
 \operatorname{ord}_{s=1}L(g,s)=r(1)=c(1).
\]
In either case \(\Sha(A/\mathbb Q)[\lambda^\infty]\) is finite.

**Proof.** The proof uses G, §§4–5 and 8–11, at the level of its
coefficient and matrix arguments. We give the changes of inputs,
since neither of the two coefficient systems comes from the
\(L\)-function of the entire variety.

1. **Auxiliary twists.** Only finitely many fixed-filter witnesses
   are needed. G, Lemma 10.1 and (10.2)–(10.13), apply to the real
   coefficients of a weight-two newform. The inputs are Deligne's
   bound, the quadratic large sieve, the primitive twist functional
   equation, the symmetric-square factorisation and convexity for
   character twists. None requires rational coefficients. For the
   even witness use the same moment with Mellin denominator \(z\)
   in place of \(z^2\). The weight is now bounded at zero, the
   large-square and nonzero-frequency estimates on shifted lines
   are unchanged up to polynomial vertical factors absorbed by the
   Gaussian, and the residue in (10.9) is \(2XM(0)/H>0\). In the
   odd case the residue has the extra \(\log X\). Taking the
   modulus divisible by \(8N\) and all exclusions gives the
   required witnesses. The subsequent bounded-support companion
   is supplied by the matrix argument in §9, independently of
   these initial witnesses. The five-prime nonvanishing theorem
   for the reducible branch is unnecessary.

2. **Even coefficients.** Use the packet of G, Proposition 4.1.
   In its coefficient conjugation argument restrict to
   \(\operatorname{Gal}(\overline{\mathbb Q}/L)\).
   If a conjugation acts on the auxiliary characters by an odd
   power \(a\), twisting by \(\eta^{(a-1)/2}\) gives the same
   good system as conjugation, because it fixes \(a_q(g)\).
   Waldspurger's identity for the squares of the two coefficient
   functionals on the common space implies proportionality by
   factoring a difference of squares. Hence for a ratio \(\xi\)
   at indices \(D,D_0\) in the filter, \(\xi/\zeta\in L\) with
   \(\zeta^2=\eta(D/D_0)\), choosing \(\zeta\) in the character
   image by the local squareclass condition. Its valuation is an
   integer and its leading unit reduces to 1 as needed
   here. This uses \(L_\lambda=\mathbb Q_2\), more than residue
   degree one. The valuation comparison G (4.2) is unchanged.
   With a fixed rank-one partner, (3) and the genus estimate give
   \(v(a(D))\ge w(h)+s(h)/2-O(1)\).

3. **Odd coefficients.** Use the supersingular pairs on
   \(X_0(N)\) and the fixed map to \(A\). At the detecting prime
   \(\ell\) of G (4.7) use
   \[
   A(\mathbb F_{\ell^2})\to
       H^1(\mathbb F_{\ell^2},T/2^m)
       \simeq T/2^m\xrightarrow{b}\mathbb Z/2^m
   \]
   by projected Kummer, evaluation at Frobenius squared and
   a nonzero row \(bC=\sigma b\), now with \(C\) untwisted.
   The middle identification uses \(F_\ell\equiv C\bmod 2^m\).
   The fixed witness point has open Kummer translation image on
   the Tate kernel by the central scalar, Kummer injectivity on
   the free line and irreducibility. Varying the lift of complex
   conjugation changes the evaluated row by \(b(1+\sigma C)=2b\)
   on this open lattice. This gives bounded detection at increasing
   precisions. Hecke correspondences act on these values by the
   image of \(a_q(g)\bmod 2^m\). Lift the finitely many Brandt
   values to ordinary integers before forming the theta series.
   The Schwartz weights, oriented embedding count and stabilisers
   in G (4.10)–(4.11) belong to the modular curve. Their weighted
   sum is linear in those values, so the same comparison holds
   after projection. Bounded-degree torsion is uniformly killed by
   reduction at two fixed good primes of different characteristics.
   Zero derivative therefore gives zero at the retained precision.
   A visible value bounds the projected index from above. Its lower
   bound is \(w(h)+s(h)/2-O(1)\) up to the precision cutoff by
   the genus estimate.

4. **From coefficients to cubes.** In both cases the recurrence
   G (4.1) uses \(a_q(g)\in\mathbb Z_2\), exactly for the even
   source and up to the retained precision for the odd source.
   At split primes \(a_q\equiv q+1\bmod4\) by the determinant of
   \(1-F_q\), and at all primes its parity is the trace on \(V\).
   These are the coefficient inputs to the irreducible part of
   G, Theorem 5.10. The extra condition on half a point count
   in §5.4 belongs only to the rational two-torsion branch. At
   finite precision each scale and division has to be fixed before
   choosing a sufficiently advanced stage, as in G, Lemmas 4.3
   and 5.1. In particular one cannot stabilise infinitely many
   coefficient comparisons at a single stage.

   An index attaining the minimum normalised valuation has bounded
   \(s(h)\) and the required analytic order. Its binary Selmer
   dimension is at most \(c(h)+s(h)\), since \(V\) has no global
   invariants. The classes in G (8.1) are corestrictions from
   subfields of \(\mathbb Q(V)\). The projected local lemma above
   gives exactly (8.2) and the determinant pairing gives (8.3).
   Generator choices at the fixed support impose bounded
   codimension. The off-diagonal Chebotarev argument in Lemma 8.1
   uses \(T/4\) as fixed data and the action of \(S_3\) on
   \(V\), so the same finite prescriptions are available.
   Thus the number of singular blocks in a minimum evaluation is
   bounded. This is the Selmer input to G, Lemmas 9.2–9.4 and
   Proposition 9.5. Their three-state relations, ordered finite
   profiles and determinant repair operate on these binary tables.

5. **The missing vertex.** If the base itself attains the minimum,
   the conclusion follows. Otherwise in even sign the preceding
   construction gives arbitrarily large cubes with bounded
   \(v(q^2-1)\) and \(v(\mathcal L(h_x))\le 2w(h_x)+O(1)\)
   off zero. In odd sign Proposition 9.5 gives a common \(k\)
   of bounded support, with \(s(k)\) bounded and central value
   nonzero. Its two unit tests give
   \(j(P_1(h_*))\le w(h_x)+O(1)\) and
   \(v(\mathcal L(kh_x))\le2w(kh_x)+O(1)\).
   Formula (2) bounds twice the ring index by \(4w(h_x)+O(1)\).
   The base corank over \(K\) is one by restriction and trace.
   The finite quotient is bounded by (1) with \(e=1\).
   Crucially this uses the finite quotient even if the base
   rational point has yet to be found.

   In both cases the nonzero vertices have \(v(u_x(0))\le B\)
   uniformly. If \(u_0(0)=0\), take \(m>B+2\sup v(F_0(0))\)
   sufficiently large. G, Lemma 11.5 finds a nonzero \(x\) with
   \(u_x(0)\equiv u_0(0)\) to valuation at least
   \(m-2v(F_0(0))\), a contradiction. Indeed the binary digits
   of the negative through constant coefficients of \(F_x\) and
   the constant coefficient of \(D'_x\) impose bounded total
   Boolean degree, independent of \(b\). In the odd case the
   companion central value is nonzero, so nonvanishing of the
   product derivative gives a simple zero of \(g\).
   The forward result above and Kummer finish the proof.

## Checking the interpolation estimates

The cyclotomic argument has a short one-place version. In the
Heegner argument one must in addition check the passage from
finite switching diagrams to a height-one determinant. We describe
the proposed application precisely, to separate an estimate for a
single character from the required uniform assertion.

### Cyclotomic comparison

Use the positive cone G (12.1) for the lattice \(T\) over
\(\Lambda[G_b]\) with inverse cyclotomic and universal quadratic
action. Ordinary real cochains are essential here. The invariant
line at infinity gives an extra generator \(a\) in degree one.
The fixed sign makes this the same lattice in every constituent.
G, Lemma 12.1, uses bounded residual cohomology after taking this
cone and lifting unit differentials, valid for this finite free
rank-two system.

Use the zeta lattice of **one** \(g\) for the entire cube.
[Kato, §§8.9–8.12 and Theorems 6.6 and 9.7](https://www.numdam.org/article/AST_2004__295__117_0.pdf)
are formulated for modular forms. Use weight two and \(r=r'=1\).
Project the fixed modular cohomology lattice into \(T[1/2]\)
and clear its index once. Push the smoothed class through the
integral group-ring map (12.2). The projection commutes with
norms and twists, without character averages. The chosen symbol
has fixed nonzero image in the required sign line over \(L\).
The auxiliary integers in (12.3) can be taken trivial on tame
data and with fixed finite valuations of their differences from
1, at least two. Unsmoothing costs a fixed valuation at the
centre and is a unit operation over \(O[G_b]\).
Thus the class \(z\) has bounded denominator there and its central
dual exponential has valuation
\[
 v(\mathcal L(h_x))+
 \sum_{q\ \mathrm{added},\,q\nmid h_x}
              v(q+1-\chi_{h_x}(q)a_q(g))+O_g(1).
\]
Zero value means zero dual exponential. The Gauss sums at the
moving odd primes are units. In this formula the de Rham line
and period comparison use the fixed newform. In particular there
is no product of Manin indices of the twists.

Here is the distinction between the two denominator checks in
G, Lemma 12.2. At height one **away from two** compare to Kato's
rational line separately at each twist. The period ratio is a
scalar there. Coprime Gauss sums, the omitted Euler factors and
the cyclotomic specialisations in G §12.3 identify the two
rational lines with their Euler corrections. Equality of the
scalar functions after these corrections follows by clearing
denominators and using infinitely many nonvanishing cyclotomic
twists, as in Kato §13.5. Weierstrass preparation applies to the
cleared integral series. The rational divisibility is Kato
12.5(3), with its local \(H^2\) correction, for which there are
only finitely many local representations at two. Its characteristic
factor can be cleared with nonzero constant term because rational
local \(H^2\) at the centre vanishes by duality. At a fixed bad
prime the block is formed with \(H^1(I_q,T[1/2])\) as in G (12.5).
At good unused primes the singular determinant is
\(1-(a_q/q)Z+Z^2/q\), exactly the omitted factor, and at
ramified good primes rational inertia cohomology vanishes.
The inverse-variable correction (12.9) works since the two
polynomials agree modulo two after reversal. These comparisons
use neither the integral assertion 12.5(4) nor a bound for ratios
of periods of different newforms. **At two** keep the original
integral smoothed class. Substituting separately normalised
primitive classes would lose the common denominator.

Take the inverse determinant coordinate of \(a\wedge 2z\), with
\(2z\) lifted to the positive cone. G (12.8)–(12.10) give
\(u_x\in\Lambda[1/2]\). In the central fibre the quotient by local
Kummer at two is a free lattice of rank one. Its dual exponential
maps it to a lattice in the de Rham line by the rational
Bloch–Kato isomorphism. The relative index is bounded since
there are only finitely many local twists with their fixed
differential lines. This replaces the minimal elliptic differential
in §12.4. Projected Poitou–Tate gives (12.12) with discrete
length \(s(h_x)\). Indeed the index of the free global image
in that local quotient subtracts once from both the valuation
of the cycle and the length of \(H^2\). The real correction is
bounded. The unused-prime lengths cancel the Euler terms above,
and each active prime subtracts \(t_q\). The rational special
fibre has only the two degree-one directions since \(c(h_x)=0\).
Thus the wedge specialises to zero at a zero value, and otherwise
has the asserted central valuation up to bounded error.

At augmentation the old positive complex is fixed. Each added
singular block has residual determinant \(1+\bar a_q Z+Z^2\)
with \(Z=(1+t)^{\alpha_q}\) from cyclotomic Frobenius. The
condition on \(v(q^2-1)\) bounds its \(t\)-order. The common
elimination argument below applies with the two degree-one
cycles. This verifies the cyclotomic estimate using the
fixed-form construction in §§12.1–12.4 and 12.6. Section 12.5
is unused.

### Heegner comparison and the uniformity issue

For each primitive character datum use the auxiliary split prime
and anticyclotomic character of G, Proposition 13.3. The radical
equations in the ring class group are independent of the target
variety. Over \(K(\mu_{2^\infty})\) the image contains an open
subgroup of \(\mathrm{SL}_2(\mathbb Z_2)\) uniform in \(K\).
Indeed the index drops by at most two, so all squares of a fixed
principal subgroup remain. Its commutators contain a fixed open
subgroup and fix the abelian radical extension. On its finitely
many determinant-one cosets choose traces different from \(2,-2\).
This gives a uniform bound on the two trace differences. It
allows the moving character to be trivial at \(2N\) and to
have odd Frobenius exponents at the selected split primes.

Take the finite targets of G (13.1), with the projected Kummer
condition at \(2N\), full condition at the moving and active
primes and unramified conditions elsewhere. At the moving
prime the limiting inertia parameter is \(1+t\). The local
acyclicity checks in Lemma 13.4 use only this scalar, the two
bounded trace differences and that an order-three residual
Frobenius and its square have no fixed vector. In particular
the extra nonsplit primes with \(t_q=0\) cause no residual pole.
At each finite stage transfer the projected CM Kummer cocycle,
using the character sum before contracting to the target complex.
In augmentation the norm factor in (13.5) is \(a_r-2\chi_e(r)\)
at the moving prime \(r\), of bounded valuation. The same choice
of \(r\) works for all sign characters. The residual cochain sizes
for a fixed support are bounded by Kummer theory over \(K(V)\).

For a simple product the rational central fibre thus has one
line in each of degrees one and two, and the degree-one class
specialises nontrivially. Its paired functional uses the
determinant on \(T\). The generic dimensions cannot exceed the
special dimensions, and \(H^0=0\) on the special fibre excludes
parameter torsion in degree one at the centre. This is the rank
check preceding G, Definition 13.5. If only base corank one
is known, the same upper bound suffices, with a zero coordinate
allowed. With the convention of that definition the determinant
valuation at a simple product is
\[
  2j(P_c(e))-s_K(e)-\sum_{q\mid c}\sum_{v\mid q}t_v+O_g(1). \tag{4}
\]
The two copies of \(j\) use the point and its dual functional.
At an active prime all integral \(H^1\) is Kummer by the local
lemma and rational vanishing. Relaxation adds \(H^2\) of
length \(t_v\). Duality on the old integral complex and the
coefficient sequence as in (1) give the remaining torsion
length \(s_K(e)\). The moving-prime errors are bounded by the
trace differences. Formula (1) gives exactly the two required
normalisations, with bounded \(\omega(k)\) needed only in ring
data.

The crucial test is the following **primitive determinant
assertion**. For the finite-stage target diagrams just described,
the coordinate of G, Definition 13.5, has no negative divisor
away from \((2)\). In genus data disjoint from the residual field,
its \((2)\)-valuation is bounded below uniformly, independently
of \(k\). Here and below a zero coordinate is allowed.

We adapt the argument of G, Lemma 13.14. The two lemmas below
address determinant compatibility and simultaneous localisation.

* At an inner height-one test the retained cochain evaluations
  have to inject \(H^1\) into crossed homomorphisms modulo
  coboundaries. Lemma 13.7 selects a finite detecting list on
  residual cochains and cancels the low degrees in the cone.
  The degree-zero and degree-one conditions it needs follow
  from the first lemma above. The exact-kernel argument uses
  the common scalar in characteristic zero and moving inertia
  \(1+t\) in characteristic two. Over the residual test the
  restriction of \(V\) remains absolutely irreducible since
  \(K\) is disjoint from the residual field. Over rational
  tests openness gives absolute irreducibility over \(K\).
* In a split local model at an inert derivative prime the two
  pure planes have zero self-pairings. At finite precision impose
  \(\ell^2\equiv1\bmod 2^{a+1}\) and trivial Frobenius square
  on the retained coefficients. Then \(-1\) is a \(2^a\)-th
  power locally and \((x,x)=(x,-1)\) kills the scalar squares.
  The cross term is the perfect determinant pairing transported
  by conjugation. The projected derivative calculation above
  gives the two coordinates of G (13.14).
* Given compatible switching diagrams, the determinant comparison
  of Lemma 13.13 uses only the strict and relaxed dual triangles.
  If the original and new class have nonzero localisations \(v\)
  and \(Cv\), the maps to the two dual lines have the same
  determinant factor by the transported alternating form. Thus
  the valuation is unchanged, with no primitivity assumption.
  At a test where the auxiliary character differs from its
  inverse, the induced representation is absolutely irreducible
  by the two inertia scalars. Two independent classes give
  independent localisations for some common kernel element.
  Indeed their joint evaluations span both copies and a quadratic
  determinant vanishing on an additive group vanishes on its
  linear span by polarisation. Include the primitive generic
  direction in this choice. The switch drops the test dimension
  by two. At a self-inverse test in characteristic zero one
  separates the two conjugation eigenspaces. If just one sign
  occurs with dimension greater than one, a rank-one switch
  leaves a nonzero strict kernel and introduces the opposite
  sign, allowing the next rank-two drop. These are the two
  alternatives in G, pp. 115–116.
* At test dimension one the minimal complex has a single free
  summand in degrees one and two with zero differential. The
  integral cycle and paired functional there cost only the
  initial multipliers. Reversing the switches gives the proposed
  assertion.

### The determinant comparison without compatible bases

**Lemma (Integral switch by lattice indices).**
Work over the DVR \(R\) of a height-one test with uniformiser
\(\pi\). Use a strict, a relaxed and two plane Selmer conditions
as in G (13.11)–(13.13), with complementary planes \(F,S\)
of rank two and perfect cross pairing. Suppose strict and relaxed
are dual, with connecting map adjoint to restriction, and each
plane problem is self-dual. Assume the four perfect complexes have
amplitude \([1,2]\) over \(R\). Suppose the finite problem has
generic rank one with nonzero class \(P\) localising nontrivially,
and a class \(P'\) on the other problem has singular localisation
of the same content. Here content is the largest power of \(\pi\)
dividing a vector, recorded as an exponent. Then the other problem
has generic rank one and
\[
  2v_{H^1_F}(P)-\ell H^2_{F,\mathrm{tors}}
       = 2v_{H^1_S}(P')-\ell H^2_{S,\mathrm{tors}}. \tag{5}
\]
Each side is the valuation of its own determinant coordinate
using **any** perfect integral self-duality of that plane problem.

**Proof.** The strict \(H^1\) vanishes by the first localisation
and torsion-freeness. The relaxed image is a two-dimensional
self-annihilator over the fraction field, hence meets each plane
in a line. Write \(a,b\) for generators of the two \(H^1\)'s.
They are primitive in the relaxed lattice \(J=H^1_{\rm rel}\)
since the respective quotients inject into free planes. Put
\[
 i=\ell(J/(Ra+Rb)),\qquad
 A_0=v_F(\mathrm{loc}\,a),\qquad B_0=v_S(\mathrm{loc}\,b),
 \qquad t=\ell H^2_{\rm str, tors}.
\]
In the exact sequence
\[
 0\to Ra\to F\to H^2_{\rm str}\to H^2_F\to0
\]
the image in \(H^2_{\rm str}\) has torsion of length \(A_0\),
since it is \(F/R\,\mathrm{loc}(a)\). Its projection to the
free quotient \(J^\vee\) has content \(B_0-i\). Indeed restriction
of \(J/Ra\) to \(S\) has image generated, up to a unit, by
\(\pi^{-i}\mathrm{loc}(b)\). Apply the perfect cross pairing.
Quotienting therefore gives
\[
  \ell H^2_{F,\mathrm{tors}}=t-A_0+B_0-i,\qquad
  \ell H^2_{S,\mathrm{tors}}=t-B_0+A_0-i.
\]
Both sides of (5) equal twice the common local content minus
\(t+A_0+B_0-i\). Finally any integral perfect duality identifies
the free \(H^2\) quotient with the dual of the free rank-one
\(H^1\). Elementary divisors of the differential give the negative
torsion length in the inverse determinant. This proves the last
assertion without comparing two trivialisations.

### Extending a finite sequence of switches

For the application of (5), the only compatibility
required between consecutive stages is the identification of the
**old integral complex with its old class**. A new perfect duality
on that complex does not change (5). Here are the details of the
reduction to finite diagrams.

1. Work with the ordinary target cochains of G §§13.2–13.3 at
   the finite rings \(A_i=\Lambda/(2^i,t^i)\), or a cofinal
   sequence of precision quotients. Keep the same inner ultrafilter
   and contractions at the old vertices. For a fresh prime the
   unramified local condition is inflation from the residue field.
   The comparison from omitting the prime to including it with
   this condition is a quasi-isomorphism by the localisation
   triangle. The finite plane in the split model is precisely
   that unramified condition. It preserves the old transferred
   Kummer class, since the transfer uses the old conductor.
   Representatives differing by a coboundary can be compared
   by a degree-zero witness. This also applies after projection
   by the integral idempotent.
2. At the new prime use one local cochain model and take the
   four inverse images of \(0,F,S,F\oplus S\) in degree one,
   retaining invariants in degree zero. Form the pullbacks as
   cones with the same global complex. Their quotient triangles
   have terms \(F[-1]\) and \(S[-1]\). The connecting map in
   the strict triangle is the inclusion of the local summand of
   the cone. Pairing it against a relaxed cycle is cup product
   with the restriction of that cycle, by the cone pairing.
   Thus the adjoint used in (5) is precisely local duality. Use
   [Nekovář, §§6.2.5–6 and Theorem 6.3.4](https://www.numdam.org/item/AST_2006__310__R1_0/)
   over the imaginary field. The finite coefficient rings are
   Frobenius rings, with duality given by extracting the top
   coefficient and the coefficient of the group identity. The
   inverse character identifies with conjugate transport. At
   finite stages duality pairs full with strict at the *other*
   relaxed primes. Only after passing to the height-one test
   can one identify these by the natural map. Its cone is a sum
   of acyclic local complexes there by G, Lemma 13.4. No inverse
   over the finite group ring at those primes is assumed.
3. For each fixed finite extension of this diagram, residual
   dimensions are bounded in \(i\) by the Kummer bound above.
   Contract the new targets, transporting the finite comparison
   maps and homotopies by G, Lemma 13.1. In particular retain the
   comparison with the old model and its homotopy inverse, the
   new duality maps and their inverses, the triangle maps, the
   adjoint identity and the two class representatives. Maps in
   the derived category between bounded free complexes admit
   chain representatives and equality there admits a homotopy.
   For an old representative \(x\) the contraction identity
   \(x-\iota p x=dH x\) for cycles supplies the correction to
   the original representative. Only finitely many matrices of
   bounded size are introduced per step. Reduction to a slower
   cofinal precision preserves old limits, and the same polynomial
   identities therefore hold on the limits. In particular the
   included unramified complex is still equivalent to the old one.
   There is no requirement of a *simultaneous* rank bound for
   all numbers of switches, or of contractions of the growing
   ring class field cochains.
4. At a height-one test \(H^0\) vanishes on the residue field
   by G, Lemma 13.4, and \(H^3\) vanishes by duality. This applies
   also to strict and relaxed since both retain local invariants.
   Cancelling unit blocks gives exactly the amplitude required
   by (5). Apply (5) to the projected coordinates of the division
   lemma. The derivative for the next step is always formed from
   the full product with the **same** multiplier. Its comparison
   with the preceding class needs only the local coordinate
   identity, never division of a derivative class in global
   cohomology. Induction therefore compares the original
   valuation with the final valuation even if the perfect
   duality on a reused plane has changed.

There is a useful precision distinction. A prime chosen by
Chebotarev to test two old classes involves the reductions of
their old evaluations. For the new derivative choose its
Frobenius congruence beyond that precision by the fixed loss
in the division lemma. For later derivatives reduce all old
data to a slower cofinal sequence if necessary. At any finite
stage of the induction one may keep an increasing reserve of
precision, for instance retain half the preceding precision
rounded down. No limiting class is divided by a new scalar.

### Simultaneous localisation before taking characters

There is a useful way to check the required finite diagram at **all**
the derivative primes, including earlier choices. It uses complete
splitting in a field that need not have odd class number.

**Lemma (Weighted derivative coordinates).**
Let \(H=H_d\) be the ring class field before adjoining the
derivative primes, with \(d\) including the moving conductor.
Let \(I\) be any finite set of inert derivative primes outside
\(2Nd\operatorname{disc} K\). Give the transfer from \(H\) a
character of \(\Delta=\operatorname{Gal}(H/K)\) with values in
the units of any finite coefficient algebra at the retained
precision, including the universal quadratic group algebra.
For each \(\ell\in I\) in its previously chosen splitting, the
transferred full derivative has finite coordinate zero and singular
coordinate \(F_\ell\) times the transferred finite coordinate
with \(\ell\) omitted, up to a common orientation unit. One
precision loss as in the division lemma suffices.

**Proof.** The unique prime of \(K\) above \(\ell\) is
\((\ell)\), principal with rational generator prime to \(d\).
Its ring class Artin symbol is trivial. Thus its whole
decomposition group lies in \(G_H\). On adjoining the derivative
conductors, inertia at \(\ell\) maps onto just its own cyclic
factor. Fix a tame element \(i_\ell\) mapping to the chosen
generator of that factor, and take as unramified lift the square
of a rational Frobenius lift \(\gamma_\ell\). This square fixes
every upper ring class field by generalised dihedrality. Both
choices persist under adjoining any other derivative primes.

Write \(b_I\) for the descended cocycle on \(G_H\) before
transfer. For \(u\) in the selected decomposition group the
transferred cocycle is the sum
\[
 \sum_{\delta\in\Delta}\theta(\delta)
   \widetilde\delta\,b_I(\widetilde\delta^{-1}u\widetilde\delta)
\]
with a consistent choice of inverse-character convention. There
is no permutation of the cosets by \(u\). Choose the same lifts
for \(I\) and \(I-\{\ell\}\). A coboundary makes no contribution
at \(i_\ell,\gamma_\ell^2\) at the working precision, by
triviality of inertia and of the Frobenius square there.

Compute each translated cocycle at the **original chosen place**.
The translated class descends the derivative of the translated
point. Indeed the ring class extension over \(K\) is abelian,
so the lifts commute on points with every derivative operator.
The trace relation is preserved, and the same reduction relation
holds at this place for every translate. To see the latter,
the cyclic degree-\(\ell\) isogeny from the lower CM pair to the
higher one persists after translation. Its reduction has
supersingular source at this inert prime, hence is inseparable
of degree \(\ell\) and is relative Frobenius up to isomorphism.
The prime-to-\(\ell\) level structure is carried along with it.
This proves the assertion on the coarse modular curve and after
the fixed pointed map. Thus the same \(F_\ell\) acts for every
summand. There is no need to identify the actions of two
independently chosen Frobenius lifts by conjugating a row on
\(T\).

Apply the projected division lemma to the translated upper and
lower points, taking the other derivatives first. Any ambiguity
in the descent is killed by the original torsion bound, also for
the translated lower class. The finite value of that lower class
is computed upstairs because \(\gamma_\ell^2\) fixes its field.
Consequently the finite and singular equalities hold termwise,
with one tame generator and one orientation. Multiply by
\(\theta(\delta)\) and sum. There is no new precision loss and
no test for equality by character evaluation. The same calculation
applies at every earlier prime with the enlarged product of other
derivatives. This proves the claimed finite identities.

In the split Fox model these two coordinates determine the local
cohomology class. Membership in the indicated local subcomplex
therefore supplies local lifts and boundary witnesses. The map
from the cone in degree one to global cohomology is injective
because the local degree-zero maps are surjective. Thus keeping
these witnesses in the bounded diagrams does not require making
a second global choice of class.

### Scope of the transfer argument

This supplies the arithmetic comparison in the preceding induction.
For the primitive determinant assertion the remaining inputs from
G are the finite-model and evaluation arguments of Lemmas 11.6,
13.1 and 13.7–13.10 and the height-one rank reduction of Lemma
13.14. In using the last argument one must select a nonzero
residual vector of the **saturated** generic line at each step.
It exists since the test complexes have amplitude \([1,2]\).
Nonzero localisation of this vector implies nonzero generic
localisation of the arithmetic class even if that class reduces
to zero. When the test image in the finite plane has rank two,
self-annihilation forces the relaxed image to equal that plane.
The switch then leaves precisely the strict kernel, of codimension
two. In the one-sign alternative each sign pairs with itself on a
symmetric hyperbolic plane in characteristic zero. The only
isotropic lines are the finite and singular axes. The sign missing
in the original Selmer group must occupy the singular axis, so
the next switch can use both signs. The process terminates since
at most two switches suffice per drop and generic rank one
persists by the two nonzero independent plane images. This
explains where (5) enters the proof of the primitive assertion.
No outer-limit assertion of G, Lemma 13.20, is required.

### Removing unused primes and clearing denominators

Assume the primitive assertion. In genus data normality gives
\(2^C u\in\Lambda\) with \(C\) uniform. Evaluating at zero and
using (4) and (1) proves the genus estimate. In ring data
\(u\in\Lambda[1/2]\) suffices. If the base derivative vanishes,
the projected point is torsion. Either the generic coordinate
vanishes or the rational rank stays one and its specialisation
is zero.

Use the universal trace with every new prime included before
sign evaluation. For each unused prime the extra norm factor
\(e_q\) is \(a_q\) at inert primes and \(a_q-z-z^{-1}\) at split
primes with scalar Frobenius \(z\). Write \(l_q\) for the product
of the singular Euler determinants above \(q\). In \(O[G_b]\)
both are units. At inert primes this follows from \(t_q=0\),
at split primes from the odd exponent. Modulo two
\[
 (1+a_qz+z^2)(1+a_qz^{-1}+z^{-2})=(a_q+z+z^{-1})^2.
\]
At inert primes use Frobenius squared. Thus \(l_q/e_q^2\equiv1\)
modulo two in the group ring itself and
\(1+(1+g_q)(l_q/e_q^2-1)/2\) corrects exactly the unused
characters, with \(g_q\) the inertia bit. This accounts for both
the point and the functional. It is the integral correction of
G, Lemma 13.21.

For both determinants apply G, Lemmas 11.2–11.3. After augmentation
the new singular blocks are a direct sum appended to the old
complex. Lifting bases and cancelling unit disks gives the same
grading over \(\Lambda[G_b]\). Over \(O[G_b]\) the new diagonal
block is invertible. Its augmentation inverse has uniformly
bounded Laurent poles modulo \(2^m\) by the residual determinant
bounds and a geometric expansion. At a sign evaluation the
perturbation of the augmented block is divisible by two, hence
the new inverse costs at most \(m\) such factors at precision
\(m\), independent of the number of blocks. The determinant
of the eliminated block enters only the numerator.

For the Heegner case the paired functional is integral over
\(O[G_b]\) up to a bounded multiplier. At the new and moving
primes the full complexes are contractible there, so a strict
lift exists. In the application \(h_0=1\) there are no old
active primes. The old size is bounded by the fixed-field
Schreier estimate in Lemma 13.15, since \(K(V)\) is at most
quadratic over the fixed residual field with bounded ramification
count. The specialised torsion is bounded by the base finite
quotient and the moving-prime bound. In the cyclotomic case the
old data are fixed. In either case clearing the bounded matrix
pivots as in Lemma 11.3 gives exactly \(F,D'\) above. This step
does not require uniformly bounded poles of the individual
classes or of the unused-prime corrections.

## Several forms on a common twist

**Corollary (A joint sign transform).**
Fix \(m\) forms in the setting of P11.1 with the above converse
available on their twists. For the common fundamental discriminant
\(d\), outside a set of density zero the analytic orders and
coefficient ranks coincide and belong to \(\{0,1\}^m\). For
\(a\in\{0,1\}^m\) the density of this vector is
\[
 2^{-m}\!\sum_{\substack{J\subseteq\{1,\ldots,m\}\\ |J|\ {\rm even}}}
 (-1)^{\sum_{j\in J}a_j}
 \prod_{\ell\mid\prod M_i}
 \frac{1+\ell\,{\bf1}_{\,|J_\ell|\ \mathrm{even}}
                          \prod_{j\in J_\ell}W_{\ell,j}}{\ell+1},
 \qquad J_\ell=\{j\in J:\ell\mid M_j\}.                 \tag{6}
\]
Without any converse this is the joint law of the Selmer coranks.
Congruence is allowed and no independence of the Selmer groups
is required. Each marginal gives mass one half to each order.
The mean **coefficient rank** tends to one half under the converse.
For the separate analytic estimate that gives all fixed moments see
[the rank tail argument](HECKE_BSD.md#controlling-rare-large-orders).

**Proof.** By P11.1 the union of the exceptions for the fixed list
has density zero. On the complement put \(w_j=(-1)^{a_j}\).
In the product of the signs over \(J\), the common archimedean
sign kills every odd moment. For an even moment and an odd
\(\ell\), ramification has probability \(1/(\ell+1)\) and
removes the entire local factor. Otherwise a single fair common
Legendre sign is raised to \(|J_\ell|\). Its expectation vanishes
for odd \(|J_\ell|\), and for even cardinality the contribution
is the product of the indicated Atkin–Lehner signs. The local
symbols at distinct odd primes are independent by squarefree
residue counting, including both signs of \(d\) and the dyadic
classes. Expanding \(\prod_j(1+(-1)^{a_j}w_j)/2^m\) gives (6).
The mean coefficient rank follows by domination by the uniformly
integrable coranks in P11.1. The proof is for \(|d|\le X\)
with both signs. The same probabilities hold for signed squarefree
parameters since a density-zero exception remains one under the
factor-of-four change in height, and the same odd residue count
applies.

For two equal levels the sign correlation is the product of
\((1-\ell)/(1+\ell)\) over the primes of disagreement. At 5603
it is \(-6/7\), giving the opening table. Conditional on \(13\nmid d\)
only the two mixed orders have positive density, equally split.
For \(13\mid d\) the same holds for the two equal orders.
More generally, on conditioning on the set of ramified level
primes, the rank bits have the uniform distribution on the affine
binary space generated by the all-ones vector and the incidence
columns of the unramified level primes, translated by the remaining
Atkin–Lehner bits. This describes even the impossible sign patterns.
Under the converse the [joint primary law](HECKE_JOINT_PRIMARY.md#the-distribution)
also measures actual finite primary groups on the density-one set,
since the divisible subgroups vanish there. The joint sign transform
alone says nothing about independence of their finite parts.

## All four pairs at level 5603

**Proposition (Five individual twists).**
In degree order \(108,87\) the analytic orders and coefficient
ranks are as follows. In each entry the projected Selmer corank
has the same value. This calculation is independent of the
**converse** and its three estimates.

| \(d\) | Orders | Rational ranks | Reason to include it |
|---:|:---:|:---:|---|
| \(1\) | \(0,1\) | \(0,87\) | Original pair |
| \(5\) | \(1,0\) | \(108,0\) | Opposite mixed pair |
| \(13\) | \(1,1\) | \(108,87\) | Shared negative sign |
| \(-91\) | \(0,0\) | \(0,0\) | Shared positive sign |
| \(8\) | \(1,0\) | \(108,0\) | Ramification at two |

**Proof.** Run the [degree and sign check](hecke-slice-profiles/replay/check_431_signs.py)
with the newspace option for the underlying orbit statement. The
two sign spaces \((W_{431},W_{13})=(-1,j)\) at 5603 are each one
rational orbit. The [twist checker](hecke-slice-profiles/replay/check_dyadic_5603.py)
uses PARI/GP 2.15.4 and python-flint 0.9.0. From the repository
root run

~~~sh
.venv/bin/python research/arithmetic/hecke-slice-profiles/replay/check_dyadic_5603.py
~~~

First let \(b(n)\) be the \(n\)-th coefficient of the weight-two
newspace trace form at level 5603. For each sign \(j\) the trace
on the required orbit is exactly
\[
 b_j(n)=\bigl(b(n)+b(431n)-j b(13n)-j b(5603n)\bigr)/4 .
\]
This is the sign projector since \(U_p=-W_p\) at both primes,
also for indices divisible by them. At \(n=1\) it returns \(108,87\).
For \(d=1,5,13,8\) the primitive twist coefficients are
\(\chi_d(n)a_n\) and its conductor is
\(C=5603d^2/\gcd(d,5603)\). In particular the ramified twist
of Steinberg at 13 has no local Euler factor and conductor
exponent two. At two the original system is unramified and
twisting by the conductor-eight character gives exponent six.

Put \(\beta=2\pi/\sqrt C\). Split the Mellin integral at
\(1/\sqrt C\) and use the functional equation. For positive
sign the central value, and for negative sign the first derivative,
averaged over the orbit, are
\[
 \frac{2}{b_j(1)}\sum_{n\ge1}
    \frac{b_j(n)\chi_d(n)}n\, K(\beta n),\qquad
 K(x)=e^{-x}\ \text{or}\ E_1(x)=\int_x^\infty e^{-t}\frac{dt}t
\]
respectively. In the derivative the logarithmic weight is
\(\log(y\sqrt C)\), giving the second kernel by parts.
The checker evaluates 420 terms as real balls at 160 bits.
Deligne gives the following rigorous upper bound for the
absolute tail for the first kernel,
\[
 2\sum_{421\le n\le2000}\frac{\tau(n)}{\sqrt n}e^{-\beta n}
       +\frac{4e^{-2001\beta}}{1-e^{-\beta}},
\]
using \(\tau(n)\le2\sqrt n\) thereafter. Divide this bound by
\(421\beta\) for the second kernel. The partial sums and upper
bounds below are rounded outwards, in degree order.

| \(d\) | Lower bounds on partial sums | Upper bounds on tails |
|---:|:---:|:---:|
| \(1\) | \(2.65,\ 3.87\) | \(10^{-12},\ 10^{-12}\) |
| \(5\) | \(8.16,\ 2.89\) | \(0.005,\ 0.034\) |
| \(13\) | \(7.21,\ 7.41\) | \(0.001,\ 0.001\) |
| \(8\) | \(8.56,\ 2.22\) | \(0.169,\ 0.747\) |

An average detects **at least one** embedding. For a central
value, algebraicity and equivariance give all conjugates.
For a derivative we need an additional argument. Use the same
companion discriminant \(-79\) in all four tests. It splits
\(2,5,13,431\). At each negative sign the checker verifies the
nonzero central value of the companion twist by \(-79d\).
It also checks the two central values for \(-91\) directly.
For a negative fundamental discriminant \(D\) it evaluates
\[
 \sum_{a=1}^{|D|-1}\chi_D(a)\,s\{a/|D|,\infty\}
\]
on an exact rational minus modular symbol in the specified new
sign space. The Fourier expansion and primitive Gauss sum give
the central value times a nonzero factor on each eigenline.
This works also when 13 divides \(D\), by the local Euler
calculation above. The functional has nonzero value in each
test. For instance at \(-91\) the two values on the chosen
PARI basis vectors were \(5596712917040,7979906738496\).
The magnitudes depend on the basis.

Apply Cai–Shu–Tian at the **twisted** level \(C\), with field
discriminant \(-79\) and trivial ring character. Nonzero
derivative at one embedding and nonzero companion value imply
that the conductor-one Heegner trace is nontorsion on the
rational factor. The projection of this \(L\)-vector at every
embedding is nonzero, hence all derivatives are nonzero by the
same formula. The character-point proposition gives the
projected corank and coefficient rank. Kato's rank-zero input
handles the central values. This argument would not justify
any density inference from the five discriminants.

## Proof boundaries and references

For the proposed pointwise proof use the three estimates for each
fixed initial twist. With these inputs the argument proves the
pointwise converse, hence (6) by P11.1. The source of the estimates
is an adaptation of **arguments** in G. None is quoted as a
published theorem for \(A\). The checks still most important before
a claim of unconditional resolution are the following.

* Check the primitive height-one argument with the actual
  finite targets and maps, including the choice of a second
  derivative using evaluation of a class obtained at the first
  one. Equations (1) and (5) and the weighted calculation isolate
  the new arithmetic inputs. The use of G, Lemmas 13.1 and
  13.7–13.14, for the resulting diagrams is the main audit item.
* Check the comparison of the integral fixed-form zeta class
  with the primitive rational Kato line at all height-one primes
  away from two, including the period vector and the omitted
  Euler factors for an initial twist already ramified at two.
  A calculation solely at \(t=0\) cannot prove that comparison.
* Check the use of G, Proposition 4.2 and §§5, 8–9, for the
  projected theta coefficients at one common precision per
  finite table, including their stabilisation when the companion
  changes. An argument in which one first fixes all primes in
  every dimension and only then chooses the detecting prime
  would not suffice.

The [pinned preprint](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Goldfelds-analytic-density-conjecture-and-the-2-converse-for-elliptic-curves-October-7-2026)
is used in its irreducible branch. Its §§6–7, reducible estimates
3.5 and 3.7, and outer ring bound are not dependencies. The
group-law part of §14 is replaced by P11.1. The separate
all-prime elliptic converse does not supply a GL2-type input.
For parity the exact hypothesis used in [Nekovář, Theorem
12.2.3(1)](https://www.numdam.org/item/AST_2006__310__R1_0.pdf#page=430)
is odd base-field degree, with the original \(f\) ordinary and
base field \(\mathbb Q\). We do not assume ordinarity of every
twisted newform, good reduction at all new primes, an elliptic
parametrisation, or a principal polarisation.
