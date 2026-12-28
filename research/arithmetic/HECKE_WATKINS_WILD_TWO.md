# Wild two-division and the two Weil extensions in Watkins’s bound

The exponent of 2 in the conductor already removes most of the
apparent wild cases for cyclic cubic image. There is a second
simplification at exponent three. Specifying the Weil extension
turns the compact calculation into one on **unoriented edges**.
For local \(S_3\) the resulting disk also gives an obstruction to a
uniform local bound. Its tangent can miss the Kummer line.

The missing factor is recovered globally. Twist the **dyadic
condition** by the unramified quadratic character and keep the
rest of the global problem fixed. For global \(S_3\) with a local
three-cycle the two integral Hecke quotients
agree modulo 2. At every cusp their Whittaker factors differ by
a predictable sign, so a half-difference retains the required
integrality. This gives \(v_2(m_E)\ge s(E)\)
throughout the first exceptional family with a local three-cycle,
including conductor 88. At split two and \(e=24\) the
[family order](#the-family-order-at-exponent-three) selects the
isolated-root leaf at \(t=2\). The [framed calculation](#the-framed-closure-and-its-top-tor-index)
gives \(\gamma=2\) at both lattice distances. This is the length
of the discrepancy with the height-one saturation. The ordinary
conormal length is five.

For [split exceptional two](#the-global-bound-at-split-exceptional-two)
the fixed sign can again leave one power missing, at \(t=2,\ n=6\).
The opposite sign gives \(v_2(m_E)\ge s(E)+\beta-1\) there for
global \(S_3\). For [cyclic cubic image](#cyclic-cubic-image) we
adjoin a sign with \(a^2=1\) before taking invariants. Its derivative
contributes the extra factor of two, and the same variable absorbs the
Whittaker sign at every cusp. This gives
\(v_2(m_E)\ge s(E)+u-1\) throughout the split exceptional family,
where \(u\) counts all odd additive primes.

The local classification below is independent of modularity.
The subsequent arguments are internal and use the inputs of the
[tame chart](HECKE_WATKINS_TAME_TWO.md), with the FM preprint for
the global conclusions. No independent review is claimed.

## Exact support of the local triples

**Theorem (Dyadic triples).**

Let \(E/\mathbf Q_2\) have potentially good reduction, including
good reduction. Write \(e\) for the semistability defect, \(n\)
for the conductor exponent, and \(G_2\) for the image on \(E[2]\).
Write \(U,R\) for unramified and ramified quadratic image, respectively,
and \(C\) for unramified cubic image. The entries in each of the
last two columns combine independently within the row.

| \(e\) | \(n\) | \(G_2\) |
|---:|:---|:---|
| 1 | 0 | \(1,U,R,S_3\) |
| 2 | 4, 6 | \(1,U,R,S_3\) |
| 3 | 2 | \(U,R,C,S_3\) |
| 6 | 4, 6 | \(U,R,C,S_3\) |
| 8 | 5, 6 | \(1,U,R,S_3\) |
| 24 | 3, 4, 6 | \(1,U,R,C,S_3\) |
| 24 | 7 | \(R\) |
| 4, 8 | 8 | \(R\) |

In particular for **global cyclic cubic** two-division precisely the
following possibilities occur, each even for any fixed cyclic cubic
field with that splitting at 2.

* Split gives \((1,0),(2,4),(2,6),(8,5),(8,6),(24,3),(24,4),(24,6)\).
* Inert gives \((3,2),(6,4),(6,6),(24,3),(24,4),(24,6)\).

For potentially multiplicative reduction a cyclic cubic field must
split at 2. The exponents there are \(1,4,6\), with infinite
auxiliary-adic inertia. We do not assign these a finite \(e\).

*Proof.* The conductor and twist inputs are
[Dembélé–Freitas–Voight (DFV), Main Theorem, §§6.4–7 and Theorem 7.1.2](https://jvoight.github.io/articles/inertial-types-042325.pdf#page=24).
It suffices to find one member of each quadratic twist family.
Two-division is unchanged under twisting, even at exceptional \(j\).
Bases of exponent \(0,2,3,5\) have respectively \(e=1,3,24,8\).
Twist by \(-1\) and by \(\pm2\). The exponents become \(4,6\)
respectively, except that at 5 the unit twist stays at 5. This
also follows from the single upper break of an irreducible
ramified Weil representation, which is \(n/2-1\), compared with
the quadratic breaks 1 and 2. At 2 tame cubic inertia acquires
order six, and at 3 and 5 the projective images are unchanged
with the same inertia orders 24 and 8. The central double covers
do not split over \(A_4\) or the Klein four group inside
\({\rm SL}_2\), which has only one involution. An unramified twist
does not affect the table.

We use [Cremona, Chapter III, §3.2, steps 4–81](sources/cremona-modular-elliptic-curves-chapter3.pdf)
for Tate's algorithm. All valuations below have \(v(2)=1\).
Complete the square and take a monic cubic with roots \(r_i\).
Over their splitting field the change to Legendre form has
\(\lambda=(r_3-r_1)/(r_2-r_1)\) and an overall quadratic twist.
Thus
\[
 j=2^8(\lambda^2-\lambda+1)^3/(\lambda^2(1-\lambda)^2).
\]
When one pair is closer by \(t>0\), take that pair in the
numerator. Then \(v(j)=8-2t\), so \(t\le4\).

### Unramified two-division

Scale and translate so that the minimum root distance valuation is
zero, allowing a rational quadratic twist. Indeed a common dilation
of roots by a power of 2 is such a twist up to isomorphism, and
subtracting the mean makes all roots integral since 3 is a unit.
The residue field in the split case is binary, so a closest pair
is forced. For \(C\) the distances are equal by transitivity.
There is no ramified cyclic cubic over \(\mathbf Q_2\), since a
tame Frobenius squares a generator.

In the equidistant case the depressed cubic is \(x^3+Ax+B\)
with separable reduction, so \(B\) is odd. Its discriminant as
an elliptic equation has valuation 4. Even \(A\) gives \(U\),
odd \(A\) gives \(C\). Choose the sign of \(B\) by twisting so
\(B\equiv1\bmod4\) for even \(A\), \(A+B\equiv0\bmod4\) for
odd \(A\). Move the singular point \((0,1)\) or \((1,1)\)
respectively to the origin. Now \(4\mid a_6,\ v(b_6)=2\).
For even \(A\), \(b_8=-A^2\), and for odd \(A\),
\(b_8=12(1+A+B)-(3+A)^2\). Steps 24–27 give

| \(A\bmod4\) | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Kodaira | IV | III | III | IV |
| \(n\) | 2 | 3 | 3 | 2 |

In the unequal case the isolated root is rational. Write the
pair as \(z\pm2^{t-1}\sqrt d\) with \(d=1\) or \(5\) and
\(z\in\mathbf Z_2\), since the minimum distance valuation is zero
and \(t\ge1\). These choices give split and \(U\) respectively.
The elliptic discriminant has valuation \(4+2t\).

* At \(t=1\) translate to \(f=(x+a)(x^2-d)\) with \(a\) even.
  After translating \(x\) by 1, the constant is divisible by 4
  and the linear coefficient is 2 modulo 4. Thus \(v(b_8)=2\)
  and III gives \(n=5\).
* At \(2\le t\le4\) translate the pair to
  \(2^{t-1}(-1\pm\sqrt d)\). Write
  \(f=(x+a)(x^2+b x+c)\), with \(v(b)=t,\ v(c)\ge2t\).
  The isolated root is odd. Change signs of all roots if needed
  so \(a\equiv1\bmod4\). Replacing \(y\) by \(y+x\) gives
  \(a_1=2,\ 4\mid a_2,\ a_3=0,\ v(a_4)=t,\ v(a_6)\ge2t\).
  At \(t=2\) the auxiliary cubic is \(T^3+T\). Translating
  \(x\) by 2 gives \(a_3=4,\ 16\mid a_6\), so the first
  quadratic separates, giving \(I_1^*\) and \(n=3\).
  At \(t=3\) the cubic is \(T^3\) and step 77 gives III\*
  and \(n=3\). At \(t=4\) scale by 2 to good reduction.

These models exist for both \(d\), with \(a=0\) in the first
case and \(a=1\) in the second. The same calculation for \(t>4\)
gives multiplicative reduction after scaling, since the new
\(a_1\) is odd. Equidistance implies \(v(j)\ge8\). This proves
also the cyclic assertion for potentially multiplicative reduction
by the special twist conductor formula.

### Ramified two-division and realization

With ramified irreducible cubic the image is \(S_3\). Depress the
cubic. The conjugate roots have one valuation, necessarily
nonintegral. Otherwise scale them to units. Their residues agree
since the cubic field is totally ramified, contradicting trace
zero. Normalize to \(v(B)=1\) or 2 by a twist. Then
\(v(A)\ge\lceil2v(B)/3\rceil\).

* If \(v(B)=1\), twist by 2 to \(v(B')=4,\ v(A')\ge3\),
  and arrange \(B'/16\equiv1\bmod4\) by a sign. The discriminant
  has valuation 12. Replacing \(y\) by \(y+4\) gives III\* at
  \(v(A')=3\) by step 77 and allows scaling to good reduction
  at \(v(A')\ge4\).
* If \(v(B)=2\), arrange \(B/4\equiv1\bmod4\). The discriminant
  has valuation 8. Replacing \(y\) by \(y+2\) gives \(a_3=4\)
  and \(16\mid a_6\). For \(v(A)=2\) the auxiliary cubic is
  \(T^3+T\) and translation by 2 gives \(I_1^*\) as above.
  For \(v(A)\ge3\) it is \(T^3\) and step 70 gives IV\*.
  The exponents are 3 and 2, respectively.

All choices occur by taking the indicated valuations, since the
fractional root valuation forces irreducibility. This exhausts
everything except \(R\) by the subgroup list of \(S_3\). In
particular DFV's realizations in §§6.7 and 7.3 at 7 and 8 must
all have \(R\). For the other rows here are explicit \(R\) bases.

| equation | \(v(\Delta)\) | Kodaira | \(n\) |
|---|---:|---|---:|
| \(y^2+xy=x^3+1\) | 0 | good | 0 |
| \(y^2=(x+1)(x^2+4)\) | 8 | IV\* | 2 |
| \(y^2=x^3+5x-10\) | 11 | II\* | 3 |
| \(y^2=x^3+4x\) | 12 | \(I_3^*\) | 5 |

In the first row the cubic \(4x^3+x^2+4\) has a root of valuation
\(-2\) and two of valuation 1. Substitution \(x=2z\) gives
\(8z^3+z^2+1=0\), impossible over an unramified ring by reduction
modulo 4. In the third row the simple root modulo 2 and odd
discriminant valuation suffice. The other quadratics split over
\(\mathbf Q_2(i)\). In the second row substitute \(y+x+2\)
for \(y\), giving the triple root and \(a_3=4\). In the third
translate \(x\) by 1 and replace \(y\) by \(y+x+2\) in the new
coordinate. The auxiliary cubic is \((T+1)^3\). Translating \(x\)
by 2 and then \(y\) by \(-4\) gives \(a_4=a_6=32\).
In the fourth translate \(x\) by 2 at the double root and \(y\)
by 4 in the first loop. Now \(a_3=8,a_4=16,a_6=0\), so the
second quadratic fails to separate and the third separates.

Finally let \(K/\mathbf Q\) be cyclic cubic. The local algebra
at 2 is either split or the unramified cubic. In either case
choose the local element whose three images are the desired roots
of the completed cubic. Approximate it by \(\theta\in K\)
using density in \(K\otimes\mathbf Q_2\). The three images remain
distinct, so \(\theta\) generates \(K\). Use
\(y^2=N_{K/\mathbf Q}(x-\theta)\). Sufficiently close coefficients
preserve the finitely many Tate tests on the chosen twist base,
and the same rational twists recover the row. Both splitting
behaviours exist. The cubics \(x^3-3x-1\) and
\(x^3-x^2-10x+8\) have discriminants \(81,62^2\) and are
irreducible modulo 2 and 3 respectively. The second splits at 2
by the simple odd root and the two simple roots after \(x=2z\)
and division by 4. \(\square\)

In DFV's April 2025 edition Table 1 prints \(\varepsilon_{-4}\)
as the second twist at \((8,8)\). We use Table 9 and Proposition
6.5.1(c), including the calculation with the two generators on
page 28, which give \(\varepsilon_8\). The character of the inducing
extension \(\mathbf Q_2(i)\) itself cannot distinguish the two
inductions. This discrepancy does not affect the triples.

## A signed compact calculation at conductor eight

**Proposition (Edge coinvariants).**

Use \(G={\rm GL}_2(\mathbf Q_2), K={\rm GL}_2(\mathbf Z_2)\),
centre \(Z\), trivial central character, cyclotomic determinant
and the projectives \(P'\) of the
[tame compact calculation](HECKE_WATKINS_TAME_TWO.md#the-two-compact-types)
over unramified \(O\), with splitting residue field \(k\). Thus
in the scalar semisimple block keep just the Steinberg projective.
Put
\[
 I=K_0(2),\quad w=\begin{pmatrix}0&1\\2&0\end{pmatrix},\qquad
 \xi\begin{pmatrix}a&b\\2c&d\end{pmatrix}=(-1)^{b+c},\qquad
 H=ZI\langle w\rangle .
\]
Extend \(\xi\) to \(H\) trivially on the centre and by
\(\xi_\eta(w)=\eta=\pm1\). By [Knightly, §5.2, (5.9)–(5.13)
and Proposition 5.3](https://arxiv.org/pdf/2310.17047#page=36)
these are exactly the two compact inductions to \(G\) for conductor
exponent three. Indeed the residue parameter \(t\) has just one
value. Their signs differ by the unramified quadratic twist.
The common \(K\)-type lattice is \(\sigma={\rm Ind}_I^K\xi\).
It is irreducible in characteristic zero by the two double cosets
and failure of intertwining on the nontrivial coset (test an
upper entry 2 against its lower transpose). Its reduction is
\[
       k[\mathbf P^1(\mathbf F_2)] = {\bf1}\oplus {\rm St}_{\mathbf F_2},
\]
the constants and the two-dimensional augmentation plane. In
particular the multiplicities are \(1,1\). The WD inertia is
irreducible by DFV. Its two possible Frobenius extensions with fixed
determinant differ by sign by Schur's lemma. In the weight-two
normalization use the corresponding compact induction to label
each extension, so no choice of root-number convention is needed.

Write \(C=(P'\otimes\sigma)_K=(P'\otimes\xi)_I\) and
\(C_\eta=C/(w-\eta)C\), with closed coinvariants. Put \(C_1^{\rm sph}=(P')_K\).
Then
\[
 \begin{split}
 C/2&\simeq (C_1^{\rm sph}/2)\otimes_k (k[w]/(w^2-1)),\\
 C_\eta/2&\simeq C_1^{\rm sph}/2,\qquad
 C\simeq (B[w]/(w^2-1))^r,\qquad C_\eta\simeq B^r .
 \end{split}                                                     \tag{E}
\]
Here \(w^2=1\) on modules. The first line and the first isomorphism
on the second line respect the entire projective endomorphism
action. The integral isomorphisms are module statements over the
displayed rings. In the supersingular block \(B=O[[X]], r=1\)
with \(X\) a lift from the central pseudo of the crystalline
parameter modulo 2. In the other blocks \(B=O[[S]],r=2\) with
\(S=T^{\rm ps}(F)-s_0\) at a Frobenius lift, \(s_0=1\) for \(C\)
image and 0 for scalar semisimplification. Below we write \(C_3\)
for cubic image to avoid confusion with the module.

*Proof.* The integral \(I\)-module of coinvariants is torsion free
by compact projectivity on \(K\) with central character, which
restricts to \(I\) by finite index. Use
[Paškūnas–Tung (PT), §5.2 following (17)](https://arxiv.org/pdf/2104.08948v2).
Let \(J=(P')^\vee[2]\) with smooth Pontryagin dual. It is injective
in the locally finite category over \(k\) with central character,
by restricting the injectivity property to objects killed by 2.
It has no \(G\)-invariants by its socle. The dual of \(C/2\) is
\(J^I\). The key map is
\[
                  J^K\longrightarrow (J^I)^{w=1},
                     \qquad v\longmapsto v+w v .
\]
On the lattice tree the vertex stabilizer is \(ZK\), the oriented
edge stabilizer \(ZI\), and the unoriented one \(H\), with \(w\)
exchanging the ends. On finite-support permutation modules the
sum of the two ends gives an exact sequence
\[
       0\longrightarrow k[G/H]\longrightarrow k[G/ZK]
         \xrightarrow{\rm sum} k\longrightarrow0 .
\]
A leaf proves injectivity and paths give every vertex difference.
Thus the displayed map on invariants is injective. For surjectivity
a map from edges to \(J\) has finite-length image, being generated
by one vector in a locally finite object. Push out the sequence
to **that image**. The resulting extension by one trivial quotient
has finite length, so the inclusion of the image into \(J\)
extends across it. This proves surjectivity without assuming
injectivity on arbitrary smooth inductions.

Now the kernel of \(1+w\) on \(J^I\) is exactly \((1+w)J^K\).
For \(u\in J^I\) subtract \(v\in J^K\) matching \((1+w)u\),
then use the kernel description. This gives
\(J^I=J^K\oplus wJ^K\) with \(w\) swapping the summands. Duality
proves the modular assertions, including their endomorphism action.
In particular the sign quotient is taken without dividing by two.

Use the [spherical calculation](HECKE_WATKINS_TAME_TWO.md#spherical-calculation)
for \(C_1^{\rm sph}/2\). It is free of rank \(r\) over \(B/2\).
In the nonsupersingular cases the dual Galois action is unramified
over the whole special fibre and Frobenius is cyclic at the closed
point. Lift a group-ring basis modulo 2. The resulting map is
surjective by compact Nakayama and injective by torsion freeness
and successive division by 2. Taking the two quotients proves (E).
In particular inside \(C_+\oplus C_-\) the integral image consists
of pairs with equal reductions in the common basis, by interpolation
at \(w=1,-1\). \(\square\)

### What the centre detects

**Proposition (Signed trace disks).**

For each sign the central pseudo acts by scalars over \(B\) with
image \(B\). The characteristic-zero traces on this disk are
precisely the potentially crystalline weight-two traces with that
Weil extension and residual semisimplification, allowing all
coefficient extensions. For the two nonsupersingular blocks the
action on the \(B\)-dual gives a representation \(\rho_0\) with
this trace. This is a statement about one lattice over a trace
disk. It does not assert that every framed integral lift is
strictly conjugate to that lattice.

*Proof.* Use
[PT, Proposition 4.18, Theorem 6.3, Corollaries 6.4 and 6.7,
§6.2 (20), Corollary 6.10 and Proposition 6.11](https://arxiv.org/pdf/2104.08948v2#page=26),
and [Colmez–Dospinescu–Paškūnas, Theorems 1.1 and 1.3](https://webusers.imj-prg.fr/~pierre.colmez/PCD.pdf).
As in the tame argument, every lift of this Weil extension gives
a nonzero pairing on \(C_\eta\) at its central point by the smooth
vectors of its completion. Indeed the indicated \(H\)-line
generates the smooth compact induction. Some map from \(P'\) to
the dual lattice pairs nontrivially with it. For the Steinberg
corner, if all maps missed it their images would
annihilate the dense span of that line by equivariance, hence
would be zero. The omitted character factors alone
are trivial on \({\rm SL}_2\) by PT Lemma 4.7 and cannot yield
this completion.

Conversely, a nonzero central fibre of \(C_\eta[1/2]\) gives
a nonzero continuous linear form on the specialization of \(P'\)
transforming by \(\xi_\eta\). Indeed specialize integrally at the
central character in a finite coefficient ring and invert 2.
The coinvariant quotient commutes with this specialization by
right exactness. At the point, a linear functional on the finite
fibre is continuous since the lattice image is a finite module
over the coefficient DVR with its compact topology.

For precision, take the specialized projective modulo its closed
torsion (equivalently take the torsion-free image under the compact
block equivalence). Its module for the **full** generator before
specialization is a direct summand of the endomorphism algebra,
finite over the pseudo ring. Thus after specialization this module
is finite over the coefficient DVR, with bounded torsion. Exactness
of the compact equivalence gives the same torsion bound on the
specialized object. Its reduction has finite length by the equivalence.
The continuous linear dual after inverting 2 is consequently an
admissible Banach representation. Indeed its lattice has admissible
reduction by finite length, or use compact Nakayama over an open
pro-2 subgroup on the compact side. Its generator module after
inverting 2 is finite dimensional, so PT (20) and full faithfulness
give finite length. These arguments also work with a finite
coefficient extension by retaining its commuting action throughout.

By reciprocity the smooth compact induction embeds in this Banach
representation. It embeds in some simple factor after extending
coefficients, by following the injection through a composition
series. None of the reducible-pseudo list in PT Corollary 6.10
allows such an injection. In a continuous induction a nonzero smooth
vector forces smooth inducing characters by restricting at a
nonzero value to an open diagonal subgroup, and lies in the ordinary
smooth induction. For continuous Steinberg twisted by a character,
a smooth class likewise forces the twist smooth, by acting on the
difference at two points with their common split torus. An open
subgroup fixing the class then acts on a representative by addition
of constants. Upper and lower unipotents and diagonal elements
each fix a point so these constants vanish on a smaller open
subgroup by triangular factorization. The representative is locally
constant. Thus only smooth principal series, their subquotients
or characters could occur there, excluding a supercuspidal.
At an irreducible pseudo the factor is the unique completion of
PT Proposition 6.11, and the smooth injection has dense image by
topological irreducibility. Theorem 1.3(i) above gives precisely
the claimed Weil extension and weights. Its monodromy is zero
by irreducibility of inertia.

For \(r=1\) scalar action is automatic. For \(r=2\) at each
characteristic-zero \(S\) choose a simple central quotient after
splitting the finite commutative image. The quotient is nonzero
and the pseudo is absolutely irreducible by the preceding argument.
The Cayley–Hamilton action of PT on the dual (or the opposite
action on the quotient) forces dimension at least two by the
matrix-algebra argument of the [trace disks](HECKE_WATKINS_TAME_TWO.md#from-the-compact-modules-to-trace-disks).
Hence the centre already acts by that character on the whole
two-dimensional fibre. Density, even on \(S\in2O\), proves scalar
action on \(B^2\), and shows that the resulting Galois matrices on
the dual have the indicated trace and determinant. The parameter
itself comes from the pseudo ring in both cases. This proves the
claims about the centre. \(\square\)

## The tangent cost and the role of the lattice

**Lemma (Projected tangent cost).**

For any chart satisfying the local assumptions of
[(9)](HECKE_WATKINS_ADDITIVE.md#a-sufficient-local-inequality),
put \(V=E[2]\), \(L_E\subset H^1(\mathbf Q_2,V)\) equal to the
Kummer image, and \(p\) equal to plane projection followed by
passage to cohomology. Then
\[
 c-\gamma=2+\dim((pW_2+L_E)/L_E)-\gamma .                         \tag{D}
\]
In particular a uniform bound of 2 amounts exactly to paying for
the rank of the local Tate pairing of \(pW_2\) against \(L_E\).

Indeed if \(d=\dim V^{G_2}\), plane splitting gives the unrestricted
dimension \(7+d\), and the Kummer condition removes \(1+d\)
dimensions. This follows from the Euler formula and the open formal
subgroup as in (9). The Kummer domain has dimension six. Its
intersection with \(W_2\) has dimension four minus the displayed
rank, giving (D). The pairing description uses local Tate duality
for the self-dual isogeny \([2]\). Equivalently the annihilator of
the Kummer image is that same image by the dual Kummer sequence, as in
[Poonen–Rains, Proposition 4.10](https://arxiv.org/pdf/1009.0287#page=17)
with the symmetric bundle \(\mathcal O(2[0])\).
Thus duality computes the excess as a rank. It does not prescribe
its relation to the integral index.

### The two blocks with a three-cycle

**Proposition (Fixed-extension charts for the exceptional twists).**

For \(e=24,\ n=3,4,6\) the fixed-extension chart is smooth at
local \(S_3\) and a hypersurface of \(\gamma=1\) at local \(C_3\).
At \(C_3\) it gives \(c=3\) and \(c-\gamma=2\) in all three exponents.

*Proof.* Take the exceptional type of exponent three and fix the extension
belonging to \(E\). Use the closure of the framed points with this
extension, determinant cyclotomic and weights 0 and 1. We also
use the corresponding closures after quadratic twist. Twisting
the matrices defines an integral isomorphism of framed problems,
preserves traces up to the twisting character, and identifies the
binary cocycles and saturated tangents. The Kummer subspace must
be tested on the actual curve.

* At \(G_2=S_3\) the unframed ring is \(B=O[[X]]\). Indeed the
  centre calculation gives a pseudo lifting an absolutely irreducible
  representation, hence the unframed representation. Concretely,
  lift a residual matrix basis from the group algebra and use its
  invertible trace pairing to recover multiplication. The resulting
  split matrix algebra lifts uniquely up to basis change (lift a
  rank-one idempotent and matrix units). All pseudo identities used
  here can also be tested on the dense coefficient points. The
  coordinate \(X\) is a trace-ring element and every coefficient
  point of the disk has the required extension. Thus the quotient
  is exactly the reduced flat closure. Framing adds three smooth
  variables. By (E) the unframed tangent is the crystalline tangent
  of Khare–Wintenberger, including its **map** into cohomology.
  Consequently \(\gamma=0\) and \(pW_2\) is the line of
  \(1+\pi^5\bmod\pi^6\) in the square-norm description for
  \(\pi^3=2\), by the [supersingular calculation](HECKE_WATKINS_RAMIFIED_TWO.md#supersingular-chart-and-its-kummer-line).
  Full framing coboundaries have zero plane class there.
* At \(G_2=C_3\) the framed ring is the
  [chart (T)](HECKE_WATKINS_TAME_TWO.md#varying-the-framed-lattice)
  with the new trace disk. Here is the lattice check needed to
  transport that argument. Use the actual untwisted equation
  \(f=x^3+Ax+B_0\) from the equidistant case, so
  \(A\equiv1,\ B_0\equiv3\bmod4\). For any root \(r\),
  \[
        \frac{f'(r)}{3(r+1)^2}\equiv1-\frac{2}{r+1}\pmod4 .
  \]
  The three classes differ on inertia since their coefficients
  of 2 differ in the unramified residue field. For
  \(D_i=(\rho(i)-1)/2\) on the elliptic lattice, the lower entry
  in a basis starting with the point at \(r\) is the inertia bit
  of \(\sqrt{f'(r)}\) by the cyclic order-four subgroup calculation.
  If all \(D_i\) commuted with residual Frobenius these three
  entries would agree. For a noncommuting \(D_\tau\) both entries
  off the diagonal in a Frobenius eigenbasis are nonzero modulo 2
  by coefficient conjugation. Thus \(1,F,D_\tau,FD_\tau\) span
  the full matrix ring. This also identifies the lattice of the
  disk at that point, since it is stable under every divided
  inertia matrix by (E) and a lattice stable under the full matrix
  ring is homothetic to the given one.

  In particular the matrix basis persists over the local disk.
  The order generated by \(F\) and \(H_0=2D_\tau\) contains
  \(2M_2(B)\) and hence all Galois matrices. Substituting new
  matrices with fixed traces, determinants and trace of the
  product respects the order by polarized Cayley–Hamilton as in
  (T). In the varying Frobenius eigenbasis the two diagonal
  entries of the new \(H\) are determined by the two linear traces.
  With two smooth frame coordinates the remaining equation is
  \[
                         bc=4v(S),\qquad v(S)\in B^\times .
  \]
  The two variables are the off-diagonal entries. This is flat
  and a domain by the initial form argument of (T). Inverting 2
  gives precisely the conjugates of the disk representation by
  the matrix basis. Hence it gives the claimed closure and
  \(\gamma=1\) since both entries at the section have valuation
  one. In either block the construction is intrinsic to the fixed
  extension, so descends from unramified splitting coefficients.

These rings are strict-frame-stable, Cohen–Macaulay of relative
dimension four and smooth at their generic sections. The
[potentially crystalline quotient, Kisin Theorem 1.2.2](https://people.math.harvard.edu/~kisin/dvifiles/licm.pdf#page=7)
maps onto them since its equations vanish at every coefficient
point. This uses reducedness, flatness and density as in (T).
In particular its finite-algebra condition holds for their
characteristic-zero infinitesimal points.

At \(C_3\), (D) already gives \(c-\gamma\le2\) for **every** twist,
since the plane quotient has dimension one. We check \(c=3\) on every twist. As in the [saturated tangent calculation](HECKE_WATKINS_TAME_TWO.md#saturation-and-kummer-conditions),
the trace variation is unramified and has zero plane class.
Dividing the differential of \(bc=4v(S)\) by 2 leaves the
off-diagonal direction proportional to the off-diagonal part
of \(D_\tau\). For \(i\) in inertia expand \(D_i\) in the matrix
basis above. Only the two terms containing \(D_\tau\) contribute
to the off-diagonal variation. At \(r\) the resulting pairing on
inertia is the character of \(-f'(r)\), since the removed
centralizer part has trace the bit of \(-1\) by cyclotomic
determinant, and in \(\mathbf F_4\) either trace-one element moves
every binary line. Twisting by \(d\) replaces \(r\) by \(dr\), and the derivative
at that root by \(d^2 f'(r)\), so the inertia test is unchanged.

At exponent three one of \(x=1,-1\) gives a square ordinate
since both values are 1 modulo 4 and differ by 4 modulo 8.
Neither \(x-r\) nor \((x-r)(-f'(r))\) is square modulo 4.
Indeed their unique square roots modulo 2 are \(r^2+r+1\)
and \(r\) respectively. The squares of these lifts modulo 4
are \(2r^2+r+3\) and \(r^2\), whereas the second tested element
is \(x r^2+2r+3-x\) using \(r^3=-r-3\bmod4\).
At exponent four take \(d=-1\), absorbing the unramified twist
into the base. One of \(x=0,4\) works since \(-B_0\equiv1\bmod4\)
and the values differ by 4 modulo 8. The two tested units are
\(r\) and \(r(r^2-1)\equiv1+2r\bmod4\). The lifts \(r^2+r,1\)
of their square roots modulo 2 square to \(3r+2,1\bmod4\).
At exponent six take \(d=\pm2,\ x=5\), with ordinate square
since \(125+20A+d^3B_0\equiv1\bmod8\). The two units modulo
4 are \(1-2r\) and \(r^2+1\), while the squares from the
respective lifts \(1,r+1\) are \(1,r^2+2r+1\).
Thus in each case the Kummer class is nonzero and differs from
the saturated direction already on inertia. \(\square\)

### A sharp obstruction for a fixed Weil extension

**Theorem (Exceptional tangent and failure of the uniform fixed-extension test).**

At \(G_2=S_3,\ e=24,\ n=3\) write
\[
            E:\ y^2=x^3+4a x+4b,\qquad
                  a\ {\rm odd},\quad b\equiv1\bmod4 .
\]
This form follows from the ramified irreducible classification:
the twist of exponent three differs only by an unramified twist
from the chosen base, which preserves the displayed conditions.
Then on the fixed-extension chart
\[
 c-\gamma=
 \begin{cases}
  3 & 2+2a+b\equiv1\bmod8,\\
  2 & \text{otherwise}.
 \end{cases}                                                       \tag{K}
\]
For \(G_2=S_3,\ e=24,\ n=4,6\) the answer is always 2.

*Proof.* Take the root \(r=-\pi^2 u\) in \(\mathbf Q_2(\pi)\).
Then \(u^3+\pi^2 a u=b\) and
\(u\equiv1-a\pi^2/3\bmod\pi^6\) by substitution and simple
lifting. A point with coordinate \(x\) has square-norm class
\(x-r\). Units are compared modulo \(\pi^6\) by the
[square-norm argument](HECKE_WATKINS_RAMIFIED_TWO.md#supersingular-chart-and-its-kummer-line).
In the first case \(x=2\) works, since the right side divided by 4
is \(2+2a+b\). Its class after division by \(\pi^2\) is \(u+\pi\),
differing from 1 first at depth one, so it is nonzero and misses
the crystalline line.

Otherwise either \(a\equiv1\bmod4,\ b\equiv1\bmod8\), or
\(a\equiv3\bmod4,\ b\equiv5\bmod8\). In the first case take
\(x=0\). The representative \(u\equiv1+\pi^2\) becomes
\(1+\pi^5\bmod\pi^6\) after division by
\((1+\pi)^2(1+\pi^2)^2\). In the second take \(x=4\), since
\(16+4a+b\equiv1\bmod8\). Now \(u+\pi^4\) is
\(1+\pi^2+\pi^4+\pi^5\bmod\pi^6\), so divide by \((1+\pi)^2\).
This proves (K) by (D) because both spaces are lines.

For \(n=4\) use the twist by \(-1\), absorbing an unramified
twist into the base. At \(x=1\) the ordinate exists, and
\(1-\pi^2u\equiv1+\pi^2+\pi^4+\pi^5\bmod\pi^6\).
For \(n=6\) twist by \(\pm2\). Again take \(x=1\), now giving
\(1\pm\pi^5u\). Both yield the crystalline line. \(\square\)

For example take \(E:y^2=x^3-4x+4\). Its discriminant is
\(-2^8\cdot11\), and \(c_4=192\) is a unit at 11. The root
valuation \(2/3\) forces local and global \(S_3\). The conductor
is 88, \(\beta=1\) (one odd multiplicative prime of odd depth)
and \(\epsilon=0\). The point \((2,2)\) witnesses
\[
                    c-\gamma+\epsilon=3>2=1+\beta .
\]
Its unramified quadratic twist at 2 by 5 has \(a=-25,b=125\)
and \(c-\gamma=2\). These two curves have the same residual
representation and the **same integral \(K\)-type**, even the
same unsigned projective coinvariant module. Hence these
multiplicities alone cannot compute the fixed-extension cost.
The two signed reductions in (E) also agree. Even their integral ranks
over the respective trace parameters are the same. The obstruction is
specific to the fixed-extension test.

## What global parity would have to do

**Lemma (Rank loss from a one-step Selmer bound).**

Suppose \(E(\mathbf Q)[2]=0\) and \(d=v_2(m_E)\ge s(E)-1\).
Put \(r=\operatorname{rank}E(\mathbf Q)\) and
\(h=\dim_{\mathbf F_2}Ш(E/\mathbf Q)[2]\). Then
\[
 d-r\ge h-1,\qquad
 d<r\quad\Longleftrightarrow\quad h=0\ \text{and}\ d=s(E)-1 .
\]
In particular a failure would have \(r\ge1\) and trivial **entire**
two-primary Tate–Shafarevich group. This requires no finiteness conjecture.

*Proof.* The Kummer exact sequence gives
\[
 0\longrightarrow E(\mathbf Q)/2E(\mathbf Q)
 \longrightarrow\operatorname{Sel}_2(E/\mathbf Q)
 \longrightarrow Ш(E/\mathbf Q)[2]\longrightarrow0 .
\]
Thus \(s(E)=r+h\). Any nonzero element of two-power order has
a multiple of order two. This proves both assertions. \(\square\)

If \(Ш[2^\infty]\) is finite and \(h>0\), then \(d\ge r+1\).
Indeed the elliptic Cassels–Tate pairing is perfect alternating on
the finite reduced two-primary group. Its cyclic summands occur in pairs
by splitting off an element of maximal order and a perfect partner.
The restriction to the subgroup killed by two can be degenerate.
Without finiteness, if the divisible part has corank \(a\), then
\(h=a+2b\) for some \(b\ge0\), by divisibility and the same argument
on the quotient. See [Poonen–Stoll, §1 and Theorem 8](https://arxiv.org/pdf/math/9911267)
(the divisor \([0]\) induces the polarization), and the
[primary-group argument](ELLIPTIC_EXCEPTION_CLASS_GROUP_MULTIPLICITIES.md)
following ESM2, using only its general structure statements.

By [Dokchitser–Dokchitser, Theorems 1.4 and 4.19](sources/dokchitser-dokchitser-2008-parity-v3.pdf)
at \(p=2\), \((-1)^{s(E)}=(-1)^{r+a}=w(E)\), the global root number.
Thus a failure would require \((-1)^d=-w(E)\). Agreement of signs
suffices under the one-step bound. Disagreement alone does not force
failure, since \(d\) might exceed \(s(E)\). In the exceptional row below
one can instead gain one in the bound for **every** Selmer dimension.

## Pairing the two Weil extensions

**Proposition (A half-difference integral at the cusps).**

Use the notation and hypotheses on the level of
[(8)](HECKE_WATKINS_ADDITIVE.md#additive-reduction-at-two).
Let \(D_+\) be its augmented finite flat Hecke quotient with fixed
dyadic representation \(\pi\). Suppose \(D_-\) is another finite flat
quotient of the same full Hecke algebra, all of whose packets have
dyadic representation \(\pi\otimes(\chi\circ\det)\not\simeq\pi\)
for the unramified quadratic character \(\chi\) of \(\mathbf Q_2^\times\).
Assume there is an isomorphism
\[
                     D_+/2\simeq D_-/2                              \tag{H}
\]
matching the images of every \(T_m\) for odd \(m\), including bad
operators. Then
\[
                    v_2(m_E)\ge e_{D_+}+1-\epsilon .                 \tag{P}
\]
No elliptic augmentation on \(D_-\) is required.

*Proof.* Choose the functional \(\ell_+\) of (8), taking value one on
the primitive integral multiple \(2^{e_{D_+}}e_\lambda\) of the
elliptic projector. Transport its reduction across (H) and lift to a
linear functional \(\ell_-\) on \(D_-\). This is possible by freeness
over \(\mathbf Z_2\). The coefficient pairing gives forms \(Y_+,Y_-\)
with \(a_m(Y_\pm)=\ell_\pm(T_m)\). Hence for odd \(m\)
\[
                  a_m(Y_+)\equiv a_m(Y_-)\pmod2 .
\]
The elliptic projection of \(Y=(Y_+-Y_-)/2\) is
\(2^{-e_{D_+}-1}f_E\), since the dyadic representations are distinct.
The pair need not consist of eigenforms.

At the cusp \(\gamma_i\) of (8) write \(h_i=v_2(w_i)=\max(n-2i,0)\).
For the coefficient of index \(2^j m\) in the width parameter, the
dyadic argument is \(\operatorname{diag}(2^j m/w_i,1)\gamma_i^{-1}\).
Its determinant has valuation \(j-h_i\). The normalized Whittaker
newvector of the twist equals \(\chi(\det g)W_\pi(g)\) by
[Česnavičius–Neururer–Saha (CNS), (3.2.1)](sources/cesnavicius-neururer-saha-manin-degree.pdf).
Indeed this function has the required equivariance, new level and
value one at the identity. The phases and weight factors are common.
The odd tensor factors give the coefficients at infinity for \(m\)
by the argument of (8), also for old translates. The coefficient of
\(Y\) is consequently
\[
       B_\pi(i,j,m)\,
        \frac{a_m(Y_+)-(-1)^{j-h_i}a_m(Y_-)}{2}.                     \tag{W}
\]
Both signs of the numerator give an integral quotient. The argument
uses no integral projection onto either sign.

The local estimate in the **proof** of CNS Theorem 4.6, (4.6.1)
and Corollary 4.7 gives the bounds \(-n,i-n+1,0\) for the valuation
of \(B_\pi\) at \(i=0,0<i<n,i=n\), respectively. At \(n=3\) these are
\((-3,-1,0,0)\) with \(h_i=(3,1,0,0)\). Applying the theorem's
statement directly to a form with a denominator would be unjustified.
Equation (W) verifies (5.14.1) at a representative of every required
denominator valuation, sufficient by CNS Proposition 5.14. Thus \(Y\)
lies in the dualizing lattice. The Néron comparison and pullback in
(8) give (P). If using the auxiliary good prime \(q\) of (8), pull
both forms back by the first degeneracy map. At level \(Nq\) replace
\(M\) by \(Mq\) in the cusp representatives. The same calculation
applies because the odd vectors are still fixed there. The second
trace multiplies the elliptic projection by the unit \(a_q(E)\).
\(\square\)

### Matching the global quotients

**Proposition (Opposite signs in the exceptional three-cycle blocks).**

Take global \(S_3\), local \(S_3\) or \(C_3\), \(e=24\) and
\(n=3,4,6\). Use the same comparison inputs as in the theorem below.
The full global deformation quotients for the two fixed extensions
satisfy (H). In particular (P) applies with \(\epsilon=0\).

*Proof.* Label the extension of \(E\) by \(+\). Form the strict global
ring \(D_+\) of the additive comparison, retaining the **full** odd
marked factors before imposing any extra new conditions. For \(D_-\)
change just the local framed condition at 2 by the unramified quadratic
twist. At exponents four and six this commutes with the ramified twist
from exponent three. The two WD representations are distinct because
their common inertia is irreducible, so an intertwiner would be scalar
and could not negate Frobenius. The same unramified twist relates their
automorphic representations by the signed compact description and
twist compatibility.

On the unrestricted fixed-determinant framed ring at 2 the operation
\(\rho\mapsto\chi\rho\) is an involution. It carries the reduced
flat closure of one extension to the other, since it carries exactly
the corresponding sets of coefficient points to each other. On
**every** coefficient algebra of characteristic two it is the identity
on matrices. Thus the images of the two defining ideals in the
unrestricted ring modulo 2 coincide. Pull these ideals back as
conditions on the same global representation with the same odd
marks and strict slice. The two global problems in characteristic
two are identical, including nilpotents. No global quadratic twist
of \(E\) is involved.

Here are the flatness and Hecke checks for the second sign. For the
first, the [fixed-extension charts](#the-two-blocks-with-a-three-cycle)
give the special pseudo of the crystalline supersingular or distinct
unramified block by (E). The
[global argument of the tame proof](HECKE_WATKINS_TAME_TWO.md#global-comparison-and-twisting)
gives finite special fibre, using the modular seed of \(E\). The
identity of the two special fibres gives finiteness for the second
sign already. Each local dyadic factor is flat Cohen–Macaulay of
relative dimension four with no mark. The
[equation count](HECKE_WATKINS_ADDITIVE.md#the-equation-count)
therefore cuts both products by parameters, using the
[deferred odd sign](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order)
if there is no odd additive prime. In that case some odd
multiplicative prime has odd depth as in (9). The count needs
the common residue and the local rings, without requiring an
elliptic section for the second sign. Both rings are finite flat.

For either sign the characteristic-zero points are potentially
crystalline with that WD representation and \(U_2=0\). The finite-algebra
condition of the chart gives crystalline infinitesimal adjoint classes
by restriction and corestriction. An induced pair of lines would put
projective inertia in a torus normalizer, impossible for \(A_4\).
Thus the non-CM adjoint vanishing and the
[generic comparison](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
apply to both signs, with the same Swan bound, depletion at odd
additive primes and full old-root algebras even at repeated roots.
Hecke relations therefore hold on all generic Artin factors and
integrally by flatness. Good traces and the odd marks generate, so
these are quotients of the same full Hecke algebra. Modulo 2 the maps
agree on good traces, on the odd multiplicative marks and on the
zero operators at odd additive primes. This proves (H) by the Hecke
relations. Finally the quadratic resolvent is unramified at 2 and
cannot be \(\mathbf Q(i)\), so (8) allows \(\epsilon=0\). \(\square\)

### A check at conductor 88

As a finite control, the following input to PARI/GP 2.15.4
(`gp -q -f` from the repository root) checks the first 24
coefficients of the conductor-88 example and both reductions of
the quadratic orbit.

```gp
M=mfinit([88,2],0); V=mfeigenbasis(M);
a=mfcoefs(V[1],24); b=lift(mfcoefs(V[2],24));
print([mfdim(M),mfparams(V[2])[4],mfatkineigenvalues(M,8)])
print(a==concat([0],ellan(ellinit([-4,4]),24)))
print([a[4],b[4]])
for(t=0,1,print(lift(Mod(a-subst(b,'y,t),2))==vector(25)))
```

The output is \([3,y^2-y-4,[[1],[-1,-1]]]\), then \(1,[-3,y],0,1\).
Thus the reported \(W_8\) signs are opposite, the rational row agrees
with the curve through index 24 and only the reduction \(y=1\)
matches in that range. The other reduction fails already at 3.
This internal check of the coefficient lists and reported signs
is independent of the proof of (H). It cannot test nilpotents
or imply a statement about all levels.

## Global consequences and remaining rows

**Theorem (Watkins bounds in the three-cycle blocks).**

Use the inputs of the [additive comparison](HECKE_WATKINS_ADDITIVE.md),
[tame proof](HECKE_WATKINS_TAME_TWO.md) and, for cyclic image, the
[cyclic proof](HECKE_WATKINS_CYCLIC.md). Write \(s=s(E)\) for
the binary Selmer dimension and \(m_E\) for the modular degree.

1. For global \(S_3\) and \(e=24,\ n=3,4,6\) with local image
   \(C_3\) or \(S_3\),
   \[
                    v_2(m_E)\ge s+\beta-\delta .
   \]
   Here \(\beta\) is as in (9) on \(E\), and \(\delta=1\) only
   for the first line of (K), zero otherwise. In particular even
   \(\delta=\beta=1\) gives \(v_2(m_E)\ge s\).
2. For global cyclic cubic image with 2 inert, let \(u\) count
   **all** odd additive primes. Then
   \[
                       v_2(m_E)\ge s+u-1 .
   \]
   This includes the cubic and exceptional types and all their
   twists. There is no class group restriction.

*Proof.* For global \(S_3\) take the two full quotients above.
In the [proof of (9)](HECKE_WATKINS_ADDITIVE.md#a-sufficient-local-inequality)
the determinant and odd prime changes bound the congruence exponent
**before** passage to the modular degree. For the sign of \(E\),
(D), (K) and the \(C_3\) chart give
\[
 e_{D_+}\ge s+1+\beta+\gamma-c=s+\beta-1-\delta .
\]
This is where using (8) alone can give just \(s-1\).
Now (P) gives one more power with \(\epsilon=0\). Since the odd
level factor exceeds one and \(\beta\ge\omega(M)\ge1\), this proves 1.
The tangent and Kummer conditions are imposed only at \(E\).
In particular no identification of the Kummer lines of opposite
twists, or finiteness of \(Ш\), is needed.

Now take global cyclic cubic image with 2 inert. Here we retain
the single-sign comparison (8) with \(\epsilon=0\), since the
auxiliary prime is always available. We do not assume that the
torsion-free images of the two invariant rings agree modulo 2.
The classification leaves only \(e=3,6\) or \(e=24,\ n=3,4,6\). In the former cases
use (T) from the tame proof, transported by the dyadic twisting
character for order six. It too has a fixed WD representation,
unramified residual pseudo on the whole special fibre, irreducible
generic local points and \(bc=4v(S)\) in a Frobenius eigenbasis.
The CM check there applies after untwisting the **local** WD
representation, since scalar twist does not change the permutation
of the inducing lines. Alternatively CM is impossible globally
by the quadratic coset test in the cyclic proof.

Use the [cyclic weighted presentation](HECKE_WATKINS_CYCLIC.md#the-weighted-presentation)
on \(E\) itself. All odd multiplicative primes have trivial local
image, since the local Tate representation is at most quadratic
modulo 2. Denote their number by \(r\). Take \(U\) to be all odd
additive primes, so \(u=|U|\ge1\) as every ramified cubic prime
is there. Put \(\mathcal S=U\cup R\cup\{2,\infty\}\), where here
\(R\) is the set of odd multiplicative primes, and
\(d=\dim H^1(G_{\mathbf Q,\mathcal S},V)\).
Every Selmer class belongs to this space, and \(s\le d-1\)
by the [mod-four real class](HECKE_WATKINS_CYCLIC.md#which-class-directions-and-which-products).
Indeed its construction uses only the cyclic image, good
reduction off \(\mathcal S\) and the real place when there
is no test at 2 or at any odd bad place.

The [inert calculation](HECKE_WATKINS_CYCLIC.md#cyclic-image-with-cubic-inertia-and-its-twists)
applies with \(u\) in place of the number of ramified primes.
In detail, choose the slicing element still at a ramified cubic
prime. The only use of nonemptiness of \(U\) in (C2) is the
surjectivity on \(H^2\), and every extra omitted odd Euler
term is zero. At each additional prime of \(U\) the conductor
bound and depletion use the Swan and old-vector argument of
the generic comparison, which requires only additivity of the
target. The two dyadic matrices in (T) have the same conjugation
weights and the five trace and determinant equations still have
weight zero. In either type the distinct-character exclusion and
unmarked FM propagation are unchanged. Reducible special-fibre
curves have constant characters by unramifiedness at 2 and
abelian class field theory, and there are no reducible generic
points by local irreducibility. Hence the invariant ring is
finite and the same integral functional (C3)–(C5) applies with
only the odd cones. The orbit has entry ideal \((2)\) by the
real calculation, including when \(r=0\).

The dyadic gradient division contributes one to (C5).
Membership in the saturated tangent costs at most \(7-4=3\)
on unrestricted cocycles since \(V^{G_2}=0\). The binary nullity
is at least
\[
           d+(r+u+2)+r-3-3r=d+u-r-1
\]
from the plane, scalar characters and odd marks. The rectangular
loss, odd pivots, dyadic division and orbit loss give by (8)
\[
       v_2(m_E)\ge d+u-r-2+\sum_R a_p+1-1
                    \ge d+u-2\ge s+u-1 .
\]
This needs no change of global modular degree under a twist.
\(\square\)

## Stable lattices at split two

This calculation concerns the rational representation at an elliptic
point, before any choice of equations for a family. For the distinction
compare [Castro-Moreno–Freitas, Theorem 1.1](https://arxiv.org/pdf/2610.25332),
which classifies rational filtered modules for potentially good
reduction. We use the elementary stable-tree description of
[Argáez-García–Cremona, Definition 2.5 and the following argument](https://arxiv.org/pdf/1709.06430).
The local details are included here.

**Theorem (Split elliptic lattices and their orders).**

Suppose \(G_2=1\) in one of the five wild triples for split cyclic
cubic image. Put \(T=T_2(E)\). After translation and quadratic
twist write the roots as \(0,2^t u,v\), with \(u,v\) odd units.
Set \(h=uv\bmod8\). The root classification above gives \(t=1\)
for \(e=8\) and \(t=2,3\) for \(e=24\). Scalar twists preserve
stable lattices, the generated order and all residual actions.

Up to homothety the stable \(\mathbf Z_2\)-lattices in \(T[1/2]\)
are given by the following table. A centre means a vertex with
trivial reduction. The last column counts leaves with nontrivial
unramified reduction in the **whole** tree.

| \(t\) | \(h\) | Centres | Vertices | Unramified leaves |
|---:|:---|:---|---:|---:|
| 1 | all | \(T\) | 4 | 0 |
| 2 | 5, 7 | \(T\) | 4 | 2 |
| 2 | 1, 3 | \(T\) and a neighbour of type \(t=3\) | 6 | 1 |
| 3 | all | \(T\) and a neighbour of type \(t=2\) | 6 | 1 |

Every neighbour of a centre other than a listed centre is a leaf.
Over a finite unramified coefficient ring with residue cardinality
\(q\), take all \(q+1\) neighbours of each of the same centres.
The unramified leaves are unchanged. At \(e=24\) the specialized
signed disk lattice, transported by twist when necessary, is one
of the unramified leaves. Its distance from \(T\) is one at \(t=2\)
and two at \(t=3\).

*Proof.* The neighbours of a stable lattice \(L\) correspond to
invariant lines in \(L/2L\), by taking inverse images. All vertices
between two stable ones are stable, since representatives can be
nested with cyclic quotient and its intermediate submodules are
unique. This also follows directly by elementary divisors.
A nontrivial unipotent reduction fixes just one line.

At \(T\) the neighbours indexed by roots \(r\) are the Tate lattices
of the quotients by the corresponding points of order two. In fact
identifying rational modules by the isogeny enlarges \(T\) by that
line in \(\tfrac12 T/T\). After putting \(r\) at zero, write the
equation as \(y^2=x(x^2+A x+B)\), so \(B=f'(r)\) for the original
monic cubic \(f\). The quotient has roots \(0,A\pm2\sqrt B\)
by [Dujella, §15.5, (15.29)–(15.30)](sources/dujella-number-theory-2021-section15-5.pdf).
The formulas are identities over \(\mathbf Q_2\), with kernel
generated by \((0,0)\). Thus the neighbour is a centre exactly
when \(B\) is square. Otherwise the other two points are exchanged
by the character of \(B\), giving a leaf, unramified exactly for
square class 5.

Write \(x,y,z\) for these three square classes in the given root
order. Directly from the differences they are
\[
  2^t h,\qquad 2^t(2^t-h),\qquad 1-2^t h                         \tag{L}
\]
where one reduces the odd unit parts modulo 8. At \(t=1\) the
first two have odd valuation and the third is 3 or 7. At \(t=2\)
the classes are \(h,4-h,5\). For \(h=5,7\) these are \(5,5,7\)
in some order. Otherwise there is one square in the close pair.
Translating that root to zero gives \(A\) odd and \(v_2(B)=2\).
The two nonzero quotient roots are units differing at depth three,
so the adjacent centre has \(t=3\). At \(t=3\) only the isolated
root gives a square. There \(B\) is a unit, the nonzero quotient
roots differ at depth two and their product \(A^2-4B\) has valuation
six. Their valuations are therefore two and four. Dividing roots
by four gives type \(t=2\), whose unique adjacent centre is the
one just left. This proves exhaustion over \(\mathbf Z_2\).

For the coefficient extension and the integral order write
\[
 D_g=(\rho_T(g)-1)/2,\qquad
 \overline D_g=\begin{pmatrix}a_g&b_g\\c_g&d_g\end{pmatrix}.
\]
Bars denote binary reduction. The map \(g\mapsto\overline D_g\)
is additive. In a basis with the first two roots as coordinate
lines, the three characters of (L) are
\[
              c_g,\quad b_g,\quad c_g+b_g+a_g+d_g .
\]
Indeed, for the first line enlarge the first basis vector by
division by two. The lower entry of the new reduction is \(c_g\).
Changing basis gives the other two formulas. These three coordinates
identify the matrix space modulo scalars with the binary triples.
The trace is the character of \(-1\) by the cyclotomic determinant.

For a new residue line \(\ell\), its neighbour is again a centre
exactly when every \(\overline D_g\) preserves \(\ell\), by the
same basis change. A nontrivial neighbour is unramified precisely
when this preservation holds on inertia. There are no additional
such lines even for inertia. Otherwise a nonbinary line and its
Frobenius conjugate are invariant under all the binary inertia
matrices. In their common eigenbasis a nonscalar binary matrix
then has no binary eigenline, while a scalar fixes all three.
Thus the three binary characters would coincide on inertia.
This contradicts (L), by the different valuation parities for
\(t=1,3\), and by the presence of both an unramified and a
ramified class for \(t=2\). Here two characters agree on inertia
exactly when their quotient is trivial or unramified.
This proves the assertion over unramified coefficients.

At the elliptic point of the signed trace disk the two rational
representations agree by their traces and absolute irreducibility
(the WD inertia is irreducible). By (E) the residual disk
representation is unramified with cyclic Frobenius having repeated
eigenvalue 1. It is therefore nontrivial. The indicated leaves
and distances now follow from the table. In the two-leaf case
this criterion alone does not distinguish the two choices.
\(\square\)

### The order and the three conjugation directions

The order \(\mathcal A=\mathbf Z_2[\rho_T(G_{\mathbf Q_2})]\)
can also be read off at the elliptic point. Write \(M=M_2(\mathbf Z_2)\)
and \(U\subset M/2M\) for the span of the identity and the
\(\overline D_g\). Then
\[
          \mathcal A=\mathbf Z_2 I+
            2\{X\in M:\overline X\in U\}.                         \tag{O}
\]
To see this, the right side is a subring containing the image,
and equality modulo \(4M\) follows by construction. It suffices to
obtain \(4M\) in the order. The dimension of \(U\) modulo scalars
is the rank of the classes in (L), by the three coordinates above.

* At \(t=1\), \(xy=-z\) in square classes. If \(z=3\) then
  \(xy=5\), and the classes have rank three since \(x\) has odd
  valuation. Thus \(U=M/2M\) and the result follows by lifting a
  basis. For \(z=7\) the first two classes agree and are independent
  of \(z\). At \(t=2\) with one centre two classes also agree and the
  remaining one is independent. Choose the equal pair as axes.
  Then \(U\) consists of all matrices with equal off-diagonals.
  Products of elements of \(U\) span the whole matrix space,
  using the diagonal matrix units \(E_{11},E_{22}\) and the swap matrix.
  Products of their doubled lifts in \(\mathcal A\) span \(4M\)
  by reduction modulo \(8M\) and Nakayama.
* With two centres work first at the one of type \(t=2\), taking
  the common edge as first line. Now \(U\) is the upper triangular
  space by (L). The characters \(b_g,a_g+d_g\) are independent
  unit classes. The character \(D_{g,21}/2\bmod2\) is the lower
  divided entry at the other centre, since its basis is
  \(e_1/2,e_2\). It corresponds to the second line there, distinct
  from the return line, hence has odd valuation by (L) at \(t=3\).
  The three characters are independent. After subtracting scalars,
  the entries of \(\rho_T(g)-I\) in the coordinates
  \((12,11-22,21)\), divided respectively by \(2,2,4\), therefore
  span \(\mathbf Z_2^3\). This proves (O), and changing to the other
  basis exchanges the two off-diagonal divisibilities.

This also determines the saturated conjugation directions without a
family presentation. For a strict-frame-stable chart through the point
as in (9), conjugations over \(\mathbf Q_2\) by \(1+\varepsilon X/2\),
\(\varepsilon^2=0\), give integral tangent vectors since
\([X/2,\rho_T(g)]=[X,D_g]\). In binary plane coordinates
(upper and lower off-diagonal entries) their projections are
\[
 \operatorname{tr}(\overline X)(b_g,c_g)
      +(a_g+d_g)(\overline X_{12},\overline X_{21}).               \tag{F}
\]
Here the plane quotient of a trace-zero matrix by scalars uses the
first and second binary basis vectors for \(E_{12},E_{21}\), respectively,
as in the [plane calculation](HECKE_WATKINS_RAMIFIED_TWO.md#supersingular-chart-and-its-kummer-line).
The three directions are independent. The trace character is nonzero
and \((b_g,c_g)\) cannot be a constant pair times that character
since the three classes in (L) have rank at least two. There are no
residual coboundaries at split two. Thus these three vectors already
give the saturated orbit lattice by the rank-three generic orbit and
independence modulo two. Formula (O) concerns the elliptic
point only.

### The fourth direction at split exceptional points

**Proposition (Saturated cost at split exceptional points).**

Let \(G_2=1,\ e=24,\ n=3,4,6\). Take the fixed-extension
framed closure, and use the saturation of its characteristic-zero
tangent at the elliptic point. This calculation applies equally
to any chart as in (9) with this generic germ. To test Kummer
classes take the **actual** curve, now writing its roots as
\[
                   0,\quad 2^{t+k}u,\quad 2^k v,\qquad
                   k=0,1,\quad u,v\in\mathbf Z_2^\times .
\]
This normalization uses translation and scaling by a square.
Here \(k\) is the parity of the minimum distance valuation before
scaling. The twist calculation for the triples gives \(k=1\)
exactly at \(n=6\). No unit twist is made. Put \(h=uv\bmod8\)
as before, and denote the point at the isolated root by \(P_*\).
Identify quadratic characters with square classes. Then
\[
 pW_2=
 \begin{cases}
  \langle-1,5\rangle\otimes V & t=2,\\
  \langle-1\rangle\otimes V+
    H^1(\mathbf Q_2,\mathbf F_2)\otimes\langle P_*\rangle & t=3 .
 \end{cases}                                                       \tag{S}
\]
The cost \(c\) of (D), **before** subtracting \(\gamma\), is

| \(t\) | \(k\) | \(c\) |
|---:|---:|:---|
| 2 | 0 | 4 if \(v\equiv7\bmod8,\ h\equiv1\bmod4\) or \(v\equiv3\bmod8,\ h\equiv3\bmod4\), otherwise 3 |
| 2 | 1 | 5 |
| 3 | 0 | 3 if \(v\equiv7\bmod8\), otherwise 4 |
| 3 | 1 | 4 |

*Proof of (S).* Work over the unramified coefficient ring of the
disk. Write \(L\) for the specialized unramified leaf and \(j=1,2\)
for its distance from \(T\). Choose its basis \(f_1,f_2\) so that
up to homothety \(T=\langle 2^j f_1,f_2\rangle\). The first step
from \(L\) towards \(T\) is the line of \(f_2\). Thus the Frobenius
matrix on \(L\) has unit lower left entry \(C\), unit diagonal
entries \(A,D\) and upper right entry divisible by \(2^{j+1}\),
since it reduces to the identity on \(T\). On the disk keep
its first column \((A,C)^t\) fixed by an integral basis change
specializing to the identity. Indeed \(f_1,F f_1\) form a basis.
The trace is the disk coordinate \(S\) up to a constant and the
determinant is fixed. Varying the trace by \(s\) changes the
second column by \((A s/C,s)^t\).

Now take \(s=2^j Z\) and transport all matrices to the displayed
basis of \(T\). This divides the upper right entry by \(2^j\).
All differences from the section on \(L\) are divisible by \(2^j Z\),
and on inertia by \(2^{j+1}Z\), since the entire reduction of the
disk is unramified by (E). Thus we have an integral family at \(T\).
For \(Z\) sufficiently small the members have the prescribed
residue and WD representation, so every equation of the closure
vanishes on this arc by the power series identity principle.
Its derivative therefore belongs to the saturated tangent. Its binary
reduction vanishes on inertia and sends Frobenius to \(E_{12}\). The plane direction
is therefore the unramified class \(5\) times the first line at
\(T\), the direction towards the leaf. The unit \(A/C\) reduces to
1 in the binary basis, or can be scaled out after extending residue
fields. One may use the rational lines of the table throughout.

For \(t=2\) take this line first. In the two-leaf case take the
other unramified line second. In the one-leaf case take the line
to the other centre second. Then \((b_g,c_g)\) in (F) is the pair
of characters of \((5,5)\) or \((1,5)\), respectively, with 1 the
trivial character. Together with the new direction and the two
\(-1\) directions this gives the first line of (S) in either case.
For \(t=3\) take the close pair as axes. The two characters in (F)
differ by \(-1\), and both have odd valuation by (L). Modulo the
\(-1\) directions they give one odd-valuation character times
\(P_*\), the sum of the axes. The path to \(L\) starts at \(P_*\),
giving the second line of (S).

These four independent reductions exhaust the tangent. To make
the dimension argument explicit, at the elliptic point the generic
framed closure has tangent dimension at most four. The traces
satisfy all the disk identities, by density of coefficient points
in the reduced flat closure. In particular every trace is a power
series in the Frobenius trace, so there is at most one trace
direction. A first-order change with all traces constant is
conjugation, by the invertible trace pairing on a matrix basis
in characteristic zero. Such a basis exists by absolute
irreducibility. The three conjugations and the disk derivative
therefore span, and independence modulo two proves saturation.
This argument needs no Cohen–Macaulay assertion at the closed
point. The subspaces displayed in (S) descend since they are
defined over the binary field.

*Proof of the table.* By (D) and (S) the cost is
\[
                  c=3+\dim\big(L_E/(L_E\cap pW_2)\big).
\]
Indeed \(\dim L_E=3\) and \(\dim pW_2=4\). Pairing a Kummer class
with the point at \(r\) gives \(x-r\) by the
[duplication calculation](HECKE_WATKINS_RAMIFIED_TWO.md#supersingular-chart-and-its-kummer-line).
At a root use the product of the other two coordinates in its
zero slot, since the three characters sum to zero. The origin
has trivial class.

For \(t=2\) the quotient records the three valuation parities,
of sum zero. At \(k=1\) the first two torsion points already
give \((0,1,1),(1,0,1)\). At \(k=0\) the torsion valuations
are all even. For any other point, a negative valuation of \(x\)
must be even, and for odd \(x\) only the last coordinate could
have odd valuation, hence none does. For even integral \(x\)
the last coordinate is a unit. The first two can both have
odd valuation only at \(x=2w\) with \(w\) odd. The ordinate
exists exactly when
\[
 (1-2u/w)(2w-v)\equiv 2w(1+h)-v-4\equiv1\pmod8 .
\]
This is independent of the odd \(w\) and gives the stated test.

For \(t=3\) the quotient records only \(x-2^k v\) modulo the
subgroup generated by \(-1\). If \(v_2(x)\le k\), then the
ratio \(1-2^{3+k}u/x\) is square, so the recorded class is
trivial for a nontorsion point. At \(k=1\), valuations 2 and
3 are impossible because the first two valuations would agree
and the third would be odd. At valuation at least four the
last class is \(-2v\), also attained at the point above zero.
The other torsion points add nothing.

At \(k=0\) the remaining recorded classes are units, giving
at most one bit modulo \(-1\). The point above zero gives
\(-v\), sufficient for \(v\equiv3,5\bmod8\). If \(v\equiv1\bmod8\)
take \(x=6\). The ratio \(1-8u/x\) and \(x-v\) are both 5 modulo
8, giving a point and a nontrivial bit. For \(v\equiv7\bmod8\)
and \(v_2(x)\ge3\) the last unit is 1 modulo 8, including at the
close roots. The isolated torsion coordinate is square by (L).
At valuation one the ratio is 5 modulo 8 but \(x-v\) is 3 or 7.
At valuation two the ratio is 3 or 7 but \(x-v\) is 5.
Neither gives a point. This proves the last row with \(k=0\).
\(\square\)

The [finite control](hecke-slice-profiles/replay/check_watkins_split_cost.py)
runs from the root with
`python3 research/arithmetic/hecke-slice-profiles/replay/check_watkins_split_cost.py`.
With CPython 3.12.3 it attained all eight Kummer classes on each
of the 64 models with \(u,v\in\{1,3,5,7\}\), using the origin and
\(x=j/4,\ -512\le j\le512\) including torsion. For \((t,k)\)
in table order the counts at \(c=3,4,5\) were respectively
\((12,4,0),(0,0,16),(4,12,0),(0,16,0)\). This checks the
Kummer quotient on those models given (S). The proof of (S)
and the unrestricted table do not depend on sampling.

## The family order at exponent three

**Theorem (Integral order and choice of leaf).**

Take either signed trace disk at \(e=24,\ n=3\) in the scalar
semisimple block. Work over the unramified coefficient ring \(O\)
of (E). Choose a Frobenius lift of cyclotomic value 1, write
\(F\) for its matrix and put \(B=O[[S]],\ S=\operatorname{tr} F\).
This choice is possible since the dyadic cyclotomic extensions are
totally ramified (use the shifted cyclotomic polynomials). Changing
the lift preserves the parameter property by (E) modulo 2.

There is an integral basis on the disk in which
\[
 F=\begin{pmatrix}a&q\\1&d\end{pmatrix},\qquad
 q=ad-1,\quad r=a-d,\quad X=F-dI,\quad Y=2E_{11},\quad Z=8E_{12}.
\]
Here \(a,d\equiv1\bmod(2,S)\), \(q\) is another disk parameter,
and the order generated by the representation is
\[
 \begin{split}
 J&=(4,q)=(4,S-2),\\
 \mathcal A_B
   &= B I\oplus B X\oplus B Y\oplus 2J E_{12}
     = B[X,Y,Z]\subset M=M_2(B).                                  \tag{A}
 \end{split}
\]
At every split elliptic point of type \(t=2\) the specialized
disk lattice is the neighbour through the **isolated root**.
In particular at \(h=5,7\) the close root giving the other
unramified leaf is respectively \(0,4u\) in the coordinates of (L).
That leaf is not the specialization of a second free disk lattice.
At \(t=3\) the path runs through the other centre as before.

*Proof.* First use one split \(t=2\) point with a unique unramified
leaf, for example \(u=v=-1\) in (L). The calculation of the triples
gives exponent three. Twisting by 5 supplies the other sign, with the
same \(t,h\). Write \(L\) for the lattice on the disk or its
specialization, as appropriate. By (E) every inertia element \(i\)
gives an integral \(D_i=(\rho_0(i)-I)/2\) on the disk. Take \(\tau\)
in inertia with cyclotomic value \(-1\). Then
\(\operatorname{tr}D_\tau\equiv1\bmod2\). At the chosen point both
\(T\) and \(L\) are stable under \(D_\tau\), since both reductions
are unramified. On \(L/2L\) the line of \(T/2L\), taking \(2L\subset
T\subset L\), is the unique Frobenius line. It is stable under
\(D_\tau\). The eigenvalues of \(D_\tau\) at the closed point are
0 and 1, as is also seen on \(T\) over the binary field by equality
of characteristic polynomials.

Thus \(D_\tau\) splits over \(B\) by simple lifting. Order its
eigenbasis with the Frobenius line second modulo the maximal ideal.
The lower left entry of \(F\) is a unit and rescaling gives the
displayed form. The spectral projector onto the first line is an
affine expression in \(D_\tau\) with unit denominator, so its double
\(Y\) is in the order. The derivative of \(ad-1\) modulo \((2,S)\)
is 1 since \(a+d=S\). At \(S=2\) we have
\(q=-(a-1)^2\in4O\), proving the claim about parameters and ideals.

For **any** split section both lattices are preserved by both
projectors. Hence in the specialized eigenbasis \(f_1,f_2\),
up to homothety,
\[
 T=\langle 2^j f_1,f_2\rangle,\qquad
 j=1\ (t=2),\quad j=2\ (t=3).                                     \tag{B}
\]
Indeed the lattices split into eigenlines and the first step from
\(L\) must retain its unique residual Frobenius line. The distances
come from the [tree](#stable-lattices-at-split-two). In particular
\(q_E=q(S_E)\in 2^{j+1}O\), since the upper entry on \(T\) is
\(q_E/2^j\) and \(F\) reduces to the identity there.

To determine the order, \(YX-rY=2qE_{12}\) and \(XY-rY=2E_{21}\).
For each \(D_i\) write \(b_i,c_i\) for its upper and lower
off-diagonal entries. Subtracting scalars, \(2c_iX\) and a multiple
of \(Y\) from \(2D_i\) gives \(2(b_i-qc_i)E_{12}\). Consequently
(A) holds initially with \(J'=(q,b_i:i\ \text{in inertia})\).
Indeed the displayed span with \(J'\) is closed under products
by the matrix units and \(X^2=rX+qI\). It is closed topologically
by finiteness over \(B\), and inertia and the lift generate densely.

Modulo \(q\) an ideal is just an ideal of \(O\), so
\(J'=(q,2^m)\), allowing \(2^\infty=0\). Use a split \(t=3\)
point, available for each sign by the same construction with roots
\(0,-8,-1\) and unramified twist. The **image** of the specialized
order in \(M_2(O)\) has colength
\(2+\min(v_2(q_E),m)\), by the basis \(I,X,E_{11},E_{12}\).
Changing lattices preserves this colength since conjugation has
determinant one on matrices. By (O) it is four on \(T\).
Now \(8\mid q_E\) forces \(m=2\). This use of the second distance
detects an ideal supported at the closed point which would be
invisible on inverting 2.

### Distinguishing the two leaves

For \(t=2\) take the exponent-three model with roots \(0,4u,v\).
Here \(v\equiv-1\bmod4\) by the choice of sign in the triples
(the other unit sign has exponent four). Exactly one close root
has derivative class 1 or 5. Move that root to zero and write
\(f=x(x^2+A x+B_0)\). Then \(A\equiv-v\equiv1\bmod4\),
and \(s=\sqrt{B_0}\) belongs to an unramified field with \(v_2(s)=1\).
A half of the point at zero is
\[
                      (s,s\sqrt{A+2s}).
\]
The tangent there passes through zero, or one can use the duplication
formula. This half is unramified, since \(A+2s\equiv1\bmod4\)
and a square root of \(1+4b\) is obtained from the separable
residue equation \(z^2+z=b\). Thus the corresponding line on
\(T/2T\) has \(D_\tau\)-eigenvalue 0. Indeed \(\tau\) fixes this
lift modulo 4. The isolated line is also stable under \(D_\tau\)
by (L), and has eigenvalue 1 by the trace.

At the one-leaf point (B) enlarges the isolated line, so the first
eigenvalue on the disk reduces to 1. Its reduction is constant
at every section through the closed point. Hence (B) again enlarges
the isolated line even when two leaves are unramified. This argument
uses inertia on a half of a point. Unramifiedness of the neighbouring
two-division alone would leave the ambiguity.

There is also a uniqueness statement over the base. The full trace
function on the group determines the order abstractly. Divide the
group algebra over \(B\) by the radical of the pairing
\((u,v)\mapsto \operatorname{tr}(uv)\) extended from that function.
The radical is the representation kernel since (A) spans the
generic matrix algebra. Thus a second realization on a free lattice
is generically conjugate, by lifting the matrix units to a basis.
At every height-one prime away from 2 the order is full. At \((2)\)
the residue field is \(k((S))\), where \(F\) has irreducible
polynomial \(T^2-ST+1\) by Eisenstein at \(S\) after shifting by 1.
In either case two stable lattices are homothetic locally. Scale one
inside the other with nonzero reduction and use irreducibility and
Nakayama. The local scalings are realized simultaneously by one
fraction since \(O[[S]]\) is factorial and only finitely many
valuations are nonzero. Free lattices are intersections of their
height-one localizations, by the same factorization applied to
coordinates. This proves uniqueness up to homothety on the disk.
The argument uses the trace **function**, including products of
group elements, not just an abstract one-variable base. \(\square\)

### Conductor and discrepancy

The centre \(B\) is already normal. For the noncommutative order
use the maximal overorder \(M\) on the free disk lattice. It is
unique here. At each height-one prime an overorder stabilizes the
lattice it generates from the original lattice, so by the preceding
argument it is contained in the localized \(M\). Intersect again.
The conductor below is the largest two-sided ideal of \(M\) in
\(\mathcal A_B\), specified by its scalar ideal \(\mathfrak f\).
The height-one saturation is the reflexive hull
\(\mathcal A_B^{**}=B I+B X+2M\), by (A). Explicitly
\[
 \begin{array}{ll}
 M/\mathcal A_B\simeq B/(2)\oplus B/(2J),&
 \mathfrak f=\operatorname{Ann}_B(M/\mathcal A_B)=2J,\\
 \operatorname{Fitt}_0^B(M/\mathcal A_B)=4J,&
 \mathcal A_B^{**}/\mathcal A_B\simeq B/J .
 \end{array}                                                       \tag{C}
\]
In particular the Fitting ideal of the last discrepancy is
\(J=\mathfrak f/2\). All formulas follow in the same four-element
matrix basis. At a split section \(J_E=(4)\), while the scalar
conductor specializes to \((8)\) and the full Fitting ideal to
\((16)\). On the elliptic lattice itself the pointwise conductor
in (O) is \((4)\). These operations involve different overorders.
The next calculation proves which index enters (9).

## The framed closure and its top Tor index

**Theorem (Split exceptional family and conormal index).**

For split two and \(e=24,\ n=3,4,6\), the fixed-extension framed
closure is flat Cohen–Macaulay of relative dimension four, with
smooth generic section. For the order (A), transported by twist,
\[
 (2^\gamma)
   = \operatorname{Fitt}_0^B(\mathcal A_B^{**}/\mathcal A_B)\,O
   = J_E=(4),\qquad \gamma=2.                                    \tag{G}
\]
Here extension of the ideal to \(O\) uses the elliptic section.
In contrast, the span of the ordinary equation differentials has
index \(2^5\) in its saturation.

For comparison, [Iyengar–Khare–Manning, Theorem 2.30 and
Propositions 4.1–4.2](sources/iyengar-khare-manning-2510.05418v2.pdf)
give a Fitting containment under their grade hypothesis and different
exponents \((n-1)w,w\) for the cotangent and congruence ideals of
generic two-row minors at a nonzero rank-one point of depth \(w\).
Our equations include the trace parameter and a nonfree order.
We compute the [top Tor map of (9)](HECKE_WATKINS_ADDITIVE.md#a-sufficient-local-inequality)
directly. Equality (G) is specific to this family.

### Equations

*Proof.* First work at exponent three. In a new frame use the same
letters \(X,Y,Z\) for variable matrices of traces \(r,2,0\)
respectively, so there are nine entries besides \(q\). Complete
at the zero matrices modulo \((2,q)\). Define \(R\) by
\[
 \begin{gathered}
 \det X=-q,\qquad \det Y=0,\qquad \operatorname{tr}(XY)=2r,\\
 \det Z=0,\qquad YZ=2Z,\quad ZY=0,\quad
 ZX=4Y,\quad XZ=rZ+4(2I-Y),\quad qZ=4Y(X-rI).                     \tag{R}
 \end{gathered}
\]
Write \(R_0\) for the first row alone without \(Z\).
These are identities in (A). On \(q\ne0\) the last equation
eliminates \(Z\), leaving precisely the first row. Indeed
\(X^2=rX+qI,\ Y^2=2Y,\ XY+YX=rY+2X\) by polarized
Cayley–Hamilton. Substitution gives all the other identities.

On \(z=Z_{12}\ne0\) use the unique lower unitriangular conjugation
\(g_w=\left(\begin{smallmatrix}1&0\\w&1\end{smallmatrix}\right)\)
writing the triple as \(g_w(X',Y',Z')g_w^{-1}\) with
\[
 Z'=zE_{12},\quad Y'=\begin{pmatrix}2&l\\0&0\end{pmatrix},\quad
 X'=\begin{pmatrix}r-4l/z&b\\8/z&4l/z\end{pmatrix},\quad
 H=q+(r-4l/z)4l/z-8b/z=0 .                                      \tag{Z}
\]
Indeed \(w=-Z_{11}/z\), then use \(Z'Y'=0,\ Z'X'=4Y'\)
and the traces. Substitution leaves only \(H\).
These eliminations can all be made in polynomial algebras over
\(B\) before localization at the closed point and completion.
There is an identical chart interchanging the axes. After inverting
2 these two charts cover, since \(\operatorname{tr}(ZX)=8\)
and \(Z\) is traceless of determinant zero. They are smooth in the
matrix variables over the base there by the \(b\)-derivative.
They give exactly the conjugates of (A). Indeed choose an eigenbasis
of \(Y\) with eigenvalues \(2,0\). Then \(Z\) is a nonzero multiple
of \(E_{12}\) and (Z) gives the assertion by rescaling.

### Flatness and the special fibre

It is important to keep the part over \(2=q=0\). We give the
argument before completion, localized at the indicated closed
point. Write a bar for reduction modulo 2. In \(\overline R_0\),
setting \(q=0\) gives two traceless nilpotents with zero product
trace. Set-theoretically they are proportional. In a basis with
the first nonzero matrix equal to \(E_{12}\), the other has zero
lower entry and then zero diagonal. This locus has dimension three
(two for a nonzero nilpotent, one for the multiple). Thus the first
three equations followed by \(q\) have height four in the regular
seven-dimensional ambient ring over \(k[[q]]\). They are a regular
sequence. In particular \(\overline R_0\) is Cohen–Macaulay of
dimension four with \(q\) regular, and \(R_0\) is flat over \(O\)
by the same argument including 2.

For \(m=2,3\) let \(D_m\) be the graded ring generated over \(k\)
by the entries of \(m\) matrices
\[
               u_i\begin{pmatrix}st&s^2\\t^2&st\end{pmatrix},
               \qquad 1\le i\le m,
\]
in independent variables \(u_i,s,t\). Use their localizations
at the vertex below. There is an exact sequence of \(\overline R\)-modules
\[
 0\longrightarrow \ker(D_3\to D_2)
   \longrightarrow\overline R\longrightarrow\overline R_0
   \longrightarrow0 ,                                            \tag{V}
\]
where the kernel is the ideal of the third matrix, acting via
the map from \(\overline R\) to \(D_3\) sending \(q\) to zero.
More precisely restriction to \(D_3\) identifies the ideal of
\(Z\) in \(\overline R\) with this kernel.

Here is a monomial verification including nilpotents. On terms
containing \(Z\) we may put \(q=r=0\) by \(qZ=0\) and \(r(0)\equiv0\)
modulo 2. Label the upper, diagonal and lower entries by \(0,1,2\).
For a pair of factors with at least one from \(Z\), (R) permits
every redistribution of their labels preserving their sum. For
distinct matrices the two products in both orders vanish, giving
the swaps at sums 1 and 3 and the three equal products at sum 2.
For two \(Z\)'s use the determinant. This connects all monomials
with given counts of the three matrices and given total label.
A unit of label can pass between two other factors via a chosen
\(Z\) factor, first sending from it if full and first receiving
otherwise. The resulting classes have distinct monomials in \(D_3\),
which proves (V).

For clarity, \(D_m\) is Cohen–Macaulay of dimension \(m+1\).
It is the full section ring of
\(\mathbf P^1\times\mathbf P^{m-1}\) with \(\mathcal O(2,1)\),
since every monomial of bidegree \((2n,n)\) factors into the
generators. To see the depth assertion, the degree \(n\) part of
the Čech complex on these generators after the initial ring term
computes the cohomology of \(\mathcal O(2n,n)\) on that product
by the standard affine cover. Global sections agree with the
initial term, including zero for negative \(n\). The cohomology
in degrees \(0<i<m\) vanishes. In the tensor product of the two
projective-space Čech complexes only degree zero can occur for
nonnegative twists, and only the two top degrees together can
contribute for negative twists (the top group may also vanish).
Equivalently the Laurent monomials in each complex survive only
with all exponents nonnegative or all strictly negative. Thus local
cohomology at the vertex vanishes below \(m+1\).
The depth lemma for \(D_3\to D_2\) now gives depth four for its
kernel, and (V) gives depth four for \(\overline R\).

Flatness holds on the \(q\)-open by \(R_0\) and on the \(z\)-open
by (Z), since \(H\bmod2=q\). These opens meet every associated
prime of \(\overline R\) in the sense that their union contains
them all. Indeed the kernel in (V) embeds in the domain \(D_3\)
where \(z\ne0\), and \(q\) is regular on the quotient.
If the 2-power torsion ideal of \(R\) were nonzero, its reduction
modulo 2 would be a nonzero submodule of \(\overline R\) by
Nakayama and saturation of that ideal. This contradicts flatness
on those opens. Thus \(R\) is flat and Cohen–Macaulay, also after
completion. The generic charts show reducedness, since the six
independent matrix eliminations there retain their Jacobian rank
in the completed ambient ring after inverting 2.

### Identification with the framed problem

The generic conjugacy check extends to the full group integrally.
Express each disk matrix in (A), writing its \(2J E_{12}\)
term using \(YX-rY\) and \(Z\). These two generators have just
the syzygy \(4(YX-rY)=qZ\), since \(q,4\) are a regular sequence.
Substitution is therefore a well-defined continuous \(B\)-linear
map (the finite module presentation is a compact quotient).
It respects multiplication by generic conjugacy and flatness.
It gives a continuous representation reducing to the identity
at the closed point, with the required determinant and traces.
Conversely \(S\) is a trace and \(X,Y,Z\) are in the integral
span of group elements over \(B\), so the framed map is surjective.

Every coefficient lift of the given type is generically conjugate
to its disk point by absolute irreducibility. The same expressions
therefore recover integral \(X,Y,Z\) satisfying (R), reducing to
zero for split residue by specialization of the scalar coefficients
at the elliptic section. Every coefficient point of (R) has the
given type by the signed disk. These points are dense in the
reduced flat ring. For example take four parameters modulo 2.
Completeness and Cohen–Macaulayness make the ring finite free over
the power series ring on their lifts (lift a basis modulo the
parameters and 2, using regularity for independence). Its generic
algebra is reduced and separable, so away from the discriminant
the finite fibres split over finite coefficient extensions. A
nonzero coordinate in a free basis and the discriminant can be
kept nonzero together on a small integral polydisk by successive
one-variable specialization. This gives density. Hence (R) is the
fixed-extension closure, stable under strict changes of frame.
This description by the closure also gives descent from unramified
coefficients. The same argument as for the three-cycle charts
gives the map from the potentially crystalline quotient.

### The integral top form

We explain how to read the Tor index from a rational differential
form. For a flat Cohen–Macaulay presentation \(R=P/I\) over \(O\)
of codimension \(a_0\) in a power series ring \(P\), write
\[
 \omega_R=\operatorname{Ext}^{a_0}_P(R,P)\otimes_P
                       \det\widehat\Omega_{P/O}.
\]
At a smooth generic section evaluate these forms on a basis of
the **saturated** integral tangent. The resulting fractional
ideal is \(2^{-\gamma}O\). Indeed take a free resolution of length
\(a_0\) by the depth formula. Its top kernel after tensoring with
the section is a saturated line in a free \(O\)-module. Every
functional on that line extends and lifts to the last dual free
module, hence comes from the displayed Ext module after fixing
ambient volume. At the generic section the Koszul comparison
identifies the line with the wedge of the conormal via the Tor map.
A generator goes to \(2^\gamma\) times a primitive wedge up to a
unit. Its dual, contracted against ambient volume, therefore gives
exactly the inverse factor on the tangent basis. In particular
on complete intersection charts the form used here is ambient
volume divided by the wedge of the equation differentials, with
no further rescaling.

Use \(\omega_0\) for this last form from the three equations
of \(R_0\) on the \(q\)-open. On the chart (Z) let \(\omega_z\)
be the form from \(H\) in coordinates \(q,z,w,l,b\). Up to sign,
\[
                    \omega_0=\frac4{z^2}\,\omega_z.                \tag{T}
\]
To check the transition use the entries
\(X_{11}=x,X_{12}=b,X_{21}=c_0,Y_{11}=y,Y_{12}=l,Y_{21}=p\).
Evaluate at \(w=0\). In the first row of (R) the pivot determinant
in \(b,y,x\) is \(\pm4c_0\) since \(y=2,p=0\).
The remaining coordinates are \(q,c_0,l,p\).
On (Z), \(c_0=8/z\) at \(w=0\) and
\(p=2w-lw^2\), so their volume in \(q,z,l,w\) has factor
\(\pm16/z^2\). This gives \(1/(2z)\) up to sign, whereas
eliminating \(b\) from \(H\) gives \(z/8\). The calculation holds
for every \(w\) by lower unitriangular conjugation, which translates
\(w\), preserves \(z\) and preserves the ambient volumes and
equations of \(R_0\). It suffices to do this over the polynomial
charts with 2 and \(q\) inverted. The identity extends on their
overlap by flatness. Interchanging axes gives the counterpart for
\(Z_{21}\).

Consequently, as a fractional module with this trivialization,
\[
                 \omega_R=\left(R+\sum_{i,j}R\,Z_{ij}/4\right)
                                  \omega_0 .                       \tag{U}
\]
Here are the extension details. Use the union of the \(q\)-open
and the two off-diagonal \(Z\)-opens. Its complement has codimension
at least two by (V), flatness and the covering after inverting 2.
Both \(R\) and \(\omega_R\) extend uniquely across that complement.
Indeed the latter is maximal Cohen–Macaulay by dualizing the free
resolution (Ext vanishes below the grade), also locally, so the
first two local cohomology groups with that support vanish for both.
The \(q\)-open is dense since on either chart (Z) after inverting 2
it is the complement of a regular parameter at \(q=0\) by the
\(b\)-pivot. On the \(q\)-open, \(Z/4=Y(X-rI)/q\) is integral.
On the other charts (T) makes each claimed generator regular.
Conversely for any \(h\omega_0\) regular, \(4h\) is integral on
the union, hence in \(R\). On the \(q\)-open it is divisible by 4.
But \(R/(4,Z)=R_0/4\) has \(q\) regular by the special-fibre
calculation and flatness. Thus \(4h\in(4,Z)\) globally, proving
(U). In particular dropping the entries of \(Z\) from the top
form computation need not give the right lattice.

### Evaluation and the ordinary Fitting test

At the section (B) the matrices are
\[
 X_E=\begin{pmatrix}r_E&q_E/2^j\\2^j&0\end{pmatrix},\qquad
 Y_E=2E_{11},\qquad Z_E=z_E E_{12},\qquad z_E=2^{3-j}.
\]
Use the trace arc with \(dq=2^j\) and fixed change of lattice
in (B), and infinitesimal conjugations by
\(E_{11}/2,E_{21}/2,E_{12}/2\). These four integral tangents
are saturated. Indeed the last two give unit variations of
\(Y_{21},Y_{12}\), the arc a unit variation of \(X_{12}\),
and the diagonal conjugation a unit variation of \(X_{21}\)
at \(j=1\) or \(Z_{12}\) at \(j=2\). These entries give a
triangular minor after ordering, since the arc fixes \(Y,Z,X_{21}\).
They agree with the saturation used for (S).

In \(q,z,w,l\) the four directions have determinant up to sign
\[
                  2^j\cdot(z_E/2)\cdot(1/2)\cdot1 .
\]
Indeed the lower conjugation translates \(w\) and the upper one
changes \(l\) by a unit. By (T) the value of \(\omega_0\) has
valuation \(j-3\), using \(1/(2z_E)\) in these coordinates,
even at \(q_E=0\) by continuation in (Z). Formula (U) adds
\(\min(0,v_2(z_E/4))=1-j\). The result is \(-2\) in both cases.
This proves (G) by the Tor comparison and (C).

For an explicit check on the competing interpretation of the
Fitting ideal, first eliminate \(q\) by \(\det X+q\) with unit
derivative. Its differential gives \(dq=0\bmod2\). All remaining
rows are even at the section. After dividing by 2, the rows from
\(\det Y,\operatorname{tr}(XY)-2r\) solve modulo 2 for
\(dy,dx\), respectively, with unit pivots. In fact the second is
\(dx+(q_E/2^{j+1})\,dp+2^{j-1}dl\) there. Write
\(N=Z_E/2\bmod2\), which is zero at \(j=1\) and \(E_{12}\)
at \(j=2\). The first column of
\[
                 dZ\,E_{11}+N\,dY=0
\]
from \(ZY=0\) supplies two more pivots on \(dZ_{11},dZ_{21}\).
Finally \(dZ\,(X_E/2)+N\,dX=0\) from \(ZX=4Y\) gives in its
upper left entry a pivot on \(dZ_{12}\) at \(j=1\) and on
\(dX_{21}\) at \(j=2\). These five independent rows exhaust
the generic conormal after elimination. Thus the zeroth Fitting
ideal of the saturated conormal modulo the equation rows is
\((2^5)\). Its valuation would overcount \(\gamma\) by three.

The unramified sign change and the twists to exponents four and
six identify the framed closures and their section maps by
multiplication by a scalar character. They preserve the generated
order and its lattice transitions. Hence all the index calculations
transport, with the original disk coordinates understood after
untwisting. \(\square\)

Combining (G) with [(S)](#the-fourth-direction-at-split-exceptional-points),
the cost \(c-\gamma\) is 1 or 2 for \(k=0\), and is 3 at \(t=2\)
and 2 at \(t=3\) for \(k=1\). In particular the two-leaf cases at
exponent three have cost 2 precisely for \((h,v)=(5,7),(7,3)\)
modulo 8, and cost 1 otherwise. The \(t=2\) exponent-six row still
exceeds the uniform target of 2 before any gain from pairing signs.
These are local costs. The global hypotheses in (9) and the
separate invariant calculation for cyclic image do not follow
from the local Tor index.

### Algebra checks

Run `gp -q -f research/arithmetic/hecke-slice-profiles/replay/watkins_family_order.gp`
from the repository root. The [GP checker](hecke-slice-profiles/replay/watkins_family_order.gp)
with PARI/GP 2.15.4 verified (R) on (Z) and the volume transition
up to sign by complementary minors over \(\mathbf Q(q,r,z,w,l)\),
rejecting a doubled \(Z\). For the 24 formal first jets with
\(j=1,2,\ q_E/2^{j+1}=0,1,2,\ r_E=0,4,\ r'=1,3\) it found
the six nonzero Smith factors of the Jacobian had valuations
\(0,1,1,1,1,1\), the four tangent columns were saturated and
\(\omega_0\) had valuation \(j-3\) on them. These are algebra
controls. No realization of the test jets by elliptic curves is
assumed, and the checks do not establish flatness or (U).

## The global bound at split exceptional two

Assume \(G_2=1,\ e=24,\ n=3,4,6\), so all two-torsion is
rational over \(\mathbf Q_2\). Use the same FM, local and
modularity inputs as in the
[three-cycle bounds](#global-consequences-and-remaining-rows).
Here \(t=2,3\) is the distance parameter of the roots,
\(s=s(E)\), and \(N_E=2^n M\). In both transitive cases \(M>1\)
and \(\epsilon=0\) in [(8)](HECKE_WATKINS_ADDITIVE.md#additive-reduction-at-two).
Indeed in the \(S_3\) case the quadratic resolvent splits at 2,
and in the cubic case there is no quadratic subfield. Thus the
auxiliary prime of (8) is available in either case.
[Allen, Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf#page=2)
uses \(2\parallel N_E\) and odd depth at every multiplicative prime.
Here both the comparison at \(2^n\) and the passage from one
extension to the two signs are needed.

**Theorem (Split exceptional bound for global S3).**

For global image \(S_3\), take \(\beta\) on the actual curve as
in [(9)](HECKE_WATKINS_ADDITIVE.md#a-sufficient-local-inequality)
and \(c\) from [(S)](#the-fourth-direction-at-split-exceptional-points).
Then
\[
             v_2(m_E)\ \ge\ s+\beta+4-c .
\]
In particular at \(t=2,\ n=6\) the bound is \(s+\beta-1\ge s\).
In every other split exceptional row it is at least \(s+\beta\).

*Proof.* First isolate the characteristic-two input common to
both global images. On a field-valued point of the special fibre
of (R), the dyadic trace and determinant are those of an unramified
pair \(\alpha,\alpha^{-1}\) after a coefficient extension, where
\(\alpha(F)+\alpha(F)^{-1}=S\). Indeed all traces are pulled
back from the disk by the [framed identification](#identification-with-the-framed-problem),
and (E) makes the disk representation unramified modulo 2.
All quadratic twists used here disappear on reduction. A local
invariant line exists even if the matrices on the new lattice
are ramified. Over an algebraic closure, if \(S\ne0\), diagonalize
Frobenius. Traces with and without Frobenius determine the two
diagonal entries of each group element as the two character
values. Applying this also to products forces every upper entry
times every lower entry to vanish. If \(S=0\), all matrices are
unipotent. In a basis with one nonidentity matrix \(I+E_{12}\),
its product with each other matrix has trace zero, forcing every
lower entry to vanish. The line in either argument is defined
over a finite extension. This also handles the part \(2=q=0\)
of (V).

Take the two **full** strict global problems \(D_\pm\) of
[the opposite-sign comparison](#matching-the-global-quotients).
Use (R) for the sign of \(E\), with the fixed scalar twist to
the correct exponent, and its unramified quadratic twist for
the other. The signed closures are quotients without local marks.
The unramified twist is the identity on the unrestricted framed
functor in characteristic two. Thus the reductions of these
global problems agree on all Artin rings, with their odd marks.

For finiteness of \(D_+/2\), a nonconstant curve would have
varying global trace by absolute irreducibility and monicity of
the marks. Apply the [unmarked FM propagation with unrestricted
odd places](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
using \(E\) as seed. FM Proposition 6.1(2) keeps the residue
absolutely irreducible. The seed construction of §7.4 and Lemmas
7.4–5 put the restricted trace on completed forms after base
change split at 2. It still varies by the monic trace-of-powers
identity. At every dyadic place the preceding unramified pair
has the same trace parameter \(S\). If it is constant, FM
Proposition 4.2 rules out the curve. Otherwise the two roots
are distinct over its function field after extension, both
specializing to 1. This is precisely the
[scalar-block exclusion](HECKE_WATKINS_LOCAL_DEFECT.md#the-split-imaginary-case-and-characteristic-two-support),
which only uses the pseudo on that field. In particular it does
not require a cyclic Frobenius on the elliptic lattice. This
proves finiteness for both signs.

By (G) both dyadic factors are flat Cohen–Macaulay of relative
dimension four. The equation count of (9), deferring odd signs
when \(U\) is empty, now gives finite flat cuts for both signs.
For clarity, the following generic check will also be used for
cyclic image. At a characteristic-zero point the local WD inertia
is irreducible. A stable line would itself be potentially crystalline
and give a WD line, so the Galois representation is absolutely
irreducible. It is odd, unramified outside the specified finite set,
with cyclotomic determinant and weights 0 and 1.
[FM, Theorem 1.1](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf)
and [Saito, Theorems 0–2](sources/saito-hilbert-0612077.pdf)
give weight two with the prescribed local representation and \(U_2=0\). Projective inertia
\(A_4\) excludes a CM induction, since it cannot preserve a pair
of lines. For infinitesimal points (R) factors through the
[potentially crystalline quotient, Kisin Theorem 1.2.2](https://people.math.harvard.edu/~kisin/dvifiles/licm.pdf#page=7). Restriction to a
crystalline extension and corestriction put the adjoint class
in \(H^1_f\) at 2. The [generic comparison](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
then applies unchanged at odd places, including the Swan bound,
depletion and [Newton–Thorne, Theorem 5.4(1)](https://arxiv.org/pdf/1912.11265#page=41).
Thus only changes of frame and any old-root marks remain. In the
full strict problems
the old spaces realize the whole quadratic root algebras even
at repeated roots. This gives the full Hecke surjections by
flatness, good traces and the marks. Their reductions match
on every odd-index operator as in (H).

Now (9) before the degree comparison gives
\[
                   e_{D_+}\ge s+1+\beta+2-c .
\]
The two WD extensions are distinct by irreducibility on inertia.
Consequently (P) adds one. At \(t=2,\ n=6\) the disk uses the
isolated-root leaf, \(j=1\), and (S) gives \(c=5\). Even for
\(\beta=1\) the two steps give \(s-1\) and then \(s\).
The extra factor comes from matching the global signs. The
fixed-extension index stays two. \(\square\)

## An integral functional for both signs

For cyclic image the weighted presentation controls the invariant
ring before passage to its torsion-free image. An isomorphism
modulo 2 before that passage need not survive it. Instead keep
the unramified sign as part of the integral local condition.

**Lemma (Cusp comparison with a sign variable).**

Let \(O\) be a finite unramified coefficient DVR over \(\mathbf Z_2\)
and \(A_0\) a finite \(O\)-algebra with \(a^2=1\) in \(A_0\).
Suppose the full Hecke order at the level of (8) maps to the
image of \(A_0\) in \(A_0[1/2]\), with the generic algebra a
product of packet fields. At \(a=1\) require dyadic representation
\(\pi_E\), at \(a=-1\) its distinct unramified quadratic twist.
Suppose the elliptic packet occurs once, with projector \(e_E\).
For any \(O\)-linear \(\Lambda:A_0\to O\) nonzero on \(e_E\)
after scalar extension,
\[
                 v_2(m_E)\ge -v_2\Lambda(e_E)-\epsilon .          \tag{I}
\]
Neither flatness of \(A_0\) nor membership of \(a\) in the Hecke
image is required.

*Proof.* The functional kills torsion. For a Hecke operator \(T\)
write \(\widetilde T\) for any lift of its image to \(A_0\).
The two integral functionals on the Hecke order
\[
            T\longmapsto\Lambda((1+a)\widetilde T),\qquad
            T\longmapsto\Lambda((a-1)\widetilde T)
\]
are supported on the respective signs and agree modulo 2.
To work over \(\mathbf Z_2\) compose both with the same integral
coordinate projection \(O\to\mathbf Z_2\) preserving the valuation
of \(\Lambda(e_E)\). Such a coordinate exists in any integral
basis since 2 is a uniformizer. Coefficient conjugation preserves
each dyadic type here. Indeed the first is that of the rational
elliptic form and the twisting character has values in
\(\{\pm1\}\). Thus the projected functionals still give forms
on the respective packets and their conjugates.

In their half-difference the elliptic coefficient is the chosen
coordinate of \(\Lambda(e_E)\). In (W) the two possible numerators
after division by two give precisely the same coordinate of
\(\Lambda(\widetilde T_m)\) or \(\Lambda(a\widetilde T_m)\),
according as \(j-h_i\) is even or odd. Both are integral at every
cusp. The dualizing and Néron comparisons in (P) prove (I).
\(\square\)

### Cyclic cubic image

**Theorem (Split exceptional bound for cyclic cubic image).**

Under the split exceptional hypotheses above, suppose the global
image on \(V=E[2]\) is cyclic cubic. Let \(U\) be **all** odd
additive primes, \(u=|U|\), and let \(R_{\rm odd}\) be the \(r\)
odd multiplicative primes. Write \(\mathcal S=U\cup R_{\rm odd}
\cup\{2,\infty\}\) and \(d=\dim H^1(G_{\mathbf Q,\mathcal S},V)\).
Then
\[
             v_2(m_E)\ \ge\ d+u-2\ \ge\ s+u-1\ \ge\ s .          \tag{J}
\]

*Proof.* The cyclic cubic field ramifies at some odd prime and
only in \(U\), so \(u\ge1\). Each multiplicative prime has trivial
residual image by the Tate description. We work directly on \(E\).
Selmer classes lie in the indicated cohomology space. The
[mod-four real class](HECKE_WATKINS_CYCLIC.md#which-class-directions-and-which-products)
belongs to it since the elliptic and Teichmüller representations
are unramified outside \(\mathcal S\). At infinity its plane
value \(v_++v_-\) misses the Kummer line \(v_-\), so \(s\le d-1\).

Use the [weighted presentation](HECKE_WATKINS_CYCLIC.md#the-weighted-presentation)
over \(O\), with the slice at an element of cubic inertia in
\(U\), the real factor, no equations at \(U\), and signed **new**
cones at \(R_{\rm odd}\). At two use the framed ring (R) for
the extension of \(E\), transported by the fixed twist, and
adjoin \(a=1+D\) with
\[
                         D(D+2)=0 .
\]
In matching the local representation with the global one,
multiply the former by the unramified character of Frobenius
value \(a\). This is a fixed-determinant condition with one
mark. Given that mark, untwisting recovers the original framed
quotient. The parameter \(D\) has weight zero. At the elliptic
section \(D=0\).

**Finiteness and packets.** Denote the weight-zero ring by \(A_0\).
It is generated by traces, odd marks and \(a\), by the two
projectors of the slicing element and the recovery just described.
Any special-fibre curve has \(D=0\), and lifts to matrices after
extension by the [rank-one factorization](HECKE_WATKINS_CYCLIC.md#finiteness-and-characteristic-zero).
Its global trace must vary, since the marks are monic. A globally
reducible generic trace would be constant by the same abelian
class field argument there. Indeed its characters are unramified
at 2 by the unramified pair above and of bounded conductor at the
finitely many odd places.

Here the distinct global characters coincide locally at 2, so
use **marked** FM propagation. For the seed impose the constant
pseudo at the distinguished dyadic place as in FM §7.4.
For our curve we need just a local invariant line at that place,
supplied by the matrix argument above even when \(S=0\).
To detail the application, the generic representation stays
absolutely irreducible on the first abelian two-extension.
A unique invariant line would descend, three or more lines
would force scalar restriction despite the distinct residual
characters there, and a permuted pair would force trace zero
on a quadratic coset containing elements of nonzero residual
trace. The last assertion uses disjointness from the cubic field.
The lattice generated by the orbit of a vector on the chosen
local line is full. Its reduction is generated by that vector,
so the reduced line is transverse. FM Proposition 6.1(3),(5)
preserves this property on restriction to the second field,
including at the transported marks. By Lemmas 7.4–5 we obtain
potential pro-modularity as in the cyclic proof. The same
scalar-block exclusion used for \(S_3\) now proves finiteness
of \(A_0\) over \(O\). These FM lines are auxiliary and do not
occur as variables in \(A_0\).

After inverting 2 the sign splits and has no infinitesimal
motion. The generic check in the \(S_3\) proof applies, with
no old-root marks. In particular there are no reducible
points, by dyadic irreducibility. The signed new eigenvalues at
odd multiplicative places force monodromy by purity. Only the
diagonal orbit survives in the slice. At an irreducible point
some upper and some lower entry are nonzero. On inverting their
product a weight-one unit trivializes each weight, so invariant
infinitesimal lifts lift to matrices with that unit fixed, as
in the cyclic proof. Hence the generic invariant algebra is a
product of fields. Full Hecke operators land in the integral
image of \(A_0\) by good traces, the odd signs and zero at \(U\)
and 2. The Hecke identities hold there by the packet comparison.
The elliptic factor occurs once. Its traces and marks are fixed
by the packet, and the dyadic representation distinguishes the
sign. This verifies the algebra hypotheses of (I).

**The weight-zero local form.** Use ten ambient variables at
2 for (R) before adjoining \(D\), namely \(q\) and three
independent entries per matrix. There are three weights of
each sign, all others zero. Replace the dyadic cone resolution
in the [integral functional](HECKE_WATKINS_CYCLIC.md#the-integral-functional)
by a homogeneous free resolution of (R) of length six.
Such a resolution exists by Cohen–Macaulayness and the depth
formula. At each step choose weight vectors lifting a basis of
the syzygy module modulo the maximal ideal by weight projection
in finite jets and Nakayama. Tensor with the Koszul complex
on \(D(D+2)\), the odd cone resolutions and the Koszul complex
on the remaining equations. The matched local factor has relative
dimension four. In the count (C2) its codimension is now \(6+1\)
in eleven variables. The relative count is unchanged since the
mark is already supplied in the local lifting problem and any
place of \(U\) gives the required surjectivity on \(H^2\).
In particular for \(b\) total ambient variables the complex has
length \(b-1\). Opposite variable counts agree, and the remaining
Koszul equations have total weight zero.

For the dyadic resolution use the top functional representing
\[
                         (Z_{11}/4)\,\omega_0                       \tag{L1}
\]
in the **global slicing basis**. It is integral by (U).
The ambient volume has weight zero, as does \(\omega_0\) by
its three invariant equations on the \(q\)-open. Thus the Ext
representative can be taken of weight zero by projection. We
check its exact value since projection could otherwise lose a
power of two. In (B) the reduction of \(2^{j-3}Z_E\) is a
nonzero rank-one nilpotent whose kernel and image are the line
towards the disk lattice. This is the isolated root at \(t=2\)
and the line to the other centre at \(t=3\). Both are binary.
The two slicing axes are conjugate nonbinary lines. Thus in
their basis the image vector and a covector killing it each
have both entries nonzero modulo 2. In particular
\(v_2((Z_E)_{11})=3-j\). Changing the frame acts by conjugation
on each matrix and preserves the volume up to a unit. Hence
(L1) evaluates on a saturated tangent basis with valuation
\[
                        (3-j)-2+(j-3)=-2 .
\]
At \(j=1\) even \(\omega_0\) suffices. At \(j=2\) it alone
would lose one power.

Tensor this top functional with the odd middle components and
the Koszul top projection. Taking weight zero and composing
with the Segre canonical class (C3) gives an integral
\(\Lambda:A_0\to O\). Indeed the resolutions on disjoint local
variables remain resolutions on base change to the ambient
power series ring. The defining ideals act null homotopically
on the tensor complex. Its fixed-weight homologies are finite
over \(A_0\), hence finite over \(O\). The Ext vanishing below
the relative dimension of the regular ambient ring of (C3)
therefore applies exactly as in the cyclic proof. This uses
neither regularity of the global cut at the closed point nor
flatness of its invariants.

**The sign factor on the projector.** Form the rectangular
matrix \(J_+\) at \(D=0\) in the remaining \(b-1\) variables.
Use the six saturated dyadic conormal rows, three divided pivot
rows per odd cone as in (C5), and the other equation differentials
with \(D\) fixed. Its \(b-2\) rows are independent generically
since the only tangent is the diagonal orbit. Write \(j_0\)
for the minimum valuation of its maximal minors. In the full
matrix the additional row is \(2\,dD\). Every nonzero maximal
minor therefore includes the \(D\)-column, and expansion in that
row gives **exactly** \(1+j_0\) for the new minimum, regardless
of how the matching equations depend on \(D\).

The orbit vector has entry ideal \((2)\) by the real calculation
in the cyclic proof. Its \(D\)-entry is zero. Comparing the
wedge with contraction by this orbit as in (C5) gives
\[
       -v_2\Lambda(e_E)
          =j_0+\underbrace{1}_{\text{sign}}
             +\underbrace{2}_{\text{dyadic form}}
             +\sum_{p\in R_{\rm odd}}a(p)
             -\underbrace{1}_{\text{orbit}} .                     \tag{L2}
\]
Indeed over the generic section the local resolution compares
with the Koszul complex on a transverse system. Expressed
relative to the saturated conormal wedge its dual numerator
has valuation \(-2\) by (L1) and the [top form comparison](#the-integral-top-form).
The odd pivot contributions are unchanged by (C4). In quotient
coordinates the weight powers cancel because the top functional
has weight zero. Thus the sign row contributes once, with no
change in the orbit correction.

Finally the binary nullity of \(J_+\) is at least
\[
             d+(r+u+2)+r-5-3r=d+u-r-3 .
\]
Use all plane classes, scalar characters supported on
\(-1,2,R_{\rm odd},U\) and the \(r\) odd marks, adjusting the
two off-diagonal coboundaries at the slice. The real equation
costs nothing in this tangent calculation. At 2 all trace-zero
cocycles have dimension nine because the action is trivial.
Requiring the saturated four-space costs at most five, and
then the local variables exist uniquely by the framed quotient
at fixed sign. At the odd cones impose the three divided rows
each. As \(J_+\) has one more column than rows,
\(j_0\ge d+u-r-4\). Substituting \(a(p)\ge1\) into (L2) and
applying (I) gives (J). In particular at \(u=1\) the sign row
pays for the last power even with the full five-dimensional
dyadic cost. \(\square\)

**Corollary (Watkins at split two with defect 24).**

With the stated inputs and [Tang v1 Theorem 1.1](HECKE_WATKINS_ADDITIVE.md)
for rational two-torsion, every \(E/\mathbf Q\) with \(G_2=1\)
and \(e=24\) satisfies \(2^{\operatorname{rank} E(\mathbf Q)}\mid m_E\).

Indeed if \(E(\mathbf Q)[2]=0\), the action on the three nonzero
points is transitive. The split bounds for \(S_3\) and \(C_3\)
then apply and \(s\) bounds the rank by Kummer theory. Otherwise
use Tang's rank statement. \(\square\)

### Two curves at the smallest odd budget

Both global images occur at \(t=2,\ n=6\) even with **two**
unramified leaves. Take \(E:y^2=-8f(-x/2)\) in the table.
The root columns refer to \(f\) before twisting.

| \(f\) | Close roots mod 32 | Isolated root mod 8 | \(\operatorname{disc}(f)/16\) | \(N_E\) | \(E(\mathbf Q)\) point |
|---|---|---:|---:|---:|---|
| \(x^3+x^2-52x-164\) | \(2,14\) | 7 | \(-431\) | \(64\cdot431\) | \((12,16)\) |
| \(x^3-31x-62\) | \(3,23\) | 6 | \(31^2\) | \(64\cdot31^2\) | \((-12,16)\) |

Both cubics have no root modulo 3. Their discriminants give
\(S_3\) and \(C_3\) respectively. At each displayed close root
the derivative has valuation two and the value has valuation at
least seven, so Hensel lifting gives the asserted residues.
The isolated roots lift simply. For close roots \(r_1,r_2\) and isolated
root \(r_*\), the product \(((r_2-r_1)/4)(r_*-r_1)\) gives
\(h=7\bmod8\) in both rows (\(3\cdot5\) and \(5\cdot3\)).
Twisting by \(-2\) preserves \(h\) and gives \(k=1\) in (S), proving the dyadic assertions by
the triples. The elliptic discriminant is \(2^{10}\operatorname{disc}(f)\).
At 431 the first curve has unit \(c_4=10048\) locally, hence
multiplicative reduction of depth one and \(\beta=1\).
At 31 the second has \(c_4=5952\) divisible by 31 and discriminant
valuation two, giving additive reduction with exponent two and
\(u=1\). There are no other odd bad primes. The displayed points
have nonzero local Kummer class. In the first row the difference
of the point's abscissa from the twisted isolated root has
valuation one, and in the second row either twisted close root
gives valuation one. Thus \(s\ge1\) in both examples, and both
points have infinite order since rational torsion has odd order.

## What is still missing

The [quaternionic comparison](HECKE_WATKINS_QUATERNIONIC.md)
gives the cyclic bound at split 2 with \(e=8,\ n=5,6\) using
geometric Breuil–Mézard and the stated comparison inputs.
It uses both possible plane ranks of the fourth direction.
The exact unmarked family order and projected Kummer cost at
defect eight are separate local questions.

For global \(S_3\) the remaining wild cases are quadratic local
image at \(e=24,\ n=3,4,6\), the order-eight types at five and
six, and the ramified quadratic blocks at seven and eight.
For the first group the split calculation completes (R) at
zero residual matrices. A nontrivial quadratic representation
requires checking the appropriate residual point and its tangent.
For example \(y^2=x^3+2x+1\) has unramified quadratic image and
exponent three. At its odd root \(r\),
\(f'(r)=3r^2+2\equiv5\bmod8\) is unramified as a square class.
Thus every divided inertia operator preserves the residual
Frobenius line. A full divided matrix algebra on the disk
lattice would force this unramified elliptic lattice to be
homothetic to it, a contradiction. Both extension signs are
covered by unramified twisting.
