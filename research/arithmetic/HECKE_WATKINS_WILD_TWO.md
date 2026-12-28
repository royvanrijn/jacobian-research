# Two-division at 2 and the first exceptional Watkins test

The exponent of 2 in the conductor already removes most of the
apparent wild cases for cyclic cubic image. There is a second
simplification at exponent three. Specifying the Weil extension
turns the compact calculation into one on **unoriented edges**.
For local \(S_3\) the resulting disk also gives an obstruction to a
uniform local bound. Its tangent can miss the Kummer line.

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
over the respective trace parameters are the same. This example does
not refute Watkins, or rule out an estimate that uses both
extensions together with a new cusp comparison.

## Global consequences and remaining rows

**Theorem (Watkins bounds in the three-cycle blocks).**

Use the inputs of the [additive comparison](HECKE_WATKINS_ADDITIVE.md),
[tame proof](HECKE_WATKINS_TAME_TWO.md) and, for cyclic image, the
[cyclic proof](HECKE_WATKINS_CYCLIC.md). Write \(s=s(E)\) for
the binary Selmer dimension and \(m_E\) for the modular degree.

1. For global \(S_3\) and \(e=24,\ n=3,4,6\) with local image
   \(C_3\) or \(S_3\),
   \[
                    v_2(m_E)\ge s+\beta-1-\delta .
   \]
   Here \(\beta\) is as in (9) on \(E\), and \(\delta=1\) only
   for the first line of (K), zero otherwise. Thus the sole loss
   for rank divisibility in this range is a possible one at
   \(\delta=\beta=1\).
2. For global cyclic cubic image with 2 inert, let \(u\) count
   **all** odd additive primes. Then
   \[
                       v_2(m_E)\ge s+u-1 .
   \]
   This includes the cubic and exceptional types and all their
   twists. There is no class group restriction.

*Proof.* First consider the exceptional cases. Work directly at
the target with its fixed sign, including when its local problem
has been transported by a quadratic twist. The unramified
quadratic ambiguity has been removed. The packet hypothesis of
[(8)](HECKE_WATKINS_ADDITIVE.md#additive-reduction-at-two)
is therefore the same for every coefficient point. In these
two blocks \(\epsilon=0\), since the local quadratic resolvent
is unramified and the global resolvent cannot be \(\mathbf Q(i)\).
For cyclic image the auxiliary prime is always available.

For global \(S_3\) use the
[global argument of the tame proof](HECKE_WATKINS_TAME_TWO.md#global-comparison-and-twisting).
Here are the checks for changing the dyadic factor. There is no
mark, the relative dimension is four, and with no odd additive
place the deferred odd sign is available as in (9). The special
pseudo is exactly the same crystalline pseudo or distinct
unramified pair in characteristic two by (E), including after
twisting. Consequently the FM seed and propagation followed by
the same compact exclusion give finite special fibre. The
characteristic-zero points are potentially crystalline of the
fixed type and \(U_2=0\). Infinitesimal adjoint classes are
crystalline by the finite-algebra condition above and restriction
and corestriction. No packet can be CM, since an induced pair of
lines would make the projective inertia image a subgroup of a
torus normalizer. Its finite subgroups are cyclic or dihedral,
excluding \(A_4\). Thus the non-CM case of the adjoint vanishing
in the [generic comparison](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
suffices. The unrestricted odd factors, old roots and trace
generation work unchanged, yielding the augmented Hecke
surjection by flatness. Applying (9) with (D) and (K) proves 1.

Now take global cyclic cubic image with 2 inert. The classification
leaves only \(e=3,6\) or \(e=24,\ n=3,4,6\). In the former cases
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

### What is still missing

For cyclic cubic image only **split** 2 remains beyond the earlier
bounds, at \((8,5),(8,6),(24,3),(24,4),(24,6)\), subject also
to [(7a)](HECKE_WATKINS_ADDITIVE.md#cyclic-image-with-additive-two-of-any-type).
The exponent-three calculation gives a trace disk at scalar
semisimplification. Its Frobenius is cyclic modulo the closed
point, whereas a split elliptic lattice has identity Frobenius.
The change of lattice cannot be suppressed. In fact the tame
matrix-basis criterion fails here. Take \(y^2=x^3+2x+1\)
with unramified quadratic image and exponent three. At its odd
root \(r\), \(f'(r)=3r^2+2\equiv5\bmod8\) is unramified as a
square class. Thus every divided inertia operator preserves the
residual Frobenius line. A full divided matrix algebra on the
disk lattice would force this unramified elliptic lattice to be
homothetic to it, a contradiction. Both extension signs are
covered by unramified twisting. The order and its framed lattice
space, integral top functional and saturated cost remain to be
determined for scalar semisimplification.

For global \(S_3\) one also needs the small-budget case in (K),
the order-eight types at 5 and 6, and the ramified quadratic
blocks at 7 and 8. At exponent three an argument using both
extensions must control the projected lattice at every cusp.
The equality of the two reductions in (E) alone gives no integral
sign projector.
