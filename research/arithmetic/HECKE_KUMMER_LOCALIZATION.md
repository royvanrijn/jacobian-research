# Localized Selmer spaces and the zero diagonal at 431

For the curves \(E,A\) of conductors \(431,228442499\), respectively,
use the [models, marking and Brauer generator](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
On the open of \(X=\operatorname{Kum}(E\times A)\) given by
\(z^2=F(x)H(u)\ne0\), a **binary pattern** specifies at each indicated
finite place the squareclass \(d\) and both Kummer classes
\[
  P\bmod 2E^d(\mathbb Q_v),\qquad Q\bmod 2A^d(\mathbb Q_v),
  \qquad d y^2=F(x),\quad d w^2=H(u),\quad z=dyw .
\]
Simultaneous negation has no effect. Count twists by absolute fundamental
discriminant. Put
\[
 k=\#\{p\in\{61,8689\}: d_p\text{ is a nonsquare unit class}\}.
\]

**Theorem (Binary approximation at both exceptional primes).**
Every binary pattern at \(61,8689\) with equal invariants occurs on
infinitely many distinct common twists of positive rank on both sides.
One can simultaneously approximate any real point. For each such
pattern there is a nonempty product of finite opens inside it on
which one can also prescribe arbitrary further precision.

| Local invariants | \(k\) | Number of pairs of patterns | Method |
|---|---:|---:|---|
| both zero | 0 | 2304 | marked rank one |
| both zero | 1 | 1152 | switching on the cubic pencil |
| both zero | 2 | 144 | marked rank one |
| both \(1/2\) | 2 | 16 | marked rank one, also [full approximation](HECKE_KUMMER_DIAGONAL.md) |

For even \(k\), the rank-one construction allows **arbitrary additional
finite binary data** whenever both Selmer parities are odd. For odd
\(k\), even having both ranks positive has density zero. The distinction
comes from the local planes, before any higher pairing is considered.
We give explicit disks for the switch and a simultaneous extension at
additional primes below. Full density in the Brauer–Manin set remains
open here.

## The local planes and the parity test

Use the common module \(V=E[2]=A[2]\), with Weil form \(e\).
Write \(U_v,W_v\subset H^1(\mathbb Q_v,V)\) for the two local Kummer
images. They are self-annihilating for the same Tate pairing.
Outside the exceptional pair they coincide by the vanishing for
**all** local pairs in the [proof of (10)](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set).
Indeed a pairing zero on the two images places each in the other's
annihilator. This applies also at either exceptional prime unless the
twist is a nonsquare unit. In the case \(v_p(u+r)=1\) on a unit
twist, \(H(u)/(u+r)^2\) reduces to the nonsquare \(-3r+5/4\).

At either prime the two images have dimension two by local splitting
and odd residue characteristic. In the nonsquare unit case, the pairing
in binary units is the product of two nonzero linear functionals
\[
      e_p(P)= [d(x-\alpha_*)\text{ nonsquare}],\qquad
      v_p(Q)=\operatorname{ord}_p(u-\beta_i)\bmod 2
             \quad(i\ne *) .                                          \tag{1}
\]
Here \(*\) denotes the starred root, and either of the two close
roots can be used in the second coordinate. These are components of
the Kummer triples and their valuation or unit characters. Nonvanishing
follows from the examples in (10). Thus the intersection is a line.
There are \(3\cdot16+12=60\) zero patterns and four nonzero patterns
at each prime.

Use the global quadratic refinements for \(E[2]\) of
[Klagsbrun–Mazur–Rubin, Proposition 2.4, proof of Theorem 3.9, Lemmas 5.2 and 5.4](https://arxiv.org/pdf/1111.2321#page=7)
(KMR). They make all \(U_v\) totally singular on every twist. They
also make all \(W_v\) totally singular. At an exceptional prime the
refinements for the two curves have the same polar pairing and agree
on two common planes, those of the trivial and a ramified twist.
These planes span. The former for \(E\) is unramified, while on a
ramified twist the three nonzero rational local two-torsion points
give three distinct nonzero inertia vectors. In fact for a point
over root \(i\) the two other entries of its descent triple are
\(d(\alpha_i-\alpha_j)\), of odd valuation. Thus the difference
of the refinements is a linear form vanishing everywhere.

For a finite set \(T\) containing both primes put
\[
 D_T=\bigoplus_{v\in T}H^1(\mathbb Q_v,V),\qquad
 U=\bigoplus U_v,\quad W=\bigoplus W_v,\quad I=U\cap W,\quad
 m=\dim U=\tfrac12\dim D_T .
\]
Use the orthogonal sum quadratic form. Write \(R\) for the global
space with common Selmer conditions away from \(T\) and no condition
on \(T\), \(L=\operatorname{loc}_T R\) and
\(h=\dim\ker(\operatorname{loc}_T|_R)\).
Then \(L\) is a totally singular Lagrangian by reciprocity and
Poitou–Tate duality. In the proof of KMR Theorem 3.9 one can first
include all remaining bad, dyadic, infinite and twisting places,
then intersect with the conditions at the added places and project.
This is orthogonal reduction by their direct sum \(J\). For any
singular Lagrangian \(Z\), the image of \(Z\cap J^\perp\) modulo
\(J\) has dimension \(\dim Z-\dim J\), by duality and subtraction
of \(\dim(Z\cap J)\). This proves the assertion even with strict kernel.

Write \(S_E,S_A\) for the individual two-Selmer spaces. Then
\[
 n_E=h+\dim(L\cap U),\quad n_A=h+\dim(L\cap W),\quad
 n_E-n_A\equiv m-\dim I=k\pmod2.                                   \tag{2}
\]
The congruence is KMR Proposition 2.4. The localization in
\(D_T/I\) is \((L+I)/I\). If the relaxation uses only \(U+W\)
at \(T\), its quotient image is instead
\[
              ((L\cap I^\perp)+I)/I\ \subset I^\perp/I .
\]
The latter is a singular Lagrangian in dimension \(2k\). The common
global kernel for this reduction is \(S_E\cap S_A\) of dimension
\(h+\dim(L\cap I)\). Both conventions will be determined by the law below.

For the individual parities use [P11.1, proof and sign count](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex).
Both base curves are ordinary at two (their integral models have
\(a_1=1\)), semistable of odd squarefree conductor, and have full
binary image. Thus \(b_i=n_i\bmod2\) is given by
\((-1)^{b_i}=w(i^d)\). When the real sign is prescribed and 431
is free, varying the unramified character at 431 flips \(b_E\).
If 431 is prescribed instead, one can vary the real sign. Local
families have positive density by the squarefree sieve there.
By the individual law in P11.1, outside a set of density zero both
two-primary Selmer coranks equal their respective parities. In
particular, for odd \(k\) at least one rank is zero on a density-one
subset of that family. This conclusion needs no finiteness theorem.

## The distribution with localization retained

**Theorem (Relaxed image and strict dimension).**
Fix local twists at \(T,2,431,\infty\), in any nonempty family.
For each totally singular Lagrangian \(L_0\subset D_T\) put
\(b=b_E-\dim(L_0\cap U)\bmod2\). The limiting mass is
\[
 \Pr(L=L_0,h=s)\ \longrightarrow\
 2^{-m(m-1)/2-ms}\,p_b(s),\qquad
 p_b(s)=
 \frac{\mathbf 1_{s\equiv b\bmod 2}\,2^{-s(s-1)/2}
             \prod_{i\ge1}(1-2^{1-2i})}{\prod_{i=1}^{s}(1-2^{-i})}.
                                                                    \tag{3}
\]
Together with (2) this gives both individual dimensions and the
localized space in either quotient. For the exceptional pair alone
\(m=4\), so each allowable plane at strict dimension \(s\) has
weight \(2^{-6-4s}p_b(s)\), where the plane here has dimension four.

For a smaller table use the relaxation to \(U+W\). Put
\(L'=((L\cap I^\perp)+I)/I,\ U'=U/I,\ W'=W/I\) and
\(s'=\dim(S_E\cap S_A)\). Formula (3) holds verbatim for these
data with \(m\) replaced by \(k\), and
\[
             (n_E,n_A)=(s',s')+
            (\dim(L'\cap U'),\dim(L'\cap W')) .
\]
For \(k=0\) the quotient is zero. For \(k=1\) either axis
has weight \(2^{-s'}p_b(s')\). For \(k=2\) each of the following
six planes has weight \(2^{-1-2s'}p_b(s')\), with
\(b=b_E-\dim(L'\cap U')\bmod 2\).

| Plane | Increments to \((s',s')\) | Number |
|---|---|---:|
| \(U'\) or \(W'\) | \((2,0)\) or \((0,2)\) | 2 |
| A line in \(U'\) plus its annihilator in \(W'\) | \((1,1)\) | 3 |
| Graph of the nonzero alternating form on \(U'\) | \((0,0)\) | 1 |

Indeed identify \(W'\) with the dual of \(U'\) by the pairing.
A plane transverse to \(W'\) is the graph of an alternating form.
A plane meeting \(W'\) in a line projects to its annihilator, and
singularity forces the other component of a lift into that line.

The essential count specifies **each** localization vector of an
independent tuple before testing the conditions at the varying primes.
For any fixed \(a\) and \(z_1,\ldots,z_a\in D_T\) spanning a totally
singular space, we will prove
\[
 \mathbb E\#\{(x_i)\text{ independent in }R:
               \operatorname{loc}_T x_i=z_i\}
          \ \longrightarrow\ 2^{a(a+1)/2-ma}.                      \tag{4}
\]
Other tuples of targets are impossible by reciprocity. Repetitions
and zeros among the targets in (4) are allowed.

### The old restrictions are onto

Use [Smith I, v2](https://arxiv.org/pdf/2207.05674v2)
and [Smith II, v2](https://arxiv.org/pdf/2207.05143v2).
We detail the modification to II, Proposition 7.7. Its stated
subset version for an individual Kummer condition alone does not
permit relaxed parameters outside that condition.

Take \(K=\mathbb Q(V)\) and an unpacked starting tuple
\((K/\mathbb Q,\Sigma,2)\) by I, Proposition 3.12 with \(\Sigma\)
containing all the fixed places. Work separately with every resulting
choice of local twists. Use the grids of
[the local St Petersburg calculation](HECKE_ST_PETERSBURG_LOCAL.md#holding-the-payoffs-fixed-in-the-selmer-calculation)
with \(\Sigma\) in place of \(V_0\). Here only an \(o(1)\) exceptional
set is needed. To specify the adaptation, fix the sign and the part
of the squarefree parameter supported on \(\Sigma\). Absolute
discriminant then differs from the remaining squarefree product by
a constant factor. The interval partition, occurrence bounds and
exclusion of a possible exceptional field there apply unchanged to
this positive-density subfamily by division by its density. The
local restrictions are constant after specifying the moving
Frobenius classes since the corresponding quadratic fields belong to
\(K(\Sigma)\). The counting of algebraic lifts gives the uniform
product measure on each box. The proof of (18)–(19) uses only the
fixed starting tuple and the intervals, so for \(l=\log\log X\)
and \(s_0\sim l\) primes outside \(\Sigma\) the two character errors
in II, Notation 6.2 are \(O(\exp(-l^5))\). Each element of
\(G=\operatorname{Gal}(K(\Sigma)/\mathbb Q)\) occurs among the
representatives \(\sigma_j\) at least \(s_0/(2|G|)\) times at large
positions. There are \(o(s_0)\) small and medium positions. Retain
also the early and late identity sets there. We first prove the
limits on any sequence of retained boxes.

Use the parameterization I (4.2)–(4.3), II §5.2, for one copy,
\[
 M=H^1_{\Sigma}(\mathbb Q,V)\ \oplus\ \bigoplus_j V^{\sigma_j},
 \qquad x=\phi+\sum_j B_j(n_j),
\]
where the old classes are unramified outside \(\Sigma\), and \(B_j\)
is the chosen ramification section. The restrictions on \(\Sigma\)
are fixed linear functions of these parameters by I, Definition 3.10.
They map **onto** \(D_\Sigma\) before imposing any local conditions.

Indeed all global \(V\)-classes together map onto \(D_\Sigma\).
In the cubic root field, \(H^1(V)\) is the square-norm part of
squareclasses by the split permutation module and Kummer theory.
Approximate any local representatives in that field by weak
approximation, then multiply by the rational norm to make the norm
a square. This preserves the given local squareclasses. Decompose
the resulting class using ramification sections at the finitely
many primes needed. Each section can be replaced, for the old
restrictions, by a grid section with the same Frobenius in \(G\),
by I, Definitions 3.6 and 3.10. Repeated entries can be added.

Moreover the old localization alone is injective. Its kernel pairs
by reciprocity with every \(B_j(n)\) to give zero at \(j\), so its
unramified value in the coinvariants of \(\sigma_j\) is zero by
local duality. An old cocycle factors through \(G\), since over
\(K\) it is a homomorphism unramified outside \(\Sigma\).
All elements occur, so it vanishes on \(G_K\), and
\(H^1(S_3,V)=0\) by the normal subgroup of order three. The old
image is Lagrangian as in KMR. Consequently the old summand has
dimension \(m_\Sigma=\tfrac12\dim D_\Sigma\).

### Counting through the moving conditions

Put \(\mathcal R=\bigoplus_j ((V^a)^\vee)^{\sigma_j}\), the Fourier
variables dual to the moving coinvariants. Impose \(z_i\) at \(T\)
and the common conditions on \(\Sigma\setminus T\).
Surjectivity gives an affine slice of \(M^a\) of size
\[
  2^{a m_\Sigma}|\mathcal R|\,2^{-a(m_\Sigma+m)}
           =2^{-am}|\mathcal R|.
\]
Independence among solutions is exactly full ramification in II,
Definition 5.2. A proper ramification submodule of \(V^a\) is killed
by a nonzero binary row by simplicity and
\(\operatorname{End}_{S_3}V=\mathbb F_2\). That combination of the
inertia vectors is constant and invariant, hence zero. For a solution
the remaining old class has zero coinvariants at every \(\sigma_j\)
by II (5.2), so is zero by the preceding argument. Conversely a
relation kills all the corresponding inertia differences.

For clarity, the following count also works for **any subset** of
the slice with the main term multiplied by its relative size and
an additive \(o_a(1)\). Sum the moving indicators by II §5.3,
using \(a\) copies of the \(E\)-module. Each pair of parameter and
Fourier vector contributes the phase from (5.2) divided by
\(|\mathcal R|\). The ignorable pairs of II, Definition 6.1
contribute \(o_a(1)\) in total by (19) of the local St Petersburg
proof, even using the trivial \(\exp(O_a(s_0))\) count. The line
variation in II, Proposition 5.4 uses (5.2) with the old term constant
in the varying primes. It requires no old Selmer condition.

Here are details controlling atypical full parameters without using
a bound for a different Selmer structure. For full ramification,
II, Proposition 6.8 bounds the number of unignorable Fourier vectors
per parameter by
\(O_a(1)2^{2a\#(\mathrm{small}\,\cup\,\mathrm{medium})}
=\exp(o_a(s_0))\), since the large-position quotient is zero.
Except on an exponentially small fraction, every inertia value
in \(V^a\) occurs at least three times at large identity positions.
This follows before slicing from the independent uniform choices
at \(\gg s_0\) positions and survives the fixed codimension.
These repetitions force full ramification even on large non-pariah
positions in II, Definition 6.3, by taking two other copies of each
value. Thus the loss among unignorable full parameters is negligible.

For the typical parameters, II, Proposition 6.6 gives exactly
\(r_j=\Gamma n_j\) with \(\Gamma\) an equivariant alternating map
\(V^a\to (V^a)^\vee\). Indeed the differences determine \(r_j\)
up to a common invariant, which is zero. Conversely such maps make
every interaction (6.1) vanish, and all are distinct on these
parameters. They are symmetric binary matrices of copies of \(e\),
numbering \(2^{a(a+1)/2}\).

Each resulting phase is \(+1\). For a diagonal entry, at a moving
prime subtract from \(x_i\) the Kummer class of its inertia vector,
a local two-torsion point on the ramified twist. This class has that
inertia since twisting acts by negation on a half of the point.
The remainder is unramified with Frobenius value (5.2). Both summands
are singular for the same KMR form, one by the twist and one by
good reduction before twisting. Thus the quadratic value on \(x_i\)
is their local pairing, exactly (5.2) evaluated against \(e(n_{i,j},-)\).
The sum of these values vanishes by global quadratic reciprocity,
since the old values sum to zero by the hypothesis on \(z_i\).
This is the diagonal calculation of II, Proposition 7.4 with the
old sum retained. Polarizing gives the same conclusion for each
symmetric off-diagonal pair, using singularity of the **span**.
This proves (4) and its subset version on retained boxes. For (4)
over the whole family, \(\dim R\le n_E+m\) by localization, so
the exceptional set is negligible by the next moment in II,
Theorem 2.6, with both Tamagawa ratios one as in P11.1.

### Inversion with a prescribed basis

Prescribe a basis of \(L_0\) followed by \(a\) zeros in (4).
The count is zero unless \(L=L_0\), when it equals
\(2^{mh}J_a(h)\), with \(J_a(h)=\prod_{j<a}(2^h-2^j)\) starting
at \(j=0\). Its limiting mean is \(2^{-m(m-1)/2+a(a+1)/2}\).
These identities also give tightness and uniform integrability on
any sequence of retained boxes, by summing over the finite list of
\(L_0\) and using the next moment. For any subsequential limit
multiply the mass at \((L_0,s)\) by \(2^{ms+m(m-1)/2}\). The
resulting probability law has parity \(b\) and moments
\(\mathbb E J_a=2^{a(a+1)/2}\). These are the moments of \(p_b\)
by counting independent radical tuples for a uniform alternating
matrix, as in [the moment inversion](HECKE_ST_PETERSBURG_LOCAL.md#determining-the-distribution).

For uniqueness even with signed weights used below, any coefficients
of size \(O(2^{-s(s-1)/2+O(s)})\) on one parity with all polynomial
moments in \(2^s\) zero give an entire generating function vanishing
at \(\pm2^j\), \(j\ge0\). On radius \(2^r\) its maximum has base-two
log at most \(r^2/2+O(r)\), whereas Jensen's formula after removal
of an initial zero gives at least \(r(r+1)+O(r)\) unless identically
zero. The needed probability bound follows by taking \(a=s\).
This proves (3) uniformly on the boxes, hence after summation.
As a check, for \(m=1\) either singular line has weight
\(2^{-s}p_b(s)\), giving the neighboring-dimension law of
[the one-prime comparison](HECKE_JOINT_PRIMARY.md#the-two-possibilities-at-13).

For the smaller table apply (4) to prescribed vectors in
\(I^\perp/I\), summing over all \(2^{a(m-k)}\) lifts in
\(I^\perp\). Singularity of the span is unchanged. This gives
exactly (4) with \(k\) in place of \(m\). The same inversion
applies since the strict kernel for this map is \(S_E\cap S_A\).

## Prescribing both rational lines

**Theorem (Marked first pairings and rank one).**
Given \(L_0,s\) of positive mass, use a fixed basis of \(L_0\)
adapted to its intersections with \(U,W\), choose uniform lifts
to \(R\) and append a uniform ordered basis of the strict kernel.
In these labels the two first Cassels–Tate forms on \(S_E,S_A\)
are asymptotically independent uniform alternating forms.
Consequently if \(b_E=b_A=1\), every pair \(x\in U,y\in W\) with
\(\langle x,y\rangle_T=0\) occurs as the localizations of the
nonzero rational Kummer classes on a set of twists of positive
natural density with both ranks one. This includes prescribed zero
localizations. More precisely we exhibit a positive-density subset
on which both first radicals are lines. We do not compute the
density of all twists giving the prescription.

### The difference on the intersection

Write \(H_0=S_E\cap S_A\). The first forms \(b'_E,b'_A\) are
alternating with radicals the respective images of four-Selmer
under doubling, by [Morgan–Smith, Theorem 1.3, Example 1.4 and §3](https://arxiv.org/pdf/2103.08530v3)
and the alternating structure in P11.1. On \(H_0\) their sum \(B\)
is fixed in a grid class. Here are the details needed when neither
Selmer space contains the other.

By the [four-congruence](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499)
identify the four-torsions and write
\(Z(g)=(\rho_A(g)\rho_E(g)^{-1}-1)/4\bmod 2\) in compatible
eight-torsion bases. This cocycle is unchanged by twisting.
As in [the difference calculation](HECKE_JOINT_PRIMARY.md#a-form-visible-before-the-higher-lifts),
\[
 B(v,w)=B_\Sigma(v,w)+\sum_j e(Z(\sigma_j)n_{v,j},n_{w,j}).          \tag{5}
\]
In Morgan–Smith Definition 3.2 the global cochains for the common
four-torsion sequence cancel. At each old place take lifts of the
common local class of \(v\) to the two level-four conditions.
The difference comes from \(H^1(V)\), and its pairing with the
localization of \(w\) is independent of the choices. Changing a
lift adds a class in the corresponding binary condition, and the
connecting ambiguity from invariant torsion lies in both. Each
condition annihilates \(w\). Thus the result is bilinear on the
local intersection, also at primes where the two conditions differ.
This gives \(B_\Sigma\). Away from the old and moving places both
lifts can be unramified. At a moving place take the two coboundaries
of fourth roots of the same invariant two-torsion point \(n_{v,j}\)
in the chosen bases. The difference is unramified with Frobenius
\(Z(\sigma_j)n_{v,j}\) in coinvariants, giving (5). The cocycle
factors through \(G\) by its restriction to \(G_K\). All the
entries on the right are fixed functions of the parameters on
the box, and the relaxed space itself is fixed on each initial
grid class by (5.2) of II and I, Proposition 4.8.

Some \(\sigma\) over the identity of \(S_3\) has \(Z(\sigma)=1\)
(the identity matrix). Take the cube of Frobenius at 19. The
traces \(7,3\) are odd and differ by four. In
\(M^3=(a^2-19)M-19a\,1\) the first terms agree modulo eight
because the coefficient is even and equal modulo eight, and
the last terms differ by four times the identity. The residual
cube is the identity.

Test (5) with any nonzero binary linear combination of upper
triangular entries on the lifts of the basis of \(L_0\cap I\)
and the first \(t\) strict vectors. Use (4) with the entire basis
of \(L_0\), then \(t+a\) zeros for any fixed \(a\ge0\). The signed
mean count tends to zero. Indeed use the subset version separately
for the two signs. On the parameter slice the sign exponent is a
quadratic polynomial. For its old terms extend the bilinear forms
linearly in each variable off the local intersections if needed.
They have bounded polar rank. Each of the \(\gg s_0\) positions
with the preceding \(\sigma\) contributes a nonzero polar block on
disjoint free variables by the chosen nonzero coefficient. Imposing
the slice reduces polar rank by at most twice its codimension.
Thus the sign mean tends to zero by the binary quadratic sum bound
\(2^{-\operatorname{rank}/2}\), obtained by squaring and summing
over differences.

If the limiting signed masses at \((L_0,s)\) for this test on a
uniform basis are \(c_s\), zero for \(s<t\), we have
\[
 \sum_{s\ge t} c_s 2^{ms}J_t(s)
       \prod_{j=t}^{t+a-1}(2^s-2^j)=0
                   \quad(a\ge0).
\]
Here a basis truncated after \(t\) strict vectors is uniform among
such partial frames. Uniform integrability follows as before.
By (3) the signed coefficients obey the bound for Jensen's argument,
and the polynomials are monic of successive degrees. Thus \(c_s=0\)
for every \(s\). Take \(t=s\) for each desired dimension. Fourier
inversion gives uniform \(B\) on \(H_0\) conditional on \(L_0,s\).

### The two forms given their difference

We use the [restricted simultaneous grid test (6)–(7)](HECKE_JOINT_PRIMARY.md#a-restricted-simultaneous-grid-test)
only at step one. This internal extension of the Smith I test
is an input to the proof. A marginal law for each curve would
not suffice. To check its projections, on bounded \(h\) use the
same count with a full basis of the relaxed space. The subset
missing any inertia pattern in either the early or late identity
positions, or having fewer than \(\lceil 2\log l\rceil\) copies,
has proportion \(o(1)\) before slicing by the binomial bound,
hence also afterwards. By (4) in its subset form the probability
of even one such basis tends to zero, summing over the finitely
many \(L_0,h\) under consideration. The grid sizes and relative
class sizes required in I, Definition 4.19(1)–(3) hold off
negligible mass as in [the higher-layer check](HECKE_ST_PETERSBURG_LOCAL.md#higher-layers).
There are no invariant vectors, both modules are alternating,
and the initial ranks are bounded here.

Thus the prefix can vanish on the entire relaxed space and at
two late positions we can realize \(v\mapsto f(v)u_1\) and
\(v\mapsto g(v)u_2\) for arbitrary linear functionals on \(R\)
with \(e(u_1,u_2)=1\). Their restrictions work simultaneously,
with first map of rank at most one on each factor. The test gives
invariance up to \(o(1)\) under adding the restrictions of
\(f\wedge g\) to the two forms, in mass relative to each initial
class. These translations span all pairs of forms agreeing on
\(H_0\). Indeed extend a basis of the intersection separately
to both spaces, take the union and complete to a basis of \(R\).
An agreeing pair extends by filling all unspecified entries with
zero. The action is therefore transitive on pairs with any fixed
difference on \(H_0\). The uniform difference just proved gives
uniform mass on all pairs since the fibres have equal size.
This establishes the asserted joint limit in the stated labels.

### From radicals to points

The span of \(x,y\) is totally singular precisely under the stated
pairing condition. It extends to some \(L_0\) by splitting off
hyperbolic planes. Choose \(s=2\) or \(3\) of the parity in (3).
Both individual dimensions are odd by (2). In the labelled spaces
one can lift each target to a nonzero vector, using a strict vector
for zero. On each quotient by the selected line choose a symplectic
form and pull back. The two forms occur with positive limiting
probability. Equivalently one can use the basis-independent event
that both radicals are lines with the stated localizations. Its
limiting conditional mass is the fraction of all form pairs with
that property, strictly positive by the construction.

For either curve the infinite two-primary Selmer corank is then
at most one and has odd parity, hence equals one. Apply
[the all-prime low-corank converse, Theorem 1.1 at two](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
as accepted in the project. The rank is one. The rational binary
image lies in the radical, and has dimension one because there
is no rational two-torsion. This proves the claim without requiring
a distribution of later marked forms. At the two exceptional
primes the pairing condition is exactly equality of the invariants.
All other fixed local pairs contribute zero.

## Changing just one local squareclass

**Proposition (Cubic switch).**
Let \(p,q\) in either order be \(61,8689\). At \(p\) prescribe a
zero pattern with \(d_p=D=-101\) modulo squares. At \(q\) prescribe
any pattern with \(d_q\) a square or ramified. There is a product
of opens in the closure of rational chart points with these patterns.
At \(p\) it contains the full disks described below. At \(q\) it
contains a nonempty open near the pair of two-torsion representatives.

One can add any finite list of primes \(\ell>9000\) with ramified
twists, prescribing any two binary classes at each provided at least
one of the two is nonzero there. At each such prime one obtains a
nonempty open as at \(q\). These extra-prime hypotheses suffice for
the construction. We have no necessity assertion about them.

Use \(F,H,r\) and the [pencil](HECKE_KUMMER_DIAGONAL.md#the-cubic-and-infinitely-many-twists)
\[
 C_t:\ H(u)=t^2F(x),\quad t=w/y,\quad B_R=[3R-\mathcal O_{C_t}(1)],
 \qquad R\longmapsto R+j B_R .                                      \tag{6}
\]
Here \(R=(x,u)\) denotes a point of the smooth cubic. Formula (6)
is defined over the rationals for each integer \(j\), using the
degree-one class of the result. It is the map \(N_{1+3j}\) of the
diagonal argument. The resulting chart coordinate is \(z=tF(x)\).
We will take limits on smooth local cubics, keeping the **same**
integer at every place.

### Starting near torsion

On both curves at \(q\), each class is represented by a unique
two-torsion point, allowing the origin. For a ramified twist this
follows from the valuation vectors of the three torsion triples,
since all root differences on the second side have even valuation.
For the square twist, the two differences from the starred root
are nonsquares and the difference between the others is square
at either prime, by the root table in (10). Thus all three nonzero
torsion points have nonzero Kummer class. The matching preserves
these squareclasses by (9) of the Brauer calculation. At any extra
\(\ell\) the same representation by torsion holds. The original
curves have good reduction, so inertia acts by negation on the
two-primary torsion of the ramified twist. Hence all local
two-primary torsion is killed by two.

At \(p\) start on a **ramified** twist with pair of torsion points
over a specified root of \(F\) and the simple root of \(H\).
This makes \(k=0\). Prescribe the other local data unchanged and
choose the character at 431 to make both parities odd. The marked
theorem gives a single global twist and nontorsion points with
these binary classes.

The closure of their independent odd multiples contains products
of neighborhoods of all the indicated torsion representatives on
the local lifts. To see this, each local elliptic group at a place
of residue characteristic \(v\) has an open formal subgroup
isomorphic to a copy of \(\mathbb Z_v\) by the formal logarithm
sufficiently deep. Its two-primary factor is elementary by the
torsion calculation, so the binary class is precisely this component.
One common odd multiplier kills the remaining finite odd quotients
and sends each point into its indicated torsion translate of a
formal subgroup. The formal coordinates are nonzero by nontorsion.
Further odd multipliers can approximate arbitrary elements of
\(\prod_v\mathbb Z_v\) by the Chinese remainder theorem. Do this
separately for the two factors. In passing to the surface take
chart points inside these products, allowing limits at the boundary
with \(t\) specified.

At \(p\) we may therefore approach the pair of roots with any fixed
nonzero \(t\) by taking \(y\) arbitrarily small and \(w=ty\).
The simple roots in characteristic zero give the required local
lifts. In the following calculation the input to (6) at \(p\)
is this limiting point of \(C_t\), even though it is off the chart.

### Keeping the other primes fixed

At \(q\) we can choose a chart point in the starting product and
a neighborhood of it such that the order of the class \(B_R\)
modulo an open pro-\(q\) subgroup divides \(M_q\), where
\[
                        M_{61}=62,\qquad M_{8689}=8642 .
\]
If both representatives are origins, use \(t=8\) at 61 and
\(t=1\) at 8689. Both are cubes. To approach the origins take
\(|y|_q\) large with a solution \(x\) near infinity on the first
lift. Then \(H(u)=t^2 F(x)\) has a solution with \(u/x\) close to
the square of the cube root of \(t\), by Hensel at the simple root
of the limiting ratio equation. These cubics have good reduction
and the displayed group orders by the certificate below. This
persists on a small open.

If the second representative is finite use \(t=s^3\) tending to
zero. Take \(y\) fixed, nonzero, at a first point sufficiently near
its representative, and \(w=s^3 y\) approaching zero at the second.
With \(X=s^2 x\) the equation becomes
\[
                  H(u)=X^3-139s^4X-634s^6 .
\]
The limit is smooth over \(\mathbb Q_q\), and \((0,\beta_i)\)
is a flex by the line \(u=\beta_i\). Hence \(B_R\) tends to zero
in the Jacobian family. For the other mixed case use \(t=s^{-3}\),
fix \(w\), and rescale \(u\) by \(s^2\). The limit \(F(x)=U^3\)
has the same flex property. Thus \(B_R\) lies in a pro-\(q\)
subgroup on a nonempty open. In detail the smooth family of
Jacobians admits an analytic group coordinate about the identity
near the limiting parameter. Shrinking both neighborhoods bounds
the coefficients of the convergent group law on a smaller ball,
where addition is linear modulo each next power of \(q\). These
balls are pro-\(q\) subgroups. We can choose a nonzero \(s\)
and use the local inverse of cubing there. This uses smoothness in
characteristic zero even when the limiting equation has bad reduction.

At each extra prime the requirement on the classes ensures a finite
representative on at least one side. The same flex argument puts
\(B_R\) in a pro-\(\ell\) subgroup there.

### The disks reached at the switching prime

For each row of the [finite certificate](hecke-slice-profiles/replay/check_kummer_switch_431.py)
write \(t_0,i,j_0,N,x_0,u_0\) for the six entries. For
\(t\equiv t_0\bmod p\) take as input to (6) the two lifted roots
with residues \(i\) and the simple root of \(H\). At \(p\) the
cubic is smooth modulo \(p\) with \(N\) points. The output at
\(j_0\) is \((x(t),u(t))\equiv(x_0,u_0)\bmod p\).
The checker verifies
\[
              q\nmid N,\quad p\nmid M_q,\quad
              \gcd(N,M_q)\mid j_0,\quad N<9000 .
\]
For every \(a\ge1\) choose an integer \(j\) satisfying
\[
        j\equiv j_0\bmod Np^a,\qquad j\equiv0\bmod M_q q^a
                                     \prod_{\ell}\ell^a .
\]
All congruences are compatible. Acting on the local inputs, the
outputs approach that at \(j_0\) at \(p\) and the original points
elsewhere. This follows by reduction and the local pro-\(v\) subgroups
just constructed. For each fixed \(j\) take rational approximants
to the inputs before passing to the limit in \(j\). The operation
is continuous on the smooth family and the limiting outputs used
below are in the chart. Thus these products lie in the closure.

Use four bits \((e,f,v,w')\). The first two test nonsquareness of
\(D(x-\alpha_i)\) at the first two roots in the checker (starred
first). For the second factor take the parity of the valuation and
the nonsquare bit of the unit part of \(D(u-\beta_i)\) at one
close root. In this calculation \(u+r\) has valuation zero or one
and can replace \(u-\beta_i\) since the two differ by a multiple
of \(p^2\). These bits distinguish binary classes. On the first
side the triples are unramified with square product. On the second
side the two close entries agree for these outputs, so the four
values realized exhaust that plane. By (1) the zero test is \(ev=0\).

* In the eight rows at each prime with \(u_0+r\ne0\bmod p\),
  \(F(x_0)\) is a nonsquare unit. Both derivatives \(x'(t),u'(t)\)
  are units on the residue disk. Take both full elliptic residue
  disks over \((x_0,u_0)\) on \(D\) with \(w/y\equiv t_0\bmod p\),
  modulo simultaneous negation.
* In the other two rows \(x_0\) is a root, \(u_0=-r\bmod p\)
  and \(u'(t)\) is a unit. Thus \(u(t)\) fills that entire disk.
  Choose \(u=-r+pU\) with **any** \(U\in\mathbb Z_p^\times\).
  Then \(H(u)\) has class \(D\) by (2) of the diagonal proof and
  the first ordinate has valuation one. The first point reduces
  to \((x_0,0)\), whose Kummer entries are computed from the two
  other differences, or \(F'(x_0)\) in its own coordinate.
  Take the full first residue disk at that root and the full
  second disk with \(U\) fixed modulo \(p\) and the chosen sign
  of \(w/(u+r)\). Omit points off the chart. Both choices of
  unit bit occur.

Here is the justification that the **full** indicated products
are reached. In the first case, varying \(t\) over its disk gives
bijections to each individual residue disk with the chosen signs,
since each abscissa has unit derivative and each ordinate is a
unit. The local parameter at either lift relative to a fixed lift
can be measured by the abscissa difference, with unit differential
in the respective formal group. This holds also on the smooth
part of the nodal reduction. The formal subgroup is isomorphic
to \(p\mathbb Z_p\) by its logarithm for these primes. All but
at most one of the \(p\) lifts of \(t_0\) modulo \(p^2\) per factor
give a generator after multiplication by the order of the reduction.
Indeed the orders divide \(64,8608\) respectively for \(E^D\)
by the diagonal table, and \(p-1\) for the smooth split torus of
\(A^D\). They are prime to \(p\), so lifting over a disk changes
this multiple through all first formal digits. Choose one lift
working on both sides.

In the second case the first point already generates the formal
subgroup after doubling, since its ordinate has valuation one
at a simple two-torsion root. For the second point, all lifts
of the chosen \(U\bmod p\) with a fixed sign are in one formal
coset. The difference of two distinct points has slope of
valuation \(1-\operatorname{ord}_p(u_1-u_2)\), so its parameter
at infinity has valuation \(\operatorname{ord}_p(U_1-U_2)\).
The coset is therefore filled, by completeness and counting
successive digits. Its reduction order is prime to \(p\). Indeed
if \(u+r\) has valuation one, write \(\lambda=H'(u)/(2Dw)\)
for the tangent slope. The doubled abscissa
\(u'=D\lambda^2-5/4-2u\) satisfies \(u'+r\equiv0\bmod p^2\).
To check this, put \(z=u+r\),
\(k_0=-3r+5/4,\ c_1=H'(-r),\ c_0=H(-r)\). Then
\[
  D\lambda^2=\frac{(2k_0 z+3z^2+c_1)^2}
                     {4(k_0 z^2+z^3+c_1z+c_0)}
               \equiv k_0+2z\pmod {p^2}
\]
by expansion since \(p^2\mid c_1,\ p^4\mid c_0\).
For a point at distance of valuation at least two from \(-r\),
adding a close two-torsion point gives smooth reduction. Its
abscissa is \(\beta_i+H'(\beta_i)/(u'-\beta_i)\), with numerator
of valuation two in the fraction, or the sum is the origin.
Thus four times the original point has smooth reduction. The
multiplier \(4(p-1)\) takes the second point into the formal
group and is prime to \(p\). Varying \(U\) in its chosen disk,
we can again obtain a generator.

In both cases we now have two independent formal generators via
multiplication on the two elliptic factors. At the places kept
fixed, the lifted points lie in translates of small pro-\(v\)
subgroups by two-torsion at the respective places \(v\). Hence the multipliers can
tend to one there while ranging over the required progressions
at \(p\). Explicitly use \(1+2c n\) with \(c\) the respective
formal multiplier at \(p\), and make \(n\) tend to zero at all
other places while approximating any \(p\)-adic integer. The
maps descend through simultaneous negation and preserve the
closure on the chart. This proves the proposition.

### Finite certificate

Run at repository root with Python 3.12.3, standard library only.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_switch_431.py

For \(R_j=R+j B_R\), a line through \(R_i,R_j\) has third point
\(R_{-1-i-j}\) by (6). In particular the row
\((1,13,2,74,23,9)\) at 61 starts at \((13,11)\). A tangent
gives index \(-1\), a second tangent gives \(1\), joining \(1,0\)
gives \(-2\), and joining \(-2,-1\) gives \(2\). In general the
checker uses this recurrence over \(\mathbb Z/p^2\), splitting
the two nonnegative indices as evenly as possible. Every division
is by a unit. Thus each expression is integral analytic on the
given disk and replacing \(t\) by \(t+p\) tests its derivative
modulo \(p\). The count tests geometric smoothness by the two
critical values of \(H\) and the cubic discriminant, including
the check that both critical points are rational on reduction.
The points at infinity satisfy \((u/x)^3=t^2\) and are smooth.
All ten rows at each prime passed, covering exactly the twelve
labels with \(ev=0\) at each. Deleting any of three tested rows
at 61 and changing each field separately in the first row at
8689 caused rejection. The certificate checks finite inputs only.

## Precision, real points and infinitude

For even \(k\) and either desired real sign, choose the local
twist at 431 as above. The marked result gives a rational lift
with nontorsion coordinates. The closure of its independent
multiples contains a neighborhood at the two primes, and likewise
at any fixed finite list. Indeed pass to formal subgroups by a
common nonzero multiple and use arithmetic progressions starting
at one. Over \(\mathbb Q_v\) any nonzero sufficiently deep formal
logarithm generates an open subgroup, and the residue characteristics
are distinct. This gives an open product in the prescribed binary
cells after shrinking. If extra characters fix the parities, the
rank-one statement is of course restricted to the odd-odd case.

For odd \(k\) we have the product opens of the switch. We explain
why in either construction **every** smaller nonempty finite
product open inside the resulting region allows infinitely many
twists and arbitrary real approximation.

First take a rational chart point inside those opens with both
coordinates nontorsion and \(C_t\) smooth. Only finitely many
torsion abscissae are possible on all quadratic twists. At a fixed
good prime torsion of order prime to it injects on the original
curve after an extension of degree at most two, hence its order is
bounded by the order over the quadratic residue extension. Use
two distinct good primes to bound the entire order. Avoid those
finite sets and the singular members of the pencil by shrinking
the opens. The pencil has a smooth member by the certificate.

Choose an auxiliary prime of good reduction of this smooth
projective cubic, of characteristic greater than three, with
\(t\) a unit. Shrink around this rational point at the auxiliary
prime to keep the smooth reduction fixed. If the reduced Jacobian
has order \(M\), torsion on the local Jacobian is killed by \(M\)
since the formal kernel is torsion-free. We can arrange
\(M B_R\ne0\) while keeping all finite opens. Indeed the independent
return multiples of the two nontorsion coordinates give a Zariski
dense set on the surface within these opens. The excluded locus is
proper since on each smooth cubic \(R\mapsto M B_R\) is a translate
of multiplication by \(3M\) after choosing an origin.

Now use [the real argument](HECKE_KUMMER_DIAGONAL.md#adding-the-real-place)
and [the genus-seven covers](HECKE_KUMMER_DIAGONAL.md#the-cubic-and-infinitely-many-twists).
For clarity, real multiples in each progression are dense on
the connected real factor. If a change of sign is needed, move
near the two real roots with \(t\) near one, retaining the finite
opens including \(M B_R\ne0\) at the auxiliary place by continuity.
On the smooth real arc through the roots the first abscissa crosses
its root. Sufficiently divisible multiples of \(B_R\) preserve
the finite opens and are dense on the real identity component,
so can cross to the other sign. Independent multiples finish real
approximation, keeping the auxiliary open. Finally infinitely many
returns along this last cubic preserve all the opens. Each fixed
twist lifts to a double cover branched at nine finite pairs and
three points at infinity. It contributes only finitely many points
by [Faltings, Satz 7](https://math.uchicago.edu/~drinfeld/Deligne%27s_conjecture_Manin_conf/Faltings_argument/Faltings.pdf).
The initial exclusion of the finitely many torsion abscissae
ensures both ranks remain positive. This finishes binary approximation.

## Scope of the approximation result
[Konstantinou–Navone–Spencer, Theorems 1.1–1.3 and Proposition 2.1](https://arxiv.org/pdf/2612.02165)
give self-product results and a criterion involving closure on a
suitable twist. Here the two factors are geometrically nonisogenous.
We use the existing pencil and an extension of the Smith counts.
No novelty or independent verification is asserted.

The remaining question is density in the full Brauer–Manin set.
Even at the exceptional pair, a binary class contains many residue
disks. The local argument for even \(k\) may only give a small
open subgroup of the formal group. In the switch the second place
is confined near torsion and the table at the first selects
particular reductions. A next test is to determine the simultaneous
orbits of these disks under further rational operations, keeping
track of common multipliers and the omitted finite places. No
full zero-diagonal or unrestricted adelic assertion follows here.
The relaxed moment argument, the joint pairing test, the imported
converse and the cubic disk argument have not been independently
reviewed or formalized in this work.
