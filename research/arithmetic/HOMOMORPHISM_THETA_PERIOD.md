# Integrating the homomorphism theta form over the source

Let \(1\le g<h\), \(n_j=j(j+1)/2\), \(m=2gh\), and use the complex
stacks \(X=\mathcal A_g,\ Y=\mathcal A_h\) of principally polarized
abelian varieties. Integrals use stack degrees, or equivalently neat
level divided by the full group index. Take any smooth closed compactly
supported form \(\eta\) of real degree \(2(n_g+n_h)-m\) on \(Y\).
We suppress its pullback. The target will stay in a compact set.

Write \(Z_d\) for the stack over \(X\times Y\) remembering a
homomorphism \(f:J\to A\) with
\(d=\tfrac12\operatorname{Tr}_{H_1}(f^\dagger f)\), using the
polarization adjoint. Integrate over labelled branches, including the
zero map. On a branch let \(K,C\) be the connected kernel and the
polarized complement of the image. Let \(E_i\) be the blocks of the
source Hodge bundle for the **distinct positive** eigenvalues of
\(f^\dagger f\). Equip the following bundle with its homogeneous metric
and connection. Write \(e(D_f)\) for its top Chern form, where
\[
 D_f=(\mathbb E_K^\vee\otimes\mathbb E_C^\vee)
                 \oplus\bigoplus_i\wedge^2 E_i^\vee .
\]

**Theorem HT (Homomorphism period).**

With \(q=e^{2\pi i\tau}\), the series
\[
             \sum_{d\ge0}q^d \int_{Z_d} e(D_f)\wedge\eta
                 \ \in M_{2gh}(\mathrm{SL}_2(\mathbb Z))
 \tag{1}
\]
is the period of one theta form for the full integral Hom lattice.
The branch integrals converge absolutely. After pairing with the
test form, the top-degree measures extended by zero to a compactification
of the source have no residual boundary measure in the limit localizing
each Fourier coefficient. We do not assert an
identity of compactified Chow cycles.

The source is noncompact even over a fixed target when \(K\ne0\).
The invariant Chern **forms** along this free factor matter. Replacing
them by their ordinary open cohomology classes before integration can
lose the entire answer. For the [genus-three quotient application](OBERDIECK_GENUS_THREE.md#one-period-for-all-three-ranks)
the missing numbers are top Hodge integrals on polarized elliptic and
surface moduli.

[Oberdieck §1.10(ii)](https://arxiv.org/pdf/2608.16737#page=10)
asks about extensions of virtual Hom cycles.
[García–Greer–Iribar López, Theorems A and 3.6, §§2–3](https://arxiv.org/pdf/2611.37860)
use Mathai–Quillen forms and a Green current for \(g=1\), where nonzero
Hodge sections cut transversely.
[Yao, Theorem 1.2 and §§3–4](https://arxiv.org/pdf/2611.37619)
caps the elliptic ends at finite level in an orthogonal quotient.
[Greer–Tayou §3.1, Conjecture 3.3](https://arxiv.org/pdf/2603.01251)
uses a scalar condition on the endomorphism. Here we take the trace
over **all** types. We prove the estimates and the transformation
law below. Two different arguments are needed at infinity. A vanishing
Gaussian moment handles finite scales. A count using the integral
endomorphism on the **target** gives uniform integrability at growing
scale, even at simultaneous degenerations.

## The form and its transformation

Work on the marked symmetric spaces. On real homology with compatible
complex structures write
\[
 L=\operatorname{Hom}(\mathbb Z^{2g},\mathbb Z^{2h}),\qquad
 B(f,k)=\operatorname{Tr}(f^\dagger k),\qquad Q(f)=B(f,f)/2 .
\]
Each symplectic pair of columns contributes the target alternating
pairing to \(Q\), so the lattice is even unimodular of signature
\((m,m)\). The complex-linear and antilinear parts \(p,s\) of \(f\)
are the positive and negative components. Indeed on these subspaces
the symplectic adjoint is respectively the metric adjoint and its
negative. With positive norms on both,
\[
  2Q=|p|^2-|s|^2,\qquad \|f\|^2=|p|^2+|s|^2
\]
where the second is the Hilbert–Schmidt norm. Orient the negative
bundle \(F\) as \(\mathbb E_J^\vee\otimes\mathbb E_A^\vee\).
Indeed restriction to the source Hodge filtration in homology and
projection to the target quotient identifies the negative part with
this complex bundle via the polarization. The section \(s_f\) so
obtained is holomorphic. The orthogonal projection connections are
the homogeneous ones, as the noncompact tangent generators exchange
the two summands. In particular on \(F\) this is the Chern connection
(the filtration and quotient connections are metric with the given
\((0,1)\) operators).

In orthonormal frames let \(A\) denote **minus** the positive-to-negative
off-diagonal block of the flat connection. Its other off-diagonal
block is \(-A^t\) by the signature. Thus
\(\nabla s_f=A p\) and \(R_F=-A\wedge A^t\) by flatness.
Use the real Mathai–Quillen form \(E_t(f)\) at \(u=t s_f,\ t>0\).
Here is the precise formula. Multiply \(e^{-2\pi |u|^2}\) by the
alternating sum over partitions of the \(m\) ordered slots into
singletons and unordered pairs. Insert
\(\sqrt2(\nabla u)_i\) at a singleton and \((R_F)_{ij}/(2\pi)\)
at a pair \(i<j\), with exterior product and the sign of the listed
indices. Each partition occurs once. This gives
\(\operatorname{Pf}(R_F/2\pi)\) at the identically zero section and
the normalized Gaussian on a flat fibre.

The formula is closed also on including the \(t\)-direction in the
differential. In a parallel frame at a point use
\(\nabla^2u=R_F u,\ \nabla R_F=0\). For the coefficient of \(u_j\),
the derivative of the Gaussian contributes
\(-4\pi(\nabla u)_j\), which gives zero if \(j\) is a singleton.
For \(j\) paired to \(i\) it cancels exactly the derivative of
singleton \(i\) with \(j\) also a singleton, by skew symmetry and
the alternating sign. Thus if \(H_t\) is the coefficient of
\(dt\) on the left, \(\partial_t E_t=dH_t\). In \(H_t\) one
singleton is \(\sqrt2 s_f\) instead of a one-form.

Equivalently, on the base, use \(m\) singletons
\(\sqrt2 (A\,t p)_i\) and take their Wick product in the variables
\(t p\), with covariance \(1/(4\pi)\) times the identity. This means
subtracting all single contractions, adding double contractions, and
so on, as generated by
\(\exp(z\cdot t p-z\cdot z/(8\pi))\). Each subtracted contraction
gives exactly \(R_F/(2\pi)\). For \(H_t\) apply this rule to the
remaining \(m-1\) slots only.

Set \(\tau=x+iv,\ q=e^{2\pi i\tau}\). Then
\[
             \Theta(\tau)=\sum_{f\in L}q^{Q(f)}E_{\sqrt v}(f)
 \tag{2}
\]
converges smoothly on compact sets by the Gaussian
\(e^{-\pi v\|f\|^2}\). The form descends by equivariance and has
weight \(m\). Indeed translation is immediate. Under Fourier transform
with kernel \(e^{-2\pi i B(f,k)}\), the Gaussian including its phase
\(\exp(\pi i\tau |p|^2-\pi i\bar\tau |s|^2)\) transforms to
\(|\tau|^{-m}\) times its counterpart at \(-1/\tau\).
Inserting the Wick generating exponential with \(t=\sqrt v\)
replaces \(z\) in the transformed generating exponential by
\((|\tau|/\tau)z\), by completing the square
(\(1+2iv/(-\tau)=\bar\tau/\tau\)).
Taking degree \(m\) gives the total multiplier \(\tau^{-m}\).
Poisson summation on the self-dual lattice proves inversion.

## The source cusp and finite scales

Here are details on reduction and measure used in both estimates.
Choose a symplectic basis \(e_i,b_i\) with lengths bounded above by
constant multiples of \(a_i^{-1},a_i\), respectively, with
\(a_1\gg a_2\gg\cdots\gg a_g\gg1\). Take \(e_1\) shortest of
length \(a_1^{-1}\). In the real orthogonal complement of
\(e_1,J e_1\) project the symplectic quotient by this primitive
vector. This gives another unimodular symplectic lattice.
Repeat there and lift the remaining basis in \(e_1^\perp\)
(symplectic perpendicular), reducing each \(e_1\) coefficient to
absolute value at most \(1/2\). The next shortest length is at least
\(\sqrt3/2\) times the previous one by lifting. Each shortest length
is bounded above by a dimensional constant by covolume one.
The dual \(b_1\), paired trivially with the lifts, has component of
length \(a_1\) along \(J e_1\). Its projection to the smaller space
has bounded coefficients in the projected basis by the pairing
conditions, and its \(e_1\) coefficient can be reduced as well.
This proves the bounds by induction.

In these coordinates integration of nonnegative functions on the
quotient is bounded above by integration on the covering region with
bounded unipotent parameters and density up to a constant
\[
                  \prod_{i=1}^g a_i^{-2(g-i+1)}\,d\log a_i .
 \tag{3}
\]
Indeed the successive lifts just described give the triangular
factorization of the basis matrix, modulo left unitary rotations,
as diagonal lengths \(a_i^{-1},a_i\) times a bounded upper
unipotent in the order \(e_1,\ldots,e_g,b_g,\ldots,b_1\).
The diagonal parameters are the successive perpendicular lengths.
Before reduction these triangular factors give coordinates on the
marked space by symplectic Gram–Schmidt.
For clarity, invert the matrix to use the usual right unitary quotient.
The left Haar density in unipotent-times-diagonal coordinates divides
by the determinant of diagonal conjugation on the unipotent algebra
(by left translation). Its weights are \(a_i/a_j,\ a_i a_j\) for
\(i<j\), and \(a_i^2\), giving (3). Overlap only increases this upper
bound. Write \(R=a_1\), the reciprocal systole. Bounded \(R\) gives
a relatively compact region, and \(R\) changes by a bounded factor
on invariant balls of any fixed radius, by comparison of the metrics.

For \(f(e_1)\ne0\), \(\|f\|\gg R\) on target compacta.
Lattice counts in a norm ball of radius \(M\ge1\) are polynomial
in \(M,1+R\) by the basis bounds. Thus this part of (2) and the
analogous transgression decay exponentially in \(R^2\) locally
uniformly in \(\tau\). For \(f(e_1)=0\), hold all columns except
\(f(b_1)\) fixed. The latter runs through the target lattice and
does not enter \(Q\). Use an orthonormal complex basis starting
with \(R e_1\). In the source complex line so singled out the two
real images are zero and
\[
                         w=(f(b_1)+w_0)/R ,
\]
where the shift depends only on the other columns. On the other
complex lines the map is fixed. The first-column parts \(p_1,s_1\)
of \(p,s\) each have \(2h\) real coordinates and are isometric
linear images of \(w/\sqrt2\).

**Zero frequency.** In summing over \(f(b_1)\) the integral term
of Poisson summation vanishes identically for both \(E_t\) and
\(H_t\). In fact \(e^{-2\pi t^2|s_1|^2}\) gives \(t p_1\) exactly
the Wick covariance. Gaussian averaging therefore kills every Wick
monomial with any first-column positive variable. The extra
\(s_f\) in the transgression permits just one exception. In the
Wick generating exponential the first-column Gaussian expectation
is 1, and inserting one coordinate of \(s_1\) makes that expectation
linear in the first-column auxiliary variables (differentiate the
Gaussian moment generating function).
Of the \(2h\) negative slots in column one, all those supplied by
other positive columns use only the \(2(g-1)\) real one-forms of
the source off-diagonal entries joining line one to the others.
Indeed tangent changes are antilinear symmetric matrices on source
and target, acting by pre- and post-composition on \(p\). The
target action preserves the column. This count also applies when
two other-column variables are contracted, since both one-forms
remain. Even allowing one slot for \(s_f\) and one for the saved
variable gives at most \(2g<2h\) slots. The wedge is zero.

All remaining frequencies have Gaussian decay. More explicitly
Poisson summation of a polynomial in \(tw\) times \(e^{-\pi t^2|w|^2}\)
gives a factor \((R/t)^{2h}\), phases of modulus one and polynomials
times \(e^{-\pi R^2|\xi|^2/t^2}\) on the dual target lattice.
For scales in compact subsets of the positive axis, the other columns in (2) still have
Gaussian decay in their perpendicular norm. Their count in balls
is polynomial as above, since \(f(e_1)=0\) and each remaining
basis vector other than \(b_1\) lies in the symplectic perpendicular.
Thus (2) and its scale transgression decrease faster than any power
of \(R\), uniformly on compact parameter sets. Differentiation in
\(x,v\) preserves the bounds by the same formulas. For the separate
sum
\[
                         T_d(t)=\sum_{Q(f)=d} E_t(f)
\]
and its transgression the same conclusions hold for fixed \(d\) and
\(t\) in compact subintervals of \((0,\infty)\), also by Fourier
extraction at height \(t^2\).

Consequently \(\int_{X\times Y}T_d(t)\wedge\eta\) is independent
of \(t\), by transgression and Stokes with compact distance cutoffs
of bounded derivative on the complete quotient. The period of (2)
transforms with weight \(m\), and its ordinary \(x\)-Fourier
coefficients are these constants times \(e^{-2\pi vd}\).
We next identify the constants, in particular showing they vanish
for \(d<0\).

## Clean intersections on compact sets

At a zero of \(s_f\) the symplectic adjoint is the metric adjoint.
Split both spaces by singular values, with zero blocks \(K,C\).
The positive blocks are identified by \(f\) divided by the singular
value. The zero locus is the product of the domains for \(K,C\)
and a single domain for each positive block. Indeed both adjoint
products must preserve the complex structures and the two structures
on matching positive blocks must correspond. In Lagrangian graph
charts the differential, with symmetric tangent matrices \(U,V\),
has the form \(V f-f U\) with \(f\) in real rectangular diagonal
form. On two distinct positive values \(a,b\) the two off-diagonal
outputs use a matrix of determinant \(\pm(a^2-b^2)\). Within one
positive block the output is symmetric. Each positive-to-zero or
zero-to-positive rectangle is filled freely. The \(K\)-to-\(C\)
rectangle is zero. This proves cleanness (the derivative kernel is
exactly the tangent space) and identifies the orthogonal excess with
\(D_f\), with complex orientation. The splittings are parallel along
the product for the projection connections. Indeed the flat
decomposition into real blocks is fixed there and projecting to Hodge
components respects it, including the isometric identifications.
Thus the induced excess connection gives the indicated Chern form.

For fixed \(f\), as currents on compact sets,
\[
                 E_t(f)\ \longrightarrow\ [s_f=0]\, e(D_f).
 \tag{4}
\]
To see this, choose a local orthogonal splitting into derivative image
and excess along the zeros, extended smoothly nearby. Use the image
component of \(s_f\) as oriented normal coordinates \(z\), so the
other component is \(O(|z|^2)\). Rescale \(z=w/t\). If the real
normal rank is \(r\), all \(r\) normal differentials must come from
the image singletons in the limit. Their Gaussian
\(2^{r/2} e^{-2\pi |w|^2}\,dw\) has mass one. The remaining
singletons limit to \(\sqrt2\,B_0 w\) with \(B_0\) the connection
block from image to excess. Pairing these by Gaussian integration
adds \(B_0\wedge B_0^t/(2\pi)\) to the excess curvature block
divided by \(2\pi\), precisely the induced curvature by the block
connection formula. This proves (4), including the case of rank zero.
After rescaling, coefficients are bounded by a fixed polynomial in
\(|w|\) times a Gaussian on relatively compact charts. Off the zeros
there is exponential decay. On compact sets only finitely many
\(f\) of given \(Q\) have bounded norm and all remaining tails have
Gaussian bounds for \(t\ge1\). This proves local convergence for
the sums.

## No loss of mass at growing scale

We prove for every compact target set \(B_0'\), with invariant norm
and volume,
\[
 \lim_{L\to\infty}\ \sup_{t\ge1}
    \int_{\{R>L\}\times B_0'} |T_d(t)|\,d{\rm vol}=0 .
 \tag{5}
\]
Here \(d\) is fixed. Absolute values are taken **after** summation.
Termwise absolute convergence on the whole quotient is unnecessary.

First, if \(R/t\ge1\) and \(R\) is sufficiently large, the preceding
Poisson argument gives
\[
             |T_d(t)|\ll_d (1+R+t)^N
                         \exp(-c R^2/t^2).
 \tag{6}
\]
For \(f(e_1)\ne0\) use \(2|s|^2=\|f\|^2-2d\) directly. For the other
maps the restriction \(Q=d\) is independent of the summed column.
Writing \(f'\) for the other perpendicular complex columns, we have
\(2|s'|^2=\|f'\|^2-2d\). There are polynomially many possibilities
of bounded norm in \(1+R\) and the larger norms have Gaussian tails.
This proves (6) without an exponential cost in \(t^2 d\).

For the complementary estimate average the norm on a fixed small
product ball in the **universal cover** about each point. Fix
\(0<\varepsilon<1\). For large \(R\) and \(t\ge R^{1-\varepsilon}\)
this average is bounded by
\[
 C(1+R/t)^{2hg}\prod_{i=1}^{k} a_i^{2(g-k)}
 \tag{7}
\]
for a suitable \(0\le k\le g\) when the centre is in reduction
coordinates. Constants can depend on \(d\), the ball radii and a
compact set containing the lifted target chart. Use a finite
collection of these charts. Choose \(k\) to be the last index with
\(a_k\) above a sufficiently large fixed threshold, or zero. Then
all \(a_i,\ i\le k\), are large up to fixed comparison factors and
all the later ones are bounded.

By norm comparability on the ball, terms of centre norm
larger than a fixed sufficiently large \(M=M(d)\) contribute at most
a polynomial in \(R,t\) times \(e^{-c t^2}\), using the lattice
count and \(2|s|^2=\|f\|^2-2d\). The same bound holds for bounded
maps with \(|s|\) everywhere at least a fixed small \(\delta>0\)
on the ball. We analyze the remaining maps.

1. **Separate the nondegenerate part.** The target matrix
   \(D=f f^\dagger\) is integral and belongs to a fixed finite set
   by the bound on \(f\) and target compactness. At any point with
   \(|s|\le\delta\), it differs by \(O(|s|)\) from \(p p^*\), with
   star denoting the metric adjoint. For sufficiently small \(\delta\)
   it is semisimple with nonnegative real spectrum. Indeed any fixed
   matrix occurring with \(|s|\to0\) is positive semidefinite
   self-adjoint at a limiting target metric, and the set is finite.
   Let \(P\) project to its image along its kernel, and write
   \(f_0=P f,\ f_1=(1-P)f\). The projector is rational with bounded
   denominator and symplectically self-adjoint, since the two spaces
   are symplectically orthogonal and complementary. We have
   \(f_0 f_0^\dagger=D,\ f_1 f_1^\dagger=0\). The image of \(f_0\)
   has dimension \(2u=\operatorname{rank}D\), with nondegenerate
   source support \(\operatorname{im} f_0^\dagger\).
   On the ball,
   \[
                \|f_1\|+|s_{f_0}|\ \ll\ |s_f| .
   \tag{8}
   \]
   In fact \(P\) is a real polynomial in \(D\) by interpolation,
   so \([P,J_A]=O(|s_f|)\) since \(p p^*\) commutes with \(J_A\).
   Thus both antilinear parts are \(O(|s_f|)\). The full norm of
   \(f_1\) is \(\sqrt2\) times its antilinear norm because \(Q(f_1)=0\).

2. **Uniform integral per map.** Write \(\|\cdot\|_o\) for the
   centre norm. We show
   \[
              \int_{\rm ball}|E_t(f)|\,d{\rm vol}
                     \ll e^{-c t^2\|f_1\|_o^2}.
   \tag{9}
   \]
   Move the centre to a fixed origin by real symplectic isometries.
   The possible moved \(f_0\) range over a compact subset of a finite
   union of real symplectic group orbits, each of fixed rank and
   spectrum. To check this, split the target into symplectic
   eigenspaces of \(D\). On a positive eigenspace \(f_0^\dagger\)
   divided by the square root of the eigenvalue is a symplectic
   embedding, with mutually orthogonal images. This gives a single
   normal form for each spectrum. In a bounded limit the adjoint
   product still satisfies the square-free spectral polynomial and
   has the same characteristic polynomial. Its rank forces the
   rank of the limiting map to be at least \(2u\), and minors give
   the reverse bound. Hence the same normal form applies. Locally
   the frame changes can be chosen smoothly by polynomial projectors
   and symplectic bases, completed on the kernel. A finite cover
   therefore reduces the clean charts of (4) for \(f_0\) to finitely
   many fixed compact neighbourhoods, allowing also regions uniformly
   separated from the zeros.

   In such a chart of real normal rank \(r\), at most \(r\) factors
   of \(t\nabla s_{f_0}\) can use the normal differentials. Tangential
   components are \(O(t|z|)\), and \(t\nabla s_{f_1}\) is
   \(O(t\|f_1\|_o)\). The curvature is bounded. By (8) the Gaussian
   absorbs all powers of \(t|z|+t\|f_1\|_o\), leaving a bound
   \[
                  C t^r e^{-c t^2(|z|^2+\|f_1\|_o^2)} .
   \]
   Integration gives (9). The same estimate after integration on
   the separated regions follows by exponential decay.

3. **Count the maps.** For \(i\le k,\ f(e_i)=0\) by the norm
   bound, integrality, and the threshold. We have \(u\le g-k\) because
   \(D\) is a sum of alternating products from just \(g-k\) pairs.
   With \(D\) fixed, \(f_0(b_i)\) lies in a fixed rank \(2u\)
   lattice up to bounded denominators and has length \(O(a_i)\).
   The later pairs admit only boundedly many choices. This gives
   the product in (7). For \(f_1\), summing the Gaussian in (9)
   over the early columns costs at most
   \(C\prod_{i\le k}(1+a_i/t)^{2h}\), since
   \(\|f_1\|_o^2\gg\sum_{i\le k}|f_1(b_i)|^2/a_i^2\)
   and the denominators are bounded. This proves (7) in the stated
   range. No assumption of exact Hodge type was made in the count.

Finally averaging controls the tail integral without a lower bound
on injectivity radius. On the quotient, the averaging kernel is
the sum over deck transformations of the indicator of the ball
divided by its volume. It is symmetric and has total mass one by
unfolding (one can work at neat level). Integrating the average over
a fixed enlargement of a set thus dominates the integral of the
norm over that set. Enlarge the compact target once and replace
\(L\) by a constant multiple. For centres with
\(t<R^{1-\varepsilon}\) use (6) throughout the ball, since \(R\)
is comparable, giving faster than polynomial decay. For all other
centres use (7) with \(2hg\varepsilon<1\). Against (3) the early
exponents become
\[
           -2(g-i+1)+2(g-k)=-2(k-i+1)\le-2 ,
\]
and the later exponents are unchanged. The factor \(O(R^{2hg\varepsilon})\)
leaves an integrable bound with vanishing tail. This proves (5).

For precision about compactification, multiply by the pulled-back
test form and extend the resulting top-degree measures by zero to
any compactification of the source. Equation (5) and the local
limit (4) give weak convergence there with no boundary measure.
The individual absolute branch integrals are finite as well. On
compact subsets the sum of their variations is bounded by the
liminf of the integrals on slightly larger open sets of the
**sum of norms** in (9) times a bound for the test form. This
follows by testing (4) against functions of absolute value at
most one, separately for finitely many local labels. To use this on an exhaustion, first
keep each compact subset fixed and let \(t\to\infty\). On its
fixed enlargement, (7) for large heights and the compact-chart
estimate for bounded heights together bound the averaged sum of norms for all
sufficiently large \(t\), by the triangle inequality used in the proof.
Integrating this bound gives a constant independent of the compact
subset by (3). On compacta one can use partitions in marked charts
and (4) term by term, then exhaust by monotone convergence. This
order of limits avoids any assertion of a global bound for the sum
of norms at finite scale.

For \(d<0\) the local limit is zero. For \(d=0\) only the zero map
has zeros. For \(d>0\) the labelled local limits give exactly the
branch integrals in (1), with the quotient by stabilizers built
into the integral on marked charts divided by their group orders.
The integrated form is smooth and periodic with Fourier expansion (1).
At every height its coefficients after multiplication by
\(e^{-2\pi vd}\) are bounded, so the power series converges for
\(|q|<1\) and is regular at zero. This proves holomorphy and HT.
