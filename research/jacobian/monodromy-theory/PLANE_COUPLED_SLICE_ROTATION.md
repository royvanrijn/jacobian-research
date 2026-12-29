# Two coordinate slices of a plane Keller map

Let \(A,B\in\mathbb C[x,y]\) have nonzero constant Jacobian and
\(N=[\mathbb C(x,y):\mathbb C(A,B)]>1\). On the smooth projective
model of a general \(B\)-level write \(g_B,r_B,R_B\) for the genus,
number of poles of \(A\), and total ramification over finite values
of \(A\). Use the exchanged convention on an \(A\)-level. We use
the **full** source field throughout the coupling argument.

Write \(\deg A/\deg B=p/q\) in lowest terms, using total degrees on
the plane. A frame reduced on both sides means \(p,q\ge2\).
Such a frame exists. Whenever one degree divides the other, subtract
a power times a scalar as in
[PlaneCriticalScale](PLANE_RATIONAL_TARGET_CURVES.md#the-scale-of-the-nonproper-values).
The sum of degrees decreases and a linear pair would have \(N=1\).

Our conclusions are

* In every frame reduced on both sides,
  \(N\ge 2\max(p,q)\).
* In these frames the capped surfaces in
  [PlaneSliceRotation](PLANE_SLICE_DIFFERENTIALS.md#a-cyclic-action-after-cutting-out-the-critical-values)
  come in explicit pairs. Both genera are determined up to **one**
  nonnegative integer for the whole map. The cyclic quotient data
  and all rational homology multiplicities are specified below.
* There is no such map with \(1<N\le6\). We also give the direct
  six-sheet cost bound independently of the exclusion.

The idea is to keep the two leading polynomials at each group of
poles. They give a common model for both rotations. The distance
to other groups controls the degree of a pencil on the original
curve. The genus it permits must agree with the rotation.

[Jaswal v1](sources/jaswal-hexagon-2612.01596v1.pdf), Theorem 1.1
and Corollary 1.2, already claims exclusion through eight sheets.
Proposition 4.1 counts the same pole groups in a normalized frame
(his \(t,s,\nu\) are our \(\theta,k,s\)). We adapt the contour
argument of Proposition 6.2 under his separation condition (6.1).
We prove the count and the needed separation here in general linear
source coordinates. We do not assume the rectangular normal form,
the single-vertex restriction of Lemma 5.3, the estimates of
Lemma 5.16 or the preprint's degree theorem. The
[other routes and their audit boundaries](SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#independent-puiseux-inputs-and-their-scope)
remain separate.

## Cyclic data and a direct cost bound

We recall the conventions for a cyclic action with a fixed point.
Compare [Parsad, Rajeevsarathy and Sanki, Definition 2.1](https://arxiv.org/pdf/1705.10206#page=5)
for the inverse-angle convention. Let the generator have order \(H>1\),
the quotient have genus \(b\), and the exceptional orbits have
stabilizer orders \(e_i>1\). If its \(H/e_i\)-th power has multiplier
\(\exp(2\pi i a_i/e_i)\) there, the local monodromy of the quotient
is the power \((H/e_i)a_i^{-1}\) of the generator, by taking a positive
loop in a local power map. Thus
\[
 \sum_i (H/e_i)a_i^{-1}=0\bmod H,\qquad
 2h-2=H(2b-2)+\sum_i(H-H/e_i).                                  \tag{1}
\]
The first formula follows by abelianizing the punctured surface
relation, the second by Riemann–Hurwitz. A power \(0<j<H\) fixes
exactly \(\sum_{H/e_i\mid j} H/e_i\) points.

On rational first homology the multiplicity of the cyclotomic
factor \(\Phi_d\), for \(d\mid H\), is
\[
 m_1=2b,\qquad
 m_d=2b-2+\#\{i:d\nmid H/e_i\}\quad(d>1).                         \tag{2}
\]
Indeed triangulate the quotient with the branch values as vertices.
Every open cell lifts to a regular orbit except at these vertices,
where the permutation module is that on \(H/e_i\) cosets. Subtract
the equivariant Euler sum from two trivial modules for degrees zero
and two. A character of order \(d\) occurs once in the regular module
and occurs in the coset module exactly when \(d\mid H/e_i\). This
gives (2) since \(X^H-1\) is squarefree in characteristic zero.
In particular \(m_H\ge1\) for \(h>0\) with a fixed point. There is
at least one branch value and a sphere quotient needs at least
three by (1).

**Corollary SixSheetRotationCost.**
Before using any approximate
root, a hypothetical six-sheet map has \(R_B\ge10\) in **every**
polynomial target coordinate. In the three symmetric profiles this
bounds the single width, the sum of two widths, and the transposition
width plus twice the 3-cycle width, respectively. It excludes the
mixed cost-eight elliptic residual.

Indeed keep \(B\) fixed and reduce only \(A\), so \(q\ge2\) but
possibly \(p=1\). This translates \(A\) on each level. By
[KellerDirectionalRamification](KELLER_DIRECTIONAL_RAMIFICATION_AND_POLAR_ENDS.md#meridians-and-polar-ends)
and [PlaneEllipticPoleProfiles](PLANE_SLICE_DIFFERENTIALS.md),
\(R_B=6+2g_B+r_B-2\ge9\). The degrees on every branch normalization
are in ratio \(p:q\) by PlaneCriticalScale, so \(q\mid R_B\).
Equality at nine requires \(g_B=2,r_B=1\) and \(q=3\) or \(9\).
Equation (8) of PlaneSliceRotation gives one cap of genus two.
Its order \(H=6q/\gcd(p,6)\) is a multiple of nine. By (2) a
primitive \(H\)-th root occurs in dimension four, impossible since
its field contains the sixth-degree ninth cyclotomic field.
At ten the same calculation gives \(g_B=r_B=2\) and \(q=2,5\)
or \(10\). The last violates \(q\le4g_B\) for two poles in
PlaneSliceGenusBounds.

## Paired pole groups

From here on \(p,q\ge2\). Choose linear coordinates so that both
polynomials have their full degrees in \(y\) with constant leading
coefficients. In an expansion at infinity \(\deg_x\) denotes largest
exponent, allowing fractional powers.

**Lemma PlanePairedPoleGroups.**
There is a common list of groups
on the two slices, counted up to Puiseux conjugacy. Each contributes
\[
             n=\frac{pqk\theta}{s},\qquad \sum n=N,               \tag{3}
\]
with \(k,\theta,s\) positive integers and \((s,k\theta)=1\).
Here \(m^{[j]}\) denotes \(j\) copies of the order \(m\).

| Condition | \(A\)-poles on a \(B\)-level | \(B\)-poles on an \(A\)-level |
|---|---|---|
| \(s=1\) | \((p\theta)^{[qk]}\) | \((q\theta)^{[pk]}\) |
| \(s>1,\ s\mid p,\ s\mid qk-1\) | \(p\theta/s,\ (p\theta)^{[(qk-1)/s]}\) | \((q\theta)^{[pk/s]}\) |
| \(s>1,\ s\mid q,\ s\mid pk-1\) | \((p\theta)^{[qk/s]}\) | \(q\theta/s,\ (q\theta)^{[(pk-1)/s]}\) |

In particular a small pole as in
[PlaneSmallPoleCompanions](PLANE_SLICE_DIFFERENTIALS.md#the-other-poles-forced-by-a-small-pole)
is the short entry in the second row with \(s>q\theta\).

Here are the chart details, including the ends used later for the
contour argument. Start at a root \(\alpha(x)\) of \(B=b_*\) on a
general level. The roots have convergent Puiseux expansions by
continuation around infinity and the polynomial root bound. They
account for all ends since \(x\) on the affine level is finite.
For \(y=\alpha+x^\mu w\) let \(a(\mu),b(\mu)\) be the largest
exponents of \(A,B-b_*\) with \(w\) indeterminate. The latter is
\(\sum_\beta\max(\mu,\deg_x(\alpha-\beta))\) over all roots including
\(\alpha\), using \(-\infty\) for zero. Thus it increases strictly.
Off breaks the slope of \(b\) counts roots in the cluster, and
the slopes of \(a,b\) equal the respective degrees in \(w\) of
the leading polynomials by the Taylor expansion.

For a polar root let \(a_0=\deg_x A(x,\alpha)>0\) and stop, coming
down from large \(\mu\), at the largest \(\delta\) with
\(a(\delta)=a_0\). For a nonpolar root stop when \(b(\delta)=0\).
Until the stop both exponents are positive and in ratio \(p:q\).
In fact while both are positive and both leading polynomials vanish
at zero, their weighted Jacobian vanishes identically. Its coefficient
at \(x^{a+b-1}\) vanishes at zero and the actual determinant in
\(x,w\) is a nonzero constant times \(x^\mu\). Thus the powers of
the leading polynomials are proportional and the slope ratio equals
\(a/b\). Continuity from \(\mu>1\) gives the assertion, including
that neither exponent can reach zero alone. On each open interval
before stopping the cluster size in the \(B\)-roots is therefore a
positive multiple of \(q\). At a nonpolar stop both exponents are
zero and \(\delta\le-1\) by the determinant estimate.

At a polar stop write \(a_0=p\ell,\ b(\delta)=q\ell\). Discard
terms of \(\alpha\) of exponent at most \(\delta\) to obtain the
centre \(y_0\), translating the leading polynomials by a constant.
In the chart \(y=y_0+x^\delta w\) they satisfy
\[
 \delta=(p+q)\ell-1,\qquad
 \deg P=pk,\quad\deg Q=qk,\quad pP Q'-qP'Q\in\mathbb C^\times .    \tag{4}
\]
Indeed before translating, \(Q(0)=0,\ P(0)\ne0\) and both
polynomials are nonconstant, so the determinant coefficient cannot
vanish identically. The degrees are the right slopes. All roots
are simple and the two sets disjoint. A \(Q\)-root lifts uniquely
to \(B=b_*\), a \(P\)-root to a general \(A\)-level. All these
lifts recover the same stop by (4) and the nonconstant leading
polynomial of the opposite component there. This proves pairing
and disjointness. At either sort of stop the cluster consists of
all roots agreeing strictly above \(\delta\). For a nonpolar stop
all such roots have the same zero exponent for \(b\), so cannot
have an earlier polar stop within the cluster. In detail a polar
stop at a larger exponent would include the original nonpolar root,
and one at a smaller exponent would have \(b<0\). Thus the final
clusters partition the roots, and at either stop their sizes are
multiples of \(q\) by the right slope.

Let \(D\) be the denominator of the centre (one if empty), \(d\)
the common denominator after including \(\delta\), and put
\(s=d/D,\ \theta=d\ell\). The last is integral by coprimality
of \(p,q\). Write \(x=t^d\). The changes preserving the centre
are
\[
        (t,w)\longmapsto(\zeta t,\zeta^{-d\delta}w),\quad
        \zeta^s=1,\qquad d\delta=(p+q)\theta-d.                   \tag{5}
\]
Here \((s,d\delta)=1\). Each of \(P,Q\) is an eigenvector under
the rotation of \(w\) by (5), since the original functions are
unchanged. For \(s>1\) exactly one polynomial vanishes at zero.
Otherwise both derivatives would vanish there or the roots would
coincide. Its degree is \(1\bmod s\) and the other's is \(0\bmod s\).
This gives the divisibilities in the table and \((s,k\theta)=1\).
For a nonzero root the full conjugation stabilizer is trivial.
At zero it has order \(s\) by uniqueness of the lift, dividing
the pole order by \(s\). This proves the table and (3).

## The two caps and a common correction

**Theorem PlaneCoupledSliceRotation.**
Put
\(L=(p+q)k-1,\ l=\gcd(k,\theta)\) in each group. There is one cap
per group on each side. The \(B\)-cap is the smooth completion of
\[
  \{\tau^{q\theta}Q(w)=1\}/\mu_s,\qquad
  u=\tau^{p\theta}P(w),\qquad
  f:[\tau,w]\longmapsto[\exp(2\pi i/(q\theta))\tau,w],             \tag{6}
\]
where \(\mu_s\) acts as in (5). Exchange \(P,p\) with \(Q,q\)
for the \(A\)-cap. Write \(R\) for the number of groups. Then
\[
 \boxed{\quad \frac{R_B}{q}=\frac{R_A}{p}
       =\sum_{\rm groups}\left(\frac{\theta L}{s}-l\right)+2c,
       \qquad c\in\mathbb Z,\quad c\ge R-1 .\quad}                \tag{7}
\]
In each direction recover the original genus by
\(2g_B=R_B-N-r_B+2\) and its counterpart. More precisely, if a
group has \(r\) poles on the \(B\)-slice, its cap has genus \(h\)
given by
\[
            2h=2-r-n+q(\theta L/s-l).                            \tag{8}
\]

The cyclic quotient of (6) is the sphere with coordinate \(w^s\).
Here is its entire exceptional orbit list in the notation of (1),
with \(H=q\theta\). Omit trivial stabilizers.

| Location | Number of orbits | \(e_i\) | \(a_i\bmod e_i\) |
|---|---:|---:|---:|
| \(Q\)-roots other than the shortened pole | one per ordinary pole | \(H\) | \(-1\) |
| \(Q(0)=0,\ s>1\) | 1 | \(H\) | \(-s\) |
| \(P(0)=0,\ s>1\) | 1 | \(s\) | \(d\delta\) |
| \(w=\infty\) | 1 | \(\theta/l\) | \(s(k/l)^{-1}\) |

In particular (2) gives the whole rational representation. Over
\(u=0\) the orbits, **including free ones**, have exactly the sizes
in the opposite column of the pole table. These are necessary data
for actual Keller pairs. They do not assert that every group list
or every correction \(c\) can be realized.

### Identifying the outside cover

The curve before the quotient is connected since \(Q\) has simple
roots (apply Eisenstein to \(v^{q\theta}=Q(w)\) at one of them).
Its completion has one point over each \(Q\)-root with parameter
\(v=1/\tau\). There \(u\) has pole order \(p\theta\) before
division by (5). At finite \(w\) away from these roots it is
unramified by (4), differentiating \(u\) with
\(\tau^{q\theta}Q=1\). The action (5) is free there. Over
\(w=\infty\), \(u\) is finite and nonzero since
\(u^q=P^q/Q^p\). Hence the degree of \(u\) after quotient is \(n\)
by the pole table.

For clarity, we justify why this limiting cover gives exactly the
caps, including their component structure. In the rotation
construction delete disks also about all possible limits of \(u\)
at \(w=\infty\) in (6), taking full rotation orbits. Extra disks
without critical values only remove and replace ordinary disks.
On the remaining sphere first cut off a large exterior about
\(u=\infty\). Use \(B=T\exp(2\pi i z)\), \(0\le z\le1\), and set
\[
 t=T^{1/(q\theta)}\exp(2\pi i z/(q\theta))\tau,\quad
 x=t^d,\quad y=y_0(x)+t^{d\delta}w.
\]
Use the determination of the centre given by the Laurent polynomial
in \(t\). Dividing \(B,A\) by the chosen base value and its continued
\(p/q\)-power respectively gives, uniformly with derivatives on
compact sets of \(\tau\ne0,w\) finite,
\[
                 \tau^{q\theta}Q(w)+o(1),\qquad
                 \tau^{p\theta}P(w)+o(1).
\]
The inverse images of the compact cut region in the models are
compact in these charts, and the leading pair has invertible
derivative there by (4). On finitely many local inverse patches
the implicit function theorem therefore continues each model
solution to a unique nearby solution for large \(T\), uniformly
in \(z\). They glue by uniqueness on overlaps and respect (5).

No sheets are identified in the plane beyond (5). Otherwise along
a sequence \(T\to\infty\) equal \(x\)'s would require equal
\(d/\theta\) by the growth of \(x\), hence equal \(\delta\).
The centres must then agree up to conjugacy since any first differing
term strictly above \(\delta\) dominates both errors of order
\(x^\delta\). They represent the same group, and within it equal
\(x,y\) force precisely (5) for large \(T\). This last assertion
uses the finitely many \(d\)-th roots of unity and the same comparison
for any that move the centre. Thus (3) exhausts all \(N\) sheets.
At the return the phase in \(t\) identifies the lift with \(f\) in
(6), by the same uniqueness of continuation. Filling the exterior
at the poles and the deleted disks at their centres recovers the
completed models. Indeed the only possible finite branch values
of each model are the removed limits, and connected punctured disk
covers have unique power-map fillings. This proves the claimed
identification without specializing the genus of a smooth slice
to that of a limit curve.

### Stabilizers and ramification

Over a general \(w^s\) the \(H\) choices of \(\tau\) at one
representative \(w\) are permuted simply transitively. At the poles
use the parameter \(1/\tau\), or its \(s\)-th power at a shortened
pole. When \(P(0)=0,\ s>1\), the return \(f^{H/s}\) multiplies
\(\tau\) by \(\exp(2\pi i/s)\). Undo this by (5) to obtain the
angle \(d\delta\bmod s\) in \(w\). This gives all finite entries
and the orbit claim at zero.

At infinity there are \(ql=\gcd(qk,q\theta)\) points before the
quotient, distinguished by the limits of
\(\tau^{\theta/l}w^{k/l}\). They form a single orbit under \(f\).
Each is fixed by (5) because \(s\mid L\) and
\((\theta-d\delta k)/l\equiv0\bmod s\) (use \(l\mid k,\theta\)
and \(d=sD\)). A local parameter \(z_0\) has
\(w=z_0^{-\theta/l}\) and \(\tau\) of order \(k/l\).
Thus the return \(f^{ql}\) has angle numerator \((k/l)^{-1}\)
modulo \(\theta/l\) before taking the \(s\)-th power of the
parameter. This proves the last row.

The derivative of \(P^q/Q^p\) is a nonzero constant times
\(P^{q-1}/Q^{p+1}\) by (4), so the contact with its limit at
infinity has order \(L\) in \(1/w\). The local degree of \(u\)
on the quotient there is therefore \(\theta L/(ls)\). The
\(ql\) points contribute \(q(\theta L/s-l)\) to finite
ramification. This proves (8) by Riemann–Hurwitz. Summing and
using (8) of PlaneSliceRotation gives the right side of (7)
for \(R_B/q\), with \(c\ge R-1\). The exchanged formula has the
same summands. Since the branch widths have ratio \(p:q\) and
the meridian weights do not depend on direction, its correction
is the very same \(c\).

## Separation and a polynomial pencil

We give a sufficient test depending only on the group list. For
a polar cluster \(G\) before identifying conjugates let \(\mu_G\)
be the smallest exponent of separation from a root outside it
(the degree in \(x\) of the difference). Take \(+\infty\) if
there is none. Thus \(\mu_G>\delta_G\).
Call the list separated if in every polar cluster
\[
                        \mu_G-\delta_G\ge\theta_G/d_G.           \tag{9}
\]
The following test does not require the intervening tree of splits.

**Lemma PlanePoleSeparation.**
Suppose a group \(G\) has
\(\theta_G=1,\ k_G\le p+q\) and fails (9). Then there is a
**different group up to conjugacy** \(J\) satisfying
\[
             \frac{(p+q)\theta_J}{2s_J}
                         \ \ge\ \frac{p+q-k_G}{s_G}.              \tag{10}
\]
The inequality is strict if \(k_G>1\). In particular a lone group
with those hypotheses is separated. A list of any number of identical
groups with \(\theta=k=1\) is separated too.

Suppress subscripts on \(G\) and take \(\mu=\mu_G\).
Since \(0<d(\mu-\delta)<1\), \(\mu\) is not in \(d^{-1}\mathbb Z\).
The \(G\)-roots have zero coefficient at \(\mu\), and their common
part above it is the entire centre \(y_0\). Choose a root separating
there. It has a nonzero coefficient at \(\mu\). The denominator of
this common part together with \(\mu\) is \(D\nu\) for some
\(\nu\ge2\). At the separation the exponent of \(B-b_*\) is
\[
                b_F=q(1/d+k(\mu-\delta))
\]
by the slope \(qk\) between the two heights. This value is the same
on the chosen root by translation of the leading variable.
Follow that root down to its stop \(\delta'\). Its stop must be
strictly below \(\mu\), since a stop at or above the separation
would include \(G\) in its final cluster. Until stopping the slope
is at least \(q\), whence
\[
  1+\delta'\ \ge\ 1+\mu-b_F/q
     = (p+q-1)/d-(k-1)(\mu-\delta)\ \ge\ (p+q-k)/d .
\]
The last comparison is strict for \(k>1\). The left side is
positive, so the stop is polar. Its centre contains the nonzero
term at \(\mu\), so cannot be conjugate to the old one and has
denominator divisible by \(D\nu\). Now
\(1+\delta'=(p+q)\theta_J/d_J\) and \(d_J\ge 2Ds_J\) prove (10).

For identical groups with \(k=\theta=1\) this also excludes any
last split through zero with a denominator jump, regardless of the
size of the gap in (9). Indeed suppose the path to the cluster has
zero coefficient at its nearest separation \(\mu\), which increases
the denominator of the preceding truncation by \(\nu>1\).
The truncation strictly above \(\mu\) already has denominator \(D\).
Otherwise a conjugation fixing it would change a lower centre term
above \(\delta\), giving a closer separation. The same proof now
applies because for \(k=1\) the lower bound for \(1+\delta'\)
is independent of the gap. This proves \(\varepsilon=1\) and
(6.1) in the [three identical nine-sheet groups](SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#separation-for-three-pole-vertices-at-nine-sheets)
of Jaswal's notation. The coordinates there are \(x+y,y\) with
both degrees full in the second variable, so the argument applies
directly.

**Proposition PlaneSeparatedPencil.**
For a separated list put
\(H_B\) equal to the polynomial part in \(y\) of \(B^{1/q}\)
at \(y=\infty\), scaling \(B\) to be monic. On the generic
\(B\)-slice this polynomial is nonconstant and
\[
 (H_B)_\infty\le \sum_{i=1}^{r_B}\lfloor m_i/p\rfloor\,P_i,
       \qquad 2\le \deg H_B\le\lfloor N/p\rfloor,                 \tag{11}
\]
where \(A\) has order \(m_i\) at \(P_i\). At each polar chart the
coefficient of \(x^{\theta/d}\) in \(H_B(x,y_0+x^\delta w)\)
is the polynomial part of a branch of \(Q(w)^{1/q}\) at infinity.
Here \(Q\) includes the monic scaling. There are no larger exponents.
The same separation gives the exchanged conclusions.

Here are details of the contour estimate and the leading coefficient.
The polynomial part has coefficients polynomial in \(x\) by the
binomial expansion. Its \(y\)-degree is \(\deg B/q\), strictly
between zero and \(\deg B\), so it is nonconstant on the
[geometrically integral generic level](PLANE_RATIONAL_TARGET_CURVES.md#passing-to-an-intermediate-sphere).
Subtracting a constant \(b_*\) from \(B\) leaves the polynomial
part unchanged. Take \(x>0\) large. Around each final centre draw
a disk of radius \(M x^\delta\) with \(M\) fixed sufficiently large
that its roots lie in the concentric half disk. They are disjoint
for large \(x\), since different clusters separate strictly above
both stops. The branch of \((B-b_*)^{1/q}\) fixed at infinity is
single-valued outside the disks because each contains a multiple
of \(q\) roots.

To evaluate \(H_B\) in one half disk, integrate
\((B(x,y')-b_*)^{1/q}\,dy'/(2\pi i(y'-y))\) around a sufficiently
large circle, then shrink to the disk boundaries. A nonpolar disk
contributes \(O(1)\). A polar disk contributes \(O(x^{\theta/d})\)
in its own half disk and \(O(x^{\theta/d+\delta-\mu_G})=O(1)\)
in all others. This proves the bounds on powers of \(x\), since
substitution in \(H_B\) gives a finite Laurent polynomial in
\(x^{1/d}\) with polynomial coefficients in \(w\). On a polar disk
divide the integral by \(x^{\theta/d}\) and use \(y'=y_0+x^\delta w'\).
The rescaled root converges uniformly on \(|w'|=M\) to a branch
of \(Q^{1/q}\) (one may first pass to a subsequence to fix the
root of unity). The integral against \(dw'/(2\pi i(w'-w))\) is
its polynomial part. All other contributions tend to zero.
Thus the asserted coefficient is identified even when it vanishes
at a particular root. The positive-exponent charts and the separations from them are
independent of \(b_*\). Each chart lifts the same simple roots for
every general level, and the degrees and roots of the leading
polynomials above the stop are unaffected by subtracting a constant.
Thus the bounds on general levels hold on the generic curve as
well by spreading out the pole divisors.

At the lifted roots \(x\) has pole order \(d\), or \(d/s\) at
a shortened pole. This gives (11) including the floors, with no
other poles since \(H_B\) is polynomial. Degree one is excluded
by [PlanePositiveSliceGenus](PLANE_RATIONAL_TARGET_CURVES.md#three-pole-tests).
For the exchanged assertion, above a polar stop the two leading
polynomials are powers of the same polynomial by the vanishing
weighted Jacobian. Thus the first separation above the stop is
the same in either direction. More explicitly, on the given
centre at \(\mu>\delta\) the leading polynomials both vanish at
zero and have the same distinct roots. A nonzero root signals
exactly an outside root separating at that exponent, by factoring
into Puiseux roots. This proves the claim.

### Using the genus and the pencil together

**Corollary PlaneCoupledPencilGenus.**
For a separated list set \(m=\deg H_B\), \(D_H=(H_B)_\infty\), and
\(E=((A)_\infty-pD_H)_+\), so \(\deg E=N-pm\) by (11).
If \(m\) is prime, \(A\) and \(H_B\) generate the generic curve
field over \(\mathbb C(B)\). Indeed \(A\in\mathbb C(B,H_B)\)
would give a rational intermediate slice of degree \(N/m>1\),
contrary to PlanePositiveSliceGenus. Thus the
[pole-divisor genus argument](SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#a-genus-bound-from-the-pole-divisor)
gives the following test for arbitrary prime \(m\), and in fact
whenever the two functions generate:
\[
  2g_B=2-N-r_B+q\left(\sum(\theta L/s-l)+2c\right)
            \le (m-1)(2N-pm-2).                                 \tag{12}
\]
Indeed for large \(a\), the \(\sum_{j=0}^{m-1}(a-pj+1)\)
functions \(H_B^i A^j\), \(0\le i\le a-pj\), are independent
in \(L(aD_H+(m-1)E)\). [Riemann–Roch](https://stacks.math.columbia.edu/tag/0B5B)
gives (12). On this smooth projective geometrically integral
curve over \(\mathbb C(B)\), the degree is eventually greater than
\(2g_B-2\), so the dual term vanishes. Equivalently one can count on a
general complex level. The degree of each function, the genus,
and the degree of the map onto the joint image persist on an
open set by spreading out the finite maps and divisors. The exchanged
inequality, when applicable, uses exactly the same \(c\).
These tests can be used without knowing \(m\) if the interval
in (11) is short. For composite \(m\) generation must be checked
or the test restricted accordingly.

## Sheet degree and the reduced ratio

**Theorem PlaneReducedRatioSheetBound.**
Every frame reduced on
both sides satisfies \(N\ge2\max(p,q)\).

Take \(p>q\). In each row of the pole table \(qk/s\ge1\), so
\(n\ge p\theta\). If \(N<2p\), there is a single group with
\(\theta=1\), and \(k<2s/q\le 2p/q\le p\). It is separated by
PlanePoleSeparation. Now (11) gives the contradiction
\(2\le\deg H_B<2\). In particular \(p\ge3\) excludes all
\(2\le N\le5\). It also excludes ratio \(3/8\) at nine
sheets directly, since \(9<16\), without estimating partial degrees.
This estimate concerns the ratio in a frame
reduced **on both sides**. A triangular shear can make one of
the reduced integers equal to one and the other arbitrarily large.

## Closing six sheets

**Theorem PlaneSixSheetExclusion.**
No complex polynomial plane
Keller map has generic field degree six.

Reduce both sides and order them by \(p>q\). The sheet bound forces
\((p,q)=(3,2)\). With \(s=3\) one would have \(2k\equiv1\bmod3\)
and \(n=2k\theta\), hence \(n\ge4\). It would have to be the sole
group, but \(k\theta=3\) is then impossible. With \(s=1\) one
needs \(k=\theta=1\). With \(s=2\), \(k\theta\) is odd and
\(n=3k\theta\), so there must be two such groups, both with
\(k=\theta=1\). Thus the possibilities are

| Groups | \(A\)-poles | Opposite poles | \(g_B\) | \(g_A\) |
|---|---|---|---:|---:|
| one with \(s=1\) | \(3,3\) | \(2,2,2\) | \(2c\) | \(1+3c\) |
| two with \(s=2\) | \(3,3\) | \(1,2,1,2\) | \(2c-1\) | \(3c-1\) |

Indeed (7) gives respectively \(R_B/2=R_A/3=3+2c,2+2c\).
One can see the parity distinction directly. The lifted involution
on the \(B\)-caps fixes both poles and exactly the simple opposite
poles over zero. Its fixed point count is two or four, respectively.
Summing (1) and using (8) of PlaneSliceRotation gives the indicated
even or odd parity of \(g_B\), even without the explicit models.

Both lists are separated. Hence \(H_B\) has degree two and has
simple poles exactly at the two poles of \(A\). By (12), \(g_B\le2\).
The elliptic exclusion in PlaneEllipticPoleProfiles and positive
genus give \(g_B\ge2\). This eliminates the second row. The first
would have \(c=1\) and \(R_B=10\), so the numerical genus test
alone leaves precisely the equality at issue in this reduced frame.

In the first row translate \(w\) to centre \(Q\). By (4),
\[
          Q=C(w^2-a),\qquad P=C'(w^3-\tfrac32 a w),\qquad a\ne0 .
\]
Indeed the coefficients of degrees three, two and one in
\(3P Q'-2P'Q\) determine the three lower coefficients of \(P\).
The leading term of \(H_B\) is \(x^{1/d}C''w\) with
\((C'')^2=C\) by PlaneSeparatedPencil. At both roots of \(Q\)
the limiting quotient \(A/H_B^3\) is the same constant
\(\lambda=-C'/(2(C'')^3)\). Both roots lie in this one chart
since \(s=1\). Consequently \(V=A-\lambda H_B^3\) has polar
divisor at most \(2D_H\). It still generates with \(H_B\).
For large \(a_0\) the \(2a_0\) independent functions
\[
  H_B^i\ (0\le i\le a_0),\qquad
  V H_B^i\ (0\le i\le a_0-2)
\]
lie in \(L(a_0D_H)\) of dimension \(2a_0+1-g_B\). Thus
\(g_B\le1\), the final contradiction.

The use of the reduced frame here is existential. An initial
coordinate with cost ten need not stay fixed under the two-sided
reduction. Excluding the map in one frame excludes it in all of
them. The direct bound above keeps the given coordinate fixed.

### Limits

The common correction counts topology inside the deleted disks.
The cyclic data do not determine it. For larger lists the first
uncontrolled cases of (9) include a close conjugate when
\(\theta>1\), and a close distinct group when (10) permits one.
Even under separation a composite pencil may generate a proper
intermediate curve together with \(A\). Positive genus rules out
a rational intermediate curve only. These are restrictions on
hypothetical maps, not a proof of plane inversion in general.
