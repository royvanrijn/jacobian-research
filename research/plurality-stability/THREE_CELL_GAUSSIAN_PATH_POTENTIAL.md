# Gaussian windows and angular moments for three-cell junctions

Let \(A\) be a balanced planar maximizer at \(r=\cos\theta>0\),
\(h=\sin\theta,\ e=2\sin(\theta/2),\ \lambda=h/r,\ f=\phi(0)\)
and \(P_*=3f/2\). Use \(F_i=T_r1_{A_i}\), centered winner
prices \(\beta_i\), and the [MR4 count](THREE_CELL_RATIO_REGRET.md#a-necessary-sum-over-trivalent-junctions-at-larger-angles)
\[
 Z=\frac13\sum_{|p|\le11.1} e^{-|p|^2/2}
               \sum_i \min(1,\ell_{pi}/(2fh)).
\]
Here \(p\) ranges over genuine trivalent junctions, the paths
continue by tag at four-valent contacts and \(\ell_{pi}\) is
the length to the next trivalent vertex, possibly infinite.
Let \(T\) be the regular simplex, \(N_A(t)=1-S_{\cos t}(A)\),
\(W_A=2N_A(\theta)-N_A(2\theta)\). The conditional triangle slack
\(w\) of [RT1](THREE_CELL_RECEIVER_TRANSFER.md) has Gaussian
mean \(W_A\). Write (R) for \(W_A\le W_T\), and (C) for (R)
together with \(S'_r(A)\le S'_r(T)\) at fixed partitions.

* **GP1.** The Gaussian interface measure satisfies the simultaneous
  moment and window inequalities (1)–(3) below at every receiver.
  At \(h\le.008\), (6b) includes curvature and tangent variation
  in the same bound as the weighted number of junctions.
  Under (R), \(Z<21.8\) for \(h\le.008\), improving to \(Z<20.3\)
  for \(h\le1.75\cdot10^{-5}\).
* **GP2.** Under (R) alone for \(0<\theta\le10^{-6}\), the
  adjusted triple tie is unique, regular, in \(B_{.33}\), with
  three proper arms of distinct pair tags. Additional binary
  components are allowed. In particular **\(Z\le1\)**.
* **GP3.** Under (C) for \(0<\theta\le u=1.75\cdot10^{-5}\),
  \(A=T\) up to symmetries and null sets. Every nonsimplex
  [RR8 minimum-ratio witness](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
  therefore has \(u<\theta<\arccos(.90264)\). For \(0<t\le u\),
  failure of optimality or uniqueness in \((0,t]\) forces a
  strict value failure in \((t,2t]\).

GP2 uses a different comparison from GP1. At
\(10^{-13}\le\theta\le10^{-8}\) the derivative hypothesis of MR4
and (R) would require a nonsimplex maximizer to have
\(Z>.38+3\cdot10^{-8}/h\ge3.38\). GP2 contradicts this, with
\(h\le10^{-8}\) also covered since \(\sin(10^{-6})>10^{-8}\).
[AA1](THREE_CELL_ARM_ALIGNMENT.md) handles smaller angles under
(C). This particular exclusion was already covered by
[NI3](THREE_CELL_NETWORK_INTERACTIONS.md). GP3 extends the later
[SPK3](THREE_CELL_SLACK_PACKING.md) range. The
[unrestricted intervals](THREE_CELL_COVERAGE.md#unrestricted-intervals)
are unchanged.

## Which parts of the integer programming argument transfer

In [Letwin, Reis and Rothvoss, *Integer programming in single-exponential time*, v1, §§2–4 and 8](https://hexagonmath.org/pdf/2612.01564v1)
the section potential takes a supremum of integrals over affine
sections normalized by a lattice determinant. There are three
distinct uses of geometry.

* Lemma 2.3 first puts the visible covariance between \(I/2\)
  and \(2I\). A selected dual block of dimension \(d>0\)
  gives a bound \(C^d\Phi\) for the **sum** of child potentials
  for any shift. Its proof uses midpoint log-concavity and a
  lattice overlap estimate. At \(d=0\) it gives covering and a
  gap for proper sections. A label may have two separated pieces
  missing their midpoint. Junctions also lack a lattice packing
  hypothesis. Below a quadratic variation bound controls overlap
  even for coincident receiving disks.
* Lemma 2.4 charges a change of projection to the number of
  coordinates revealed. The orthogonal splitting of distance and
  integration in (3.2) survive for measurable fibers wherever
  the integrals exist. The selected quotient determinant bound
  has no counterpart supplied by a partition. We normalize
  changes of Gaussian window by their exact Hilbert norms.
* Lemma 2.5 tests the second moment of the nearest-point residual
  \(R\) in the Gaussian distance law. The convex projection
  derivative, the finite stretch estimate using log-concavity
  and the passage to the fiber over the mean cannot be assumed
  here. For example for \(\{-a,a\}\) on the line, \(a>0\), the
  distance integral is \(W=1+2\int_0^a e^{-\pi t^2}dt\).
  The logarithmic stretch derivative \(2ae^{-\pi a^2}/W\)
  equals \(1-2\pi\mathbb E R^2>0\) by direct integration.
  The nearest-point map has derivative zero almost everywhere.
  Its jump invalidates the identification with the mean
  ordinary derivative.

Section 8 uses nested section suprema with powers \(32^{-j}\)
in (8.2). The bottom power one allows summation at a branch.
For interfaces even repeating the same window twice would
double its contribution. The cross terms in (3) price that
repetition. The [Lean project](https://github.com/btletwin/ip)
also separates the accounting from the inputs. See
[GaussianTree, State.stretch_credit](https://github.com/btletwin/ip/blob/main/Geometry/IPGeometry/GaussianTree.lean),
[Nested](https://github.com/btletwin/ip/blob/main/Geometry/IPGeometry/Nested.lean)
and the [Gaussian reduction conditional on Implements](https://github.com/btletwin/ip/blob/main/Geometry/IPGeometry/GaussianMain.lean).
These are methodological references. No integer programming
theorem or Lean verification is used as a PIS premise.

## One measure for all incident paths

Write \(\Sigma\) for the regular jumps in \(B_{12}\), tagged by
the three unordered pairs. On tag \(i=jk\) put
\(a_x=|\nabla(F_j-F_k)|,\ b_x=2rf/(ha_x)\ge1\). Fix any \(y\)
and use the coordinates and finite measure
\[
 z=\sqrt r(x-y)/h,\qquad
 d\mu=\frac{r}{h^2}e^{-|z|^2}\,
       \frac{\exp(-(1-r)|x|^2/(2(1+r)))}{2\pi a_x}\,ds_x .
\]
For \(g\in L^2(\mu)\) real put \(U_{i,n}=\int_i g z^{\otimes n}d\mu\),
\(\bar U_n=\sum_i U_{i,n}/3\). Then
\[
 \sum_{n\ge0}\frac{\|\sum_i U_{i,n}\|^2+
             \tfrac32\sum_i\|U_{i,n}-\bar U_n\|^2}{n!}
                 \le\int g^2d\mu .                              \tag{1}
\]
Indeed insert the extra multiplier \(g\) in both cylinder
tests of [MR5](THREE_CELL_RATIO_REGRET.md#bounding-the-junction-sum-without-separation).
The kernel in these coordinates is \(c_{ij}e^{z\cdot z'}\)
with \(c=\tfrac32 I+\tfrac12{\bf1}{\bf1}^{\mathsf T}\).
Expanding gives (1) on compact regular pieces. The constant
term with \(g=1\) bounds their mass by one. Exhaust and use
density, first for each finite sum and then by monotonicity.
In particular **any** disjoint path pieces can be weighted by
different real constants or functions, including zero on the
other pieces. This uses the
[KC1 reciprocal-gradient test](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md).

For \(m=\mu(\Sigma)>0\) let \(G=\mathbb E zz^{\mathsf T}\) under
\(\mu/m\). Taking \(g=1\) gives
\[
 m(1+|\mathbb Ez|^2+\tfrac12\|G\|_F^2)\le1 .                   \tag{2}
\]
For example directional variance at least \(v\) implies
\(m\le(1+v^2/2)^{-1}\). The centered covariance is bounded by
the raw second moment in positive semidefinite order. There
is no universal strict improvement from this algebra alone.
Three equal tag masses at \(z=0\) of total mass one obey all
of (1), by the eigenvalues \(3,3/2,3/2\) of \(c\).
This is a test of the relaxation only.

Dualizing the first square of (1) gives
\(\int |P|^2d\mu\le\sum n!\|P_n\|^2\) for
\(P(z)=\sum\langle P_n,z^{\otimes n}\rangle\) with symmetric
coefficients. Use Cauchy–Schwarz against \(g\), then take
\(g=P\). Finite norm gives locally uniform convergence by the
exponential series. For any finite family of symmetric matrices
\(-I<B_j<I\), set \(P_j=\exp(z^{\mathsf T}B_jz/2)\). Thus
\[
 \left(\int P_iP_j\,d\mu\right)_{ij}\preceq
           \left(\det(I-B_iB_j)^{-1/2}\right)_{ij}.              \tag{3}
\]
For a single matrix, diagonalization gives a product of the
series \(\sum_n\binom{2n}n(b/2)^{2n}=(1-b^2)^{-1/2}\).
For the mixed product, the coefficient pairing is
\(\mathbb E[P_i(Z)\overline{P_j(Z)}]\) for
\(Z=(X+iY)/\sqrt2\) with independent standard planar normals.
This follows by integrating monomials in polar coordinates in
each complex coordinate. For positive definite \(B_i,B_j\)
one can equivalently apply the pairing to
\(\mathbb E_X e^{z\cdot B_i^{1/2}X}\) and its counterpart for
\(j\). It gives \(\mathbb E e^{X^{\mathsf T}B_i^{1/2}B_j^{1/2}Y}\),
the stated determinant by two Gaussian integrals. Absolute
integrability follows from the strict norm bounds. The identity
extends by real analyticity on the open matrix balls, with
locally uniform domination in the complex integral.

In particular Jensen bounds \(m\) by
\(\exp(-\operatorname{tr}(BG))/\sqrt{\det(I-B^2)}\).
In an eigenbasis of \(G\) choose each \(b\in[0,1)\) by
\(b/(1-b^2)=\lambda_i(G)\), minimizing that factor.
If a candidate stationary partition with regular interfaces
violates (3), take the offending linear combination for \(P\).
The test \(g=P\) then violates (1), so at least one of the
two original tests has strict reverse sign. Compact smooth
approximation, an odd cutoff of the extra coordinate and the
two mass corrections of [G1](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds)
give a profitable deformation of its **cylinder** under the
regularity and stationarity hypotheses there. This is the
deformation alternative available here. We have no inference
of a profitable planar affine stretch.

For any measurable choice of unit-norm window \(P_y\) in the
coefficient norm above, define
\[
 C(x)=b_x\int w(y)e^{-|z|^2}P_y(z)^2\,d\gamma_2(y).
\]
Integrating the dual bound and using
\((1-r)/(2(1+r))\le h^2/4\) for \(h\le.008\) yields
\[
                \int_\Sigma C(x)\,ds_x
                \le4\pi fh\,e^{36h^2}W_A .                     \tag{4}
\]
A receiver can choose its own direction, scale or combination
by (3). For instance normalize a combination by the square
root of the right quadratic form, omitting zero combinations.
One can also apportion \(C(x)\) between overlapping path
requests with nonnegative fractions summing to at most one
at each \(x\). The choice may depend on the receiver inside
the integral. This permits charging the actual gradient,
chord shortening, slack and overlap together. It controls
the missing perimeter of short paths below. The curvature
term in (6b) comes from retaining the gradient loss.

## A shared angular budget at a triple tie

Fix \(p\) with \(F(p)=(1/3,1/3,1/3)+\beta\).
For \(h\le.008\), uniform \(v\) on the unit circle, \(0\le t\le B=.47\),
and \(a\le1/3-.4h\), we have
\[
 \mathbb E_v w(p+htv)\ge a-.572t-.27t^2 .                       \tag{5}
\]
The Hessian estimate in MR5 pays .484 in the last term.
To prove (5) let \(L_i(X)=1_{A_i}(rp+hX)\) under a standard
planar normal \(X\), and \(D_i(v)\) indicate a measurable
maximizer of the unpriced \(F_i(p+htv)\). Put \(d=rt\), first taking \(d>0\), and
\[
 H(v,X)=e^{dv\cdot X-d^2/2},\qquad
 V(X)=\frac2d\mathbb E_v v H(v,X),\qquad
 x^2=\sum_i|\mathbb E V L_i|^2,\quad y^2=\sum_i|\mathbb E vD_i|^2.
\]
We have \(x\le x_*=P_*\), \(y\le y_*=3/(2\pi)\).
For a rotationally symmetric vector \(U\) and any assignment,
the assigned integral against its three moment vectors is
their squared norm sum. It is at most the integral of the
maximum, equal to \(\mathbb E|U|\) times their triangle
perimeter divided by \(2\pi\). This perimeter is at most
three times the square root of that sum, as in
[RR13](THREE_CELL_RANK_ROUNDING.md#the-score-area-and-its-multiplicity).
Apply this to \(v\) and to \(V\). For the latter, with
\(R=|X|\), expansion in the polar angle gives
\[
 |V|=e^{-d^2/2}R\sum_{j\ge0}
       \frac{(d^2R^2/4)^j}{j!(j+1)!},\qquad
 \mathbb E|V|\le\mathbb E R .
\]
Indeed \(\mathbb E R^{2j+1}/\mathbb E R=2^j(3/2)_j\)
with rising factorial \((3/2)_j\le(j+1)!\).
This projects out the **whole** first circular harmonic,
including contributions of higher odd degrees.

The mean maximum is \(\sum_i\mathbb E_{v,X}D_i L_i H\).
The constant 1 in \(H\) contributes at most \(1/3+.20h\)
by [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md). Its first
circular harmonic \(d v\cdot V\) contributes at most \(dxy\).
The Gram kernel of \(H-1\) in \(X\) is
\(e^{d^2 v\cdot v'}-1\). Its eigenvalue on first harmonics is
\(d^2\mathbb E V_1^2/2\), by rotation symmetry. On that
subspace only odd powers contribute. Each has eigenvalue at
most \(1/2\) by the binomial expansion of \(\cos^n\). Hence
\(\mathbb E V_1^2\le\sinh(d^2)/d^2<\nu=1.009\).
On the complementary subspace every surviving power has
degree at least two and largest eigenvalue at most \(1/2\)
by the same binomial formula. So the norm of the remaining
integral operator from circle to Gaussian plane is at most
\[
 \sqrt{(e^{d^2}-1-d^2)/2}\le kd^2,\qquad
 k=\sqrt{(e^{B^2}-1-B^2)/2}/B^2 .
\]
Its range is orthogonal to \(1,V_1,V_2\) by Gaussian
integration and the diagonalization just used. Subtract
\(1/3\) from each \(D_i\) since the labels sum to one and
the remaining kernel has zero Gaussian mean. Removing their
first harmonics leaves squared norm \(c-2y^2\), \(c=2/3\).
Projecting the \(L_i\) off \(1,V_1,V_2\) leaves squared norm
at most \(c-x^2/\nu\). The excess over the constant term is
therefore at most
\[
 dxy+kd^2\sqrt{(c-x^2/\nu)(c-2y^2)} .
\]
This is bounded by the value at \(x_*,y_*\). To see it, use
\(2ab\le l a^2+b^2/l\) on each product, with
\(l=y_*/x_*\) and \(l=\sqrt{(c-2y_*^2)/(c-x_*^2/\nu)}\)
respectively. Both combined coefficients on the squared
variables are positive through \(d=B\). Doubling the bound
gives at most \(.572t+.27t^2\). Since \(w\ge1-2\max F_i\),
this proves (5), including \(t=0\) by the price bound.

## The path integral

Use (3) with \(B_1=.06 I\), so the kernel in (4) becomes
\((1-.06^2)\exp(-.94r|x-y|^2/h^2)\). Write \(c_0=.94\).
We use two rows of bounds \((U,a,b)\) with \(h\le U\).
\[
 (.008,.33013,.413),\qquad (u,.33332,.417).
\]
On a path at arclength \(hs\) from \(p\), \(0\le s\le1\),
set \(v_s=\min(.5,1/3+U/4+.2s)\). Define
\[
 \begin{split}
 A(t)&=a-.572t-.27t^2,\quad
 D(t)=1_{\{t\le b\}}(a-.79789t),\\
 I-Hs&=\int_0^B t(1-c_0t^2)
       [A(t)-2c_0st(A(t)-D(t))]\,dt,\\
 K(s)&=(1-.06^2)\exp(-11.1UB-U^2B^2/2-c_0s^2+
                 \Phi^{-1}(v_s)^2/2)(I-Hs).
 \end{split}
\]
Then
\[
 C(x)\ \ge\ h^2 e^{-|p|^2/2}K(s).                              \tag{6}
\]
Indeed \(A\ge D\ge0\), and \(w(p+htv)\ge D(t)\) by the
pointwise MR5 estimate. Average the angular exponential over
this uniform part using Jensen. On the excess use the lower
bound \(1-2c_0st\ge0\), with (5). Here one can lower the
kernel first by replacing \(r\) by one. The chord to \(p\) is
at most \(hs\). The remaining radial factor is bounded below
by \(1-c_0t^2\). For \(b_x\) use the
[SPK1 gradient estimate](THREE_CELL_SLACK_PACKING.md#charging-the-two-ends-of-the-same-path).
The third coordinate is at least \(1/3-.20h-fs\) and the two
tied scores differ by at most \(.30h\). Thus each tied score is
at most \(1/3+.25h+.2s\). Sorting the projected Gaussian at
fixed mass gives \(b_x\ge e^{\Phi^{-1}(v_s)^2/2}\).

For \(q=\ell_{pi}/(2h)\), charge the first
\(h\min(1,q)\) of each incidence. These pieces are disjoint
up to length zero and lie in \(B_{12}\). Write
\(J(q)=\int_0^{\min(1,q)}K(s)\,ds\).
Since \(K\) decreases, \(J(q)\ge J(f)\min(1,q/f)\).
Using \(W_A\le.0601\lambda^2\) from RR12, (4) gives
\[
 Z\le \frac{4\pi f(.0601)e^{36U^2}}{3(1-U^2)^2 J(f)} .
\]
The checker uses \(J(f)/f\ge J(.399)/.399\) and right sums
in steps .001. The two upper bounds are below 21.8 and 20.3,
respectively. This proves GP1.

### Curvature in the same integral

In fact (6) retains a positive curvature term **in addition**
to the length charge. At a regular point put
\(b_0=e^{\Phi^{-1}(v_s)^2/2}\), \(d=\lambda|\kappa(x)|\)
for geometric curvature \(\kappa\), and write
\(A=1/b_x=\lambda a_x/(2f)\). We claim
\[
 A+\frac{d^2 A^2}{16 f^2}\le\frac1{b_0},\qquad
 \frac{b_x}{b_0}\ge
 R_s(d):=\frac{1+\sqrt{1+d^2/(4f^2 b_0)}}2 .                    \tag{6a}
\]
To see this take independent standard normal coordinates
\(T,N\) along the tangent and normal at \(x\) in the posterior
sample \(rx+h(T\tau+Nn)\). Let \(p_j(T),p_k(T)\) be the
conditional probabilities of the two incident labels given
\(T\), and \(V=\operatorname{Var}p_j+\operatorname{Var}p_k\).
Sorting in \(N\) and using \(I''=-1/I\le-1/f\) for the
Gaussian profile \(I=\phi\circ\Phi^{-1}\) gives
\[
 2f A\le\mathbb E[I(p_j)+I(p_k)]
 \le I(F_j)+I(F_k)-V/(2f)\le 2f/b_0-V/(2f).
\]
The bound extends to probabilities zero and one by continuity.
Differentiating the level equation twice as in KC2 gives
\[
 2fAd=\lambda^2|\partial_{\tau\tau}(F_j-F_k)|
       =|\mathbb E (T^2-1)(p_j-p_k)|\le 2\sqrt V .
\]
Combining proves the first inequality and solving the quadratic
gives the second. It is important here that the tangent test
and normal sorting use the same posterior.

In units of \(h\) let the path be \(X(s)=(x(s)-p)/h\) with
unit tangent \(\tau(s)\). The chord saving is
\[
 E(s)=s^2-|X(s)|^2
   =\tfrac12\int_0^s\int_0^s|\tau(t)-\tau(v)|^2\,dt\,dv .
\]
In (6) we can retain \(e^{c_0 E(s)}\) since the angular
excess used only the upper bound \(s\) on the chord. Thus
for the same incidences as in \(Z\), (4) gives
\[
 3ZJ(f)+\sum_{p,i}e^{-|p|^2/2}
 \int_0^{\min(1,q)} K(s)
       [e^{c_0E(s)} R_s(d(s))-1]\,ds
 \ \le\ 4\pi f\,e^{36h^2} W_A/h^2 .                             \tag{6b}
\]
This controls tangent variation over nested intervals and
charges curvature quadratically at small \(d\) and linearly
at large \(d\). There is no charge for a corner at a vertex.
In particular a very short straight path still pays only
proportionally to its length. The reported numerical bounds
discard the nonnegative second term.

## Using the same slack on very short paths

For GP3 take \(1.44\cdot10^{-5}\le\theta\le u\), so
\(1.43\cdot10^{-5}<h\le e\le u\). Use the second row in (6).
When \(q\le.13\), use a second estimate of the **same**
\(C(x)\). A contributing path meeting \(B_{11}\) has two
distinct trivalent ends. Artificial cuts are farther away,
and a trivalent end has only one germ of its tag. At both
ends \(F\) equals the same adjusted target. In the chord
direction \(n\), Taylor's formula and the MR5 second
derivative bound give
\[
 D_p=\max_i|\lambda\partial_n F_i(p)|\le 2\phi(1)q .
\]
Here the score in units \(\lambda\) has second derivative
bound \(2\phi(1)\), and the chord length in those units is
at most \(2rq\). Use the quantitative estimate in the
[UC7 proof](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md#where-a-balanced-center-can-move-quickly)
at width \(h\),
\[
 Q(p)=\int e^{-|z|^2} w(p+\lambda z)\,\frac{dz}{2\pi}
      >.060812-1.187(.322D_p+D_p^2).                           \tag{7}
\]
For clarity, we use only the lower bound. The
[PM12 second tree](THREE_CELL_PREDICTOR_MASSES.md#uniform-rank-of-the-winner-scores)
requires target error at most \(10^{-4}\), here at most
\(.20u\), and \(3r^2\in[2.42,3]\). The predictor shift in
total variation is at most \(11.1 f\lambda/\sqrt2<.0066\).
The auxiliary costs using \(y_i^2+1.1z_i+.0011\) obey the
tree rows for any \(D_p\) by UC7. Restoring the directional
terms costs at most \(1.187(.322D_p+D_p^2)\) in \(Q\).
Neither a local upper bound for \(Q\) nor the central
diameter assertion of UC7 is used.

Truncate (7) at \(|z|\le2.5\), losing at most
\(.67e^{-6.25}\) since \(w\le4/3+.4u<1.34\).
For \(s\le q\), \(c_0/r<1\) and the displacement in units
\(\lambda\) is at most \(q\). Thus (6) also holds with
\(K(s)\) replaced on this path by
\[
 (1-.06^2)e^{-11.1t_0-t_0^2/2-5q-q^2}(Q(p)-.67e^{-6.25}),
 \qquad t_0=2.5u/(1-u^2).
\]
Here \(b_x\ge1\) and \(\lambda^2\ge h^2\). This is above
\(.0157\), sufficient to pay \(1.002(.5+.045)/37\).
We take the better bound on each piece, never adding the
two lower bounds for the same slack.

Follow [SPK1 (2)](THREE_CELL_SLACK_PACKING.md#charging-the-two-ends-of-the-same-path)
using the whole path for \(q\le.7\). The preceding estimate
handles \(q\le.13\). For \(.13<q\le.7\) the checker verifies
\[
 1.002 q\left(.045+\frac1{2q}\int_0^{2q}\bar\Phi(t)\,dt\right)
              <37J(q).
\]
Use the left endpoint for the decreasing average tail and
the right endpoint for \(J(q)/q\). For \(q>.7\) the SPK1
one-end tail bound at \(a=1.35\), including the factor 1.002,
is below \(37J(.7)\). The coefficient 37 thus replaces 46.2
in SPK1 for arbitrary networks. In particular very short paths
pay their cost proportionally to their length.

## Two routes to the sector estimates

Write \(\delta_A=P_*^2-W_1(A)\) and use the polar frame of
[MR1](THREE_CELL_RATIO_REGRET.md#a-balanced-estimate-for-the-polar-factor).
For a comparison partition \(B'\) write \(D,D_1\) for the
changed mass and first absolute moment, and
\(\mathcal E(B')=P(B')-P_*+L(B')\) for its orientation error
as in NI2. We use [CPV (13)](THREE_CELL_CENTROID_PENALTY.md#keeping-the-short-loops-in-the-perimeter-account)
\[
 \delta_A\le\tfrac{100}3(P(B')-P_*)+800D^2+1.7D_1.
\]
It applies to any such comparison by CPV1. The translated
tripod lower bound \(P(B')\ge P_*-6D^2\) applies when
\(\sqrt2D<1/12\).

**Without the derivative.** By SE2 and MR2 it remains to
treat \(10^{-9}\le\theta\le10^{-6}\). Take one outcome of
[RR1](THREE_CELL_RANK_ROUNDING.md#the-threshold-law) with
\[
 P(B')+12D<P_*+13.2\theta .
\]
Indeed the respective expectation bounds in MR1 are
\(P_*+5.51\theta\) and \(.64\theta\) by maximality and (R).
First \(D<.05\), then \((12-6D)D<13.2\theta\) implies
\(D<1.14\theta\). Also
\(D_1\le11D+(11+1/11)e^{-60.5}<13\theta\).
The saving \(400D\) in the perimeter term absorbs
\(800D^2+1.7(11D)\), so \(\delta_A<441\theta\).
This use of the same outcome for both costs avoids a large
second moment allowance.

**With the derivative on the new band.** In SPK1 notation
the bound with coefficient 37 gives, by MR (2) and NI1,
\[
 P_*-.075h\ge J_{\rm surf}\ge J_s+e^{-1900h^2}
 [(1-10^{-20})P_0-37(2f)e^{36h^2} W_A/h].
\]
The two-tag row uses \(z=.431,c=.045\) as before.
Thus \(P_0+J_s<P_*+1.72h\). For the filled comparison
\(P(B')<P_*+1.721h-J_s\), with the same bounds
\(D\le5hJ_s+e^{-60.5}, D_1\le60hJ_s+12e^{-60.5}\)
as SPK (3). First \(D<4h\), then \(J_s<2.17h\) by the
tripod lower bound, so \(D<11h^2,\ D_1<131h^2\).
Consequently \(\delta_A<58h\).

Both deficits are below \(72.3(1.44\cdot10^{-5})\), so the
[SPK1 polar argument](THREE_CELL_SLACK_PACKING.md#directional-second-moments-and-prices)
gives \(L(A)\le1.245\delta_A\) and least centroid singular
value above .39. Since \(L(B')\le L(A)+D_1\), the bounds
on both \(L(B')\) and \(\mathcal E(B')\) are the following
\(\epsilon\). Here \(U\) bounds \(\theta\), \(l\) is a
lower bound on \(h\) and \(D_*\) bounds \(D\).

| Input | \(U\) | \(l\) | \(\epsilon\) | \(D_*\) | \(\tau\) | seed subtraction |
| --- | --- | --- | --- | --- | --- | --- |
| (R) | \(10^{-6}\) | \(9.99\cdot10^{-10}\) | .0006 | \(1.14U\) | .0005 | .00042 |
| (C) | \(u\) | \(1.43\cdot10^{-5}\) | .00130 | \(11U^2\) | .0069 | .0063 |

Use a fresh translated rounding in
[DF (2)](THREE_CELL_DIRECTIONAL_FLUX.md#a-first-moment-bound-from-translated-rounding)
with these \(\tau\). The MR1 retained levels have
\(D_C\le1101\theta\), so \(D_C+.4\tau<.023\) suffices.
Use the averaged square of CPV2 and the DF1 tail \(T_9\)
with denominator \(l\). In the first row bound the quadratic
tilt of disagreement on the radius-nine disk by \(41\tau^2\).
In the second row use SPK (4). In detail the weighted
perimeter bounds in the latter are still \(2,3.01\) from
the orientation error and the \(1.721h\) excess. The change
of labels costs at most \(162D\) before normalization, giving
the same directional second moment bound 2.04. Thus for
\(k_0=1/(2f)\), the two price spans divided by \(h\) are at most
\[
 \frac{\sqrt2}{.39(1+r)k_0r\tau}
 [6((1101U+.8\tau)(.64U)+.16\tau^2)+10^{-24}
       +T_9+c\tau^2+5.51U e^{9\tau}]
\]
with \(c=41P_*,.54(2.04)\) respectively. Both are below .045.

### Common geometric tests

Apply the [SPK2 proof](THREE_CELL_SLACK_PACKING.md#enlarging-the-disk-for-counting-centers)
with the following changes, all tested separately in the two rows.

* In [SE (2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
  keep the .055 row starting the improved coefficient at 260.
  For centers in \(B_{.6}\) use radius .011 and start at 245.
  The latter density bounds .99 and 1.01 still hold.
  In each row \(k(n-200)>20\) with the .84 coefficient at
  the respective start \(n\), giving area above 100 by the
  quadratic bound. The 1.36 coefficient thereafter gives
  area fractions above .075 and .10 respectively at the full
  radii, in units of squared radius.
* For the DF2 seed use \(R<3,\ b\le.2\) and the .055
  initialization. In the conditional Gaussian comparison of
  MR2 use .00022 in both constant exponents and .00011 for
  the coefficient of \(|z|\), retaining .411 by SE1.
  The seed subtraction in the table covers
  \(1.36(260U+.00022(.2))\). In the formula for \(V_b\)
  subtract \(D_*/\rho(R)\) inside the parentheses, where
  \(\rho(R)=e^{-R^2/2}/(2\pi)\).
* Reuse the two-radius strips with the .90 credit, disk
  estimates through 1.2 and all 60 arcs of the moving front.
  The comparison partition enters only by its positive seed,
  regret and orientation error. For the RR1 outcome the
  divergence and slicing estimates use finite-perimeter
  traces as in [DF2](THREE_CELL_DIRECTIONAL_FLUX.md#an-integrated-lower-bound).
  Propagation uses the prices of the original maximizer.
  The internal cut, common omission and the .33 degree test
  of SPK2 then apply, using the same two-center packing
  thresholds and the same PM12 rank test. The width and
  shift allowances are checked at each \(U\).

Thus the unique regular tie and the three arms follow in
both rows. In the first, the three lengths are infinite so
\(Z=e^{-|p|^2/2}\le1\), proving GP2.

### Signed comparison for GP3

In the second row restart the
[SPK3 second perimeter estimate](THREE_CELL_SLACK_PACKING.md#the-second-perimeter-estimate).
The radial moment 3.01 gives the .76 coefficient as there,
since \(220u+100u^2<.004\). For the starts and cross terms
the factors \(1+3.31h,1-1.66h\) still apply. Thus
\(P_0+J_s-P_*<1.6h^2\). The cutoff costs less than
\(.001h^2\). In CPV (13) use \(D<11h^2\) and absorb
\(102hJ_s\) in the negative perimeter term. This gives
\(\delta_A<54h^2,\ L(A)<65h^2\) by MR1, and the retained
orientation error is below \(67h^2+10^{-19}<5.2\cdot10^{-8}\)
by the same short-loop flux comparison. The enlarged radius
now gives the .024 depth exclusion in \(B_{.6}\) since
\[
                .10\rho(.611)(.013)(.011)^2>65u^2 .
\]
The .055 row gives SE (3). Thus AA (2)–(3) give displacement
below .00162 and directions within .0015 radians.
[UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md) applies through
displacement \(2\cdot10^{-13}\). Above it the SE3 returns and
the centered marginal correction of CPV3 still give coefficients
\(56,135,685,.025,.085\), hence the same strict SE (6)
contradiction. The checker re-evaluates the width-dependent
terms. SPK3 handles the lower angles. This proves GP3.
RR8 supplies (C) at a minimum ratio. For the doubling claim
maximize the gain over angles through \(t\), choosing a
nonsimplex maximizer at an equality-only failure as in SPK3.
The left derivative supplies the derivative sign, so (R)
fails. The gain at the doubled angle strictly exceeds twice
this maximum, forcing the angle into \((t,2t]\).

## Obstructions and replay

* In the [thin spectator example TL1](THREE_CELL_THIN_SPECTATOR_SURFACE_OBSTRUCTION.md)
  each of six extra vertices has one saturated incidence and
  two sides of length at least \(.1h\). The central vertex
  contributes one. Thus \(Z\ge1+2e^{-8h^2}(1+.1/f)>3.49\)
  for \(h\le.008\), even with balance and the derivative sign.
  TL1 loses stability. The maximality input cannot simply be
  dropped in favor of these two tests.
* The [balanced short lenses](THREE_CELL_BALANCED_SHORT_LENS_CLUSTER_OBSTRUCTION.md)
  admit arbitrarily close genuine junctions while resisting
  all balanced edits in the three \(h/100\) windows. Equation
  (7) uses the surrounding predictor distribution. The
  cylinder variation requires global stability. Neither
  argument implies a profitable edit confined to those disks.
* The estimates leave the full value comparison on
  \((u,2u]\) open. Even for a fixed mixing profile the
  integrated bound (4) pays for weighted length. Arbitrarily
  short incidences have arbitrarily small individual weights.
  A direct bound on the number of vertices or total turning
  would require additional information.

Run with assertions enabled in the repository environment.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_gaussian_path_potential.py
~~~

The [Arb checker](check_three_cell_gaussian_path_potential.py)
imports the SPK, BC, NI and SE routines. The proof uses the
earlier PM12 tree and UC estimates as inputs. Directed scalar
checks do not verify the analytic implications or constitute
a formal proof.
