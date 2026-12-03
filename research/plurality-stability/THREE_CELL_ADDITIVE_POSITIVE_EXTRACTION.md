# Additive positive slack at the second radial tilt

Let \(H\) be the positive Taylor slack for circular masses in the
sharp aligned-arc comparison. Write \(c\) for the cosine argument,
\(H_1=H(c)\), \(H_2=H(c^2)\), and set \(T=H_2+4H_1/5\).
The following pointwise extraction preserves the first reserve:
\[
 T\ge0,qquad
 H(e^{ac})\ge\frac{141}{200}aH_1+\frac3{10}a^2T
 \quad(a\ge0).                                                   \tag{AP1}
\]
It supplies an additional positive term with the weight of the
second radial tilt while preserving each negative Taylor reserve.
[Positive slack functional and first extraction, PT5–PT8](THREE_CELL_PRICED_PHASE_COMPARISON.md#a-valid-fraction-of-the-undamped-first-coefficient)

## Directed angular calculation

The shape test (PT7) for \(c^2+4c/5\) proves \(T\ge0\).
Its equality points on the mass-sum simplex are the balanced
center and the three edge midpoints. The checker uses strict
center curvature, a strict inward derivative and strict
tangential curvature at the edge midpoint, and strict
Taylor lower bounds on the remaining rational boxes.

For an angular-parameter panel \([l,u]\subset[0,11]\), use the
nonnegative slacks of the shifted powers to obtain
\[
 \frac{H(e^{ac})}{a}
 \ge e^{-u}\sum_{j=1}^{13}\frac{l^{j-1}}{j!}H((1+c)^j)
 \qquad(0<a\in[l,u]).
\]
The power with exponent zero at \(l=0\) is one. Since both
\(H_1\) and \(T\) are nonnegative, the desired bound follows by
subtracting \(141H_1/200+3u T/10\) from the right-hand side.
The checker applies (PT7) to the resulting cosine polynomial.
When the lower bound (PT6) already exceeds
\(141H_1/200+3u(4/5+6/5)H_1/10\), the shape checks on that
panel can be skipped. This uses \(H_2\le(6/5)H_1\), proved
in the signed extraction.
[Signed extraction and upper bound on the second power, PT9–PT10](THREE_CELL_PRICED_PHASE_COMPARISON.md#simultaneous-signed-extraction-of-the-first-two-powers)

The curvature tail from (PT6) gives
\(H(e^{ac})\ge(59/78)a^2H_1\) for \(a\ge11\).
Here \(T\le2H_1\) and
\(11(59/78-3/5)>141/200\), so this bound also implies (AP1).
At \(a=0\), both sides vanish.

The directed replay covers all parameters in \([0,11]\) with
187 rational panels and 143,188 shape boxes beyond the test
for \(T\ge0\). It uses the exact Fourier coefficients of the
finite polynomial and directed Arb enclosures.

[Checker](check_three_cell_additive_positive_extraction.py)
· [Directed receipt](three_cell_additive_positive_extraction_verification.json)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_additive_positive_extraction.py --verify
~~~

## Radial gain and its limitation

Let \(d=1-\rho^2\), and put \(a=2\rho\sqrt{ts}/d\) for the
two radial coordinates. In the exact polar expansion,
\((3/10)a^2T\) integrates to
\[
 \frac65\rho^2d\,\mathbb E_{\mu_2\otimes\mu_2}T.               \tag{AP2}
\]
Here \(\mu_2=\operatorname{Gamma}(2,d)\) with scale \(d\).
A lower bound \(\pi^2\mathbb E T\ge bV_2\) would therefore
add \(6b\rho^2d/(5\pi^2)\) times the second tilted variance
to the comparison using (PT8). The two negative reserves at
these powers still belong to separate terms. The older
alternative first comparison, which already uses the whole
positive slack, cannot also charge (AP2).

A constant lower bound on \(\mathbb E T/V_2\) over all width
laws is impossible. Take mass \(1-\epsilon\) at
\(m=(0,1/2,1/2)\) and mass \(\epsilon\) at
\(2p_*-m=(2/3,1/6,1/6)\). For two independent widths, the
dominant self-pair gives the edge midpoint and either mixed
pair gives the balanced center. Both have zero \(T\).
Only the rare self-pair contributes to \(\mathbb E T\), so
this expectation is \(O(\epsilon^2)\) while
\(V_2=(2/3)\epsilon(1-\epsilon)\).

## Conditional variance bound

Take independent \(P,Q\) of a width law on the simplex. Write
\(S=(P+Q)/2\), \(R=\mathbb E|P-p_*|^2\), and
\(V=\mathbb E|P-\mathbb EP|^2\). For a minimum coordinate
\(0<\eta<1/6\), suppose
\[
 \pi^2T(S)\ge k_\eta |S-p_*|^2
 \qquad(\min_i S_i\ge\eta).
\]
Set \(R_c=(3/2)(1/3-2\eta)^2\). On the event
\(|P-p_*|^2\le R_c\), each coordinate of \(P\) is at least
\(1/3-\sqrt{2R_c/3}=2\eta\), by projecting the coordinate
vector onto the centered label plane. Thus \(S\) belongs to
the interior comparison domain for every \(Q\).
With \(P\) fixed, independence gives
\[
 \mathbb E_Q|S-p_*|^2
 =\tfrac14(V+|P+\mathbb EP-2p_*|^2)\ge V/4.
\]
The event has probability at least \((1-R/R_c)_+\) by
Markov's inequality. Using the nonnegativity in (AP1) on its
complement proves
\[
 \pi^2\mathbb E T\ge\frac{k_\eta}{4}(1-R/R_c)_+V.
                                                                  \tag{AP3}
\]

The directed interior checks subtract \(k_\eta|S-p_*|^2\)
in (PT7) and cover the sorted domain whose smallest coordinate
is at least \(\eta\). They give the following constants.

| Minimum coordinate \(\eta\) | Raw cutoff \(R_c\) | \(k_\eta\) |
| --- | --- | --- |
| \(3/1000\) | \(241081/1500000\) | \(51/1000\) |
| \(1/100\) | \(2209/15000\) | \(17/100\) |
| \(1/40\) | \(289/2400\) | \(21/50\) |
| \(1/20\) | \(49/600\) | \(41/50\) |
| \(2/25\) | \(169/3750\) | \(5/4\) |

For a bound \(R_2\le R_2^+\) use the largest value of the
right-hand coefficient in (AP3) with \(R=R_2^+\). This
gives a directed term for the right side of (AP2).

A uniform positive coefficient also exists under a fixed mean
cap \(|\mathbb EP-p_*|\le m_0<1/\sqrt6\). Choose
\(m_0^2<R_1<R_c<1/6\). When \(V\le R_1-m_0^2\), we have
\(R\le R_1\), and (AP3) is uniformly positive. For this
argument, any fixed \(0<\eta<1/6\) with the chosen \(R_c\)
admits \(k_\eta>0\) by compactness, strict positivity off
the balanced center, and the strict quadratic bound near
the center. Over the remaining laws with
\(V\ge R_1-m_0^2\), compactness and continuity give a
uniform positive minimum of \(\mathbb ET/V\). A zero
expectation would force the midpoints of all pairs of support
points to belong to the zero set of \(T\). Self-pairs force
each support point to be the balanced center or an edge
midpoint, and the midpoint of distinct such points belongs
to neither class. Thus the support would consist of one
point, contradicting the lower bound on \(V\).
This compactness argument gives no numerical coefficient.


## Polynomial bounds that use the tilted mean

For a width \(x\) on the label triangle, put \(z=x-p_*\),
\(u=|z|^2\), \(D=\sum_i z_i^3\), and define
\[
 K=u/6+D,\qquad K_\beta=u/6+(1-\beta)D-\beta u^2 .
\]
Write \(H=\pi^2T\). The directed angular comparison gives
\[
 \begin{array}{ll}
 H\ge (11/100)K,& H\ge(33/50)K_{2/3},\\
 H\ge(4/5)K_{7/10},& H\ge K_{3/4}.
 \end{array}                                                     \tag{AP4}
\]
These are pointwise comparisons on the entire triangle.
By (PT7) with \(w_1=4/5\) and \(w_2=1/2\),
\[
 H(x)=-\frac{231}{80}u
 +\frac25\left(\sum_i\cos(2\pi x_i)+\frac32\right)
 +\frac1{16}\left(\sum_i\cos(4\pi x_i)+\frac32\right).
\]
In the ordered chamber \(x=(t,(1-t)/2+y,(1-t)/2-y)\),
put \(v=t-1/3\). Then \(u=3v^2/2+2y^2\) and
\(D=3v^3/4-3v y^2\). The four differences in (AP4) and
their first derivatives vanish at the balanced center.
The directed Hessian test gives nonnegativity in a center
neighborhood. At the edge midpoint the difference and its
\(y\)-derivative are zero, with nonnegative \(t\)-derivative
and positive boundary \(y\)-curvature on the tested rectangle.
A midpoint Taylor bound with the full-box second derivatives
covers the remaining ordered chamber. Symmetry covers the
whole triangle.

Now let \(P,Q\) be independent widths of the same law, set
\(S=(P+Q)/2,\ Z=P-p_*,\ \mu=\mathbb EZ,\ m=|\mu|\),
\(R=\mathbb E|Z|^2\), and \(V=R-m^2\).
Use \(W=\operatorname{proj}_{\mathbf1^\perp}(Z_i^2)_i\).
The centered three-label identities give
\(\|W\|^2=u^2/6\) and \(W\cdot Z=D\), with \(u=|Z|^2\).
In particular \(|D|\le u^{3/2}/\sqrt6\).
The simplex product gives \(D\ge u/2-1/9\).
The first bound for \(u\le1/6\) and the second for
\(u\ge1/6\) imply \(K(P)\ge0\).
Also \(K(P)\le u/2\) and
\[
 u^2\le u/3+D,\qquad \|W+Z/6\|^2\le K(P)/2.
\]
For the first inequality use
\(\sum_i P_i^3\ge(\sum_i P_i^2)^2\) by Jensen under
weights \(P_i\). For the second,
\(\|W+Z/6\|^2=K(P)/3+u(u-1/6)/6\), and the first
inequality gives \(u(u-1/6)\le K(P)\).

Expanding the average of the cubic polynomial gives
\[
 \mathbb E K(S)=R/24+m^2/12+\mathbb E K(P)/4
                                     +(3/4)\mu\cdot\mathbb EW.
\]
Using \(\|W\|=u/\sqrt6\) gives the first term in the next
maximum. For the other, replace \(W\) by \(W+Z/6\)
in the cross term and minimize the resulting quadratic
in \(\sqrt{\mathbb EK(P)}\). Thus with \(a=3m/(4\sqrt6)\),
\[
 \mathbb E K(S)\ge
 \max\left\{(1/24-a)V+(1/8-a)m^2,\quad V/24-9m^2/32\right\}.
                                                               \tag{AP5}
\]
If \(m\le M\) and \(A=3M/(4\sqrt6)<1/8\), a convex
combination of these bounds cancels the \(m^2\) charge
after replacing \(a\) by \(A\). With \(c=9/32\) this gives
\[
 \pi^2\mathbb ET(S)\ge
 \frac{11}{100}\left(\frac1{24}
           -\frac{c A}{c+1/8-A}\right)V .
                                                               \tag{AP6}
\]
In particular \(M=13/100\) gives a coefficient above \(1/1000\)
uniformly over the full raw-moment range. This floor can
remain positive at raw moments where (AP3) is zero.

There is also a useful small-raw estimate for the quartic
polynomials. Write \(Q_2=\mathbb E[ZZ^{\mathsf T}]\).
Expanding the fourth moment of the average gives
\[
 16\,\mathbb E|S-p_*|^4
   =2\mathbb E u^2+2R^2+4\operatorname{tr}(Q_2^2)
                                  +8\mu\cdot\mathbb E(uZ).
\]
Use \(\mathbb E u^2\le R/6+\mathbb E K(P)\) and
\(\operatorname{tr}(Q_2^2)\le R^2\) to obtain
\[
 \mathbb E K_\beta(S)\ge
 (1/24+\beta/48)R + m^2/12-3\beta R^2/8
 + (2-3\beta)\mathbb E K(P)/8
 +\mu\cdot\mathbb E\bigl[A_\beta W-B_\beta u Z\bigr],
\]
where \(A_\beta=3(1-\beta)/4\), \(B_\beta=\beta/2\).
For \(0\le\beta\le3/4\) the norm on the right is pointwise
at most \(C_\beta u\), with \(C_\beta=(3-\beta)/(4\sqrt6)\).
For \(u\le1/6\) use the triangle inequality. For \(u\ge1/6\)
divide the squared norm by \(u^2\) and use \(D\ge u/2-1/9\).
The bound is a convex function of \(u\) on \([1/6,2/3]\),
so it suffices to check its endpoints. The endpoint values
are \((A_\beta+B_\beta)^2/6\) and
\((A_\beta-2B_\beta)^2/6\). The latter is no larger,
since \(B_\beta\le2A_\beta\).

If \(R\le R^+\) and \(m\le M\), use \(0\le\mathbb EK(P)\le R/2\).
For \(R^+>0\) the resulting lower bound is \(R\) times
\[
 \frac1{24}+\frac{\beta}{48}
 +\min(0,(2-3\beta)/16)-\frac{3\beta}{8}R^+
 +\min_{0\le z\le M}\left(\frac{z^2}{12R^+}-C_\beta z\right).
                                                               \tag{AP7}
\]
The inner minimum is a single quadratic evaluation at
\(\min(M,6R^+C_\beta)\). If the coefficient is positive,
multiply it by the corresponding factor in (AP4) and use
\(R\ge V\). When \(R^+=0\) the variance vanishes.
The larger of (AP3), (AP6), and these positive quartic
bounds is available in (AP2). In an ellipsoidal bootstrap
the tilt-two mean may be bounded using the same current
resolvent as the other tilted means. This gain uses the
existing (AP1) budget and leaves its activation condition
unchanged.

[Directed polynomial and mean-cap checks](check_three_cell_positive_tilt_shape.py)
· [Current tilted mean bounds](THREE_CELL_PRICED_PHASE_COMPARISON.md#tilted-means-in-the-current-comparison)


## Correlation extension with the polynomial floor

The additive phase comparison uses the maximum of the original
(AP3) floor and the new coefficients in (AP6)–(AP7).
The updated tilt-two mean is taken from the same signed residual
ellipsoid used for the priced odd and even tilted moments.
On every proposed stage the new lower bound enters only the
second positive contribution after the existing compatibility
test for its first-tilt budget. All phase gains at the negative
Taylor orders retain their earlier derivations.

Eight adjoining rational slabs cover
\([6123/8000,1531/2000]\). The directed checker replays
the retained field and price inputs and verifies the exact
cover. The largest enclosed comparison norm is
\(1.997620326407<1.999\).
[Polynomial continuation checker](check_three_cell_polynomial_tilt_extension.py)
· [Directed rate receipt](three_cell_polynomial_tilt_extension_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_polynomial_tilt_extension.py --verify --workers 7
~~~

Together with the adjoining comparison through \(6123/8000\),
this establishes unrestricted Gaussian three-cell simplex
optimality and uniqueness for every \(0<\rho\le1531/2000\).
The usual Gaussian-to-discrete transfer gives the sharp limiting
balanced low-influence voting bound at the same rates.
[Previous additive comparison](THREE_CELL_ADDITIVE_PHASE_COMPARISON.md)
