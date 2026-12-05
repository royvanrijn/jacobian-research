# Finite correlation anchors constrain dilation response

Let \(A\) be an actual ordinary balanced planar three-cell maximizing
partition tying the centered simplex \(T\) at \(r\in(0,1)\).
Write \(D_s=S_s(T)-S_s(A)\). The discussion applies to any
anchor \(s\) at which \(T\) is globally optimal, including a
conditional upper anchor after a rightmost contact. It also
applies to lower anchors.

Use the outward normal conventions in (G1)–(G3), and set
\(b=x\cdot N\). Define the centroid map \(M:\mathbb R^2\to
\mathbf1^\perp\subset\mathbb R^3\) by
\((Mv)_i=v\cdot\int_{A_i}x\,d\gamma_2\). It is invertible
onto the centered plane by the full centroid rank theorem.
Let \(d_i=\int_{A_i}(2-|x|^2)\,d\gamma_2\), \(v=M^{-1}d\),
and \(s_v=v\cdot N\). Thus \(h_b=b+s_v\) is balanced.
Let \(q_b=Q_0(h_b)\) and put
\[
  {\cal E}_b=\|h_b\|_a^2-\frac{\langle s_v,h_b\rangle_a}{1+r}.
\]
It is a shared affine probe in the sense of (AH1).
In particular when the radial mass flux vanishes, \(v=0\)
and \({\cal E}_b={\cal A}_b\). More generally if
\(\|s_v\|_a^2\le{\cal A}_b/4\), then
\({\cal E}_b\ge3{\cal A}_b/8\). Indeed, writing
\(c=\|s_v\|_a/\sqrt{{\cal A}_b}\), the expanded cross
term and Cauchy–Schwarz give
\({\cal E}_b/{\cal A}_b\ge(1-c)(1-rc/(1+r))\).
The zero-energy case follows directly.

## An exactly mass-repaired finite affine comparison

Use the explicit path
\[
                 B_t=(1+t)A+t v+\tfrac12t^2 w ,
\]
where \(w=M^{-1}e\), with
\[
  e_i=\int_{A_i}\left[(2-|x|^2-x\cdot v)^2
                              -2-|x+v|^2\right]\,d\gamma_2.
\]
Let \(L=1+|v|+|w|\). For \(|t|\le1/(4L)\), both mass
derivatives at zero vanish, and the total absolute mass
error of \(B_t\) is at most \(9000L^3|t|^3\).
For a simplex-optimal anchor \(s\) one therefore has
\[
 \boxed{
 D_s\ge t\,\partial_t S_s(B_t)|_0+
        \frac{t^2}{2}\,\partial_{tt}S_s(B_t)|_0
                                      -70000L^3|t|^3 .}     \tag{FA1}
\]
The two coefficients are exact polynomial integrals under
the \(s\)-correlated Gaussian pair. In particular (FA1)
can be used directly, without a Taylor error in \(s\).

Here are density bounds proving the stated remainders.
Write \(\Phi_t(x)=(1+t)x+tv+t^2w/2\).
The one-point pullback density is
\((1+t)^2\phi_2(\Phi_t(x))\).
Its first log multiplier at zero is \(2-|x|^2-x\cdot v\).
The second density multiplier at zero is this square
minus \(2+|x+v|^2+x\cdot w\). This verifies both mass
cancellations. The second raw moment \(e\) is centered
because the all-space mass is identically one along the path.
Also \(|d|\le2\) and \(|e|\le8+2|v|^2\) by the
standard planar Gaussian second and fourth moments.
Thus \(v,w\) and \(L\) can be bounded from the actual
centroid and radial mass data by using the inverse norm of \(M\).

For the one-point log density \(\ell\), put \(P=1+|\Phi_t(x)|^2\).
The shift \(tv+t^2w/2\) has norm less than .3,
\(1+t\ge3/4\), and
\(|\partial_t\Phi_t(x)|\le3L(1+|\Phi_t(x)|)\).
Differentiating its quadratic log density gives
\[
    |\ell_t|\le6LP,\quad |\ell_{tt}|\le23L^2P,\quad
                                    |\ell_{ttt}|\le28L^2P .
\]
Hence the absolute third density derivative divided by
the density is at most \(658L^3P^3\). Under that density
\(\Phi_t(X)\) is a standard Gaussian after the change
of variables and \(\mathbb E[P^3]=79\). Taylor's theorem
and the disjointness of the cells give the claimed sum
of absolute mass errors. Recoloring from surplus labels
to deficit labels realizes exact balance on Gaussian
mass at most half this error. The stability cost is at
most the full error, by the pair union bound.

For the pair pullback density, normalize its moved midpoint
and difference to a standard four-dimensional vector
\(\Xi=(Z,W)\), with \(Z\) normalized by \(1+s\) and \(W\)
by \(1-s\) as in (DC6). Put \(P=1+|\Xi|^2\) and
\(H=(1-s_{\max})^{-1}\) on \(0<s\le s_{\max}<1\).
In the pair log density \(\ell\), the \(t\)-dependent
terms are \(4\log(1+t)-|\Xi|^2/2\).
Here \(|\Xi_t|\le3L(1+|\Xi|)\) and
\(|\Xi_{tt}|\le\sqrt2 L\), by the same shift bound
and cancellation of translations in the difference.
Direct differentiation gives
\[
 \begin{array}{lll}
 |\ell_t|\le8LP,&|\ell_{tt}|\le28L^2P,&|\ell_{ttt}|\le50L^2P,\\
 |\ell_s|\le2HP,&|\ell_{ss}|\le2H^2P,&\\
 |\ell_{st}|\le5HLP,&|\ell_{stt}|\le20HL^2P,
                         &|\ell_{sst}|\le10H^2LP .
 \end{array}
\]
For the last two rows one uses
\(\ell_s=(|Z|^2-2)/(2(1+s))-(|W|^2-2)/(2(1-s))\).
The density derivative ratios in orders \(ttt,stt,sst\)
are bounded by \(1234L^3P^3,284HL^2P^3,78H^2LP^3\),
respectively, by the product rule.
Since \(\mathbb E[P^3]=277\), this gives the uniform
bounds
\[
 |\partial_{ttt}S_s(B_t)|\le350000L^3,\quad
 |\partial_{stt}S_s(B_t)|\le80000HL^2,\quad
 |\partial_{sst}S_s(B_t)|\le23000H^2 L .
\]
They apply to arbitrary measurable \(A\) by integrating
over its fixed original same-label set. Derivatives and
limits are justified by the local Gaussian domination
of the pulled-back densities. Taylor in \(t\), and the
mass repair just proved, give (FA1). The price-adjusted
variation at the original correlation and the two
vanishing mass derivatives give
\[
  \partial_t S_r(B_t)|_0=0,\qquad
  \partial_{tt}S_r(B_t)|_0=-2q_b,\qquad
  \partial_{st}S_r(B_t)|_0=2\int g h_b\,d\nu .
\]
The last formula uses the fixed-shape score derivative
\(g=\partial_r T_r(f_i-f_j)\), and a balanced first
volume derivative. The affine polynomial growth is
allowed by the Gaussian cutoff and variation identities
in (G6), (G10) and [the dilation resolvent identity (MR1)](THREE_CELL_MIXED_DILATION_RESOLVENT.md).

## A finite anchor lower bound and a curvature-slope restriction

Let \(\eta=s-r\), \(k=2r/(1-r^2)\), and suppose
\(|\eta|\le1/(4kL)\). The dilation identity (MR1) yields
\[
       \int g h_b\,d\nu
          =-{\cal E}_b/r-rq_b/(1-r^2).
\]
In fact \(b=h_b-s_v\), and \(I-r^2K_a\) takes
\(s_v\) to \((1-r)s_v\).
Use \(t=-k\eta\) in (FA1), and Taylor only its first
two coefficients in \(s\). The leading quadratic
coefficient is
\[
     2\eta t\int g h_b\,d\nu-t^2q_b
                         =\frac{4{\cal E}_b}{1-r^2}\eta^2 .
\]
The unknown second variation cancels exactly.
The resulting necessary finite anchor condition is
\[
 \boxed{
 D_{r+\eta}\ge
     \frac{4{\cal E}_b}{1-r^2}\eta^2-
      (11500H^2Lk+40000HL^2k^2+70000L^3k^3)|\eta|^3 .
 }                                                            \tag{FA2}
\]
It holds in either direction of a simplex-optimal anchor,
including at a non-tangential contact.

For a rightmost failure boundary use \(\eta>0\), and
for a left anchor with \(D'_r\le0\) use \(\eta<0\).
The scalar Hermite expansion bounds
\(\sup|D'''_s|\le4H^4\): each nonnegative third
derivative is at most
\((2/3)\sum_{m\ge3}m(m-1)(m-2)s_{\max}^{m-3}=4H^4\).
Thus if \(C_*\) denotes the cubic coefficient in
(FA2) plus \((2/3)H^4\), then
\[
    \frac{4{\cal E}_b}{1-r^2}
           \le\frac{|D'_r|}{|\eta|}
                        +\frac12D''_r+C_*|\eta| .            \tag{FA3}
\]
When a whole one-sided interval is available, optimize
at \(|\eta|=\sqrt{|D'_r|/C_*}\) if it fits the
radius and anchor limitations. This bounds the left
side by \(D''_r/2+2\sqrt{C_*|D'_r|}\).
At a tangential contact take \(\eta\) down to zero.
For zero radial flux this recovers (G11), and for
small relative flux it gives a proportional bound on
\({\cal A}_b\) through \({\cal E}_b\ge3{\cal A}_b/8\).

This constrains the low-slope and low-curvature family
through the same affine dilation observable as DC6.
The universal density constants in (FA2) are conservative.
Testing (FA1) with its exact finite-anchor coefficients
avoids the correlation Taylor loss. Positive large slope
or curvature is not excluded by these inequalities alone.


## The all-anchor relaxed witness fails the mixed test

The [reweighted spectral witness (RW5)](THREE_CELL_RELAXED_DILATION_OBSTRUCTION.md) has zero radial mass
flux, zero scalar slope defect at \(r\), and satisfies every
scalar anchor. Yet if it were an actual maximizing
assignment, (FA3) would require
\(D''_r\ge8{\cal A}_b/(1-r^2)\).
Its exact scalar curvature is
\[
  D''_r
 =8\epsilon r^2(1-r^2)(r^2+\tau r^5)
    +2\cdot10^{-3}\epsilon r(1-r).
\]
On \(r\in[.90,.91]\), \(\tau\in[7,8]\), and
\(\epsilon=3\cdot10^{-7}\), this is less than
\(2.3\cdot10^{-6}\), using
\(r^2<.83\), \(r^5<.625\), and \(1-r^2\le.19\).
The directed witness lower bound \({\cal A}_b>2\cdot10^{-7}\)
would instead require \(D''_r>8.4\cdot10^{-6}\).
Thus the balanced mixed-correlation condition rejects
this relaxed branch despite all its affine PSD,
quadratic weighted norm and scalar anchor tests.


## An explicit cap from the integer spectral moments

At a tangential contact with zero radial mass flux,
write \(C_r=S_r(T)-1/3\).
Normalize the positive-degree weights of \(A\) into the
probability law \(\pi_n=r^n W_n(A)/C_r\), \(n\ge1\).
Its mean equals \(\mu_T=rS'_r(T)/C_r\) at tangency.
On \([.90,.91]\) one has \(2<\mu_T<3\).
The integer supporting line \(n^2\ge5n-6\)
therefore gives
\[
  \sum_{n\ge1} n^2r^nW_n(A)\ge5rS'_r(T)-6C_r .
\]
Using \(D'_r=0\) in (FA3) and letting the anchor approach
the contact yields
\[
 \boxed{
 {\cal A}_b\le
 \frac{1-r^2}{8r^2}
       \big[r^2S''_r(T)-4rS'_r(T)+6C_r\big]<\frac{51}{500}
                         \quad(.90\le r\le.91).
 }                                                          \tag{FA4}
\]
The last comparison uses the exact simplex value (D0)
and the directed checker
[finite-anchor tangent cap replay](check_three_cell_finite_anchor_tangent_cap.py),
with 1024 full rate slabs. It is an upper bound
for every actual tangential zero-flux right or left
contact with the appropriate accumulating anchors.
It is much larger than the near-cone cap from DC7.

With a nonzero slope defect the same integer line gives
\(D''_r\le S''_r(T)-4 S'_r(A)/r+6C_r/r^2\).
A sharper lower bound in either case keeps the
retained positive-degree weights. Subtract their
exact mass and mean from \(\pi\), and apply the
piecewise-linear convex envelope of \(n\mapsto n^2\)
to the remaining integer tail on its actual support.
This gives a shared-head curvature bound in (FA3)
or (FA4), without modeling unobserved high-degree
weights independently.

For example, retain \(W_1(A)\) and \(W_2(A)\). The
supporting line \(n(n-1)\ge6n-12\) on the tail \(n\ge3\)
gives the exact inequality
\[
 r^2 S''_r(A)\ge6rS'_r(A)-12C_r+6rW_1(A)+2r^2W_2(A).
\]
Its maximum with the unrestricted integer line is a
curvature floor using only the two head weights, the
contact value and the scalar slope.
