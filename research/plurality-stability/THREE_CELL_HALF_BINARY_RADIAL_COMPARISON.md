# Middle-mixing exclusions with one absent label per circle

Fix \(r\in[0.8985,0.9028]\).
A balanced planar partition has strictly smaller Gaussian noise
stability than the regular simplex in each of these regimes:

* At almost every radius its widths are a permutation of
  \((0,1/2,1/2)\). The stability gap exceeds \(11/1000\).
* At almost every radius one label is absent and the two other
  widths are \(1/2\pm z\), with \(|z|\le7/200\).
  The missing labels each occupy \(1/3\) of the radial Gaussian
  probability. The gap exceeds \(3/10000\).
* At almost every radius one label is absent and the two other
  widths are \(1/2\pm z\), with \(|z|\le9/500\).
  The missing labels can have arbitrary radial probabilities.
  The gap exceeds \(3/10000\).

Every case permits arbitrary measurable within-slice angular
layouts and arbitrary fragmentation of the radial label patterns.
The three comparisons also hold for the independently aligned
arc envelope. The first regime has mixing statistic \(M=1/2\)
and is far from the near-radial purity exclusion.

## Scalar radial energy caps

Let \(t=R^2/2\), with \(d\nu(t)=e^{-t}dt\), and use the normalized
Laguerre polynomials \(L_j(t)\) on this measure. Write \(W_{2j}(f)\)
for the degree-\(j\) radial energy of a vector profile \(f\).
For \(j=1,2,3,4\), balanced simplex-valued profiles satisfy
\[
 (W_2,W_4,W_6,W_8)\le(.217,.153,.124,.109)
\]
coordinatewise. For the proof let \(l_j,u_j\) be the two thresholds
listed in the checker. For any one balanced coordinate \(f_i\),
\[
 l_j/3-\int(l_j-L_j)_+\,d\nu
 \ \le\ \int L_j f_i\,d\nu\
 \le u_j/3+\int(L_j-u_j)_+\,d\nu.
\]
If the two bounds are \(-A_j,B_j\), their outward endpoints satisfy
\(A_j<2B_j\), \(B_j<2A_j\).
The three moments sum to zero. The squared sum on the intersection
of the box \([-A_j,B_j]^3\) with this plane is maximized at a
permutation of \((-A_j,B_j,A_j-B_j)\), yielding
\(A_j^2+B_j^2+(A_j-B_j)^2\).
The checker isolates all polynomial roots using rational sign
changes on as many disjoint positive intervals as the degree.
Off those intervals use the exact polynomial-exponential primitive,
and on the interval enclosures use an absolute coefficient bound.

When the coordinates instead take values in \([-2\eta,1]\) and
each has mean \(1/3\), the same threshold bounds apply with
\[
 A_j(\eta)=(1+2\eta)A_j-\frac{4\eta}{3}l_j,\qquad
 B_j(\eta)=(1+2\eta)B_j+\frac{4\eta}{3}u_j.                 \tag{HB1}
\]
Indeed \((f_i+2\eta)/(1+2\eta)\) is between zero and one with
mean \((1/3+2\eta)/(1+2\eta)\), and \(L_j\) has mean zero.
This scalar extension uses the exact coordinate range instead of
a simplex rescaling by \(1+6\eta\).

For radial profiles use
\[
 S_{\rm rad}(f)=\sum_i\langle f_i,T_rf_i\rangle,\qquad
 D(f)=\int\|f\|^2\,d\nu-S_{\rm rad}(f).
\]
For a balanced radial missing-label mask \(b=e_J\),
the joint head bound (JRH1) and the displayed scalar caps give
\[
  D(b)\ge
  \tfrac23(1-r^6)-.071+
   (r^6-r^8)(\tfrac23-.494)
   +(r^8-r^{10})(\tfrac23-.603).                           \tag{HB2}
\]
Indeed the last two terms retain the unavoidable positive
contributions of the two remaining spectral tails.
The weights decrease through the rate band, so evaluating at
its upper endpoint gives a uniform floor \(d_0>.2568313\).

## The half-circle angular covariance

The joint Gaussian radii have angular difference with density
\(e^{\kappa\cos\theta}/(2\pi I_0(\kappa))\) conditional on the
physical radii \(R,S\), where
\(\kappa=rRS/(1-r^2)\).
Let \(C_\kappa\) denote the agreement contribution of a single
aligned half-circle on both radii. Its uniform-rotation angular
overlap is \(1/2-|\theta|/(2\pi)\) on \([-\pi,\pi]\).
The positive Fourier expansion therefore yields
\[
 C_\kappa-\tfrac14\ \ge\ \frac{2}{\pi^2}\frac{I_1(\kappa)}{I_0(\kappa)} .
                                                               \tag{HB3}
\]
As in the angular phase variance bound, \(I_1/I_0\) is increasing,
its derivative being a variance. It is at least
\((\kappa/2)e^{-\kappa^2/4}\) by symmetrizing the numerator
and bounding the denominator by its positive power series.

More generally, the centered aligned arc covariance of any two
widths \(p,q\) is bounded above by \(C_\kappa-1/4\).
The normalized angular convolution is positive semidefinite,
so Cauchy–Schwarz reduces the assertion to the variance of a
centered single arc. Its variance is symmetric under \(p\mapsto1-p\).
For \(p\le1/2\), its derivative is
\[
   \frac1{\pi I_0(\kappa)}
        \int_0^{2\pi p} e^{\kappa\cos\theta}\,d\theta - 2p\ge0
\]
because the decreasing kernel has a greater average on the
initial interval than on the entire semicircle.
The circular rearrangement in (GAC1) bounds any actual label
pair by its aligned arc covariance. No collective alignment
of all the slices is assumed.

There are two shared present labels if the missing labels agree,
and one otherwise. Thus if \(p\) has some missing label \(J\)
on every radius, then
\[
 S_r(A)\le S_{\rm rad}(p)+S_{\rm bin}(r)-\tfrac12
    -\mathbb E[(C_\kappa-\tfrac14)1_{\{J(R)\ne J(S)\}}],     \tag{HB4}
\]
where \(S_{\rm bin}=1-\arccos(r)/\pi\) is the binary halfspace
agreement. Indeed \(2\mathbb E C_\kappa=S_{\rm bin}\).
Writing \(D_J=\mathbb P(J(R)\ne J(S))=D(e_J)\), after removing
pairs where either radius is below \(a\), at least
\(D_J-2(1-e^{-a^2/2})\) remains.
For each step \(a_j=j/100\), multiply this by the increment
of \(\kappa_j e^{-\kappa_j^2/4}/\pi^2\), where
\(\kappa_j=0.8985\,a_j^2/(1-0.8985^2)\).
This is a weighted step-function lower bound for the expectation
in (HB4), using (HB3). Compare its uniform value plus the
radial bound with the simplex. The derivative of
\(S_{\rm bin}(r)-S_r(T)\) is negative for \(r>1/2\):
the first term of the known simplex derivative alone exceeds
\(S'_{\rm bin}\) when \(\arccos(-r)>2\pi/3\).
Thus the largest binary–simplex difference on our band occurs at
the lower endpoint.

## The exact half-binary case and robust neighborhoods

In the first regime \(p=(\mathbf1-b)/2\) with \(b=e_J\).
Ordinary balance of \(p\) forces ordinary balance of \(b\);
also \(S_{\rm rad}(p)=(1+S_{\rm rad}(b))/4=\frac12-D_J/4\).
Insert \(D_J\ge d_0\) from (HB2) in (HB4).
Use 52 radial steps in (HB3). The checker gives an added
angular loss greater than \(.01316969\), and
a uniform total gap greater than \(.0113113\).

The comparison extends to any ordinary balanced partition
whose circular profile is within integrated total variation
\(11/2000\) of an exactly balanced half-binary profile.
Per radius one can change its ordinary labeling to the target
widths with dropped mass equal to the total variation of the
two width vectors. For example, transfer initial angular
pieces of surplus labels to labels in deficit, using angular
cumulative mass and a fixed order of the labels. These
operations are measurable in radius. The probability of
label change is exactly the integrated width distance,
and stability changes by at most twice that distance.
If the half-binary template is not initially balanced, integrated
width variation at most \(11/4000\) still suffices.
Indeed, writing \(b=e_J\) for its missing labels, the total
variation of \(\mathbb E b\) from the balanced vector is at most
twice the initial width distance. Correct the missing-label
masses by changing \(J\) on exactly that radial probability
mass, which is possible by nonatomicity. Changing one missing
label changes the associated widths by total variation \(1/2\).
This gives a balanced template within twice the initial
distance.

## Variable widths and the radial switch interaction

Write \(p=(\mathbf1-b)/2+w\), where \(b=e_J\), \(w_J=0\),
and the other components of \(w\) are opposite, of absolute
value at most \(\eta\). Let \(Z=\frac12\int\|w\|^2d\nu\le\eta^2\).
The exact linear term in the radial energy of \(p\) is
\(-\langle b,T_rw\rangle\), an integral over missing-label
switches only. It is bounded above by \(\eta D_J\).
If \(b\) is balanced, \(w\) is centered by balance of \(p\).
Thus \(S_{\rm rad}(w)\le 2r^2Z\) by even Hermite degree,
and (HB4) gives
\[
 S_r(A)\le S_{\rm bin}(r)
 -(\tfrac14-\eta)D_J
 -\mathbb E[(C_\kappa-\tfrac14)1_{\{J(R)\ne J(S)\}}]+2r^2\eta^2 .
\]
Use \(D_J\ge d_0\), the same 52 radial steps, and \(\eta=7/200\).

If \(b\) need not be balanced, use the actual radial profile \(p\)
and the affine transform \(X=\mathbf1-2p\), so
\(g=(X+2\eta\mathbf1)/(1+6\eta)\) is a balanced
simplex-valued profile. Its joint (JRH1) upper bound transfers to
the positive-degree coefficients of \(p\) with factor
\((1+6\eta)^2/4\).
For the separate high-degree tail remainders, use (HB1) directly
on \(X\) and divide the squared cap by four for the coefficients
of \(p\). Let \(B_j\) be these four squared caps for \(p\).
Since \(\int\|p\|^2=\frac12+2Z\), we have
\[
 \begin{split}
 D(p)\ge{}&D_0+2Z(1-r^6),\\
 D_0={}&\tfrac16(1-r_u^6)-.071(1+6\eta)^2/4\\
 &+(r_u^6-r_u^8)(\tfrac16-\textstyle{\sum_{j\le3}}B_j)_+
  +(r_u^8-r_u^{10})(\tfrac16-\textstyle{\sum_{j\le4}}B_j)_+ ,
 \end{split}
\]
where \(r_u=.9028\) and the positive tail terms are bounded in
the same decreasing direction as (HB2).
The same signed radial switch term gives the upper estimate
\(D(p)\le(\frac14+\eta)D_J+2Z\), since \(D(w)\le2Z\).
Therefore
\[
  D_J\ge (D_0-2r_u^6\eta^2)/(\tfrac14+\eta),\qquad
  S_{\rm rad}(p)\le\tfrac12-D_0+2r_u^6\eta^2 .
\]
At \(\eta=9/500\), the checker gets \(D_0>.05739933\) and
\(D_J>.21286745\). Use 47 steps in (HB3) and apply (HB4).

## Every fixed unequal palette with two equal entries

More generally, on this full rate band, take any \(a\in[0,1]\)
with \(a\ne1/3\), and put \(b=(1-a)/2\) and \(\Delta=|a-b|\).
If the widths on almost every radius are a permutation of this
one fixed palette \((a,b,b)\), then
\[
  S_r(T)-S_r(A)>
   \begin{cases}
     .008\,\Delta^2,& a<1/3,\\
     .03\,\Delta^2,& a>1/3 .
   \end{cases}                                             \tag{HB5}
\]
The independently aligned arc envelope also satisfies (HB5).
There is no angular shape or radial order assumption.
Balance forces the distinguished label \(J\), the label of width
\(a\), to be balanced as a radial mask since \(a\ne b\).

Use \(C_\kappa(s,t)\) for the normalized aligned arc pairing
of widths \(s,t\). If the two radii have the same distinguished
label, the sum of their pairwise envelope is
\(C_\kappa(a,a)+2C_\kappa(b,b)\).
If the distinguished labels differ, subtract
\(C_\kappa(a,a)+C_\kappa(b,b)-2C_\kappa(a,b)\).
The latter difference is the angular energy of the signed
difference of the two centered arc indicators. Its zeroth
angular Fourier mode is \(\Delta^2\), and all other contributions
are nonnegative. When \(a<1/3\), also keep its first harmonic.
Then \(0<\Delta\le1/2\), and
\[
 \sin(\pi b)-\sin(\pi a)
 =2\sin(\pi\Delta/2)\cos(\pi(a+b)/2)
 \ge\sqrt2\,\Delta .
\]
Here \((a+b)/2\le1/3\), and the sine chord from zero to
\(\pi/4\) gives the bound on the sine. Therefore the
switching charge from this first harmonic is at least
\(2\Delta^2\) times the angular extra in (HB3).
Together with (HB2), the total switch charge is at least
\((d_0+2\cdot.01316969)\Delta^2\) when \(a<1/3\),
and at least \(d_0\Delta^2\) when \(a>1/3\).

For the same-palette part, let \(h_r(\theta)\) be the Gaussian
angle-difference density relative to uniform angular measure.
In scaled noise coordinates one has
\[
 h_r(\theta)=(1-r^2)J_0(r\cos\theta),\qquad
 J_0(v)=\frac{1}{1-v^2}
       +\frac{v(\pi/2+\arcsin v)}{(1-v^2)^{3/2}} .
\]
Indeed \(J_0\) is the derivative in \(v\) of
the quadrant integral of \(e^{-(x^2+y^2)/2+vxy}\).
Using polar coordinates on the quadrant, this integral reduces
to \(\int_0^\infty(1+t^2-2vt)^{-1}dt\), giving
\((\pi/2+\arcsin v)/\sqrt{1-v^2}\).
The representation shows \(J_0\) is increasing.
Consequently \(h_r\) is already even and decreasing on
\([0,\pi]\).

If \(C(p)\) denotes the unconditional angular agreement of
a single centered sector of width \(p\),
then \(C''(p)=2h_r(2\pi p)\) by the aligned-arc integral.
The self excess is \(C(a)+2C(b)-3C(1/3)\), whose linear terms
cancel. Put \(\alpha=2\pi/3\) and
\(I=\int_0^1t h_r(\alpha t)\,dt\).
For \(a<1/3\), write \(a=1/3-2\Delta/3\),
\(b=1/3+\Delta/3\). On the decreasing-width Taylor segment
its angle is at least \(\alpha(1-t)\), and on the
increasing-width segment the kernel is at most \(h_r(\alpha)\).
The same-palette self excess divided by \(\Delta^2\) is therefore
at most \(8I/9+2h_r(\alpha)/9\).

For \(a>1/3\) the positive-width Taylor argument lies between
\(\alpha\) and \(\alpha+(4\pi/3)t\), while the smaller-width
argument is at least \(\alpha(1-t)\).
The upper value on the positive-width interval is \(h_r(\alpha)\)
for \(t\le1/2\), and \(h_r((4\pi/3)(1-t))\) for \(t\ge1/2\),
by even periodicity and angular monotonicity.
The resulting normalized self excess is at most
\[
 \frac89\left(\frac38 h_r(\alpha)+\frac14 I\right)
         +\frac49 I =\frac13 h_r(\alpha)+\frac23 I.
\]
For a uniform bound above use the monotone majorant
\[
  h_r(\theta)\le (1-r_l^2)
       J_0\big(\max\{r_l\cos\theta,r_u\cos\theta\}\big).
\]
On each of 1024 equal integration intervals for \(I\) take this
majorant at the left endpoint and integrate the exact factor \(t\).
The directed self bounds and the switch charges above give (HB5).

As in the half-binary case, this also excludes ordinary balanced
partitions with integrated width variation at most
\(.004\Delta^2\) from a balanced template of this palette.
If a comparison template is unbalanced, its missing-label mass
total variation is at most the initial width distance divided
by \(\Delta\). Repair that mask, at cost \(\Delta\) per unit
radial probability changed, and then compare the two ordinary
partitions. Initial width variation at most \(.002\Delta^2\)
therefore suffices in this case.

## Replay

From the canonical checkout

    .venv/bin/python -Bu research/plurality-stability/check_three_cell_half_binary_radial_comparison.py

The replay uses (JRH1) as an existing directed input.
It proves positive margins over the entire stated continuous
band. The results are conditions on actual width profiles.
They do not give a width-profile reduction for arbitrary
global maximizers.
