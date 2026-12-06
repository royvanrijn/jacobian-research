# Common-rotation sector replacement on a pure radial shell

The [finite radial swap (PR1)](THREE_CELL_PURE_RADIAL_RELABELING.md) can only improve radial energy
on exactly pure assigned radii. The following ordinary balanced
competitor converts radial tag variation on a shell into angular
variation, even if none of its radial tag reassignments improve.
The exterior partition and its angular fragmentation are arbitrary.

Use the same radial mass coordinate and Gaussian measure as in (PR1) and
write \(K_{r,m}(t,s)=e^{-r^2(t+s)/(1-r^2)}
I_m(2r\sqrt{ts}/(1-r^2))/(1-r^2)\).
Let \(H\) be a measurable set of radii of positive Gaussian mass
\(M=\nu(H)\), where the radial width law \(p(t)\) takes values
at the vertices of \(\Delta_3\) almost everywhere. Put
\[
 w_i=M^{-1}\int_Hp_i\,d\nu,\qquad
 \widetilde p_i=p_i1_{H^c}+w_i1_H,\qquad
 z_i=1_H(p_i-w_i).
\]
Choose any consecutive sectors of widths \(w_i\), and use
the same sector arrangement on each radius in \(H\). Keep
the exterior fixed. Every rotation of the new sectors gives
an ordinary exactly balanced competitor. For a common uniform
rotation, the old exterior angular interaction with the new
sectors contributes only its radial mean. Within \(H\) the
new angular arrangement has fixed relative phases. Its
nonconstant angular energy is
\[
 {\cal A}_H(w)=2\sum_{m\ge1}\sum_i
      \frac{\sin^2(\pi m w_i)}{\pi^2m^2}
                      \iint_{H^2}K_{r,m}(t,s)\,d\nu(t)d\nu(s).
\]
All old angular interactions involving \(H\) have vanishing
nonconstant angular coefficients. Thus the mean stability gain
is exactly
\[
 {\cal A}_H(w)-\sum_i\langle z_i,K_rz_i\rangle
                   -2\sum_i\langle z_i,K_r\widetilde p_i\rangle .
                                                               \tag{SH1}
\]
A positive right side excludes actual maximality at that rate.
It keeps the signed radial cross terms with the same exterior
widths. The formula imposes no spectral, angle, or slope
condition on the original exterior.

For \(H\) in an interval of diameter \(W\) put
\(L_1=\inf_{H^2}K_{r,1}\) and
\(D=\sup_{H^2}|\partial_t\partial_s K_r|\), taking the supremum also
over its interval hull if \(H\) is disconnected. The first
harmonic and \(\sin(\pi u)\ge\pi u(1-u)\) for \(0\le u\le1\) give
\({\cal A}_H(w)\ge 2M^2L_1\sum_i[w_i(1-w_i)]^2\).
The sine inequality follows by reflection and the cubic Taylor
lower bound on \([0,\pi/2]\).
The positive and negative parts of \(z_i\) each have mass
\(M w_i(1-w_i)\). Cut its quadratic integral into the four
couplings of these two parts, then average the rectangular
kernel difference over the corresponding normalized densities.
The mean-value integral bounds each such difference by \(W^2D\).
Consequently (SH1) gives a gain of at least
\[
 M^2(2L_1-W^2D)\sum_i[w_i(1-w_i)]^2
       -2M\sum_i w_i(1-w_i)\operatorname{osc}_H(K_r\widetilde p_i).
                                                               \tag{SH2}
\]
The cross term in (SH1) can instead be evaluated with sign.
No binning or width oscillation restriction within \(H\) is needed.

## Change a shell with arbitrary widths

The same construction works for a general balanced width law. Define
\(w,\widetilde p,z\) as before and put \(a_i=\|z_i\|_1/2\).
The positive and negative parts of \(z_i\) each have mass \(a_i\),
with \(a_i\le Mw_i(1-w_i)\) by \((u-w_i)_+\le(1-w_i)u\) for
\(0\le u\le1\). If the shell is not pure, subtract its old angular
interactions from (SH1). To bound them from above, use the centered arc
pairing \(C_\alpha(v,w)\) from (PR2) for the normalized von Mises kernel
with concentration \(\alpha=2r\sqrt{ts}/(1-r^2)\). With the same widths
in both integrals, define
\[
 {\cal B}_H(p)=\iint_{H^2}K_r(t,s)\sum_i C_\alpha(p_i(t),p_i(s))\,d\nu(t)d\nu(s)
   +2\iint_{H\times H^c}K_r(t,s)\sum_i C_\alpha(p_i(t),p_i(s))\,d\nu(t)d\nu(s).
\]
There is an ordinary balanced replacement with gain at least
\[
 {\cal A}_H(w)-W^2D\sum_i a_i^2
       -2\sum_i\langle z_i,K_r\widetilde p_i\rangle-{\cal B}_H(p).
                                                               \tag{SH5}
\]
Indeed the old incident angular interactions have exactly the two
integration regions displayed in \({\cal B}_H\). Centering removes
only their radial means, which are already accounted for by the
signed radial terms. Circular rearrangement gives an upper on each
of their centered pairings. The new external angular interaction has
mean zero under the common rotation, and the new internal angular
contribution is exactly \({\cal A}_H(w)\).

For a general concentration put \(k_\alpha(0)=e^\alpha/I_0(\alpha)\).
One can use the correction
\[
 C_\alpha(v,w)\le [k_\alpha(0)-1]\min(v,1-v)\min(w,1-w).
                                                               \tag{SH6}
\]
To see this, integrate the mean-zero kernel \(k_\alpha-1\) on the
two arcs. Taking the complement of either arc reverses the sign
of the centered pairing. The absolute maximum of \(k_\alpha-1\)
is \(k_\alpha(0)-1\), since \(I_0(\alpha)\le\cosh(\alpha)\) by
reflection of the angular variable. Bound the centered integral after
choosing the smaller receiving and giving sets. Thus the \(H^2\)
debit is at most quadratic in the total angular impurity, with the
coefficient \(K_r[k_\alpha(0)-1]\) on the same pair of radii. For
cross pairs one can keep the smaller of the exact width cost and
(SH6). If an actual exterior angular moment is available, the maximum
over common rotation adds at least the modulus of any one nonzero
Fourier coefficient of its new external interaction. A mean-zero
function \(g\) on the rotation circle satisfies
\(|\widehat g(m)|\le \int(\sup g-g)=\sup g\) for \(m\ne0\).

## Equal two-tag shell with arbitrary exterior

If labels \(1,2\) each carry half of the pure shell and label 3
is absent there, put \(v=1_H(p_1-p_2)\) and
\(b=1_{H^c}(p_1-p_2)\). The exterior pressure only involves
\(b\), since the width difference of the replacing sectors on
\(H\) vanishes. Formula (SH1) becomes
\[
 \frac12\left[
 \frac8{\pi^2}\sum_{\substack{m\ge1\m\ {\rm odd}}}\frac1{m^2}
                              \iint_{H^2}K_{r,m}\,d\nu\,d\nu
                     -\langle v,K_rv\rangle\right]-\langle v,K_rb\rangle .
                                                               \tag{SH3}
\]
In particular the gain is at least
\[
 \frac{M^2}{2}\left[\frac8{\pi^2}L_1-\frac{W^2D}{4}
                       -\frac{\operatorname{osc}_H K_rb}{M}\right].
                                                               \tag{SH4}
\]
If \(b=0\), the exterior has no pressure regardless of its angular
layout or its third label's radial width. Even a tag assignment
maximizing the radial energy of the pure shell is then subject
to (SH4). Such assignments exist for fixed masses by weak
compactness of the scalar \(0\le p_1\le1\) admissible set and
compactness of \(K_r\) on the radial \(L^2\) space. A maximizer
is a pure radial tag assignment, since the radial quadratic
energy is strictly convex and a non-pure admissible point
can be split by an equal-volume perturbation on a positive
measure set of intermediate widths. Thus (SH4) detects a
distinct obstruction from the radial reassignment test.

The directed check gives \(L_1>1\) and \(D<25\) on the full square
\([1/2,7/10]^2\) for all \(r\in[.892,.944]\).
Consequently any balanced width law as above, with measurable
\(H\subset[1/2,7/10]\) and
\(\operatorname{osc}_H(K_rb)\le M/4\), admits an ordinary competitor
with strictly greater stability, by more than \(31M^2/200\).
There is no constraint on the order or number of switches of the
pure tags inside \(H\). For example \(b\equiv0\) meets the condition
throughout this entire closed rate band. This broad class has
positive radial mass available. On the full interval as shell,
\(M=e^{-1/2}-e^{-7/10}>.109\).
The more general case (SH2) also gives an exclusion when
\(\operatorname{osc}_H(K_r\widetilde p_i)\le
M w_i(1-w_i)/4\) for each \(i\) with \(0<w_i<1\).
In that case (SH2) is positive whenever at least two tags occur,
with gain at least \(\tfrac12M^2\sum_i[w_i(1-w_i)]^2\).

The equal two-tag result extends to every balanced width law
within summed \(L^1(\nu)\) distance \(M^2/20\) of any of the stated
pure-shell profiles. Starting from an arbitrary ordinary
realization of the perturbed widths, first transfer between
surplus and deficient labels on each circle to realize the
reference widths. This changes exactly half the summed width
distance in Gaussian label mass, by measurable splits on each
circle. Stability changes by at most twice the changed mass
from the union bound on the two noisy endpoints. Given the
resulting ordinary balanced reference realization, the sector
replacement then yields an ordinary balanced competitor for
the original partition with gain greater than \(M^2/10\).
The conclusion excludes these widths from actual maximizers, with arbitrary
angular realizations. It does not impose a sign on their stability deficit
from the simplex.

## An impure binary shell over the full band

Take \(H\subset[.5,.7]\), \(p_1+p_2=1\) on \(H\), and \(\int_Hp_1=\int_Hp_2=M/2\).
Set \(\eta=M^{-1}\int_H\min(p_1,p_2)d\nu\), \(b=1_{H^c}(p_1-p_2)\),
and let \(E\subset H^c\) be the radii where \(p\) is impure.
Suppose
\[
  \eta\le1/20,\qquad
  \operatorname{osc}_H(K_rb)\le M/4,\qquad
  \sup_H K_r1_E\le M/3.
\]
Then at every \(r\in[.892,.944]\), an ordinary balanced competitor
improves stability by more than \(.029M^2\), for every angular
assignment realizing these widths.

Indeed the mean-zero scalar \(v=1_H(p_1-p_2)\) has positive
and negative masses \(M(1-2\eta)/2\). The radial losses in (SH4)
therefore shrink by \((1-2\eta)^2\) and \(1-2\eta\), respectively.
The directed kernel check also gives \(K_r[k_\alpha(0)-1]<19\) on
\(H^2\): the peak kernel is at most \(\exp(2r(.7)/(1+r))/(1-r^2)\).
The internal angular debit in (SH5) is at most \(38\eta^2M^2\)
by (SH6). Since \(L_\alpha(v,w)\le\min(v,w)\),
\(C_\alpha(v,w)\le\min(v,1-v)\). Its cross-shell debit is thus
at most \(4\eta M\sup_H K_r1_E\), and the gains exceed
\[
 M^2\left[.155-\frac7{12}\eta-38.5\eta^2\right]>.029M^2.
\]
For \(H=[.5,.7]\) and \(E\subset[1.9,\infty)\), the last
hypothesis follows from \(M>.109\) and the directed bound
\(\sup_{t\le.7}K_r1_{[1.9,\infty)}(t)<.036\).
To verify this bound, on a slab \([l,u]\) use the conditional
law of \(s/(1-r^2)\), which is Gamma with shape \(N+1\)
given \(N\) Poisson with mean \(r^2t/(1-r^2)\).
Bound the mean by \(.7u^2/(1-u^2)\) and the Gamma threshold
from below by \(1.9/(1-l^2)\). The resulting survival is an
upper by monotonicity in shape and threshold. The replay sums
the first 51 terms and bounds the rest by the Poisson tail
with its geometric ratio bound. This family permits mixed
shells and arbitrary exterior angular arrangements satisfying
the displayed radial tests.

## Bounds used in the short directed replay

Set \(\delta=1-r^2\), \(k=r^2/\delta\), \(c=2r/\delta\)
and \(a=c\sqrt{ts}\). On the diagonal, differentiating the radial
kernel and using \(I_0(a)-I_2(a)=2I_1(a)/a\) gives
\[
 \partial_t\partial_s K_r(t,t)=
   (k-c/2)^2K_{r,0}(t,t)+kc(K_{r,0}(t,t)-K_{r,1}(t,t)).
\]
The off-diagonal absolute derivative is bounded by the supremum
of these diagonal derivatives. Indeed the positive Bessel power
series writes \(K_{r,0}(t,s)=\sum_n h_n(t)h_n(s)\);
differentiation term by term on this compact rectangle gives
a Gram matrix of the derivative vectors. Use Cauchy--Schwarz.

For the diagonal bounds use \(t\ge1/2\) in
\[
 e^{-a}I_0(a)=\pi^{-1}\int_0^\pi e^{-a(1-\cos\theta)}\,d\theta,\quad
 e^{-a}(I_0(a)-I_1(a))=\pi^{-1}\int_0^\pi
                       (1-\cos\theta)e^{-a(1-\cos\theta)}\,d\theta.
\]
Use \(t\le7/10\) in the external multiplier
\(e^{2rt/(1+r)}/\delta\). For each angular step use the left-end
bound of \(1-\cos\theta\) in the exponent and its right-end
bound in the factor. For the first harmonic, on the full radial
box,
\[
 -k(t+s)+a\ge
 \frac r{1+r}-\frac r\delta
                      \left(\sqrt{7/10}-\sqrt{1/2}\right)^2 .
\]
On each interval for \(a\in[c/2,7c/10]\), a lower enclosure of
\(e^{-a}I_1(a)\) uses \(e^{-a}\) at its upper endpoint and the
positive first 21 Bessel terms at its lower endpoint. Arb
encloses all inequalities using 52 equal correlation slabs
and 160 positive angular or concentration steps.

[Directed replay](check_three_cell_pure_shell_sector_replacement.py).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_pure_shell_sector_replacement.py
~~~
