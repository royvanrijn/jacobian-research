# Same-angle annular switch constraints on the .920 low ray

Consider two disjoint radial annuli in the plane. If label \(j\)
is abundant in the inner annulus and label \(i\) is abundant in the
outer annulus, then these labels occur at the same angles on a large
set of suitable circles. The score comparison at those angles
cancels the stationary price. A signed radial derivative, evaluated
on the same assignment, then constrains its circular mean and its
angular blocks together.

For \(r\in[.892,.922]\), take the physical annuli
\(I=[.289,.291]\), \(J=[.299,.301]\) and the score probe at
\(s_*=.295\). Let \(W=T_r(f_i-f_j)\), and let \(q(s)\) be the
circular mean of \(W\) at physical radius \(s\). Let \(\mu_I\)
be the Gaussian fraction of \(I\) occupied by \(j\), and \(\mu_J\)
the fraction of \(J\) occupied by \(i\). Use
\(\alpha=-q'(s_*)\). The following regions exclude every score winner.

- If \(\mu_I,\mu_J\ge .90\) and \(\alpha>.35\), all angular
  realizations are excluded.
- If \(\mu_I,\mu_J\ge .84\) and \(\alpha>.35\), the same assignment
  must have odd angular energy of \(-\partial_sW(s_*,\theta)\)
  exceeding \(.0009\). Its four signed de-aliased Gram diagonals at
  frequencies \(1,3,5,7\), defined below, must sum to more than
  \(.000445\). This excludes a finite moment region with no exact
  angular symmetry hypothesis.

No slope of the noise-stability value or value contact is assumed.
The occupancy and signed score probes use one underlying partition.

## Same-angle order and the fixed-radius derivative

Fix \(0<r<1\). Suppose the adjusted scores satisfy the winner rule.
For the chosen two labels this means \(W\le\beta_i-\beta_j\) on
\(A_j\), and \(W\ge\beta_i-\beta_j\) on \(A_i\). A balanced
global maximizer satisfies this pair rule. Indeed, if an essential
larger value on \(A_j\) exceeds an essential smaller value on
\(A_i\), exchange equal positive masses from those strict score
sets. The linear part of the expansion is positive, and the
quadratic part is nonnegative by positivity of \(T_r\).

Assume \(I,J\subset(0,\infty)\) are compact intervals with
\(\sup I<\inf J\) and \(\mu_I+\mu_J>1\).
Fubini gives radii \(a\in I,b\in J\) where the pair rule holds
almost everywhere and the indicated circular fractions are
at least \(\mu_I,\mu_J\). At the common angles of the two indicated
labels, a set of circular fraction at least \(1-\eta\) where
\(\eta=2-\mu_I-\mu_J\), the function
\[
  D(\theta)=\frac{W(ae_\theta)-W(be_\theta)}{b-a}
\]
is nonpositive. Write \(d=1-r^2\) and let \(\phi\) be the
standard Gaussian density. The score gradient and Hessian bounds are
\[
  L=\frac{r}{\sqrt d}\sqrt{\frac2\pi},\qquad
  H=\frac{4r^2\phi(1)}d.
\]
These follow by differentiating the conditional Gaussian density
against the contrast bounded by one, and integrating the absolute
first and second one-dimensional Gaussian differentiation
polynomials. Write \(B=\max J\) and \(K=L+BH\).
The angular derivative of \(D\) is bounded by \(K\), because
\[
 \big|a\nabla W(ae_\theta)-b\nabla W(be_\theta)\big|
       \le (b-a)(L+aH).
\]

For each integer \(k\ge1\) let \(P_k\) average the rotations by
\(2\pi j/k\) on the circle. Put \(G_k=\min_{0\le j<k}
D(\theta+2\pi j/k)\). This function is \(K\)-Lipschitz with period
\(2\pi/k\), and its positive set has circular fraction at most
\(\eta\). For any component of this set within one period, of
length \(\ell\), the positive part is at most \(K\) times the
distance to the nearer endpoint. Its integral is at most
\(K\ell^2/4\). Sum and normalize by the period to obtain
\(\int G_k\,d\sigma\le\pi K\eta^2/(2k)\). For every angular orbit
the \(k\) deviations of \(D\) from \(P_kD\) sum to zero. The
absolute minimum of those deviations is at most
\(\sqrt{(k-1)/k}\) times their Euclidean norm, by Cauchy–Schwarz
on the other \(k-1\) entries. Averaging the orbit bound and using
Cauchy–Schwarz again yields
\[
 \int D\,d\sigma\le
 \frac{\pi K\eta^2}{2k}+\sqrt{k-1}\,\|(1-P_k)D\|_2.
\]

For a fixed \(s_*\) between the annuli, put \(D_*=-\partial_s
W(s_*e_\theta)\) and define
\[
 \lambda_*=\sup_{u\in I,v\in J}
            \frac1{v-u}\int_u^v|s-s_*|\,ds .
\]
Then \(\|D-D_*\|_\infty\le H\lambda_*\). Since \(P_k\) is an
orthogonal projection, the mean and angular norm satisfy
\[
 \alpha\le\frac{\pi K\eta^2}{2k}
          +(1+\sqrt{k-1})H\lambda_*
          +\sqrt{k-1}\,\|(1-P_k)D_*\|_2 .                       \tag{AS1}
\]
The bound at the specified annuli has \(\lambda_*\le .003\).
Indeed each endpoint is at distance at most .006 from \(s_*\) and
the mean distance between endpoints on opposite sides is at
most half of their larger distance. Over \([.892,.922]\) one has
\(.003H<.017\). For the \(.90\) occupancy threshold the first
term at \(k=1\) is below \(.224\). For the \(.84\) occupancy
threshold the first term at \(k=2\) is below \(.286\). In the
latter case \(\alpha>.35\) therefore forces
\(\|(1-P_2)D_*\|_2>.030\), as claimed.

## Signed score probes in the shared angular Gram

Write \(t=|y|^2/2\) and \(d\nu(t)=e^{-t}dt\). For each angular
mode \(m\ge0\), let
\[
 K_m(s,t)=d^{-1}e^{-r^2(s^2/2+t)/d}
                    I_m(rs\sqrt{2t}/d),\qquad
 h_m(t)=-\partial_s K_m(s_*,t).
\]
Here \(I_m\) is the modified Bessel function. The mean derivative
\(\alpha\) is \(\int h_0(p_i-p_j)\,d\nu\). The derivative at a
nonzero angular frequency is
\(\xi_m=\int h_m(t)(a_{i,m}(t)-a_{j,m}(t))\,d\nu(t)\), using
the same physical angular frame and centered label contrast.
Append the four signed radial probes \(h_1,h_3,h_5,h_7\) to the
joint state functions of
[AL15–AL18](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#a-radial-covariance-budget-shared-by-the-labelled-angular-blocks).
In the sixteen-bin comparison let \(Q_m\) be the quadratic
form on the probe \(h_m\) and contrast \(i-j\) in the real
residue-\(m\) block divided by its main-frequency sinc square.
It includes \(|\xi_m|^2\) and a nonnegative alias contribution.
For an ordinary common assignment Parseval gives
\[
 \|(1-P_2)D_*\|_2^2
       =2\sum_{\substack{m\ge1\m\ {\rm odd}}}|\xi_m|^2
       \le 2\!\!\sum_{m=1,3,5,7}Q_m+10^{-5}.                   \tag{AS2}
\]
All four forms are affine in the same augmented Gram blocks as the
label, overlap and alias constraints. Neither a phase choice nor a
separate radial assignment is introduced.

To bound the tail in (AS2), the circle cap gives
\(|a_{i,m}-a_{j,m}|\le 2/\pi\). For \(u=rs_*\sqrt{2t}/d\), use
\(I_m'(u)=(I_{m-1}(u)+I_{m+1}(u))/2\) and the positive-series
identity \(e^u=I_0(u)+2\sum_{m\ge1}I_m(u)\).
Terms in \(I_m\) have exponential degree at least \(m\).
Thus the sum of \(I_m\) over odd \(m\ge9\) is bounded by half
the exponential tail starting at degree 9, and the sum of
\(I_{m-1}+I_{m+1}\) by the full tail starting at degree 8.
Termwise radial integration against \(d^{-1}e^{-t/d}\)
and bounding the remaining \(s_*\)-prefactor by one gives
\[
 \sum_{\substack{m\ge9\m\ {\rm odd}}}|\xi_m|
 \le\frac1\pi\left[
   \frac{r^2s_*}d\sum_{n\ge9}\frac{z^n\Gamma(1+n/2)}{n!}
   +r\sqrt{\frac2d}\sum_{n\ge8}\frac{z^n\Gamma(3/2+n/2)}{n!}
 \right],
 \qquad z=rs_*\sqrt{2/d}.
\]
All terms increase with \(r\). Successive ratios in a series with
Gamma parameter \(\tau\) are at most
\(z\sqrt{\tau+n/2}/(n+1)\), by Gamma log-convexity, and this
majorant decreases in \(n\) on the two tails. A geometric sum
at \(r=.922\) gives twice the square of the displayed upper
below \(7.04\cdot10^{-6}\). This proves (AS2).

## Exact attained width laws and replay

Start with the exact balanced oscillatory profile \(W\) from
[the annular winner replay](check_three_cell_d900_annular_winner_gate_0920.py).
Work in the uniform survival variable \(y=e^{-t}\).
For either \(p=.90\) or \(p=.84\) place width \((1-p,0,p)\) on
\([.95850,.95920]\), and width \((p,0,1-p)\) on
\([.95565,.95635]\). On the rest of \([11/12,1]\) use width
\((1,0,0)\). Restore exact balance by subtracting the vector
of mass changes divided by \(1/12\) on \([1/4,1/3]\).
The resulting simplex-valued law has the stated occupancies,
and is pure label one on the whole disk \(B_{.02}\).
The earlier core-presence annular tests therefore do not apply
for the pair \(i=1,j=3\). The balanced laws both lie in the low
positive physical rectangle. Their first heads are near
\((.21474566,.10743723)\) and \((.21474657,.10743814)\), respectively.
Both are outside the earlier hull and cyclic width comparisons
with the same cyclic reference, and their TT1 and three TE1
gates exceed .11 and .05, respectively. The hull separating
integral is supported on \([1/12,1/4]\), unchanged by the
modification. The cyclic width and degree-40 distances can decrease
by at most the ordinary \(L^2(\nu)\) distance of the modification.

The checker bounds \(-q'(s)>.358\) uniformly on the rectangle
\((r,s)\in[.892,.922]\times[.289,.301]\), using closed intervals
of width .0002 in both variables. The series of \(I_0\) is retained
through index 18. Differentiating a full summand multiplies it by
\(2n/s-r^2s/d\). The omitted absolute derivative is bounded by
integrating the complete radial Gamma moment of each monomial
with \(|p_i-p_j|\le1\), and by using the ratio
\(r^2s^2/(2d(N+1))\) starting at index \(N+1=19\).
The signed radial step moments, shell inclusions, and interval
constants are evaluated with Arb.

For \(p=.90\) the radial comparison excludes every angular
realization. For \(p=.84\) take each angular slice \(\pi\)-periodic,
with scaled consecutive arcs on the half-circle. All four odd
residues vanish, including aliases because the number of bins is
even. It violates the new finite Gram cut. At \(r=.920\) and
\(s=s_*\) the same example has \(\alpha<.53\), whereas the
\(k=1\) angular cap alone exceeds .55. The odd-energy requirement
therefore supplies a distinct conclusion for this profile.

The same exclusion holds in a width-preserving angular
neighborhood of the half-turn example. For each probe, with \(R\)
the physical source radius, complete the square in the bound for
\(|\partial_s K_m|\) after using \(I_m(u),I_m'(u)\le e^u\).
The result is
\[
 |h_m(t)|\le \frac{e^{s_*^2/2}}{d^2}
                 \big[(1+r^2)s_*+\sqrt d\,e^{-1/2}\big]<40
\]
on the whole band. If the labels change on a set of Gaussian mass
\(\varepsilon\) without changing the widths, each weighted odd
moment of the contrast changes by at most \(80\varepsilon\).
For a main residue \(\ell\), the alias weights after the sinc
normalization sum to
\(\pi^2\ell^2/[16^2\sin^2(\pi\ell/16)]\le\pi^2/4<2.5\).
Hence the four diagonals have sum at most \(64000\varepsilon^2\).
At \(\varepsilon\le 1/20000\) this is below \(.000445\).
The radius and annulus data remain fixed by width preservation.

[Directed same-angle replay](check_three_cell_two_annulus_switch_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_two_annulus_switch_0920.py
~~~

## Count the angular derivative on the same widths

Fix \(d=1-r^2\) and \(\kappa=r/\sqrt d\). All angles have normalized Haar
measure. For \(F=f_i-f_j\) and \(W=T_rF\), differentiation of the
conditional Gaussian density in a radial and an orthogonal direction
gives
\[
 \partial_\theta\partial_sW(se_\theta)
 =\kappa\,\mathbb E\big[Z_2(1+\kappa s Z_1)
                F(rs e_\theta+\sqrt d(Z_1e_\theta+Z_2e_\theta^\perp))\big].
\]
The two coordinates are independent. Using \(|F|\le1\) gives the universal
angular bound
\[
 H_\sharp(s)=\kappa\sqrt{2/\pi}\,\mathbb E|1+\kappa sZ|.
\]
It increases in \(\kappa\) and in \(s\) by convexity and symmetry of the
Gaussian expectation. For \(r\in[.892,.922]\) and \(s\le.301\), the
checker evaluates \(H_\sharp(.301)<2.001\) at \(r=.922\).
Averaging this mixed derivative along a radial secant therefore replaces
\(K\) by \(2.001\) in (AS1). With the old fixed-radius transport this
gives the angular-free cap \(.339\) when both annular occupancies are
at least \(.84\). In particular all angular realizations of the existing
\(.84\) example are excluded.

The kernel measure on source radius \(R=|y|\) in width variables is
\(d\nu=R e^{-R^2/2}\,dR\). Write
\[
 z=\frac{rR}{d},\quad u=sz,\quad w=\frac{r^2s^2}{d},\quad
 E=\frac1d e^{-r^2(R^2+s^2)/(2d)},\quad
 \zeta(p)=\min(p_i,1-p_i)+\min(p_j,1-p_j).
\]
The polar kernel for the mixed derivative is
\[
    E z\sin\psi\,(1-w+u\cos\psi)e^{u\cos\psi}.
\]
It is odd in the source angle \(\psi\) relative to \(e_\theta\).
Let \(B(s,R)\) be its absolute angular mean and \(C(s,R)\) any upper
bound for its absolute maximum. Since the derivative has zero angular
mean, subtract either zero or one from a label indicator and use the
smaller \(L^1\) norm. The resulting width-only upper bound is
\[
 |\partial_\theta\partial_sW(se_\theta)|
 \le {\cal K}(s,p):=\int\min\{B(s,R), C(s,R)\zeta(p(R))\}\,d\nu(R).
                                                               \tag{WA1}
\]
The term \(B\) uses \(|F|\le1\) on each circle. If desired, selecting one
of the two bounds separately on any fixed radial sets gives an upper
by a fixed sum of a constant and a linear width functional, after also
majorizing each \(\min(p_b,1-p_b)\) by either argument.

For \(w\le1\), the replay uses
\[
 B(s,R)=\frac{E}{\pi s}\int_{-u}^{u} e^x|1-w+x|\,dx,\qquad
 C(s,R)=Ez(1-w+u)e^u\min\{1,e^{-1/2}/\sqrt u\}.
\]
For \(u=0\) the peak is defined to be zero. The first formula is the
substitution \(x=u\cos\psi\); the second follows from
\(\sin\psi\le\sqrt{2(1-\cos\psi)}\) on \([0,\pi]\) and by maximizing
\(\sqrt{2v}e^{-uv}\) over \(v\ge0\). The absolute integral is increasing
in \(u\) and convex in \(w\). Its antiderivative before taking the
absolute value is \(H(x)=e^x(x-w)\); split at \(x=w-1\) if this point
is inside the integration interval. These facts give the directed
rectangle bounds used below.

Let \({\cal K}_{\max}(p)=\sup_{s\in[.289,.301]}{\cal K}(s,p)\).
For either annulus choose a radius at which its stated label has
occupancy at least its normalized Gaussian annular mass. The common
angles satisfy the original secant winner inequality. Put
\(\eta=2-\mu_I-\mu_J\) as in (AS1). On a positive component of angular
length \(\ell\), the secant function contributes at most
\({\cal K}_{\max}(p)\ell^2/4\). Thus every score winner must satisfy
\[
 \inf_{\substack{a\in I\ b\in J}}\frac{q(a)-q(b)}{b-a}
       \le \frac{\pi\eta^2}{2}\,{\cal K}_{\max}(p).
                                                               \tag{WA2}
\]
The means, occupancies and width-dependent angular bound all refer to
the same ordinary assignment. In the fixed radius interval, it is
useful to choose the exact midpoint of the secant when verifying the
lower bound on the left. The midpoint lies in \([.294,.296]\), and the
error from the midpoint derivative is at most
\((.012)^2\kappa^3\sqrt6/24\), since the normal third Hermite polynomial
has squared norm \(6\).

For correlation transport of a fixed-radius derivative at the midpoint
of a rate slab, write \(H_2(x)=x^2-1\) and \(H_3(x)=x^3-3x\).
Differentiating the conditional Gaussian with respect to \(r\) gives
\[
 \partial_r\partial_s W(se_\theta)
 =d^{-3/2}\mathbb E \left[F(Y)
 \left(
       d Z_1-r^2\big(H_3(Z_1)+Z_1 H_2(Z_2)\big)
                   + r s\sqrt d\, H_2(Z_1)
 \right)\right],\qquad
 Y=rs e_\theta+\sqrt d(Z_1 e_\theta+Z_2 e_\theta^\perp).
\]
The four displayed Hermite terms are orthogonal. Their squared norms
give the pointwise upper bound
\(d^{-3/2}\sqrt{d^2+8r^4+2r^2s^2d}\) for the absolute rate derivative.
To transfer from \(s_*=.295\) to a secant midpoint, also use the existing
Hessian bound \(H\) times \(.001\). These estimates avoid interval
cancellation in the signed radial Bessel integral.

## A weaker-majority fixture and a width neighbourhood

Take the same balanced fixture construction above with target \(.79\)
on both annuli. Its centre is pure in \(B_{.02}\), the head is still on
the low positive ray, and its TT1 and three TE1 gates exceed \(.11\) and
\(.05\). The directed comparison of the two sides of (WA2) gives a positive
margin greater than \(.0068\) in each of 150 rate slabs covering
\([.892,.922]\), with the sharper cap \( {\cal K}_{\max}<1.694\) throughout.
It splits the \(s\) interval into 12 cells to enclose the derivative
budget and uses a grid of step \(1/1600\) in the survival variable,
augmented by all width jumps and the survival cutoff \(1/200\).
For source radius above the cutoff radius \(T=\sqrt{-2\log(1/200)}\),
the mixed-derivative tail is bounded by
\[
  \kappa\sqrt{1+w}\exp\left(-\frac{(T-rs)^2}{4d}\right)
\]
using Cauchy--Schwarz and the exact two-dimensional Gaussian norm tail.
The rate bounds use the derivative at the midpoint of each rate slab
and the Hermite transport just proved.

The same gate excludes all score winners for every width law at
ordinary width \(L^1\) distance at most \(10^{-6}\) from this fixture.
Indeed completing the square in the kernel exponent gives a uniform
supremum bound of \(70\) for the mixed angular kernel and \(42\) for the
first radial kernel derivative. Explicitly put \(a=\sqrt{d_{\max}}e^{-1/2}\)
with \(d_{\max}=1-.892^2\), \(d_{\min}=1-.922^2\), and \(s_+=.301\).
The respective upper expressions are
\[
 \frac{e^{s_+^2/2}}{d_{\min}^2}
 [s_++a+(s_+/d_{\min})(s_+^2+2s_+a+2d_{\max}e^{-1})],
 \qquad
 \frac{e^{s_+^2/2}}{d_{\min}^2}(2s_++a).
\]
Both hold by the maxima of \( |z| e^{-z^2/(2d)}\) and
\( z^2 e^{-z^2/(2d)}\) with \(z=rR-s\), and the checker verifies the
rounded bounds. For width distance \(\Delta\) the left of (WA2) can
decrease by at most \(42\Delta\), the derivative budget can increase
by at most \(70\Delta\), and \(\eta\) can increase by at most
\(\Delta/.00055\). The last assertion uses disjoint annuli whose
Gaussian masses both exceed \(.00055\). The sum of the resulting
debits is less than \(.0042\) for \(\Delta\le10^{-6}\). Thus this is a
region of full width laws and arbitrary angular assignments, with
no angular symmetry or angular Gram hypothesis.

[Width-aware annular replay](check_three_cell_width_aware_annular_switch_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_width_aware_annular_switch_0920.py
~~~
