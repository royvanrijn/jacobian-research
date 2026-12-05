# Physical orbit permutations and simultaneous angular loss

Let \(A\) be an ordinary balanced planar three-cell maximizing
partition at \(0<r<1\). Encode labels by
\(u\in\{1,\omega,\omega^2\}\) with \(\omega=e^{2\pi i/3}\),
and let \(R\) denote physical rotation by \(120^\circ\).
Write \(u=u_0+u_1+u_2\) for the rotation characters,
\(u_k(Rx)=\omega^k u_k(x)\). Write \(E_0,E_+,E_-,D\)
for respectively all-equal, positive cyclic, negative cyclic,
and two-equal physical rotation orbits. Set
\[
 U_+=1_{E_+}u_1,\qquad U_-=1_{E_-}u_2,\qquad D_k=1_Du_k,
 \qquad Q(v)=\langle v,T_rv\rangle .
\]
The inner product conjugates its first argument. The scalar
energy normalization is \(S_r(A)=1/3+(2/3)Q(u)\).
The physical types differ from the rotation-coded tuple types
used for the angular matched support test.
[Physical orbit exchanges (OE1–OE5)](THREE_CELL_CYCLIC_ORBIT_EXCHANGES.md)
[Rotation-coded orbit support](THREE_CELL_BALANCED_ORBIT_ANCHOR.md)

## PA1. Three balanced merges cannot all have small angular loss

Write \(t=|x|^2/2\), and let \(m_\pm,m_D\) be the masses of
\(E_\pm,D\) under the radial-angular probability measure
\[
  d\widetilde\gamma_r(t,\theta)=d\mu_r(t)d\sigma(\theta),
  \qquad
  d\mu_r(t)=
       \frac{\sqrt t\,e^{-t/(1-r)}}{\Gamma(3/2)(1-r)^{3/2}}\,dt ,
\]
where \(\sigma\) is uniform probability on the circle.
Set
\[
       c_1=\frac{3\sqrt3}{2\pi},\quad
       b(m)=\frac3\pi\sin(\pi m/3),\quad
       k_r=\frac{\pi r(1-r)}{6(1+r)^2}.
\]
Then every actual maximizing partition satisfies
\[
 \begin{split}
 k_r\left[c_1^2-b(m_+)^2-b(m_-)^2
                      -\frac{2c_1}{\sqrt3}m_D-\frac{m_D^2}{3}\right]
 \ \le\ \frac23\left[
   Q(u_0)+\max\{Q(D_1),Q(D_2)\}
       +2\sqrt{\min\{Q(U_+),Q(U_-)\}\,\frac{r\gamma_2(D)}3}
                                                       \right].
                                                               \tag{PA1}
 \end{split}
\]
This test can exclude substantial opposite-orientation mixtures
independently of the size of their original cyclic score defect.

For each \(\zeta^3=1\), conjugate the pure negative orbits and
relabel them by phase \(\zeta\). This gives an ordinary balanced
partition \(B_\zeta\), since each modified orbit originally uses
all three labels. Its complex code is
\[
       u_0+(U_++D_1+\zeta\overline{U_-})+D_2 .
\]
The terms in parentheses form the positive rotation character;
let \(F_\zeta\) be the fractional assignment projecting onto that
character together with the constant label mean. Its circular
widths are \(1/3\), since \(F_\zeta\) is invariant under the
combined rotation and label cycle. The cyclic energy of
\(F_\zeta\) is the same as the positive-character contribution
of \(B_\zeta\).

For each radius \(t\), let
\(a_\zeta(t)=\int e^{-i\theta}
                   (U_++D_1+\zeta\bar U_-)(t,\theta)\,d\sigma\).
The equal-width angular deficit bounds
\[
 S_r(T)-S_r(F_\zeta)\ \ge\
                      k_r\left(c_1^2-
                                  |\mathbb E_{\mu_r}a_\zeta|^2\right).
                                                               \tag{PA2}
\]
Here is the detail of the radial and label normalizations.
On radii \(t,s\), the angular weight is
\(\exp(a\cos\theta)\), \(a=2r\sqrt{ts}/(1-r^2)\).
Extract \(ae^{-a}\cos\theta\) from this exponential; its
remaining derivative in the cosine is nonnegative, so
rearrangement of the remainder gives a nonnegative deficit.
The projected assignment has all three width-one-third
fractional slices. This rearrangement applies to a fractional
slice by the linear interval bathtub step under the fixed
mass constraint, or by fixing each slot in turn and choosing
an indicator maximizer. In the first angular mode the three
indicator Fourier coefficients are \(a_\zeta/3\) times the
three conjugate label roots, so the first-mode deficit is
\(\frac13(c_1^2-\operatorname{Re}(a_\zeta(t)\overline{a_\zeta(s)}))\).
Its sign is nonnegative at every radius pair, since every
first coefficient has modulus at most \(c_1\) by angular
bathtub comparison. Including the radial Mehler factor
\((1-r^2)^{-1}e^{-r^2(t+s)/(1-r^2)}\), use
\(e^{-a}\ge e^{-r(t+s)/(1-r^2)}\). The resulting separated
radial density against \(e^{-t}dt\) is proportional to
\(\sqrt t\,e^{-rt/(1-r)}\). Its two normalization factors
give \(2r\Gamma(3/2)^2(1-r)^3/(3(1-r^2)^2)=k_r\).
This gives (PA2).
[Equal circular widths and first-mode loss (G7)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#circular-balance-and-compatibility-of-first-angular-moments)

Let \(A_+,A_-\) be the tilted first coefficients of
\(U_+,\overline{U_-}\), respectively. Any function with
root-of-unity values on a support of tilted mass \(m\),
and zero outside, has coefficient at most \(b(m)\) in
modulus. In fact rotate the coefficient onto the real
axis. Its contribution is bounded by the maximum of
the three cosines with respective phases separated by
\(2\pi/3\). To maximize the integral over a support of
fixed product-measure mass \(m\), fill the three angular
intervals of half-width \(\pi m/3\) where this maximum is
largest. The radial part is a probability law.
The integral is exactly \(b(m)\). Thus \(|A_\pm|\le b(m_\pm)\).
The tilted coefficient \(A_D\) of \(D_1\) is bounded
by \(m_D/\sqrt3\), since \(|D_1|=1/\sqrt3\) on \(D\).
Averaging (PA2) over the three \(\zeta\) removes all
mixed terms with \(A_-\) and gives the left side in
(PA1) as a lower bound for the average angular deficit.

Orthogonality of rotation characters, with the same phase
average cancelling its positive-character cross term, gives
the exact upper accounting
\[
 S_r(T)-\frac13\sum_\zeta S_r(F_\zeta)
   = S_r(T)-S_r(A)+\frac23\left[
                Q(u_0)+Q(D_2)+2\operatorname{Re}
                             \langle U_-,T_rD_2\rangle\right].
\]
The first term is nonpositive by global maximality
and is zero at a contact. The last pairing is bounded
above by \(\sqrt{Q(U_-)r\gamma_2(D)/3}\).
Indeed the nonzero rotation character \(D_2\) has zero
mean and squared norm \(\gamma_2(D)/3\).
Repeat the test with the two orientations exchanged.
It gives (PA1) with the smaller of the two \(Q(U_\pm)\).

## PA2. A concrete high-band exclusion

For \(m=\min(m_+,m_-)\), the bound \(m_++m_-\le1\) and
monotonicity of \(b\) give
\[
 c_1^2-b(m_+)^2-b(m_-)^2
 \ge \frac{9}{2\pi^2}
         \left(\cos(\pi(1-2m)/3)-\tfrac12\right)
 \ge \frac9{2\pi^2}m .
\]
The last step is the chord bound for the cosine on
\([0,\pi/3]\). In particular none of the balanced actual
maximizers on \([.90,.91]\) satisfies all three inequalities
\[
       \gamma_2(E_0)\le 10^{-4},\qquad
       \gamma_2(D)\le10^{-8},\qquad \min(m_+,m_-)\ge .04 .
                                                               \tag{PA3}
\]
For explicit comparisons, \(k_r>.01\),
\(9/(2\pi^2)>.45\), and
\[
 \frac{d\mu_r}{d\nu}(t)\le
      [\Gamma(3/2)(1-r)\sqrt{2 e r}]^{-1}<6,
 \qquad d\nu=e^{-t}dt.
\]
Use \(e>8/3,\ \pi>3,\ \pi^2<10\) for these bounds.
Thus the left side of (PA1) is greater than
\(.01(.018-2\cdot6\cdot10^{-8}-(6\cdot10^{-8})^2/3)>
.000179\).
The invariant field \(u_0\) has zero mean by balance
and zero degree-one projection by rotation invariance.
Hence \(Q(u_0)\le r^2(\gamma_2(E_0)+\gamma_2(D)/3)\).
Also \(Q(D_k)\le r\gamma_2(D)/3\) for \(k=1,2\), and
\(Q(U_\pm)\le1\). The right side in (PA1) is then less
than \(\frac23(.0001+2\cdot10^{-8}/3+.00012)<.00015\).
This yields the contradiction.

The same estimate bounds \(m\) by a constant times
\(Q(u_0)+\sqrt{\gamma_2(D)}\) without the numerical
hypotheses of (PA3). In particular arbitrary actual
maximizers on the band with sufficiently small
\(\gamma_2(E_0)+\gamma_2(D)\) must be simplex,
even without a prior bound on an orientation's
symmetry defect. To see the last statement uniformly,
(PA1) makes one tilted pure-orientation mass tend to
zero. On any fixed compact interval of positive radii
the tilt density has a positive uniform lower bound,
so the ordinary mass of the minority orientation tends
to zero as well, by Gaussian tails at both ends.
Choose the majority orientation for the cyclic
projection. The residual's ordinary squared norm is
then tending to zero, since its support is contained
in the minority, all-equal and two-equal sets.
The explicit small-score entry (CDE2–CDE6) applies.
This last compactness-of-masses implication does not
give the explicit bounds (PA3) on the entire
small-all-equal and small-two-equal region.
[Cyclic score entry](THREE_CELL_CYCLIC_DILATION_ENTRY.md)

## PA3. Full physical permutations fix the invariant component

Choose a fundamental wedge \(\Omega\), with quotient law
\(3\,d\gamma_2\) there. Write \(V=(u_1,\bar u_2)\); both coordinates
are in the positive rotation character. At a representative
\(x\in\Omega\), arbitrary permutations of the three **physical**
labels \(u(R^jx)\) keep \(u_0(x)\) fixed. The six allowed values
of the two-vector are exactly
\[
         \eta V(x)\quad\text{and}\quad
         \eta(\overline{V_2(x)},\overline{V_1(x)}),
                               \qquad \eta^3=1.             \tag{PA4}
\]
The first set comes from translations of \(j\) in
\(\mathbb Z/3\), and the second from \(j\mapsto k-j\).
A measurable choice extends in the positive character
over every orbit and produces an ordinary balanced
partition, without any price correction. This is
because every orbit retains its original multiset of
physical labels. In particular these operations do
not impose the different constraint of a fixed
rotation-coded projection.

For \(0<s<1\) where the simplex is globally optimal,
and a complex two-component positive-character probe
\(Z\) of Gaussian \(L^2\) norm one, put
\[
 M_s^{\rm phys}(Z)=\int_\Omega
       \max_{W\ {\rm in}\ (PA4)}
           {\rm Re}\,[\bar W\cdot T_{\sqrt s}Z(x)]\,3d\gamma_2(x).
\]
The maximum is attained by choosing one of the six
physical permutations independently at each orbit.
Since \(Q_s(u_2)=Q_s(\bar u_2)\), the partition
comparison and Cauchy--Schwarz give
\[
             S_s(T)-\frac13-\frac23Q_s(u_0)
                         \ \ge\ \frac23 M_s^{\rm phys}(Z)^2 .
                                                               \tag{PA5}
\]
Use upper anchors conditionally at a rightmost contact
or certified lower anchors. At the base rate, for
every measurable selection \(W\) in (PA4), global
maximality gives the finite support-gain restriction
\[
      2{\rm Re}\langle V-W,T_rV\rangle\ge Q_r(W-V).
                                                               \tag{PA6}
\]
This follows by expanding the energy of the ordinary
balanced physical permutation. For rotations only,
the single-cut instances recover (OE1). Reflections
also change the two cyclic character components.

For example, one can assign a reference positive
simplex labeling on the entire physically all-distinct
support \(E_+\cup E_-\), since each such orbit contains
all three labels. Leaving \(D\) unchanged and trying
three global phases gives a full Mehler stability
reserve from that restriction of the simplex.
Alternatively a linear harmonic probe on the first
component of \(V\) gives the inexpensive lower bound
\[
 \sup_Z M_s^{\rm phys}(Z)\ \ge\ \sqrt{\frac s2}
     \left(c_1\int_{E_+\cup E_-}|x|d\gamma_2
                     +\frac1{2\sqrt3}\int_D|x|d\gamma_2\right).
\]
For the pure orbits choose the nearest root phase for
the probe: its phase-average coefficient is \(c_1\).
For a two-equal orbit \(|u_1|=1/\sqrt3\) and its three
physical placements supply the three root phases of
this coefficient, so the best real projection is at
least half its modulus for every probe phase. All the
assignments preserve orbit quotas exactly.

The tests exclude macroscopic chirality coexistence
when the all-equal and two-equal sectors are small.
They do not control arbitrary maximizers with sizable
all-equal or two-equal sectors, and do not give
the unconditional DC6 cap or full interval closure.

## PA4. Optimized two-mode extraction with the same chirality merges

In (PA1) one can replace the tilted law and coefficient by
\[
  \sigma_r=\frac{1-r^2}{1+3r/16},\qquad
  d\mu_r^*(t)=\frac{\sqrt t\,e^{-t/\sigma_r}}
                    {\Gamma(3/2)\sigma_r^{3/2}}\,dt,\qquad
  k_r^*=\frac{\pi r(1-r^2)}{6(1+3r/16)^3}.
\]
In each mixed pairing bound on the right, one can also replace
\(\sqrt{Q(U_\pm)r\gamma_2(D)/3}\) by its minimum with
\(\gamma_2(D)/\sqrt3\). On the entire band \([.90,.91]\) these
changes exclude all actual balanced maximizers satisfying
\[
   \gamma_2(E_0)\le .001,\qquad \gamma_2(D)\le .0002,\qquad
   \min(\widetilde\gamma_r^*(E_+),\widetilde\gamma_r^*(E_-))\ge .04.
                                                               \tag{PA7}
\]
Here \(\widetilde\gamma_r^*\) has radial law \(\mu_r^*\) and uniform
angular law.

For each radius pair of a cyclic fractional assignment, its two
circular widths are \(1/3\) in each label. The proof of (GAC20)
at \(p=q=(1/3,1/3,1/3)\) gives the full relation
\(\Delta_2\ge-(3/4)\Delta_1\) for the cosine mode losses.
The one-set inequality (TME2) used there applies to densities
in \([0,1]\) of the stated mass by the density formulation in
its proof. Equivalently one can approximate each density by
fixed-mass indicators on finer panels. The first two moments
converge, which suffices for the two-mode relation. The
supporting tangent to \(ae^{az}\) at \(z=-3/16\) has
coefficients \(\lambda+4\mu z\) with
\(\lambda-(3/4)\mu=ae^{-3a/16}\). Subtracting the polynomial
\(\lambda\cos\theta+\mu\cos(2\theta)\) leaves a kernel
nondecreasing in its cosine. Circular rearrangement then gives
the total pair loss at least \(ae^{-3a/16}\Delta_1\).
The whole first-mode deficit is retained, including the angular
orientation loss when the two width vectors coincide.
[Optimized derivative minorant (GAC21)](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac8-optimized-monotone-angular-remainder)
[Density form of the two-moment bound (TME1–TME2)](THREE_CELL_SHARP_TWO_MODE_ENERGY.md#tme1-the-exact-energy-of-the-first-two-fourier-moments)

Use \(e^{-3a/16}\ge
\exp[-(3r/(16(1-r^2)))(t+s)]\) in the nonnegative deficit.
The radial coefficient becomes
\(2r\Gamma(3/2)^2(\sigma_r)^3/(3(1-r^2)^2)=k_r^*\).
The same phase average and angular support bound give (PA1)
with the new tilt. For the upper pairing, use
\(|T_rU_\pm|\le1\) and \(|D_k|=1_D/\sqrt3\) to obtain the
additional estimate \(|\langle U_\pm,T_rD_k\rangle|
\le\gamma_2(D)/\sqrt3\). This estimate uses the actual support
of the mixed-orbit field.

For the stated band \(\sigma_r>.1719/1.171\),
\(\sigma_r<.19/(1+3\cdot.90/16)\), and \(k_r^*>.05\), using
\(\pi>3.14\). Maximizing the density ratio in \(t\) gives
\[
 \frac{d\mu_r^*}{d\nu}
 \le[\Gamma(3/2)\sigma_r\sqrt{2e(1-\sigma_r)}]^{-1}<4
\]
using \(\Gamma(3/2)^2>3/4\) and \(e>8/3\).
Thus the lower side of (PA1) exceeds
\(.05(.45\cdot.04-8\cdot.0002-(4\cdot.0002)^2/3)
>.0008199\).
Its upper side is less than
\[
 \frac23\big[.83(.001+.0002/3)+.91\cdot.0002/3+1.16\cdot.0002\big]
 <.0007854.
\]
This proves (PA7).

## PA5. A direct dilation entry for both orientations and positive mixed-orbit mass

At any \(r\in[.90,.91]\) set
\(\beta=\tfrac23Q(u_0)\), \(\delta=\gamma_2(D)\).
Every actual balanced maximizer with
\[
                          \beta+\delta\le2.4\cdot10^{-14}
                                                               \tag{PA8}
\]
is the regular simplex. This tests the invariant score energy and the
mixed-orbit mass and permits arbitrary energies of the two pure
orientations. In particular it need not start within the original
single-orientation score basin (CDE2–CDE6).

Use the DC6 pair polynomial \(D_r(X,Y)\) and write \(\mathscr D_r(v)\)
for its quadratic pairing with a scalar complex field \(v\), taking
the real part. Let \(\mathscr B_r\) denote the symmetric real
polarization. On a label-vector field the notation denotes the sum
of the component pairings. The scalar constant has zero pairing
with itself by the volume identity. This also follows from
(DC6) using the independent \(\chi^2_2\) laws of \(U,V\) and
\(\mathbb E C^2=2\). For any label code \(v\), the label dot
product at \(X,Y\) is \(1/3+(2/3)\operatorname{Re}(v(X)\bar v(Y))\).
The DC6 polynomial commutes with joint rotations and is real.
Consequently the decompositions and the three-phase averaging used
in (PA1) give the exact identity
\[
 \mathcal A_b=\frac13\sum_{\zeta^3=1}\mathscr D_r(F_\zeta)
   +\frac23[\mathscr D_r(u_0)+\mathscr D_r(D_2)
                      +2\mathscr B_r(U_-,D_2)].             \tag{PA9}
\]
No optimizing property is assumed for the separate \(F_\zeta\).

For each \(F_\zeta\) use the angular deficit function \(g_\zeta\)
of (CDE4). It belongs to \([0,1]\) and its joint radial integral
equals \(S_r(T)-S_r(F_\zeta)\). Hence its phase average \(\bar g\)
also belongs to \([0,1]\). The energy identity from (PA1) gives
\(\mathbb E\bar g\le \beta+\delta\). Here \(|T_rU_-|\le1\),
\(Q(D_2)\le r\delta/3\), and
\((2/3)(r/3+2/\sqrt3)<1\).
Apply (CDE4–CDE5) to \(\bar g\). For \(L>0\) this gives
\[
 \frac13\sum_\zeta\mathscr D_r(F_\zeta)
 \le (3+410L^2)(\beta+\delta)
             +410e^{-L}(2L^2+6L+6).
\]
The coefficient bound is \(r(1+r)^2/(1-r)^2<410\).
The CDE6 proof applies to the two real components of
\(\sqrt{2/3}\,u_0\), which have zero mean, combined squared norm at
most \(2/3\) and combined smoothed energy \(\beta\).
For \(0\le\beta\le (2/3)e^{-2}\) it gives
\[
 \tfrac23\mathscr D_r(u_0)
    \le 500\beta\log^2((2/3)/\beta)
\]
with value zero at \(\beta=0\). Use
\(2+r+r^{-1}<4.02\) and \(-\log r\ge .09\) for the constant.
[Dilation polynomial and cap (DC6–DC7)](THREE_CELL_DILATION_CONICAL_ENTRY.md#joint-dc6-entry-test-on-the-middle-band)
[Cyclic angular and spectral pairing bounds (CDE4–CDE6)](THREE_CELL_CYCLIC_DILATION_ENTRY.md#the-cyclic-part-is-bounded-by-its-angular-deficit)

For the remaining terms, let \(W_0=U+V\) in the DC6 notation.
Using \(C^2\le UV\le W_0^2/4\) and
\(|U^2-V^2|\le W_0^2\) yields \(|D_r(X,Y)|\le6W_0+(3/2)W_0^2\)
on this band. Conditional on \(Y=y\), the orthogonal
midpoint and difference transformation writes
\(W_0=|y|^2+|\mathcal Z|^2\) for an independent standard
planar Gaussian \(\mathcal Z\). Thus the conditional upper
polynomial is \(24+12|y|^2+(3/2)|y|^4\).
The modulus of the mixed scalar product in (PA9) is bounded
pointwise by \(1_D(Y)/\sqrt3\), and that of the \(D_2\)
self product by \(1_D(Y)/3\). The combined coefficient
\((2/3)(1/3+2/\sqrt3)\) is less than one.
For any measurable set of Gaussian mass \(\delta\), integrating
the increasing polynomial \(24+24t+6t^2\), \(t=|y|^2/2\),
gives at most its integral over
\(t\ge\log(1/\delta)\). This yields the joint bound
\(\delta[6\log^2(1/\delta)+36\log(1/\delta)+60]\),
again zero at \(\delta=0\).

In particular the purely analytic entry cap is
\[
 \begin{split}
 \mathcal A_b \le{}&
 (3+410L^2)(\beta+\delta)+410e^{-L}(2L^2+6L+6) \\
 &+500\beta\log^2((2/3)/\beta)
   +\delta[6\log^2(1/\delta)+36\log(1/\delta)+60].
                                                               \tag{PA10}
 \end{split}
\]
Take \(L=35\). Both logarithmic expressions with their mass
prefactors are increasing up to \(2.4\cdot10^{-14}\), as seen
by differentiation. At that endpoint use
\(\log((2/3)/(2.4\cdot10^{-14}))<31\),
\(\log(1/(2.4\cdot10^{-14}))<32\) and \(e^{-35}<6.4\cdot10^{-16}\).
These inequalities follow from \(e>2.718\).
The resulting upper bound is \(2.44621744\cdot10^{-8}\).
It is below the simplex entry cutoff \(2.5\cdot10^{-8}\)
of (DC7), proving (PA8).
[Zero-mixed-orbit predecessor (OE6)](THREE_CELL_CYCLIC_ORBIT_EXCHANGES.md#oe4-entry-without-a-bound-on-the-opposite-orientation)

The scope of (PA8) includes positive mixed-orbit mass but even its
linear support penalty still limits the usable range of \(\delta\).
The comparison does not imply the needed cap when the invariant
score or mixed-orbit mass is appreciable. The conditions of (PA7)
exclude a larger pure-chirality coexistence region and also leave
these mixed regimes open.
