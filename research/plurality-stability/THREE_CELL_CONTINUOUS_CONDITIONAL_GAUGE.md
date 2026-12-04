# Continuous conditional centroid cuts from pair masses

Conditioning the centroid gauge gives a finite linear test
for arbitrary intra-panel assignments. In the 24-panel
example, one such row excludes the entire coordinate box
of radius \(1/100\) around the bad conditioned row of the
saved witness. Arbitrary assignments inside every panel
and the Gaussian centroid tail outside \(B_{12}\) are
allowed in this exclusion.

## Conditional occupation measures

Fix a reference simplex \(T\), and use
\(G_A=B_A B_T^{\mathsf T}\), where the \(i\)-th column
of \(B_A\) is \(\int x1_{A_i}\,d\gamma_2(x)\).
Consider any randomization over actual ordinary aligned
balanced assignments, so \(G_A\succeq0\) in each
sample. A deterministic candidate is included.
Use a partition of \(B_{12}\) into panels \(D\) of
Gaussian mass \(p_D\) and define
\[
 q_{Dj}(A)=\frac{\gamma_2(D\cap A_j)}{p_D}, \qquad
 s=\mathbb E w,\qquad
 U_{Dj}=\mathbb E[w q_{Dj}(A)] ,
\]
where \(w\) is a nonnegative conditioning variable.
For the pair-moment lift take \(w=q_{Ci_0}(A)\);
then \(s\) and the \(U_{Dj}\) are the two usual
kinds of assignment moments already retained.
The label assignment may vary arbitrarily inside a panel.

For \(y\in D\), put \(u_j(y)=\mathbb E[w1_{A_j}(y)]\).
Then
\[
  u_j\ge0,\quad\sum_j u_j=s,\quad
  \int_D u_j\,d\gamma_2=p_D U_{Dj}.
\]
Thus for \(s>0\) the conditional assignment \(u/s\) is
an ordinary or fractional assignment within each source
panel of known panel masses \(p_D U_{Dj}/s\).
The case \(s=0\) has all the same rows equal to zero.

For a fixed direction \(v\in\mathbb R^2\), write
\(a_j=v\cdot b_j^T\), \(X(y)=v\cdot y\), and
\(\mu_D=\mathbb E_D X\), \(V_D=\operatorname{Var}_D X\).
Cauchy–Schwarz and Jensen for the three labels give
\[
 \int_D X\sum_j a_j u_j\,d\gamma_2
 \le p_D\left[
     \mu_D\sum_j a_j U_{Dj}
    +\sqrt{V_D}\sqrt{s\sum_j a_j^2 U_{Dj}
                           -(\sum_j a_j U_{Dj})^2}\right].
 \tag{CG1}
\]
Indeed the variance of the conditional assigned score
\(\sum_j a_j u_j(y)/s\) under normalized \(\gamma_2|_D\)
is at most the variance of the three \(a_j\) with
probabilities \(U_{Dj}/s\).
Multiplying the covariance bound by \(sp_D\)
gives the displayed formula.

For arbitrary choices \(b_D\in\mathbb R\) and
\(\tau_D>0\), enlarge the variance by measuring
from \(b_D\), then use
\(2\sqrt{s u}\le\tau_D s+u/\tau_D\).
This gives a single affine upper bound
\[
 \mathcal L(s,U)=
 \sum_D p_D\left[
 \mu_D\sum_j a_j U_{Dj}
  +\frac{\sqrt{V_D}}2
    \left(\tau_Ds+\frac{\sum_j(a_j-b_D)^2 U_{Dj}}{\tau_D}\right)
              \right]
       +s\,\|v\|^2 m_T(12+1/12)e^{-72}.
 \tag{CG2}
\]
Here \(m_T=\max_j\|b_j^T\|\).
The last term bounds the exterior contribution to
\(\mathbb E[w v^{\mathsf T}G_A v]\), using
\(\int_{|y|>12}|y|\,d\gamma_2\le(12+1/12)e^{-72}\).
Consequently **every continuous candidate lift has
\(\mathcal L(s,U)\ge0\)**. This test remains valid
when the input is a finite moment box. A negative
uniform upper bound on the box excludes it.
Alternatively keep (CG1) as one rotated cone per
source panel, with no additional assignment moments.

## Exact directional support with conditional intervals

An exact replacement for (CG1) is also available.
Order \(a_1\le a_2\le a_3\) and put
\(H_D(s,m)=\inf_z[s\int_D(X-z)_+\,d\gamma_2+z m]\)
for \(0\le m\le sp_D\). This is the support of
\(\int_D X h\) among \(0\le h\le s\) of mass \(m\),
by choosing a top interval of \(X\) and splitting a
possible tie on its boundary. Two such top intervals
are nested, so the exact maximum on panel \(D\) is
\[
 s a_1\int_D X\,d\gamma_2+
   (a_2-a_1)H_D(s,p_D(U_{D2}+U_{D3}))+
   (a_3-a_2)H_D(s,p_DU_{D3}).
 \tag{CG3}
\]
This follows by splitting the score into its lowest
label and the two upper groups. The maximum is
simultaneously attained by the nested intervals.
Keeping any two thresholds produces another valid
affine cut. It requires only integrals of positive
parts of one linear coordinate on a panel.

For a polar panel the integrals in (CG2) are closed
forms. The radial second moment uses
\((R^2+2)e^{-R^2/2}\), the radial first moment uses
\(R e^{-R^2/2}+\sqrt{\pi/2}\operatorname{erfc}(R/\sqrt2)\),
and the angular moments of \(v\cdot e_\theta\) and
its square are elementary trigonometric integrals.
For (CG3), on a fixed angular ray integrate the
radial half-interval selected by \(R(v\cdot e_\theta)>z\).
The hinge is nondecreasing in \(v\cdot e_\theta\).
Directed upper angular subdivision therefore
reduces the hinge to the same radial primitives.

## Directed witness and scope

Take the saved 24-panel example at \(r=.90\), and
condition on label 1 in panel 11, numbered from zero.
Fix the rational direction \(v=(-.9955,.0948)\).
The recorded affine tangents in the checker give
\[
 \mathcal L(s,U)<-.01293872592535,\qquad
 |\operatorname{coef}_s|+\sum_{Dj}
            |\operatorname{coef}_{Dj}|<.94955584387 .
\]
Thus allowing independent coordinate variations of
size \(1/100\) in \(s\) and all the pair masses
of this conditioned row still leaves an upper bound
below \(-.00344316\). The source panels are clipped
to \(B_{12}\), the true panel moments are recomputed
in Arb, and the explicit exterior error is included.
The floating-point stored ordinates only specify the
center of this box. The inequality and its exclusion
are directed and apply to all actual continuous
assignments satisfying the box constraints throughout
the rate band. The numerical ordinates specify a box whether or not its center
is a feasible pair law.

Numerically, ordering the true conditional projection
intervals in (CG3) gives an upper bound about
\(-.0155457\) at the center. The simpler variance
bound is enough to exclude a much larger neighborhood
than just one floating-point point. The remaining core proof needs a cover of the other mass boxes and
a directed weighted energy comparison after continuous transport.

## Matched six-cut pilot

Six fixed affine rows selected from the violated dihedral orbits
pass directed coefficient checks. For each row the checker
recomputes (CG2) in Arb and verifies that the rational
coefficients rounded upwards at denominator \(10^{12}\) enclose
the exact coefficients. Since the variables \(s,U_{Dj}\) are
nonnegative, their resulting rows remain necessary.
On the 24-panel numerical model at \(r=.90\), adding this bank
changes the returned adverse value from \(+.00511375\) to
\(-6.28119\cdot10^{-6}\) with the same integrated and probe
winner rows. The model still uses panel-constant stability and
winner approximations. The exact continuous content is the
validity of the affine rows and their directed box exclusion.
Use a Python environment with CVXPY 1.6.5 and Clarabel 0.11.1
for the numerical command.

[Six directed rows](three_cell_continuous_conditional_bank.json) ·
[Bank checker](check_three_cell_continuous_conditional_bank.py) ·
[Numerical pilot receipt](three_cell_continuous_conditional_bank_pilot.json)

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_continuous_conditional_bank.py
OPENBLAS_NUM_THREADS=1 python -Bu research/plurality-stability/three_cell_b12_panel_symmetric_lift.py --d3 --sectors 12 --mismatch .0004 --models 2:both:0 --continuous-bank research/plurality-stability/three_cell_continuous_conditional_bank.json
~~~

[Saved 24-panel experiment](THREE_CELL_B12_PANEL_LIFT_EXPERIMENT.md) · [Arb witness replay](check_three_cell_continuous_conditional_gauge.py)

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_continuous_conditional_gauge.py
~~~

## Separate objective bounds can fail on the same mass table

On the two-annulus, twelve-sector polar grid there is one
exact mass table at distance \(D=1/2000\) from the simplex
orbit for which separate exact lower score-loss and upper
interaction envelopes have an adverse sign. Both realizations are ordinary balanced centroid-aligned candidates, with exact deterministic pair data.
The obstruction concerns separate optimization of the two
objective terms before imposing stationarity. The construction imposes ordinary balance and exact alignment.

### Two realizations of one panel assignment table

Use tangent coordinate \(z>0\) along an outgoing simplex
ray, and write \(t\) for the inward coordinate of one
incident reference label. Reflection in this line swaps its
two incident labels. Take a set \(E\) on the positive side
in the first \(30^\circ\) polar sector adjacent to that line
and in the outer equal-mass annulus. Exchange its label
with that of its reflection, leaving the rest of the
simplex unchanged. For \(m=\gamma_2(E)=D/2=1/4000\)
these exchanges give the same Gaussian mass in every panel
for every choice of \(E\). Their exact deterministic
mass-pair tables agree as well, since these are the
products of their respective panel masses.

Balance is automatic. The centroid gauge changes from
\(\lambda I\), \(\lambda=9/(16\pi)\), by the symmetric
rank-one term
\[
  -2 C\left(\int_E t\,d\gamma_2\right)nn^{\mathsf T},
 \qquad C=|b_i^T-b_j^T| ,
\]
where \(n\) is the inward unit normal and \(b_i^T,b_j^T\)
are the reference centroids. For the sets used below
the radius is less than \(3.4\), so the gauge remains
positive definite. It follows that both realizations
satisfy all conditional gauge inequalities.

Their nearest labeled centered simplex is \(T\).
For any competitor at reference mismatch at least \(2D\),
this follows by the triangle inequality. A reflection
has reference mismatch at least \(1/3\), since the
three center displacements after reflection are equally
spaced on the circle and at least one absolute displacement
is at least \(2\pi/3\). A rotation at reference mismatch
less than \(2D\) shifts each of the three reference rays
by an angle of magnitude less than \(4\pi D/3\).
Its three disjoint thin angular changes are each of
Gaussian mass \(|\theta|/(2\pi)\). The changes adjacent
to the other two rays only add mismatch, since \(A=T\)
there. Near the modified ray they can improve mismatch
by at most \(|\theta|/(2\pi)\). Thus no such rotation
decreases the mismatch from \(D\). The same reasoning
allows all label permutations by identifying the
labeled simplex with an orthogonal image of \(T\).

### Low-loss and high-interaction realizations

In the first realization set
\[
 E_{\rm thin}=\{6/5\le z\le13/5,\quad 0<t\le\epsilon\},
\]
where \(\epsilon\) is chosen for mass \(m\). The entire
set lies in the prescribed sector and outer annulus.
The directed Gaussian mass check gives \(\epsilon<.0057\).
The reference pair score vanishes on the line and
its normal Lipschitz constant is at most
\(k_r=r\sqrt{2/\pi}/\sqrt{1-r^2}\). The conditional
Gaussian mean depth in the interval \([0,\epsilon]\)
is at most \(\epsilon/2\), since its density is
decreasing there. The exact weighted core score cost
in (IC4) is therefore at most
\[
                   1.9988 k_r \epsilon D/2 < 5\cdot10^{-6}
               \qquad(.90\le r\le.91).
\]
Here \(\chi=1\) and \(\eta=0\) on the entire modified set.

For the other realization use the polar rectangle
\[
 E_{\rm deep}=\{3\le R\le R_+,\quad \pi/10\le\theta\le\pi/6\},
 \qquad e^{-R_+^2/2}=e^{-9/2}-30m .
\]
The angular width is \(2\pi/30\), so the mass is exactly
\(m\). The right endpoint \(R_+\) is approximately
\(3.35390\). Put \(t_0=3\sin(\pi/10)\). For \(x,y\in
E_{\rm deep}\) and \(d=1-r^2\), completing the square
in the relative Mehler density gives
\[
 M_r(x,y)\ge
 \frac1{.19}
 \exp\left[\frac92-\frac{.91^2}{2(1-.91^2)}
             \left(\left(\frac{R_+}{.90}-3\right)^2+
                         \frac{R_+^2}{.90}(\pi/15)^2\right)\right]
       =:K_{\rm min}.
\]
Indeed \(|y-x/r|^2=(|y|-|x|/r)^2+
 (2|x||y|/r)(1-\cos(\theta_y-\theta_x))\);
use the maximal radial difference \(R_+/.90-3\) and
the upper angular bound \(1-\cos u\le u^2/2\).
If \(Ry\) is the reflection of \(y\) across the reference
ray, then the ratio of Mehler densities is
\[
 \frac{M_r(x,Ry)}{M_r(x,y)}
     =\exp[-2r\,t_x t_y/(1-r^2)]
     \le e^{-2(.90)t_0^2/.19}.
\]
The signed label transfer has values \(e_j-e_i\) on
\(E_{\rm deep}\) and the opposite value on its reflection;
their squared norm is two. Thus, with \(\chi=1\) on the
modified set, its exact transfer interaction satisfies
\[
 Q_r(\chi f)\ge
        4m^2 K_{\rm min}(1-e^{-2(.90)t_0^2/.19})
                 >8\cdot10^{-6}.
\]
The same directed comparisons apply throughout
\([.90,.91]\).

### Implication for joint moments

Any sound lower envelope of the weighted score loss
based only on this mass table is at most the loss of
the thin realization. Any sound upper envelope of the
interaction based only on the same table is at least
the interaction of the deep realization. Subtracting
the two bounds therefore yields an adverse sign by
more than \(3.8\cdot10^{-6}\), even though this mass
table is ordinary, balanced, and exactly aligned.
The configurations have very different local centroid
data. For example their changed-label normal moments
per unit transferred mass are at most \(.0057\) and
at least \(.92\), respectively.
Retaining even the relevant first normal moment
distinguishes these two realizations. This motivates
joint envelopes or additional local geometry rather
than improving independent mass-only objective
bounds. The example leaves open whether the common winner inequalities exclude this table.

[Directed obstruction constants](check_three_cell_conditional_mass_objective_obstruction.py)
