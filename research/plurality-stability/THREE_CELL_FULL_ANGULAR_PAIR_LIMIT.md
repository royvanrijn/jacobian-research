# The exact full-angular pair limit and the need for shared radii

There are exactly balanced radial widths for which optimizing
the full angular kernel separately over every two-circle pair gives
a value above the simplex for all sufficiently high correlations.
This failure persists with the exact two-circle optimum and
all angular frequencies. It is caused by small label components
that can be placed differently for each partner radius.

## The full angular optimum at the noise scale

Let \(\sigma(d\theta)=d\theta/(2\pi)\), and let
\(k_\kappa(\theta)=e^{\kappa\cos\theta}/I_0(\kappa)\).
For widths \(p,q\in\Delta_3\) define \(U_\kappa(p,q)\)
as the supremum of
\(\sum_i\langle 1_{F_i},k_\kappa*1_{G_i}\rangle_\sigma\)
over ordinary circular partitions \(F,G\) with these widths.
Fix \(p\) in the interior, let \(\epsilon=\kappa^{-1/2}\)
and suppose \(q=p+\epsilon h_\epsilon/(2\pi)\) with
\(h_\epsilon\to h\in H=\mathbf1^\perp\).
Write \(g(s)=\mathbb E|s+Z|\) for \(Z\sim N(0,1)\).
For an edge \(ij\) with third label \(k\) put
\[
 L_{ij}(u)=\frac{g(u_i)+g(u_j)+|u_k|}{2}\qquad(u\in H).
\]
For a multiset \(E\) of label pairs define
\[
 Q_E(h)=
 \min_{\substack{v,u_e\in H\\v+\sum_{e\in E}u_e=-h}}
 \left\{\frac{\|v\|_1}{2}+\sum_{e\in E}L_e(u_e)\right\}.
\]
The entire two-circle problem has the exact limit
\[
 \lim_{\epsilon\downarrow0}\frac{2\pi}{\epsilon}
                      [1-U_{\epsilon^{-2}}(p,q)]
       = Q_{\{12,23,31\}}(h).                                 \tag{AK1}
\]
The formula charges both finite-interface motion and thin third-label
strips, with \(v\) allowing transfers in arc interiors. The interior
condition on \(p\) keeps the macroscopic arcs separated.

### Compactness and the lower bound

Let \(f_i,g_i\) be the indicators of a candidate pair, and let
\(\epsilon Z_\epsilon\in[-\pi,\pi]\) have law
\(k_{\epsilon^{-2}}\,d\sigma\). In angular Lebesgue measure the scaled
disagreement is
\[
 \frac{1}{2\epsilon}\sum_i\int \left\|f_i-
             g_i(\,\cdot+\epsilon z)\right\|_{L^1(d\theta)}
                  \,d\mathbb P_{Z_\epsilon}(z).
\]
The density of \(Z_\epsilon\) tends pointwise to the standard
normal density, is bounded below on \([-1,1]\) for small
\(\epsilon\), and is bounded above by \(C e^{-c z^2}\).
These assertions follow by changing variables in its normalizing
integral, using \(1-\cos t\ge 2t^2/\pi^2\) on \([-\pi,\pi]\)
and Taylor expansion at zero.

Take a sequence with bounded scaled disagreement.
A smooth localized angular mollifier of width \(\epsilon\)
applied to \(g_i\) is \(O(\epsilon)\) in \(L^1\) from \(f_i\).
Its derivative is bounded in \(L^1\) by using the zero integral
of the derivative of the mollifier to subtract \(f_i(\theta)\)
inside the integral. The lower density bound on \([-1,1]\)
gives both estimates. The same holds with the slices exchanged.
If \(J_\epsilon\) denotes the mollifier and
\(v_i=J_\epsilon*f_i\), then
\[
 \|g_i-J_\epsilon*g_i\|_1
 \le 2\|g_i-v_i\|_1+\|v_i-J_\epsilon*v_i\|_1=O(\epsilon).
\]
Thus \(\|f_i-g_i\|_1=O(\epsilon)\) and both slices converge
along a subsequence in \(L^1\) to one ordinary circle partition
\(a_i\) with finite perimeter. Each of its three masses is positive.
It has a finite cyclic word, whose set of interfaces with
multiplicities we denote by \(E\).

The signed measures \((f_i-g_i)d\theta/\epsilon\) have a weakly
convergent subsequence with limit \(\mu_i\), where
\(\mu_i(S^1)=-h_i\) and \(\sum_i\mu_i=0\).
For each fixed \(z\), the measures
\((f_i-g_i(\cdot+\epsilon z))d\theta/\epsilon\) tend in
distributions to \(\mu_i-zDa_i\). This follows by shifting
a smooth test function and using \(L^1\) convergence of \(g_i\).
Fatou and lower semicontinuity of total variation give a
scaled liminf at least
\(\tfrac12\sum_i\mathbb E\|\mu_i-ZDa_i\|_{\mathrm{TV}}\).
At an interface \(ij\), \(Da_i\) and \(Da_j\) have opposite unit
atoms and the third derivative has no atom. The cost there is
\(L_{ij}\) evaluated at the vector of the three \(\mu_i\) atoms.
Off the interfaces, total variation is at least the absolute
mass in each label. This gives the lower bound \(Q_E(h)\).
A pair obtained by perturbing three consecutive arcs has
bounded scaled disagreement, so this compactness argument
applies along sequences testing the optimum.

### Recovery, and reduction to three interfaces

For any fixed connected cyclic word realizing each label, choose
positive lengths for its arcs that sum to \(2\pi p_i\) in label \(i\).
Realize \(u_e\) at an interface with \(i\) on the left and \(j\) on
the right. In a coordinate centered at that interface and scaled
by \(\epsilon\), let label \(i\) end at \(0\) in the second slice
and at \(u_{e,i}\) in the first. Insert the third label \(k\) into a
gap of length \((u_{e,k})_+\) in the first slice and
\((-u_{e,k})_+\) in the second, just after the end of label \(i\).
Let \(j\) start after the gap. This gives the signed mass differences
\(u_e\). After a shift of the second slice by \(\epsilon z\), the
\(i,j\) discrepancies are halfline discrepancies, whose integrated
lengths have expectations \(g(u_{e,i})\) and \(g(u_{e,j})\).
The third label appears in the gap in only one slice, so its
disagreement length is \(|u_{e,k}|\) for each fixed \(z\).
The total cost per interface, with the factor \(1/2\), is \(L_e\).

Realize \(v\) by relabelling one-sided strips in the first slice
inside pure-phase arc interiors. The total modified angular length
is \(\epsilon\|v\|_1/2\), and the second slice remains the donor label
there for each fixed rescaled shift. The two slices so obtained
have mass difference exactly \(-\epsilon h\) in angular length
units. A common shift of each local interface pattern by
\(\epsilon c_e\) changes the two slices' width vectors by the
same divergences. The connected transition graph lets these shifts
restore the exact first width vector and hence the desired second
width vector. These common shifts do not change the limiting local
costs. Correct \(h\) to \(h_\epsilon\) by finite interior strips
in the second slice, of total angular length \(o(\epsilon)\).
Every label still has a pure interval of positive length. The constructed pair has finitely many
endpoints, bounded in number, and its scaled disagreement at shift
\(z\) is bounded by \(C(1+|z|)\). The Gaussian tail bound above
therefore justifies integration of the local limits.
This recovers \(Q_E(h)\) for any such word.

The edge multiplicities of any connected three-label cyclic word
have the same parity, because each label has even incidence
degree. All odd multiplicities contain the single triangle.
All even multiplicities contain a doubled two-edge path.
Deleting extra edges can only decrease \(Q_E\), by transferring
their vectors into \(v\) and using \(L_e(u)\ge\|u\|_1/2\).
Consequently only the triangle and the three doubled paths
are needed at this step. Each is realized by a cyclic word.

To compare these four costs, use prices \(\lambda\in\mathbb R^3\)
with \(\operatorname{osc}\lambda\le1\), the polar constraint
from \(\|\cdot\|_1/2\) on \(H\).
Put \(\psi(s)=\phi(\Phi^{-1}((1+s)/2))\) for \(-1<s<1\), extended
by zero at the endpoints. The convex conjugate of \(g\) on
\([-1,1]\) is \(-2\psi\), by \(g'(u)=2\Phi(u)-1\).
Thus the negative conjugate of \(L_{ij}\) on \(H\) is
\[
 B_{ij}(\lambda)=
 \max_{\,2\max\lambda-1\le t\le2\min\lambda+1}
 \bigl(\psi(2\lambda_i-t)+\psi(2\lambda_j-t)\bigr).
\]
Here \(t\) is the multiplier for the centered constraint.
All primal summands are finite continuous convex functions on
\(H\), so finite-dimensional convex duality gives
\(Q_E(h)=\sup_{\operatorname{osc}\lambda\le1}
 [-\lambda\cdot h+\sum_{e\in E} B_e(\lambda)]\).
Evaluating the two terms \(B_{ij},B_{ik}\) at a maximizer for
\(B_{jk}\) shows \(B_{ij}+B_{ik}\ge B_{jk}\), since \(\psi\ge0\).
The doubled path centered at \(i\) therefore has cost at least
the triangle cost. This proves (AK1).

## Consecutive arcs lose at positive widths

Take \(h=(2H,-H,-H)\) with \(H>0\). Restricting both slices
to consecutive arcs gives the exact leading coefficient
\(2g(H)+g(0)\). Indeed a competitive pair has zero-shift
label distance \(O(\epsilon)\) from the compactness estimate
above. Any common limit consists of consecutive arcs of the
fixed positive widths. The pair must have the same order near
the limit, and its three endpoints are uniquely matched.
Their displacements are \(O(\epsilon)\), since the zero-shift
mismatch is the sum of their small absolute displacements.
The possible scaled displacements, up to a common shift,
are \(-H,0,H\). Their limiting cost is \(\sum_j g(d_j)\)
by the halfline calculation. The minimizing common shift is
zero by evenness and convexity, and this shift is attainable.

For the unrestricted pair, assign signed vectors
\((-(H-u),H-u,0)\), \((-(H-u),0,H-u)\),
and \((-2u,u,u)\) to the edges \(12,13,23\), respectively.
They sum to \(-h\). This makes
\[
 Q_{\{12,23,31\}}(h)\le 2g(H-u)+g(u)+u
 \qquad (u\ge0).                                           \tag{AK2}
\]
The derivative at \(u=0\) of the right side is \(1-2g'(H)\),
strictly negative for \(H>\Phi^{-1}(3/4)\). A thin copy of
label 1 on the opposite interface thus strictly improves on
every consecutive pair for sufficiently large \(\kappa\).
All three masses stay positive and the differences tend to zero.
[Consecutive pair theorem for bounded angular parameters](THREE_CELL_JOINT_ANGULAR_ENVELOPE.md#exact-pair-envelope-near-balanced-masses)

## The exact independent-pair envelope can exceed the simplex

Use Gaussian radii \(r=|X|\), \(s=|Y|\), and let
\[
 {\cal U}_\rho(p)=\mathbb E\,U_{\rho r s/(1-\rho^2)}(p(r),p(s)).
\]
This is the actual full-kernel upper bound obtained by optimizing
each pair of radii separately. The value in its integrand is
measurable, for example by continuity in the kernel and widths:
a finite change of the widths is implementable by angular
transfers with total mass controlled by that change. For the
profile below \({\cal U}_\rho(p)>S_\rho(T)\) for every \(\rho\)
sufficiently close to one.

Set \(a=\sqrt3/2\). Choose a large \(M\ge2\) and then a small \(R>0\)
with \(2MR<1\). Begin with \(x=0\) on \(r\le R\) and
\[
 x(r)=\frac13-\frac1\pi\arcsin(aR/r)\qquad (R<r\le MR).
\]
Interpolate linearly to \(1/3\) on \([MR,2MR]\) and take the
constant \(1/3\) beyond. Repair the mass of label 1 by adding
\(\alpha\max(0,\min(r-1,2-r))\) just as in (FM1).
Here \(0\le\alpha\le43 M^2R^2\), by integrating the deficit
against \(r\,dr\) and bounding the repair integral below by
\(1/64\). Taking \(R\) small ensures \(x\le1/2\).
The profile \(p=(x,(1-x)/2,(1-x)/2)\) is exactly balanced.
Use the fixed consecutive realization \(A\) with label 1
centered at zero and the other labels meeting at angle \(\pi\).

On the translated portion the two moving boundary slopes have
absolute value \(\pi r|x'|=a/\sqrt{(r/R)^2-a^2}\) in the scaled
angular velocities. They cost, in unweighted excess length
outside the core, at most
\[
 2R\int_1^\infty \left(\frac{y}{\sqrt{y^2-a^2}}-1\right)\,dy=R .
\]
This balances the leading saving of length \(R\) where label
1 is absent. On the interpolation interval
\(\pi r|x'|\le 2\arcsin(a/M)\le4a/M\).
On the repair interval \(\pi r|x'|\le2\pi\alpha\).
Using \(\sqrt{1+z^2}-1\le z^2/2\) and the radial Gaussian weight
gives
\[
 2\pi\bigl(P_\gamma(A)-P_\gamma(T)\bigr)
   \le 16a^2R/M+R^3/6+4\pi^2\alpha^2.                       \tag{AK3}
\]

Now condition on \(r>0\) and write
\(s_\rho=|(\rho r,0)+\sqrt{d}\,z|\) with
\(d=1-\rho^2\), \(z\sim N(0,I_2)\).
For fixed \(r\in(R,2R)\) and \(z_1\in[3,4]\),
\((s_\rho-r)/\sqrt d\to z_1\) and the angular noise length
\(\epsilon=\sqrt{d/(\rho r s_\rho)}\) satisfies
\(\epsilon/\sqrt d\to1/r\).
The width differences have the scaled limit in (AK1) with
\(H=\pi r x'(r)z_1\). Throughout this event \(H\) lies in a fixed
compact interval above \(\Phi^{-1}(3/4)\), independently of
\(R,M\). Equation (AK2) provides a uniform positive improvement
\(\delta_0\) in the scaled angular loss there by choosing one
sufficiently small \(u>0\). The consecutive realization has
limiting loss \(2g(H)+g(0)\), since its two moving endpoints
have opposite displacements, and its third endpoint is fixed.

The gain of the optimized pair over the angular value of \(A\)
is nonnegative at every \(r,s\). Fatou applied on this event
therefore yields
\[
 \liminf_{\rho\uparrow1}
 \frac{{\cal U}_\rho(p)-S_\rho(A)}{\sqrt d}
 \ge \int_R^{2R} r e^{-r^2/2}\frac{\delta_0}{2\pi r}\,dr
             \,\mathbb P(3\le Z\le4)
 \ge c_0 R
\]
for a constant \(c_0>0\) independent of \(M,R\) when \(R\le1/2\).
By the fixed-partition OU perimeter formula
\((S_\rho(T)-S_\rho(A))/\sqrt d\to
\sqrt{2/\pi}\,(P_\gamma(A)-P_\gamma(T))\).
Choose \(M\) large so the first term in (AK3) contributes
less than \(c_0 R/4\) after scaling, then \(R\) small so
the remaining terms do the same. This proves
\(\liminf({\cal U}_\rho(p)-S_\rho(T))/\sqrt d\ge c_0R/2>0\).

The same balanced profile has \(\pi r|x'|\le\sqrt{105}/4\)
by the main-slope bound \(\sqrt3\), the interpolation bound and
the small repair. Its consecutive realization is the exact
perimeter minimizer among shared realizations by (PF2).
Its perimeter strictly exceeds the simplex's by Gaussian
multi-bubble uniqueness, since the profile is balanced and
one label is absent on a disk of positive measure.
Consequently (PF3) gives strict stability loss of order
\(\sqrt{1-\rho}\) for the best shared realization of these
same widths. [Exact constrained perimeter and stability, PF2–PF3](THREE_CELL_POLAR_PERIMETER_FLOW.md#when-consecutive-arcs-attain-the-bound)
· [Milman and Neeman, Theorems 1.1–1.2](https://arxiv.org/html/1805.10961v3)

Thus even an exact full-angular solution for each radius pair
separately is insufficient as a global upper comparison through
the near-one range. The counterexample concerns the paired
relaxation; its thin extra components depend on the partner
radius. [Balanced mass repair for a radial profile](THREE_CELL_HIGH_RATE_ANGULAR_MODE_OBSTRUCTION.md#a-balanced-profile-with-a-perimeter-advantage-for-independent-arcs)
· [Fixed-competitor OU perimeter limit](GAUSSIAN_FIXED_PARTITION_CONTACT_BOUNDS.md#each-fixed-shape-has-finitely-many-positive-contacts)
