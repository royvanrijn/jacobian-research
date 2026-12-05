# Signed weak stress transfer to a displaced balanced model

Let \(h=\sqrt{1-r^2}\), \(a=(1+r)/2\), \(b=2/(1+r)\), and
\[
  x_\pm=m\pm hu/2,\qquad
  d\pi_r=\phi_{aI_2}(m)\phi_{bI_2}(u)\,dm\,du.
\]
For an ordinary partition \(A\), use one-hot labels \(F^A\),
write \(C_A=1_{\{F^A(x_-)\ne F^A(x_+)\}}\), and set
\(d\mu_r^A=h^{-1}C_A\,d\pi_r\).
For a smooth compact Gaussian-preserving field \(V\), let
\(H=H_{r,V}\) be the signed density derivative of (DJ5).
Assume \(DV(0)=0\), as for the fixed displacement field \(V_0\)
in [the balanced displacement test](THREE_CELL_BALANCED_DISPLACEMENT_ENTRY_OBSTRUCTION.md).
Indeed the prescribed stream function at zero is linear up to a
third-order error, by evenness of the Gaussian density at the origin.
The resulting velocity is constant up to a second-order error.

Let \(B\) be a smooth model obtained by a uniformly small
\(C^3\) diffeomorphism of the regular tripod, agreeing with the
identity outside a fixed disk. Its apex is \(p\). The estimates
below are uniform over a fixed family of such models with
bounded derivatives and inverse derivatives. They do not require
regularity of \(A\), angular graph representations of \(A\),
or overlap of the two partitions' noise-scale boundary strips.
Put \(e=F^A-F^B\), and fix a sufficiently small absolute
\(\alpha>0\). Define the label disagreement integrals
\[
        M_0=\int e^{-\alpha|x|^2}|e(x)|_1\,dx,\qquad
        M_1=\int \frac{e^{-\alpha|x|^2}|e(x)|_1}{h+|x-p|}\,dx .
\]

There is a pointwise directional calibration \(\ell=\ell_B(m,u)\)
with \(\max_i\ell_i-\min_i\ell_i\le1\). For any pair weight \(\psi\)
write
\[
 \begin{split}
 \Delta F^A&=F^A(x_+)-F^A(x_-),\\
 {\cal R}_\psi(A)&=h^{-1}\int
      \psi\big(C_A-\ell\cdot\Delta F^A\big)\,d\pi_r,\\
 L_\psi(A)&=h^{-1}\int \psi\,\ell\cdot\Delta F^A\,d\pi_r .
 \end{split}
\]
The integrand of \({\cal R}_\psi\) before multiplication
by \(\psi\) is nonnegative. The signed transfer identity is
\[
 \left|\int H\,d(\mu_r^A-\mu_r^B)
        -({\cal R}_H(A)-{\cal R}_H(B))\right|
                       \le C(M_0+|p|M_1).                 \tag{ST1}
\]
This form retains the relative signed residual and has no
additive error. In particular for the displacement model
\(B=A_\delta\) and an actual maximizer, (DJ5) gives
\[
 {\cal R}_H(A)-{\cal R}_H(B)
       \le -c_0\delta+C(M_0+\delta\sqrt{M_0})\quad(M_0\le1).
\]
Here \(M_1\le C\sqrt{M_0}\) by splitting at distance
\(\sqrt{M_0}\) from the apex and using \(|e|_1\le2\).
Thus if \(M_0=o(\delta)\), the signed residual of an
actual maximizer must decrease by a definite multiple of
the displacement. A direct lower bound on that signed
residual can use this condition without an error of order
\(h\).

For the balanced displacement model \(B=A_\delta\) from
(DJ1), (ST1) gives a joint consequence of the global
signed stress condition and the correlation slope at a
right contact. Suppose \(A\) is a global maximizer with
\(S_r(A)=S_r(T)\) and \(S'_r(A)\le S'_r(T)\). Then for all
sufficiently high \(r\) and sufficiently small \(\delta>0\),
\[
                         \delta\le C(h+M_0+M_1).            \tag{ST2}
\]
In particular a fit with \(M_0+M_1=o(\delta)\) pins its
displacement to order \(h\) along such a sequence. Under
competitiveness alone, \(S_r(A)\ge S_r(T)\), an actual
maximizer satisfies the weaker bound
\[
        \delta\le C\,s(1+\log_+(1/s)),\qquad
                          s=h+M_0+M_1 .                    \tag{ST3}
\]
These are conditional relative entry criteria. The stated
fit is still an obligation for arbitrary maximizers.

## Construction and model residual

For each interface \(e\) of \(B\) choose a smooth angular
cutoff \(\chi_e\), supported in a narrow cone about its
reference ray in the coordinates of the model diffeomorphism.
Choose the three supports disjoint and let the cutoff
equal one in a narrower cone around the ray. Then
\(|\nabla\chi_e(m)|\le C/|m-p|\).
Let \(n_e(m)\) be the unit normal into label \(j\) in a
fixed-width tube of the corresponding full smooth curve,
where \(i,j\) are the incident labels. Take it to be the
gradient of signed distance in that tube. Extend it to
a globally Lipschitz unit vector field, with fixed global
Lipschitz bound. This is possible uniformly because each
full curve is a small \(C^3\) perturbation of a line.
The normal coordinate parametrization is injective on
a fixed strip by the graph and small curvature bounds.
The normals there are close to the fixed line normal,
so a smooth interpolation followed by normalization
extends the field outside the strip.
On this collar set
\[
      \ell_i=-\chi_e\operatorname{sgn}(u\cdot n_e)/2,\qquad
      \ell_j= \chi_e\operatorname{sgn}(u\cdot n_e)/2,\qquad
      \ell_k=0
\]
for the third label \(k\). Sum the three collar definitions.
They have disjoint support, so the spread is at most one.
The value at the apex or on zero projections is immaterial.

For a fixed \(u\) with \(h|u|\) below a small constant,
all model mismatches are separated into two cases.
If \(|m-p|\le C h|u|\), allow the full residual. This
region has area \(O(h^2|u|^2)\).
Otherwise a model chord crossing an interface has
midpoint within the region where \(\chi_e=1\), only
one interface type can occur, and both endpoints and
the chord are in the fixed smooth tube. This follows
from the tubular coordinates and angular separation
of the three rays. If the sign used by \(\ell\)
disagrees with the transfer of the two labels, the
signed distance \(q_e\) at the endpoints has opposite
signs and
\[
  |u\cdot n_e(m)|\le C h^2|u|^3,\qquad
                 |q_e(m)|\le C h^2|u|^2 .
\]
For the first bound use the symmetric Taylor difference
of \(q_e(m\pm hu/2)\). The second follows by expanding the
two individual values about \(m\).
For fixed \(|u|\), the first condition restricts the
direction of \(u\) to a fraction \(O(h^2|u|^2)\) of the
circle, uniformly in \(m\). The second restricts the
midpoint to Gaussian-weighted area \(O(h^2|u|^2)\).
Thus these pairs cost \(O(h^3)\) after normalization,
even with a fixed polynomial weight. The omitted
\(h|u|\) tail is exponentially small.

In particular, for \(w(u)=1+|u|^2\),
\[
                 {\cal R}_1(B)+{\cal R}_w(B)\le C h.
\]
The exact log-density derivative for a
Gaussian-preserving \(V\) is
\[
 H(m,u)=\frac{r}{1+r}m\cdot(V(x_-)+V(x_+))
       -\frac{r(1+r)}2
          u\cdot\int_{-1/2}^{1/2} DV(m+t h u)u\,dt .
\]
Because \(DV(0)=0\), it satisfies
\(|H|\le C(|m|+h|u|)(1+|u|^2)\).
Weighting the apex area above by this bound yields
\[
                         {\cal R}_{|H|}(B)\le C(h|p|+h^2).
                                                               \tag{ST4}
\]

## Finite-difference integration of the label mismatch

Changing variables from \(m\) to each endpoint in
\(L_\psi(A)-L_\psi(B)\) gives the pairing of \(e(x)\) with
\[
 \frac1h\int \phi_{bI_2}(u)
     \left[\Psi(x-hu/2,u)\ell(x-hu/2,u)-
           \Psi(x+hu/2,u)\ell(x+hu/2,u)\right]du,\qquad
          \Psi(m,u)=\psi(m,u)\phi_{aI_2}(m).
\]
For \(\psi=1,w,H\), smooth differences of \(\Psi\) divided
by \(h\) are bounded after integration by a Gaussian
weight in \(x\). In detail the derivative of \(\Psi\)
in \(m\) is bounded by a fixed polynomial in \((|m|,|u|)\)
times its midpoint Gaussian. On the segment from
\(x-hu/2\) to \(x+hu/2\), the Gaussian is bounded by
\(C\exp(-c|x|^2+C_1h^2|u|^2)\), with \(C_1\) fixed.
For small \(h\) the last exponent is absorbed by the
\(u\) Gaussian. The same argument applies to midpoint
and sign coefficient bounds along this segment.

The cutoff differences satisfy
\[
  |\chi_e(x-hu/2)-\chi_e(x+hu/2)|
                    \le \frac{C h(1+|u|)}{h+|x-p|}.
\]
When \(|x-p|\ge 2h|u|\) use the gradient bound on the
segment; otherwise use the range of the cutoff.
For \(\psi=H\) the numerator weight \(|\Psi|\) contains
\( |m|+h|u|\le |x-p|+|p|+2h|u|\).
Thus only the \(|p|\) part of this cutoff charge
has an inverse radial factor.
Finally the two signs at the shifted points can
differ only when \(|u\cdot n_e(x)|\le C h |u|^2\),
by the global Lipschitz bound on the normal.
At fixed \(|u|\) this costs an angular fraction
\(O(\min(1,h|u|))\), which cancels the division by
\(h\) after integration. These estimates give
\[
 |L_\psi(A)-L_\psi(B)|\le
 \begin{cases}
    C(M_0+M_1),&\psi=1,w,\\
    C(M_0+|p|M_1),&\psi=H.
 \end{cases}                                                \tag{ST5}
\]
Together with \(\mu_r^A(\psi)=L_\psi(A)+{\cal R}_\psi(A)\),
this proves (ST1).

## How competitiveness pays for the residual

For \(B=A_\delta\), (DJ1) and competitiveness imply
\(\mu_r^A(1)\le\mu_r^B(1)\).
Therefore \({\cal R}_1(A)\le C(h+M_0+M_1)\) by (ST5)
and the model estimate.
For \(H\ne0\), at least one endpoint lies in a fixed
ball containing the support of \(V\), so
\(|H|\le C(1+|u|^2)\) there.
For a competitor at \(r\), the tail of
\({\cal R}_{|H|}(A)\) on \(|u|>U\) is at most
\(C e^{-cU^2}\) uniformly. To verify this, use
\(0\le C_A-\ell\cdot\Delta F^A\le 2C_A\) and compare
the pair density with \(r'=2r-1\), in the same \((m,u)\)
coordinates. The new displacement covariance is twice
the original one. The likelihood ratio is bounded by
\(C e^{-c|u|^2}\) on the support of \(H\), since there
\(|m|\le C+h|u|/2\) and the midpoint exponent error
is \(O(h^2|m|^2)\). Split the angle \(\arccos r'\) in two. Its half is at most
\(\arccos r\) since \(r'=2r-1\ge2r^2-1\). The rotation chain
and monotonicity of the noise cut give \(N_{r'}(A)\le2N_r(A)\).
Competitiveness gives \(N_r(A)\le C h\).
The remaining polynomial in \(u\) is absorbed by
part of the Gaussian exponent. Truncating at
\(U^2\) proportional to \(\log_+(1/{\cal R}_1(A))\)
and using \(|H|\le C(1+U^2)\) on the truncated range
gives
\[
 {\cal R}_{|H|}(A)\le
 C{\cal R}_1(A)\bigl(1+\log_+(1/{\cal R}_1(A))\bigr).
\]
The zero case holds by nonnegativity. Use (ST1), (ST4)
and (DJ5) to obtain (ST3) for an actual maximizer.

At a right contact, keep the correlation derivative
instead. Directly differentiating the physical joint
density \(J_r(x_-,x_+)\) gives
\[
  h^2\partial_r\log J_r
     =2r+\frac{1-r}{1+r}|m|^2-\frac{(1+r)^2}{4}|u|^2.
\]
Since \(N_r(A)=N_r(T)\) and \(N'_r(A)\ge N'_r(T)\),
\[
  \mu_r^A(w)\le
  \mu_r^T(w)+\frac{4(1-r)}{(1+r)^3}\mu_r^A(|m|^2).
\]
The omitted model midpoint term is nonnegative
before its minus sign. The last moment is
\(O(1+\log(1/h))\), because the normalized
disagreement has mass \(O(1)\), and its tail in
\(|m|^2\) is bounded by \(h^{-1}e^{-|m|^2/2}\).
Thus the error is \(O(h^2(1+\log(1/h)))=O(h)\).

For \(B=A_\delta\), one has
\(\mu_r^B(w)\ge\mu_r^T(w)\) at sufficiently high \(r\)
uniformly for sufficiently small \(\delta\).
Apply the \(C^2\) weighted version of (DJ3), obtained
by including \(w\) of the transformed normalized chord
in the smooth pullback. This polynomial and its first
two parameter derivatives obey the same type of Gaussian
domination. Its limit on an interface is
\(4\sqrt{2/\pi}\) times Gaussian perimeter, since
\(\mathbb E[(1+|Z|^2)|Z_1|]=4\sqrt{2/\pi}\)
for \(Z\sim\gamma_2\). The finite-rate first derivative
at the centered tripod is zero by reflection for the
rotationally invariant weighted pair kernel.
The positive perimeter Hessian (DJ2) and the uniform
\(C^2\) convergence now give the inequality.
Subtract \(L_w(A)\) and use (ST5) to conclude
\({\cal R}_w(A)\le C(h+M_0+M_1)\).
Since \(|H|\le C w\) on its support, this bound pays
the signed stress with no logarithmic multiplier.
Equations (DJ5), (ST1), and (ST4) prove (ST2).

## A limitation of pointwise directional calibration

The inverse-radius term for the unweighted flux is
not removable by demanding an exactly divergence-free,
homogeneous flux calibration that saturates all three rays.
Indeed write \(s=\sqrt{2/\pi}\), and suppose
\[
         X_i(\theta)=\mathbb E[Z\ell_i(\theta,Z)],\qquad
                                    Z\sim\gamma_2
\]
are smooth homogeneous degree-zero vector fields,
with \(\ell\) of spread at most one. For each of the
three cyclic pairs \(e=i\to j\) one has
\(|X_j-X_i|\le s\). If its difference field is
divergence-free, write
\(a_e(\theta)=s^{-1}(X_j-X_i)\cdot e_\theta(\theta)\).
Its radial coefficient is \(-a'_e\), so
\(a_e^2+(a'_e)^2\le1\).
Exact saturation at ray \(\theta_e\) gives
\(a_e(\theta_e)=1\). The arccosine of \(a_e\) is
1-Lipschitz (first apply the derivative bound to
\(\arccos((1-\varepsilon)a_e)\) and then take a
limit). Thus \(a_e(\theta)\ge\cos(\theta-\theta_e)\).
Both triples sum to zero. Consequently all these
inequalities are equalities, and every pair field
is the constant \(s e_\theta(\theta_e)\).
Equality in its Gaussian projection forces
\(\ell_j-\ell_i=\operatorname{sgn}(Z\cdot e_\theta(\theta_e))\)
almost surely, simultaneously for all three pairs.
The three signs cannot sum to zero almost surely.
This excludes this particular exact calibration,
without excluding other signed stress methods.

## Preserve the microscopic residual in the signed stress budget

Let \(B=A_\delta\) be the balanced model in (DJ1), with
apex \(p\), so \(|p|=\delta\). Let \(A\) be a global
maximizer with \(S_r(A)=S_r(T)\) and \(S'_r(A)\le S'_r(T)\).
Fix a sufficiently large constant \(K\) and set
\(R=h\sqrt{K\log(1/h)}\).
Write \(M_j^{\rm out}\) for the integral \(M_j\)
restricted to \(|x-p|>R\).
For \(r\) sufficiently high and \(\delta>0\) sufficiently small,
\[
       \boxed{\quad
       \delta\le C\bigl(M_0^{\rm out}+M_1^{\rm out}
                                  +h^2\log(1/h)\bigr).
                                                      \quad} \tag{ST6}
\]
The labels of \(A\) are arbitrary inside \(B_R(p)\).
A relative exterior fit \(M_0^{\rm out}+M_1^{\rm out}=o(\delta)\)
therefore pins the displacement to \(o(h)\).
The fit remains an obligation for arbitrary maximizers.

### The weighted Euclidean comparison

The rearrangement and scalar calibration of
[(J10)–(J13)](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement)
work for any positive, integrable, strictly radially decreasing
kernel of finite first moment. For each fixed tangential
offset, the even decreasing normal kernel gives the
convex centering function and the one-dimensional Riesz
comparison for the interval label. In (J10) replace
\(\Phi\) by the half-space marginal of the normalized
radial kernel. The signed level-set calibration is
unchanged because reflection gives the incident score
ties of every translated tripod. A finite-area defect
makes the signed differences integrable. In particular
the tripod minimizes compact changes for
\(K_b(u)=(3+|u|^2)\phi_{bI_2}(u)\), since \(2b\le3\).

Use \(w=3+|u|^2\) above. The (ST2) proof applies with
this weight, with limiting multiple \(6\sqrt{2/\pi}\)
of perimeter in the weighted (DJ3). In particular
\[
  \mu_r^A(w)-\mu_r^B(w)\le C h^2\log(1/h). \tag{ST7}
\]

### Localize the energy before subtracting the label flux

For \(s\) uniform on \([R,2R]\) let
\(\chi= \Pr_s\{\min(|x_--p|,|x_+-p|)\le s\}\).
Thus \(\chi\) is the linear cutoff in the minimum radius.
For each \(s\), use \(A\) inside \(B_s(p)\) and the entire
translated Euclidean tripod \(Y_p\) outside as a compact
competitor for \(Y_p\). Its localized weighted Euclidean
cut difference is nonnegative. The model \(B\) equals
\(Y_p\) in a fixed disk about \(p\), including \(B_{3R}(p)\).

Multiply the Euclidean difference by the constant
midpoint density \(\phi_{aI_2}(p)\) and restore the actual
midpoint density. Every changed pair has one endpoint
in \(B_{2R}(p)\). With the other endpoint at difference
\(hu\), the midpoint density error is at most
\(C[|p|(R+h|u|)+(R+h|u|)^2]\).
The area of the changed set is at most \(4\pi R^2\),
so integration and division by \(h\) cost
\[
                           E_{\rm flat}=C R^3(|p|+R)/h.
\]
No estimate of the fit inside the disk is used.

Restoring the exterior on a pair with one endpoint
inside \(B_s(p)\) can only charge the exterior mismatch.
Indeed for \(h|u|\le R/2\) both endpoints are within
\(3R\). For each pair the fraction of cut radii is at
most \(h|u|/R\); the outside endpoint has radius greater
than \(R\). Thus the averaged change costs \(C M_1^{\rm out}\)
after dividing by \(h\) and integrating the Gaussian
moments. The other displacement tail costs \(O(h^3)\)
by choice of \(K\). We obtain
\[
     \mu_r^A(w\chi)-\mu_r^B(w\chi)
                   \ge -C M_1^{\rm out}-E_{\rm flat}-O(h^3).
                                                               \tag{ST8}
\]

Subtract (ST8) from (ST7). Now subtract the linear flux
for \(w(1-\chi)\). Its mismatch endpoint coefficient is
exactly zero on \(B_R(p)\), since \(\chi(x,x\pm hu)=1\)
there for every \(u\). Outside that ball (ST5) applies,
with the extra cutoff difference at most \(2h|u|/R\).
For \(h|u|\le R\) this difference is supported within
\(3R\) of \(p\), and its \(1/R\) charge is included in
\(CM_1^{\rm out}\). The other tail costs \(O(h^3)\).
Also \({\cal R}_{w(1-\chi)}(B)=O(h^3)\): the apex part of
(ST4) has \(\chi=1\) unless \(h|u|\ge R/C\), and the
noncentral sign-error estimate is already \(O(h^3)\).
Hence
\[
 {\cal R}_{w(1-\chi)}(A)\le
 C\bigl(M_0^{\rm out}+M_1^{\rm out}+h^2\log(1/h)+E_{\rm flat}\bigr).
                                                               \tag{ST9}
\]

On \(\chi>0\), for \(h|u|\le R\), the frozen field has
\(|H|\le C(|p|+R)w\). The other displacement tail costs
\(O(h^3)\). The global contact budget gives
\({\cal R}_w(A)\le C(h+M_0+M_1)\), and the part of
\(M_0+M_1\) inside \(B_R(p)\) is at most \(CR\), by
\(|e|_1\le2\). Thus the inner stress costs at most
\(C(|p|+R)(h+R+M_0^{\rm out}+M_1^{\rm out})+O(h^3)\).
The linear signed flux in (ST1) costs at most
\(C(M_0^{\rm out}+|p| M_1^{\rm out}+R^2+|p|R)\).
Use (ST4), (ST9), and (DJ5), absorb the terms with
small multiples of \(\delta=|p|\), and note that
\(R^2=O(h^2\log(1/h))\). In \(E_{\rm flat}\), the
\(|p|\) term has coefficient \(O(h^2\log^{3/2}(1/h))\);
the remaining term is \(O(h^3\log^2(1/h))\).
This proves (ST6) without requiring overlap of the two
partitions' disagreement strips.

### A one-sided signed exterior criterion

For a label-vector function \(E\), retain the endpoint
functional
\(\mathfrak L_\psi(E)=h^{-1}\int\psi\,\ell\cdot
(E(x_+)-E(x_-))\,d\pi_r\).
Put \(E_{\rm out}=e\,1_{\{|x-p|>R\}}\) and
\[
  G=-\frac2h\int \eta_R(x_-,x_+)w F^A(x_-)
                                   \cdot E_{\rm out}(x_+)\,d\pi_r,
  \qquad
  \eta_R(x,y)=\Pr_s\{|x-p|\le s<|y-p|\}.
\]
This is the signed exterior-gluing term in (ST8).
For two endpoints with \(x\) inside and \(y\) outside
the replacement disk, the signed difference of the
actual and model alterations is
\(-F^A(x)\cdot e(y)-e(x)\cdot(F^B(y)-F^{Y_p}(y))\).
The second term costs an exponentially small tail,
and the two orders give the factor two in \(G\).
Consequently (ST8) can use \(G-E_{\rm flat}-O(h^3)\)
as its lower bound.

Repeating the exterior residual subtraction and
retaining signs gives the alternative upper bound
\[
 \delta\le C\Bigl[
  h^2\log(1/h)+[-G-\mathfrak L_{w(1-\chi)}(E_{\rm out})]_+
  +[-\mathfrak L_H(E_{\rm out})]_+
  +(\delta+R)[-\mathfrak L_w(E_{\rm out})]_+\Bigr].          \tag{ST10}
\]
In fact the first positive part bounds the outer
residual, the second is the signed linear stress
difference, and the last comes from the weighted
budget for the inner residual. The inner endpoint
flux errors are \(O(R)\) for \(w\) and
\(O(R^2+\delta R)\) for \(H\), as in (ST5), and are
already accounted for in (ST10). Thus replacing the
last three terms by \(o(\delta)\) also pins the
displacement to \(o(h)\). In particular the
gluing term and exterior linear flux need only
be controlled as one signed sum.
