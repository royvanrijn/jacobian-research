# Exact energy comparison in the polar interface chart

On \([.90,.91]\) the [global polar chart](THREE_CELL_GLOBAL_POLAR_CHART.md)
represents nearby maximizers by one switch for each pair on every
circle of radius at least \(\delta=1/125\). Keep the exact assignment
on the small disk and retain its two mass constraints. This yields
two scalar radial spectral tests for rigidity of the entire nearby
class, with unrestricted behavior inside that disk.

The reduction below is exact. Floating-point trials give positive
margins in both spectral tests at .91. Establishing uniform directed
bounds in the tests is a separate obligation.

## Balanced interpolation and exact angular Hessian

Use \(R,S\) for physical radii, \(r\) for the correlation,
\(d=1-r^2\), and \(\kappa=rRS/d\). Let \(I=[\delta,\infty)\),
\(d\mu(R)=R e^{-R^2/2}\,dR\) and
\(d\nu(R)=(R/d)e^{-R^2/(2d)}\,dR\).
On \(I\) interpolate each angle of \(A\) linearly from the
corresponding reference angle of \(T\). Write \(2\pi w_e(R)\)
for the signed angular displacement and use \(v_e=e_j-e_i\)
for the jump that adds label \(j\) and removes label \(i\) as
this angle increases. The cyclic jumps satisfy
\(v_e\cdot v_f=3\,1_{\{e=f\}}-1\).
In \(B_\delta\) interpolate the label vector linearly from
\(1_T\) to \(1_A\), giving a fractional assignment there.
The exterior order of the angles is preserved by interpolation.
Both the interior and exterior masses are affine, so the full
competitor is exactly balanced for every interpolation parameter.
Only its endpoints matter for the comparison.

Rotate \(T\) by the mean of the three exterior angular
displacements, with radial measure \(\mu|_I\) normalized.
The magnitude of this rotation is at most
\(2\pi(3/200000)/(3\mu(I))<1/30000\), since the former exterior
transfers are disjoint angular intervals and have total mass
at most \(3/200000\). The new shifts have
\(\sum_e \int_I w_e\,d\mu=0\). This rotation leaves all
angular displacement differences unchanged.
The compact depth and exterior cone estimates give
\(\lvert 2\pi w_e\rvert\le\pi/12+1/30000\).
Before the common rotation they give \(\lvert 2\pi w_e\rvert
\le\pi/12\), so any difference of two displacement angles has
magnitude at most \(\pi/6\).

Set
\[
 K_0(R,S)=\frac{RS}{d}\exp\left(-\frac{R^2+S^2}{2d}\right).
\]
The exterior–exterior term has second derivative
\[
 -\iint_{I^2} K_0(R,S)
 \sum_{e,f} (v_e\cdot v_f)
     e^{\kappa\cos(\alpha_e^\tau(R)-\alpha_f^\tau(S))}
                   (w_e(R)-w_f(S))^2\,dR\,dS .            \tag{PH1}
\]
Here \(\alpha_e^\tau\) denotes the interpolated angle of ray \(e\).
For a label arc \([a,b]\) and its matching arc \([c,d_0]\) at
the other radius, take any twice antiderivative of
\(t\mapsto e^{\kappa\cos t}\). The integral over the angle
rectangle equals its values at \(b-c,a-d_0\) minus its
values at \(a-c,b-d_0\). Differentiating twice along the affine
endpoint paths gives the displayed signs. Summing over labels
identifies the coefficient at each pair of endpoints with the
negative Gram matrix of cyclic jumps. The angular normalization
\((2\pi)^{-2}\) cancels the squares of the angle normalization
in \(w\). The integrals are dominated by a constant times
\(K_0 e^\kappa\), which is integrable for \(r<1\).

Integrate (PH1) against \(1-\tau\) over \(0\le\tau\le1\).
The same-ray kernel is bounded below by \(A\), the different-ray
kernel above by \(B\), where
\[
 \begin{split}
 A(R,S)&=K_0 e^\kappa\int_0^1(1-\tau)
                    e^{-\kappa\tau^2(\pi/6)^2/2}\,d\tau,\\
 B(R,S)&=K_0\int_0^1(1-\tau)
                    e^{\kappa\cos(2\pi/3-\tau\pi/6)}\,d\tau .
 \end{split}                                               \tag{PH2}
\]
The inequalities follow from \(\cos t\ge1-t^2/2\) and
the separation of different reference rays. In the first line
the full exponential \(e^\kappa\) is retained, with a factor
bounded below by a constant times \((1+\sqrt\kappa)^{-1}\).

Write \(D(R)=\int_I(A-B)(R,S)\,dS>0\). Regard \(D\) as a
multiplication operator and the symmetric kernels as integral
operators with Lebesgue measure. Decompose the three edge
coordinates orthogonally into the common displacement direction
and the two centered directions. For a common radial coordinate
\(u\), the upper bound in (PH1) integrates to
\(-4\langle u,(D-(A-B))u\rangle\). For each centered
coordinate \(u\) it integrates to
\(-4\langle u,(D-(A+B/2))u\rangle\). Indeed the sum of the
different-edge squares for a unit centered label vector equals
\(2(u(R)^2+u(S)^2+u(R)u(S))\). In the common direction it
equals \(2(u(R)-u(S))^2\). The common coordinate has zero
ordinary \(\mu\)-mean by the chosen rotation.

## The exact center mass term

Let \(q=(1_A-1_T)1_{B_\delta}\) and
\(m=\gamma_2((A\ne T)\cap B_\delta)\) in the new gauge.
Set \(a_e=\int_I w_e\,d\mu\) and \(b_e=\int_I w_e\,d\nu\).
Balance gives \(\int q\,d\gamma_2=-\sum_e v_e a_e\).
Consequently
\(\|\int q\|^2=3\|a\|^2\le2m^2\).

Let \(L_{\rm in}=-\langle q,T_r1_T\rangle\). On the small disk
every reference pair contrast has normal derivative at least
\(1.19\), along its positive normal. At the origin this
derivative is \(3r/(2\sqrt{2\pi}\sqrt d)\).
The Hessian norm of the contrast is at most \(r^2/d\),
as follows from \(\mathbb E|Z^2-1|=4\phi(1)<1\).
Each contrast vanishes on its full supporting line.
The Gaussian measure of points in \(B_\delta\) of depth
between zero and \(h\) into any one side of such a line is
at most \(\delta h/\pi\). For all six ordered label transfers
the distribution of their depths therefore has cumulative
mass bounded by \(6\delta h/\pi\). Layer cake gives
\[
       2 L_{\rm in}\ \ge\
            \frac{1.19\pi}{6\delta}m^2\ >77m^2.            \tag{PH3}
\]

The first derivative of the full stability at the reference
is \(-2L_{\rm in}\), since the exterior boundary speeds
transfer between exactly tied reference scores. In the
interior-reference against exterior term, the second derivative
is nonpositive. Indeed for any observation angle within
\(\pi/6\) of a reference pair ray, the corresponding pair
contrast of \(T1_{B_\delta}\) has strictly positive angular
derivative toward the advanced label. The reflection through
the observation angle orders the underlying sector contrast in
that direction, on each source circle, and folding its Gaussian
derivative gives the sign. Increasing the wall angle removes
the advanced label, so this derivative gives nonpositive
quadratic terms. The full interpolation remains in the
stated angle range.

The remaining contributions to the stability change are
\(\langle q,T_r q\rangle\) and
\(2\langle q,T_r(1_A-1_T)1_{\{|x|\in I\}}\rangle\).
In the first term replace the relative Mehler kernel by its
value \(1/d\) at the origin. On \(B_\delta^2\), the absolute
error is bounded by
\[
 \frac{\exp((r+r^2)\delta^2/d)-1}{d}.
\]
Thus the first term is at most \(3\|a\|^2/d+.009m^2\).
In the second term freeze just its central argument at zero.
Integration of the exterior label changes against this kernel
gives \(\sum_e v_e b_e\), using \(d\nu\) above. The resulting
term is exactly \(-6 a\cdot b\). This sign keeps the
interior and exterior mass corrections coupled.

For the remaining mixed error put
\[
 H(R)=e^{r\delta R/d}-1+\frac{r^2\delta^2}{2d}.
\]
For \(x\in B_\delta\) and \(|y|=R\), the relative difference
between \(M_r(x,y)\) and \(M_r(0,y)\) in absolute value is
at most \(H(R)\), by separating the centered quadratic
factor from the linear exponential factor. The mixed error
has absolute value at most \(4mX\), where
\[
 X=\int_I H(R)\sum_e |w_e(R)|\,d\nu(R).
\]
Here both label differences have Euclidean norm at most
\(\sqrt2\), and at each exterior radius the three transfer
intervals are disjoint. With the measure normalization above,
\[
 4mX\le5m^2+\tfrac45 X^2,\qquad
 X^2\le3\|h\|_2^2\sum_e\|D^{1/2}w_e\|_2^2,\qquad
 h=(H\,d\nu/dR)/\sqrt D.                                   \tag{PH4}
\]

## Sufficient radial operator bounds

Define the two radial probes
\(\mathfrak a=(d\mu/dR)/\sqrt D\) and
\(\mathfrak b=(d\nu/dR)/\sqrt D\).
In the following displays \(u\otimes v\) sends \(w\) to
\(u\langle v,w\rangle\).
Let \(P\) be the orthogonal projection away from
\(\mathfrak a\). Define the self-adjoint operators
\[
 \begin{split}
 \mathcal K_{\rm common}
   &=P D^{-1/2}(A-B)D^{-1/2}P,\\
 \mathcal K_{\rm centered}
   &=D^{-1/2}(A+B/2)D^{-1/2}
     +\frac{3/d-(3/2)\,71.99}{4}\,
                      \mathfrak a\otimes\mathfrak a\\
   &\hspace{12mm}
     -\tfrac34(\mathfrak a\otimes\mathfrak b+
                        \mathfrak b\otimes\mathfrak a).
 \end{split}
\]
A sufficient strict comparison is
\[
   \max\{\lambda_{\max}(\mathcal K_{\rm common}),
                  \lambda_{\max}(\mathcal K_{\rm centered})\}
                     +\tfrac35\|h\|_2^2<1.                \tag{PH5}
\]
Indeed (PH3)–(PH4) spend at most \(5.009m^2\) on the errors.
Of the remaining \(71.991m^2\), use \(71.99m^2\) to control
the centered ordinary radial mean, with \(m^2\ge3\|a\|^2/2\).
This gives the centered operator and leaves a strict reserve
if \(m>0\). The sign of the rank-two term is fixed by the
exact balance identity. A positive margin in (PH5) bounds
the difference of the endpoint stabilities by a strictly
negative multiple of \(\sum_e\|D^{1/2}w_e\|_2^2\) and
the remaining nonzero interior mismatch. Thus a verification
of (PH5) over the band gives rigidity throughout the
\(3/200000\) winner chart, in the plane.

The floating-point pilot at .91 with uniform angle difference
cap \(\pi/6\) gives about .8313 for the common upper eigenvalue,
.9384 for the centered upper eigenvalue and .00058 for the
additive correction. These estimates use truncated radial
quadrature. A directed comparison must bound the radial tail
and the centered and common operators, including their
different signed kernels.
