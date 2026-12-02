# Restricted comparisons for the exact aligned radial objective

There is an \(\epsilon>0\), uniform for \(69/100\le\rho\le17/20\),
such that every ordinary balanced radial profile
\(p:[0,\infty)\to\Delta_3\) satisfying
\[
  0<\int |p(t)-p_*|^2\,d\nu(t)<\epsilon,\qquad
  p_*=(1,1,1)/3,\qquad d\nu(t)=e^{-t}dt,
\]
has strictly smaller **exact independently aligned-arc stability**
than \(p_*\). There is also strict comparison, with equality
only at \(p_*\), on these explicit mass boxes.

| Correlation | Bound on every \(|p_i(t)-1/3|\) almost everywhere |
| --- | ---: |
| \([69/100,751/1000]\) | \(149/500\) |
| \([69/100,17/20]\) | \(21/100\) |

Each label is represented by a centered circular arc of mass
\(p_i(t)\) at radius \(\sqrt{2t}\). The ordinary \(L^2\)
comparison allows any masses in \(\Delta_3\) at individual radii.
Its neighborhood size is qualitative. The purity cuts below
cover profiles with little angular mixing. The unrestricted
radial comparison at \(3/4\) and \(17/20\) remains open.

The positive-correlation proof in Heilman, Theorem A.1, uses the same
aligned-arc objective. Its Corollary A.3 supplies a quadratic bound on
the entire mass triangle, and Lemma A.4 certifies that bound on
\([1/10,2/5]\). The local comparison here uses the exact second
derivatives at \(p_*\) and a separate comparison away from \(p_*\) on
a set of small measure.
[Heilman, Appendix A, arXiv:2608.00333v1](https://arxiv.org/html/2608.00333v1#A1)
[Exact radial objective and feasibility](THREE_CELL_JOINT_RADIAL_DUAL.md#exact-finite-joint-feasibility)

## Exact quadratic coefficient

Use \(d=1-\rho^2\), \(\kappa=\rho^2/d\), \(\gamma=2\rho/d\),
\(a=\gamma\sqrt{ts}\), and \(W=d^{-1}e^{-\kappa(t+s)}\).
For \(b=1/3\), the label pairing
\(B_a(p,q)=[G_a(p+q)-G_a(p-q)]/2\) has derivatives at \((b,b)\)
\[
 \partial_{12} B_a=\tfrac12(e^a+e^{-a/2}),\qquad
 \partial_{11} B_a=\partial_{22} B_a=-\tfrac12(e^a-e^{-a/2}).
\]
Here \(G_a''(v)=\exp(a\cos(\pi v))\). In the sum over labels the
linear term cancels. The quadratic coefficient, per scalar
displacement \(h\) in a label direction of unit norm, is
\[
 \langle h,K_\rho h\rangle_\nu-\int D_\rho h^2\,d\nu,\qquad
 K_\rho(t,s)=\tfrac W2(e^a+e^{-a/2}),\qquad
 D_\rho(t)=\int\tfrac W2(e^a-e^{-a/2})\,d\nu(s).
 \tag{EA1}
\]
Ordinary balance imposes \(\int h\,d\nu=0\). The directed bounds are
\[
 \langle h,K_\rho h\rangle_\nu
 \le c_I\int D_\rho h^2\,d\nu,\qquad
 c_{[69/100,\,3/4]}=\tfrac{21}{25},\qquad
 c_{[3/4,\,17/20]}=\tfrac{93}{100}.
 \tag{EA2}
\]
This is the width Hessian of the independent aligned-arc objective.
It omits the angular incompatibility loss for actual partitions.

## Explicit pointwise mass boxes

Write \(z=p-p_*\), \(z'=q-p_*\), and suppose all the individual
mass deviations have magnitude at most \(\delta\le1/3\).
For \(d_0\ge0\), use the normalized Taylor coefficients
\[
 R_-(d_0)=2\int_0^1(1-u)k_a(2/3-u d_0)\,du,\qquad
 R_+(d_0)=2\int_0^1(1-u)k_a(2/3+u d_0)\,du,
 \qquad k_a(v)=e^{a\cos(\pi v)}.
\]
Let \(P=(2R_-(2\delta)+R_+(\delta))/3\) and
\(E_0=e^{-a/2}\). For \(0\le x\le\pi/3\),
\[
 \cos(2\pi/3-2x)+2\cos(2\pi/3+x)+3/2
       =(1-\cos x)(2+\cos x-\sqrt3\sin x)\ge0 .
\]
Jensen's inequality pointwise at \(x=\pi\delta u\), then integration,
gives \(R_-(2\delta)+2R_+(\delta)\ge3E_0\).
Consequently \(P\ge (R_-(2\delta)+E_0)/2\ge E_0\).

For two negative coordinates of \(z+z'\), their squared share is
at most \(1/2\), and their coefficients are at most \(R_-(2\delta)\).
Positive coordinates have coefficients at most \(E_0\) since
\(2/3\le 2/3+u(z_i+z_i')\le4/3\). This gives \(P\) as an upper
coefficient for all three coordinates. If there is one negative
displacement \(-d_0\), hold it fixed and equalize the two positive
displacements. This maximizes the sum of remainders after subtracting
the quadratic with coefficient \(P\), since that difference is
concave on the positive displacement segment. At the equalized
profile the coefficient is \((2R_-(d_0)+R_+(d_0/2))/3\).
It increases for \(0\le d_0\le2\delta\). Indeed for each \(u\)
the two angles are \(\theta=\pi(2/3-u d_0)\) and \(\pi-\theta/2\).
On \(0\le\theta\le2\pi/3\), the first angle has both larger
cosine and larger sine. Its positive derivative contribution
dominates the second one's negative contribution, including their
factors \(2\) and \(1/2\). The upper bound is again \(P\).
[Sharp positive Taylor bound without a mass box](THREE_CELL_SHARP_POSITIVE_ARC_ENVELOPE.md)

For a directed approximation let \(u_j=j/32\) and
\(\omega_j=(1-u_{j-1})^2-(1-u_j)^2\).
For differences from zero the last point of each panel
gives the lower Taylor coefficient
\[
 M_\delta(a)=\sum_j\omega_j e^{a\cos(2\pi\delta u_j)} .
\]
In \(P\) use the last point for \(R_-(2\delta)\) and the
first point for \(R_+(\delta)\) to obtain the upper coefficient
\[
 P_\delta(a)=\tfrac23\sum_j\omega_j e^{a\cos(\pi(2/3-2\delta u_j))}
             +\tfrac13\sum_j\omega_j e^{a\cos(\pi(2/3+\delta u_{j-1}))}.
\]
The exact pairing therefore satisfies
\[
 \sum_i B_a(p_i,q_i)-3B_a(b,b)
 \ \le\ \tfrac14\big(P_\delta(a)|z+z'|^2-M_\delta(a)|z-z'|^2\big).
 \tag{EA3}
\]
The operator and row follow from (EA1) with
\(e^a,e^{-a/2}\) replaced by \(M_\delta(a),P_\delta(a)\).
The centered norm of this operator is bounded by
\(997/1000\) for the \(149/500\) box and \(999/1000\)
for the \(21/100\) box on their respective bands.
Each norm is below one and the row is positive.

## Directed spectral bound

For the Hessian use the single negative and positive Taylor
exponentials \(e^a,e^{-a/2}\), respectively. For the mass box
use the mixtures \(M_\delta,P_\delta\). In either test write
\((w,v)\) for the weights and cosines in each list and let \(c\)
be the largest cosine, attained by the first negative-remainder
term. The absolute cosines of every other term are smaller
than \(c\). The checker verifies that each retained coefficient
of the sum of the exponentials is positive. Coefficients in
the infinite tail are estimated in absolute value.

Write \(x=\sqrt t\), \(\beta=\kappa(1-c^2)\),
\(y=\sqrt{1+2\kappa-\beta}\,x\), and \(u=\rho x/\sqrt d\).
Completing the square in the row integrals and subtracting gives
\[
 D(x^2)=\frac{\sqrt\pi\,\rho x}{2\sqrt d} e^{-\beta x^2}
                      A(u),\qquad
 A(u)=\sum_M wv\,e^{-(c^2-v^2)u^2}\operatorname{erfc}(-v u)
              -\sum_P wv\,e^{-(c^2-v^2)u^2}\operatorname{erfc}(-v u).
\]
Here the subscripts denote the negative and positive Taylor
remainders. The Hessian has
\(A(u)=\operatorname{erfc}(-u)+
e^{-3u^2/4}\operatorname{erfc}(u/2)/2\). This function increases
from \(3/2\), because its derivative is
\[
 \frac{3}{2\sqrt\pi}e^{-u^2}
 -\frac{3u}{4}e^{-3u^2/4}\operatorname{erfc}(u/2)>0.
\]
Use \(\operatorname{erfc}(s)<e^{-s^2}/(\sqrt\pi s)\) for \(s>0\),
which follows by bounding the Gaussian tail integrand by
\((v/s)e^{-v^2}\) on \(v>s\).

Use a lower step function \(A_L(y)\) through \(y=8\) for the
Hessian and through \(y=14\) for the mixture, then a constant
on the last half-line. In a slab
\([l,r]\), the rescaled argument
\(u=\rho y/\sqrt{1+\rho^2c^2}\) is increasing in \(\rho\)
and \(y\). For the Hessian use its left endpoint in both
variables. For the mixture bound each exponential and
complementary error function factor by its monotone endpoints,
with the enclosure direction set by the coefficient sign.
On the final half-line retain the leading term and all
subtractive terms, using the bound \(\operatorname{erfc}\le2\)
for the latter. The checker verifies every step bound is positive and uses their
minimum as the uniform floor \(a_*\) for the mixture. Replacing
\(A\) by \(A_L\) therefore lowers the row.

The series of the pairing kernel uses the positive rank-one
terms \(x^n e^{-\kappa x^2}\).
Relative to the lower row, normalizing and rescaling gives their
uncentered Gram entries as \(r_i r_j V_{i+j}(1)\), where
\[
 \begin{split}
 V_j(a_0)&=\int_0^\infty \frac{2y^j e^{-a_0 y^2}}{A_L(y)}\,dy,\\
 r_n^2&=\frac{2}{\rho\sqrt{\pi}\sqrt{1+\rho^2c^2}}\,
        \frac{\sum_{M,P}wv^n}{2n!}
        \left(\frac{2\rho}{1+\rho^2c^2}\right)^n .
 \end{split}
\]
The ordinary balance vector in the lower-row Hilbert space is
the reciprocal of that row. Compression onto its orthogonal
complement subtracts \(r_i r_j V_i(f)V_j(f)/V_0(2f-1)\) from
each entry, where \(f=1-\rho^2/(1+\rho^2c^2)\). Equivalently,
relative to the uncentered Gram measure \(2e^{-y^2}dy/A_L(y)\)
the balance vector is a multiple of \(e^{(1-f)y^2}\).
The prefactor of \(r_n^2\) decreases with \(\rho\) and the
geometric ratio increases. Bounding them by their left and right
endpoint values, respectively, enlarges the positive operator
before compression. The moments involving \(f\) are enclosed
at both slab endpoints by monotonicity in the exponent.
Each step contribution to a moment is a Gaussian tail integral
calculated by integration by parts.

The finite Gram matrix is enclosed entrywise by Arb.
For its exact dyadic midpoint \(B\), the operator norm is at
most \((\operatorname{tr} B^k)^{1/k}\) for even \(k\).
The Frobenius norm of the entry radii bounds the operator
norm of the matrix error. For the omitted terms, put
\(q=2rc/(1+r^2c^2)\) and let \(m\) be the first omitted degree.
The sum of their absolute rank-one norm bounds, also valid after
orthogonal compression, is at most
\[
 \frac{2}{l\sqrt{\pi}\sqrt{1+l^2c^2}}\cdot
 \frac{\sum_{M,P}w(|v|/c)^m}{2a_*\sqrt m}\cdot\frac{q^m}{1-q},
\]
using \(a_*=3/2\) for the Hessian.
Indeed \(A_L\ge a_*\), \(V_{2n}(1)\le\Gamma(n+1/2)/a_*\),
and \(\Gamma(n+1/2)/n!\le1/\sqrt n\) by log-convexity.
The cosine ratios are at most one, so their powers can be
bounded by degree \(m\) throughout the tail.
The Hessian tests use degree 500 and \(k=8\), with six slabs of
width \(1/100\) through \(3/4\) and twenty slabs of width \(1/200\)
from \(3/4\) to \(17/20\). The pointwise mass-box tests use the following parameters.

| Deviation cap | Correlation | Slab width | Degree | Row mesh | Trace power |
| ---: | --- | ---: | ---: | ---: | ---: |
| \(149/500\) | \([69/100,73/100]\) | \(1/200\) | 360 | \(1/24\) | 24 |
| \(149/500\) | \([73/100,93/125]\) | \(1/500\) | 360 | \(1/24\) | 24 |
| \(149/500\) | \([93/125,751/1000]\) | \(1/1000\) | 360 | \(1/24\) | 24 |
| \(21/100\) | \([69/100,4/5]\) | \(1/100\) | 320 | \(1/16\) | 12 |
| \(21/100\) | \([4/5,21/25]\) | \(1/500\) | 480 | \(1/20\) | 24 |
| \(21/100\) | \([21/25,17/20]\) | \(1/1000\) | 560 | \(1/24\) | 24 |

Each comparison uses the lower row and hence holds with the
actual row.

Replay from the repository root with Python 3.12.3 and
python-flint 0.9.0.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_exact_aligned_hessian.py
~~~

[Checker](check_three_cell_exact_aligned_hessian.py)
[Verification receipt](three_cell_exact_aligned_hessian_verification.json)

## From the Hessian to a neighborhood in radial mass distance

The exact potential \(U_{\rho,t}(u)\) in the joint radial comparison
is twice the radial integral of
\(B_a(u,b)-B_a(b,b)-\partial_1 B_a(b,b)(u-b)\).
For \(z=p-p_*\), put \(L_\rho(t,p)=-\sum_i U_{\rho,t}(p_i)\).
The full stability difference is a squared norm \(P_\rho(z)\)
of centered Fourier feature moments minus \(\int L_\rho(t,p)\,d\nu\).
Use the norm of \(H=L^2(w\,d\nu;\mathbb R^3)\) with
\(w(t)=\sqrt t/(1+t)\).

There is a uniform \(c>0\) on \(I=[69/100,17/20]\) such that
\[
  L_\rho(t,p) \ge 2J_\rho(t)|z|^2\ge c w(t)|z|^2.
  \tag{EA4}
\]
The first bound applies the sharp positive remainder to
\(s_i=p_i+b\) and the negative remainder to \(p_i-b\), using
the definition \(J_\rho(t)=\frac14\int W(M-P_\sharp)d\nu(s)\).
The second follows from the positive row series. For \(x\le2\)
its linear term gives a uniform multiple of \(x\).
For \(x\ge2\) use the even moment bound from the folded density
in (JR5), before specializing \(\kappa\). On \([0,1/(5x)]\)
the positive mass is at least \(31/(100x)\); there
\(\cos^2(\pi v)\ge1-\pi^2/(25x^2)\), whereas at the sign change
\(\cos^2(2\pi/9)<3/5\). The even terms alone give
\[
 J_\rho(x^2)\ \ge\ \frac{31}{400x}
       \big(e^{-\kappa\pi^2/25}-e^{-(2/5)\kappa x^2}\big).
\]
This is bounded below by a uniform positive multiple of \(1/x\).
On compact annuli \(L_\rho(t,p)/|z|^2\to D_\rho(t)\)
as \(z\to0\), uniformly in \(\rho\in I\) and in the label direction.
This follows by integrating the second derivative in (EA1), with
domination by \(We^a\) at bounded \(t\). In particular
\(D_\rho(t)\ge c w(t)\).
[Sharp positive remainder and row series](THREE_CELL_SHARP_POSITIVE_ARC_ENVELOPE.md)
[Exact potential and relative truncation](THREE_CELL_JOINT_RADIAL_DUAL.md#relative-radial-truncation-error-at-three-quarters)

Suppose \(\rho_j\to\rho\in I\) and \(0<\epsilon_j=\|z_j\|_H\to0\).
Pass to a subsequence so that \(h_j=z_j/\epsilon_j\rightharpoonup h\)
in \(H\). Balance passes to this limit because \(1/w\) is
\(\nu\)-integrable. For each fixed Fourier feature the normalized
nonlinear moment differs from its linearization by \(o(1)\).
For example, the scalar sine divided difference is bounded and
tends to its derivative in measure as \(z_j\to0\). Against a
fixed radial density, weighted Cauchy–Schwarz and dominated
convergence in measure give the claim. The normalized tail of the
squared moments is uniformly summable by (JR11), with \(w\)
in place of \(J\). Here, for \(f_n=t^{n/2}e^{-\kappa t}\)
and \(B_0=1+2\kappa\),
\[
 \int f_n^2/w\,d\nu=
     \Gamma(n+1/2)/B_0^{n+1/2}
      +\Gamma(n+3/2)/B_0^{n+3/2}.
\]
The gamma ratios used in (JR11) bound the resulting term by
a polynomial in \(n\) times \((2\rho/(1+\rho^2))^n\).
The same bound holds for the linearized tails. The individual
linear feature functionals are continuous on \(H\) and depend
norm-continuously on \(\rho\). Hence
\(P_{\rho_j}(z_j)/\epsilon_j^2\to\langle h,K_\rho h\rangle_\nu\),
summed over the three coordinates. The linearized pairing
kernel is \(\partial_{12} B_a\) as in (EA1).

Use (EA4) to subtract the nonnegative baseline
\(c w|z_j|^2\) from the potential. On each compact annulus
and on \(|z_j|\le\delta\), the remaining potential divided
by \(\epsilon_j^2\) is bounded below by
\((D_\rho-cw-o_\delta(1))|h_j|^2\), up to a uniform error
in the coefficient tending to zero with \(j\). The excluded set
\(|z_j|>\delta\) tends to zero in \(w\,d\nu\)-measure,
so its restriction of \(h_j\) is weakly zero. Weak lower
semicontinuity, followed by \(\delta\downarrow0\) and exhaustion of
the annuli, gives
\[
 \liminf_j \frac{1}{\epsilon_j^2}\int L_{\rho_j}(t,p_j)\,d\nu
  \ge \int D_\rho|h|^2\,d\nu +c(1-\|h\|_H^2).
\]
This includes a possible infinite right side. By (EA2) the
limsup of the normalized stability difference is at most
\(-\min(c(1-93/100),c)<0\), since \(D_\rho\ge c w\).
Thus the exact comparison holds uniformly for sufficiently small
nonzero \(\|z\|_H\). The asserted ordinary \(L^2(\nu)\)
neighborhood follows from \(w\le1/2\).

## Explicit exclusion near pure radial profiles

For the three aligned-arc indicators let \(R_{2j}\) be the total
radial Hermite weight in degree \(2j\), \(W_1\) the total first
weight, and \(O\) the total odd weight. Put
\[
 M=1-\int\sum_i p_i(t)^2\,d\nu(t),\qquad
 E=\int (1-\max_i p_i(t))\,d\nu(t).
\]
The following cutoffs give strict comparison when either measure
is at most its cutoff.

| Correlation | Mixing \(M\) | Impurity \(E\) |
| --- | ---: | ---: |
| \([69/100,3/4]\) | \(11/50\) | \(73/500\) |
| \([3/4,17/20]\) | \(3/20\) | \(9/100\) |

The cutoff at \(3/4\) in the first row is the three-quarter
purity cut. Certifying the second band requires a degree-six
radial cap. The three normalized radial scores are
\[
 g_1=1-t,\quad g_2=1-2t+t^2/2,\quad g_3=1-3t+3t^2/2-t^3/6.
\]
Gaussian polar integration and \(\int t^k\,d\nu=k!\) verify their
norms and orthogonality to lower radial degrees. For a score
\(g_j\), let \(A_s\) upper-bound its integral over the top
\(s\)-measure set. Order the coordinates of a unit label direction.
Writing its product with the vector of score moments by summation
by parts tests that score against \(p_1\) and \(p_1+p_2\), with
nonnegative coefficients and masses \(1/3\) and \(2/3\).
Thus
\[
 R_{2j}\le A_{1/3}^2+(A_{2/3}-A_{1/3})^2+A_{2/3}^2.
\]
The argument applies to mass functions taking values in \([0,1]\)
because top-set selection maximizes their integrals at fixed mass.

For \(g_1\) the two integrals are \(2\log(3/2)/3\) and
\(\log(3)/3\). For \(g_2\) the top set has the form
\([0,l]\cup[4-l,\infty)\), with \(e^{-l}\) the positive
root of \(u^2-(1-s)u-e^{-4}=0\). For \(g_3\) use the
upper bound
\[
 A_s=s\lambda+\int (g_3-\lambda)_+\,d\nu
\]
with \(\lambda=25119/10^5\) and \(-44898/10^5\), respectively.
The checker certifies three disjoint positive root intervals of
\(g_3-\lambda\) by opposite endpoint signs. Its degree-three
polynomial has no other roots. The positive intervals begin at
zero and the second root and end at the first and third roots,
respectively. The primitive of \((g_3(t)-\lambda)e^{-t}\) is
\((\lambda+t-t^2+t^3/6)e^{-t}\).
Directed evaluation gives radial caps
\(\bar R_2=216369/10^6\), \(\bar R_4=152889/10^6\), and
\(\bar R_6=123865/10^6\).

For radial tail degree \(2m\), set
\[
 B_m=\tfrac13+\tfrac23\rho^{2m}
     +\sum_{j=1}^{m-1}(\rho^{2j}-\rho^{2m})\bar R_{2j}.
\]
The angular even and odd weights total \(M-O\) and \(O\).
The even angular weights start in degree two and the odd weights
above \(W_1\) in degree three. Therefore the exact stability is at most
\[
 B_m+(\rho^2-\rho^{2m})M-(\rho^2-\rho^3)O+(\rho-\rho^3)W_1.
 \tag{EA5}
\]
For the mixing cut use \(O\ge W_1\). With
\(j(t)=1-\sum_i p_i(t)^2\), the first arc Fourier coefficient
and \(\sin(\pi u)\le4u(1-u)\) give
\(\|\sin(\pi p(t))/\pi\|_2\le 2\sqrt2\,j(t)/\pi\).
Here each \(p_i(1-p_i)\le j(t)/2\) and their sum is \(j(t)\).
The sine inequality follows on \([0,1/2]\) by differentiating
\(4u(1-u)-\sin(\pi u)\) twice. Its second derivative changes
sign once from negative to positive, its first derivative starts
positive and ends at zero, and its values at the endpoints are zero.
Reflection covers the other half. Integrating the first moment
and filling the highest values of \(\sqrt t\) under \(0\le j\le2/3\)
and \(\int j\,d\nu=M\) gives
\[
 W_1\le \frac{64}{9\pi^2}
       \Gamma\!\left(\tfrac32,\log\frac{2}{3M}\right)^2 .
\]
This bound increases with \(M\) and vanishes at \(M=0\).

For the impurity cut use \(M\le2E-3E^2/2\),
by estimating the squared sum of the two smaller masses and using
Jensen's inequality. For centered arcs, the mass unpaired with
its antipode in each label equals
\(m_i=\int\min(p_i,1-p_i)\,d\nu\).
Pointwise each such mass is at most
\(\min(1-\max_i p_i,1/2)\), and their sum equals twice that
quantity. Thus \(\sum_i m_i=2O\), \(m_i\le O\), and \(O\le E\).
The paired part has zero first moment, and a halfspace of mass
\(m_i\) maximizes the first moment norm of the unpaired part.
For the standard Gaussian profile \(I(s)=\phi(\Phi^{-1}(s))\),
this gives \(W_1\le\sum_i I(m_i)^2\le 2I(O)^2\).
The second bound uses convexity of \(I(s)^2\) on
\([0,\Phi(-1)]\), since its second derivative is
\(2((\Phi^{-1}(s))^2-1)\) and its value at zero is zero.
For an impurity cutoff \(E_0\) in the table this implies
\(W_1\le [2I(E_0)^2/E_0]O\).
The checker bounds the ratio by \(73/100\) and \(59/100\)
on the first and second bands using
\(E_0<\Phi(-21/20)\) and \(E_0<\Phi(-67/50)\), respectively.

The checker evaluates (EA5) on complete rational slabs of
width \(1/20000\) with \(m=3\) and \(m=4\), respectively.
For each cutoff it verifies a strict positive gap to the exact
simplex value at every correlation in the band.
[Exact simplex value](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_radial_purity_extension.py
~~~

[Checker](check_three_cell_radial_purity_extension.py)
[Verification receipt](three_cell_radial_purity_extension_verification.json)
