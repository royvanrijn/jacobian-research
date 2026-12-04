# Fixed angular modes cannot repair independent alignment near one

There is a single balanced radial mass profile for which the
independently aligned arcs gain order \(\sqrt{1-\rho}\) over the
simplex as \(\rho\uparrow1\). Retaining full common-partition
compatibility on any \(o((1-\rho)^{-1/2})\) exact Mehler angular
frequencies leaves a positive relaxed gain on that profile. A
second obstruction applies to every fixed-degree polynomial
extraction with a monotone angular remainder, including
signed coefficients and exact joint optimization of the
extracted interactions.

## A balanced profile with a perimeter advantage for independent arcs

Use physical radius \(r\), with Gaussian radial probability measure
\(r e^{-r^2/2}\,dr\). Set \(R=1/1000\), \(M=10\) and define
\[
 x_0(r)=
 \begin{cases}
 0,&r\le R,\\
 (1-R/r)/(3(1-1/M)),&R<r<MR,\\
 1/3,&r\ge MR.
 \end{cases}
\]
Put \(h(r)=\max\{0,\min(r-1,2-r)\}\) and \(x=x_0+\alpha h\),
where
\[
 \alpha=\frac{\int (1/3-x_0(r))r e^{-r^2/2}\,dr}
                    {\int h(r)r e^{-r^2/2}\,dr}.
\]
The numerator is at most \(MR^2/6\) by integrating against \(r\,dr\).
The denominator exceeds \(1/64\), since \(r\ge1\) and
\(e^{-r^2/2}\ge e^{-2}\) on the support and \(\int h\,dr=1/4\).
In particular \(0\le\alpha<107R^2\), so \(0\le x\le1/2\).
The profile \(p=(x,(1-x)/2,(1-x)/2)\) has exact Gaussian balance.

Let \(B_i\) be the three independently centered arc sets with
these widths and fixed centers, even though the sets may overlap.
Their summed self-stability is the aligned objective \(I_\rho(p)\).
Two boundary curves disappear on \(0<r<R\) because \(x=0\). The
other four are straight there. Away from the finite set of break
radii, an angular graph \(\theta(r)\) contributes
\((2\pi)^{-1}e^{-r^2/2}(1+r^2\theta'(r)^2)^{1/2}\,dr\).
There are no circular edges because the widths are continuous.
The six angular derivatives have absolute values
\(\pi|x'|\) twice and \(\pi|x'|/2\) four times. Compared with the six
simplex rays, the inequality \(\sqrt{1+y^2}\le1+y^2/2\) gives
\[
 2\pi\sum_i \bigl(P_\gamma(B_i)-P_\gamma(T_i)\bigr)
 \le -2R e^{-R^2/2} +\frac{3\pi^2}{2}\int r^2 |x'(r)|^2 e^{-r^2/2}\,dr
 \le -2R e^{-R^2/2} +\frac{5\pi^2}{27}R+6\pi^2\alpha^2
 <-R/7.
\]
The second inequality integrates \(r^2|x_0'|^2\) on \([R,MR]\)
and uses \(|h'|\le1\) and \(r\le2\) on \([1,2]\). The last follows
from \(\pi^2<10\), \(e^{-R^2/2}\ge1-R^2/2\) and the displayed
rational bounds on \(R,\alpha\). The piecewise smooth edges give
finite Gaussian perimeter.

The OU perimeter limit applies separately to the three sets.
Because their masses sum to one, it gives
\[
 \lim_{\rho\uparrow1}\frac{I_\rho(p)-S_\rho(T)}{\sqrt{1-\rho}}
 =\frac{\sum_i P_\gamma(T_i)-\sum_i P_\gamma(B_i)}{\sqrt\pi}
 >\frac{R}{14\pi^{3/2}}.                              \tag{FM1}
\]
[OU perimeter limit, FCB4](GAUSSIAN_FIXED_PARTITION_CONTACT_BOUNDS.md#each-fixed-shape-has-finitely-many-positive-contacts)
· [Ambrosio, Miranda and Pallara, Section 3, equation (3.1)](https://cvgmt.sns.it/media/doc/paper/2601/finepropertiesfin.pdf)

## Exact Fourier coefficients require a growing number of frequencies

Use one ordinary partition \(A\) with the same widths. At radius
\(r\), take the consecutive intervals
\([-\pi x,\pi x]\), \([\pi x,\pi]\) and \([-\pi,-\pi x]\).
Their centers are \(0,\ \pi(1+x)/2,\ -\pi(1+x)/2\).
Only the centers of the last two labels vary in \(r\).
Write \(L=\operatorname{Lip}(x)<\infty\).

At radii \(r,s\), put \(d=1-\rho^2\) and \(a=\rho r s/d\).
In the angular kernel \(e^{a\cos\theta}\), the term of positive
frequency \(m\) and its conjugate has coefficient \(2I_m(a)\)
in front of \(\cos(m\theta)\). The deficit of this term between
independent alignment and \(A\) is
\[
 2 I_m(a)\sum_i
 \frac{\sin(m\pi p_i(r))\sin(m\pi p_i(s))}{(m\pi)^2}
       \bigl[1-\cos(m(\theta_i(r)-\theta_i(s)))\bigr].
\]
The Bessel integral gives \(0\le I_m(a)\le I_0(a)\).
Using \(1-\cos u\le u^2/2\) bounds the absolute value of the
deficit by \(I_0(a)L^2(r-s)^2/2\). This estimate also holds if
the coefficient is multiplied by any measurable factor in
\([0,1]\) that can depend on the pair of radii. Integrating the
zeroth angular coefficient against the radial Gaussian factors
gives the joint probability law of \((|X|,|Y|)\). Hence one
positive frequency and its conjugate cost at most
\[
 \tfrac12 L^2 \mathbb E[(|X|-|Y|)^2]
 \le \tfrac12 L^2\mathbb E|X-Y|^2
 = 2L^2(1-\rho).                                      \tag{FM2}
\]

Consider an objective that starts with \(I_\rho(p)\), subtracts
the aligned contributions of selected frequencies, and adds
their best joint realization over partitions with widths \(p\).
An upper relaxation of that joint realization is also allowed.
Its value is at least the value obtained by using \(A\) for the
joint realization. Equations (FM1) and (FM2) give, for
\(c=R/(28\pi^{3/2})\) and all \(\rho\) sufficiently close to one,
\[
 \text{relaxed value}-S_\rho(T)
       \ \ge\ c\sqrt{1-\rho}-2L^2 N_\rho (1-\rho),       \tag{FM3}
\]
where \(N_\rho\) is the number of positive frequencies selected.
The set can depend on \(\rho\). In particular nonpositivity of
this objective on the witness requires
\(N_\rho\ge (c/(2L^2))(1-\rho)^{-1/2}\).
The conclusion concerns the stated objective. Independently
aligning an arbitrary complementary Fourier kernel requires
its own rearrangement justification to furnish a valid upper
bound for all partitions.

## Signed polynomial extractions with a monotone remainder also fail

A monotone-remainder proof can choose coefficients larger than
some actual Fourier coefficients or use both signs. The same
profile still obstructs any such extraction of fixed degree.
For each pair \(r,s\), let \(P\) be any real polynomial of degree
at most \(D\), where \(D\ge1\), with
\[
 P'(z)\le a e^{az}\qquad(-1\le z\le1).
\]
Its coefficients may depend on the profile, \(\rho,r,s\). The
remainder \(e^{az}-P(z)\) is nondecreasing. After adding a constant,
circular rearrangement can therefore be used on the remainder.
Consider any such comparison that uses exact common-partition
optimization or an upper relaxation for the extracted polynomial
interaction. All integrals of the comparison are understood to
be well-defined.

For either shifted label of \(A\), let \(p_*,q_*\in[1/4,1/2]\)
be its two circular widths. Write
\(\delta=\pi|p_*-q_*|\), \(b=\pi(p_*+q_*)\) and
\(k(\theta)=P(\cos\theta)\). If \(C(u)\) is the two-arc
interaction at center separation \(u\) against \(k\), direct
differentiation of the endpoints gives
\[
 C''(u)=\frac{k(b+u)+k(b-u)-k(\delta+u)-k(\delta-u)}{4\pi^2}.
\]
Here \(C'(0)=0\) by evenness. For \(0\le u\le\delta\),
\(b\pm u\in[\pi/2,\pi]\) and \(\delta\pm u\in[0,\pi/2]\).
Each difference \(k(\delta\pm u)-k(b\pm u)\) is therefore
\(\int_\ell^v P'(z)\,dz\) with \(-1\le\ell\le0\le v\le1\).

Use \(n=\lceil D/2\rceil\) Gauss–Legendre nodes on \([\ell,v]\)
and let \(\xi_n<1\) be the largest node on \([-1,1]\).
The positive quadrature weights integrate every polynomial up
to degree \(2n-1\), hence integrate \(P'\) exactly. Each transformed
node is at most \(z_D=(1+\xi_n)/2<1\), since \(\ell\le0\)
and \(v\le1\). The derivative minorant bounds each difference
by \((v-\ell)a e^{az_D}\le2a e^{az_D}\). A constant extraction gives zero deficit. The quadrature identity
follows by dividing a polynomial of degree at most \(2n-1\)
by the monic orthogonal polynomial of degree \(n\), whose \(n\)
distinct zeros lie in \((-1,1)\). Orthogonality eliminates the
quotient term. Interpolating the remainder gives weights
\(\int \ell_j=\int\ell_j^2>0\) using exactness on each squared
Lagrange basis polynomial.

Thus the deficit \(C(0)-C(\delta)\) for either shifted label
is at most \(\delta^2 a e^{az_D}/(2\pi^2)\).
The first label is unshifted, so the sum of the three deficits
is at most \(a e^{az_D}/16\) since \(\delta\le\pi/4\).
It vanishes if both radii lie in \([0,R]\).
With \(t=r^2/2,\ s_0=s^2/2\), the integrated Gaussian factor
is \(d^{-1}e^{-(t+s_0)/d}\,dt\,ds_0\) and
\(a\le(t+s_0)/d\). Keeping half the decay on
\(t+s_0\ge R^2/2\), integrating the remainder over the whole
positive quadrant, and setting \(\eta_D=1-z_D>0\) yields
\[
 \text{extracted aligned interaction}
   -\text{extracted interaction of }A
 \le d\,\eta_D^{-3}\exp[-\eta_D R^2/(4d)].              \tag{FM4}
\]
The common-partition optimization can only reduce the
deficit from this one realization. The right side of (FM4) is
\(o(\sqrt{1-\rho})\) for each fixed \(D\), including \(D=2\)
as in [GAC21](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac8-optimized-monotone-angular-remainder).
Together with (FM1) this proves a strict positive relaxed gain
for every \(\rho\) sufficiently close to one, uniformly over
the allowed choices of \(P\). The onset can depend on \(D\).

## A bounded numerical comparison with shared first moments

For the existing 54-annulus input at \(0.963\), a separate
experiment subtracts the exact shared first-moment loss for the
rank-one minorant of the linear angular extraction in GAC22.
It also subtracts the exact equal-pair *pair* loss from EP2
against a blockwise minorant of the remaining kernel. The second
subtraction uses only the excess exponential factor, so the
same kernel is charged once.

For the rank-one term, use \(\theta(r)=\pi x(r)/2\),
\(\beta=\cos(\theta)/\pi\), and the
\(\operatorname{Gamma}(3/2,1-\rho)\) radial probability measure
\(w\) in \(t=r^2/2\). On equal-pair profiles
[EP1](THREE_CELL_EQUAL_PAIR_ANGULAR_MOMENTS.md#exact-simultaneous-maximization)
reduces the shared objective, before its scalar Gaussian factor,
to maximizing \(6A^2+2B^2\) over
\[
 A=\int\beta\sin\alpha\,dw,\qquad
 B=\int\beta\cos\alpha\,dw,\qquad 0\le\alpha\le\theta.
\]
Maximize the length of \((\sqrt6 A,\sqrt2 B)\) by supporting
unit directions in its positive quadrant. For each direction,
the pointwise maximizer has \(\alpha=\min(\theta,u)\) for a
common angle \(u\). An interior maximizing direction has
\(3A\cos u=B\sin u\). After division by \(\sin u\) the
difference of the two sides is nonincreasing in \(u\). For
a summand with \(\theta\ge u\) the factor is \(2\cos u\),
and for \(\theta<u\) it is
\(3\sin\theta\cot u-\cos\theta\). Thus a scalar bisection,
including saturation at the two ends, computes the shared
value on this mesh.

The run used the existing witness, a fixed random start and
when available the previous rate's optimized witness branch.
It retained exact linear balance constraints in the finite
optimization and checked the analytic gradient against a
balanced finite difference. The gain is evaluated relative to
the simplex with the same aligned truncation as the control.

| Correlation | Largest corrected head gain found, including the simplex |
| --- | ---: |
| \(0.963\) | \(0\) |
| \(0.98\) | \(1.1713\cdot10^{-5}\) |
| \(0.99\) | \(7.3023\cdot10^{-5}\) |
| \(0.995\) | \(8.4066\cdot10^{-5}\) |

These are floating-point trials on a fixed mesh. The zero
entry gives no global optimality bound, and the positive entries
give no counterexamples for actual partitions. The analytic
obstructions (FM3) and (FM4) do not depend on these trials.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/scan_three_cell_shared_first_mode.py
~~~

[Scan](scan_three_cell_shared_first_mode.py)
· [Input profile](three_cell_equal_pair_aligned_inputs.json)
