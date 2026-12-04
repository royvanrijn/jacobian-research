# Gaussian stability for polar partitions with wider angular variation

Let \(9/10\le r\le91/100\) and \(d=1-r^2\).
Suppose a balanced planar partition has just three cyclically labeled
arcs on almost every circle outside \(B_{q_0\sqrt d}\). Relative
to the three rays of a centered labeled regular simplex \(T\),
assume the three boundary angles admit lifts whose displacements,
over all three rays and almost every radius, lie in one interval
of length \(W\). The assignment on the central disk is arbitrary.
Either row of the table suffices for strict simplex comparison.
Equality holds only for a rotation of \(T\) up to null sets.

| Standardized central radius \(q_0\) | Angular spread \(W\) in radians | Finite spectral upper bound | Full mixed probe square |
|---:|---:|---:|---:|
| \(1/20\) | \(13/20\) | \(.991\) | \(.0082\) |
| \(3/100\) | \(39/50\) | \(.9955\) | \(.0031\) |

In particular the angular assumption holds when every exterior
angle is within \(W/2\) of its own reference ray. The comparison
applies whenever this geometry has been established.
For example, rotate the reference by \(13/40\) on the disk of
Gaussian mass one half and by \(-13/40\) outside that disk.
The resulting balanced partition is in the first row and has
mismatch \(39/(80\pi)\) from the simplex orbit. The mismatch is
the average of the two circular mismatches. The triangle inequality
bounds it below by half the mismatch between the two rotations,
and the unrotated reference attains that lower bound.
[Smaller chart for nearby maximizers](THREE_CELL_POLAR_INTERFACE_COMPARISON.md)

## Retaining the central reference interaction

Write \(x=R/\sqrt d\) for standardized radius.
The conditional and ordinary radial probabilities in this variable
are
\[
           d\nu=x e^{-x^2/2}\,dx,\qquad d\mu=d\,x e^{-d x^2/2}\,dx .
\]
Let \(I=[q_0,\infty)\). Rotate the reference by the mean angular
displacement over the three rays and \(\mu|_I\), normalized to a
probability on \(I\). Write \(2\pi w_e(x)\) for the displacement
of ray \(e\) after this rotation. Then
\(\sum_e\int_I w_e\,d\mu=0\), and zero belongs to the closed
interval spanned by the displacements. In particular every
difference of two displacements, including differences against a
fixed zero central displacement, has magnitude at most
\(W\). The three transferred angular intervals are disjoint,
since \(2W<2\pi/3\).

Move the exterior rays by the angle \(\tau\,2\pi w_e\) at
parameter \(0\le\tau\le1\), keeping the reference sectors fixed on
the central disk. The first derivative of stability at
\(\tau=0\) vanishes by reflection of each reference pair.
In the exact angular Hessian (PH1) the central radii have
\(w_e=0\). Thus the central reference interaction contributes
to the diagonal through the same same-ray and different-ray
kernels used for the exterior. It can be retained as a favorable
term. The off-diagonal operator still acts only on \(I\).

Use \(a=9/10\), \(b=91/100\), \(k=axy\), \(k'=bxy\),
and \(\tau_0=1/(2W)\). For the two time-integrated factors
relative to \(d\,\nu\otimes\nu\) use the lower same-ray factor
and upper different-ray factor
\[
 \begin{split}
 \mathcal A(k)&=\int_0^1(1-\tau)e^{k(1-W^2\tau^2/2)}\,d\tau,\\
 \mathcal B(k,k')&=
 \int_0^{\tau_0}(1-\tau)e^{k(-1/2+W\tau)}\,d\tau+
 \int_{\tau_0}^1(1-\tau)e^{k'(-1/2+W\tau)}\,d\tau .
 \end{split}                                                    \tag{WP1}
\]
For the lower factor use \(\cos u\ge1-u^2/2\), and then
\(r\ge a\) since \(1-W^2\tau^2/2>0\). For the upper factor,
the shortest angular difference between distinct reference rays
after displacement is at least \(2\pi/3-W\tau\).
The cosine at that angle is at most \(-1/2+W\tau\) by the unit
Lipschitz bound. When the upper exponent is negative use
\(r\ge a\), and in the positive part use \(r\le b\).
The factors satisfy \(\mathcal A\ge\mathcal B\), since
\[
  \mathcal A\ge\tfrac12 e^{(1-W^2/2)k},\quad
  \mathcal B\le \tfrac12 e^{(b/a)(W-1/2)k},\quad
  1-W^2/2>(b/a)(W-1/2).
\]

Denote the corresponding kernels on \(L^2(\nu|_I)\) by \(A,B\).
The normalized comparison uses a row multiplier
\(D(x)\) bounded above by \(\int_{[0,\infty)}(A-B)(x,y)d\nu(y)\).
Here \(A,B\) in the row integral have the same factors on the
central range as on \(I\). Apply (PH1) with zero central
displacements and use the cyclic jump inner products
\(v_e\cdot v_f=3\,1_{\{e=f\}}-1\).
Dividing the angular Hessian bound by \(4d\) gives the common
radial quadratic form \(-D+(A-B)\) on the mean-zero
common component, and \(-D+(A+B/2)\) on each of the two centered
label components. No differentiability of the angle functions in
radius is needed. The derivative in \(\tau\) is justified by
the integrable bound \(d\,e^{rxy}\,d\nu(x)d\nu(y)\) for \(r<1\).

## The arbitrary central change

Let \(f=1_A\), \(f_T=1_T\), and
\(g=(f-f_T)1_{B_\delta}\) in the rotated reference.
Write \(m=\gamma_2((A\ne T)\cap B_\delta)\). The reference score
regret on the disk is \(L_{\rm in}=-\langle g,T_r f_T\rangle\).
The origin derivative of a pair score in its positive normal
direction is \(3r/(2\sqrt{2\pi d})\). Its Hessian norm is at
most \(r^2/d\) by the conditional Gaussian derivative formula
and \(\mathbb E|Z^2-1|<1\) for a standard scalar Gaussian.
Consequently the score contrast at a transfer of depth \(t\)
is at least \(t\,\ell_r/\sqrt d\), where
\[
                     \ell_r=\frac{3r}{2\sqrt{2\pi}}-r^2q_0>0 .
\]
Indeed the reference contrast vanishes on the supporting line,
and the entire perpendicular segment back to that line stays
inside \(B_\delta\).

Keep the half-ray restriction when measuring the shallow transfers.
In reference coordinates \((z,t)\) for an ordered pair, the
source sector has \(t\ge0\), \(z\ge-t/\sqrt3\). On a central
fiber of depth \(t\) the allowable interval in \(z\) has length
at most \(\sqrt{\delta^2-t^2}+t/\sqrt3\le2\delta/\sqrt3\).
Thus the Gaussian mass of all six ordered transfers of
depth at most \(h\) is bounded by \(2\sqrt3\,\delta h/\pi\).
Layer cake yields
\[
               2L_{\rm in}\ \ge\
                 \frac{\pi\ell_r}{2\sqrt3\,d q_0}\,m^2 .
                                                                  \tag{WP2}
\]
For \(m=0\) the inequality holds with equality.

Put \(a_e=\int_I w_e\,d\mu\) and \(b_e=\int_I w_e\,d\nu\).
Balance gives \(\int g\,d\gamma_2=-\sum_e v_e a_e\), so
\(3\sum a_e^2\le2m^2\). The central quadratic term
\(\langle g,T_r g\rangle\) is at most \(3\|a\|^2/d+E_rm^2\), with
\[
                  E_r=\frac2d\big(e^{(r+r^2)q_0^2}-1\big).
\]
To see this, replace the Mehler kernel relative to \(\gamma_2\)
on \(B_\delta^2\) by its value \(1/d\) at zero. Its absolute
relative error there is at most \(e^{(r+r^2)q_0^2}-1\),
and each transfer has label-vector norm \(\sqrt2\).

Let \(f_{\rm ray}\) have the exterior arcs of \(A\) and the
central reference sectors, so \(f=f_{\rm ray}+g\). In the
mixed term \(2\langle g,T_r(f_{\rm ray}-f_T)\rangle\)
freeze the kernel's central argument at zero. The resulting signed
contribution is \(-6a\cdot b\). Here the sign uses the exact
central mass identity and \(\sum_e a_e=0\).
The remaining absolute error is at most \(4mX\), where
\[
                       X=\int_I H_r(x)\sum_e |w_e(x)|\,d\nu(x),
      \qquad H_r(x)=e^{r q_0 x}-1+r^2q_0^2/2 .
\]
Indeed \(H_r\) bounds the kernel's relative change when its
central argument ranges over \(B_\delta\). The disjoint exterior
transfer intervals have total angular masses \(\sum_e|w_e|\).
Use \(4mX\le4m^2+X^2\) and
\[
                    X^2\le 3\,\big\|H_r/\sqrt{dD}\big\|_{L^2(\nu)}^2
                                 \sum_e\big\|\sqrt{dD}\, w_e\big\|_{L^2(\nu)}^2 .
\]
Subtract the first-order central regret \(2L_{\rm in}\) in the
stability identity. Its remaining quadratic margin in \(m\) is used
through \(3\|a\|^2\le2m^2\), keeping \(m^2/100\) in reserve.

## Directed radial proof

In \(L^2(\nu|_I)\) define the mass probes
\[
                \mathfrak a=(d\mu/d\nu)/\sqrt{dD},\qquad
                \mathfrak b=1/\sqrt{dD}.
\]
The two normalized symmetric matrices to bound are the discretizations
of the operators
\[
 \begin{split}
 C_0 &=
   D^{-1/2}(A-B)D^{-1/2}-2\mathfrak a\otimes\mathfrak a,\\
 C_1 &=
   D^{-1/2}(A+B/2)D^{-1/2}
   +\frac{3/d-(3/2)c_r}{4}\mathfrak a\otimes\mathfrak a
   -\frac34(\mathfrak a\otimes\mathfrak b+\mathfrak b\otimes\mathfrak a),\\
 c_r&=\frac{\pi\ell_r}{2\sqrt3\,d q_0}-E_r-4-\frac1{100}.
 \end{split}
\]
For \(C_0\) the rank correction vanishes in the common mean-zero
gauge. It permits an unconstrained operator check. The coefficient
on \(\mathfrak a\otimes\mathfrak a\) in \(C_1\) is negative
over the band.

For the bounded portion \(q_0\le x,y\le70\), use the exact
standardized-radius panels of the checker. On a panel product
evaluate \(\mathcal A\) and the negative-exponent part of
\(\mathcal B\) at the lower endpoints, and the positive-exponent
part of \(\mathcal B\) at the upper endpoints. This gives
constant kernel enclosures on each product. The formulas use
the exact integral of \((1-\tau)e^{\alpha+\beta\tau}\).
On the row for \(x\le70\) also include eleven central panels of
equal width \(q_0/12\), starting at \(q_0/12\). The first central
panel and the source tail past 70 can be discarded since their
row differences are nonnegative. For \(x>70\) retain the
continuous factors in (WP1).

The normalization, panel mass probes and common-mode correction
use the calculations of the
[directed narrow angular comparison](THREE_CELL_POLAR_INTERFACE_COMPARISON.md#directed-verification-of-the-full-angular-comparison).
The residual of the ordinary mass probe lies in a single
orthogonal direction whose norm is bounded by a sum of panel
range variances. The \(\nu\)-mass probe is panel-constant.
Drop the negative diagonal term on that single extra direction
and check the resulting affine matrix at both endpoints of the
norm range. Each of the 100 rate slabs of width \(1/10000\)
uses the low-rate lower bound and high-rate upper bound in
(WP2) and in \(E_r\). The probe errors are bounded by their
derivatives in \(r\), and each rank correction is enclosed with
those same vector errors.

The finite matrix certificates use triangular binary64 factors.
The checker bounds assembly error in operator norm by \(10^{-9}\)
using checked outward scalar conversions. Each assembled entry
uses fewer than 16 operations with intermediates bounded by 100.
After summing such errors over an entire row on the retained grid
the enclosure allows additional slack. For the residual of each
factor, a length-\(n\) dot product costs at most
\(9n\gamma_n\), where \(\gamma_n=n2^{-52}/(1-n2^{-52})\);
the two subtractions and the maximum row sum contribute within
the stated \(100n^3 2^{-52}\) allowance. These bounds verify the
residual of the proposed factor and yield the finite upper
eigenvalue bounds in the table for both operators.

On a finite panel the replay bounds \(D(x)\) below by
\(e^{a^2x^2/2}\min(x,1)/6250\) using its two endpoints.
For the continuous row \(x>70\) retain
\(y\in[ax-1,ax+1]\). Writing \(F(g)=\int_0^1(1-\tau)e^{-g\tau^2}\,d\tau\)
with \(g=kW^2/2\), the difference after factoring out \(e^k\)
is at least \(F(g)(1-e^{-3k/10})\), by the upper bound on
\(\mathcal B\). The same elementary bound
\(F(g)\ge9/(32(1+\sqrt g))\) and the guard
\(\sqrt g\le .57 x\) yield \(D(x)\ge e^{a^2x^2/2}/2\) in the tail.
Use \(\mathcal A+\mathcal B/2\le(3/4)e^k\) in the
Hilbert–Schmidt integral of the narrow comparison with the weaker
finite row denominator \(6250\). The replay verifies that the
tail operator error is below \(10^{-6}\), the tail probe norms
below \(10^{-30}\), and the associated rank error below
\(10^{-6}\). The final column of the table bounds the mixed probe square
including its tail. In either row its weight \(3/4\), the finite
eigenvalue bound and the combined tail allowance \(2\cdot10^{-6}\)
sum to less than \(.998\).
The deficit is positive when there is any nonzero exterior
displacement in the centered rotation gauge, or when \(m>0\).
The only equality case has both quantities zero and is the
rotated reference.

[Directed replay](check_three_cell_wide_polar_comparison.py)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_wide_polar_comparison.py
~~~
