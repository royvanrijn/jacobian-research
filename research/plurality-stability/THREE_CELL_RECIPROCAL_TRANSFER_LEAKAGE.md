# A direct comparison for reciprocal binary transfers and controlled leakage

Fix a centered planar regular simplex \(T\). Orient coordinates \((z,t)\)
so its outgoing \(1,2\) ray is the positive \(z\) axis and \(T_1\) is
on its positive \(t\) side. Set \(r_0=\sqrt{2\log 2}\). Let \(A\)
be an ordinary balanced partition. Write \(E_+\) and \(E_-\) for the
parts of its \(1\to2\) and \(2\to1\) transfers in the regions
\[
  r_0\le |x|\le R,\qquad z\ge \sqrt3 |t|,\qquad
  t>0 \text{ and } t<0,\ \text{respectively}.
\]
Suppose their masses \(m_\pm=\gamma_2(E_\pm)\) each lie in
\([6/25000,\,1/1000]\). Write \(F\) for the remaining transfer set
and suppose \(F\subset B_J\) up to null sets with \(\gamma_2(F)\le\delta\).
The following guards give strict deficit on the *entire* specified
branch, without point sampling or a score-winner assumption.

| Correlations | \(R\) | \(J\) | \(\delta\) | Directed lower deficit |
|---|---:|---:|---:|---:|
| \([.90,.91]\) | 1.65 | 1.65 | \(1/20000\) | \(>1.96\cdot10^{-7}\) |
| \([.90,.91]\) | 1.70 | 1.70 | \(1/40000\) | \(>9.44\cdot10^{-8}\) |
| \([.90,.92]\) | 1.65 | .81 | \(1/20000\) | \(>8.50\cdot10^{-8}\) |
| \([.90,.95]\) | 1.50 | 1.50 | \(1/40000\) | \(>6.63\cdot10^{-7}\) |
| \([.90,.95]\) | 1.50 | .81 | \(1/20000\) | \(>2.59\cdot10^{-7}\) |

In particular the two outer polar panels from the matched numerical
branch have complete continuous coverage when the main transfers
are restricted to \(B_{1.65}\) on \([.90,.91]\).
Each candidate considered here is at orbit mismatch at least
\(43/100000\), so the conclusion does not use either existing
winner-basin radius. This is a geometric subregion of the distant
candidate body, which remains open as a whole.

## Common regret and interaction comparison

Write \(r\) for the correlation, \(a=.90\), \(b\) for the upper
endpoint in the table, and \(d=1-r^2\). Let \(h=.04\) for
\(R\ge1.65\) and \(h=.05\) for \(R=1.50\). Put
\[
 \begin{split}
 C&=\phi_1(0)\Big[\Phi(R)-
                \Phi\big(\sqrt{r_0^2-h^2}\big)\Big],\\
 c&=\frac1h \Phi\left(\frac{a r_0\sqrt3}{2\sqrt{1-a^2}}\right)
        \left[2\Phi\left(\frac{ah}{\sqrt{1-a^2}}\right)-1\right],\\
 M_b(s)&=\frac{\exp[b s^2/(1+b)]}{1-b^2},
 \qquad S=(m_+^2+m_-^2)^{1/2}.
 \end{split}
\]
For an upper transfer in this sector the reference pair gap at
\((z,t)\) is
\[
 \int_0^\infty [
 \phi_{\sqrt d}(v-rt)-\phi_{\sqrt d}(v+rt)]
           \Phi((rz+v/\sqrt3)/\sqrt d)\,dv .
\]
This follows from the sector description \(t\ge0,\ z\ge-t/\sqrt3\)
and reflection, using independent conditional normal coordinates.
The difference of the densities in the integrand is nonnegative,
so the gap is at least
\(\Phi(rz/\sqrt d)[2\Phi(rt/\sqrt d)-1]\).
The lower transfer has the identical estimate at \(|t|\). Because
\(z\ge r_0\sqrt3/2\) and \(r/\sqrt{1-r^2}\) is increasing, the gap
is at least \(c\min(|t|,h)\), using concavity of
\(2\Phi(a|t|/\sqrt{1-a^2})-1\) for nonnegative depth.

On either oriented side the shallow part \(0<|t|\le s\le h\) has
Gaussian mass at most \(Cs\). Indeed all such points have
\(\sqrt{r_0^2-h^2}\le z\le R\) and their normal marginal density is
at most \(\phi_1(0)\). Layer cake and \(m_\pm\le Ch\) now imply
\[
    2L_r(A;T)\ge \frac c C (m_+^2+m_-^2).
\]
Here the unused regret contribution from \(F\) is nonnegative.

For two points in \(B_s\) the relative Mehler kernel satisfies
\(M_r(x,y)\le M_b(s)\). Its exponent is
\([r(1-r)(|x|^2+|y|^2)-r|x-y|^2]/(2d)\).
Let \(f=1_A-1_T\) as a label vector. Decompose
\(f=f_E+f_F\) by restriction. The two good pieces have opposite
label-difference vectors and the cross interaction is
nonpositive. Thus \(Q_r(f_E)\le2M_b(R)S^2\).
A defect's label-vector norm on \(F\) is \(\sqrt2\);
consequently \(Q_r(f_F)\le2M_b(J)\delta^2\).
The OU quadratic form is positive semidefinite, so the triangle
inequality for its seminorm gives
\[
 Q_r(f)\le2\big(\sqrt{M_b(R)} S+\sqrt{M_b(J)}\delta\big)^2.
\]
Use the exact stability deficit \(2L_r(A;T)-Q_r(f)\) and
\(S\ge S_0=6\sqrt2/25000\). For all five parameter rows the checker
verifies \(1/1000<Ch\) and directly encloses the strict lower bound
\[
 S_0^2\left[
 \frac c C-2\left(\sqrt{M_b(R)}
                 +\sqrt{M_b(J)}\frac{\delta}{S_0}\right)^2
 \right].
\]
Since its bracket is positive, it also bounds the deficit when
\(S>S_0\). No assumptions on the shape, exact position or
reflection symmetry of the two reciprocal transfers are needed.

## Orbit distance

Let \(A^E\) retain only the main two transfers and agree with
\(T\) elsewhere. It need not be balanced for this distance
argument. Its orbit mismatch to \(T\) is \(m_++m_-\).
To see that no alternative label orientation has smaller
mismatch, any improving alternative must be within
\(2(m_++m_-)\le.004\) of \(T\) by triangle inequality.
A regular fan with this mismatch to \(T\) has a common boundary
rotation \(|\alpha|<\pi/6\) and the label matching that identifies
the main overlap of each reference sector, since all other
label matchings disagree on at least one overlap of angular
length at least \(\pi/2\).
This aligned rotation differs from \(T\) on three strips of
angular length \(|\alpha|\), all on corresponding sides of the
three rays. At most one such strip meets the main transfer cone.
Their total Gaussian mass is \(3|\alpha|/(2\pi)\), and the main
transfers overlap them by at most \(|\alpha|/(2\pi)\).
The rotated mismatch is therefore at least
\(m_++m_-+|\alpha|/(2\pi)\), a contradiction to improvement.
For an explanation of the orientation restriction, first
represent any rotated or reflected simplex with a rotation of
its unlabelled fan by \(|\alpha|\le\pi/3\).
For this fan even the best label matching has mismatch at
least \(3|\alpha|/(2\pi)\), by bounding each overlap by
\(2\pi/3-|\alpha|\).
Finally \(\gamma_2(A\ne A^E)\le\delta\), so its orbit distance
is at least \(m_++m_--\delta\ge43/100000\).

## Verification

Run the [scalar checker](check_three_cell_reciprocal_transfer_leakage.py) in python-flint. It performs
directed interval arithmetic only, using rational parameters.
The separate finite-projection LP pilot is floating-point
reconnaissance. Its kernel integrals and stationarity rows
are unnecessary for the theorem above.

## Matched panel tests for the remaining branch

At \(r=.90\), the numerical pilot fixes \(m_+=m_-=1/4000\)
and uses the same local assignment probabilities and pair
products for weighted stability, actual score rows and
the volume-preserving flow equations. It splits the paired
polar sectors and the two spectator collars into atoms and
tests radii \(1.65,2.4,6\), two quadrature orders and three
collar mass allowances. The objective uses the Gaussian
pair interaction and regret on the same assignment. As a
control, each pure-region score probe is retained without
the winner inequalities on the transferred atoms.

The transferred-atom winner rows make all 18 numerical
models infeasible. Pure-region score probes alone leave
the numerical objectives unchanged. Flow alone makes the
six zero-leakage models infeasible, gives 11 feasible solves
and one solver failure at positive leakage. Solving with
both families gives 15 infeasibility flags and three solver
failures. The retained failures count as unresolved.

A separate control charges within-atom kernel ranges and
uses a pointwise regret bound. At radius \(1.65\) this
numerical comparison is already negative, consistent with the
directed continuous result. At radius \(2.4\) and quadrature
order nine, the no-leakage fixed-atom model gives adverse
value \(-4.91\cdot10^{-6}\), while the continuous range
model with conditional Gaussian caps gives
\(3.29\cdot10^{-6}\). At radius six these are
\(-4.58\cdot10^{-6}\) and \(3.69\cdot10^{-4}\).
The largest live positive pair in the latter control is
attached to the radial interval \([3.2,4.2]\). A directed
upgrade there needs shared normal or radial moments inside
the atoms to tie the interaction to the precise regret
and transferred score. These numerical tests supply no
additional continuous exclusion.

[Matched panel model](three_cell_flow_joint_pilot.py) ·
[Floating-point receipt](three_cell_flow_joint_pilot_verification.json)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/three_cell_flow_joint_pilot.py --degrees 5 9 --leakage 0 0.0001 0.01 --radius 1.65 2.4 6 --output /tmp/three-cell-flow-joint.json
~~~
