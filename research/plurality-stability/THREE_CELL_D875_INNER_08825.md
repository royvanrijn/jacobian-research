# Adaptive radial schedules join the D875 inner comparison through \(.8825\)

For every nonconstant ordinary balanced circular width profile
with fixed D875 moment \(|\beta|\le.028\), its aligned-arc
stability is strictly below the simplex throughout
\([.881,.8825]\). The comparison covers the whole indicated
moment ball on the closed slab. Its proof uses the same fixed
physical moment as the global comparison through \(.881\).
[Left endpoint comparison](THREE_CELL_D875_EXTERIOR_0881.md)

## Local radial schedules in the inner comparison

The relative support test of the previous inner comparison
can retain a different radial coefficient \(c_j\) on each
of finitely many shells. The exact penalty is
\(\int c(t)d_*(t)|p(t)-(1,1,1)/3|^2\,d\nu(t)\), with
\(c(t)=c_j\) on the corresponding shell. The radial Gram
verification uses the reciprocal row of
\((c(t)-t_0)d_*(t)\), with the uniform Laguerre-tail allowance
\(t_0=3/25000\). The moment coefficient and each shell
coefficient are stored as rationals. A shell break at
\(\sqrt t=j/100\) enters the Gram calculation at
\(t=j^2/10000\) and is also an exact panel endpoint of the
angular calculation.

For each panel use the corresponding \(c_j\) before
optimizing the three label widths. In an annulus of
moment amplitudes, the normalized width variable belongs
to a bounded interval. When the lower quadratic coefficient
\(C\) in the width cost changes sign, the upper support
\(P\,y-Cy^2\), with \(P\ge0\), is bounded at the upper end of
that interval if \(C\le0\). On the positive branch the proof
still uses the clipped quadratic maximum. The diagonal
width lattice and the signed small-width expansion therefore
retain finite amplitude clipping even when an adaptive
shell has a larger radial coefficient. The Gaussian tail
uses the coefficient on the last shell.

The numerical search alternates angular-price descent and
a shell adjustment. In the shell step one can hold a
centering vector fixed and replace the exactly centered
Gram by its affine upper in \(1/(c_j-t_0)\), as in the
exterior comparison. For a fixed physical vector \(v\),
\((I-\tau vv^{\mathsf T})^{-1}=I+\lambda vv^{\mathsf T}\), where
\(\lambda=\tau/(1-\tau|v|^2)\). The positive penalty
\(\tau|\beta|^2\) is bounded above by using an affine tangent
to the concave function \(\lambda/(1+\lambda|v|^2)\).
This gives a convex sufficient shell step. The proof
replays the recovered \(\tau\) and exactly centered Gram,
as well as the price inequality. The optimizer only
proposes the input.
[Prior frequency-specific prices](THREE_CELL_D875_MULTIPHASE_INNER.md)
· [Adaptive exterior schedules](THREE_CELL_D875_EXTERIOR_0881.md)

## Exact comparison and joining margins

The small ball \(|\beta|\le.008\) is compared on four
closed rate panels across \([.881,.8825]\). The verified
relative margin there is \(.006\). If \(\beta=0\), the
strict radial compression yields the inequality for every
nonconstant profile.

The endpoint \(.8825\) has the following directed lower
bounds on the deficit divided by \(|\beta|^2\).

| Moment annulus | Relative margin |
| --- | ---: |
| \([.008,.011]\) | \(.031\) |
| \([.0105,.013]\) | \(.008\) |
| \([.0128,.0162]\) | \(.005\) |
| \([.0158,.0184]\) | \(.05\) |
| \([.0182,.0202]\) | \(.034\) |
| \([.020,.0218]\) | \(.025\) |
| \([.0216,.0235]\) | \(.021\) |
| \([.0232,.0255]\) | \(.013\) |
| \([.0253,.028]\) | \(.002\) |

For a profile with nonnegative gain anywhere in the slab,
the fixed fine radial row \(d_*\) at \(.881\) gives
\[
  \int d_*|p-(1,1,1)/3|^2\,d\nu
              \le \frac{.69}{1-.8801}\,|\beta|^2.
\]
Use the angular derivative comparison of the earlier
relative chord with the rate endpoints \(.881,.8825\).
For \(|\beta|\ge.008\), the directed bound on negative
curvature is \(16270|\beta|^2\). The left endpoint relative
reserve is \(.015\) up to \(.016\) and at least \(.0013\)
from \(.016\) through \(.0212\). Pair these with the right
reserves \(.005\) and \(.025\), respectively. Both normalized
chords are strictly negative in the interior, since
\[
   (\sqrt{A}+\sqrt{C})^2>\tfrac{16270}{2}(.8825-.881)^2
   \quad\text{for }(A,C)\in\{(.015,.005),(.0013,.025)\}.
\]
On the added annulus \(.0212<|\beta|\le.028\), use the
\(.881\) exterior reserve \(5\cdot10^{-6}\) and the
nonpositive right upper in the squared-rate comparison.
Its strict interior surplus is greater than
\(2\cdot10^{-6}\). The pointwise endpoint checks give
strictness there too. These comparisons exhaust the claimed
inner region. The [exterior comparison](THREE_CELL_D875_EXTERIOR_08825.md) completes the unrestricted interval.
[Relative curvature derivation](THREE_CELL_D875_RELATIVE_INNER_JOIN.md)
· [Earlier inner seam](THREE_CELL_D875_SEAM_JOIN.md)
· [Directed checker](check_three_cell_d875_inner_08825.py)
· [Exact prices](three_cell_d875_inner_08825.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_inner_08825.py --workers 6
