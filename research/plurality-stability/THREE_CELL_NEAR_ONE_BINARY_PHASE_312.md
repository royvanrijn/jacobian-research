# Far phase depth from binary fits

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-624}\le r<1 .
\]
This covers \(10^{-368}<e\le10^{-312}\), where
\(e=\sqrt{2(1-r)}\). The short launch and the long far force comparison
are retained. Binary fitting at actual ties strengthens the coarse
phase depth on the far chart.

## Refined coarse winner-set inclusion

Work after centering and aligning the Gaussian simplex \(T\).
Write \(d=\gamma_2(A\ne T)\). At the far chart and its buffers
use a first, coarse winner-set test with physical depth
\(D=10^{-20}\). The phase lemma (DP2) gives this test whenever
\(d<(2.9\cdot10^{-44})D^2/16384\), using the density in
\(B_{14.028}\). This holds for the orbit distance obtained below.
Thus every active tie of radius at least \(1/2\) in
\(B_{14.027}\) lies within \(D\) of its reference supporting line
and has positive outgoing coordinate more than \(.49\).
In the neighborhood of that tie of physical radius
\(20d_f+4D\), where \(d_f=1.2\cdot10^{-30}\), the reference
is a binary halfplane and the actual spectator is absent.
This follows from the reference sector separation and the
coarse \(D\)-test. All balls needed for the tighter comparison at a
tie, including its thickness \(20d_f\), fit inside the density buffer.

Fix such a tie \(x\), and take the binary fit (WT1) with
\(t=d_f/(4e)\). Its physical observation radius is \(4et=d_f\),
the lower noise-coordinate scale exceeds \(S_b=10^{52}\), and
its physical transfer width is smaller than the largest binary
width \(4\ell_f/4096\) in the long force comparison. Use the same
parameters \(\xi_b=10^{-6}\), \(\alpha_b=.129\) and local
phase inclusion as for the binary cuts. The line of the binary fit
lies within physical distance \(\alpha_b d_f/4\) of \(x\).
The ordinary profile mismatch with this fit is at most
\(\xi_b d_f^2/16\) on the observation disk. Thus each true phase
has physical area greater than
\[
    \left(\frac{\pi}{2}-\frac{\alpha_b}{2}
                    -\frac{\xi_b}{16}\right)d_f^2
       >\frac75 d_f^2
\]
on \(B_{d_f}(x)\). Here the area of each missing portion of a
centered halfdisk from shifting the model line is bounded by the
width of the shift times the maximum chord length \(2d_f\).

If \(x\) has unsigned reference normal distance greater than
\(d_f\), the observation disk belongs to just one reference
phase, so the other actual phase gives
\[
                     d>(2.9\cdot10^{-44})(7/5)d_f^2.
\]
The right side exceeds \(5.84\cdot10^{-104}\).
The coarse orbit bound below contradicts this inequality.
Consequently all far ties in the indicated buffer have reference
normal distance at most \(d_f\).

For every relevant point in \(B_{14.0265}\) beyond \(d_f\) on
one side of the supporting line, extend its normal coordinate
on that side to distance \(2D\) if necessary. The segment
lies in \(B_{14.027}\), omits the spectator, and stays at
reference normal distance greater than \(d_f\). There are
no active ties along it, so its label is the strict label at
the large-depth endpoint. This proves purity beyond \(d_f\)
on each reference side, uniformly in the needed far collar.
It also gives the reverse depth transfer used in the force
path argument. An actual ball of depth \(a\) in one label would
otherwise meet the opposite reference halfplane beyond \(d_f\)
by moving along its normal. Thus its center has reference
depth at least \(a-d_f\). The buffers include all the joining
segments and their depth neighborhoods at \(x\) and at nearby ties.
The comparison proves the same two-sided phase depth as before,
with the weaker orbit-distance requirement \(d<(2.9\cdot10^{-44})
(7/5)d_f^2\).

## Composition at the larger noise

Keep the first packing, second packing length \(8\cdot10^{-50}\),
and the common clock allocations. Use \(W(4\sqrt{n+1})\le10^{n/76}\)
from \(n=312\), by the same weight derivative test, and
\(10^{n/76}<10^6\) for \(312\le n\le367\).
The pre-Young inequality retains its previous constants:
\[
 d\le 5\cdot10^{13}e+
       \sqrt{1.44\cdot10^{101}e(1+1.6\cdot10^{107}d)}.
\]
At \(e=10^{-312}\) and \(d_*=2.4\cdot10^{-104}\)
the right side is strictly below \(d_*\). Monotonicity then
gives \(d<d_*\) and \(\sqrt d<1.55\cdot10^{-52}\)
throughout the added range. The centered translation score
bound gives \(\|\beta\|_2/e<3\cdot10^{-48}\) and pivot
less than \(4\cdot10^{-49}\).

Use \(\ell_c=2\cdot10^{-41}\) for the centered chart
and the ordinary near phase test there. The far fit scale
\(\ell_f=3.1\cdot10^{-26}\), cut half-length \(57t/100\),
and phase depth \(d_f\) are unchanged. Use the improved
far phase test just proved. Increase the far orientation
disk to \(L=2\cdot10^{-24}\). Its area orientation floor
exceeds \(6.49\cdot10^{-104}\); the longer force
comparison with \(R_f=2L/e\) still gives oriented-normal
differences \(<10^{-14}\). The target angular and depth
assumptions of the final physical chart therefore hold.

The short launch remains \(R=4.01\cdot10^{175}\),
with observation radius \(10^{175}\) and centered ternary
onset \(10^{165}\). Its apex-centered (CT1) multiplier,
and the multiplier in the larger central patch, are still
below \(10^{-24}\) with the new centered prices. The pinned
linear coefficient stays below \(10^{-38}\) times its target,
and the annular term is below \(10^{-180}\) times the squared target.
The weighted exterior confinement and both strict comparison
coefficients apply. This proves the claimed optimality and
uniqueness, preserving the scope of the dimension reduction
and balanced voting consequence.

[Short launch](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_317.md)
· [Long force comparison](THREE_CELL_NEAR_ONE_LONG_FORCE_COLLAR_324.md)
· [Localized binary fit (WT1)](THREE_CELL_NEAR_ONE_WIDER_ENTRANCE.md)
· [Directed checker](check_three_cell_near_one_binary_phase_312.py)
