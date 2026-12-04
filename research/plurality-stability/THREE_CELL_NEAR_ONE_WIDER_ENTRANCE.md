# A wider unpriced entrance and localized binary trace

The regular balanced three-cell simplex uniquely maximizes
Gaussian noise stability in each admissible dimension for
\[
                        1-\tfrac12\,10^{-700}\le r<1 .
\]
This adds \(10^{-368}<e\le10^{-350}\), where
\(e=\sqrt{2(1-r)}\), to the clock-rebudget theorem.
There are two changes in the proof. The first unpriced
packing uses the integrated seam and localized mesoscopic
defect bounds. The bounded chart uses a smaller binary
comparison disk and its local area estimate. The annular
launch and final strict relative comparison are retained.

## Unpriced coarse localization with the integrated seam

Write \(10^{-(n+1)}<e\le10^{-n}\), \(244\le n\le368\),
and keep \(M=10(n+1)\), \(L=4(n+1)\).
Use the unconditional phase density from the first
unpriced entrance. Its proof uses (UR1) and (UR2)
without an alignment assumption.
For its first packing take
\[
  \alpha=1/10,\qquad \xi=6\cdot10^{-7},\qquad
  S_0=9\cdot10^{45},\qquad \ell_{0,u}=5\cdot10^{-59}.
\]
The sharp ternary fit (MQ1)–(MQ3) with the integrated
angular seam applies here. Specifically, set
\(\varepsilon=\xi/256\), \(\lambda=\varepsilon^2/(2\cdot10^{13})\),
\(u=\varepsilon/700000\), and \(w=4\lambda u/25\).
The trace guard and the factorial tail test hold for
\(\delta\le(16S_0)^{-1}\).
On the physical scales used in the first packing, use
the **unpriced** Gaussian comparison (UR3) with
coefficient \(7\cdot10^{19}+67(M+3)\).
At normalized physical length \(16\ell_{0,u}\) it gives
error at most \(\lambda\) for the comparison radius
\(K=2053\). All size and phase-density guards pass with
the new parameters. In particular \(\xi<\alpha^2/16384\)
and \(8\alpha<1\), so the proof that blended centers
cannot have separation in \([eS_0,\ell_{0,u}]\) is unchanged.

Use the same weighted count with \(d\le1\) for an
arbitrary centered reference tripod.
The blend mass bound is
\[
 4(eS_0)^2(1+10^9/\ell_{0,u}^2)+e^3
                                 \ \le\ 1.30\cdot10^{218}e^2+e^3.
\]
Using the clock perimeter density \(40/e\) on this region,
and the same binary and exterior costs, gives
\[
  \mathbb E\Delta\le5e,\qquad
  \mathbb E[P_\gamma(B_0)-P_*]\le5.3\cdot10^{219}e .
\]
Condition on \(\Delta\le1/12\) as in the unpriced
entrance; its probability is at least \(1-60e\).
The conditional means of \(\Delta\) and unbalanced
perimeter excess are at most \(10e\) and
\(1.1\cdot10^{220}e\), respectively.
The latter estimate uses the discarded excess bound
\(-P_*>-1\).
The square repair (EL4) gives an ordinary balanced
partition with mismatch from \(A\) at most \(2\Delta\)
and added perimeter at most \(34\sqrt{\Delta}\).
Apply the deterministic distance estimate (PSR3) on
each good outcome and average, using Jensen's inequality.
The coarse distance is at most
\[
       20e+\sqrt{10^7(1.1\cdot10^{220}e+108\sqrt e)}
                 <10^{-8}\qquad(e\le10^{-244}).
\]
Thus this preliminary localization is available well
past the endpoint needed for the final comparison.

## Second packing at the larger noise

The second packing retains the last integrated seam,
\(S_0=9\cdot10^{45}\), and \(\ell_0=10^{-57}\).
Keep its expected clock excess coefficient
\(1.30\cdot10^{94}\) and the probability allocations
\(100,100,11/10\) for \(\Delta,P_W,Z\).
On \(350\le n\le367\) use the slightly larger clock
weight bound \(W(4\sqrt{n+1})\le10^{n/85}\).
Indeed at \(n=350\), \(4\sqrt{n+1}<79\),
\(W(4\sqrt{n+1})<12000\), and \(12000^{85}<10^{350}\).
The logarithmic derivative is at most
\(1/(2(n+1))+1/(8\sqrt{n+1})<1/85\) thereafter.
The same Gaussian exterior integral bounds the
remaining term in \(\mathbb E P_W\) by one.
Both the three clock probability estimates and the
translation costs therefore hold with \(10^{n/85}\)
in place of \(10^{n/90}\). In the translation costs
this factor is still at most \(10^6\).
Hence the unchanged common-clock calculation gives
\[
       d\le 5\cdot10^{13}e+
                  \sqrt{1.44\cdot10^{101}e(1+10^{123}d)}.
\]
Its right side divided by \(d>0\) decreases with \(d\),
and increases with \(e\) at fixed \(d\).
The directed test at \(e=10^{-350}\) and
\(d=4.05\cdot10^{-125}\) therefore proves
\(d<4.05\cdot10^{-125}\) and \(\sqrt d<6.4\cdot10^{-63}\)
throughout the added interval.

## A binary trace in a smaller comparison disk

The binary mesoscopic fit (FB1) holds with
comparison radius \(K=20\) and
\[
                        \lambda=\varepsilon^2/(3\cdot10^8).
\tag{WT1}
\]
Keep \(0<\varepsilon\le10^{-2}\),
\(w=\lambda/1000\), \(\eta\le\lambda\),
\(\delta\le10^{-6}\lambda\), and its Gaussian seam
tail \(10^5\delta^{-1}\exp[-w^2/(2\delta^2)]\le\lambda/10\).
As in (FB1), only the two labels may occur in the
comparison disk. The conclusion concerns the unit
observation disk.

Use the original two constant fills and the binary
score composition. For the touched cut in \(B_b\)
with \(b\le18\), the nonbinary exterior at distance
at least \(20-b\) costs at most
\(2\pi b^2\delta^{-1}\exp[-(20-b)^2/(2\delta^2)]\).
The extra midpoint tail for the integrated smoothing
on \(B_{16},B_{17}\) is
\(2\pi b^2\delta^{-1}\exp[-1/(2\delta^2)]\).
The seam tail majorant bounds each error by
\(2\pi\cdot18^2\lambda/10^6\).
After dividing the cut by \(c_0=\sqrt{2/\pi}>.79\),
these errors and the tolerance give
\(P_v(B_b)\le\pi(b+1)+2\lambda\) for \(b=16,17\).
Thus \(P_v(B_{16})<54\) and \(P_v(B_{17})<57\).
The smoothing mismatch on \(B_{18}\) is less than
\(160\delta\), by the factor \((12/5)\delta\) times
its touched cut as in (FB1).

Select a trace in \([2,16]\).
The integrals of \(V,U,H,W\) are at most
\(54,160\delta,114w,320w\delta\), respectively,
in the notation of (FB1).
The averaged criterion, with \(\gamma=.01\), is below
\[
                \frac{54+(16080\delta+114w)/\lambda}{14}<3.9.
\]
The trace has at most two jumps, since four confident
changes cost at least \(4(1-2\gamma)>3.9\).
The shell mismatch of the radial continuation is at
most \(4(3.9)w\lambda\). Adding the same chord drift
bound \(300w^2\) gives less than \(16w\lambda\).
The large-offset chord uses only the one-sided test,
exactly as in (FB1). The averaged gluing and near
minimality therefore give gain at most \(100\lambda\)
in all the pinned comparisons. The comparison
radius \(s\) selected in the shell is below 20.

Apply (MQ3) to the wrong-label points in Borel
halfspaces, controlling the defect only on \(B_1\).
The scale factors cancel upon returning from unit
kernel coordinates, exactly as in the local
mesoscopic defect theorem. Each halfspace wrong-label
area is at most \(\sqrt{30800\cdot20\cdot100\lambda}\).
Their sum is strictly below \(\varepsilon\) at (WT1).
The constant and far chord cases use only one such term.
This proves the claimed localized binary fit.
In each binary stress chain with normalization \(4et\),
its old binary-purity window larger than \(80t\)
still contains the whole comparison disk.
The relative two-sided phase depth remains \(\alpha_b=.01\);
the new estimate changes no tolerance \(\xi_b=6\cdot10^{-9}\)
or force-path depth.

## Larger physical chart patches

Take \(\ell_f=1.05\cdot10^{-30}\) and
\(\ell_c=6\cdot10^{-52}\).
The far compact density floor can be raised to
\(2.9\cdot10^{-44}\), by the planar Gaussian density at
radius \(14.028\). All physical buffer inclusions still
hold. The (AA2) far orientation cap now exceeds
\(4.47\cdot10^{-125}\), and its near counterpart exceeds
\(6.55\cdot10^{-125}\). Both dominate the new coarse mismatch.

At the largest far binary scale the physical comparison
length \(4\ell_f/4096\) in (MF8), with \(K=20\), has
normalized tolerance below \(\lambda_b=(\xi_b/16)^2/(3\cdot10^8)\).
The proof uses the same center bound 15 and the small-price
coefficient \(1+67\cdot16\). The binary fits for the near
patch and the annular launch have still smaller physical
lengths. The centered ternary comparison (CT1) gives the
same near chart tolerance with the larger \(\ell_c\),
since all its centers are actual triples within twice
the near depth. The quarter-window support, short force,
and mixed binary–ternary joins continue with the same
scale and depth checks.

Keep the common launch \(R=4.01\cdot10^{210}\).
At this noise, verify the ternary transfer for that
launch directly at size \(16eR\) in (MF8), along with
the trace, seam, and phase-density guards. This replaces
the sufficient numerical restriction \(2eR\le10^{-55}\xi^2\)
in the previous proof; its uses in (CB3) are precisely
the ternary and intermediate binary mesoscopic fits.
Their actual size inequalities pass, as do
\(e(8R+1)(M+2)<10^{-14}\), the short force comparison,
and the dimensionless phase depth.
The phase-density disk has physical radius at most
\(16\alpha eR\), and obeys the required
\((M+2)\)-weighted radius cap.

The physical pivot obeys \(2300\sqrt d<2\cdot10^{-59}\)
and the centered price estimate gives
\(\|\beta\|_2/e<2\cdot10^{-58}\).
Its clipped tail is valid throughout the added range.
The anchored binary slope residual is less than \(10^{-346}\),
still giving the previous short-cut calibration.
Use \(\sqrt{E_{\rm loc}}<10^{-200}\) for the through-crossing
shell. The same price-adjusted pinning and relative
Gaussian variation checks give a linear pinning coefficient
below \(3\cdot10^{-36}\) of its target and an annular error
below \(10^{-230}\) of the squared target. The original
positive quadratic repair budget remains in force.
Thus the final chart and exterior comparisons with their
strict coefficients apply. The stated endpoint and its
uniqueness follow by the same dimension reduction and
balanced low-influence transfer.

[Integrated seam and weighted clocks](THREE_CELL_NEAR_ONE_CLOCK_REBUDGET.md)
· [Unpriced phase-density entrance](THREE_CELL_NEAR_ONE_UNPRICED_ENTRANCE.md)
· [Binary sharp trace](THREE_CELL_NEAR_ONE_FAST_BINARY_FIT.md)
· [Localized defect estimate (MQ3)](THREE_CELL_NEAR_ONE_LOCAL_MESOSCOPIC_DEFECT.md)
· [Centered chart transfer](THREE_CELL_NEAR_ONE_CENTERED_CHART_TRANSFER.md)
· [Directed checker](check_three_cell_near_one_wider_entrance.py)
