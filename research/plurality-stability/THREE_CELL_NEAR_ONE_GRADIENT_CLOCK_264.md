# Local disagreement in score-clock rounding

Bounding the score-clock rounding cost on each packed blend disk by
local disagreement changes its scaling from area divided by the noise
length to radius. With the fitted-sector count below, this gives the
pre-Young orbit-distance estimate used at the entrance to the
[near-one chart](THREE_CELL_NEAR_ONE_WIDE_PHASE_262.md).

## Disagreement bound for the rounded gradients

After the first unpriced entrance, the actual balanced maximizer
\(A\) has mismatch \(d<10^{-8}\) from a centered simplex \(T\).
For \(10^{-(n+1)}<e\le10^{-n}\), \(262\le n\le367\), take
\[
s=\sqrt r,\qquad h=e/\sqrt2,\qquad c=sx,\qquad
u_i(x)=\int\phi^{(2)}(z)1_{A_i}(c+hz)\,dz .
\]
Use the original clipping threshold \(\eta=e^4\), \(v_i=F(u_i)\),
\(a_i=(v_i-F(\eta))_+\), \(Z=\sum_i a_i\), and \(q_i=a_i/Z\).
Here \(F\) is the function of (CSP1), with \(\sup F'\le6/5\),
and \(Z\ge1/4\). The common-clock perimeter density on the
part where all three labels are active is at most
\(\sum_i|\nabla q_i|\). Its integral on a measurable subset
is estimated by the localized coarea argument in (CSP5).
The same domination holds for the limiting clipped fields
by the positive Lipschitz approximation in the packed rounding proof.

At almost every \(c\), the ordinary labels give
\[
 \begin{split}
 \sum_i|\nabla u_i(x)|
 &\le \frac{s}{h}\sum_i
    \int |z|\,\phi^{(2)}(z)
           |1_{A_i}(c+hz)-1_{A_i}(c)|\,dz\\
 &=\frac{2s}{h}\int |z|\phi^{(2)}(z)
           1_{\{A(c+hz)\ne A(c)\}}\,dz .
 \end{split}
\]
The subtraction uses the zero mean of \(z\).
Also \(\sum_i|\nabla q_i|\le(2/Z)\sum_i|\nabla v_i|\).
Under \(y=c+hz\) the planar kernel ratio from standard
deviation \(h\) to standard deviation \(e\) is
\(2\exp(-|z|^2/4)\). The elementary bound
\(v e^{-v^2/4}\le1\) for \(v\ge0\) follows from
\(v\le1+v^2/4\le e^{v^2/4}\). With \(s/h\le2/e\), this gives
\[
 \sum_i|\nabla q_i(x)|\le \frac{76.8}{e}
       \int G_e(c-y)1_{\{A(c)\ne A(y)\}}\,dy ,
\]
where \(G_e\) is the planar Gaussian density of standard deviation
\(e\). This estimate uses the actual ordinary partition at both
endpoints.

Take a selected packed center \(c_j\) and a disk of radius
\(a=eS_0\) in the \(c\)-coordinates, with \(S_0=9\cdot10^{45}\).
The transformation \(x=c/s\) has Jacobian \(s^{-2}\le2\).
Also \(\phi^{(2)}(c/s)\le\phi^{(2)}(c)\le2\phi^{(2)}(c_j)\)
on the disk. In the coordinates \(c=c_j+eX\),
the unweighted integral on the right, integrated over \(c\) in the
disk, is \(e^2\Xi_{S_0}\). The one-endpoint disagreement bound
\(\Xi_{S_0}\le40S_0\) applies here with all three labels. Its proof
uses only the one-label fill and the weighted local comparison
(SL4), as stated in the proof of (JD4). In particular the price
in this application can use the coarse bound \(2.56\cdot10^9e\)
in (SL4), independent of the improved orbit bound we seek.
At the maximal center radius \(M=10(n+1)\),
\(a(M+2)<10^{-14}\). The linear price and quadratic volume-repair
terms in the one-label filling estimate sum to less than \(S_0\).
These claims use respectively \(eS_0=a\) and \(e^3 S_0^3=a^3\)
after division by \(S_0\), and are checked at the largest \(e\).
Thus the expected clock perimeter in the preimage of this
disk, restricted to the blend region, is at most
\[
             \frac{4\cdot76.8}{e}\phi^{(2)}(c_j)e^2\,40S_0
                       <12500\,a\,\phi^{(2)}(c_j).
\]

## Charge the packed weights using fitted sectors

Use the second-packing length \(\ell_0=8\cdot10^{-50}\),
\(\alpha=1/10\), \(\xi=6\cdot10^{-7}\), and the previous
integrated seam. The fitted models with error at most
\(\xi t^2\) are available at all physical scales
\(eS_0\le t\le\ell_0\), by the same direct transfer as before.
The blend centers in \(B_M\) admit a maximal
\(\ell_0\)-separated set, and the \(a\)-disks centered at its
points cover the blend centers by the old separation argument.
This uses the score witnesses at physical distance at most
\(eL\), \(L=4(n+1)\), and \(S_0>L/\alpha\).

The selected center set has at most one point of radius
\(<\ell_0/4\). Its Gaussian weight is below one.
For any other selected point \(c_j\), some reference phase is at
distance at least \(\ell_0/8\). Use the model at scale
\(t=\ell_0/16\) centered at \(c_j\). The blend witnesses of
all three labels are within \(eL<t/200\).
Each witness is within distance \(\alpha t\) of its model
phase by the original phase-density implication. All three
model labels therefore occur, the model is a tripod, and the
apex is within \(2(\alpha t+eL)<.21t\) of \(c_j\).
Hence \(B_t(c_j)\) contains the disk of radius \(.79t\)
about the apex. The actual phase corresponding to the
distant reference phase occupies at least
\[
             \left(\frac{\pi}{3}(.79)^2-\xi\right)t^2
                      > .65 t^2
\]
there. This whole phase contribution is mismatch. The test
disks \(B_t(c_j)\) are disjoint, and the Gaussian density on
one is at least half the center density. Summing yields
\[
     \sum_j\phi^{(2)}(c_j)
       \le 1+\frac{800}{\ell_0^2}d
       = 1+1.25\cdot10^{101}d .
\]
The finite packing bound uses only fitted sectors and disjoint tests.
It allows disconnected or additional blend clusters.

## Balance and refine the orbit distance

The in-ball expected blend cost is bounded by the disk estimate
and the sum of weights above. The exterior \(B_M^c\) still has
mass at most \(e^3\), where the old uniform bound \(40/e\) applies.
The binary clock cost and the sharp upper bound
\(\mathcal P_F(A)\le P_\gamma(T)\) are unchanged.
If \(B_0\) is the first clock realization,
\(\Delta=d(A,B_0)\), and \(Z_{\rm per}=P_\gamma(B_0)-P_\gamma(T)+200\Delta\),
it follows that
\[
 \mathbb E\Delta\le5e,\qquad
 \mathbb E Z_{\rm per}\le 1.13\cdot10^{50}e(1+1.25\cdot10^{101}d).
\]
Here \(12500 S_0=1.125\cdot10^{50}\). The other terms use
the same binary, tail, clipping and mismatch budgets as the
common-clock proof. By (PSR5), \(Z_{\rm per}\ge0\).
This expected excess is below \(1/2\) even at the initial \(d<10^{-8}\).

For the weighted perimeter use \(W(4\sqrt{n+1})\le10^{n/64}\).
It follows at \(n=262\) from \(4\sqrt{263}<79\),
\(W(79)<12000\), and \(12000^{64}<10^{262}\).
The logarithmic derivative is at most
\(1/(2(n+1))+1/(8\sqrt{n+1})<1/64\) thereafter.
The exterior weighted Gaussian integral is still below one
after the uniform \(40/e\) bound. Thus the same three clock
allocations \(100,100,11/10\) and the exactly balancing
translation apply. The translation costs use \(10^{n/64}<10^6\)
through \(n=367\). The resulting balanced \(B\) has
\[
 P_\gamma(B)-P_\gamma(T)\le
       1.25\cdot10^{50}e(1+1.25\cdot10^{101}d),
          \qquad d(A,B)\le5\cdot10^{13}e .
\]
By (PSR3) the pre-Young inequality is
\[
 d\le 5\cdot10^{13}e+
       \sqrt{1.25\cdot10^{57}e(1+1.25\cdot10^{101}d)}.
\]
The ratio of the right side to \(d>0\) decreases with \(d\) at
fixed \(e\), and the right side increases in \(e\) for fixed \(d\).
At \(e=10^{-262}\) the directed check at
\(d_*=3.63\cdot10^{-103}\) gives \(d<d_*\).
[Short binary phase and force chart](THREE_CELL_NEAR_ONE_BINARY_PHASE_312.md)
· [Packed clocks (PSR2)–(PSR3)](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md)
· [One-endpoint cut bound](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md#explicit-stress-comparison-between-two-cuts)
· [Local mesoscopic defect (MQ3)](THREE_CELL_NEAR_ONE_LOCAL_MESOSCOPIC_DEFECT.md)
· [Directed checker](check_three_cell_near_one_wide_phase_262.py)
