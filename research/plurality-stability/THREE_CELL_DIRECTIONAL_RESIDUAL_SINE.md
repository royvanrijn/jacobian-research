# Directional residual prices for the signed angular comparison

Use the notation of SM1--SM2. Write \(a\in\mathbb R^3\)
for the modal coordinates, with \(|a|=A\). Let \(P\) project off
the balance and modal directions. Put
\[
 G=BPB^\top,\qquad
 S=\alpha I-G,\qquad
 x=S^{-1}\beta,\qquad
 g=\varphi+PB^\top x,\qquad W_i=z_i-a_i g .
\]
Then each \(W_i\in\operatorname{ran}P\). The exact version of SM2
is
\[
 \|Bz\|^2-\alpha\|z\|^2
   = UA^2-\sum_i\langle W_i,(\alpha I-PB^\top BP)W_i\rangle .
\]
For \(0\le\delta<\alpha-\|G\|\), take
\(S_\delta=(\alpha-\delta)I-G\succ0\).
For any finite vectors \(Y_i\) the omitted complementary quadratic
satisfies
\[
\begin{split}
 -\|W_i\|^2_{\alpha I-PB^\top BP}
 \ \le\ {}&
 -\delta\|W_i\|^2 -2\langle Y_i,Bz_i\rangle\\
 &+2a_i\langle Y_i,\beta+Gx\rangle
   +Y_i^\top G S_\delta^{-1}Y_i .
\end{split}
\tag{DRS1}
\]
Indeed \(L=(\alpha-\delta)I-PB^\top BP\) is strictly positive.
Complete the square using
\(-\langle W,LW\rangle\le\langle h,L^{-1}h\rangle-2\langle h,W\rangle\)
and \(h=PB^\top Y_i\). The identity
\(L PB^\top=PB^\top S_\delta\) shows that the constant is
\(Y_i^\top G S_\delta^{-1}Y_i\). Since \(W_i\in\operatorname{ran}P\),
\(\langle PB^\top Y_i,W_i\rangle=\langle Y_i,Bz_i-a_i Bg\rangle\)
and \(Bg=\beta+Gx\).

In the signed blend the changes to the support are a polynomial
price field, a linear function of \(a\) and a constant for each fixed
\(Y\), divided by the positive blend scale. The existing convex
five-vertex upper bound therefore applies. Numerical proposals can
use any convenient dictionary and optimization. The proof checks
the finite positive gap, the polynomial integrals and the two
linear solves for fixed dyadic \(Y\) in directed arithmetic.

## Directed stage 57 at \(\rho=393/500\)

At live reserve \(1/4000\), the stage-57 modal state certifies
first-sine gain \(31/10\). The full tilted low-amplitude branch,
with price 3, 1400 panels and 128 bins, gives
\(R<48031/10^6\) for \(A\le3/20\). Above that cutoff,
108 inherited dyadic prices and 24 signed angular price cells
constitute an exact rational cover. Nine signed cells use DRS1. The remaining cells use the unaugmented signed blend. The
conditioned negative angular correction applies to all 24.

The exact replay uses \(\delta=7/8\) and first angular
coefficient upper bound \(231751/100000\). Repricing the broad
cell with sine bounds
\([1/4,1/2]\times[3/4,1]\times[3/4,1]\), unrestricted
normalized amplitude and angle coordinate in \([0,1/2]\)
produced a strictly negative directed bound on the entire cell
with one DRS1 probe. The unaugmented matched floating support
retained positive charges on its high-amplitude children.

Copy the checker and compressed receipt beside the other hybrid
checkers and run from the repository root

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_stage57_directional_786.py --workers 3
~~~

This checks the complete gain on the stored stage-57 ellipsoid.
The preceding staged proof authenticates the modal and spectral
state during the live radial bootstrap. The stage-57 comparison
does not by itself establish global optimality at \(393/500\).

## Directed stage 64 at \(\rho=393/500\)

At the same live reserve, the stage-64 modal state certifies
first-sine gain \(16/5\). The full tilted low branch with price 3,
1400 panels and 128 bins gives \(R<16751/500000\) for
\(A\le13/100\). The complete high-amplitude cover consists of
106 inherited dyadic prices and 42 DRS1 signed angular price
cells. The 42 probes close their original cells without
subdivision. The directed inherited upper is below \(9/4\) and
the directed signed upper is below \(-0.0007092354\). The
calibration is \(\delta=22/25\) with first angular coefficient
upper \(245011/100000\). The negative angular correction is
conditioned on each of the 42 sine cells.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_stage64_directional_786.py --workers 3
~~~

As at stage 57, the verified stage-64 gain applies to its exact
live ellipsoid. This statement has no terminal endpoint claim.

The portable live prefix recomputes the radial chain from its
initial state and verifies all ten gains against the matching
live state, including the low and high branches just described.
It uses the five existing receipts for stages 6–26, 31–41, 47,
57 and 64.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_live_directional_786.py --workers 3 --through 64
~~~
