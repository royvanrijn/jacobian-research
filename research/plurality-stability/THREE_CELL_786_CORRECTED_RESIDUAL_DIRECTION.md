# Directed quadratic replay for residual probes

At the live stage-88 state the directional probe metric
\(S_\delta=(\alpha-\delta)I-G\) has a small positive gap.
Direct interval inversion encloses its action too loosely
even when the proposed probe has little component along the
top complementary eigenvector.

For a fixed dyadic \(Y\), take any fixed dyadic trial \(X\)
and set \(R=Y-S_\delta X\). The exact identity is
\[
 Y^\top S_\delta^{-1}Y
 =Y^\top X+X^\top Y-X^\top S_\delta X
   +R^\top S_\delta^{-1}R .
\]
When \(\kappa>0\) is a directed lower bound for
\(\lambda_{\min}(S_\delta)\), the trace of the final term is
at most \(\|R\|_F^2/\kappa\). A floating linear solve supplies
only the trial \(X\). The trace upper bound follows from
directed evaluation on the resulting dyadic trial.

The DRS1 cost then uses
\[
 \operatorname{tr}(Y^\top G S_\delta^{-1}Y)
 =(\alpha-\delta)\operatorname{tr}(Y^\top S_\delta^{-1}Y)
   -\|Y\|_F^2 .
\]
The cross coefficient for modal amplitude simplifies to
\(Y^\top B g=\alpha Y^\top x\), since \(x=S^{-1}\beta\).
Both changes keep the original exact support fields,
amplitude cuts and coverage. They change only the numerical
width of the directed enclosures. In the matched broad
stage-88 example, the oracle's radial integral agreed with
the floating proposal within \(5\times10^{-4}\), whereas
direct inversion alone allowed a roughly \(5\times10^{-2}\)
excess charge. The residual identity removes that artificial
excess from the same probe.

## Conditioned amplitude budget

The full tilted residual resolvent gives
\(R\le M A^2\) on the adverse cone. The live mean coefficient
similarly gives \(|\mu|\le C A\).
For a high-amplitude cell with actual upper amplitude \(A_+\),
intersect the raw moment and mean bounds with
\(M A_+^2\) and \(C A_+\), respectively. The support proof
uses those fixed bounds for all admissible points in the cell.
Its convex pentagon is used only to upper-bound the resulting
support function. The actual amplitude restriction continues
to justify the fixed raw and mean caps before the convex
upper comparison.

The checker verifies the full tilted resolvent with price 3
and 1400 panels, uses only its upper raw modulus, and intersects
all caps in the decreasing directions required by CC7 and
PN1. It also checks the first live positive coefficient bound,
\(\delta<\alpha-\|G\|\), every nonnegative price, the validity
of the scalar negative-sine floor, and all exact high-amplitude
cells. The inverse residual correction uses independently
rationalized \(X\) and the directed bound on its residual.

## Stage 88 at \(\rho=393/500\)

At relative reserve \(1/4000\), the stage-88 gain is \(169/50\).
The full tilted low branch covers \(A\le19/250\) with raw
moment below \(9943/10^6\). The high branch has 94 inherited
prices and 149 corrected directional cells. One directional cell
uses the conditioned amplitude bounds. Its final directed upper
charge is below \(-0.0024106094\). Exact rational box arithmetic
checks the entire normalized high-amplitude domain.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_stage88_directional_786.py --workers 3
~~~

The radial bootstrap records the stage-88 activation after
matching all live state fields against the fixed checker input.
A terminal comparison and the correlation join remain separate.

The portable live replay recomputes the radial chain and
authenticates the same state and angle cover.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_live_directional_786.py --workers 3 --through 88
~~~
