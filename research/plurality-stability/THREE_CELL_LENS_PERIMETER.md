# Controlling lens passages by conditional Gaussian perimeter

Let \(A\) be a balanced planar Gaussian three-cell maximizer at
\(0<r<1,\ h=\sqrt{1-r^2}\le .008\). Assume
\[
 S'_r(A)\le S'_r(T),\qquad W_A\le W_T,\qquad
 p\text{ an adjusted triple tie},\quad |p|\le .00002 .
\]
Here \(T\) is the regular simplex, the derivative holds the
partition fixed, and \(W_A=2N_A(\theta)-N_A(2\theta)\) with
\(N_A(t)=1-S_{\cos t}(A),\ \theta=\arccos r\).
These are the [RA1–RA3](THREE_CELL_REJOINING_ARMS.md) hypotheses.
The two comparisons hold at the [minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests).
Lengths below are physical arclengths.

**LP1.** If the component of \(p\) cut at a generic radius in
\((21.1,22)\) about zero contains at most one simple cycle and
no cycle through \(p\), then \(A\) is the simplex, up to the
usual symmetries and null sets. Other components are unrestricted.

**LP2.** More generally suppose no cycle in that cut component
contains \(p\). Delete the bridges, contract each remaining
connected piece, and put back the bridges, as in RA3.
On each branch of this rooted tree consider only the pieces
before its first further branching. Ignore pieces where the
incoming and outgoing bridges meet at one vertex. Require
each remaining piece to pass one of the following tests.

* It satisfies the long test of [NP3](THREE_CELL_NESTED_PASSAGES.md#path-comparison-and-corrected-normalization-np3)
  with patches allowed.
* It is a two-edge lens, with no restriction on perimeter
  or spacing.

Then \(A\) is the simplex. Indeed use NP2 on the lenses,
then NP3 on the short boundaries and all long routes. This
replaces a logarithmic calculation that missed a divisor
of two. The two analytic inputs proved below are used in
NP3 independently of the present corollaries. The long
condition in the presence of patches is stronger than the
unpatched RA2 test.

LP2 gives LP1. A lone cycle away from the root either
occurs at or beyond branching or has two incident bridges
before branching. In the latter case no other vertex of
the cycle can occur since it would supply an additional
bridge or cycle. Thus the distinct-attachment case is a
two-edge lens. See [RA3](THREE_CELL_REJOINING_ARMS.md#reading-the-test-from-the-graph-ra3)
for the bridge reduction and the common interior trace.

## The surface amount needed for rigidity

Use the positive functional of [OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md).
For actual ordered points \(x,y\) its scaled density is
\(hc(x,y)K(x,y)\) against arclength, with \(K\) the planar
joint Gaussian density and \(c=2\) for equal tags, \(1/2\)
otherwise. For each realized triple the reference densities
are \(hc_{ij}J_{ij}(s,t)\) on straight regular rays, with
\(c_{ii}=2,\ c_{ij}=1/2\) for \(i\ne j\). Write \(J_d=J_{ii}\).
Let \(\zeta=\log(K/J_{ij})\). We will pay in expectation for
the linear comparison \(hc_{ij}J_{ij}(1+\zeta)\) on all
selected pairs, retaining
\[
 Q=H+.04E .
\]
Here \(H\) is the exponential remainder on marked pairs
**on the same arm** and \(E\) the full actual scaled interaction
on all pairs not both marked, including absent points.

We first verify that this smaller reserve suffices. By the
[RA1 allocation argument](THREE_CELL_REJOINING_ARMS.md#allocating-the-actual-interaction)
and OA2 the expected comparison gives one triple satisfying
RA (2), where \(G\) is the integrated radial defect of the
three paths. Thus \(G<.00007,\ Q<.0000083\).
In the recovery proof only same-arm remainders are used.
Tripling the coefficients of RA (3) gives \(13800,42000,72000\)
at \(2.35,7,12\). At the first radius the strip half-width
can be taken to be .12 by [FR (2)](THREE_CELL_FINITE_ARM_RIGIDITY.md#truncating-the-surface-comparison):
use \(2\sqrt{G/\phi(2.37)}+6G\) and \(\sqrt{6G/.1}\)
as sine bounds on the two parameter ranges. This still
gives direction separation above .67 by the same mass test.

In the notation of [FR (5)–(9)](THREE_CELL_FINITE_ARM_RIGIDITY.md#cancellation-and-the-diagonal-reserve)
take \(X=\max(|p|,10^{-27})\), \(x=\sqrt G/X,\ y=Q/X^2\).
The normalized width error now satisfies
\(d_0\le .016x^2+.84y+.001\), using \(X\le.00002\)
and retaining the FR1 allowance \(2000000\) at radius 12.
Substitution in FR (6) gives
\[
 .108x^2+.426y\le1+2.24x,\qquad x<22,\quad y<30,\quad d_0<54.
\]
Thus FR (8) and the centered error \(.18\sqrt G\) hold unchanged.
The marginal means in [UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md#exact-marginal-and-its-two-moments)
satisfy \(z-m\le2\phi(0)(h/r)(.158)<.0011\), so the constant
.016 in FR (9) is replaced by .0003. This yields
\[
 .107x^2+.66y\le .0024+.064x,\qquad
 x<1,\quad y<.019,\quad A_0<9 .
\]
The omitted diagonal cost of RA1 is at most
\(3(80000)Q|p|^2<10^{-5}|p|^2\) when \(|p|=X\).
The same strict diagonal contradiction and FR3 now give
rigidity. This establishes the sufficiency of the stated
expected payment.

On same-arm pairs it also suffices to retain the linear
term with the nonnegative chord gain omitted, as in BA1,
provided the same-arm marked remainder is retained. The
recovery above only uses the resulting averaged linear
bound and reserve.

## The perimeter payment in the remaining case

For a two-edge lens of perimeter \(Lh\) with \(L\le 5\),
let \(k\) be the interior label and \(F\) the part of \(A_k\)
outside the closed Jordan domain of this lens. Its reduced
boundary consists, up to length zero, of actual \(k\)-interfaces
off the lens. In particular removing anything inside the
curve contributes no new boundary along either open side,
since the exterior trace there is another label.

Put \(q=.331-L^2/(8\pi^2)>0,\ z=-\Phi^{-1}(q)\).
For a receiver \(x\) on either side or endpoint the conditional
probability of \(F\) under \(N(rx,h^2I)\) lies in \([q,1-q]\).
Indeed both incident labels have probability above .331 by
[JA3](THREE_CELL_JUNCTION_ARCLENGTH.md#the-initial-cost-at-a-junction).
The entire removed area is at most \(L^2h^2/(4\pi)\)
by planar isoperimetry, and the maximum conditional density is
\(1/(2\pi h^2)\). At an ordinary point at
arclength \(th\) from its adjacent endpoint the interval
widens to \([\Phi(-z-t),\Phi(z+t)]\). This follows by sorting
the Gaussian density ratio along the shift, whose size in
standard deviations is at most \(t\), and applying the same
bound to the complement.

Let \(g_x\) be this conditional planar density. Gaussian
isoperimetry gives
\[
 h\int_{\partial^*F}g_x(y)\,d\mathcal H^1(y)
       \ge \phi(0)e^{-(z+t)^2/2},                             \tag{3}
\]
with \(t=0\) on both sides. For the input see
[Borell, The Brunn–Minkowski inequality in Gauss space, Theorem 3.1](https://dornsife.usc.edu/sergey-lototsky/wp-content/uploads/sites/211/2023/06/Borell-Subspace-original.pdf).
After centering and rescaling, apply the enlargement inequality
to the closed union of the relevant face closures truncated by
a generic large circle. Its outer derivative at zero is the
Gaussian perimeter, by the one-sided strips along the finitely
many smooth arcs. One can first remove tiny disks around the
vertices, whose circular costs tend to zero. The truncating
circle cost tends to zero as its radius tends to infinity.
This gives the perimeter form for the locally finite graph,
with the assertion immediate if the integral diverges.

Run [the recovery checker](check_three_cell_lens_perimeter.py)
and [the NP checker](check_three_cell_nested_passages.py)
in the repository Python environment with assertions enabled.
The geometric and perimeter arguments are analytic inputs.
