# Rotation-chain comparison near the half-binary palette

Let \(p(t)\in\Delta_3\) be a measurable circular width law, with
\(t=|x|^2/2\) and \(d\nu(t)=e^{-t}dt\). For any one of the
following pairs, suppose that almost every radius has one width in
\([0,\epsilon]\) and its other two widths in
\([1/2-\eta,1/2+\eta]\):
\[
        (\eta,\epsilon)\in\{(.04,0),(.03,.01),(.02,.02)\}.
\]
The two larger widths and the small label may vary independently with
radius subject to the label sum. Suppose also that
\(\big|\int p_i\,d\nu-1/3\big|\le1/4000\) for each label. Then for
\(.892\le r<1\), writing \(\theta=\arccos r\), the independently
aligned arc stability of the law satisfies
\[
             S_r(T)-S_r^{\rm arc}(p)>\frac{\theta}{200}.       \tag{HR1}
\]
Every ordinary angular realization has the same upper comparison
by [circular rearrangement](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md).
A balanced width law within integrated width total variation
\(\theta/2000\) of any such template also has strict aligned-arc
deficit greater than \(3\theta/1000\). There is no radial order,
angular shape, stationary-price, or moment assumption.

## Polarization isolates the cost of switching the small label

Use two correlated Gaussian radii \(R,S\), and their conditional angular
kernel \(k_a(D)\) with \(a=rRS/(1-r^2)\). Here \(D\) is angular
distance in turns in \([0,1/2]\). Let \(I_w\) be the indicator of a
centered arc of width \(w\). The identity [FP1](THREE_CELL_FIXED_PALETTE_HIGH_RATE.md)
applies pointwise to variable widths too:
\[
 S_r^{\rm arc}(p)=
 \mathbb E\sum_i \|I_{p_i(R)}\|_{k_a}^2
 -\tfrac12\mathbb E\sum_i
      \|I_{p_i(R)}-I_{p_i(S)}\|_{k_a}^2 .
\]
This follows by exchangeability of the radii and polarization for the
same conditional angular kernel. The conditional self agreement of
width \(w\) is \(w-\mathbb E[\min(D,w,1-w)\mid R,S]\).
Ignoring the nonnegative loss of the small label gives
\[
 \mathbb E\sum_i \|I_{p_i(R)}\|_{k_a}^2
 \le S_{\rm bin}(r)+2\mathbb E\bigl[(D-(1/2-\eta))_+\bigr]
 \le S_{\rm bin}(r)+(1-r^2)\eta^2,
\]
where \(S_{\rm bin}=1-\theta/\pi\) is the binary halfspace agreement.
For the last inequality, [FP4](THREE_CELL_FIXED_PALETTE_HIGH_RATE.md)
gives the unconditional density of \(D\) as
\(2(1-r^2)F(r\cos(2\pi D))\), where
\[
 F(v)=(1-v^2)^{-1}
       +v(\pi/2+\arcsin v)(1-v^2)^{-3/2}.
\]
On \(D\ge1/2-\eta\) this density is at most \(1-r^2\), by the
monotonicity of \(F\) and \(F(-.892/\sqrt2)<1/2\), verified in the
replay.

Let \(J(R)\) be the small label. On each switch \(J(R)\ne J(S)\),
two labels switch between a small width and a large width. For each
of these the width difference is at least \(1/2-\eta-\epsilon\).
Its first sine coefficient before division by \(\pi\) differs by at
least \(\cos(\pi\eta)-\sin(\pi\epsilon)>0\). For the third sine
coefficient before division by \(3\pi\), the large-width values are
at most \(-\cos(3\pi\eta)\) and the small-width values are nonnegative.
All the angular Fourier eigenvalues \(I_m(a)/I_0(a)\) are nonnegative.
Keeping degrees zero, one and three proves
\[
\begin{split}
 S_r^{\rm arc}(p)-S_{\rm bin}(r)
 &\le (1-r^2)\eta^2
       -(1/2-\eta-\epsilon)^2 D_J\\
 &\quad-\frac{2}{\pi^2}(\cos(\pi\eta)-\sin(\pi\epsilon))^2
             \mathbb E\bigl[1_{\{J(R)\ne J(S)\}}I_1(a)/I_0(a)\bigr]\\
 &\quad-\frac{2}{9\pi^2}\cos^2(3\pi\eta)
             \mathbb E\bigl[1_{\{J(R)\ne J(S)\}}I_3(a)/I_0(a)\bigr],
\end{split}                                                     \tag{HR2}
\]
where \(D_J=\Pr(J(R)\ne J(S))\). In particular there is no fixed
palette hypothesis in the self term, and no constant-order
\(\eta^2\) debit as \(r\uparrow1\).

## The same small-label mask in the rotation chain and the angular loss

For \(\lambda_i=\Pr_\nu(J=i)\), the marginal bounds and the local
width limits give
\[
 1-\frac{1/3+1/4000}{1/2-\eta}
       \ \le\ \lambda_i\ \le\
 \frac{1/2+\eta-1/3+1/4000}{1/2+\eta-\epsilon}.
\]
Let \(\delta\) be the larger distance of these endpoints from \(1/3\).
The variance of the indicator vector \(b=e_J\) is at least
\(V_{\min}=2/3-2\delta^2\), since a centered three-vector with
coordinates in \([-\delta,\delta]\) has squared norm at most
\(2\delta^2\).

Use the four exact Laguerre quantile certificates from
[the half-binary comparison](THREE_CELL_HALF_BINARY_RADIAL_COMPARISON.md).
For the degree \(j\) use the two fixed rational thresholds \(l_j,u_j\)
and their previously computed outward bounds \(-A_j,B_j\) at mass \(1/3\).
The same threshold test at mass \(\lambda_i\) gives the enclosing
interval
\([-A_j-|l_j|\delta, B_j+|u_j|\delta]\) for
\(\int L_j b_i\,d\nu\).
Writing the two positive endpoint sizes as \(a_j,b_j\), the squared
sum of the three moments is at most
\(H_j=a_j^2+b_j^2+(a_j-b_j)^2\).
Indeed the moments sum to zero, and the maximum on the intersection
of the box and that plane is at a permutation of the indicated
three extremes when \(a_j\le2b_j\) and \(b_j\le2a_j\).
The checker verifies these ratio conditions.

On the stationary Gaussian rotation path with step \(\theta\),
the endpoint pair at \(q\) steps has correlation \(s=\cos(q\theta)\).
Its small-label disagreement is at most \(qD_J\).
For \(q\theta\le\pi/2\), the even Hermite levels of the radial mask
therefore imply, for \(1\le n\le4\),
\[
 \frac{D_J}{\theta}
 \ge \frac{
   V_{\min}(1-s^{2n+2})
       -\sum_{j=1}^n(s^{2j}-s^{2n+2})H_j}{q\theta}.             \tag{HR3}
\]
The mask need not be exactly balanced. To work on a closed \(\theta\)
interval, use its left endpoint in \(s\) by monotonicity of the true
disagreement with respect to the endpoint correlation. Use its right
endpoint in the denominator of a positive lower bound. On
\(0<\theta\le.02\), take \(q\) nearest to \(.9/\theta\), giving
\(q\theta\in[.89,.91]\) and the same endpoint comparison.

Take \(k\) to be any positive lower bound in (HR3).
For each \(b_j=j/100\), the event that both physical radii are at
least \(\sqrt{b_j\theta}\) pays conditional von Mises parameter at
least \(r b_j\theta/(1-r^2)\ge b_j\cos(\theta_{\rm hi})/\theta_{\rm hi}\).
At least
\[
        \theta\left(k-\frac{2(1-e^{-b_j\theta/2})}{\theta}\right)_+
\]
of the switch probability lies there, by the radial marginal
tail formula. Use \(\theta_{\rm lo}\) in the subtracted ratio,
which is decreasing by \(e^u\ge1+u\), and use \(b_j\) itself
if \(\theta_{\rm lo}=0\).
For \(x>0\) the elementary first coefficient bound
\(I_1(x)/I_0(x)\ge(x/2)e^{-x^2/4}\) follows from the first numerator
term and the full positive series for \(I_0\).
The lower Amos ratios
\[
    \frac{I_{m+1}(x)}{I_m(x)}
        \ge \frac{x}{m+1/2+\sqrt{x^2+(m+3/2)^2}}
\]
are increasing lower approximants. For completeness, with
\(A=m+1/2\), \(B=A+1\), and \(q=\sqrt{x^2+B^2}\), the
candidate bound \(g=x/(A+q)\) satisfies
\(g'=(A+B^2/q)/(A+q)^2\le (2A+1)/(A+q)^2
=1-2Ag/x-g^2\). The Bessel derivative identities give
\(R'=1-2AR/x-R^2\) for \(R=I_{m+1}/I_m\). Subtracting
and multiplying by the positive integrating factor
\(x^{2A}\exp(\int_0^x(R+g))\) shows \(R\ge g\), since both
\(R,g=O(x)\) at zero. Use the same threshold for
\(m=0,1,2\), multiplying for \(I_3/I_0\). The first coefficient
itself increases in \(x\), by the von Mises variance formula, so
the first series lower bound at the threshold is also valid above
it. Take the cumulative maximum of the lower bounds at the
successive thresholds and pay the stated switch probability for
each increment. The same mask is used in each retained angular
degree and in the radial term of (HR2).
[Hornik--Grun, Theorem 3 and the definition of the Amos bounds](https://pmc.ncbi.nlm.nih.gov/articles/PMC4047631/)

## Scalar replay and attained unclassified first head

Let \(\xi=\pi/6-\arcsin(r/2)\). The exact simplex formula gives
\[
 \frac{S_{\rm bin}(r)-S_r(T)}{\theta}
   =\frac{1}{2\pi}+\frac{\xi}{2\pi\theta}
     -\frac{3(\theta^2-\xi^2)}{4\pi^2\theta}
   \le \frac{1}{2\pi}
     -\left(\frac{3}{4\pi^2}-\frac{1}{4\pi\sqrt3}\right)\theta
     +\frac{\theta^3}{16\pi^2}.
\]
Here \(0\le\xi\le(1-r)/\sqrt3\le\theta^2/(2\sqrt3)\).
Also \((1-r^2)/\theta\le\theta\). The directed checker uses
the closed interval \([0,.02]\) with its limiting estimates, and
then consecutive closed intervals of length \(1/2000\) up to
\(.47\), with \(\cos(.47)<.892\). On each positive interval
the checker tries the positive integers \(q\le75\) with
\(q\theta_{\rm hi}<\pi/2\) in (HR3).
The three verified lower margins in units of \(\theta\) exceed
\(.007115,.007405,.006483\), respectively.
No numerical optimization or sampling of the width law is used.

For the total variation extension, let \(v\) be a balanced width
law and \(p\) an approximating template of integrated width
total variation \(D\le\theta/2000\). Each marginal error of \(p\)
is at most \(D<1/4000\) because the coordinate difference is bounded
pointwise by the total variation of two probability vectors.
For independently centered arcs, the sum of the \(L^1\) indicator
differences of the two width laws is exactly \(2D\). The stability
difference is at most twice this \(L^1\) sum: changing either endpoint
of a scalar indicator pairing loses at most the changed mass
at that endpoint. Apply (HR1) to obtain the asserted \(3\theta/1000\)
margin for \(v\). Rearrangement gives the same conclusion for each ordinary
angular realization of \(v\).

An attained example alternates the unordered palettes
\((.01,.49,.50)\) and \((.02,.49,.49)\) on six equal-survival
panels, applying each cyclic label permutation to one pair of
successive panels. It is exactly balanced and uses the third
row of the theorem. Its directed ordered first head lies in
\((.10002,.10003)\times(.14633,.14634)\), outside both named first
rectangles and the far corner. The same law has TT1 gate greater
than \(1.09\) and all three TE1 covariance-adjusted gates greater
than \(.53\). Thus the theorem covers widths outside those direct
gates, including varying unordered palettes with a positive small
label at every radius.
[Coverage ledger](THREE_CELL_COVERAGE.md)
[Trace comparison TT1](THREE_CELL_D900_TILTED_TRACE_0920.md)
[Two-end trace comparison TE1](THREE_CELL_D900_TWO_END_TRACE_0920.md)

[Directed rotation-chain replay](check_three_cell_half_binary_rotation_chain.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_half_binary_rotation_chain.py
~~~

## Narrow bands of dominant widths

The same radial switching bound also covers a different family.
Suppose the largest width lies in
\[
 [a,b]=[j/200,\,\min(1,(j+6)/200)]\quad
 \text{at almost every radius},\qquad 160\le j\le199.
\]
Let each marginal error again be at most \(1/4000\).
The remaining widths can vary freely subject to the label sum.
For \(.892\le r<1\),
\[
                 S_r(T)-S_r^{\rm arc}(p)>\frac{\arccos(r)}{1000}.
                                                               \tag{HR4}
\]
In particular the bands cover any law whose largest width
is at least \(.80\) almost everywhere and whose essential
range has diameter at most \(.025\). The conclusion includes
all fixed unordered palettes with a width at least \(.80\).

Let \(J\) now select the largest width. The marginal bound gives
\[
 \frac{1/3-1/4000-(1-a)}{b-(1-a)}
              \le \Pr(J=i)\le \frac{1/3+1/4000}{a}.
\]
Thus (HR3) applies with the bounds on the centered variance and
Laguerre caps computed from these endpoints. On a switch of the
largest label each of two widths changes by at least \(2a-1\).
The zero harmonic alone in the polarization loss contributes
\((2a-1)^2D_J\).

Put \(t_0=1-b\) and \(B_r(t)=\mathbb E[(D-t)_+]\), using the
unconditional angle law. The short top arc has width at least
\(t_0\). The two other widths sum to \(w\ge t_0\). For any
\(D\ge0\), the sum of their positive-part corrections is at
most \(D+(D-w)_+\), since the function of their allocation
at fixed sum \(w\) is convex and is maximized at an endpoint.
Their corrections together with the top correction give a
pointwise upper \(D+2(D-t_0)_+\). At the simplex the
correction is \(3(D-1/3)_+\). Hence the self gain over
the simplex divided by \(\theta=\arccos r\) is at most
\[
 \frac1{2\pi}+\frac2\theta B_r(t_0)-\frac3\theta B_r(1/3).
\]
For \(0<\theta\le.02\), drop the last term and use
\(B_r(t_0)\le\theta/(2\pi)\) or, for \(t_0>0\), the
[angle density bound (FP5)](THREE_CELL_FIXED_PALETTE_HIGH_RATE.md#uniform-comparison-even-with-zero-widths-at-high-correlation).
The latter gives
\(B_r(t_0)/\theta\le (2\theta/15)(1/(2t_0)-2+2t_0)\)
by integrating \(2(1-r^2)F_*(D)\) over the angular tail.
On the remaining slabs, the checker bounds the two angle
tails directly using their exact density. The function
\(\sin^2\theta/\theta\) increases on \([0,.47]\), and
\(F\) increases in its argument. With angular steps of
\(1/1000\) the directed bounds use the largest rate-dependent
cosine argument and the largest prefactor for the upper tail,
and the smallest ones for the reference tail. The angular
linear layer weights are integrated exactly. Combining
with (HR3) gives a verified margin greater than \(.001697\)
in units of \(\theta\).

An exact balanced example cycles the alternating palettes
\((.80,.20,0)\) and \((.83,.10,.07)\) across six equal-survival
panels. It has ordered first head in
\((.22866,.22867)\times(.09283,.09284)\), outside both
named first rectangles, with TT1 gate greater than \(1.55\)
and each TE1 gate greater than \(.69\). The certificate applies
to every angular realization.

[Directed dominant-width replay](check_three_cell_dominant_rotation_chain.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dominant_rotation_chain.py
~~~
