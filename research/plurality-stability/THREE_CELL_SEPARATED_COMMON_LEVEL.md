# Affine separation of one pair forces the regular tripod

For any \(0<r<1\), let a balanced ordinary Gaussian three-cell
partition be a global maximizer. If one affine hyperplane separates
two cells up to null sets, the partition is the regular centered
tripod, up to the usual symmetries and null sets. In particular any
nonsimplex maximizer must have **all three pairs inseparable**.

We use the [unrestricted comparison](THREE_CELL_REFINED_WIDTHS.md)
below .93. For \(.93\le r<1\) we rule out a horizontal arm by testing
both stationary equations at a common height slightly above the
junction. This uses a single first moment for the two arms. The
scores force incompatible probabilities for the same height law.
The argument needs neither a bound on the junction location nor
control of the order of a horizontal departure.

## CL1. A common shifted level

Work on the active plane. By [affine separation](THREE_CELL_AFFINE_SEPARATION_ALL_CORRELATIONS.md)
the separating line is centered. Write \(\sigma=\sqrt{1-r^2}\).
In coordinates divided by \(\sigma\) the base cells 1 and 2 lie
below graphs \(H_+(x),H_-(x)\) at horizontal coordinates \(x,-x\)
respectively, \(x>0\). Put \(H_0=H_+(0)=H_-(0)\).
By the [axis identity and vertical deconvolution](THREE_CELL_AFFINE_GRAPH_REFLECTION_TESTS.md#the-common-height-distribution)
the base prices agree and \(H_+(S),H_-(S)\) have the same law for
\(S\) standard half-normal with density \(2\phi\) on the positive ray.
Put
\[
 a_\pm(s)=\Phi(H_\pm(s)-rH_0),\qquad p=\mathbb E a_\pm(S).
\]
At the triple tie the three unadjusted scores are
\((p/2,p/2,1-p)\). Their differences are the price differences.
Thus \(p\ge 2(1-D_r)/3>.58=p_0\) by the **unconditional**
[price bound PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region).
Indeed \(\theta=\arccos r<.38\) and \(N_T(\theta)\le3\theta/(2\pi)\)
by counting crossings of the three rays along a Gaussian rotation
(each full line has expected count \(\theta/\pi\), half on its ray).
The exponential in PRJ2 exceeds .9, so \(D_r\le .9\theta/\pi\).

At outward coordinate \(x\), set \(z=rx\). At height \(y\) let
\(b_\pm(s)=\Phi(H_\pm(s)-ry)\). On the right the base score minus
the upper score, after price adjustment, has the sign of
\[
 G_+(z,y)=2\mathbb E e^{zS}b_+(S)+\mathbb E e^{-zS}b_-(S)
                  -3p e^{z^2/2}.                                    \tag{1}
\]
Indeed the raw difference is twice the base probability on that
side plus the other base probability minus one. Multiply the adjusted
difference by \(2e^{z^2/2}\) and tilt the two half-normal densities.
On the left interchange the subscripts for \(G_-\). Both functions
are strictly decreasing in height and vanish at their respective graphs.

Suppose the right arm leaves horizontally, exchanging the sides if
needed. Differentiate its identity at zero to obtain
\[
 \mathbb E S a_+(S)=p q,\qquad \mathbb E S a_-(S)=2p q,\qquad
                  .38<q<.591 .                                      \tag{2}
\]
For the lower bound use \(q\ge c-\mathbb E(c-S)_+/p_0\) at
\(c=.806\). For the upper use \(2q\le t+\mathbb E(S-t)_+/p_0\)
at \(t=.55338\).

Choose the unique common \(y>H_0\) at which
\(\mathbb E b_\pm(S)=kp\), with \(k=57/58\). This exists by
strict decrease, continuity and the common law. Then
\[
 0\le b_\pm\le a_\pm,\qquad
 \mathbb E S(a_\pm-b_\pm)/p
 \le 2.58/58 + \mathbb E(S-2.58)_+/p_0 <.05 .                      \tag{3}
\]

## CL2. Opposite signs on overlapping amounts of mass

Use either applicable row in the table. The bounds are on \(z=rx\).

| Range of \(q\) | \(a\) | \(b\) | \(X\) | \(Y\) | Mass sum exceeds |
| --- | ---: | ---: | ---: | ---: | ---: |
| [.38,.5] | .7356 | 2.0338 | .95 | .8 | 1.18 |
| [.5,.591] | .6625 | 1.708 | .36 | 1.33 | 1.045 |

Write \(q_l,q_u\) for the row endpoints. On \(.06\le z\le Y\),
Jensen's inequality under the two probability measures with densities
\(b_\pm/(kp)\) relative to the half-normal, followed by (2)–(3), gives
\[
 G_-(z,y)/p\ge
 k(2e^{z(2q_l-.05)/k}+e^{-zq_l/k})-3e^{z^2/2}>0.                 \tag{4}
\]
The lower bound before replacing \(q\) by \(q_l\) is increasing in \(q\).

For the other sign define
\(f_\pm(s)=e^{\pm zs}-1\mp zs\).
Subtract the two constant terms and the cancelling linear terms at
the original level in (1). Moving up to the common level costs at least
\(2p/58\) in the first term alone, since \(e^{zS}\ge1\). Hence
\[
 G_+(z,y)/p\le
 (2\mathbb E f_+(S)a_+(S)+\mathbb E f_-(S)a_-(S))/p
       -3(e^{z^2/2}-1)-2/58 .                                      \tag{5}
\]
Let \(L(s)=A+Bs\) be the secant of \(f_+\) at the tabulated \(a,b\).
By convexity and \(B\ge0\),
\[
 \mathbb E f_+(S)a_+(S)/p\le
 A+Bq_u+\mathbb E[(f_+(S)-L(S))1_{S\notin(a,b)}]/p_0 .
\]
Similarly for the increasing \(f_-\), use the constant \(f_-(t)\)
at \(t=.55338\) plus \(\mathbb E[(f_-(S)-f_-(t))1_{S>t}]/p_0\).
These two bounds make (5) strictly negative on \(0\le z\le X\).

The [directed scalar checker](check_three_cell_separated_common_level.py)
verifies both strict comparisons on panels of length .001. In (4)
it uses the left endpoint in the increasing positive term and the
right endpoint in the other two. In (5) it uses the right endpoint
to bound both actual residuals, which increase in \(z\), then applies
the secant and constant bounds there. It uses the left endpoint in
the subtracted exponential. All truncated exponential integrals use
\(\phi(s)e^{zs}=e^{z^2/2}\phi(s-z)\).

## CL3. The common law gives a contradiction

By the score signs, \(H_+(x)<y\) on \((0,X]\), while
\(H_-(x)>y\) on \([.065,Y]\), since \(.93(.065)>.06\) and \(r<1\).
The two events for the shared height distribution are disjoint.
Yet the sum of their probabilities is at least
\[
        2(\Phi(X)-1/2+\Phi(Y)-\Phi(.065))>1
\]
in both rows. Neither arm can be horizontal.

The [analytic junction criterion AE3](THREE_CELL_SEPARATED_ANALYTIC_ENDS.md#recovering-the-junction)
therefore gives reflection. [RE1–RE4](THREE_CELL_REFLECTED_SLOPE_ENCLOSURE.md)
give the regular tripod. In higher dimensions use
[dimension reduction](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds).
A separating normal has no component in the unused directions, since
otherwise the half-space condition would fail on a positive fraction
of every Gaussian fiber of either separated cell. The remaining
unrestricted problem is to exclude maximizers with **no** separable pair.

## Replay

Run with Python, python-flint and assertions enabled.

    python3 research/plurality-stability/check_three_cell_separated_common_level.py

This checks the scalar estimates by directed ball arithmetic.
The reduction, common height law, price comparison, analytic junction
criterion and reflection theorem are separate proof inputs.
