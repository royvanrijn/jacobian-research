# Mixed equal-pair widths with varying small width

Consider a balanced planar Gaussian partition whose circular widths
are either equal thirds or a permutation of
\((c(R),(1-c(R))/2,(1-c(R))/2)\) with
\[
.24965\le c(R)\le .24985.
\]
Both the choice of palette and the small label may vary arbitrarily with
radius. For every \(r\in[.892,.920]\), the simplex strictly improves the
independently aligned arc objective unless the equal-thirds palette is
used almost everywhere. The conclusion therefore applies to every
ordinary angular realization. At equal widths, strict circular
rearrangement gives the simplex equality case.

At \(r=.920\) there is also a fixed-palette comparison for every common
\(c\in[.220,.221]\). The set using the second palette and its small labels
are again arbitrary. This second comparison uses one value of \(c\)
on the entire unequal-width set.

## Exact reduction for continuously varying amplitudes

Let \(p_*=1/3\), \(b=(1-c)/2\), \(a=b-c=(1-3c)/2\).
Use \(I_w\) for the circular arc of width \(w\) centered at zero.
On an unequal-width circle with small label \(J\), the label-mean arc is
\(\overline I_a=(I_c+2I_b)/3\); the centered label indicators are
\(-(\mathbf e_J-\mathbf1/3)(I_b-I_c)\). On an equal-width circle the mean
arc is \(I_{1/3}\) and the centered label indicators vanish.
Put \(x_i=a(1_{\{J=i\}}-1/3)\) on the unequal set and zero elsewhere.
The circular widths are \(1/3-x_i\), so ordinary balance is
\(\int x_i\,d\nu=0\). Also
\(\sum_i x_i^2=(2/3)a^2\) on the unequal set.

Take \(T_r^{[m]}\) to be the radial block of the planar OU operator
in angular frequency \(m\). The mean Fourier coefficient of the
normalized shell \((I_b-I_c)/a\) is one and its positive-frequency
coefficients are
\[
 f_m(a)=\cos(m\pi(1/3-a/6))\,\frac{\sin(m\pi a/2)}{m\pi a/2}.
\]
The mean and centered label energies separate. At each pair of
radii the von Mises operator is positive semidefinite. Polarization
gives the mean-arc contribution from the two same-radius self
terms minus a nonnegative difference of the mean arcs at the two
radii. Thus the aligned excess is bounded above by
\[
 \sum_i\left[
 \langle x_i,T_r^{[0]}x_i\rangle
 +2\sum_{m\ge1}\langle f_m(a)x_i,T_r^{[m]}f_m(a)x_i\rangle
 -\frac32\int \mathscr D_{r,a(R)}(R)x_i(R)^2\,d\nu(R)\right].
 \tag{MPX1}
\]
Here \(\mathscr D_{r,a}=D_{r,a}/a^2\), with \(D_{r,a}\) the radial row
of the angular self deficit
\[
 3\Phi(1/3,1/3)-
 [\Phi(c,c)+4\Phi(c,b)+4\Phi(b,b)]/3.
\]
In each self term both widths use the amplitude at that endpoint.
The other radius is integrated against its true conditional law.
This reduction retains the same label direction and amplitude in
all harmonics.

## A common lower row over amplitude and correlation

Let \(j_a(x)\) be the unnormalized conditional angular overlap density of
this deficit, at normalized angular distance \(x\in[0,1]\).
All widths are at most \(1/2\), so their centered arc overlap at
distance \(x\) uses the triangular formula on this interval.
It gives
\[
 j_a(x)=\frac23(a-x)_+
 -\frac16[(x-2c)_++4(x-c-b)_++4(x-2b)_+-9(x-2/3)_+].
 \tag{MPX2}
\]
The bracket is nonnegative by convexity, since the four affine
coefficients implement a weighted mean at \(2/3\). It is nondecreasing
up to \(2/3\), so \(j_a\) is decreasing throughout its positive region,
an initial interval. Its integral is zero since both mean widths are
\(1/3\). After weighting by \(e^{\kappa\cos(\pi x)}\) and normalizing, its
mean is nonnegative. Every nonnegative horizontal line cuts its graph
with at most one transition from above to below. For an increase in
\(\kappa\), subtract from the likelihood ratio its value at that
intersection with the old mean. This gives a nonnegative change of
the mean. The conditional angular parameter is \(\eta|Z+\eta e_1|\)
with \(\eta=rR/\sqrt{1-r^2}\). The Gaussian norm is stochastically
nondecreasing in \(\eta\) by conditioning on the transverse coordinate
and differentiating the Gaussian probability of a symmetric interval.
Thus the radial row is nondecreasing in both correlation and radius.

For the normalized amplitude comparison put \(E(x)=e^{\kappa\cos(\pi x)}\).
Its unnormalized mean against \(j_a/a^2\) equals
\[
 \int_0^1(1-u)
 \left[
   \frac23 E(au)
 -\frac{16E(2/3-4au/3)+4E(2/3-au/3)+16E(2/3+2au/3)}{54}
 \right]du.
 \tag{MPX3}
\]
This follows by integrating the hinges against \(E\), then expanding
the resulting twice-integrated function at \(2/3\). Its linear terms
cancel. The positive term decreases with \(a\in[0,1/2]\).
For the subtracted part, put \(x_-=2/3-4au/3\) and
\(x_+=2/3+2au/3\). They satisfy \(0\le x_-\le x_+\le1\) and
\(x_-+x_+\ge1\). Hence \(\sin(\pi x_-)\ge\sin(\pi x_+)\) and
\(|E'(x_-)|\ge|E'(x_+)|\). The derivative of the first subtracted
term outweighs the magnitude of the third's derivative, and the
second subtracted term is nondecreasing. Therefore
\(D_{r,a}/a^2\) is nonincreasing in \(a\).
It follows that on a slab \([\ell,u]\) we can use the single lower row
\(D_{*,\ell} \le \mathscr D_{\ell,a_{\max}}\) for all these amplitudes.

To obtain a convergent finite lower row, the moments
\(\int j_a(x)\cos^n(\pi x)\,dx\) are nonnegative for \(n\ge1\).
Here are the fold checks on \(x\in[0,1/2]\).
The even fold \(j_a(x)+j_a(1-x)\) is nonincreasing up to \(1/3\),
since \(j_a\) decreases before \(1/2\) and increases after \(2/3\).
For \(1/3<x<a\), which requires \(c<1/9\), one has
\(j_a'(x)=-5/6\) and \(j_a'(1-x)\ge-5/6\).
For \(x\ge a\), both terms are nonpositive.
The even fold consequently has the one sign change needed to
compare against the decreasing cosine power. For the odd fold on
\(x\ge1/3\), \(j_a\) is decreasing on \([x,1-x]\).
For \(x\le1/3\),
\[
 j_a(x)-j_a(1-x)
   =\frac23[(a-x)_++(x-c)_+]-\frac16(x-2c)_+\ge0.
\]
These observations justify dropping all high polar Taylor degrees.
The exact cosine moments before dividing by \(\pi^2\) and \(a^2\)
are
\[
 \frac{3\sin^2(m\pi/3)-
        [\sin(m\pi c)+2\sin(m\pi b)]^2/3}{m^2},\qquad m\ge1.
\]
The verifier integrates the first 270 power coefficients and uses
radial monotonicity to obtain a step row, with the linear-in-\(R\)
lower bound from degree one at the origin.

## Operator comparison with the same amplitude field

For fixed \(a\), apply the centered weighted Laguerre matrix method
of [AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md) to the radial kernel in (MPX1), multiplied by \(2/3\).
The positive Fourier weights in the \(m\)-th nonzero block are
\(2f_m(a)^2\) before multiplication by \(2/3\).
The physical basis, reciprocal Gram, and tail coefficient
\(C_*\) are exactly those of AP7. The coefficient \(C_*\) bounds
the weighted norm of any positive tail of the upper-rate block
by \(C_*q\) when the largest unweighted eigenvalue of that tail is
\(q\). In particular the entire weighted \(m\)-th block has norm
at most \(C_*u^m\). The theory applies even without ordinary
centering for this tail estimate.

For the varying amplitudes use the midpoint \(a_0\) of the numerical
gap interval \([a_{\min},a_{\max}]\). Write \(\Delta=(a_{\max}-a_{\min})/2\).
The \(m=0\) feature is exact. The triangle inequality in the direct
sum of all positive angular block energies bounds the square root
of \((2/3)\) times the complete quadratic energy by
\[
 \left(\sqrt{k+{\rm tail}}+
 \Delta\sqrt{\tfrac43 C_*\sum_{m\ge1}u^m
                     \sup_{a\in[a_{\min},a_{\max}]}|f_m'(a)|^2}\right)
                 \left(\int D_{*,\ell}x_i^2\,d\nu\right)^{1/2}.
 \tag{MPX4}
\]
This is a norm inequality applied to the same \(x_i\) and \(a(R)\).
The proof uses the mean value bound in each block and does not
replace ordinary balance by any tilted balance. For \(m>64\), writing
\(v=m\pi a/2\) and using
\(|\sin v/v|\le1/v\) and
\(|(\sin v/v)'|\le1/v+1/v^2\) gives the uniform bound
\((4/3+2/(65\pi a_{\min}))/a_{\min}\) on \(|f_m'|\).
The replay uses a geometric tail with this bound.

The resulting squared coefficients in (MPX4) are less than the
following directed caps.

| Closed slab | Finite head \(k\) | Final cap |
|---|---:|---:|
| [.892,.900] | .991 | .997350 |
| [.900,.906] | .990 | .996658 |
| [.906,.909] | .987 | .993797 |
| [.909,.912] | .987 | .993993 |
| [.912,.914] | .985 | .992115 |
| [.914,.916] | .987 | .994273 |
| [.916,.918] | .984 | .991426 |
| [.918,.920] | .987 | .994616 |

The common fixed-palette range \([.220,.221]\) at .920 can instead
bound \(2f_m(a)^2\) over the whole amplitude interval before the
matrix comparison, since it is then the coefficient of a single
positive radial form. With the same directed row this gives a
total coefficient below .998084.

Since every cap is strictly less than one, (MPX1) gives a negative
excess whenever its weighted squared width defect is positive.
The proof also gives a quantitative relative reserve. There is
no restriction on the radial support of any label, angular shape
or position, physical head, or regularity of the width law.

[Directed replay](check_three_cell_mixed_equal_pair.py).

Replay with

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_mixed_equal_pair.py

Use the fixed-palette option to replay the additional endpoint.
