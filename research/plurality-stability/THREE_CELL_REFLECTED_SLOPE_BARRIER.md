# One finite arm determines a separated maximizer

## SB1. A fixed slope tolerance up to correlation one

Let \(A\) be an ordinary balanced planar three-cell Gaussian
noise-stability maximizer at \(.93\le r<1\). Suppose an affine
line separates cells 1 and 2 up to null sets. By the
[separation theorem](THREE_CELL_AFFINE_SEPARATION_ALL_CORRELATIONS.md)
the line is centered. Use orthonormal coordinates in which the
third cell lies above \(h_+(x)\) on the right and above
\(h_-(-x)\) on the left. The two base cells fill their respective
sides below the graphs. Set
\[
 \sigma=\sqrt{1-r^2},\qquad k=1/\sqrt3,\qquad
 w(x)=1-.35e^{-.83x},\qquad R=\max(2,10\sigma).
\]
If **either** outward graph satisfies
\[
             |h_\pm'(u)-k|\le .25 w(u/\sigma)
                           \qquad(0\le u\le R),                \tag{1}
\]
then \(A\) is the centered regular simplex up to symmetries
and null sets. In particular the constant bound .16 suffices.
At .98 one need only inspect one arm out to horizontal coordinate 2.
There is no assumption on prices, the position of the junction,
the other arm or the tails. For an actual maximizer with one
central transposition symmetry the separated geometry follows
already from [RF1](THREE_CELL_REFLECTION_REDUCTION.md).

The proof uses the shared height distribution to get reflection,
then two bounds for the exact slope equation. A bound on the
angle propagates (1) without an exterior height guard. In the
central calculation, the displacement of the observation on the
graph is an integral of the very slopes being averaged by the
winner equation. Keeping its sign gives strict contraction.
This proves a conditional exclusion across the gap. It gives
neither affine separation nor (1) for a general maximizer.

## SB2. Obtaining the second arm

Take the observed side to be \(+\), and write
\(h_0=h_+(0)=h_-(0)\). We use the
[common height law](THREE_CELL_AFFINE_GRAPH_REFLECTION_TESTS.md#the-common-height-distribution)
and [analytic junction criterion AE3](THREE_CELL_SEPARATED_ANALYTIC_ENDS.md#recovering-the-junction).
The law says \(h_+(\sigma S)\) and \(h_-(\sigma S)\) have the
same distribution for \(S\) standard half-normal. AE3 gives
reflection if both outgoing derivatives are nonzero. Its proof
allows an unbounded set of returns to the height \(h_0\).

On the observed side \(0<h_+'<.83\) up to 2.
Balance of its base cell implies
\(-1.8<h_0<.55\). Indeed for the lower violation the height is
negative up to 2, giving base mass at most
\(1/4+\Phi(-2)<1/3\), and for the upper violation it gives mass
at least \((\Phi(2)-1/2)\Phi(.55)>1/3\). Put
\[
 t=(1-r)h_0/\sigma,\quad
 a_\pm(s)=\Phi((h_\pm(\sigma s)-r h_0)/\sigma),\quad
 B_\pm=\mathbb E[S a_\pm(S)]/\mathbb E S .
\]
Then \(|t|<.35\). The two \(a\)'s have common law, and \(a_+\)
exceeds .36 through \(s=10\) since \(\Phi(-.35)>.36\).
Both have probability below \(10^{-20}\) of falling below .36.

For a set of half-normal probability \(p\), its first moment
divided by \(\mathbb E S\) is between
\[
 l(p)=1-e^{-(\operatorname{erf}^{-1}p)^2},\qquad
 u(p)=e^{-(\operatorname{erf}^{-1}(1-p))^2}.
\]
Use the bottom and top intervals of that probability. On
\(0\le p\le1\) we have \(u(p)-2l(p)<.46\) by evaluation
at opposite ends of 1000 equal intervals using monotonicity.
Below level .36, Cauchy–Schwarz bounds the missing normalized
moment by \(10^{-9}\). Layer cake at equal probabilities thus
gives \(B_+-2B_-<0\) and its reverse with the labels swapped.
Here the contribution below .36 in each upper bound is at most
\(.36(-1+2\cdot10^{-9})\).

At the junction the outward horizontal derivative of the
base-minus-third score on either side is a positive multiple of
\(2B_\pm-B_\mp\), by differentiating the horizontal conditional
Gaussian. Indeed the conditional base probabilities on their own
sides are \(a_\pm\), and the third score is one minus their sum
after averaging over the two sides. Vertical derivatives of these
contrasts are strictly negative. Both slopes are therefore positive
and AE3 applies. This argument also proves reflection under just
the probability bound on the common law of the \(a\)'s.

## SB3. No slope or height assumption beyond the observation

Write \(h\) for the common height. In noise units put
\[
 H(x)=h(\sigma x)/\sigma,\quad Y=H-H(0),\quad m=H',\quad
 z=rx,\quad D=(1-r)H(x)=t+(1-r)Y(x).
\]
By RF1, \(m>0\) and is bounded, with no numerical bound assumed.
Write \(\phi,\Phi\) for the standard normal density and distribution.
With \(s\ge0\) define the rows
\[
 A_\pm(x,s)=\phi(s\mp z)\phi(H(s)-rH(x)),\quad
 K=2A_+-A_-,\quad I=\int A_-\,ds,\quad
 J=\phi(z)\Phi(t-rY(x)),\qquad D_+=\int K\,ds+2I .
\]
All single integrals hereafter are on the positive half-line.
The two translation equations [RF3](THREE_CELL_REFLECTION_REDUCTION.md#the-graph-escapes-in-both-coordinates)
give exactly
\[
                 D_+ m(x)=\int K m(s)\,ds+J.                    \tag{2}
\]
In particular \(K>0\). To propagate without a slope guard use
\(\lambda=x+Y(x)\), \(\theta=m/(1+m)\), and
\[
 L=\lambda(R/\sigma)\ge13.2,\qquad
 B(x)=\int K\,d\lambda(s)+J+2I=D_+(1+m(x)).
\]
For \(b\in[0,1]\) the equation for the angle variable is
\[
 B(\theta-b)=\int K(\theta(s)-b)d\lambda(s)+(1-b)J-2bI .        \tag{3}
\]
This is the intrinsic formulation of
[RP7](THREE_CELL_REFLECTED_SLOPE_PROPAGATION.md#slope-angle-propagation-using-only-coarse-height-growth).
We need a one-sided bound first because \(Y/x\) is unknown.

Let \(a=(1-r)x,\ P=\phi(a)\phi(D)\) and
\[
 g(x)=\min(1,e^{-4(\lambda(x)-L+3)}).
\]
For \(\lambda(x)\ge L\),
\[
         \int K(x,s)(g(s)-g(x))\,d\lambda(s)>5P g(x).          \tag{4}
\]
Indeed \(A_+\le K\le2A_+\). At backward intrinsic displacement
\(v\in[2,3]\), the two nonnegative coordinate decrements sum
to \(v\). The ratio \(A_+/P\) is at least
\(\exp(-v^2/2-.35v)\) as \(a\ge0,\ D\ge-.35\). Thus this interval
alone supplies more than \(e^{-5.55}(e^8-1)>11\) in units of
\(Pg(x)\), while the other backward contributions are nonnegative.
All forward losses together cost at most
\(2\int_0^\infty e^{-v^2/4+.35v}dv<6\), using the sum of squares
of the increments.

With \(\epsilon=.0008\), on this same tail we have
\[
 \frac J P\le4e^{-.14\lambda^2}<5\epsilon g(x),\qquad
 \frac{2I}P\le4e^{-.12\lambda^2}<5\epsilon g(x)
                             \quad\text{if } Y(x)\le .84x.    \tag{5}
\]
For the first bound use
\((rY-t)_+^2\ge r^2 Y^2/2-t^2\), \(D^2\le2t^2+2(.07Y)^2\),
and \(z^2-a^2\ge.86x^2\). The ratio is at most
\(4e^{-.43 x^2-.21Y^2}\). For the second use
\(I\le\phi(0)\Phi(-z)\), \(\Phi(-z)\le e^{-z^2/2}/2\)
and \(|D|\le.35+.07(.84)x,\ x\ge10\).
This gives \(2I/P\le4e^{-.42x^2}\).
For the strict inequalities maximize
\(-.12\lambda^2+4(\lambda-L+3)\) at \(L\ge13.2,\ \lambda\ge L\).

Compare \(\theta\) with \(b+\epsilon(1-g)\) for
\(b=(k+.25)/(1+k+.25)\). On the observed part this is an upper
bound. Off it (4) and the first bound of (5) make it a
supersolution of (3), dropping the favorable \(-2bI\).
The comparison gives \(m\le k+.253<.84\) everywhere. Thus
\(Y\le .84x\), and applying the second bound of (5) to
\(b-\theta\), now with \(b=(k-.25)/(1+k-.25)\), gives
\(m\ge k-.253\). We used that changing the angle variable by
.0008 changes either endpoint slope by less than .003.

For clarity, these comparisons on the unbounded interval follow
by reversibility. The positive excess over a supersolution
vanishes on the observed part and is bounded above by its
average against \(K\,d\lambda(s)/\int K\,d\lambda\) elsewhere.
This Markov kernel has strictly positive density and finite
invariant measure proportional to
\(\exp[-\sigma^2(x^2+H(x)^2)/2](\int K\,d\lambda)d\lambda(x)\),
by symmetry after multiplying by the Gaussian marginal.
Finiteness follows from bounded \(m\) and bounded row integrals.
Integrating the inequality gives equality almost everywhere.
On the observed part this forces the excess to vanish everywhere
by positivity and continuity. The same argument applies with
\(ds\) in place of \(d\lambda\).

Consequently
\[
              M=\sup_{x\ge0}|m(x)-k|/w(x)\le .26               \tag{6}
\]
by (1) and \(.26w(10)>.253\). This propagation used neither an
exterior pressure estimate nor an assumed cone at infinity.

## SB4. A strict comparison on the central interval

Suppose \(M>0\). Balance now gives \(|t|\le .18 M\).
In fact the height lies between the affine graphs with intercept
\(h_0\) and slopes \(k\pm M\) in physical coordinates. Write
\(b(c)\) for the balanced intercept at slope \(c\).
By [the affine balance derivative](THREE_CELL_REFLECTED_AFFINE_WEDGE_COMPARISON.md#balance-and-the-stability-derivative),
\(-b'(c)\) is the mean of a normal of mean
\(-cb(c)/(1+c^2)\) and variance \(1/(1+c^2)\) conditioned
to be positive. For \(c\le k\), \(b(c)\ge0\), so this is at
most \(\sqrt{2/\pi}\) by monotone likelihood ratio. For \(c\ge k\)
it is at most \(\sqrt{2/\pi}/\sqrt{1+k^2}+|b(c)|/2\) by the
truncated normal mean formula. Up to a first hit of
\(|b(c)|=.9M\) this is less than .9, precluding a hit within
distance \(M\) of \(k\). Hence \(|h_0|\le.9M\), as required.

Put
\[
 \delta=m-k,\quad f(x)=\int_0^x\delta(s)ds,\quad
 F(x)=\int_0^x w(s)ds=x-\tfrac{.35}{.83}(1-e^{-.83x}).
\]
In particular \(|f|\le MF\). Equation (2) reads
\[
        D_+\delta(x)=\int K\delta(s)ds+J-2k I .                 \tag{7}
\]
For \(u=k(s-z)\), define
\[
 I_*=\int\phi(s+z)\phi(u)ds,\quad
 C=\tfrac32\phi(z)\phi(kz)-zI_*,\quad
 a_0=rF(x)+.18,\quad d_s=|F(s)-F(x)|+(1-r)F(x)+.18.
\]
At \(f=t=0\) the force \(J-2kI\) vanishes by the simplex
equation. The observation increment \(rf(x)-t\) is at most
\(Ma_0\) in absolute value and the increment \(f(s)-rf(x)+t\)
in the source density is at most \(Md_s\). Taylor expansion gives
\[
 J-2k I=-C(r f(x)-t)
   +2k\int \phi(s+z)u\phi(u)f(s)ds+\mathcal R,
\quad
 |\mathcal R|\le M^2\left(.121\phi(z)a_0^2+
                .4k\int\phi(s+z)d_s^2 ds\right).              \tag{8}
\]
Here \(|\phi'|<.242,\ |\phi''|<.4\).
The observation coefficient
\(\phi(z)\phi(kz)+2k\int\phi(s+z)u\phi(u)ds=C\) follows
by integrating the derivative of \(\phi(s+z)\phi(u)\) in \(s\)
and using \(3k^2=1\).

The decisive cancellation is to keep
\(-rC f(x)=-rC\int_0^x\delta(s)ds\) **inside** the first
integral of (7). Its absolute kernel is
\(|K-rC1_{s<x}|\). Thus \(D_+(w(x)-|\delta(x)|/M)\) is
bounded below by
\[
\begin{split}
 &rC F(x)-.18|C|-.121(.26)\phi(z)a_0^2\\
 &+\int\big[ K(w(x)-w(s))+2w(x) A_-
       -2w(s)1_{s<x}(rC-K)_+\\
 &\hspace{47mm} -2k\phi(s+z)|u|\phi(u)F(s)
                       -.4(.26)k\phi(s+z)d_s^2 \big]ds.        \tag{9}
\end{split}
\]
The bound holds for every admissible graph using its actual
values of \(K,A_-\). In the integral it suffices to allow
\(\phi(H(s)-rH(x))\) to range over
\(\phi(u+[-.26,.26]d_s)\), with no choice of slopes needed.

The [interval calculation](check_three_cell_reflected_slope_barrier.cpp)
bounds (9) below by \(10^{-6}\) throughout
\(0\le x\le6,\ .93\le r\le1\). It covers \(x,r\) by intervals
of initial widths .02 and .01, using 700 equal panels for \(s\)
on \([0,14]\). First enclose \(I_*\), then (9). Include the
negative part on any panel possibly meeting \(s<x\).
Beyond 14 the omitted \(I_*\) and the possible negative cost
in (9) are each below \(10^{-10}\). Indeed the latter is at most
\(4\Phi(-8)+100\Phi(-13)\), using \(|u|\phi(u)<.25\),
\(F(s)\le s,\ d_s\le s+1\) and the Gaussian first and second
tail moments. Bisect both parameter intervals and halve panel
lengths on undecided boxes. The numbers certified at the three
depths are 1846, 898 and 472.

## SB5. Strict contraction on the unbounded graph

For \(x\ge6\) the mean value theorem in (7) gives
\[
 |J-2kI|/M\le \phi(z)(.4x+1).
\]
Use the increments in (8) before expansion and
\(\phi(s+z)\le\phi(z)e^{-zs}\), with \(d_s\le s+x+.18\).
We claim
\[
 \int K(w(x)-w(s))ds
       \ge .035e^{-.83x}P > 2\phi(z)(.4x+1).                   \tag{10}
\]
For the last inequality use \(a\le.07x,\ |D|\le.059x+.047\).
It holds at 6 and the ratio of the indicated lower bound to
the right side increases thereafter by logarithmic differentiation.

For the first inequality pair \(s=x-v,x+v\) for \(0<v\le2.2\)
and write \(K_-,K_+\) for these two values of \(K\).
Let \(l=H(x)-H(x-v)\) and \(j=H(x+v)-H(x)\). Both are between
\((k-.26)v\) and \((k+.26)v\).
The log ratio of the same-side Gaussian factors is
\(2av+D(l+j)+(j^2-l^2)/2\).
The additional factor \(2-e^{-2zs}\) in \(K\) costs at most
\(.001v\) in the log ratio, using its log derivative on
\(s\ge x-2.2\). Since \(D\ge-.047\), this gives
\[
  \log(K_-/K_+)\ge-.08v-.301v^2,\qquad
  K_-/P\ge 1.9e^{-.853v^2-.04v}.
\]
The factor \(2-e^{-2zs}\) exceeds 1.9 on this range. After extracting \(.35e^{-.83x}P\), the paired contribution
is at least
\[
 1.9 e^{-.853v^2-.04v}(e^{.83v}-1)
                     (1-e^{-(.75-.301v)v}).
\]
This is nonnegative and integrates to more than \(1.9(.16)\) on
\([.2,2]\) by lower rectangles of width .1, using a lower bound
on each factor separately. For \(v>2.2\) the entire negative
contribution in the same units is at most
\(2\int_{2.2}^\infty e^{-v^2/2+.04v}dv<.08\).
This gives \(1.9(.16)-.08>.10\), proving (10).

On \([0,6]\), (9) gives \(|\delta|\le(1-\eta)Mw\) for
some \(0<\eta<1/2\) since \(D_+\) is bounded.
On the tail (10) makes \((1-\eta)Mw\) a supersolution of
the absolute-value bound from (7), since
\(D_+w-\int K w=\int K(w(x)-w(s))ds+2Iw(x)\).
The reversible comparison in SB3 with \(ds\) gives the same
bound everywhere, contradicting the definition of \(M\).
Thus \(m=k\) globally, and balance makes the intercept zero.

## Reproduction and scope of the calculation

Run with Python and python-flint and a binary64 C++17 compiler
using round-to-nearest,

    python3 check_three_cell_reflected_slope_barrier.py
    g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math check_three_cell_reflected_slope_barrier.cpp -o /tmp/pis-slope
    /tmp/pis-slope

The [scalar checker](check_three_cell_reflected_slope_barrier.py)
uses ball arithmetic. For (9), the C++ checker pads each
interval endpoint by \(4\cdot10^{-12}\) after arithmetic.
Endpoints have magnitude below \(10^4\) (at most 2800 summands,
each bounded in absolute value by 3, with \(s\le14,\ z\le6\)).
This exceeds a full binary64 spacing there. Decimal constants
for \(k,\phi(0),.35/.83\) are within \(10^{-14}\), and panel
endpoints are quotients of small exact integers.
The exponential routine uses the alternating Taylor polynomial
through degree 16 at \(a/256\in[0,1]\) for \(e^{-a}\).
Its error before squaring is at most \(1/17!+10^{-14}\):
the 16 nested steps have intermediate magnitudes at most two,
each step adds at most \(6\cdot10^{-16}\), and earlier errors
have multipliers at most one. Eight squarings with error
recursion \(E\mapsto 2E+E^2+3\cdot10^{-16}\) give less than
\(10^{-10}\), the padding used. Negative input endpoints from
interval overestimation are clipped to zero only on quantities
known to be nonnegative. These checks cover the scalar and
integral bounds in the argument. They do not test whether an
unknown maximizing partition has a separating line or satisfies (1).
