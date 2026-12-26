# A vanishing mixed error from the angular centroid deficit

[WT1](THREE_CELL_WINNER_TRACE.md) bounds the error of fitting a
circular trace by two terms. Its first term counts the smoothing
of a perfectly straight step. Here we remove that term in the
small-excess limit. The price is a loss in the exponent. The
argument uses both sides of the comparison circle.

## ACE1. Annular estimate

Work with a measurable three-label partition \(A\) in the Euclidean
plane, using unit noise coordinates. Set \(f=\phi(0)\) for the standard
normal density \(\phi\), \(G_\sigma\) the planar centered Gaussian
density of deviation \(\sigma\), and
\[
 u_i=G_{1/\sqrt2}*1_{A_i},\quad v_i=F(u_i),\quad
 U=\sum_i u_i(1-u_i)
\]
with the [CSP1 clock](THREE_CELL_SMOOTHED_SCORE_PENALTY.md).
Use the annulus \(L=[a-20,b+20]\) in radial coordinates,
\(a\ge200,\ \ell=b-a\ge40\). Put
\[
 D(s)=\sum_i(1-\max_{\partial B_s}v_i),\qquad
 \xi(s)=\frac{1}{2f}\int_{\partial B_s}U\,ds_{\rm arc}-3+3D(s),
 \qquad \lambda=\frac1\ell\int_L\xi(s)\,ds .
\]
Choose \(0<\eta\le.04\), with \(2\lambda<\eta\). Assume at almost
every \(x\) of label \(i\) in this annulus
\[
          (G_1*1_{A_j})(x)\le 1/2+\eta/4\qquad(j\ne i).          \tag{1}
\]
There are no regularity or connectivity assumptions. At a maximizer
in WT1 the price bound and the change of Gaussian in its mismatch
proof give (1) for \(\eta\ge10^{-8}\), and one can use the actual
perturbation in place of that fixed tolerance.

Put
\[
 R=2\sqrt{\log(4/\eta)},\quad
 K=\frac R{4\pi}\log(4R/\eta),\quad B=30\eta+\lambda ,
\quad
 C=\frac{4B+20(1+K)\lambda/\eta^2+
                3\sqrt{B\lambda}/\eta}{1-2\lambda/\eta}.
\]
There is a radius \(q\in[a,b]\) and a three-arc trace \(T_q\)
with all labels represented, continued radially, such that
\[
 \int_{-20}^{20}\phi(t)\int_{\partial B_{q+t}}
       1_{\{A\ne T_q\}}\,ds_{\rm arc}\,dt\le C .                \tag{2}
\]
In particular the mixed integral of WT1 through displacement 20
with this radial comparison is at most \(C^2/4\). If the three
jumps are continued on lines as rays from a vertex within \(zq\)
of the center, \(0\le z\le1/2\), using the corresponding labels,
then the mixed integral is at most
\[
                  \frac14\left(C+\frac{9fz}{\sqrt{1-z^2}}\right)^2 .
                                                                  \tag{3}
\]
In particular, when \(\lambda\downarrow0\) and (1) holds at
\(\eta=\lambda^{1/3}\sqrt{\log(1/\lambda)}\), we have
\(C=O(\eta)\) since \(K=O(\log^{3/2}(1/\eta))\).
The resulting mixed bound is
\(O(\lambda^{2/3}\log(1/\lambda)+z^2)\). The vertex and its
distance must still come from a filling comparison.

## Proof

### Directional deficit

Let \(I(p)=\phi(\Phi^{-1}(p))\), \(w(p)=p(1-p)/I(p)\),
and \(\tau\) the unit tangent. At a fixed \(x\) write
\(m_i=\mathbb E[(\tau\cdot Z)1_{A_i}(x+Z/\sqrt2)]\)
for a standard planar Gaussian \(Z\). By CSP1,
\[
 d(x)=U-f\sum_i|\partial_\tau v_i|
      =\sum_i w(u_i)(I(u_i)-|m_i|)\ge0 .
\]
Use continuous limits at the endpoints. Write \(V(s)\) for half
the summed tangential variation on the circle. As in
[RTR1](THREE_CELL_RADIAL_TRACE.md), the sum of the three ranges
is at least \(3-2D\). Thus \(\xi\) is the sum of the circle
integral of \(d/(2f)\), the nonnegative \(V-3+2D\), and \(D\).

We need two consequences at a point.

* If the largest probability \(p=\max u_i\) is below
  \(1/2-2\eta\), then \(d\ge\eta\). Indeed the smallest probability
  \(m\) exceeds \(4\eta\), and the middle one is at least
  \(1/2-m/2\). The three signed moments sum to zero, so their
  absolute values sum to at most \(2I(p)\). On \([1/3,1/2]\)
  the derivative \(I'=-\Phi^{-1}\) is at most \(1/2\), since
  \(\Phi(1/2)\ge1/2+\phi(1/2)/2>2/3\).
  Thus the sum of unweighted deficits is at least
  \(I(m)-m/4\ge(2/3)I(m)\) by concavity and \(I(m)\ge2fm\).
  The smallest weight is \(w(m)\) by the derivative formula
  for \(F\) in CSP1. This gives \(d\ge2m(1-m)/3\).
* If \(p\ge1/2+2\eta\) and its label \(j\) differs from the
  actual label, then \(d\ge\eta^2/(10K)\). By (1) and the disk
  likelihood ratio argument of WT1, \(p\le1-(.5-\eta/4)^2<.8\).
  In the \(Z\)-plane let \(E=\{Z:x+Z/\sqrt2\in A_j\}\).
  Orient the tangential coordinate \(y\) so its moment on \(E\)
  is nonnegative. Let \(H=\{y>c\}\) have standard probability
  \(p\), so \(-1<c<0\). Under deviation \(\sqrt2\), \(H\)
  has probability at least \(1/2+(p-1/2)/\sqrt2\) by concavity
  of \(\Phi\) on the positive axis. Under that same law \(E\)
  has probability at most \(1/2+\eta/4\).
  Thus \(H\setminus E\) has broad probability above \(\eta\).
  Remove \(|Z|>R\) and \(0<y-c<\eta/2\). Each costs at most
  \(\eta/4\) by the planar tail and marginal density. On the
  retained region Cauchy–Schwarz gives
  \[
   \eta^2/4\le
   \left(\int_{H\setminus E}(y-c)G_1\,dZ\right)
   \left(\int_{|Z|\le R,\ y-c\ge\eta/2}
                \frac{G_{\sqrt2}^2}{(y-c)G_1}\,dZ\right).
  \]
  The first integral is at most \(I(p)-|m_j|\) by matching
  masses. The second is at most \(K\), since
  \(G_{\sqrt2}^2/G_1=1/(8\pi)\), the transverse length is
  at most \(2R\), and \(y-c\le2R\). Finally \(w(p)\ge.16/f>.4\).
  This use of the likelihood ratio keeps only a logarithmic
  loss in passing between the two smoothing scales.

### The transition band and radial motion

Clip every \(v_i\) to \([.5-2.4\eta,.5+2.4\eta]\), obtaining
\(v_i^c\). On each circle the half variation of a clipped
coordinate is at most the band width plus its original half
variation minus its original range. Indeed split the variation
among the band and the two tails by truncation, and charge each
tail at least its range. Hence the clipped half variation summed
and integrated on \(L\) is at most
\(14.4\eta(\ell+40)+\int_L(V-3+2D)\).
We may add \(\int_L d\,dx/(2f)\) and still have at most \(B\ell\).

The area where \(|p-.5|\le2\eta\) is at most \(4B\ell\).
There an attaining coordinate has \(u_i(1-u_i)>.24\)
and is inside the band since \(\sup F'<1.2\). Integrate its
contribution using \(f|\partial_\tau v_i^c|\) and its share
of \(d\). This gives \(2f B\ell/.24<4B\ell\).
Also the clipped summed half variation in the full gradient is
at most \(B\ell\), since its excess over the tangential part is
at most the integral of \(d/(2f)\) by CSP1. By the same
Cauchy–Schwarz calculation as in WT1,
\[
                \int_L\sum_i|\partial_s v_i^c|\,dx
                       \le2\ell\sqrt{2B\lambda}.
\]

Retain \(\xi(q)<\eta/2\) on \([a,b]\), losing length at most
\(2\lambda\ell/\eta\). At confidence \(.5+\eta\) every label
has a peak, and a repeated confident run would cost \(2\eta\)
above the sum of ranges by the RTR1 argument. Therefore the
cyclic trace has exactly three jumps. If \(p>.5+2\eta\) at
\((q+t)\omega\) and its label is actual but disagrees with
this trace, its clipped score changes by at least \(\eta\)
along the radius since \(F(p)\ge p\).

Average the left side of (2) over retained \(q\), using these
measurable bounds. The transition band costs at most \(4B\ell\).
The two pointwise deficit cases together cost at most
\(20(1+K)\lambda\ell/\eta^2\) by the integral of \(d\).
The radial changes cost at most \(3\ell\sqrt{B\lambda}/\eta\)
by the arc-length ratio bound \(1.25\) on the shell and
\(1.25(2f)2\sqrt2<3\). Here \(2f\) bounds the integral of
\(|t|\phi(t)\) on the two-sided window. Division gives (2).

### Mixed pairs

For endpoints at inward and outward depths \(s,t\ge0\), their
distance is at least \(s+t\), so \(G_1(x-y)\le\phi(s)\phi(t)\).
The mixed integral is at most the product of the two one-sided
integrals in (2), and hence at most one quarter of their squared
sum. For (3), a line at distance \(d\le zq\) changes angle at
radius \(r\) with speed \(d/(r\sqrt{r^2-d^2})\).
When \(a\ge200\) the entire shell has radii between \(.9q\)
and \(1.1q\). Multiplying by the evaluated radius, the swept
length per unit radial change is at most
\[
     \frac{1.1 z}{.9\sqrt{.81-z^2}}
       \le\frac{1.5 z}{\sqrt{1-z^2}}\qquad(0\le z\le.5).
\]
The three rays cost at most \(3(2f)(1.5)z/\sqrt{1-z^2}\),
which proves (3).

## Scope

This is a conditional annular estimate. The available WT1
budget does not yet make it competitive there. Even using
only \(75000/(b-a)=.009375\) as the excess allowance and
ignoring the extra \(D\) term and padding, the term
\(20\lambda/\eta^2\) at that allowance exceeds 117
for \(\eta\le.04\). No additional unrestricted interval
is claimed. A sharper argument should estimate mismatch
on the two sides together before choosing a threshold.
