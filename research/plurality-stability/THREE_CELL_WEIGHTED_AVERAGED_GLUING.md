# Gaussian score-regret control of averaged gluing

Let \(A\) be an ordinary balanced planar partition, \(T\) a
centered labeled regular simplex, \(e=\sqrt{2(1-r)}\), and
\(d=1_A-1_T\). For any measurable physical region \(E\) define the
nonnegative exact score regret
\[
 L(E)=-\langle 1_Ed,T_r1_T\rangle_{\gamma_2}.
\]
The three weighted terms below all concern this same partition.
Put \(a^2=(1+r)/2\), \(b=a/\sqrt r\), \(\alpha=e^2/(4a^2)\),
\(w(p)=\exp(-\alpha|p|^2)\), and \(C_e=(2\pi r)^{-1}\).
We use \(r\ge9/10\). For \(R\ge1\) set
\[
 \mathcal A_R=B_{3eR}\setminus B_{eR/2},\qquad
 \xi_R(t)=
 \begin{cases}
 1,&0\le t\le R,\\
 2-t/R,&R<t<2R,\\
 0,&t\ge2R.
 \end{cases}
\]

Suppose \(A\) is a global maximizer with centered volume prices
\(\beta\), in the convention that the first stability variation
is \(2\beta\) times the volume variation. Assume
\(\gamma_2(A\ne T)\le10^{-8}\), \(8eR^2\le10^{-12}\), and
\(2R\le10^{-4}e^{-2/3}\). Let \(m_R\) be the Euclidean area
of \(\{A(e\,\cdot)\ne T\}\cap B_R\). Then
\[
 \begin{split}
 \frac{10^{-8}}{R^2} L(B_{eR})
  +\frac{4\cdot10^{-9}}{R^3}e^2C_e m_R^2
 \le{}& \frac{432}{R}L(\mathcal A_R)
      +288\exp(-R^2/24)L(\mathbb R^2)\\
      &-2\beta\cdot
             \int \xi_R(|x|/e)d(x)\,d\gamma_2(x).
 \end{split}                                                     \tag{WG1}
\]
The exterior may have arbitrary transfer depth and topology. The
last term keeps the signed price projection. Ordinary balance
alone does not force its sign. If every interior replacement
at radii \(s\in[R,2R]\) balances exactly, the price term and the
coarse-distance and \(8eR^2\) guards may all be dropped. The bounds on
\(r\) and on the
compact-truncation radius still apply.

## The exact global row and Gaussian interaction

In the noise coordinates \(x=ep,y=eq\), write \(K(p,q)=
w(p)w(q)\phi_b^{(2)}(p-q)\), where the joint density in the
rescaled agreement difference carries the factor \(e^2C_e\)
and \(\phi_b^{(2)}\) is the planar Gaussian density with
standard deviation \(b\). This is (ET2).
Completing the square in the reference score gives the exact
row, valid at every \(p\),
\[
 \int K(p,q)(1_{T_i}-1_{T_j})(q)\,dq
 =r\exp[-\alpha(1+r)|p|^2]\ell_{a/r,ij}(p),             \tag{WG2}
\]
where \(\ell_{v,ij}\) is the centered convolved contrast with
standard deviation \(v\). Indeed \(1+2\alpha b^2=1/r\),
so the conditional mean and covariance after multiplying the
second factor by \(w(q)\) are \(rp\) and \(a^2I\). Dilation
invariance of the cone converts that score to the centered
one with scale \(a/r\).

For a transfer out of \(T_i\), write \(p=(t,\sigma)\) in tangent
and normal coordinates of the \(ij\) ray, oriented into \(T_i\).
Then \(\sigma\ge0\), \(t\ge-\sigma/\sqrt3\), and reflection in the
pair line gives
\[
 \ell_{v,ij}(p)=\int_0^\infty
 [\phi_v(u-\sigma)-\phi_v(u+\sigma)]
         \Phi((t+u/\sqrt3)/v)\,du .
\]
Here \(\phi_v\) is the one-dimensional Gaussian density of
standard deviation \(v\), and \(\Phi\) is the standard normal cdf.
Restrict to \(u\ge\sigma\), where the cdf factor is at least \(1/2\).
This gives \((\Phi(2\sigma/v)-1/2)/2\) as a lower bound. For
\(v^2\in[1,3/2]\), it is at least \(\min(\sigma,1)/5\):
at \(\sigma=1\) the Mills bound gives
\(1-\Phi(2/v)\le\phi(8/5)/(8/5)<1/10\), and the function of
\(\sigma\) is increasing and concave on the positive half-line.
Both \(a/r\) and \(b\) fall in this variance range. Since
\(1+r\le2\) and \(r\ge9/10\), (WG2) implies the global lower
bound \(w(p)^2\min(\sigma,1)/6\) for the normalized row on
every transfer, including unbounded \(p\).

Let \(D_j\) be any measurable subset of the defect set in noise
coordinates, and write \(\mathscr L(D_j)=L(eD_j)/(e^2C_e)\).
Decompose \(D_j\) into the six ordered transfers and then into
the depths below and above one. The scalar Gaussian energy of
\(w1_{D_j}\) at scale \(\sqrt2 b\) is at most
\(72\mathscr L(D_j)\). In fact each thick part has energy at
most its squared norm. For a thin part \(F\), let
\(m_w(z)=\int_0^1 w(z,s)1_F(z,s)\,ds\) in its own pair
coordinates. Since \(w(z,s)=w(z,0)\exp(-\alpha s^2)\),
\[
                 m_w(z)^2\le3\int_0^1s w(z,s)^2 1_F(z,s)\,ds .
\]
This follows from \((\int_0^1 1_F ds)^2\le2\int_0^1s1_F ds\)
and \(2\exp(2\alpha)\le3\) for \(r\ge.9\).
Bound the normal Gaussian density at scale \(\sqrt2 b\) by
\(1/3\), then use the tangent convolution norm one.
Cauchy--Schwarz in the positive scalar convolution form
combines the at most twelve terms with a factor twelve.
The global row bound pays all of their integrals with factor
six. No bound on \(D_j\) or its distance from the origin enters.
A second application of Cauchy--Schwarz bounds the bilinear
pairing by \(72\sqrt{\mathscr L(D_1)\mathscr L(D_2)}\).

## The averaged signed mixed interaction

In noise coordinates set \(v(p)=d(ep)\). Write
\[
 \mathscr B_s=\iint_{|p|\le s<|q|}K(p,q)v(p)\cdot v(q)\,dp\,dq.
\]
Using both defect endpoints and then averaging as in (AG2) gives
\[
 \frac1R\int_R^{2R}|\mathscr B_s|\,ds
 \le \frac{216}{R}\mathscr L(B_{3R}\setminus B_{R/2})
              +144\exp(-R^2/24)\mathscr L(\mathbb R^2).            \tag{WG3}
\]
Indeed \(|v(p)\cdot v(q)|\le2\) on the paired defect points.
For pairs with both endpoints in the annulus, the length of
admissible separating radii in either order sums to at most
\(|p-q|\), giving the factor \(1/(2R)\) by symmetrizing.
Use \(|z|\phi_b^{(2)}(z)\le3\phi_{\sqrt2 b}^{(2)}(z)\).
Other pairs have separation at least \(R/2\) for each cut, so
\(\phi_b^{(2)}(p-q)\le2\exp(-R^2/24)\phi_{\sqrt2 b}^{(2)}(p-q)\)
there. Use the bilinear bound above and
\(\sqrt{\mathscr L(B_s)\mathscr L(B_s^c)}\le
\mathscr L(\mathbb R^2)/2\).

## Explicit centered trapping for the compact truncations

These constants make (ET1) explicit on the compact truncations.
Let \(s\ge1\), \(s\le10^{-4}e^{-2/3}\), and \(U\) coincide
with \(T\) outside \(B_s\) in noise coordinates. Let \(\bar L\)
be the integral of the Euclidean score regrets over the layer
partitions \(U_u\) of (ET1), equivalently the Euclidean score
row with weight \(w^2\) on each transfer point. Let
\(\overline\Delta\) be their integrated Euclidean deficits and
\(\mathscr\Delta\) the physical Gaussian deficit of the scaled
competitor divided by \(e^2C_e\). Then
\[
 |\mathscr L-\bar L|\le200e^2(s+1)\bar L,\qquad
 |\mathscr\Delta-\overline\Delta|\le640e^2(s+1)\bar L.     \tag{WG4}
\]
For the row part use the reflected difference from (ET1),
bounded by \(2\min(\text{depth},1)(1+|z|)\) at displacement
\(z=q-p\). Here \(e^2s\le.01\) and
\[
 |w(q)/w(p)-1|
 \le(e^2/3)(2s|z|+|z|^2)\exp(|z|/100).
\]
Use \(\exp(|z|/100)\phi_b^{(2)}(z)\le2.01\phi_{\sqrt2 b}^{(2)}(z)\).
The first three norm moments under that Gaussian are at most
\(3,6,20\), giving error at most
\(40e^2(s+1)\min(\text{depth},1)\) before the factor \(w(p)^2\).
Divide by the reflected row bound \(1/5\) above to get the first
inequality. In the quadratic part the product differs from the
layer minimum by at most
\((2/3)e^2s |p-q|w(p)w(q)\). The thin/thick argument in the
global interaction proof works with \(\bar L\) instead of
\(\mathscr L\), with factor \(60\). Multiply by the vector norm
factor two and the displacement bound factor three to get
\(240e^2s\bar L\). Adding twice the row error gives the second
inequality in (WG4).

The layer cuts satisfy (QJ17) with bound
\((1.2\cdot10^7 s^2)^{-1} L_b(U_u)\), by dilation.
Their pinned mismatch coercivity from (QJ6) is at least
\(m_u^2/(12\cdot10^6s^3)\), where \(m_u\) is the mismatch area
in the original noise coordinates. Indeed for \(s/b\ge1\) the
rescaling gives \(b m_u^2/(8\cdot10^6s^3)\); if \(s/b<1\)
use radius one and \(b^2\le3/2\).
At least \(99/100\) of the layer weights leave the whole
defect unchanged, since \(w^2\ge99/100\) on \(B_s\).
Use half of each lower bound and subtract (WG4).
The loss times \(s^2\) is at most \(1.28\cdot10^{-9}\)
since \(e^2s^3\le10^{-12}\), and the row distortion is at
most \(4\cdot10^{-10}\). Thus the normalized exact Gaussian
deficit satisfies
\[
 \mathscr\Delta\ge \frac{4\cdot10^{-8}}{s^2}\mathscr L
                       +\frac{4\cdot10^{-8}}{s^3}m_s^2.         \tag{WG5}
\]
This uses neither global balance nor a topology condition.

## Why averaging needs only one signed scalar price condition

For each \(s\), use \(U_s=A\) inside \(B_{es}\) and \(T\)
outside for (WG5). Form the opposite replacement \(V_s\),
equal to \(T\) inside and \(A\) outside. Its exact physical
stability gain is \(e^2C_e(\mathscr\Delta(U_s)-2\mathscr B_s)\).
The signed Gaussian repair before flattening in (VN7), also
used in (PG1), bounds this gain above by
\[
      -2 \beta\cdot\int_{B_{es}}d\,d\gamma_2+
       1.5\cdot10^{23}e^5\phi_a^{(2)}(0)^2m_s^2 .
\]
Our \(8eR^2\) guard permits every such repair with physical
center zero and \(M=1\). Since \(\phi_a^{(2)}(0)^2/C_e<1\)
and \(e^3s^3\le(5\cdot10^{-13})^3\), the loss in the coefficient
of \(m_s^2/s^3\) is below \(2\cdot10^{-14}\), leaving
\(3.9\cdot10^{-8}\). If all the opposite replacements are
already balanced, optimality bounds their gains by zero
without any repair. Average this necessary inequality over
\(s\in[R,2R]\). The inner energies and areas are monotone in
\(s\), so use their values at \(R\), and bound the denominators
by \((2R)^2,(2R)^3\). Use (WG3), and observe that the average
inner-cut indicator is \(\xi_R\). This proves (WG1).

An actual maximizer with nontrivial core defect therefore needs
annular Gaussian score regret, distant interaction or adverse
signed price work. If the averaged price projection is
nonnegative, it pays no cost even if no individual hard cut
preserves the masses. Excluding a core defect requires an independent
bound on the annular regret and the signed price projection. Ordinary balance
leaves the weighted projection \(\int\xi_R d\) free. Even thin
annular strips can carry significant regret when the whole
tripod translates coherently across the annulus.

## Dependencies

[Gaussian factorization and layer transfer (ET1)–(ET2)](EUCLIDEAN_SIMPLEX_JUNCTION_TRANSFER.md)
· [Euclidean coercivity (QJ6), (QJ17)](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
· [Averaging across radii (AG2)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md)
· [Price-adjusted Gaussian repair (VN7)](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#price-adjusted-second-order-repair-of-a-microscopic-replacement)
· [The Gaussian replacement identity (PG1)](THREE_CELL_EXACT_PRICED_CORE_GLUING.md)
