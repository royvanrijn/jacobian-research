# Consecutive factorial moments for two increasing unit gaps

**Theorem.** Suppose that after omitting equal rows and possibly
interchanging the monomials the two exponent columns differ in
exactly the rows
\[
                (H,H+1),\qquad (K,K+1),\qquad 0\le H\le K .
\]
Here the heights are integers. The ordinary factorial moment
polynomials in the coefficient ratio are coprime at every pair
of positive consecutive orders over every characteristic-zero
field.

Thus in any finite dimension SFC(2) holds for coordinatewise
comparable exponent columns with sum of absolute differences
at most two. Indeed a single differing row reduces to the
[univariate theorem](ORDINARY_BINOMIAL_RESIDUAL_REGION.md).
If \(H=0<K\) use the [shared and private unit theorem](MULTIVARIATE_ONE_PRIVATE_SHARED_UNIT_ALL_SHAPES.md).
For \(H=K=0\) the [private degree two theorem](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md)
applies at zero shared curvature. We prove the assertion for
positive heights below. Reversal inverts the coefficient ratio
and zero is never a root. Rational Bézout identities suffice
for the field assertion.

The [bivariate reduction of Edo and van den Essen](https://arxiv.org/pdf/1304.3956#page=11)
in Theorem 3.2 identifies the consecutive coprimality test.
Neither of the two cases in their Proposition 3.5 has both
entries positive on each changing row. Here all heights and all
orders are allowed for the stated gaps. The proof does not give
a result for two *oppositely* oriented unit gaps or for arbitrary
independent scalings of the moments.

## Strategy

The [height theorem](MULTIVARIATE_TWO_GAMMA_HEIGHT_BOUND.md)
reduces the positive-height problem to
\[
 3\le H\le17,\quad H\le K<100000,\quad H+K>40,\quad
                       9(H+K)>HK .                            \tag{1}
\]
It also recalls the short-order results, so take \(n\ge14\),
\(N=n+1\). There are 699,843 height pairs in (1). We give a
finite certificate uniform in the unbounded order \(n\).
The main step is to transport three values of the upper
moment along a path of shape changes, keeping the dependence
on the lower zero in a single complex variable. The transport
is linear even when an intermediate moment vanishes.

In the resulting product we separate the contribution of the
unknown derivative ratio at a lower zero. A boundary inequality
controls that contribution by the first entry. The first entry
itself has winding number zero by continuation from \(1/n=0\).
The two tests together exclude every common root. Each matrix
has size three regardless of the heights. Products in the long
part of the path can be enclosed by repeated squaring even when
both the factors and the number of factors vary.

## A rectangle and an initial bound

Use the notation
\[
 \begin{split}
 S&=H+K,\quad C=(H+1)(K+1),\quad M=C/(S-1),\\
 a&=nH+1,\quad b=nK+1,\qquad A_i=a+N+i,\quad B_j=b+N+j,\\
 P_m(z)&=\sum_{k=0}^m\binom mk(a)_k(b)_k z^k,\qquad D=z\partial_z .
 \end{split}
\]
Here \((u)_k\) is rising. The lower moment divided by the smaller
endpoint factorials is \(P_n\). The upper moment needs \(P_N\)
with its shapes **increased** by \(H,K\).

Fix a zero \(\xi\) of \(P_n\) and put
\[
 s=-1/\xi,\quad x=\frac{s}{n^2 C},\qquad
 h=1+a+b+\xi P_n''(\xi)/P_n'(\xi).
\]
The lower polynomial is squarefree by [two-Gamma interpolation](MULTIVARIATE_TWO_GAMMA_VELOCITY.md#the-derivative-ratio-for-unrestricted-shapes).
We use
\[
 \frac{HK-S-M}{C}\le\Re x\le 1+\frac{M}{C},\qquad
 |\Im x|\le \frac{2\sqrt{H(K+1)(S+2)}+M}{C},\qquad
                        |h|\ge0.65 n S .                       \tag{2}
\]
Here \(M\) has no ceiling. To see the first two bounds, use
[the matrix for the reciprocal zero](MULTIVARIATE_TWO_GAMMA_VELOCITY.md#locating-the-reciprocal-zero)
for \(s\), divided by \(n^2\). Its real diagonal is increasing
from at least \(HK-S\) to \(C\), the two diagonals at distance
one are skew-symmetric, and its second superdiagonal has norm
at most \(M\). The [Cauchy–Schwarz calculation](MULTIVARIATE_TWO_GAMMA_HEIGHT_BOUND.md#the-lower-zero)
bounds the imaginary contribution of the skew part by
\(2\sqrt{(K+1)(S+2)(1-\mu)(H+\mu)}\), where \(0\le\mu\le1\).
Since \((1-\mu)(H+\mu)\le H\), this proves the rectangle.
These matrix estimates use only \(H,K\ge1\).

For (1), \(S\ge41\) and \(H\le13\). Indeed if \(14\le H\le17\),
\(41-H>9H/(H-9)\), which suffices. We have
\(C\le(S+2)^2/4\le0.28 S^2,\ M\le0.29 S\), and the bound on
\(|\Im s|/n^2\) is at most \(7.7 S\) since
\(2\sqrt{13\cdot43/41}+0.29<7.7\).
Also \(|x|<1.5\), using \(M/C\le1/40\) and
\(2\sqrt H/(H+1)\le\sqrt3/2,\ (S+2)/(K+1)\le1+14/29\).
For \(0\le j<n\), \((a+j)(b+j)/n^2\) lies in \([HK,C]\).
Its distance from \(s/n^2\) is at most
\[
              \sqrt{(2S+1+M)^2+(7.7S)^2}<8.1S .
\]
Apply [recurrence (3) and its transfer](MULTIVARIATE_TWO_GAMMA_VELOCITY.md#interlacing-from-a-quadratic-form)
at \(\lambda=-s\). The moduli of the ratios \(c_{j+2}/c_{j+1}\)
are at least \(0.65n S\) by induction. The first ratio is
\(a+b+1\), and the triangle inequality for the next ratio
after division by \(n\) gives the lower bound
\[
              S-\frac{8.1}{0.65}-\frac{1.5\cdot0.28}{0.65^2}
                       >0.65 S .
\]
The term involving \(c_0\) is zero at the first induction step.
The last ratio is \(h\), proving (2).

## Three coordinates

For \(\theta=N-D\), define
\[
 Z_{0,0}=P_N,\qquad
 Z_{i+1,j}=(1-\theta/A_i)Z_{i,j},\qquad
 Z_{i,j+1}=(1-\theta/B_j)Z_{i,j}.
\]
The two shifts commute and preserve the leading coefficient.
Each adds one to the corresponding shape up to normalization.
Thus \(Z_{H,K}\) is the upper moment up to a nonzero scalar.
In the following identities evaluate after applying the operators
at \(z=\xi\). By [the contiguous identities](MULTIVARIATE_TWO_GAMMA_HEIGHT_BOUND.md#two-shape-indices),
\[
 Z_{1,0}=Z_{0,0}=\xi h(DP_n)(\xi)\ne0,\qquad
 \delta=\frac{Z_{1,1}-Z_{1,0}}{Z_{1,0}}=\frac{sN}{A_0B_0 h}.
\]
By (2), \(A_0B_0\ge n^2 C,\ N/n\le15/14\) and \(|x|<1.5\),
\[
                    |\delta|<3/S .                            \tag{3}
\]

Start at \(i=1,\ j=0\) and keep the column with entries
\[
   p=Z_{i,j},\qquad q=Z_{i,j}-Z_{i-1,j},\qquad
   r=Z_{i,j+1}-Z_{i,j}.
\]
Abbreviate
\[
 \eta=N/A_{i-1},\quad T=\eta p+(1-\eta)q,\quad
 \gamma=\frac{s}{B_jB_{j+1}},\quad \lambda=\frac{s}{A_i B_j}.
\]
The undivided contiguous identity gives
\[
 \theta Z_{i,j+1}=-\frac{s}{B_j}
              \frac{(N-\theta)Z_{i-1,j}}{A_{i-1}}
                 =-\frac{s}{B_j}T .
\]
This gives two linear transitions, written as lists of new entries.

* For \(0\le j<K-H+1\), keep \(i=1\) and increase \(j\) by one.
  The new column is
  \[
               (p+r,\ (1-A_0/B_j)q+r,\ \gamma T).            \tag{4}
  \]
  Indeed \(Z_{0,j+1}=Z_{0,j}+A_0 q/B_j\).
* For \(i=1,\ldots,H-1\) at \(j=K-H+i\), increase both indices.
  The new column is
  \[
          (p+r+\lambda T,\ \lambda T,\
                   \gamma(Np+B_jr)/A_i).                    \tag{5}
  \]
  For the last entry use the undivided identity at \(i+1,j\)
  with \(Z_{i+1,j}=p+B_jr/A_i\).

We end at \(H,K\). No intermediate \(p,q,r\) is used as a divisor.
Let \((U_e,V_e,W_e)\) be the first row of the composite matrix,
where \(e=1/n\). The initial column is \(Z_{1,0}(1,0,\delta)^t\).
Consequently
\[
                  Z_{H,K}/Z_{1,0}=U_e(x)+\delta W_e(x).       \tag{6}
\]

For each pair \(H,K\), these entries are real-coefficient
polynomials in \(x\) depending continuously on \(0\le e\le1/14\).
Indeed write
\[
 t=1/(K+1),\quad X=(H+1)x,\quad
 a_*=H+1+2e,\qquad b_j^*=1+(j+2)e t .
\]
Then \(A_i/n=a_*+ie\) (here \(i\) is an index) and
\(B_j/n=b_j^*/t\). In (4) and (5) use
\[
 \begin{split}
 \eta&=\frac{1+e}{a_*+(i-1)e},\qquad
 1-\eta=\frac{H+i e}{a_*+(i-1)e},\qquad A_0/B_j=a_*t/b_j^*,\\
 \gamma&=\frac{tX}{b_j^* b_{j+1}^*},\qquad
 \lambda=\frac{X}{(a_*+i e)b_j^*},\qquad
 \frac{\gamma B_j}{A_i}=\frac{X}{(a_*+i e)b_{j+1}^*}.
 \end{split}
\]

## A boundary certificate

Group consecutive heights \(L\le K\le R\) at fixed \(H\).
Use the rectangle \(\mathcal R\) of (2) at \(K=L\), rounded
outward as specified below. It contains all relevant \(x\).
Indeed the real lower bound is
\((H-1)/(H+1)-(2H-1)/C-1/(S-1)\), increasing in \(K\).
Both upper bounds decrease.

The [disk checker](verify_multivariate_two_gamma_transfer.cpp)
proves the following two tests on \(\partial\mathcal R\) for the
groups covering (1), with \(\mathrm i^2=-1\):
\[
 \begin{split}
 (H+L)|U_e(x)|&>3|W_e(x)|\qquad(0\le e\le1/14),\\
 U_0(x)(1-7\mathrm i H\,\Im x/256)^{32}&\notin(-\infty,0].
 \end{split}                                                   \tag{7}
\]
The second line gives winding number zero for the product around
the origin by the principal logarithm. Its auxiliary factor has
winding number zero since it extends continuously without zeros
over the rectangle. Hence \(U_0\) has winding number zero.
The first line preserves this winding number throughout the
deformation in \(e\).

Apply the argument principle to the polynomial \(U_e\) alone.
It has no zeros in the closed rectangle. Apply the maximum
modulus principle to \(W_e/U_e\) to extend the first strict
inequality to the interior. By (3) and \(S\ge H+L\) this
excludes cancellation in (6). This proves the theorem subject
to the certificate, whose verification follows.

## Verification of (7)

For fixed \(H\), the integer \(K\) satisfying (1) form an interval,
possibly empty. The checker scans those inequalities directly.
It groups consecutive heights from \(L\) in lengths equal to
the greatest power of two at most \(1+\lfloor L/(9H)\rfloor\),
trimmed at the right endpoint. A failed group is bisected. A
failed singleton aborts the proof.

Write \(Q=2^{40}\). For the rectangle, with \(S,C\) evaluated at
\(L\), the margin \(1/(S-1)\) is rounded up to units of \(1/Q\),
and \((HL-S)/C>0\) is rounded down before subtracting this margin.
In the imaginary bound replace the square root by
\((1+\lfloor Q\sqrt{H(L+1)(S+2)}\rfloor)/Q\), then round the
quotient with numerator twice this value upward and add the margin.
The upper endpoint of the \(e\) interval is rounded up as well.
By conjugation it suffices to cover the upper halves of the vertical
edges and the top edge. The checker bisects closed intervals of
the edge parameter or of \(e\). It checks the second line of (7)
whenever the interval contains zero. Exceeding the subdivision
budget without certification returns failure for the group.

### Enclosing the product

The routine `product` multiplies the row \((1,0,0)\) on the
right by the matrices in reverse order. For (5) use
\(b_j^*=1+e(1+(1-H+i)t)\) and enclose \(t\) by the interval
from \(1/(R+1)\) to \(1/(L+1)\), rounded outwards.
The remaining matrices are those of (4), namely
\[
             \begin{pmatrix}
               1&0&1\\
               0&1-a_* t/b_j^*&1\\
               \gamma\eta&\gamma(1-\eta)&0
             \end{pmatrix}.
\]
There are \(L-H+1\) guaranteed factors at offsets
\(u=0,\ldots,L-H\) from the end of this run. Their indices are
\(j=K-H-u\), so use \(b_j^*=1+e(1+(1-H-u)t)\).
Within each chunk of power-of-two length enclose the entire
range of \(u\) by one interval and square the enclosing matrix
repeatedly. Entrywise disk multiplication and addition enclose
all products in the given order, since each half of a product
of length \(2d\) belongs to the enclosure for length \(d\).
The factors need not coincide or commute.

The remaining \(K-L\) matrices have \(2\le j+2\le R-L+1\)
when present. Enclose this whole range in one matrix \(F\).
For \(d=1,2,4,\ldots\) through \(R-L\), replace the current
row \(v\) by an entrywise enclosure of \(v\) and \(v F^d\),
using the same squaring rule. Choosing the bits of \(K-L\)
shows that the resulting row contains every required product.
All dependencies lost in these enclosures only enlarge the sets.

### Arithmetic

A disk has centre \((u+\mathrm i v)/Q\) and radius \(r/Q\)
with integer coordinates. Write \(m=\lfloor\sqrt{u^2+v^2}\rfloor\).
The bounds for the modulus in units of \(1/Q\) are \(m-r\)
and \(m+1+r\). The cut test accepts a disk if \(u>r\) or
\(|v|>r\). Integer square roots use a floating estimate followed
by exact integer comparisons and corrections in both directions.

Addition and subtraction sum the radii. Multiplication rounds
each centre coordinate down and uses radius in integer units
\[
        \left\lceil
         \frac{r_a(m_b+1+r_b)+r_b(m_a+1)}{Q}
        \right\rceil+2 .
\]
This covers the two linear errors, their product and the centre
rounding error of less than two units. Inversion is used only
on positive real intervals. It rounds the reciprocal endpoints
outwards by integer division. Real intervals use the floor of
the midpoint and distance to the upper endpoint. The hull of
two disks uses the coordinatewise floored midpoint, the larger
radius and an extra \(\lfloor d/2\rfloor+2\) units for centre
distance \(d\) in integer units. The midpoint error is at most
\(\sqrt{1/2}\), since both coordinates being averaged
are integers, and the loss in flooring \(d/2\) is less than one.

The code checks absolute centre coordinates and radii below
\(2^{60}\) and requests subdivision if the bound is exceeded.
Their sums, differences, distance floors and modulus bounds fit
signed 64-bit integers. Products and sums of products use signed
128-bit integers, with magnitude below \(2^{124}\) even for the
squared centre distances. The rectangle radicand is below
\(2^{119}\), using \(H\le17,\ L<100000\). The unscaled index
products in its construction are at most \(1700000\) before
multiplication by \(Q\) for the real bound. C++20 signed right
shift rounds down.

### Replay

Run from this directory with a C++20 compiler supporting signed
128-bit integers. OpenMP is optional.

    g++ -std=c++20 -O3 -Wall -Wextra -fopenmp verify_multivariate_two_gamma_transfer.cpp -o /tmp/gamma-transfer
    OMP_NUM_THREADS=5 /tmp/gamma-transfer

The internal run with GCC 13.3.0 gave

    699843 pairs, 3899 initial blocks, 2745963 boxes, maximum depth 16

As controls the checker verifies the row
\((1+2x/3,2x/3,1+x)\) from (4) and (5) at \(H=K=2,\ e=0\),
\(x=3\mathrm i/4\), and rejects examples violating the boundary
tests. A second internal run with 37 bits, group divisor \(10H\)
and chunk divisor 11 in place of 8, with signed overflow and shift
sanitizers, covered the same pairs in 4,285 initial blocks and
2,919,316 boxes. These are internal calculations. The uniformity
in order comes from the full real interval in (7).
