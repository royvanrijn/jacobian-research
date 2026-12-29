# Consecutive factorial moments with a linear form below a flat top

Let \(n\ge1,\ D\ge2\) be integers, \(S=\sum x_i\),
\(\Lambda(x^\alpha)=\prod_i\alpha_i!\), and put
\[
 f_a=S^D+S^{D-2}\sum_{i=1}^n a_i x_i,\qquad M_m(a)=\Lambda(f_a^m).
\]
Work over \(\mathbb C\). Polynomial exclusions transfer to every field
of characteristic zero by embedding the finitely generated coefficient
field into \(\mathbb C\). Existence statements about zeros are over
\(\mathbb C\).

For a single coordinate the [all-dimensions theorem](FLAT_TOP_ALL_DIMENSIONS.md)
already excludes common roots of every adjacent pair, with no restriction
on their size. This includes \(D=2,3,4,5\) by the
[small-degree argument](FLAT_TOP_UNIFORM_DIMENSION.md#the-exact-small-degree-argument).
With two free coefficients even the first two moments can vanish. For
\(n=D=2\) take \(a_1,a_2=-3\pm i\sqrt{15}\). Their sum is \(-6\)
and their product is \(24\), giving \(M_1=6-6=0\) and
\(M_2=120-144+24=0\).

Here are the distinctions that matter for longer runs.

* With \(r\) independently weighted disjoint groups of coordinates, every
  prescribed block of \(r\) moment values is attainable. For fixed group
  sizes, start and degree, the maximum run at that start is exactly \(r\)
  in all sufficiently large dimensions. The initial run has maximum two
  for two groups in every dimension.
* In the binary quadratic family the maximum is two at **every** start.
  For every binary degree, adjacent zeros occur both near fixed limits and
  along escaping sequences as the order grows. For \(D\ge3\) the pair
  classification extends through separations of order \(\sqrt m\)
  up to a small multiple of \(m\) in the scaled variables. Throughout
  this range triples are eventually excluded.
* For the binary cubic the maximum is two at [almost every start](#the-sharp-cubic-window-at-almost-every-start),
  through start 10000 and whenever any of \(m+1,m+2,m+3\) is prime.
  A [prime factor](BINARY_CUBIC_TWO_LEVELS.md) \(p\ge173\)
  with \(p^3>3j\) in \(j=m+1\) or \(m+2\) also suffices, and
  the same holds at \(j=m+3\) for all sufficiently large starts.
  With \(N=m+1\), [effective abc and the local rows](#effective-degree-bounds-from-three-consecutive-degrees)
  force \([\mathbb Q(a,b):\mathbb Q]\ge(2-o(1))\log N\)
  along growing triples. This [excludes offsets](#short-offsets-without-the-two-resultant-tests)
  \(3\le L\le c\sqrt{\log N}\) for fixed \(c<1/\sqrt2\)
  when \(N+L=Kp\) with prime \(p>6(L+K)\).
  [Theorem 22](BINARY_CUBIC_CONJUGATE_PAIRS.md) shows that all but
  a bounded number of embeddings give nonreal conjugate pairs.
  At large starts the two nodes generate the same field and their
  ratio cannot be an algebraic integer.
* In every dimension an explicit window works for arbitrary coefficients.
  If \(s\) counts the distinct values among **all** \(a_i\), including zero
  when present, its length is \(n+s+(D-1)s^2\), improved to \(n+s\)
  when \(D=2\). These bounds need no restriction on the start.
  The general sharp window for \(r\) free groups remains open.

The radial limit of [Long and Le Blanc, Theorem 2.1 and Proposition 2.3](https://hexagonmath.org/pdf/2612.00058v3#page=3)
has integrand \(\exp(\sum a_i t_i/D)\) on the coordinate simplex and
normalization \(\Gamma(Dm+n)\). A nonzero limit suffices for eventual
nonvanishing at fixed coefficients. The [affine simplex argument](SIMPLEX_PENCILS_AND_AFFINE_LIMITS.tex)
covers algebraic nodes including collisions. In a block problem the
coefficients can change with the starting order. Below we use exact rows
and, for moving binary pairs, two further finite differences of the rows.

## The exact rows and the matrix

Write \((q)_k=q(q+1)\cdots(q+k-1)\) and define
\[
 \sum_{j\ge0} h_j(a)u^j=\prod_i(1-a_i u)^{-1},\qquad
 N=m+n-1,\quad q=(D-1)m+n.
\]
Expansion gives
\[
 M_m=m!\sum_{j=0}^m\frac{(Dm+n-1-j)!}{(m-j)!(n-1+j)!}\,h_j(a),
 \qquad
 R_m=\frac{N!M_m}{m!(q-1)!}
     =\sum_{k=0}^m\binom Nk(q)_k h_{m-k}(a).                    \tag{1}
\]
Indeed \(\Lambda((a\cdot x)^j)=j!h_j\), and multiplying a form of
degree \(j\) by \(S\) multiplies its factorial value by \(n+j\).
In particular \(R_m\) has highest homogeneous part \(h_m\).

**Proposition 1 (Rank one and interpolation).**
Put \(H_m(z)=\sum_{k=0}^N\binom Nk(q)_k z^{N-k}\).
Then \(R_m=[a_1,\ldots,a_n]H_m\), the divided difference including
confluent nodes. For fixed \(a_2,\ldots,a_n\) let
\(Q(z)=\prod_{i=2}^n(z-a_i)\) and \(T_m=H_m\bmod Q\), with zero
remainder for \(n=1\). There is an update of rank at most one to the
completed Laguerre matrix for which the characteristic polynomial is
\[
 H_m(z)-T_m(z)=Q(z)R_m(z,a_2,\ldots,a_n).                      \tag{2}
\]
Only the first row changes, in columns \(m+1,\ldots,N\) numbered from one.

To prove this, the divided difference is the leading coefficient in
degree \(n-1\) of the remainder modulo \(\prod_i(z-a_i)\).
For \(z^j\) it is \(h_{j-n+1}\) with negative indices zero, by the
coefficient of \(z^{-1}\) in \(z^j/\prod_i(z-a_i)\) at infinity.
This proves (1) in divided-difference form. Division first by \(Q\)
gives (2), even at a repeated node. The remainder is the Hermite
interpolant with the prescribed multiplicities. Setting every fixed node
to zero recovers the Taylor section of degree at most \(n-2\).

Let \(\sigma=N+q\) and take the tridiagonal matrix \(J\) with diagonal
\(2j-1-\sigma\) and both entries between \(j,j+1\) equal to
\(b_j=i\sqrt{j(\sigma-j)}\). Its leading determinants of size \(l\)
are \(\sum_k\binom lk(\sigma-l)_k z^{l-k}\), summed from 0 to \(l\).
Indeed the continuant recurrence from sizes \(l,l-1\) to \(l+1\)
has multipliers \(z+\sigma-2l-1,l(\sigma-l)\). Substituting the sum
and using Pascal's identity and \(l\binom{l-1}{k-2}=(k-1)\binom l{k-1}\)
gives the claimed next row, with initial rows \(1,z+\sigma-1\).

Entry \(j\) of \(\operatorname{adj}(zI-J)e_1\) is
\((\prod_{i<j}b_i)\det(zI-J_{j+1:N,j+1:N})\), by cofactor expansion.
These polynomials have successive degrees \(N-j\) with nonzero leading
coefficients. The last \(n-1\) form a basis through degree \(n-2\).
Expand \(T_m\) uniquely in this basis with coefficients \(v_j\), setting
earlier entries to zero. Then \(J+e_1v^{\mathsf T}\) has characteristic
polynomial (2) by expansion in its first row. The rank is one when
\(T_m\ne0\). In particular the single-coordinate correction has rank
one for \(n\ge2\) since \(T_m(0)=(q)_N\).

This is a localized instance of the freedom in
[Merzel et al., Theorem 2](https://arxiv.org/pdf/2111.10624).
Even with this row restriction, **every** polynomial of degree at most
\(n-2\) is possible at one order. For any such \(T\), choose \(Q\) from
\(n-1\) roots of \(H_m-T\), counted with multiplicity. Thus a separation
theorem must use the relation between the two interpolants at successive
orders. The fixed roots of \(Q\) must first be removed with multiplicity.

For example, on a fixed line \(a=c b\), the resultant in \(c\) of
the two rows of degrees \(m,m+1\) is a nonzero polynomial in \(b\)
over \(\mathbb Q\). Indeed at \(b=e_1\) both leading coefficients are
one and the all-dimensions theorem applies. Thus directions admitting
a common root at any positive start lie in a countable union of proper
algebraic sets. A general direction in this sense has maximum run one,
since \(M_1\) has a root when \(\sum b_i\ne0\). There are also special
one-parameter lines with arbitrarily long runs as the dimension varies,
by taking a line through one of the vectors constructed next.

## How many values can be prescribed?

**Theorem 2 (Independent groups).**
Fix \(r\ge1\) disjoint nonempty groups of sizes \(b_1,\ldots,b_r\)
with \(\sum b_i\le n\). Give every coordinate in group \(i\) coefficient
\(u_i\), all other coordinates zero. For every \(m\ge1\) the fibre
of \((M_m,\ldots,M_{m+r-1})\) over any target in \(\mathbb C^r\) has
length \(\prod_{j=0}^{r-1}(m+j)\), counting multiplicities.
For fixed \(m,D,b_1,\ldots,b_r\), only finitely many dimensions admit
\(r+1\) zeros starting at \(m\).

For the first assertion the top forms, up to constants, are consecutive
coefficients of \(H(x)=\prod_i(1-u_ix)^{-b_i}\). In the unweighted
case see [Conca, Krattenthaler and Watanabe, Proposition 2.9](https://arxiv.org/pdf/0801.2662)
and [Rocks, Proposition 3.4](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf).
To allow repetitions, set \(A=\prod_i(1-u_ix)\) and
\(B=\sum_i b_i u_i\prod_{j\ne i}(1-u_jx)\). Then
\(AH'=BH\), with \(A(0)=1,\ \deg A\le r,\ \deg B<r\).
Comparing at degree \(k-1\) expresses \(k h_k\) through the previous
\(r\) coefficients. A zero block of length \(r\) at positive start would
make \(H\) a polynomial, impossible unless every \(u_i=0\).

Hence after homogenizing the target equations there is no solution at
infinity. The projective intersection is finite since any positive
dimensional component meets a hyperplane. Projective Bézout gives the
stated length. Equivalently, the homogeneous equations in \(r+1\)
variables together with the homogenizing variable are a homogeneous
system of parameters in a polynomial ring, hence a regular sequence.
The Hilbert series before killing the last variable is
\(\prod_{j=0}^{r-1}(1-z^{m+j})/(1-z)^{r+1}\), with eventual coefficient
\(\prod_{j=0}^{r-1}(m+j)\). In particular the zero target is attained.
All group weights attaining this target are algebraic since the fibre
is finite and defined over \(\mathbb Q\).

For the second assertion rescale \(u_i=n^2 v_i\), divide \(R_j\) by
\(n^{2j}\) and homogenize to degree \(j\) with variable \(y\).
The resulting polynomials have coefficients polynomial in \(1/n\).
At \(1/n=0\), (1) gives the rows
\[
 C_j=[x^j]e^{yx}\prod_i(1-v_ix)^{-b_i}.
\]
Indeed each factor \(\binom{j+n-1}k((D-1)j+n)_k/n^{2k}\)
tends to \(1/k!\). For the limiting series \(C\) the equation becomes
\(AC'=(yA+B)C\) with \(v_i\) replacing \(u_i\). It propagates
\(r+1\) consecutive zeros to all later coefficients, making \(C\) a polynomial. Then \(e^{yx}=C\prod_i(1-v_ix)^{b_i}\) is
polynomial, forcing \(y=0\) and then all \(v_i=0\). Thus the \(r+1\)
limiting rows have no common projective zero. Their homogeneous resultant
is nonzero, so the same resultant before specialization is a polynomial
in \(1/n\) with nonzero constant term. This gives a finite test for
the exceptional dimensions. Equivalently, normalize any purported
unbounded sequence of solutions projectively and take a converging
subsequence to contradict the limiting equations. The start and group
sizes must be held fixed in this argument.

## The first three orders

**Proposition 3 (Two groups at start one).**
For two groups as above the initial run has maximum exactly two,
regardless of the number of unused coordinates.

Here is a useful identity for arbitrary \(a\). Put \(t=w(1-w)^{D-1}\),
use the inverse at zero and set
\[
 E(w)=\sum_{j\ge0}\frac{h_j(a)w^j}{(n-1+j)!},\qquad
 F(t)=\sum_{m\ge0}\frac{M_m}{m!((D-1)m+n-1)!}t^m
     =\frac{(1-w)^{1-n}}{1-Dw}E(w).                          \tag{3}
\]
Indeed (1) gives the coefficient \([w^m](1-w)^{-q}E(w)\).
In the residue extracting \([t^m]\) on the right, use
\(dt/t=(1-Dw)dw/(w(1-w))\) to obtain the same expression.

If \(M_1=M_2=M_3=0\), then
\((n-1)!E(w)=(1-Dw)(1-w)^{n-1}\bmod w^4\).
Write \(p_j=\sum_i(-a_i)^j\). Using
\(h_j(-a)=(n)_j(\binom{n-1}j+D\binom{n-1}{j-1})\) for \(1\le j\le3\)
and taking the logarithm of \(\sum h_j(-a)x^j\) gives
\[
 \begin{split}
 p_1&=n(n-1+D)>0,\\
 p_2&=-n\big(nD(D-2)+2D+2n-2\big)<0,\\
 p_3-3p_1p_2/n+2p_1^3/n^2&=n(n+1)(n+2)(D^3+n-1)>0 .
 \end{split}                                                  \tag{4}
\]
For the last identity substitute \(p_3=3h_3-3h_1h_2+h_1^3\)
with arguments \(-a\).

Now take \(b=b_1+b_2\le n\). The third centered sum on the two groups
is \(p_3-3p_1p_2/b+2p_1^3/b^2\), still strictly positive by (4).
But their second centered sum \(p_2-p_1^2/b\) is strictly negative.
The two deviations from \(p_1/b\) are in ratio \(-b_2/b_1\), so
both must be purely imaginary. Their third centered sum cannot be
strictly positive. This excludes the triple. Theorem 2 supplies pairs.

## Separation for the binary quadratic

**Theorem 4 (Three moments suffice for two quadratic coefficients).**
For \(n=D=2\) no three consecutive positive moments vanish.
Thus at each start the maximum run over all linear forms is two.

In this case \(N=m+1,\ q=N+1\), and (2) uses the monic reverse Bessel
polynomials
\[
 Z_N(z)=\sum_{k=0}^N \frac{(N+k)!}{k!(N-k)!}z^{N-k},
 \qquad Z_{N+1}=(4N+2)Z_N+z^2 Z_{N-1},\quad Z_0=1,\ Z_1=z+2 .
\]
The recurrence follows at degree \(N+1-k\) from
\((N+k)(N+k+1)=(4N+2)k+(N-k)(N+1-k)\).

We need one separation fact. For \(N\ge2\), \(Z_{N+1}\) takes distinct
values on the roots of \(Z_N\). We use the
[Filaseta–Trifonov theorem, introduction and §2](https://people.math.sc.edu/filaseta/papers/besselconj0701.pdf)
with every multiplier equal to 1. It gives irreducibility over
\(\mathbb Q\) of \(y_N\), hence of \(Z_N(z)=z^N y_N(2/z)\).
In particular its roots are simple and the Galois action is transitive.

The action is primitive. For prime \(N\) this follows by counting
blocks. For composite \(N\) choose a prime \(2N/3<p<N\). For \(N>12\)
use [Nagura, theorem on p. 180, case 2](https://www.jstage.jst.go.jp/article/pjab1945/28/4/28_4_177/_pdf)
with \(x=2N/3>8\). For \(N=4,6,8,9,10,12\) take respectively
\(3,5,7,7,7,11\). Write \(N=p+l\), so \(2l<p\) and \(2N<p^2\).
The coefficient at \(k=l\) in the displayed sum is a \(p\)-unit.
Those at \(l<k\le N\) are divisible by \(p\), and the last has
valuation one. Indeed their valuations are
\(\lfloor(N+k)/p\rfloor-[k\ge p]-[k\le l]\).
Since the constant term has valuation one and every root is integral,
some root has positive valuation. At such a root the only possible
minimal terms are the constant and the term of degree \(p\), so its
valuation is \(1/p\). Thus the order of the Galois group is divisible
by \(p\). For example, take the norm of this root over \(\mathbb Q_p\)
from the completed splitting field. Its valuation is the local degree
divided by \(p\), an integer, and the local degree divides the global
Galois degree. An element of order \(p\) cannot preserve a nontrivial
partition into equal blocks, since both their number and size would
be at most \(N/2<p\).

Equal values of \(Z_{N+1}\) would give a Galois-invariant partition.
They cannot all be equal, since the remainder of \(Z_{N+1}\) on
division by \(Z_N\) has coefficient \(2N(N+1)\) at \(z^{N-1}\).
This follows by subtracting \((z+2N+2)Z_N\).
Primitivity now gives the separation.

Let \(a,b\) be the two coefficients. Three vanishing divided differences
at distinct nodes give \(Z_j(a)=Z_j(b)\) for \(j=N,N+1,N+2\).
The recurrence forces \((a^2-b^2)Z_N(a)=0\).
The alternative \(Z_N(a)=Z_N(b)=0\) contradicts separation. If \(b=-a\)
with \(a\ne0\), the two equalities at \(N,N+1\) propagate backwards
to \(Z_1(a)=Z_1(-a)\), impossible. At coincident nodes, three vanishing
derivatives give \(2aZ_N(a)=0\) on differentiating the recurrence.
The derivative \(Z_N'(0)\) is positive and \(Z_N\) is separable.
This completes the proof using Theorem 2 for attainability.

## Moving binary pairs

**Theorem 5 (Compact limits and escape).**
Let \(n=2,\ D\ge2\), and write \(a_1=Dh,\ a_2=Dk\).
The finite accumulation points of adjacent zero pairs as \(m\to\infty\)
are exactly
\[
 (h,k)=(c+z,c-z),\qquad c=1-\frac1{D-1},\qquad
 z=\pi i l,\quad l\in\mathbb Z\setminus\{0\}.                  \tag{5}
\]
Each is approached by a unique nearby pair at every sufficiently large
start. There are also pairs escaping every bounded set. For \(D>2\)
there are no triples on any fixed compact set once the start is large
enough. For \(D=2\) Theorem 4 excludes triples everywhere.

Divide \(M_m\) by \((Dm+1)!\). Its value \(U_m\) becomes
\[
 U_m=\sum_{j=0}^m\frac{h_j(h,k)}{(j+1)!}
  \prod_{\nu=0}^{j-1}\frac{1-\nu/m}{1+(1-\nu)/(Dm)} .
\]
Let \(\theta=h\partial_h+k\partial_k\). Expanding the logarithm of
the product gives the coefficients at \(m^{-1},m^{-2}\)
\[
 A(j)=-\frac{(D-1)j(j-1)/2+j}{D},\quad
 B(j)=-\frac12\left(T-\frac{T-j(j-1)+j}{D^2}\right),
 \quad T=j(j-1)(2j-1)/6 .
\]
It follows, with \(C=B+A^2/2\), that the first three coefficients in
ascending powers of \(1/m\) are
\[
 U=\frac{e^h-e^k}{h-k},\qquad V=A(\theta)U,\qquad W=C(\theta)U .
\]
All divided differences extend across the diagonal.

For clarity, the expansion continues through \(m^{-4}\) with a locally
uniform \(O(m^{-5})\) remainder. For \(j\ge1\) regard the product as a
function of \(x=1/m\). On \(|x|\le1/(2j)\) each quotient has modulus
at most 2, so the Taylor coefficients of degree \(b\) are bounded by
\(2^j(2j)^b\). For \(j\le m/4\) the remainder is bounded by
\(2^{j+1}(2j/m)^5\). For larger \(j\) the actual product, taken as
zero past \(m\), is at most 1 in modulus by factor comparison.
The factorial denominator and \(|h_j|\le(j+1)\max(|h|,|k|)^j\)
make the tails of both the product sum and every fixed Taylor term
smaller than any inverse power. The \(j=0\) product is constant.

Take ordinary divided differences of \(U_m,U_{m+1},U_{m+2}\)
in the variable \(1/m\) at the respective reciprocal orders, always
holding \(h,k\) fixed. The zeroth, first and second differences converge
locally uniformly to \(U,V,W\). Indeed the second difference multiplies
errors by at most \(O(m^4)\) and the cubic and quartic contributions
tend to zero. The zeroth and first differences vanish exactly at an adjacent
zero pair, and all three at a triple.

On \(U=0\) one has \(h-k=2\pi i l\ne0\) and
\[
 V=-\frac{e^k}{D}\left(1+\frac{D-1}{2}(h+k-2)\right).
\]
Thus the common zeros of \(U,V\) are (5), and their Jacobians are
invertible. The first equation is simple in \(h-k\) and the second
has nonzero derivative along the line. In a sufficiently small closed
ball about any such point, the maps \(X\mapsto X-J^{-1}G_m(X)\),
where \(G_m\) consists of the zeroth and first differences and \(J\) the limiting
Jacobian at the center, are eventually contractions mapping the ball
into itself. Indeed derivatives converge on compact sets by Cauchy's
formula, and the displacement at the center tends to zero. This proves
existence, local uniqueness and convergence. Taking successively
larger \(|l|\) and then sufficiently large increasing starts gives
escaping pairs. This does not hold on every fixed line.

At (5), direct evaluation gives
\[
 W=e^k\frac{(D-2)((D-1)z^2-3)}{3D^2}.
\]
To see this, \(C(\theta)U\) is the divided difference of \(e^xP(x)\)
where \(P=e^{-x} C(x\,d/dx-1)e^x\). Expanding yields
\[
 P(x)=\frac{D-2}D(1-x)+\frac{(D-1)^2}{2D^2}x^2
       -\frac{(D-2)(D-1)}{6D^2}x^3+\frac{(D-1)^2}{8D^2}x^4 .
\]
Take the odd part around \(c\) and divide by \(z\).
For \(D>2\) this never vanishes since \(z^2<0\), ruling out a
convergent subsequence of triples. The factor \(D-2\) explains the
need for a separate quadratic argument.

## A uniform window for arbitrary linear forms

**Theorem 6 (An explicit window at every start).**
Let \(s\) be the number of distinct coefficients, counting zero if
present. Every block of the following length contains a nonzero moment:
\[
 L=\begin{cases}
 n+s & (D=2),\\
 n+s+(D-1)s^2 & (D\ge3).
 \end{cases}                                                  \tag{6}
\]
In particular the support-size Strong Factorial conclusion holds
whenever the number of nonzero monomials is at least \(L\). This
includes every \(n\ge10,\ D\ge3\), since
\(\binom{n+2}3\ge 2n+2n^2\) there and each increase of \(D\) adds
\(\binom{n+D-1}{D+1}\ge n^2\) top monomials. For the latter inequality,
at \(D=3\) use \(\binom{n+2}4\ge n^2\), then monotonicity.
The quadratic case also satisfies the support-size conclusion. For
\(n\ge3\) the top already has at least \(2n\) terms. For \(n=1,2\)
use the presence of a linear term or the trivial case \(a=0\).

The idea is to write one differential equation for all branches of (3).
A sufficiently long gap would make the polynomial preceding the gap
a solution as well. We control the width of the equation by counting
poles and zeros of its minors. Compare the Wronskian construction of
[Kauers and Pogudin, Theorem 8](https://arxiv.org/pdf/1701.07802).
We use the particular branch orders here and need to exclude polynomial
solutions. The [general propagation theorem](FACTORIAL_INHOMOGENEOUS_UNIFORM_PROPAGATION.md)
gives an effective dimension and degree dependent bound by different
means. For \(D=2\) the [matching argument](QUADRATIC_STRONG_FACTORIAL_WINDOWS_FROM_MATCHINGS.md)
already gives \(n+\#\{i:a_i\ne0\}\), which can be smaller or larger
than \(n+s\).

### The solution space

Let \(\lambda\) run over distinct values with multiplicity \(k_\lambda\).
The numerator \(w^{n-1}E(w)\) is a sum
\(\sum_\lambda e^{\lambda w}P_\lambda(w)\), where
\(\deg P_\lambda=k_\lambda-1\). Indeed take the sum of the residues
of \(e^{wz}/\prod_i(z-a_i)\) at the finite poles. Expansion in \(w\)
and the divided-difference identity in Proposition 1 give \(w^{n-1}E(w)\).
At a pole of order \(k_\lambda\) the top coefficient of the amplitude
is \(1/((k_\lambda-1)!\prod_{a_i\ne\lambda}(\lambda-a_i))\).

Put \(p=D-1,\ t=w(1-w)^p\) and \(\tau=p^p/D^D\).
Off \(0,\tau,\infty\) the \(D\) inverse branches \(w_i(t)\) are
regular and distinct by the derivative of this polynomial. Let \(V\)
be the complex span of the \(Ds\) germs
\[
 g_{\lambda,i}=
 \frac{e^{\lambda w_i}P_\lambda(w_i)}
      {[w_i(1-w_i)]^{n-1}(1-Dw_i)}.                           \tag{7}
\]
By (3) it contains \(F\). Write \(d=\dim V\le Ds\) and choose a
basis from the list. Analytic continuation permutes the list and
acts on \(V\) by a finite group.

There is no nonzero polynomial in \(V\). Near infinity use \(t=T^D\).
Each inverse has the convergent expansion \(w_i=\xi_i T+O(1)\)
in descending powers of \(T\), where the \(\xi_i\) are the distinct
roots of \((-1)^p\xi^D=1\). This follows by the implicit function
theorem after dividing the defining equation by \(T^D\).
Each germ in (7) is \(e^{\lambda\xi_i T}\) times a convergent
Laurent series of degree at most \(k_\lambda-2n<0\) at infinity.
In a putative polynomial combination, group equal exponential rates.
If a nonzero rate survives, take a ray on which the largest real
growth rate is positive and unique. Such a ray exists by pointing
towards growth of one surviving term and avoiding finitely many ties.
The leading Laurent coefficient makes that term dominate the rest
and any polynomial. The remaining zero-rate terms decay at infinity.

### A bound for the differential equation

Write \(\vartheta=t\,d/dt\). Make the matrix with the \(d\) basis
functions as columns and derivatives \(\vartheta^j\) as rows,
\(0\le j\le d\). Let \(W_j\) be the cofactor for row \(j\) on
appending a last column. The ordinary Wronskian criterion gives
\(W_d\ne0\). One can see it by choosing distinct Taylor leading orders
at a regular point \(t\ne0\) by elimination, then using the nonzero
Vandermonde determinant of their falling factorials. Replacing ordinary
derivatives by Euler derivatives just multiplies this determinant by
\(t^{d(d-1)/2}\). All cofactors transform by the same nonzero constant
under any continuation. In particular all \(W_j/W_d\) are single valued.

We bound the poles of \(W_j\), allowing fractional orders. A negative
pole bound means required vanishing. There are no finite singularities
except possibly \(0,\tau\).

* **At zero.** We can take a basis with \(a\le d/D\) columns on
  the inverse near \(w=0\), and \(b=d-a\) near \(w=1\). Indeed
  monodromy is transitive on the \(D\) inverses, as is already seen
  by circling infinity. Averaging the number on one branch over these
  permutations gives \(d/D\). Basis changes multiply all minors by
  constants. On the first branch Laurent orders start at \(-(n-1)\)
  in integral steps. On the others they start at \(-(n-1)/p\) in
  steps of \(1/p\), by the local degree \(p\). Within each group
  eliminate equal leading orders, which preserves the span.
  Euler derivatives do not lower orders at zero. Thus a pole bound is
  \[
    C_0=(n-\tfrac12)(a+b/p)-\tfrac12(a^2+b^2/p)
       \le (2n-1)d/D-d^2/(2D).                               \tag{8}
  \]
  Here \(a+b/p\le2d/D\) and \(a^2+b^2/p\ge d^2/D\).
  When \(D=2\) eliminate in both groups together to get instead
  \(C_0=d(n-1)-d(d-1)/2\).

* **At the critical value \(\tau\).** Only two inverse branches meet,
  in a simple square-root branch at \(1/D\). Their sum for each
  \(\lambda\) in (7) is analytic, since the pole is at worst simple
  in \(\sqrt{t-\tau}\) and the sum cancels odd powers.
  The minus eigenspace of the local involution has dimension \(u\le s\).
  Choose an adapted basis. The \(u\) odd columns can be given distinct
  leading orders at least \(-1/2,1/2,\ldots,u-3/2\) respectively.
  The other columns and their derivatives are analytic. In each
  determinant term the odd columns use at most the \(u\) largest
  derivative indices. A pole bound is therefore
  \[
   C_\tau=\sum_{j=d-u+1}^d j-\sum_{i=0}^{u-1}(i-1/2)
          =u(d-u+3/2)\le s^2(D-1)+3s/2.                      \tag{9}
  \]
  For the last inequality replace \(d\) by \(Ds\) and maximize on
  \(0\le u\le s\). When \(D=2\) we also use
  \(C_\tau\le d^2/4+3s/2\).

* **At infinity.** In the original basis from the list, each column
  has one exponential rate. Applying \(\vartheta=(T/D)d/dT\) raises
  the Laurent degree after removing the exponential by at most one.
  Thus all minors are \(e^{\mu T}\) times Laurent series, with the
  same \(\mu\), the sum of the chosen rates. In fact \(\mu=0\).
  Under \(T\mapsto e^{2\pi i/D}T\) the nonzero \(W_d\) is taken to a
  constant multiple of itself. A nontrivial exponential of a linear
  function cannot be the quotient of two nonzero Laurent series
  meromorphic at infinity. Since \(D>1\), this forces the assertion.
  Each amplitude occurs at most \(D\) times in the basis. Using
  \(\sum_\lambda(k_\lambda-1)=n-s\) gives the bound in the \(t\)
  coordinate
  \[
    C_\infty=n-s-(2n-1)d/D+d(d+1)/(2D).                     \tag{10}
  \]

To pass to polynomials, take \(W_d^h\) with \(h\) the order of the
finite monodromy group. This function is single valued and meromorphic
on the sphere by the local expansions. Hence the sum of orders of
\(W_d\) over the sphere is zero, using fractional orders obtained by
division by \(h\). The ratios \(W_j/W_d\) are rational by the same
local expansions. Choose relatively prime polynomial coefficients
\(A_j(t)\) proportional to the vector of cofactors, by clearing the
ratios' denominators and removing the gcd. At every place \(x\)
including infinity,
\[
 \operatorname{ord}_x(W_d/A_d)=
 \min_j\operatorname{ord}_x W_j-\min_j\operatorname{ord}_x A_j.
\]
The left side sums to zero. The polynomial minimum is zero at each
finite place and \(-\max_j\deg A_j\) at infinity. Consequently
\[
 \max_j\deg A_j=-\sum_x\min_j\operatorname{ord}_x W_j
   \le C_0+C_\tau+C_\infty\le L.
\]
Indeed (8) and (10) add to at most \(n-s+d/(2D)\).
For \(D=2\) their improved sum is \(n-s-d(d-1)/4\), which with
the improved (9) gives at most \(n+s\).

The operator \(\sum_{j=0}^d A_j(t)\vartheta^j\) annihilates \(V\)
by determinant expansion. At an ordinary point its solution space
has dimension at most \(d\) by uniqueness from \(d\) initial values,
so it has no nonzero polynomial solution. A block of \(L\) zeros
starting at \(m\ge1\) would give \(F=P+O(t^{m+L})\) with
\(\deg P<m,\ P(0)=1/(n-1)!\). Applying the operator, the image of
\(P\) has degree at most \(m+L-1\) and vanishes through that degree.
This contradiction proves (6).

## Binary pairs up to a small multiple of the order

**Theorem 7 (Moving pairs and the three-moment window).**
Write \(a=Dh,\ b=Dk,\ h=c+z,\ k=c-z\).
There are absolute constants \(\epsilon,\eta>0\) and \(m_0\) with
the following properties for \(m\ge m_0\) and every integer \(D\ge3\).

* There is no triple with \(\max(|h|,|k|)\le\epsilon m\).
* Every adjacent zero pair there has real \(c\), purely imaginary \(z\)
  and a unique nonzero integer label \(l\) defined below. For each
  \(0<|l|\le\eta m\) there is exactly one ordered pair in the disc
  with that label. Interchanging the nodes negates \(l\).
* Uniformly for the pairs in the disc, with \(c_*=(D-2)/(D-1)\),
  \[
  \begin{split}
   z&=\pi i l\left(1+O((1+l^2)/m^2)\right),\\
   c&=c_*-\frac{2(D-2)}{3D}\frac{\pi^2 l^2}{m}
             +O\left(\frac1m+\frac{l^2}{m^2}+\frac{l^4}{m^3}\right).
  \end{split}                                                     \tag{11}
  \]
  In particular for the cubic and \(l/\sqrt m\to\tau\), the midpoint
  tends to \(1/2-2\pi^2\tau^2/9\) and \(z-\pi i l\to0\).

The logarithm keeps the oscillation of the endpoints separate from the
motion of the midpoint. The estimates below apply even when the moments
themselves are exponentially large or small. Compare the bounded-set
remainder in Long and Le Blanc, Proposition 2.3, cited above.

### A uniform logarithmic expansion

Use \(H_m\) of Proposition 1 with \(n=2\). Put \(y=1/m\) and
\[
 L_m(h)=\log(H_m(Dh)/H_m(0)),\quad L_m(0)=0,\qquad
 p_m(X)=L_m'(mX).
\]
In the matrix of Proposition 1 the Hermitian part is the real diagonal,
whose largest entry is \(-(D-2)m-2\). Testing an eigenvector shows
that every zero of \(H_m(DmX)\) has real part at most \(-1/3\).
Thus the logarithm exists for \(|h|<m/3\), and the sum over its
\(m+1\) roots bounds the coefficient of \(X^j\) in \(p_m\) by
\(2\cdot3^{j+1}\) in modulus.

The row coefficients give
\(w H_m''+(1-\sigma-w)H_m'+(m+1)H_m=0,\ \sigma=Dm+3\).
Hence
\[
 yX p_m'+X p_m^2-(D+2y+DX)p_m+D(1+y)=0.
\]
Use the rational functions
\[
 P_0(Y)=\frac{1+Y}{1+2Y/D},\qquad
 P_j(Y)=\frac{\sum_{i=0}^{j-1} P_i(Y)P_{j-1-i}(Y)-D P_{j-1}(Y)}
                     {D+(2-j)Y}.
\]
These are the coefficients at \(Y=y\) for the low indices needed
below. In particular we never divide at the resonance \(j=Dm+2\).

Let \(u=c/m,\ v=z/m\) and take the normalized logarithmic difference
\[
 A_m(u,v)=\frac12\int_{-1}^1 p_m(u+t v)\,dt .
\]
For \(s_i=m/(m+i),\ i=0,1,2\), write \(A^{[i]}=A_{m+i}(s_i u,s_i v)\).
They are the chord averages with the physical nodes held fixed.
Set \(B_m\) and \(C_m\) equal to the first and second ordinary
divided differences of these values in \(s\) at \(s_0,s_1\) and
\(s_0,s_1,s_2\), respectively.

Here is a justification of uniform Taylor estimates even after those
divisions. For \(J=\lfloor m/2\rfloor\) use the same approximation
for all three values, evaluated at \(s=s_i\),
\[
 T(s)=\frac12\int_{-1}^1\sum_{j=0}^J P_j(sy)s^j(u+tv)^j\,dt.
\]
On a sufficiently small fixed polydisc in \(u,v\) the omitted tails
are \(O(\rho^m)\) for some \(\rho<1\), by the root bound. Divided
differences cost at most \(O(m^2)\), still exponentially small.
For \(|Y|\le 1/(j+1)\), all the denominators defining
\(P_i(Y)\), \(1\le i\le j\), have modulus at least \(D-1\).
The recurrence gives \(|P_j(Y)|\le K^{j+1}\) for an absolute \(K\) by using
the coefficients of the analytic solution
\(U=6+2X(U+U^2)\) as majorants. Consequently \(T\) is uniformly
bounded on \(|s|\le2\) for small \(u,v\) (use \(|sy|\le2/m\)
for \(j\le J\), with the same denominator bound since
\(|2-i|\,2/m\le1\)). Its tail starting at \(j=3\) is
\(O((|u|+|v|)^3)\) there. Cauchy's integral formula on \(|s|=2\)
bounds the first two divided differences by a constant times the
same supremum. The first three terms can be Taylor expanded in \(sy\)
with uniform remainders. These estimates also give uniform bounds
on derivatives in \(u,v\) on a smaller polydisc.

In detail, for \(r=|u|+|v|+y\), we have
\(T(s)=1+sL+s^2Q+O(r^3)\), where
\[
 \begin{split}
 L&=((D-2)y-(D-1)u)/D,\\
 D^2 Q&=-2(D-2)y^2-(D^2-5D+5)yu
           +(D-1)(D-2)(u^2+v^2/3).
 \end{split}
\]
Indeed \(P_1=(P_0^2-DP_0)/(D+Y)\) and
\(P_2=(2P_0-D)P_1/D\). Thus
\[
 A_m=1+L+Q+O(r^3),\quad B_m=L+2Q+O(r^3),\quad C_m=Q+O(r^3).       \tag{12}
\]
The term \((s_1-1)Q\) in the first difference is absorbed in the error.

### Solving the two equations

For small \(u,v\) the averages are near one, excluding a zero on the
diagonal. Off it the row vanishes exactly when
\(z A^{[i]}=\pi i_{\mathbb C} l_i\) for an integer \(l_i\), where
\(i_{\mathbb C}=\sqrt{-1}\). The logarithms use the branch fixed
at zero. Since \(z=mv\) and (12) bounds the divided differences,
\(|z(A^{[i]}-A^{[0]})|=O(|v|r)\). Shrinking the polydisc makes this
less than \(\pi\). Thus a pair has one nonzero label \(l\), and
the two equations are exactly
\[
 B_m=0,\qquad v A_m=\pi i_{\mathbb C} l/m .                       \tag{13}
\]
A triple must also have \(C_m=0\).

The map \((u,v)\mapsto(B_m,v A_m)\) has derivative uniformly close
to \(\operatorname{diag}(-(D-1)/D,1)\) on a sufficiently small fixed
ball for large \(m\). This follows from (12) at the origin by Cauchy's
estimate on radius \(y\), and the uniform second derivative bounds
above throughout the ball. Its value at the origin is \(O(y)\).
Subtracting the residual times the inverse diagonal from the variables
therefore gives a contraction of Lipschitz constant at most \(1/2\).
It maps a closed ball of radius \(b\) to itself if the displacement
at zero is at most \(b/2\). Choose \(\epsilon\) so the coefficient
disc lies in the injectivity ball, then a smaller ball contained in
the coefficient disc and \(\eta\) so this displacement condition
holds there. This gives existence and uniqueness as stated.
Conjugation followed by interchange takes \((u,v)\) to
\((\bar u,-\bar v)\) and preserves (13), proving the reality assertions.

Now \(u=c_* y+O(r^2)\), hence \(r=O(y+|v|)\). Substituting into
(12) gives
\[
 C_m=\frac{D-2}{3D^2}\big((D-1)v^2-3y^2\big)+O(r^3).             \tag{14}
\]
Since \(|v|\gg y\) by (13) and \(v\) is imaginary, the leading term
is negative with magnitude at least a fixed multiple of \(r^2\).
This excludes triples. For (11), (12) first gives \(A_m=1+O(r^2)\)
and the formula for \(z\). In \(B_m\) one may sharpen the cubic error
after substitution to \(O(y^3+y|v|^2+|v|^4)\). Indeed the degree-three
terms of \(T\) are even in \(v\), \(u=O(y+|v|^2)\), and the tail
starting at degree four is bounded as above with 4 replacing 3.
Replacing \(u\) by \(c_*y\) inside \(Q\) costs the same error.
Solving \(L=-2Q\) up to this error and replacing \(v\) by
\(\pi i_{\mathbb C}l/m\) in the square gives (11).

## Where a cubic triple would have to lie

For the rest of the note take \(D=3,\ N=m+1\), and use the degree as
subscript:
\[
 Z_N(w)=\sum_{j=0}^N\binom Nj(2N)_j w^{N-j}.
\]
Thus \(Z_N\) here is \(H_m\), distinct from the quadratic sequence
in Theorem 4. We return to the unscaled coefficients \(a,b\).

**Theorem 8 (Localization at linear size).**
Along any sequence of cubic triples with \(N\to\infty\),
\[
 |a|\asymp N,\qquad |b|\asymp N,\qquad
 \min_{w\in\{a,b\}}\operatorname{dist}(w,\{Z_N=0\})=o(N).
                                                                    \tag{15}
\]
In particular at least one of the normalized nodes approaches the
rectangle \([-3,-1]+i[-2\sqrt2,2\sqrt2]\). This conclusion concerns
distance to the set, allowing the choice of node to vary.

Only the logarithmic derivative and one exact step in degree are needed.
For comparison, [Kuijlaars and McLaughlin, Theorem 7.1 and Corollary 7.3](https://arxiv.org/pdf/math/0204248)
give asymptotics and zero localization for \(L_N^{(\alpha_N)}(Nx)\)
when \(\alpha_N<-N,\ -\alpha_N/N\to A>1\), including the present
\(\alpha_N=-3N\) since \(Z_N=(-1)^N N! L_N^{(-3N)}\).
One needs a comparison at the same two nodes through three orders.
We give a direct argument without using those asymptotics.

### The two steps in the ratio

Put \(g_N(x)=Z_N'(Nx)/Z_N(Nx)\) and
\(R_N(x)=Z_{N+1}(Nx)/(N Z_N(Nx))\). In the following formulas \(w=Nx\).
Set
\[
 b_N(w)=(N+1)w-(3N+1)(3N+2),\quad
 A_N(w)=\frac{2N(3N+2)w-3N b_N(w)}{2N(2N+1)},\quad
 B_N(w)=\frac{w b_N(w)}{2N(2N+1)}.
\]
Then \(Z_{N+1}=A_N Z_N+B_N Z_N'\). For instance, for a gamma
variable \(X\) of shape \(2N\) and rate one put
\(I_j=E[X^j(X+w)^{N+1}]\). Integration by parts gives
\(I_0=(w+3N)Z_N-wZ_N'\),
\(I_1=(3N+1)I_0-w(N+1)Z_N\) and
\(I_2=(3N+2-w)I_1+2NwI_0\).
Use \(I_2=2N(2N+1) Z_{N+1}\).
Also
\[
 x g_N^2-(3+x)g_N+1=-(xg_N'+g_N)/N.                             \tag{16}
\]

On a fixed disc free of scaled zeros along a subsequence, \(g_N\)
and its derivatives are locally bounded, by the sum of simple
fractions with residues \(1/N\). After passage to a subsequence
\(g_N\to g\) locally uniformly there, with \(xg^2-(3+x)g+1=0\).
The factor \(2xg-(3+x)\) cannot vanish there since its square is
\(x^2+2x+9\) with simple zeros. Subtract the limiting equation in
(16) and divide by \(x(g_N+g)-(3+x)\) to obtain
\(g_N=g+g_1/N+O(N^{-2})\), locally uniformly, with
\(g_1=-(xg'+g)/(2xg-3-x)\). Indeed the first subtraction gives
\(O(1/N)\) also for derivatives on smaller discs, and repeating
the substitution gives the displayed remainder.

Writing \(t=xg\), this gives
\[
 x=\frac{t(3-t)}{1-t},\qquad
 R_N(x)=R(x)+R_1(x)/N+O(N^{-2}),\qquad
 R(x)=\frac{3x+27+(x-9)t}{4}=\frac{(3-t)^3}{4(1-t)}.             \tag{17}
\]
Here \(t=1\) is impossible by its quadratic, and \(t=3\) would give
\(x=0\) where \(t=0\). Thus \(R\ne0\). The expansion coefficient
\(R_1\) depends only on the chosen analytic branch and \(x\), by the
rational formulas for \(A_N,B_N\). The next row has no zero on
smaller discs, and differentiating the ratio gives
\[
 g_{N+1}(Nx/(N+1))=g_N(x)+R_N'(x)/(N R_N(x)).
\]
It therefore uses the same branch and the same expansion functions
in its own scaled variable. In particular
\[
 N\big(R_{N+1}(Nx/(N+1))-R_N(x)\big)\longrightarrow -xR'(x).    \tag{18}
\]

### Excluding two regular nodes

For any adjacent pair the larger modulus is \(O(N)\). To see this,
all scaled roots lie in the stated rectangle by Proposition 1:
the real part follows from the diagonal and the imaginary part from
the row sums of the skew-Hermitian part divided by \(i\).
If \(|a|/N\to\infty\), equality of the monic values forces
\(|b|/N\to\infty\) by the product of distances to those roots.
There \(R_N(x)=x+O(1)\) uniformly, using \(g_N=1/x+O(1/x^2)\)
in the exact step. More explicitly \(R_N(x)-x\) is analytic at
infinity and uniformly bounded on a fixed enclosing circle, so its
divided difference at \(x,y\) is \(O(1/|xy|)\) for both large,
by its Laurent series. Thus the divided difference of \(R_N\)
cannot vanish. Adjacent zeros would force it to vanish, including
the derivative condition at coincident nodes.

Pass to limits \(x,y\) of \(a/N,b/N\). If both stay a positive
distance from the scaled roots, (17) and (18) show that the two
values of \(R\) and the two values of \(xR'(x)/R(x)\) agree.
In terms of \(t\) the latter function is
\(2t^2/(t^2-2t+3)\). Distinct parameters \(t,u\) would therefore
satisfy \(3(t+u)=2tu\). But with \(\mathcal R(t)=(3-t)^3/(4(1-t))\),
\[
 \mathcal R(t)-\mathcal R(3t/(2t-3))
  =\frac{t^3(t-3)^3}{(t-1)(t+3)(2t-3)^2},
\]
which cannot vanish for such a pair. The denominators are nonzero
by the relation and \(t,u\ne1\). Equal parameters imply \(x=y\).
On one common disc the vanishing divided difference of \(R_N\)
now gives \(R'(x)=0\), hence \(t=x=0\) by (17). This contradicts
Theorem 7. This proves the distance assertion.

### Excluding just one sublinear node

Suppose \(x=0\), so \(y\) lies in the rectangle by the preceding
argument. At the second node the two successive ratios must both
tend to \(27/4\) by equality with the first node, where neither
denominator vanishes. The first step has limiting coefficient
\(y(y-9)/4\ne0\) on \(g_N\), so the latter is bounded there.
The exact transfer on the column \((Z_N,Z_N')\),
with output divided by \(N\), is
\[
 T_N(w)=\frac1N\begin{pmatrix}
 A_N & B_N\\
 A_N'-NB_N/w & A_N+B_N'+(1+(3N-1)/w)B_N
 \end{pmatrix}.
\]
This follows from the row equation. Both successive matrices at \(b\)
tend to the same matrix \(T\), with first row
\((\alpha,\beta)=((3y+27)/4,y(y-9)/4)\) and second row
\((-\beta/y,\alpha+(1+3/y)\beta)\).
Normalize the initial column by \(Z_N(b)\) and take a convergent
subsequence with limit \(v=(1,g)^{\mathsf T}\).
The first coordinates of \(v,Tv,T^2v\) are \(1,r,r^2\) for
\(r=27/4\). Since \(\beta\ne0\), the first coordinates of a vector
and its image determine the vector. Thus \(Tv=rv\).
This gives \(yg^2-(3+y)g+1=0\) and (17) with \(t=yg\).
The equation \(\mathcal R(t)=27/4\) gives \(t^2(t-9)=0\),
so \(y=0\) or \(27/4\), both impossible. Interchanging the nodes
proves (15).

## Cubic triples at specified starts with unrestricted coefficients

**Theorem 9 (Prime in the three degrees).**
If one of \(m+1,m+2,m+3\) is a prime \(p\ge23\), the maximum
binary cubic run at \(m\) is two.

We use only Theorem 2 for attainability and algebraicity.
For a triple write
\[
 [F]=[a,b]F,\qquad D_j=[w^j],\qquad
 [Z_N]=[Z_{N+1}]=[Z_{N+2}]=0 .
\]
Here the brackets on \(w^j\) denote a divided difference, including at
\(a=b\). Choose any extension of the valuation \(v_p(p)=1\) to the
coefficient field. For every prime the nodes are integral there.
Indeed if \(s=\min(v_p(a),v_p(b))<0\), scale both by an element of
valuation \(s\) and reduce the divided differences after dividing out
the leading scale. Only the leading monomials remain. At two residue
nodes, at least one nonzero, the divided differences of two consecutive
powers cannot both vanish. For distinct nodes this follows by taking
ratios, and for coincident nodes by differentiation. Both nodes zero
in characteristic zero are already excluded by the positive linear
coefficients.

Modulo \(p\), \(Z_p=w^p\). Hence for \(s=0\) the reductions must
coincide at a unit. If \(Z_{p+1}\) occurs, its reduction
\(w^p(w+2)\) has nonzero derivative there. Otherwise use
\(Z_{p-j}\equiv w^p P_j(1/w)\) at units for \(j=1,2\), with
\[
 P_1=t+2t^2+2t^3,\qquad P_2=t^2+8t^3+36t^4+96t^5+120t^6.
\]
Only indices through \(2j\) survive in the row. The remainder of
\(P_2'\) modulo \(P_1'\) is \(-(22t+4)/3\), and
\(P_1'(-2/11)=57/121\), excluding simultaneous derivatives for
the primes stated.

Suppose \(s>0\). If the coefficient of \(w^e\) has valuation \(v_e\),
the corresponding divided difference has valuation at least
\(v_e+(e-1)s\). When one index uniquely minimizes this expression,
its power must have vanishing divided difference at the scaled residue
nodes. The constant term is always omitted.

* In \(Z_p\) every interior coefficient has valuation at least two,
  by the binomial and rising factorial factors. The unique minimizing
  exponent is \(p\) for \(s<2/(p-1)\). It forces equal nonzero
  scaled residues.
* In \(Z_{p-j}\) for \(j=1,2\), the lowest unit exponent is \(p-3j\),
  and every lower positive coefficient has valuation one. Thus that
  exponent uniquely minimizes up to \(s<1/(p-3j-1)\), and exponent
  one uniquely minimizes above that threshold.
* In \(Z_{p+1}\), the lowest unit exponent is \(p\) and the coefficient
  of \(w\) has valuation one. Above \(1/(p-1)\), exponent one
  uniquely minimizes.

For \(N=p-1\) or \(p-2\), \(Z_{p-1}\) immediately rules out
\(s>1/(p-4)\). Below that threshold its exponent \(p-3\) rules
out the equal scaled residues forced by \(Z_p\). At equality use
\(Z_{p-2}\) if present, with exponent \(p-6\), or \(Z_{p+1}\)
with exponent one.

For \(N=p\) we have \(s\le1/(p-1)\), equal nonzero scaled residues,
and \(v_p(D_p)\ge2\) by the interior coefficients of \(Z_p\).
For \(Z_{p+1},Z_{p+2}\), denote the coefficients of \(w^p\)
by \(u_1,u_2\). Their contributions \(u_jD_p\) have valuation at least two. The terms above \(w^p\) are respectively
\(w^{p+1}\) and \(w^{p+2}+q w^{p+1}\), \(q=2(p+2)^2\equiv8\).
Below \(w^p\) the nonconstant terms modulo \(p^2\) have the forms
\[
 \begin{split}
 Z_{p+1}:&\quad -3p w+(p/6)w^3+p w^4 F(w),\\
 Z_{p+2}:&\quad -3p(8w+w^2)+p w^6 G(w),
 \end{split}
\]
with integral local coefficients. Indeed in row \(p+j\) at exponent
\(e<p\) the binomial contributes a factor \(p\) for \(e>j\),
and the rising factorial contains \(3p\) for \(e<3j\).
For \(1\le e\le j\) the product after removing \(3p\) from
the rising factorial reduces to \(-(2j)_{j-e}\) by the product of
the nonzero residues. At \(j=1,e=3\) the factors after division
by \(p\) in the binomial are \(-1/6\) and \(-1\).

Use \(D_{p+j}=a^p D_j+b^j D_p\). The first row above gives
\(a^p-3p+(p/6)D_3\) of valuation at least
\(\min(2,1+3s)\). It follows that \(ps=1\).
The second gives \((8+a+b)(a^p-3p)\) of valuation at least
\(\min(2,1+5s)\), since \(v_p(a^p)=1\).
But \(8+a+b\) is a unit and \(v_p(D_3)=2s\) by equality of the
scaled residues. These two estimates are incompatible. This proves
Theorem 9.

### A modular test using short rows

**Theorem 10 (Finite cubic range).**
The maximum binary cubic run is two at every start \(1\le m\le10000\).
Together with Theorem 9 this also proves the same assertion whenever
any of \(m+1,m+2,m+3\) is prime.

Here is the certificate criterion, valid without a cutoff on \(N\).
Choose \(5\le\ell<N\) with \(2N+\ell=kp\) for \(k=1\) or \(2\)
and a prime \(p>N+2,\ p>3\). Put \(d=N-\ell\).
Modulo \(p\) the three rows are
\[
 Z_{N+i}(w)=w^d A_i(w),\qquad
 A_i(w)=w^{3i}\sum_{j=0}^{\ell-2i}
   \binom{N+i}j(2N+2i)_j w^{\ell-2i-j}\quad(0\le i\le2).
\]
Indeed \(kp\) is the only multiple of \(p\) in each rising interval
through \(3(N+i)-1\), and has valuation one. The binomials are units.
Thus the lowest unit exponent of each row is \(d+3i\), with all
lower positive coefficients of valuation one.

The argument of Theorem 9 excludes \(s<0\). For \(s>1/(d+5)\)
the last row has unique minimum at exponent one. For
\(0<s\le1/(d+5)\) the first two have unique minima at \(d,d+3\),
including when \(d=1\). These exponents are coprime since
\(d=3N-kp\) is prime to three, so the two divided differences
cannot vanish after scaling. It remains to rule out \(s=0\).

Require gcd one for the three \(A_i\), and separately for the three
\(d A_i+w A_i'\). These tests exclude one zero residue and the
coincident unit case. For distinct units \(x,y\) with common values
of the rows at the two points, both polynomials
\[
 F_j(x,y)=\frac{A_0(x)A_j(y)-A_j(x)A_0(y)}{x-y},\qquad j=1,2,
\]
must vanish. Take their resultant in \(y\), requiring it to be
nonzero, remove all factors \(x\), and retain the product \(r(x)\)
of all distinct irreducible factors. Both residues must be roots of
\(r\) by symmetry. It suffices to find a linear combination
\(V=x^d(A_0+h A_1+h^2 A_2)\) whose powers from zero through
\(\deg r-1\) span \(\mathbb F_p[x]/(r)\). Then \(x\) itself is
a polynomial in \(V\) on this set, excluding distinct residues with
the same values. Degree at most one needs no rank test. Extra roots
of the resultant can only make the sufficient criterion harder.

The [exact checker](flat_top_binary_cubic_triples.py) uses the first
successful \(\ell\le60\) and \(1\le h\le4\) for \(26\le m\le10000\).
For starts 1 through 25 it uses primes above \(3(N+2)\) and takes
the gcd of the projections from the first and second divided differences
and from the first and third. Gcd one excludes a common point.
The inputs are generated by the displayed formulas. The controls include
direct binomial expansion, agreement of both methods on overlapping
starts, invalid parameters and a deliberately nonseparating square.

Run from the root with CPython 3.12.3, python-flint 0.9.0 and FLINT 3.6.0:

```sh
.venv/bin/python research/factorial/image-rigidity/flat_top_binary_cubic_triples.py
```

The internal run passed all controls and certified 25 direct and 9975
shortened cases. The largest successful \(\ell\) used was 39.
No general existence of a successful prime is asserted.

## The sharp cubic window at almost every start

**Theorem 11 (Density one for the binary cubic).**
For \(S=x+y,\ f=S^3+S(ax+by)\), the number of positive integers
\(m\le X\) for which **some** complex \(a,b\) give
\(\Lambda(f^m)=\Lambda(f^{m+1})=\Lambda(f^{m+2})=0\) is
\[
                         O\big(X/(\log X)^{1/50}\big).
\]
Outside this exceptional set the maximum run at \(m\) is exactly two,
by Theorem 2. The exceptional set allows the coefficients to vary
with the start. The exclusion transfers to every characteristic-zero field.

The idea is to use the **size** of the collision correspondence in
Theorem 10. For instance, with \(2N+\ell=kp\), at distinct units with
\(A_i(x)A_i(y)\ne0\) a collision gives
\[
 (A_i(y)/A_i(x))^2(x/y)^{3\ell}=((x/y)^k)^p.
\]
Frobenius can send \((x,y)\) to a different pair. We can allow
collisions and bound the degree of the field of a hypothetical triple
by the length of a finite intersection. A second prime forces a larger
degree. This lets us use large prime **factors** of integers near \(N\).
Varying the multiplier introduces one extra valuation to analyze.

### A criterion with two primes

Write \(N=m+1\) and take
\[
 N+L=Kp,\qquad L\ge4,\quad K\ge1,\quad 3\nmid K,\quad
 p\text{ prime},\quad p>6(L+K).
\]
This is the even case \(\ell=2L,\ k=2K\) of the row shortening.
Define the monic polynomials
\[
 H_l(w)=\sum_{b=0}^{2l}\binom{2l}b(l)_b w^{2l-b},\qquad
 G_K(T)=\sum_{a=0}^{K-1}(-1)^a\binom{K-1}a(2K)_a T^{K-1-a}.
\]
For a primitive cube root \(\zeta\) put
\[
 E_L=\operatorname{Res}(H_L,H_{L-1}),\qquad
 J_K=\operatorname{Norm}_{\mathbb Q(\zeta)/\mathbb Q}
       \operatorname{Res}_T(G_K(T),G_K(\zeta T)),\qquad J_1=1.
\]

**Proposition 12 (Two-prime criterion).**
Under the hypotheses above, \(E_L J_K\ne0\). If \(p\nmid E_L J_K\),
every triple at this start satisfies
\[
 [\mathbb Q(a,b):\mathbb Q]\le D_L=(4L+3)^2.                       \tag{19}
\]
Consequently a prime \(q\ge7\) dividing \(N+1\) with
\[
 D_L\left(\frac1{q-1}+\frac{\log_q(3N)}{q-4}\right)<1              \tag{20}
\]
excludes all triples.

To prove the implication from (19), suppose there is a triple.
The nodes are algebraic integers by Theorem 2 and the leading-power
argument of Theorem 9. Modulo \(q\) the last two rows
\(Z_{N+1},Z_{N+2}\) become \(w^{N+1}, w^{N+1}(w+2)\).
Indeed the first rising factorial starts at a multiple of \(q\).
In the second row the binomial vanishes for \(2\le j<q\)
and the rising factorial vanishes for \(j\ge q\).
These reductions exclude every possibility except
two zeros, including on the diagonal. Indeed the divided difference of
the second minus \(b+2\) times that of the first gives \(a^{N+1}\),
and we can interchange the nodes. In a field of degree at most \(D_L\)
both valuations must therefore be at least \(1/D_L\), with \(v_q(q)=1\),
since the local ramification index is at most the field degree.

Write \(c_e=[w^e]Z_N\). For \(2\le e\le N\),
\[
 \frac{c_e}{c_1}=\frac{\binom Ne}{N\prod_{h=2}^e(3N-h)}.
\]
Since \(3N\equiv-3\pmod q\), the denominator is a unit for \(e<q-3\). Thereafter its valuation
is at most \((e-1)/(q-1)+\log_q(3N)\) by counting multiples of
successive prime powers. By (20), \(c_1\) alone has minimum valuation
in the divided difference of \(Z_N\), a contradiction.

### Nonvanishing of the two resultants

Use \(H_{n,s}=\sum_j\binom nj(s)_j w^{n-j}\) in this paragraph,
so \(H_l=H_{2l,l}\) and \(G_K(T)=(-1)^{K-1}H_{K-1,2K}(-T)\).
The coefficient recurrence gives
\[
 wH''+(1-n-s-w)H'+nH=0.                                         \tag{21}
\]
For positive integral \(s\) the constant is nonzero and the roots are
simple in characteristic zero, by (21). The same holds modulo a prime
larger than \(n+s\), since a multiple root of multiplicity \(j\le n\)
away from zero would give a nonzero leading term from \(H''\).

Take \(n=2L-2,\ s=L-1,\ H=H_{n,s}\) and \(I_j=\mathbb E(X+w)^{n+j}\)
for \(X\) gamma of shape \(s\) and rate one. Then \(I_0=H\),
\(I_1=(w+s+n)H-wH'\), and integration by parts gives
\[
 I_2=(w+s+n+1)I_1-w(n+1)H,\qquad
 sH_L=(s+n+2)I_2-w(n+2)I_1 .
\]
Thus at a zero of \(H\) the last expression equals
\(-wH'(w)(sw+(s+n+2)(s+n+1))\).
The even moment \(H\) is strictly positive on the real axis. This
proves \(E_L\ne0\).

For \(J_K\) work at 3 with \(H=H_{K-1,2K}\), \(n=K-1,\ \sigma=3K-1\).
Modulo 3 the polynomial is \(w^n\) for \(K\equiv1\pmod3\) and
\(w^{n-1}(w+1)\) for \(K\equiv2\pmod3\), directly from the first
three coefficients and \(3\mid(2K)_3\). Thus at most one root is
a unit. At any other root \(\alpha\) set
\(h_j=\alpha^{j-1}H^{(j)}(\alpha)/H'(\alpha)\).
Here \(h_0=0,\ h_1=1\), and (21) gives
\[
 h_{j+2}=(\sigma-1-j+\alpha)h_{j+1}-(n-j)\alpha h_j .
\]
All are integral at 3 and \(h_j\) has positive valuation for \(j\ge3\),
since \(\sigma-2\equiv0\pmod3\). In
\[
 \frac{H(\zeta\alpha)}{\alpha H'(\alpha)}
      =\sum_{j=1}^n h_j(\zeta-1)^j/j!
\]
the first term has valuation \(1/2\), the second if present at least
one, and every later term strictly more than \(1/2\) since
\(v_3(j!)\le(j-1)/2\). Hence rotation by \(\zeta\) cannot take a root
to a root. This proves \(J_K\ne0\). The Sylvester determinants give
\[
 \log |E_L|\ll L^2\log(2L),\qquad \log |J_K|\ll K^2\log(2K),          \tag{22}
\]
as the matrices have linear size and the logarithms of the maximum
entry moduli are \(O(L\log(2L))\) and \(O(K\log(2K))\), respectively.

For example \(m=10013\) has all three degrees composite. Take
\(N=10014,\ L=4,\ K=2,\ p=5009\), and \(N+1=5q\) with \(q=2003\).
Trial division through 70 suffices for both primes. Here \(G_2=T-4\)
has no pair of roots related by a primitive cube root modulo \(p\).
The calculation with \(I_2\) above shows that a common root of
\(H_4,H_3\) modulo \(p\) would be \(-110/3\equiv1633\), whereas
\(H_3(1633)\equiv4421\). Finally \(D_4=361\) and \(3N<q^2\), so
the left side of (20) is less than \(3\cdot361/(q-4)<1\).

### Counting the unit collisions with multiplicity

Suppose \(p\nmid E_L J_K\). For \(l=L,L-1,L-2\), the row
\(Z_{Kp-l}\) reduces to \(w^{Kp-3l}H_l(w)\) modulo \(p\). Indeed
only \(j\le2l\) survive and
\(\binom{-l}j(-2l)_j=\binom{2l}j(l)_j\).
Set \(A_i(w)=w^{3i}H_{L-i}(w)\) for \(0\le i\le2\). The degrees are
\(2L+i\), all are monic, and \(A_0,A_1\) are coprime since
\(p\nmid E_L H_L(0)\). A single zero residue together with a unit
is therefore impossible.

On the torus \(xy\ne0\) the ideal of the three reduced divided differences
contains
\[
 F_j(x,y)=\frac{A_2(x)A_j(y)-A_j(x)A_2(y)}{x-y},\qquad j=0,1.         \tag{23}
\]
Indeed combine the divided differences with coefficients \(A_j(y)\)
and \(-A_2(y)\) and divide by \(x^{Kp-3L}\). This holds on the
diagonal as a polynomial identity after clearing the unit.

The leading coefficients in \(x\) of the two polynomials (23), both
of \(x\)-degree \(2L+1\), are \(A_0(y),A_1(y)\). Homogenize (23)
in \(y\) to degree \(d=2L+1\) and take the resultant in \(y\).
By the Sylvester determinant its coefficient at \(x^{2d^2}\) is
the resultant of \(A_0,A_1\) homogenized to that same degree.
It is nonzero, including at infinity since \(A_1\) is monic of degree
\(2L+1\). There is no common vertical line \(x=c\) either, since the
leading coefficients in \(y\) are \(A_0(x),A_1(x)\). Hence the
intersection is finite, of length at most \((4L+3)^2\) by Bézout
using the total degrees.

It remains to show that **every** reduction of the pair consists of
units. Once this is done, let \(R=\mathbb Z_p[a,b]\) inside
\(\mathbb Q_p\otimes_{\mathbb Q}\mathbb Q(a,b)\), using the diagonal
images of \(a,b\). This is finite free of rank
\([\mathbb Q(a,b):\mathbb Q]\) by integrality and torsion freeness.
The norms of both nodes are \(p\)-units, so both are invertible in
\(R\) by their characteristic polynomials. Thus \(R/pR\) is a quotient
of the algebra on the torus cut out by (23). Its dimension gives
(19), even if distinct conjugates coalesce.

### Excluding two nonunit nodes

Take any embedding into \(\overline{\mathbb Q}_p\) and suppose
\(s=\min(v_p(a),v_p(b))>0\). For the row \(Z_{Kp-l}\), write
\(j=ip+r,\ 0\le r<p\). Its coefficient at \(e=Kp-l-j\)
has valuation
\[
                     i+[r>2l]+[r>p-l].                        \tag{24}
\]
The rising product gives the first two terms by counting multiples
of \(p\), and the binomial gives the last by borrowing. All factorial
arguments are below \(p^2\).

In the divided difference, omit \(e=0\) and minimize (24) plus
\((e-1)s\). Within each block \(i\), the best exponent with
\(r\le2l\) is \((K-i)p-3l\). For \(r>2l\) and \(i<K-1\)
the exponent is greater than the next block's best exponent and the
valuation is at least that of the latter. In the last block the
remaining candidate is exponent one of valuation \(K\).
Hence for \(s<1/p\) the unique minimum is \(Kp-3l\). In the first
two rows these exponents differ by three and are coprime because
\(3\nmid Kp\). Their divided differences cannot both vanish after
scaling the nodes to minimum valuation zero. For \(s>1/p\) the
competition is between \(p-3l\) and one, with threshold
\(1/(p-3l-1)\). Above the last row's threshold exponent one wins
there. Up to and including that threshold the first two rows have
unique minima \(p-3L,p-3L+3\), again coprime.

#### The tie at \(s=1/p\)

Choose \(\rho^p=p\) and put \(u=a/\rho,\ v=b/\rho\), with \(u\)
a unit after interchange. Write \(O(\rho^r)\) for valuation at least
\(r/p\), coefficientwise for polynomial errors. In particular the
same error bound holds after taking a divided difference at integral
nodes, however close they are. Set
\[
 \begin{aligned}
 B(T)&=T G_K(T), & C(T)&=B'(T)-3K G_K(T),\\
 d_l&=(-1)^l(2l)!/(3l)!, &
 g_l(w)&=\sum_{h=0}^{p-3l-1}\frac{(l)_h w^h}{h!(3l+1)_h}.
 \end{aligned}
\]
The roots of \(B\) modulo \(p\) are simple by (21) and \(G_K(0)\ne0\).
At them \(C\) is nonzero, since \(C(0)=(1-3K)G_K(0)\) and at
nonzero roots \(C=B'\).

The two parts of the scaled row are given by
\[
 \frac{\rho^{3l}}{p^K}Z_{Kp-l}(\rho z)
  = B(z^p)z^{-3l}H_l(\rho z)
    +\rho^{3l}d_l C(z^p)g_l(\rho z)+O(\rho^p).                    \tag{25}
\]
The displayed negative power cancels against \(z^p\). To check (25),
put \(b_i=(-1)^i\binom{K-1}i(2K)_i\). For \(r\le2l\) the scaled
power of \(\rho\) is \(2l-r\). The unit part of the coefficient
reduces to \(b_i\binom{2l}{r}(l)_{r}\) by Lucas' theorem and the
product \(-1\) of nonzero residues in a full block. For
\(2l<r\le p-l\) put \(h=p-l-r\). The scaled power is \(3l+h\).
The binomial reduces to \(\binom{K-1}i\binom{-l}h\), and the
rising product divided by \(p^{i+1}\) reduces to
\[
 (-1)^i(2K)_{i+1}(2l)!(p-3l-h-1)! .
\]
Using \((p-1-t)!\equiv(-1)^{t+1}/t!\) gives the coefficient
\(-(2K+i)b_i\,d_l(l)_h/(h!(3l+1)_h)\). Here \(-(2K+i)b_i\)
is the coefficient of \(T^{K-1-i}\) in \(C\). The other terms
have scaled power at least \(p\) by (24), as do all errors from
reducing unit parts. This proves (25).

Write \(\Delta=[u,v]\) for divided differences and set
\[
 W(z)=B(z^p)z^{-3L}H_L(\rho z),\qquad
 F_i^*(z)=z^{3i}H_{L-i}(\rho z)/H_L(\rho z)\quad(i=1,2),\qquad
 V_l(z)=C(z^p)g_l(\rho z).
\]
After cancelling \(z^{3L}\) in \(W\), all denominators are units
at integral nodes. Each left side of (25) has zero divided difference,
since \([u,v]Z_{Kp-l}(\rho z)=\rho[a,b]Z_{Kp-l}\).
The first equation gives \(\Delta W=O(\rho^{3L})\).
Using \(\Delta(W F_i^*)=W(u)\Delta F_i^*+F_i^*(v)\Delta W\),
the other two give
\[
 W(u)\Delta F_i^*+\rho^{3(L-i)}d_{L-i}\Delta V_{L-i}
      =O(\rho^{3L}) \qquad(i=1,2).                                \tag{26}
\]

If \(\Delta F_1^*\) is not a unit then \(\bar v/\bar u\) is a
primitive cube root, since \(F_1^*\) reduces to a unit times \(z^3\)
and \(p>3\). In this case at least one of the two divided differences
of \(F_i^*\) has valuation at most \(1/p\). Indeed, normalize \(F_i^*\)
by its leading scalar \(H_{L-i}(0)/H_L(0)\), calling the result \(U_i\).
Put \(c_l=H_l'(0)/H_l(0)=2l/(3l-1)\). Then
\[
 U_2-U_1^2=(c_{L-2}-2c_{L-1}+c_L)\rho z^7+O(\rho^2).
\]
The coefficient in parentheses is
\(12/((3L-7)(3L-4)(3L-1))\), a unit, and \(\Delta(z^7)\) is
a unit for this residue ratio. The assertion follows by taking
divided differences. Now (26) gives \(W(u)=O(\rho^{3L-7})\)
and the same for \(W(v)\). Both \(\bar u^p,\bar v^p\) would be
nonzero roots of \(G_K\) differing by a primitive cube root factor.
This contradicts \(p\nmid J_K\).

Thus \(\Delta F_1^*\) is a unit. From (26) first with \(i=1\)
and then \(i=2\) we obtain
\[
 W(u),W(v)=O(\rho^{3L-3}),\qquad \Delta V_{L-2}=O(\rho^3).          \tag{27}
\]
To see the contradiction even for very close nodes, write
\(B(z^p)=W(z)z^{3L}/H_L(\rho z)\). Both values and the divided
difference of \(B(z^p)\) are \(O(\rho^{3L-3})\). In particular
\(C(u^p),C(v^p)\) are units. Put \(l=L-2\). We have
\[
 \Delta V_l=C(u^p)\big(\rho\,l/(3l+1)+O(\rho^2)\big)
                   + g_l(\rho v)\Delta(C(z^p)).
\]
If \(\bar u=\bar v\), the divided difference of \(B\) at \(u^p,v^p\)
is a unit by simplicity. The chain rule for divided differences
first gives \(\Delta(z^p)=O(\rho^{3L-3})\) and then
\(\Delta(C(z^p))=O(\rho^{3L-3})\).

If \(\bar u\ne\bar v\), (27) forces \(C(u^p),C(v^p)\) to have
equal residues. Each of \(u^p,v^p\) differs by \(O(\rho^{3L-3})\)
from the simple root of \(B\) lifting its residue, by Hensel's lemma.
These lifts lie in a common unramified extension of \(\mathbb Q_p\).
The \(C\)-values of the lifts thus agree modulo \(p\), so again
\(\Delta(C(z^p))=O(\rho^{3L-3})\) since \(u-v\) is a unit.
In both cases \(\Delta V_l\) has valuation exactly \(1/p\),
contradicting (27). This proves Proposition 12.

### Counting the starts

Work with integral \(X\le N\le2X\) for large \(X\). Put
\[
 H=\lfloor\exp((\log X)^{1/4})\rfloor,\quad Y=X^{4/5}.
\]
We seek \(4\le L\le H\) for which \(N+L\) is prime to three and
has a prime factor \(p>Y\). The indicator of these integers is
the difference of the two real multiplicative functions
\[
 1_{3\nmid n},\qquad 1_{3\nmid n}\,1_{P^+(n)\le Y},
\]
where \(P^+\) is the largest prime factor and \(P^+(1)=1\).

Their long means on \([X,2X]\) differ by at least an absolute
constant \(c>0\). Indeed primes \(Y<p\le X^{9/10}\) give disjoint
sets of multiples there, each with \(\gg X/p\) multiples prime to
three. To see that \(\sum_{p\le t}\log p/p=\log t+O(1)\), expand
\(\log(\lfloor t\rfloor!)=t\log t+O(t)\). The terms from prime powers of
exponent at least two are \(O(t)\) by convergence of
\(\sum_{n\ge2}\log n/(n(n-1))\), and replacing the first powers'
floors costs \(O(t)\) since \(\sum_{p\le t}\log p=O(t)\).
The latter bound follows by summing
\(\sum_{r<p\le2r}\log p\le\log\binom{2r}r\) over dyadic blocks.
The difference at the two cutoffs proves the required lower bound
on \(\sum 1/p\).

Apply [Matomäki and Radziwiłł, Theorem 1, pp. 1015–1016](sources/matomaki-radziwill-2016-annals.pdf)
to both functions with \(h=H\) and fixed \(0<\delta<c/4\).
The theorem is uniform in the bounded real multiplicative function,
including the moving cutoff \(Y\). For each, the mean on
\([N,N+H]\) with divisor \(H\) differs from its long mean by at most
\(\delta+O(\log\log H/\log H)\) outside
\[
 O_\delta\left(X\left((\log H)^{1/3}H^{-\delta/25}
                             +(\log X)^{-1/50}\right)\right)
\]
integer starts. Thus outside \(O(X/(\log X)^{1/50})\) starts there
are \(\gg H\) choices, even after dropping the first four offsets.

Here \(K=(N+L)/p\le3X^{1/5}\), so \(p>6(L+K)\) for large \(X\).
The number of starts having even one candidate with \(p\mid E_L J_K\)
is, by (22), at most
\[
 \sum_{4\le L\le H}\sum_{K\le3X^{1/5}}
       \frac{\log|E_L J_K|}{\log Y}\ll X^{3/5+o(1)} .
\]
Indeed \(L,K,p\) determine \(N\). This estimate uses no independence
of prime factors at different offsets.

Finally almost every \(N+1\) has a prime factor \(q>H^3\). The
logarithm of the part supported on primes up to \(H^3\), summed over
the interval, is bounded by
\[
 \sum_{\substack{q\le H^3\\q\ {\rm prime}}}\sum_{j\ge1}
          \frac{3X\log q}{q^j}\ll X\log H .
\]
Thus only \(O(X\log H/\log X)\) starts lack such a prime.
For \(q>H^3\) the left side of (20) is \(O((1+\log X)/H)=o(1)\).
Proposition 12 now gives the claimed dyadic estimate. Summing dyadically
and shifting from \(N\) to \(m=N-1\) proves Theorem 11.

## What all the conjugates force

Keep \(N=m+1\) and put \(d=[\mathbb Q(a,b):\mathbb Q]\).
The choice of the near node in (15) need never be made globally.
For instance, for any integral polynomial \(P\) the symmetric auxiliary
\(P(a)P(b)\) satisfies
\[
 |\operatorname{Norm}(P(a)P(b))|^{1/d}
 \le \sup_{w\in U}|P(w)|\,\sup_{w\in V}|P(w)|
\]
if each conjugate pair lies in \(V^2\) and meets \(U\subset V\).
One can use the actual largest normalized distance in (15) over the
embeddings. It tends to zero since a maximizing embedding at each
start gives another sequence of triples. The same argument applies to
the size bounds. A norm contradiction still needs a nonzero value and
enough divisibility.

Here is a limitation even for arbitrary bivariate auxiliaries. At every
prime \(q\mid N(N+1)\), both nodes reduce to zero at **every** place,
by the two reductions in the proof of Proposition 12 applied
at the degree divisible by \(q\). These reductions, integrality, any
degree bound at least one and (15) together admit the following
integer pairs for arbitrarily large \(N\).

Take \(x+y\sqrt2=(1+\sqrt2)^{3\cdot5^h}\), \(N=x^2\), so
\(N+1=2y^2\). We have \(5^{h+1}\mid y\) by starting at \(7+5\sqrt2\)
and taking fifth powers. Thus
\[
 R=\operatorname{rad}(N(N+1))\le 2xy/5^h=o(N).
\]
Since \(N\) is odd, \(Z_N\) has a real root in \([-3N,-N]\) by
Proposition 1. Take the nearest multiple of \(R\) to it and the
next multiple as the two nodes. Even **both** distances are \(o(N)\).
In fact one can impose all the reductions of the three divided
differences at these primes. For degrees \(j,j+1\) with \(q\mid j\)
this follows from the two reductions used above. For degree \(j-1\)
or \(j+2\) it also requires the linear coefficient to vanish modulo
\(q\). In the example \(q\le 2y+x=o(N)\), so the rising product
in that coefficient has length at least \(q\) for large \(N\).
These are examples for the listed necessary conditions only. They
preclude a strict norm contradiction with nonvanishing deduced solely
from those conditions, even with degree one. They do not model the
higher congruences of the three rows.

### A prime power test in the coefficient field

**Theorem 13 (Escape from bounded degree).**
For each fixed integer \(D_0\ge1\) only finitely many starts admit a binary cubic
triple of degree \(d\le D_0\). More explicitly, for \(j=N,N+1\) and
each prime power \(q^h\Vert j\) with \(q>4d+1\), a triple requires
\[
                   q^h-1\le 2d\log_q(3j).                         \tag{28}
\]
In particular a bounded offset \(L\) in (19) suffices for eventual
exclusion without choosing the second prime in (20).

Indeed fix a place over \(q\). Both nodes have valuation at least
\(1/d\) by the reductions above. In degree \(j\), writing \(c_e\) for
the coefficient of \(w^e\), we have
\[
 c_e/c_1=\binom{j-1}{e-1}\Big/\Big(e\prod_{i=2}^e(3j-i)\Big).
\]
For \(2\le e<q^h\) the denominator valuation is
\(v_q(e)+v_q(e!)\le 2(e-1)/(q-1)\). For \(e\ge q^h\) it is at most
\(2(e-1)/(q-1)+\log_q(3j)\), by counting multiples in the interval
and using \(v_q(e)\le(e-1)/(q-1)\). Failure of (28) makes both bounds
strictly less than \((e-1)/d\) in their respective ranges.
The linear term would then be the unique minimum in the divided
difference, which is impossible.

For the finiteness assertion fix the primes \(S_0=\{q:q\le4D_0+1\}\).
The part of each \(j\) outside \(S_0\) is \(N^{o(1)}\). In fact (28)
gives \(q^h\log q=O_{D_0}(\log N)\), hence
\(q=O_{D_0}(\log N/\log\log N)\). First powers contribute
\(o(\log N)\) to the logarithm by the elementary prime sum bound
used in Theorem 11. Higher powers occur only for
\(q=O_{D_0}(\sqrt{\log N})\), each contributing \(O_{D_0}(\log\log N)\).

Apply [Schlickewei, Theorem 4.1, pp. 395–396](../../arithmetic/sources/schlickewei-special-linear-forms-1976.pdf)
to the integer vectors \((N,N+1)\) with independent real forms
\(X,Y-X\). At each \(q\in S_0\) take just the coordinate divisible
by \(q\), or \(X\) if neither is. There are finitely many choices of
systems, so apply the theorem separately to each fixed system. The
product of absolute values is
\[
 N\prod_{q\in S_0}|N(N+1)|_q=N^{-1+o(1)}.
\]
Thus the theorem with exponent \(1/2\) puts all sufficiently large
such vectors in finitely many proper rational subspaces. Each line
contains at most one. This argument supplies no numerical final start.
[Theorem 15](#effective-degree-bounds-from-three-consecutive-degrees)
gives an effective alternative using the local inequality (28).

## A large prime factor in any of the three degrees

**Theorem 14 (One large prime factor).**
Suppose \(n=kp\) is one of \(N,N+1,N+2\), with \(p\ge11\) prime
and \(1\le k<p/3\).

* For \(n=N\) or \(N+1\) there is no triple.
* For \(n=N+2\) every triple satisfies \(d\le8\). In particular (28)
  with 8 in place of \(d\) is necessary at primes \(q>33\).
  Also \(p\mid\mathcal R_k\) for the nonzero integer (R) below.

Consequently at all sufficiently large starts admitting a triple,
every prime factor of each of the three degrees \(j\) is at most
\(\sqrt{3j}\). This last assertion uses Theorem 13. The first two
placements give an all-start exclusion on their stated domain.

For \(d>8\), the bound (28) also holds for \(j=N+2\) without
any restriction on its factorization.

The proof below excludes two nonunits locally in all three placements.
In the last placement there is a residual unit problem. Two symmetric
polynomials of fixed degree then bound the length of the reduction of
the **whole** conjugate set, even in the presence of ramification.

### The unit calculation

Modulo \(p\) we have \(Z_n=w^n,\ Z_{n+1}=w^n(w+2)\).
These force two nonunits when both occur. In the last placement one
unit forces two, and \(Z_{n-l}=w^n P_l(1/w)\) on units for
\(l=1,2\), with \(P_l\) from Theorem 9. These identities follow
from the same first coefficients there since \(n\equiv0\bmod p\).
Suppose the nonunit case has been excluded at every embedding.
Use the finite free ring \(R_p=\mathbb Z_p[a,b]\) as in Proposition 12.
Both nodes are invertible. In \(R_p/pR_p\) put \(t=1/a,\ u=1/b\).
Both divided differences \([t,u]P_l\) vanish by the product rule
and \([a,b]w^n=0\). This uses \([a,b](1/w)=-1/(ab)\), a unit.

Writing \(s=t+u,\ z=tu\), the first equation gives
\(z=s^2+s+1/2\). Substituting it into the second gives
\[
                  144s^4+348s^3+336s^2+143s+20=0.                \tag{29}
\]
For example, the divided differences of the powers follow from
\(D_1=1,D_2=s,D_{i+2}=sD_{i+1}-zD_i\).
The leading coefficient in (29) is a unit. Adjoining \(t\) by
\(t^2-st+z=0\) gives dimension at most eight, since \(u=s-t\) and
the inverses of \(t,u\) already lie in their finite subalgebra
(multiplication by either is injective there). This proves the
degree claim once the local exclusion is established.

There is also a symmetric polynomial test on the ratio. Put
\[
 Q(Z)=181Z^4-1571Z^3+4503Z^2-4489Z+800,\qquad
 A(U)=U^4 Q(2+U+U^{-1}).
\]
The resultant in \(s\) of the quartic (29) and
\((s^2+s+1/2)Z-s^2\) is \(Q(Z)/2\), by the Sylvester determinant.
Thus \(Q((a+b)^2/(ab))=0\) in \(R_p/pR_p\). Equivalently
\((ab)^4 Q((a+b)^2/(ab))\) is an integral symmetric auxiliary
divisible by \(p\) in \(R_p\). Its field norm is divisible by \(p^d\).
The rational expression before clearing denominators is bounded at
every complex embedding along growing triples by (15), but the
cleared expression has only an \(O(N^8)\) bound there. The second
equation at the **same residue pair** removes this height loss locally.
In the residue field \(U=a/b\) satisfies \(U^k=1\) since
\(U^{kp}=1\). Hence
\[
               p\mid\mathcal R_k=\operatorname{Res}_U(A(U),U^k-1).
                                                               \tag{R}
\]
This test includes the diagonal. The integer \(\mathcal R_k\) is
nonzero for every \(k\). Indeed \(Q\) is primitive and irreducible
modulo 7 up to its leading unit. Modulo 7 the remainder of
\(Z^{49}-Z\) by \(Q\) is \(2Z^3+2Z-1\), whose inverse modulo \(Q\)
is \(-2Z^3-Z^2+Z+3\). Thus there is no factor of degree one or two.
As the leading coefficient over the integers is 181, no root of \(Q\)
is an algebraic integer, whereas \(2+U+U^{-1}\) is one at a root
of unity. For instance, for \(k=2\) the only prime divisors are
\(2,3,5,19\), from \(Q(4)=684,\ Q(0)=800\).

In fact the test gives information even without \(3k<p\).
For **any** \(p\ge11\) dividing \(N+2=kp\), the same unit
reductions hold, since only the leading terms through \(2l\)
survive in the row at \(-l\). One unit embedding forces (R).
If every embedding gives units then (29) gives \(d\le8\) as
before. Consequently for \(d>8\) there must be a nonunit
embedding, with both nodes nonunits, at every such prime. The
proof of (28) needs only one such embedding. Thus **when \(d>8\),
(28) applies to all three degrees**, including \(N+2\).

### Reducing the nonunit case to a single valuation

Suppose \(s=\min(v_p(a),v_p(b))>0\), with \(v_p(p)=1\).
First consider \(s>1/p\). In rows \(n-l\) for \(l=0,1,2\)
the unique minimizing exponent in the divided difference is
\(p-3l\) strictly below the respective thresholds
\[
                     2/(p-1),\quad 1/(p-4),\quad 1/(p-7).
\]
Above the threshold the linear term wins. For \(l=1,2\) this is
(24), valid here since \(p>3k,\ p\ge11\). For \(l=0\) the
coefficient at exponent \(ip\) has valuation \(k-i\), and at
\(ip+h,\ 1\le h<p\), valuation \(k-i+1\). This follows by counting
multiples of \(p\) in the rising factorial and one binomial borrow.
In row \(n+1\) the coefficients at \(ip,ip+1\) have valuation
\(k-i\), those at \(ip+h,\ 2\le h<p\), at least \(k-i\).
Thus the linear term wins for \(s>1/(p-1)\). When \(n+1\) occurs
and \(s\le1/(p-1)\), the middle placement uses the coprime
minimizers \(p,p-3\). The last placement uses \(p,p-6\)
through \(1/(p-4)\). Two such coprime powers cannot have zero
divided differences after scaling.

The first placement at \(1/p<s\le1/(p-1)\) needs a separate check.
In \(Z_n\) the minimizer \(p\) forces equal nonzero scaled residues.
Write \(D_i=[a,b]w^i\). In row \(n\), subtracting the terms at
multiples of \(p\) leaves terms of valuation at least \(k+1\)
in the divided difference. Since \(D_{ip}=D_p[a^p,b^p]w^i\)
and \(ps>1\), the coefficient multiplying \(D_p\) has valuation
\(k-1\). Hence \(v_p(D_p)\ge2\).
In \(Z_{n+1}\) all multiples of \(p\) now contribute valuation
at least \(k+1\), leaving the linear term alone at \(k\).

Next let \(0<s<1/p\), and take \(v_p(a)=s\). The leading power
in \(Z_n\) forces \(b/a\) to reduce to a \(k\)-th root of unity.
In the first placement use \(Z_{n+2}-10 Z_{n+1}\). The unique
minimum is at \(n+1\) with coefficient \(8-10=-2\bmod p\).
Indeed at \(ip,ip+1,ip+2\) in \(Z_{n+2}\) the coefficients have
valuation at least \(k-i\), as do those at \(ip+h,\ 3\le h<p\)
by a binomial borrow. At \(ip\) the coefficients in the combination
have valuation at least \(k-i+1\), by the common factor computed
below in (31). The consecutive leading powers \(n,n+1\)
exclude this placement.

In the other placements row \(n-1\) forces \(\bar r\), for \(r=b/a\),
to be a primitive cube root by its minimizing exponent \(n-3\).
Put \(\lambda_w=p/w^p,\ \eta=1-ps\). At \(w=a,b\),
\[
 \begin{aligned}
 Z_n(w)/w^n&=1-2k^2\lambda_w+o(\lambda_w),\\
 Z_{n-l}(w)/w^{n-3l}&=H_l(w)+O(\lambda_w)\quad(l=1,2),\\
 Z_{n+1}(w)/w^n&=(2+w)(1-k(2k+1)\lambda_w)+o(\lambda_w).
 \end{aligned}                                                    \tag{30}
\]
Here little \(o\) means strictly higher valuation. These follow by
grouping powers in blocks of \(p\) as in (24) and (31). In the
last row the terms at \(ip+h,\ h\ge2\) are of order at least
\(\lambda_w^{k-i}w^h\), with \(i<k\).
The ratio \(Z_{n-1}/Z_n\) gives \(r^3=1+O(a)+O(\lambda_a)\).
So \(r\) differs from its cube root lift by valuation at least
\(\min(s,\eta)\). Since \(3\mid k\), \(r^n-1\) has valuation
strictly greater than \(\min(s,\eta)\), by taking the \(p\)-th
power. If \(\eta\le s\), equality in the first row of (30)
is impossible since \(\lambda_b/\lambda_a=r^{-p}\not\equiv1\).
If \(\eta>s\), the middle placement contradicts equality in the
last row. For \(\eta>s\) in the last placement use \(Z_{n-2} Z_n/Z_{n-1}^2\).
Up to errors of valuation greater than \(s\) it is
\(H_2(w)/H_1(w)^2\), with logarithmic derivative \(4/5-2\)
at zero, a unit. The values cannot agree.

### Expansions at the tie

Now \(s=1/p\). Choose \(\rho^p=p\), put \(a=\rho u,\ b=\rho v\)
with \(u\) a unit, and write \(\nu=pv_p\), so \(\nu(\rho)=1\).
Use \(O_i\) for valuation \(\nu\ge i\), also coefficientwise.
Set \(w=\rho z,\ T=z^p,\ X=u^p,\ Y=v^p,\ r=v/u\).
Write \(\Delta=[u,v]\) in the variable \(z\).
The following polynomials control all five possible rows:
\[
 F(T)=(-1)^k Z_k(-T),\qquad B=TF'/k,\qquad C=(3F-B)/2 .
\]
In this formula \(Z_1=w+2\). The differential equation (21) gives
\[
 B'=3F'+F-B,\qquad C'=(B-F)/2.
\]
Modulo \(p\), \(F\) has only simple roots by (21) and \(F(0)\ne0\).
Thus \(F,B\) have no common root. The roots of \(B\) and of \(C\)
are simple, since at a root of either its derivative equals \(F\),
except that \(B'(0)=F'(0)/k\ne0\). The latter follows from
\(3k<p\). All root lifts used below can be taken in an unramified
extension by Hensel's lemma.

For the rest of the proof let \(P_i(z)=Z_{n+i}(\rho z)/p^k\),
replacing the unit-case notation. We have
\[
 \begin{aligned}
 P_0&=F(T)+O_p,\\
 P_1&=(2+w) C(T)+w^3 (B-F)(T)(1+w/2)/12+O_5,\\
 P_2&=(20+8w+w^2) C(T)+w^6(B-F)(T)(1+4w/7)/720+O_8,\\
 \rho^{3l}P_{-l}&=B(T) z^{-3l}H_l(w)
       +\rho^{3l}d_l(F-B)(T)g_l(w)+O_p\quad(l=1,2).               \tag{31}
 \end{aligned}
\]
Here \(O_p\) means \(\nu\ge p\), including after a divided difference.
The last line is (25), with \(TG_k=B\) and \(B'-3kG_k=F-B\).
Its coefficient proof only needs \(p>3k,\ p>3l+1\) here.
The negative powers of \(z\) cancel. In particular
\(g_l(w)=1+l w/(3l+1)+O_2\).

For detail let \(f_i=(-1)^{k-i}\binom ki(2k)_{k-i}\), the
coefficient of \(T^i\) in \(F\). At exponent \(ip\) in \(Z_n\)
the coefficient divided by \(p^{k-i}\) reduces to \(f_i\), by
Lucas' theorem and the product \(-1\) of each block of nonzero
residues. For \(Z_{n+j}\), \(j=1,2\), the same division at
\(ip+h,\ 0\le h\le j\), gives modulo \(p\)
\[
 \binom jh (2j)_{j-h}(-1)^{k-i}\binom ki(2k+1)_{k-i}
   =\binom jh(2j)_{j-h}[T^i]C .
\]
Indeed the multiples now start at \((2k+1)p\).
For \(j<h<3j\) a binomial borrow adds a factor \(p\).
For \(3j\le h<p\) it compensates for one fewer multiple.
In row \(n+1\) the ratio at \(ip+3\) to \(ip+1\) reduces to
\(-(k-i)/(6(3k-i))\) by cancelling \(p\) in
\[
 \frac{(n-ip)(n-ip-1)}
 {(ip+2)(ip+3)(3n-ip+1)(3n-ip)} .
\]
The next ratio reduces to \(1/2\) where present. In row \(n+2\)
the corresponding ratio at \(ip+6\) to \(ip+2\) reduces to
\(-(k-i)/(360(3k-i))\), since after cancelling the same factor
of \(p\) the remaining numerator is \((-1)(-2)(-3)\) and the
denominator is \(3\cdot4\cdot5\cdot6\cdot3!\). The next ratio
is \(4/7\) modulo \(p\). This proves (31).

We will use the following observation on rotations. Suppose
\(r=\zeta+O_1\) for a primitive cube root \(\zeta\).
Then \(Y=\gamma X+O_p\), where \(\gamma=\zeta^p\). If the two
\(P_0\) values agree, \(D(T)=F(\gamma T)-F(T)\) satisfies
\(D(X)=O_p\). Its reduction is nonzero since \(F'(0)\) is a unit.
At a residue root of multiplicity \(h\) choose any unramified lift
\(x\). Expansion there gives \(\nu(X-x)\ge p/h\), since the
coefficients below degree \(h\) in the expansion are divisible
by \(p\). In particular
\[
             B(Y)-B(X)=O_{p/h}\quad(h\ge2),                       \tag{32}
\]
by \(T D'(T)/k=B(\gamma T)-B(T)\). Here \(h\le k<p/3\).
If \(C(X),C(Y)\) vanish in the residue field, the multiplicity
is exactly two. Indeed \(B=3F\) gives \(D'=0\) there, and
\(\gamma C'(\gamma X)-C'(X)\) reduces to \((\bar\gamma-1)\overline{F(X)}\ne0\),
so \(D''\) is a unit by \(2C=3F-B\).

### The first placement at the tie

Suppose \(P_0,P_1,P_2\) have zero divided differences.
Eliminating \(C(Y)\) between the last two equations gives
\(C(X)=O_2\), since the divided difference of
\((20+8w+w^2)/(2+w)\) has valuation one. The same holds at \(Y\).
Thus both \(X,Y\) reduce to nonzero roots of \(C\), with the
same nonzero \(F\)-value and \(B=3F\) in the residue field.

If \(\bar u=\bar v\), then \(\Delta T=O_p\) by \(P_0\), since
\(F'\) is a unit there. Thus \(\Delta C=O_p\), and \(P_2\)
gives \(C(X)=O_5\). But the cubic term of \(P_1\) then has
divided difference of valuation three, since \(B-F\) and
\(\Delta z^3\) are units. This includes coincident nodes.

Otherwise lift the residues of \(X,Y\) to roots \(x,y\) of \(C\).
The values \(F(x),F(y)\) agree modulo \(p\) by unramifiedness.
Use the two equations
\[
 F(X)-F(Y)=O_p,\qquad
 (20+8a+a^2)C(X)-(20+8b+b^2)C(Y)=O_6 .
\]
Their linearization at \(x,y\)
has unit determinant, since \(C'=F\) and \(F'=3kF/T\) there
and \(\bar x\ne\bar y\). Equivalently, factor the differences
from their values at \(x,y\) by \(X-x,Y-y\) and reduce that
\(2\times2\) matrix. Hence \(X-x,Y-y=O_6\).

Now \(P_1\) gives \(r^3=1-(b-a)/2+O_2\). Thus
\(r=\zeta(1-(b-a)/6+O_2)\) for a primitive cube root \(\zeta\).
By (32) and its proof we have \(X-x,Y-y=O_{p/2}\).
For \(p\ge17\) the leading contribution to the difference in
\(P_2\) is now the sixth power term with its first correction.
After removing the unit \((B-F)(X)/720\) and \(a^6\) the difference
(second minus first) is
\[
 r^6(1+4b/7)-(1+4a/7)+O_2=(-1+4/7)(b-a)+O_2,
\]
which cannot vanish.

For \(p=11,13\) there is no nonzero double root of \(D\) to start
with. For \(k\le3\), \(D/T\) modulo \(p\) has degree at most one
with nonzero constant. The only other case is \(k=4,\ p=13\).
Here \(F\) has ascending coefficients \(3,6,3,7,1\bmod13\).
For \(\gamma=3,9\) the cubics \(D/T\) are respectively
\(2T^3+11T+12,\ 8T^3+6T+9\) with discriminants \(8,7\bmod13\).

### The middle and last placements at the tie

Let \(l=1\) for the middle placement and \(l=2\) for the last.
Write
\[
 W=B(T) z^{-3l}H_l(w),\qquad V_i=(F-B)(T)g_i(w),\qquad
 A=z^3 H_1(w)/H_2(w).
\]
We have \(\Delta F=O_p\) and
\[
 \Delta W=-\rho^{3l}d_l\Delta V_l+O_p.
\]
For \(l=2\) also
\[
 W(u)\Delta A+A(v)\Delta W=-\rho^3 d_1\Delta V_1+O_p .             \tag{33}
\]
The denominators are units and the negative powers cancel.

First suppose \(B(X)\) is a unit. Reducing the equation for
\(\Delta W\) shows that \(v\) must be a unit since \(W(0)=0\).
For \(l=1\), \(P_1\) gives \(\Delta B=O_1\) by (31).
For \(l=2\), (33) gives \(\Delta A=O_3\). In both cases
\(\Delta z^3=O_1\), in the first by writing
\(B=W z^3/H_1(w)\). Hence \(r=\zeta+O_1\) for a primitive cube
root. Both \(B\)-values agree in the residue field by \(W\), so
\(D'\) vanishes there and (32) gives \(B(Y)-B(X)=O_3\).
For \(l=2\) this contradicts the row at \(-1\), which requires
\[
 B(Y)/B(X)=r^3 H_1(a)/H_1(b)+O_3
          =1-(1+1/5)(b-a)+O_2 .
\]
Indeed \(A(v)-A(u)=O_3\) gives \(r^3=1-(b-a)/5+O_2\)
since the logarithmic derivatives of \(H_1,H_2\) at zero are \(1,4/5\).

For \(l=1\), \(P_1\) now forces \(C(X),C(Y)\) to vanish modulo
the maximal ideal, since \(b-a\) has valuation one and
\(C(Y)-C(X)=O_3\). The rotation argument gives
\(C(X),C(Y)=O_{p/2}\) and \(B(Y)-B(X)=O_{p/2}\).
The row at \(-1\) then forces \(r^3=1+(b-a)+O_2\).
In \(P_1\) the difference of the cubic corrections, after removing
\(a^3(B-F)(X)/12\), equals
\((1+1/2)(b-a)+O_2\). This gives valuation four before division,
impossible since \(p/2>4\).

It remains to consider \(\lambda=\nu B(X)>0\), provisionally
allowing infinity. Since \(B=W z^{3l}/H_l(w)\),
\[
 B(Y),\ \Delta B=O_{\min(\lambda,3l)},\qquad
 \overline{F(X)}=\overline{F(Y)}\ne0
\]
where bars denote reduction. In the middle placement
the equation for \(P_1\) gives \(\nu(\Delta B)=1\) since
\(C(X)\) is a unit. Consequently \(\lambda\le1\).
In the last placement \(\lambda\le4\), for otherwise
\(\Delta V_1\) has valuation one from \(g_1'(0)=1/4\),
contradicting (33).

Put \(h=3l,\ j=h-2\). Thus \(j=1,4\) respectively and
\(0<\lambda\le j\). We have
\[
 \frac{B(Y)}{B(X)}=r^h(1+O_1),\qquad
 \Delta B=W(u)\Delta\big(z^h/H_l(w)\big)+O_h .                    \tag{34}
\]
For \(l=1\) the second formula gives \(\lambda=1\) whenever
\(\Delta z^3\) is a unit. For \(l=2\), if \(\Delta z^3\) is
a unit then \(\Delta A\) is too, and (33) first gives
\(\lambda\ge3\), then \(\lambda=4\) since now
\(\nu(\Delta V_1)=1\). Indeed \(\Delta(F-B)=O_3\) and
\(\Delta g_1(\rho z)=\rho/4+O_2\). These arguments include \(v=0\).

To compare the two \(F\)-values, lift the residues of \(X,Y\)
to roots \(x,y\) of \(B\), respectively. Then
\(F(x)-F(y)=O_p\). At the nonzero root \(x\), \(B'(x)=F(x)\)
and \(F''(x)=kF(x)/x\). Taylor expansion gives
\[
 F(X)=F(x)+\frac{k B(X)^2}{2x F(x)}+O_{3\lambda}.                  \tag{35}
\]
The same formula holds at a nonzero \(y\) with the corresponding
valuation.

* If \(\bar v=0\), then \(\lambda=j\), and \(F'(0)\) is a unit.
  Since \(2j<p\), (35) and \(\Delta F=O_p\) imply
  \(\nu Y=\nu B(Y)=2j\). But (34) would give
  \(2j=j+2jh/p\), impossible.
* If \(\bar v=\bar u\), then \(\lambda=j\) and (34) gives
  \(\nu\Delta B=j\) since \(p\nmid h\). Hence \(\nu\Delta T=j\)
  by simplicity. Also \(Y-X\) has valuation strictly greater than
  \(j\), so \([X,Y]F\) has valuation \(j\) by \(F'(X)=k B(X)/X\).
  The chain rule gives \(\nu\Delta F=2j<p\), impossible even
  at coincident nodes.
* Finally suppose \(\bar v\ne0,\ \bar v\ne\bar u\). We have
  \(\nu B(Y)=\lambda\) by (34). Comparing (35) at both nodes gives
  \[
                 r^{2h-p}=1+O_{\min(\lambda,1,p-2\lambda)}.
  \]
  If \(\bar r^3=1\), reduction already contradicts
  \(\bar r\ne1\). Otherwise \(\lambda=j\), so the error is \(O_1\).
  Since \(p\nmid 2h-p\), \(r\) is within \(O_1\) of an unramified
  root of unity \(\xi\) of order dividing \(|2h-p|\).
  Therefore \(Y=\xi^p X+O_p\) and \(y=\xi^p x+O_p\).
  Expanding \(B\) at both roots and using \(B'=F\) there shows
  that \(B(Y)/B(X)\) reduces to \(\bar r^p\). By (34) this is
  \(\bar r^h\), while \(\bar r^{2h}=\bar r^p\). Thus
  \(\bar r^p=1\), again impossible.

This excludes all nonunit cases and proves Theorem 14.

## Effective degree bounds from three consecutive degrees

Write \(U=\log N\), with natural logarithms. The three degrees use
a **single** prime product, even at the common factor 2 of the outer
degrees. The height to compare with this product is \((N+1)^2\).
First we use (28) with this radical, then improve the order
of magnitude by comparing all three rows at the same prime.
From Theorems 13 and 14 we need only the local test (28) and
the existence of a nonunit place. The Schlickewei argument and
the exclusion for small multipliers in Theorem 14 are unnecessary.

**Theorem 15 (Effective radical test).**
For any integer \(t\ge128001\) put
\[
 \eta=64000/t,\quad \mathcal H_t=2^{\,2^{3\cdot 2^{50t}}},\quad
 B=\log(3(N+2)),\quad V=\log(U/3),\quad
 Y_r=\frac{r(1-\eta)U}{1+0.2/V^2}\quad(r=1,2).
\]
For \(U\ge \mathcal H_t\) every binary cubic triple satisfies
\[
                 d>\frac{(Y_2-1)\log Y_2}{2B}.                    \tag{36}
\]
In particular \(d\ge(1-o(1))\log\log N\). There is **no** triple
of degree at most eight for
\[
                      m\ge 3^{\mathcal H_{128001}}-1.                     \tag{37}
\]
This is a computable exclusion threshold, with no assertion that
there is a last example or that the range below it is feasible to search.

Use [OpenAI's logarithmic radical bound](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Main.lean)
at revision `0a7d702b` (declaration `log_radical_bound` in the solution). The [statement and constants](../../arithmetic/sources/openai-effective-abc-challenge-0a7d702b.lean)
are at lines 12, 21–28 and 57–64. See the [arithmetic note](../../arithmetic/EFFECTIVE_ABC_POWERFUL_NUMBERS.md#from-the-checked-log-inequality-to-the-maximum)
for the import and verification scope. Here \(0<\eta<1/2\) and
\(\lceil64000/\eta\rceil=t\), giving exactly \(\mathcal H_t\) as threshold
on the **logarithm** of the sum. Apply the result to
\[
     1+N=N+1,\qquad
     N(N+2)+1=(N+1)^2 .
\]
Both sums are positive and primitive since one summand is 1.
For \(r=1,2\), respectively, the radical of the product of the
three entries is exactly \(\operatorname{rad}\prod_{i=0}^r(N+i)\).
If \(q_r\) is the largest prime divisor of that product then
\[
 r(1-\eta)U < \log\operatorname{rad}\Big(\prod_{i=0}^r(N+i)\Big)
               \le\vartheta(q_r),\qquad
 \vartheta(x)=\sum_{p\le x,\ p\ {\rm prime}}\log p .
\]
By [Dusart, Theorem 5.2, \(k=2,\ \eta_2=0.2\), pp. 4–5](../../arithmetic/sources/dusart-primes-1002.0442v1.pdf#page=4),
\(\vartheta(x)\le x(1+0.2/\log^2 x)\) for \(x\ge3594641\).
We have \(U\ge e^{100}\), \(V>98\), \(B\le U+2\), and
\(Y_r>U/3\). Applying the estimate at \(Y_r\) gives \(q_r>Y_r\).

If \(q_r>4d+1\), apply (28) at a degree divisible by \(q_r\),
initially with \(r=1\). This gives \(d>(Y_r-1)\log Y_r/(2B)\).
For \(q_r\le4d+1\) the same follows from \(d\ge(q_r-1)/4\)
and \(2\log Y_r\le2\log(2U)<B\). Already for \(r=1\) this lower
bound exceeds eight, since \(Y_1-1>U/4,\ V>98,\ B\le U+2\).
Thus Theorem 14 allows \(r=2\), proving (36). Taking \(t=128001\)
proves (37), since \(N=m+1\) and \(\log 3>1\). This also makes
the last placement of the large-prime exclusion in Theorem 14 effective.

For a completely specified moving bound take
\(t=\max\{i\in\mathbb Z:i\ge128001,\ \mathcal H_i\le U\}\) when nonempty.
Then \(t\to\infty\), \(Y_r/U\to r\), \(B/U\to1\), and
\(\log Y_r/\log U\to1\). The leading constant from (28) is
therefore \(1/2\) with two degrees and 1 with three.

### The same jump in adjacent rows

**Lemma 16 (Large prime and local ramification).**
Suppose \(q\ge173\) is a prime dividing \(j\in\{N,N+1,N+2\}\).
Put \(b_q=\log_q(3(N+2))\) and assume \(b_q\le q/12\).
At any place over \(q\) where both nodes of a triple are nonunits,
\[
  s=\min(v_q(a),v_q(b))\le\frac1{q-7}+\frac{10b_q}{q^2},
  \qquad d\ge q-7-10b_q .                                        \tag{38}
\]
Here \(v_q(q)=1\). For the first two degrees every place works.
For the last degree at least one works if \(d>8\), by the unit
calculation of Theorem 14.

Suppose \(s\) exceeds the stated upper bound. In the three rows
\(n=j+l\), the shifts \(l\) are three consecutive integers in
\([-2,2]\) including zero. For \(c_e=[w^e]Z_n\) minimize
\[
  W_l(e)=(e-1)s+v_q\binom ne-v_q(n)
                     -\sum_{u=2}^e v_q(3n-u),\qquad 1\le e\le n.  \tag{39}
\]
This is \((e-1)s+v_q(c_e/c_1)\), with \(W_l(1)=0\).
A unique minimum at 1 is impossible. A unique minimum at \(e\)
forces the divided difference of \(w^e\) to vanish on the scaled
residue nodes, as in Theorem 9.

For \(e\ge q^2/4\) the sum in (39) is at most
\((e-1)/(q-1)+b_q\) by counting multiples. Since \(v_q(n)\le b_q\)
and \(10(e-1)/q^2>2\), these weights are positive. Below this
cutoff the multiples counted have \(u=3l+kq\), with \(k\ge1\)
apart from \(k=0\) for \(l>0\). There is at most one **positive**
multiple \(i=rq<q^2/4+6\), \(i\le j+4\), with
\(T=v_q(3j-i)\ge2\). Indeed \(i\) is specified modulo \(q^2\),
and \(3j-i>0\). Its extra valuation \(T-1\) enters row \(l\)
at \(M_l=i+3l\). These same \(i,T\) work for every row in
which the extra valuation occurs.

For \(l\ne0\) set
\(k_l(e)=\lfloor(e+\max(0,-3l))/q\rfloor\). For \(e<q^2/4\),
\[
 W_l(e)\ \ge\ (e-1)s-k_l(e)-(T-1)\mathbf1_{e\ge M_l}.             \tag{40}
\]
Omit the last term if \(i\) is absent or \(3\mid i\).
For \(l<0\) just count the multiples. For \(l>0\), write
\(h=v_q(j)\). When \(e\ge3l\), the term \(u=3l\) costs \(h\).
In \(\binom{j+l}e\) the levels \(q^2,\ldots,q^h\) each return
one, since \(j+l\) has residue \(l<e<q^2\) at each such level.
At level \(q\) another one is returned if \(e\bmod q>l\).
These carry counts follow by subtracting the factorial floors.
If \(e\bmod q\le l\), then \(\lfloor(e-3l)/q\rfloor
=\lfloor e/q\rfloor-1\), saving one in the positive multiples.
For \(e<3l\) there is no cost. Finally, if \(3\mid i\), then
\(h=1\) since \(0<i<q^2\), and for \(e\ge M_l\) the residue
of \(n\) at each of \(q^2,\ldots,q^T\) is \(i/3+l\) in
\([0,e)\). These carries cancel the entire extra valuation.

For \(e\ge2\), \((e-1)s-k_l(e)>0\) since for \(k_l(e)=k\ge1\)
we have \(e-1\ge kq-7\). Hence a triple requires the extra
valuation with \(3\nmid i\). Now \(j\bmod q^2\) is either
\((i+q^2)/3\) or \((i+2q^2)/3\), so \(j\ge q^2/3\) and
\(h=1\). All \(M_l\) exist and are below \(q^2/3\).
For each \(l\ne0\) the extra valuation must occur below the cutoff,
or 1 wins alone. At \(M_l\) equality holds in (40). Indeed
\(n\bmod q^2>M_l\) and the binomial valuation is zero for
\(l<0\) and one for \(l>0\), by the units digits. Thus
\[
             W_l(M_l)=(i+3l-1)s-r-T+1\le0 .                     \tag{41}
\]
To see both the inequality and uniqueness among \(e\ge2\) of
any nonpositive minimum, note that \(k_l(M_l)=r\).
For \(e>M_l\) in the same block the bound strictly increases.
For \(k_l(e)=r+k,\ k\ge1\), we have \(e-M_l\ge kq-6\),
so \((e-M_l)s>k\). This proves the assertion. In particular
\(s\le(r+T-1)/(rq-7)\le b_q/(q-7)<1/10\).

For \(l=0\) the short weights with \(2\le e<q\) are positive,
by the factor \(j\) in the binomial. For \(q\le e<q^2/4\) use
\[
 W_0(e)\ge(e-1)s-1-\lfloor e/q\rfloor-(T-1)\mathbf1_{e\ge i}.
\]
At \(i\) the binomial is a unit by the two digits, so
\(W_0(i)=(i-1)s-r-T\). This value is negative, since by
(41) for a shift \(l=\pm1\) it is at most \(-1+3s<0\).
The equality at \(i\) uses only \(i<q^2/3\) and the direct
count through \(i\), so negativity itself places \(i\) below
the cutoff. Before \(i\), the bound for \(e\ge q\) is at least
\((q-1)s-2>-1+3s\). After \(i\) the same block comparison
as in (41) gives a strict increase over \(W_0(i)\).

For shifts \(0,1,2\), (41) is strict at \(l=1\). For
\(-1,0,1\) it is strict at \(l=-1\). Thus the scaled nodes
would annul the divided differences of two coprime powers
\(i,i\pm3\), impossible. For \(-2,-1,0\) the same argument
works unless \(W_{-1}(i-3)=0\). Then \(W_{-2}(i-6)=-3s\)
and \(W_0(i)=-1+3s\). The powers \(i-6,i\) have gcd dividing
2. The only possibility is even \(r\) and opposite nonzero
scaled residues. This exception needs more than the lowest powers.

#### Opposite residues in the last placement

Put \(z=(a-b)/2,\ w=(a+b)/2\), so \(v_q(z)=s,\ v_q(w)>s\).
Write \(D_e=[a,b]X^e\). Relative to \(z^{e-1}\), this is
\[
  \sum_{\substack{0\le k<e\\k\equiv e-1\bmod 2}}
                  \binom ek(w/z)^k .                             \tag{42}
\]
In row \(-2\) put \(M=i-6\). Apart from \(M\), the next
weight is at least \(s\) higher, by (40) and \(qs-1>7s\).
Since \(M\equiv-6\bmod q\), (42) forces \(v_q(w)\ge2s\).
For \(e=i\), the coefficients of (42) for \(k<q\) are
divisible by \(q\) since \(q\mid i\) and \(k\) is odd.
Hence this term in row zero gains at least
\(\min(1+s,qs)=1+s\) over its weight, reaching at least \(4s\).

In row zero the only candidates now are 1 and \(q\), of actual
relative valuations 0 and \((q-1)s-2\). Indeed \(r\ge2\), so
the latter weight is exact by the two digits and \(D_q/z^{q-1}\)
is a unit. Before \(i\) all other weights exceed the smaller of
the two. For \(i<e<i+q\) below the cutoff the binomial contributes
at least one, so the weight is at least \(4s\). From \(i+q\)
onward below the cutoff the weight is at least
\(-1+3s+qs-1=W_0(q)+4s\). Thus
\[
 s=\frac2{q-1}=\frac{r+T-1}{rq-4},\qquad
 T-1=r+\frac{2r-8}{q-1}.
\]
As \(2\le r<q/4+6/q\), integrality forces \(r=4,\ T=5\).

We finish this tie explicitly. In the following expansions errors
\(o(z^k)\) have valuation strictly above \(ks\). Coefficients in
the same row satisfy
\[
           c_{e+1}/c_e=(n-e)/((e+1)(3n-e-1)).
\]
In row \(-2\) divide by \(c_M z^{M-1}\). Through valuation
\(s\) only \(M,M+1\) enter. The coefficient ratio reduces to
\(4/5\), giving \(-6w/z+(4/5)z=o(z)\), or
\(w=\gamma z^2+o(z^2)\), \(\gamma=2/15\).

In rows zero and \(-1\) divide by the respective linear coefficients.
Write \(\alpha=c_q/c_1\) in row zero and \(\beta=c_{i-3}/c_1\)
in row \(-1\). Through valuation \(2s\) the equations are
\[
\begin{aligned}
 0&=1+A z^2+\alpha z^{q-1}+o(z^2),\\
 0&=1+D z^2+\beta z^{4(q-1)}(1+E z^2)+o(z^2),\\
 A&=\gamma/2+1/18,\qquad D=2\gamma/5+1/30,\qquad
 E=6\gamma^2-2\gamma+1/2 .
\end{aligned}
\]
For clarity, in either row the low powers \(1,2,3\) use
\(D_2=2w,\ D_3=z^2+3w^2\). The low ratios \(c_2/c_1,c_3/c_1\)
reduce to \(1/4,1/18\) and \(1/5,1/30\), respectively.
At \(q\) the correction in (42) vanishes through this precision.
At \(i-3\) the quadratic correction has coefficient
\(\binom{-3}2=6\), and the next two coefficient ratios relative
to \(c_{i-3}\) reduce to \(1,1/2\). Formula (42) at \(i-2\)
gives the term \(-2\gamma\). To check truncation, in row zero
between \(q\) and \(2q\) the interior binomials cost an extra one,
and the next pre-jump block starts at weight \(2qs-s-3=1+s\).
The terms from \(i\) on have already been bounded by at least
\(4s\) for the short weights. In row \(-1\) the blocks before the jump
apart from the initial one start at weight at least \((q-4)s-1=1-3s\).
After the jump the next block costs at least \(qs-1\) extra.
The tail \(e\ge q^2/4\) in (39) has weight at least
\((1/2-10/q^2)b_q>2s\) since \(b_q\ge1\).

The two equations imply that the rational unit
\(\beta/\alpha^4\) reduces to \(-1\), hence differs from
\(-1\) by valuation at least one. Substitution would give
\(D-4A-E=0\bmod q\), whereas its value is \(-167/225\).
This contradiction explains the safe lower limit on \(q\).
Finally \(s\ge1/d\) by ramification. Inverting the upper bound
on \(s\) with \(1/(1+x)\ge1-x\) proves (38).

**Theorem 17 (Logarithmic degree obstruction).**
With the notation and threshold of Theorem 15, every triple satisfies
\[
 \boxed{\displaystyle
 d>F_t(N):=\frac{2(1-64000/t)U}{1+0.2/V^2}
                      -7-\frac{10B}{V}.}                         \tag{43}
\]
In particular \(d\ge(2-o(1))\log N\). Indeed \(d>8\) by
Theorem 15. Use \(q=q_2>Y_2>U/3\), so \(q\ge173\) and
\(b_q\le B/V\le (U+2)/98<q/12\). Lemma 16 applies at a
nonunit place, proving (43). The moving choice of \(t\) in
Theorem 15 gives the limit. Even with \(t=128001\), (43)
exceeds \(U/2\), so for any integer degree cap \(D_0\ge1\)
one may exclude all \(m\ge3^{\max(\mathcal H_{128001},2D_0)}-1\).
The bound concerns the field of the ordered pair, allowing both
nodes to vary with the start.

## Short offsets without the two resultant tests

Directly from (19) and (36), under the hypotheses of Proposition 12
a triple is impossible if
\[
             (4L+3)^2\le (Y_2-1)\log Y_2/(2B).
\]
Thus every fixed \(c<1/4\) works eventually for
\(4\le L\le c\sqrt{\log\log N}\). One can replace the right
side by \(F_t(N)\) using (43). In fact both the exceptional primes
and the degree loss in (19) can be reduced.

**Proposition 18 (Offset criterion).**
Let \(N+L=Kp\), with integers \(L\ge3,\ K\ge1\) and prime
\(p>6(L+K)\). There is no restriction modulo three on \(K\).
If \(H_L,H_{L-1},H_{L-2}\) have no common root modulo \(p\)
over the algebraic closure, a triple requires
\[
                         d\le 2L(2L+1).                           \tag{44}
\]
The root hypothesis holds if
\[
                       p\nmid 9(L-1)(L-2)-2 .                    \tag{45}
\]
In particular for \(U\ge \mathcal H_t\) there is **no** triple whenever
\(2L(2L+1)\le F_t(N)\), with no resultant hypothesis. This
covers \(3\le L\le c\sqrt{\log N}\) eventually for every
\(0<c<1/\sqrt2\).

Indeed the common root of two adjacent \(H_l,H_{l-1}\), if
present, must be
\[
        -(3l-1)(3l-2)/(l-1)=-9l-2/(l-1)
\]
by (21) and the calculation of \(sH_l\) at a root of \(H_{l-1}\)
in Proposition 12. Comparing \(l=L,L-1\) gives (45) as a sufficient
test. Under the numerical exclusion in the proposition,
\(4L^2\le F_t(N)<2U\), while \(p^2>6(N+L)\) implies
\(p>9L^2\). Thus (45) is automatic. The limit follows from
(43) with the moving \(t\). Even outside this range, for each
\(L\ge3\) the possible exceptional primes have a product at most
\(9(L-1)(L-2)-2\), independently of \(K\). For instance across
**all** \(N\) there are fewer than \(3L^2/2\) candidate pairs
\((K,p)\) failing (45) for that \(L\), since \(K<p/6\) and
the sum of the distinct prime divisors is at most their product.
This replaces the exceptional count using (22) for these offsets.
It does not produce an offset at every start.

Both former exceptions can actually occur in this test. For \(L=4\)
the integer in (45) is 52. At \(p=443\)
one has \(H_4(111)=H_3(111)=0\bmod p\) since \(111=-110/3\bmod p\)
and substitution gives \(H_3(111)=0\bmod p\). For \(K=7,\ p=193\)
we have \(84^2+84+1=0\bmod p\) and \(G_7(98)=G_7(84\cdot98)=0\bmod p\),
by substitution in
\(G_7=T^6-84T^5+3150T^4-67200T^3+856800T^2-6168960T+19535040\).
Thus the first prime divides \(E_4\), the second divides \(J_7\).
For \(K=7,\ L=4\) both give (44), namely \(d\le72\).
These examples concern the tests alone.

### Two nonunits, including the cube-root collision

We prove the local exclusion without \(J_K\). Retain (24)–(26)
and their notation. The coefficient identities there require
only \(p>6(L+K)\) and \(l=L,L-1,L-2\ge1\). In particular
\(B\) in (25) has simple roots and \(C\) is nonzero at them.
For \(s>1/p\) the argument following (24) is unchanged.

For \(0<s<1/p\) the minimizing powers \(Kp-3l\) force both
valuations to equal \(s\) and the residue of \(b/a\) to be a
primitive cube root if they do not already contradict each other.
At \(w=a,b\), separate the terms \(r\le2l\) of (24) as in (25).
This gives
\[
 \frac{Z_{Kp-l}(w)}{w^{Kp-3l}}
     =H_l(w)\sum_{i=0}^{K-1}b_i(p/w^p)^i+o(w)
\]
where the error has valuation strictly above \(s\).
Indeed the coefficient errors in the unit parts cost at least one.
For \(r>2l\) the relative valuation is at least
\((i+1)(1-ps)+(p+2l-r)s>s\). The sum is a unit with
constant term one and is the same in all rows. Taking ratios to
the first row and dividing by \(a^{3i}\) for the next rows
\(i=1,2\), we get equality at \(z=1,b/a\) up to valuation
strictly above \(s\) of the normalized functions \(U_i\)
following (26), with \(a\) replacing \(\rho\). But
\(U_2-U_1^2\) has first term a unit times \(a z^7\).
The two residues have distinct seventh powers, a contradiction.

For \(s=1/p\) use \(\nu=pv_p\), so \(\nu(\rho)=1\).
When \(\Delta F_1^*\) is a unit, (27) and its proof apply
unchanged, since \(3L-3\ge6\). Otherwise \(v/u\) reduces to
a primitive cube root. The calculation of \(U_2-U_1^2\) after
(26) gives
\[
       \min_i\nu(\Delta F_i^*)\le1,\qquad
       \nu(W(u)),\nu(W(v))\ge3L-7\ge2.
\]
Let \(x,y\) be the simple roots of \(B\) lifting
\(\bar u^p,\bar v^p\) in an unramified extension. Then
\(\nu(u^p-x),\nu(v^p-y)\ge3L-7\). For both \(l=L-1,L-2\)
the valuations of \(\Delta V_l\) equal the **same** number
\(\epsilon\), zero if \(C(x),C(y)\) differ modulo \(p\)
and one otherwise. Indeed \(v-u\) is a unit, and in the second
case the constant terms agree through precision \(\nu\ge2\)
while \(g_l(\rho z)\) has linear term \(\rho z\,l/(3l+1)\).

Put \(w_0=\nu(W(u))\). In (26) both displayed terms must
have equal valuation, since \(3(L-i)+\epsilon<3L\). Thus
\[
 \nu(\Delta F_1^*)=\nu(\Delta F_2^*)+3,\qquad
 \nu(\Delta F_2^*)=1,\qquad w_0=3L-7+\epsilon .
\]
For the middle equality use the exact valuation one of
\(\Delta(U_2-U_1^2)\), since the first equality gives
\(\nu(\Delta U_1)\ge3\). Consequently
\(\nu(W(v))=w_0\) as well.

Let \(R=v/u\), and lift its residue to the cube root \(\xi\).
The first normalized function gives, with errors of \(\nu\ge2\),
\[
 R^3=1-(c_{L-1}-c_L)\rho(v-u)+O(\rho^2),\qquad
 c_l=2l/(3l-1).
\]
It follows that \(\nu(R-\xi)\ge1\), hence
\(v^p=\xi^p u^p+O(\rho^p)\) by the binomial theorem.
Also \(y-\xi^p x\) is zero modulo \(p\) by unramifiedness.
Taylor expansion at \(x,y\) now gives
\[
       \frac{B(v^p)}{B(u^p)}
           =\xi^p B'(y)/B'(x)+O(\rho^2).
\]
In fact the two displacements have valuation \(w_0\) by
simplicity, and division loses \(w_0\) from precision \(p\),
with \(w_0\ge2,\ p-w_0\ge2\).
Since \(W(v)/W(u)=1+O(\rho^2)\) and \(\bar R^3=1\),
the unramified scalar \(\xi^p B'(y)/B'(x)\) reduces to one.
It is therefore one modulo \(p\). Returning to the definition
of \(W\) would give
\[
 1+O(\rho^2)=R^{-3L}H_L(\rho v)/H_L(\rho u)
    =1+\big(c_L+L(c_{L-1}-c_L)\big)\rho(v-u)+O(\rho^2).
\]
This is impossible because the coefficient is
\(6L(L-1)/((3L-1)(3L-4))\), a unit. Thus a cube-root
collision modulo \(p\) cannot lift even when the resultant
test for \(G_K\) fails.

### Length on the unit locus

A mixed pair of residues would give a common root of the three
\(H_l\). Hence all reductions are units. Put \(e=2L+2\),
and work over \(\overline{\mathbb F}_p\) with the three \(A_i\)
of (23), of degrees \(e-2,e-1,e\). They have no common zero.
We count the common zeros of **all three** cross differences
\((A_i(x)A_j(y)-A_j(x)A_i(y))/(x-y)\), with multiplicity.
All three vanish in \(R/pR\) itself by the argument of (23).

First the two in (23) alone have finite intersection on
\(\mathbb P^1\times\mathbb P^1\), homogenized to bidegree
\((e-1,e-1)\). Over \(x=\infty\) the equations are
\(A_0(y)=A_1(y)=0\), homogenized to degree \(e-1\), so
\(y=\infty\) is impossible. At a common root \(\alpha\),
\(A_0'(\alpha)A_2(\alpha)\ne0\) by (21) and the hypothesis.
In \(t=1/x\), after removing a common unit, the equations are
\(A_j(y)-(A_j(1/t)/A_2(1/t))A_2(y)=0\). The ratios start
with \(t^2,t\), giving independent linear parts there.
Thus no curve projecting onto the first line is possible.
No finite vertical line occurs either, since at a fixed \(x\)
the undivided numerators cannot both vanish identically in
\(y\) by linear independence and absence of common zeros.

Replace \(A_2\) by \(P=A_2+\lambda C_0\), where \(C_0\) is
a linear combination of \(A_0,A_1\) of degree \(e-1\)
nonzero at every root of \(A_2\). Such a choice avoids finitely
many lines. Choose \(\lambda\) so \(P\) has simple roots and
avoids the coordinates of the finite affine common zeros of
all three cross differences. This avoids finitely many values,
since \(A_2/C_0\) has a simple pole at infinity and hence
nonzero derivative, and \(A_2,C_0\) are coprime. The ideal
of all three differences is unchanged. The two using \(P\)
still have finite intersection by the same argument at infinity.

The latter intersection has length \(2(e-1)^2\) by bidegree.
Indeed with \(h=e-1\), the two equations form a regular
sequence locally at their intersection. Twisting the Koszul
resolution by \((n,n)\) for \(n\ge2h\) gives length
\((n+1)^2-2(n-h+1)^2+(n-2h+1)^2=2h^2\), using the
monomial counts and vanishing of higher cohomology in
nonnegative bidegrees. It includes the \(e(e-1)\) ordered
distinct pairs of roots of \(P\), away from the desired affine
locus by construction. The remaining length is at most
\((e-1)(e-2)\). The finite free algebra of Proposition 12
modulo \(p\), after scalar extension, is a quotient on the
unit locus. Its dimension is \(d\), proving (44).

## Remaining question

For \(r\) nonempty independently weighted groups and any unused
coordinates, can \(r+1\) consecutive moments vanish? The finite
test in Theorem 2 depends on the start and the multiplicities.
For the binary cubic, the remaining starts form a set of density zero.
They exceed 10000, have \(m+1,m+2,m+3\) all composite and admit no
certificate from Proposition 12. Apply (28) to both \(N,N+1\)
whenever a degree bound is available. In addition to Theorem 14,
[Theorem 19](BINARY_CUBIC_TWO_LEVELS.md) excludes a prime factor
\(p\ge173\) with \(p^3>3j\) in either of those degrees. At
\(j=N+2\) such a prime forces \(d\le8\) and must divide (R),
so this case lies strictly below (37). Along a growing sequence
all prime factors of each degree are eventually at most
\((3j)^{1/3}\), while (43) requires \(d\ge(2-o(1))\log N\).
Proposition 18 excludes the stated short offsets even at primes
dividing the earlier resultants. It remains to address starts without
a qualifying offset and with all three factorizations this smooth.
The [arbitrary-depth carry argument](BINARY_CUBIC_UNIFORM_CARRIES.md)
restricts the local ties further and gives a quadratic logarithmic
lower bound on the field degree. Analytically,
[Theorem 22](BINARY_CUBIC_CONJUGATE_PAIRS.md) uses both oscillatory
terms and the Airy approximation. At sufficiently large starts it
suffices to exclude a conjugate pair with nonintegral algebraic ratio
satisfying the [remaining real equations](BINARY_CUBIC_CONJUGATE_PAIRS.md#remaining-real-equations).
The bounded exceptions theorem gives no explicit starting threshold.
Counting free scalars in an arbitrary subfamily cannot suffice, as the special lines after
Proposition 1 show. The group structure is part of the question.
All proofs here are internal. No independent review, formal verification
or priority claim is implied.
