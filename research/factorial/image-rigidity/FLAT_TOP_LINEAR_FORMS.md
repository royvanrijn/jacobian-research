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
  along escaping sequences as the order grows. Three consecutive zeros
  cannot stay in a compact set of coefficients as the order grows.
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

## Remaining question

For \(r\) nonempty independently weighted groups and any unused
coordinates, can \(r+1\) consecutive moments vanish? The finite
test in Theorem 2 depends on the start and the multiplicities.
Theorem 5 leaves escaping binary triples for \(D\ge3\) as a specific
obstruction to extending the compact argument. Counting free scalars
in an arbitrary subfamily cannot suffice, as the special lines after
Proposition 1 show. The group structure is part of the question.
All proofs here are internal. No independent review, formal verification
or priority claim is implied.
