# Which false agreement curves survive overlapping rotations?

Call a continuous agreement curve \(S\) **consistent in rank \(m\)**
if on every finite collection of unit vectors in \(\mathbb R^m\) a
single random three-coloring gives pair agreement \(S(u\cdot v)\).
Every Gaussian partition passes at every rank by applying one
Gaussian matrix to all the vectors. A circle tests rank two.
Write \(T\) for the tripod curve and \(F=T'(0)=9/(8\pi)\).
Throughout suppose \(S(r)=1/3+\sum_{j\ge1}p_jr^j\), with
\(p_j\ge0\), \(\sum p_j=2/3\).

Two different quantifiers matter.

* The [single-circle example](THREE_CELL_SINGLE_CIRCLE_LIMIT.md)
  with its original polynomial and sufficiently small positive
  perturbation fails at some finite rank.
* Fix **any** finite rank in advance. For any
  \(0<l<r_0<h<1\) there is a new curve consistent at that rank,
  with all positive-degree weights strictly positive, strictly
  below \(T\) on \((0,l]\cup[h,1)\) and strictly above it at
  \(r_0\). Even a strictly larger limiting disagreement ratio at
  one is possible. The new curve also fails at a higher rank.

The second assertion explains why the
[finite criterion](THREE_CELL_CROSS_ROTATION.md) cuts off the
first weight. These curves are not Gaussian counterexamples.

## From directions to partitions

For a continuous function \(f\) put
\[
  (A_m f)(r)=\mathbb E f(\widehat X\cdot\widehat Y),
\]
where \(X,Y\) are standard \(r\)-correlated Gaussian vectors in
\(\mathbb R^m\). If \(S\) is consistent in rank \(m\), then
\(A_m S\) is the expected stability curve of ordinary conical
partitions in that dimension. To see the measurability detail,
choose nested finite nets of mesh \(2^{-j}\). A diagonal subsequence
of the laws on their unions gives compatible laws on the countable
union by compactness of each finite probability simplex. Sample
these successively by conditional probabilities. Nearest-net
labels converge in mean square on the product of the probability
space and the uniform sphere, since \(S\) is continuous at one.
A measurable limit is label-valued almost everywhere. For any
pair of random directions with uniform marginals, independent of
the coloring, convergence of both labels gives the desired
averaged agreement by continuity. Extend the coloring radially.

Let \(P(A)\) count Gaussian interfaces once in ambient Gaussian
density and \(P_*=3/(2\sqrt{2\pi})\). Suppose
\[
                 \lim_{u\downarrow0}\frac{1-S(\cos u)}
                  {1-T(\cos u)}=\lambda<\infty .
\]
Then the random cone \(A\) just constructed satisfies
\[
             \mathbb E P(A)\le\lambda P_* .                    \tag{1}
\]
Indeed the angle \(U\) of \(X\) and \(X\cos u+Z\sin u\), for
independent standard \(Z\), has \(U/u\to|Z_{\perp X}|/|X|\)
with expectation of the limit one. The two chi moments cancel:
\(\mathbb E\chi_{m-1}=\sqrt2\,\Gamma(m/2)/\Gamma((m-1)/2)\) and
\(\mathbb E\chi_m^{-1}\) is its reciprocal. The chord bound
\(U/u\le\pi(1+|Z|/|X|)\) suffices for domination when \(m\ge2\).
Use \(1-T(\cos u)\sim 3u/(2\pi)\) and the bounded ratio of
\(1-S(\cos U)\) to \(U\). Thus the averaged disagreement divided
by \(u\) tends to \(\lambda\sqrt{2/\pi}\,P_*\).

For completeness, for each fixed partition the liminf of the
same quotient is at least \(\sqrt{2/\pi}\,P(A)\), allowing infinite
perimeter. For a cell indicator \(g\) pair
\(g(X\cos u+Z\sin u)-g(X)\) with a smooth bounded test
\(B(X,Z)\) of absolute value at most one. Rotating variables,
differentiating the test and integrating by parts in \(Z\)
gives the limit after division by \(u\) as
\(\int g(x)(x\cdot V-\operatorname{div} V)\,d\gamma\),
where \(V(x)=\mathbb E[Z B(x,Z)]\).
Take any smooth compactly supported field \(v\), \(|v|\le1\),
and use
\[
 B=\frac{\sqrt{|v|^2+a^2}}{\sqrt{1+a^2}}
       \tanh\left(\frac{v\cdot Z}{a\sqrt{|v|^2+a^2}}\right),
                  \qquad a\downarrow0 .
\]
The derivatives at each fixed \(a\) have polynomial growth.
Then \(V\to\sqrt{2/\pi}\,v\) also in Gaussian first-order
\(L^1\). Indeed \(V\) equals \(v/\sqrt{1+a^2}\) times
\(b(s)=\mathbb E[N\tanh(sN)]\) for standard scalar \(N\) and
\(s=|v|/(a\sqrt{|v|^2+a^2})\). Both \(b\) and \(s b'(s)\) are
bounded and the latter tends to zero at infinity. Use
\(|v|\,ds/d|v|\le s\) and \(Dv=0\) almost everywhere on the zero
set. Taking the supremum gives the perimeter of that cell with
the stated factor. Sum over cells, divide by two and apply Fatou
to obtain (1).

## A cross-rotation inequality

At any consistent rank \(m\ge2\),
\[
 F-p_1\le 600P_*(\lambda-1)+
            1203(6/m)^{1/4}+\frac2{m+2}.                      \tag{2}
\]
For the cone's mass vector \(a\), independent uniform directions
with dot product \(t\) give
\(\mathbb E|a-\mathbf1/3|^2=\mathbb ES(t)-1/3\le2/(3m)\).
Similarly,
\[
 \mathbb EW_1(A)=(\mathbb E\chi_m)^2\mathbb E[tS(t)]
 \le p_1+2/(m+2)
\]
by symmetry, \(\mathbb Et^2=1/m\) and
\(\mathbb Et^4=3/(m(m+2))\).

For each realization let \(b=\min(1,3\max_i|a_i-1/3|)\).
Retain \(A\) off an independent Gaussian halfspace of mass \(b\).
On it, use a second independent coordinate divided into intervals
with proportions \((1/3-(1-b)a_i)/b\), omitting the operation at
zero. These proportions are nonnegative and sum to one.
The resulting balanced partition \(D\) has
\[
 P(D)\le P(A)+2\sqrt b,\qquad
 |W_1(D)-W_1(A)|\le 2\sqrt{2b}.
\]
Indeed the cutting hyperplane costs at most \(\sqrt b\) by the
normal first moment and Cauchy–Schwarz. The two interval cuts
cost at most \(2b/\sqrt{2\pi}\), and the retained interfaces
cost \((1-b)P(A)\) by the product rule. The weight estimate uses
orthogonal projection in \(L^2\). Also
\(\mathbb E\sqrt b\le(6/m)^{1/4}\).

Use [Heilman, Problem 1.4 and Theorem 1.5](https://arxiv.org/pdf/1901.03934)
at three equal masses in the enlarged dimension. The shift is zero,
the penalty is \(1/300\), and converting the two normalizations
as in [RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer)
gives \(F-W_1(D)\le600(P(D)-P_*)\). Taking expectations gives (2).

For the original example \(S=(1-\epsilon^2)(T+\epsilon P)+\epsilon^2 B\)
with \(P=r(r-.91)(.98-r)(1-r^2)^3\) and
\(B=1/3+\tfrac32(T-1/3)^2\), we have
\[
 F-p_1=.91\cdot.98\,\epsilon(1-\epsilon^2)+F\epsilon^2,\qquad
 \lambda-1=\epsilon^2.
\]
Thus (2) fails for all sufficiently large \(m\) for each fixed
admissible \(0<\epsilon<.001\). In fact any \(m\) making the
last two terms together less than \(.5\epsilon\) suffices.
No compactness of Gaussian maximizers is needed here.

## Transporting an angular perturbation through projection

The normalized Gaussian projection formula of
[Briët, de Oliveira Filho and Vallentin, Lemma 2.1](https://theoryofcomputing.org/articles/v010a004/v010a004.pdf)
calculates \(A_d f\) for \(f(t)=t\). We need to invert a different
operation, projection onto a **uniform plane**. Here is a polynomial
formula.

For even \(m\ge2\) take a uniformly rotated orthonormal two-frame
and let \(Q\) be its two-row matrix. Write \(J_m h(t)\) for
\(\mathbb E h(\widehat{Qu}\cdot\widehat{Qv})\) when the starting
unit vectors have dot product \(t\). This is continuous by dominated
convergence. Conditioning first on the Gaussian pair or on the
frame shows \(A_m J_m h=A_2 h\). For any polynomial \(P\) set
\[
 L_d P=P+\frac{t(1-t^2)P'-(1-t^2)^2P''}{d(d-1)} .
\]
Then
\[
             J_m(L_2 L_4\cdots L_{m-2}P)=P.                     \tag{3}
\]

To prove this, let \(\mu_d\) be the distribution of the dot product
of independent uniform directions. It has density proportional
to \((1-t^2)^{(d-3)/2}\). In the correlated Gaussian density
rescale both radii by \(\sqrt{1-r^2}\) and expand the interaction
exponential. The two chi moments yield
\[
 (A_d f)(r)=(1-r^2)^{d/2}\sum_{n\ge0}
 \frac{2^n\Gamma((d+n)/2)^2}{n!\Gamma(d/2)^2}
 r^n\int t^n f(t)\,d\mu_d(t).
\]
Absolute convergence follows from the same integrable Gaussian
bound with \(|r|<1\). In particular \(A_d\) is injective on
continuous functions by polynomial density. We claim
\(A_d L_d P=A_{d+2}P\). Equating coefficients after division by
\((1-r^2)^{d/2}\) reduces to
\[
 d^2\int t^n L_dP\,d\mu_d=
 \int [(d+n)^2t^n-n(n-1)t^{n-2}]P\,d\mu_{d+2},
\]
omitting the last term below degree two. Integrate by parts
using \(d\mu_{d+2}=d(1-t^2)d\mu_d/(d-1)\).
The test operator is
\(d^2+(2d+1)t\partial_t-(1-t^2)\partial_t^2\).
Its adjoint on \(P\,d\mu_{d+2}\) is \(d^2(L_dP)\,d\mu_d\)
by differentiation. The boundary terms vanish since the extra
factor on the second derivative makes the differentiated density
vanish at both ends even at \(d=2\). Iteration proves (3).
In particular all \(L_d\) preserve divisibility by
\((1-t^2)^k\) for each \(k\).

## A false gain surviving any prescribed rank

Increase the requested rank to an even \(m\) if needed. Start
with the actual Gaussian tripod labeling \(u\mapsto T(Gu)\)
using a standard \(2\times m\) Gaussian matrix, where here \(T\)
denotes the partition. Factor \(G=BQ\) with \(Q\) uniform as
above and \(B\) an independent two-by-two matrix with density
proportional to
\[
                |\det B|^{m-2}\exp(-\|B\|_F^2/2).
\]
Indeed Gram–Schmidt on the rows gives the lower triangular factor
with independent entries \(\chi_m,N(0,1),\chi_{m-1}\) and a uniform
frame. Right multiplying the triangular factor by an independent
uniform orthogonal two-by-two matrix leaves the product law
unchanged. Relative to the square Gaussian case the triangular
density has exactly the determinant factor displayed above.

The labeling on the projected circle has three successive gaps
\(\pi-x,\pi-y,\pi-z\), with \(x+y+z=\pi\). As in
[the arc calculation](THREE_CELL_SINGLE_CIRCLE_LIMIT.md#a-perturbation-of-three-random-arcs)
its gap density is bounded below by
\[
                         C_m(\sin x\sin y\sin z)^{m-1}.          \tag{4}
\]
Indeed the two inverse ray vectors are given up to common scaling
by the adjugate of \(B\) applied to two unit rays. For the length
parameter \(1<l'<2\) in that calculation the determinant magnitude
of their pair is \((l')^2\sin x\sin y\sin z\), a fixed multiple
of \(|\det B|\). This supplies the additional \(m-2\) powers.
A uniform angular rotation and color permutation preserve the
agreement curve.

Set
\[
 P(t)=t(t-l)(h-t)(1-t^2)^{2m+2},\qquad H=L_2 L_4\cdots L_{m-2}P .
\]
Change the gap density by the signed density of the single-circle
proof with \(D(x)=2\pi H(\cos(\pi-x))\). Explicitly it is
\[
 K=(\partial_x-\partial_y)\partial_x
       \left[\frac{D(x)}{\pi-x}\psi\left(\frac{y}{\pi-x}\right)\right]
\]
for a smooth probability density supported inside \((1/3,2/3)\).
Its projections on \(x,y,z\) are \(D'',0,0\), so its total mass
vanishes. By (3), \(D\) vanishes to order at least \(4m+4\) at
both ends. Thus \(K=O(x^{4m+2})\) near zero and
\(O((\pi-x)^{4m+1})\) at the opposite vertex. On its support
\(y,z\) are comparable to \(\pi-x\), so (4) dominates a positive
constant times \(|K|\). A sufficiently small multiple
\(\epsilon K\) is admissible. Integrating the three arc overlaps
changes the conditional agreement at angle \(u\) by
\(\epsilon H(\cos u)\). Projecting back by (3) gives exactly
\(T+\epsilon P\) on the original sphere.

Finally mix with probability \(\epsilon^2\) with the sum modulo
three of two independent genuine tripod processes on that same
sphere, with independent uniform color permutations. This has
curve \(B\) as above. The
[positive weights argument](THREE_CELL_SINGLE_CIRCLE_LIMIT.md#hermite-weights-and-the-endpoint)
applies unchanged because \(P\) is polynomial and \(P(0)=P(1)=0\).
The signs outside \((l,h)\) are strict and the linear gain at
\(r_0\) dominates the quadratic mixing loss. The limiting
disagreement ratio is \(1+\epsilon^2\). Yet \(F-p_1\) has leading
term \(lh\epsilon\), so (2) excludes the result at higher rank
for small enough \(\epsilon\). Restriction to a subsphere covers
the originally requested rank. The permitted size of \(\epsilon\)
depends on the rank, which is essential to these conclusions.
