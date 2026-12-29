# The classical Buzzard–Calegari polygon at two

**Theorem BC1 (Classical polygon).**
Let \(k\ge12\) be even and
\(d=\dim S_k(\mathrm{SL}_2(\mathbb Z))\). Put \(v=v_2\), \(v(0)=+\infty\).
The lower Newton polygon of \(\det(1-XT_2)\) on this space equals that of
\[
 1+\sum_{n=1}^d X^n\prod_{i=1}^n
 2^{2i}\frac{(k-8i)!(k-8i-3)!(k-12i-2)}
                  {(k-12i)!(k-6i-1)!}.                        \tag{1}
\]
This is an internal proof of
[Buzzard–Calegari, Conjecture 1, p. 2](https://arxiv.org/pdf/math/0311364).
A separate internal review led to the correction in (14a)–(14b).
There is no assertion of simplicity, splitting or rational irreducibility
in general. [BC2–BC4](BUZZARD_SLOPES.md) give the sharp last-slope
bound, quantitative distribution, optimal order of the largest
multiplicity and the complete classical spectrum at level two.

## Idea and comparison

The successive pivots of a finite matrix have exactly the valuations
in (1). They need not occur in increasing order. In weight 148 the
second and third are 12 and 6. Both triangular factors have an entry of
valuation \(-3\) between them. The correct assertion concerns a square
block with determinant valuation 18 and all entries divisible by \(2^9\).
Its two slopes are 9.

We interpolate in the parameter \(K\) of \(k=4K+2e\), \(e=0,1\).
Reading one more binary digit refines a disc of weights. A pole of
a triangular factor at \(t\) couples indices \(i,j\) with \(i+j=t\).
On the range where this can affect the polygon, the pivot valuations
are symmetric about a common mean. The trace from level two determines
the residue **on a whole block**, even if earlier digits have already
joined several indices. At a collision we keep the entire block.
The poles then cancel and we can continue to the next digit.

[Buzzard–Calegari, Theorem 1 and §2](https://arxiv.org/pdf/math/0311364)
treat overconvergent weight zero. [M16–M18](MAEDA_DYADIC_EXPONENT.md)
give the full classical polygon in power-of-two weights with strictly
increasing slopes \(1+2v((3i)!/i!)\).
[Chiriac–Jorza, Theorem 2 and the discussion on p. 2](https://arxiv.org/pdf/1912.02909)
compare the degree-\(n\) truncation of the Hecke polynomial at predicted
vertices \(7\le n\le15\) for sufficiently large half-weight. They
separately obtain agreement for the full polygons through 4 in that
range of weights. The distinction matters since later points can change
an initial hull. A related use of the Atkin–Lehner operator and small
rank occurs in [Liu–Truong–Xiao–Zhao, §6, Lemmas 6.2 and 6.4](https://arxiv.org/pdf/2302.07697).
Their Theorem 1.3 assumes \(p\ge11\) and local genericity conditions.
Here the matrix and the residue estimates are specific to two.

## The matrix and its reflected boundary

Use indices starting at one. Write \(d_t=\lfloor(t-e)/3\rfloor\)
for integers \(t\ge1\), so \(d=d_K\). By the level-one ring of modular
forms and the cusp ideal \((\Delta)\), a triangular basis is
\(\Delta^j E_4^{K-3j-e} E_6^e\), \(1\le j\le d\). Indeed one can
reduce pairs of \(E_6\)'s using \(E_6^2=E_4^3-1728\Delta\).
The case \(d=0\) is immediate.

Let \(Z\) be an indeterminate. Define the polynomial matrix
\[
 C_{ij}(Z)=\frac{4^{i+j}}2[z^{2i-j}]
       P_e(z)(1+z)^{i+j-Z-1},\qquad
 P_0=2+z,\quad P_1=2(1+2z).                                  \tag{2}
\]
Negative coefficient indices give zero. All identities on infinite
triangular matrices below are entrywise, with finite sums.

Set
\[
 F=\Delta(q^2)/\Delta(q),\quad G=64F,\quad
 B=E_4/(1+4G),\qquad A=E_6/(B(1-8G)).
\]
By [M3, the identities after (5)](MAEDA_PERIOD_ORDERS.md),
\(B^3=\Delta/F\), and hence \(A^2=B(1+G)\).
The meromorphic level-two forms \(B,A\) are holomorphic by these
power identities. In fact \(F\) has a simple zero at infinity and a
simple pole at zero, \(\Delta\) has orders 1 and 2, and both are
nonvanishing in the upper half-plane. Thus \(B\) has order one at
zero. Under the determinant-normalized weight slash by
\(W=\left(\begin{smallmatrix}0&-1\\2&0\end{smallmatrix}\right)\)
we have
\[
 G|W=1/G,\qquad B|W=GB,\qquad A|W=-A.
\]
Use inversion of \(\Delta\) for the first two (the rational cube
root in the second is unique), and \(E_6|W=8E_6(q^2)\) for the sign
in the third. Consequently \(f_j=B^t A^e G^j\) for \(1\le j<t\)
are cusp forms of weight \(4t+2e\) on \(\Gamma_0(2)\), with
\(f_j|W=(-1)^e f_{t-j}\).

In the coordinates \(B^t A^e G^i\), the even-coefficient operator
\(U\) has entries \(C_{ij}(t)\), also for arbitrary \(j\ge1\)
as formal series. To see this, put \(u=16F(q)\), \(w=256F(q^2)\).
[Buzzard–Calegari, §2, Lemma 1](https://arxiv.org/pdf/math/0311364)
gives the two roots \(u,16F(-q)\) of sum \(3w+w^2\) and product
\(-w\). Use
\[
 w=z^2/(1+z),\qquad u=z(1+z),\qquad 16F(-q)=-z/(1+z)^2 .
\]
Then \(B(q)/B(q^2)=1/(1+z)\) by cubing, and
\(A(q)/A(q^2)=2(1+2z)/(2+z)\) by squaring and comparing constants.
In extracting \([w^i]\) of the average over the two roots,
\(dw/w=(2+z)dz/(z(1+z))\). Substitution multiplies residues by
two and the involution \(z\mapsto-z/(1+z)\) makes the two residues
equal. Since \(G(q)=4u\) and \(w=4G(q^2)\), this gives (2).

Write \(J\) for reversal on the indicated interval and \(c_t=2t-1+e\).
On \(1,\ldots,t-1\) we obtain
\[
             \operatorname{rank}(C(t)+(-1)^e 2^{c_t}J)\le d_t. \tag{3}
\]
Indeed the trace of \(f_j|W\) to level one equals
\(f_j|W+2^{-c_t}Uf_j\). The three cosets are represented by
\(1,S,ST\) with \(S\) inversion and \(T\) translation by one.
Multiplying the latter two by \(W\) gives, up to scalar, the two
matrices for \(z\mapsto(z+b)/2\), \(b=0,1\). This proves the formula
with the stated normalization.

## Triangular factors as rational functions

Write \(C=L D R\), with unit lower \(L\), unit upper \(R\).
For \(j=i+r>i\), use (27) of [M16](MAEDA_DYADIC_EXPONENT.md)
at \(K=Z\), writing its factors as \(L^o,R^o\). Then
\[
 L_{ji}=4^r L^o_{ji}\left(\frac{3j-Z}{3i-Z}\right)^e,\qquad
 R_{ij}=4^r R^o_{ij}\left(\frac{3i-2Z}{3j-2Z}\right)^e,\qquad
 R_{ij}=0\quad(j>2i).
\]
With rising factorials and step-two products as in M16,
\[
 D_i= 4^{2i}2^{i+e-1}\frac{i!}{(2i)!}
 [2i+1-2Z]_{i,2}
 \frac{(2i+1-Z)_{i-1+e}}{(3i+1-e-2Z)_{i-1+e}} .             \tag{4}
\]
For \(e=0\) the identity holds as a rational identity on every finite
rectangle by the infinitely many powers of two in M16 and triangularity.
For \(e=1\) the two coefficient extractions in (2) differ by the
factor \(2(Z-3i)/(2Z-3j)\) by the binomial formula, giving the
indicated row and column changes. All removable factors are cancelled.

We use either \(N=L\) or \(N=R^{\mathsf T}\). Its entries in column
\(i\), row \(i+r\), have only possible integral poles
\(2i+1,\ldots,2i+r\), all simple. More precisely, apart from sign
and step-two denominators which are units on the integral disc, each
entry is
\[
 \frac{2^r\, H\, M}{r!\,(2i+1-Z)_r}.                         \tag{5}
\]
For \(L\), \(H=(i-Z-r+1)_{2r}\) and \(M\) is
\((3i+1-Z)_{r-1}\) times \(3i-Z\) or \(3j-Z\) as \(e=0,1\).
For \(R^{\mathsf T}\), \(H=(i-r+1)_{2r}\) and \(M\) is
\((3i+1-2Z)_{r-1}\) times \(3j-2Z\) or \(3i-2Z\), respectively.
In particular at integral arguments the numerator including \(2^r/r!\)
has valuation at least
\[
                   2r+v((r-1)!).                              \tag{6}
\]
This follows from divisibility of consecutive products by their length
factorials and \(v((2r)!)=r+v(r!)\).

For an integer \(t>2i\), set \(j=t-i,\ r=j-i\), and
\[
 Q_i(t)=[i-r+e,i+2r+e)\cap\mathbb Z,\qquad
 E_i(t)=r+\sum_{q\in Q_i(t)}v(q)-v(r!)-v((r-1)!).              \tag{7}
\]
A residue here means the coefficient of \((Z-t)^{-1}\).
We have
\[
 \operatorname{res}_t N_{h i}=\rho_i N_{h,j}(t)\quad(h\ge j),
 \qquad \rho_i=\operatorname{res}_t N_{j i},\qquad v(\rho_i)=E_i(t).
                                                                    \tag{8}
\]
For \(i\le d_t\) the residue vanishes. In the lower factor \(M\)
contains zero there, and in the upper factor either \(r>i\) or
\(r=i,e=0\) with \(3j-2t=0\). Otherwise \(i-r+e>0\).
At \(Z=t\) in (5) the absolute values in \(H,M\) together are
exactly the integers in \(Q_i(t)\) for both factors, and removing the
vanishing denominator leaves \((r-1)!\) up to sign. For the propagation
in (8), the successive row ratios from (28) of M16 depend on the
column index \(i\) only through \(i(i-Z)\), unchanged on replacing
\(i\) by \(j\) at \(t\). For the upper
factor apply (28) to the stripped matrix \(R'\) before restoring
the row multiplier \(3h-2Z\) when \(e=0\). This avoids division by a
possible intermediate zero. For the lower factor restore the row
multiplier \(3h-Z\) when \(e=1\). Both multipliers at row \(j\), when
used, are nonzero for a nonzero residue. Past \(j\) the recurrence
denominators \((h-i)(h+i-t)\) do not vanish. The recurrence for the
stripped upper factor continues with zeros past row \(2i\) by (28).
In the exceptional case \(r=i,e=0\) the restored multiplier kills
the residue at \(j=2i\), and every later upper entry already vanishes
by support.

## What survives at a pole

For a consecutive interval \(I=[a,b]\), write
\[
 B_I=L_{II}D_I R_{II},\qquad
 P^N_{h,I}=N_{h,I}N_{II}^{-1}\quad(h>b).
\]
Here \(D_I\) is the restricted diagonal. Thus \(B_I\) is the corresponding
block after eliminating indices less than \(a\). These definitions use
rational functions before taking any special value.

If \(d_t<a\le t/2\), the entire interval \(H=[a,t-a]\) satisfies
\[
 B_H\text{ is regular at }t,\qquad
 B_H(t)=(-1)^{e+1}2^{c_t}J.                                  \tag{9}
\]
Indeed the determinant of the leading square of size \(a-1\) vanishes
to order \(a-1-d_t\) by (4). Each pivot after \(d_t\) and strictly
before \(t/2\) has a simple zero, and earlier pivots are units in
the local ring at \(t\). Add the constant reversal term of (3) on
the square through \(t-a\). It affects only \(H\times H\).
Each minor bordering the leading square by one row and column of \(H\)
now vanishes to order at least \(a-d_t\), by the rank bound and
multilinearity. Dividing by the leading determinant proves (9).

In particular, for \(d_t<i<t/2,\ j=t-i\),
\[
 v(D_i'(t))=c_t-E_i(t),\qquad
 v(\operatorname{res}_t D_j)=c_t+E_i(t).                      \tag{10}
\]
Use the bottom left entry of (9) with \(a=i\), which is
\(L_{ji}D_i\), for the first formula. Divide the determinant for
\([i,j]\) by that for \([i+1,j-1]\) for the second. An empty
determinant is one. When \(2i=t\), (9) on a singleton gives valuation
\(c_t\) if \(i>d_t\).

## Refining the weight disc

Fix an integer \(K\). For real \(s\ge1\) write \(w_s\) for the Gauss
valuation in \(Z-K\) with \(w_s(Z-K)=s\). On polynomials this takes
the minimum of \(v(a_j)+js\) over coefficients \(a_j\), and extends
by subtraction to quotients. Multiplicativity follows by taking the
least minimizing index in each factor. Use the minimum entry valuation
on matrices. Put \(v_s(x)=\min(v(x),s)\). In particular
\(w_s(Z-h)=v_s(K-h)\). We will use the following elementary facts.

* A rational function with only linear denominator factors and no pole
  in \(v(Z-K)>p\) has nondecreasing \(w_s\) for \(s\ge p\). Its value
  at any point in that disc has valuation at least \(w_p\).
  Each remaining denominator factor has constant valuation there.
* A quotient of products of linear factors with no zeros or poles in
  the open disc has constant valuation, also on evaluation there.
  These observations apply after subtracting the principal parts at
  the poles in the disc. At \(w_p\) a term \(b/(Z-t)\) for such a
  pole has valuation \(v(b)-p\).

By (4) the pivot valuations \(\lambda_i=w_s(D_i)\) are
\[
 4i-1+e-\left\lfloor\frac{i-1+e}{2}\right\rfloor
 +\sum_{h=2i+1}^{3i+e-1}v_s(K-h)
 -\sum_{h=\lfloor(3i-e)/2\rfloor+1}^{2i-1}v_s(K-h).           \tag{11}
\]
We group consecutive indices by the straight segments of the lower
hull of the partial sums starting at \((0,0)\), joining collinear
segments. Thus the mean \(\mu_I\) on each block \(I\) increases
strictly from block to block, and every initial part of a block has
mean at least \(\mu_I\). These two conditions characterize the grouping.
For fixed \(s\) the sequence grows linearly to infinity since the
sums on the two intervals in (11) count multiples at finitely many
levels, with bounded rounding errors and the longer interval positive.
Equivalently we can construct the grouping locally as below.

We prove simultaneously
\[
 w_s(B_I)\ge\mu_I,\qquad w_s(P^N_{h,I})>0
 \quad(N=L,R^{\mathsf T},\ h>\max I).                          \tag{12}
\]
The determinant of \(B_I\) has valuation \(|I|\mu_I\) automatically.
At \(s=1\) consecutive differences in (11) are at least \(3-2=1\).
Indeed the negative terms in a difference have arguments \(K-h\)
at \(h=2i,2i+1,2i+2\) with multiplicities \(1,2,1\).
In (5) at least \(r\) factors of \(H\) and
\(\lfloor(r-1)/2\rfloor\) factors of \(M\) contribute at least one.
The rising denominator contributes at most \(\lceil r/2\rceil\).
Together with \(r-v(r!)\) this gives strict positivity. This proves
(12) for the initial singletons.

### The geometry of one step

Suppose \(p\ge1\) is an integer and \(p\le s\le p+1\). Call an
integer \(t\) close if \(t\equiv K\bmod 2^{p+1}\) and write
\(m=2^{p+1}\). For each close \(t\ge3\) take the largest symmetric
interval \([a,t-a]\), \(1\le a<t/2\), for which \(Q_a(t)\) contains
no multiple of \(m\). Ignore it if none exists. Call this the
interval at \(t\). Its span \(r=t-2a\) satisfies \(3r<m\) and
\(a>d_t\), since \(Q_a(t)\) has length \(3r\) and contains positive
integers. The sets \(Q_i(t)=[3i+e-t,2t-3i+e)\cap\mathbb Z\)
are nested as \(i\) approaches the middle. These intervals of indices
are disjoint for different close \(t\).

Here are the details governing the motion of the hull. The difference
\(\lambda_{h+1}-\lambda_h\) is the sum of the following terms.
\[
\begin{array}{ll}
 \text{constant}&4-\lfloor(h+e)/2\rfloor+\lfloor(h-1+e)/2\rfloor,\\
 +v_s(K-u)&3h+e\le u<3h+3+e,\\
 +v_s(K-u)&\lfloor(3h-e)/2\rfloor<u\le\lfloor(3h+3-e)/2\rfloor,\\
 -v_s(K-u)&u=2h,2h+1,2h+1,2h+2 .
\end{array}                                                     \tag{13}
\]
The same lists describe the zeros and poles of \(D_{h+1}/D_h\)
in the integral disc, after cancellation. For the two positive lists
use respectively \(q=u-t\) and \(q=2t-2u\). They give
\[
 [3h+e-t,3h+3+e-t),\qquad
 [2t-3h-3+e,2t-3h+e)\ \text{(even integers only)}.
\]
The constant is two plus the length of the second list of integers.
Inside the interval at \(t\) the positive contributions with the
constant therefore equal two plus the sum of \(v(q)\) on **both**
three-term ranges, including the odd terms of value zero. Indeed
all \(v(q)\le p\), and the even list contributes \(v(q)-1\)
before restoring its length. The negative contributions are symmetric
under \(h\mapsto t-1-h\), since all nonzero offsets have absolute
value at most \(r<m\). Hence the gaps are reflected. Summing from
\(i\) to \(j-1\), \(j=t-i>i\), gives
\[
 \lambda_j-\lambda_i=2(E_i(t)-s),\qquad
 \lambda_i=M_t(s)+s-E_i(t),\qquad
 \lambda_j=M_t(s)-s+E_i(t).                                   \tag{14}
\]
Here \(M_t(s)\) is the common midpoint, also the middle pivot
valuation when \(t\) is even. For the sum, each positive range
runs through \(Q_i(t)\) once, and the negative list gives
\(2s+2v((j-i)!)+2v((j-i-1)!)\).

We keep the following information about each nonsingleton made during
a step from \(p_0\) to \(p_0+1\). It has endpoints adding to a close
\(t_0\) for that step and lies in the interval at \(t_0\). In
particular its span is less than \(2^{p_0+1}/3\), and all positive
arguments \(K-u\) of its internal gaps in (13) have valuation at most
\(p_0\). This is vacuous initially.

At the beginning of the present step no old block can cross a boundary
of the interval at \(t\). Indeed, extending that interval by one index
on each side would introduce a multiple of \(m\) in one of the two
new three-term ranges. At the corresponding gap on one side this gives
a positive term of valuation at least \(p+1\) before truncation, and
at the reflected gap one of valuation at least \(p\), by the even
list. Neither gap can be internal to an old block. If the extension
goes past index one, the same computation with \(i=0\) uses the
multiple zero, and only the right boundary is needed. Also, if a
close \(t\) lies between twice the endpoints of an old nonsingleton,
it must equal its original \(t_0\). Both are congruent to \(K\)
modulo \(2^{p_0+1}\) and their difference is bounded by the old span.
The block then lies in the current interval by nesting of the
divisibility conditions.

Inside an interval the grouping at depth \(p\) is symmetric. Indeed the
boundary cuts are present, and reversing the sequence and subtracting
each term from \(2M_t\) preserves the two hull conditions. For the
initial-part condition use that a final part has mean at most the
whole mean. Equation (14) and uniqueness now give the symmetry.

First construct a proposed partition at each depth of this step,
allowing mergers only inside the indicated intervals. Relative to
\(M_t\), all left blocks move up at speed one and all right blocks
down at speed one. When the innermost reflected pair reaches the
middle mean, merge the pair with the central block if present.
The initial-sum inequalities hold at a merger by concatenation.
Subsequently each proper initial sum in the centered block, measured
relative to its mean, increases since it contains more left than
right indices. The other blocks in the interval translate rigidly.
So do the old blocks outside all intervals. In fact no positive term
of an old internal gap varies, and a varying negative term would
force the old center to be close by the span argument above. Thus
the proposed blocks satisfy the initial-sum inequalities, and their
means are strictly ordered within each interval.

**Exterior gaps.** It remains to compare means across the cuts outside
the interiors of these intervals. A positive gap between endpoint
pivots alone is insufficient. In weight 148 the block with pivots
\(12,6\) has mean 9, above its last pivot and below its first.

For a proposed block \(I=[a,b]\) put \(r=b-a\) and \(t_0=a+b\).
Its two endpoint differences are equal. Write
\[
  \eta_I=\lambda_a-\mu_I=\mu_I-\lambda_b
  =v_s(K-t_0)-E_a(t_0)\quad (r>0),\qquad \eta_{\{a\}}=0.       \tag{14a}
\]
Indeed (14) gives this at formation and as long as \(t_0\) stays
close. In any later step in which \(t_0\) is no longer close,
\(v_s(K-t_0)\) is constant and the block translates rigidly until
absorbed. This proves (14a) inductively without assuming order across
the cuts. In particular \(\eta_I\ge0\) by the initial-sum condition.
For \(r>0\), (7) and divisibility of a consecutive product give
\[
 E_a(t_0)\ge r+v((3r)!)-v(r!)-v((r-1)!)\ge 2r+v(r).
\]
Here \((3r)!\) is divisible by \((2r)!\,r!\).
At a cut \(h\) between proposed blocks \(I,J\) in this order we need
\[
 \mu_J-\mu_I=\lambda_{h+1}-\lambda_h-\eta_I-\eta_J>0.          \tag{14b}
\]

First suppose \(t\in[2h,2h+2]\) is close and has no interval.
An old block cannot contain the cut by the old center argument.
A new block containing it would have a close center within its span
of \(t\), hence center \(t\) itself, also impossible.
Neither endpoint can belong to a proposed nonsingleton of span \(R\)
with parameter \(t_0\). Otherwise \(0<|t-t_0|\le R+2\), and
\[
 v_s(K-t_0)\le v(t-t_0)\le (R+2)/2<2R,
\]
contradicting (14a). The first inequality uses \(v(K-t)\ge p+1\ge s\),
and \(v(n)\le |n|/2\) for nonzero integers. Thus both differences
are zero. For odd \(t\) the innermost three-term range has a multiple
of \(m\). The two positive lists of (13) contribute at least \(s+p\)
against \(2s\) in the negative list. For even \(t\ge4\) the innermost
six-term range has such a multiple, so both central gaps have a
positive contribution at least \(p\) against \(s+1\). For \(t=2\)
only \(h=1\) occurs, and the second positive list includes \(u=2\).
The constants are at least three, proving (14b).

Next consider a boundary of an interval at \(t\) which has merged
in its entirety, with span \(r\). Its difference is at most
\(p+1-2r\) by (14a). At either boundary the negative contribution
in (13) has magnitude
\[
 v(r)+2v(r+1)+v(r+2)\le r+1
\]
since \(r+2<m\) and only the even arguments contribute. The boundary
multiple gives a positive term at least \(p\). Hence the pivot gap
is at least \(p+2-r\). A nonsingleton neighbor of span \(R\) has
parameter \(t_0\) with \(|t-t_0|=r+2+R\), so its difference is at most
\[
 v(t-t_0)-2R\le (r+2+R)/2-2R\le r .
\]
This bound also holds for a singleton. The difference of means is
therefore at least \((p+2-r)-(p+1-2r)-r=1\), even if both neighbors
have undergone mergers.

At all other exterior cuts the pivot gap is nondecreasing by (13).
Both endpoint differences remain constant from the start of the step
until an adjacent interval has merged in its entirety. Indeed an
outermost block of an interval is absorbed only at its last merger.
So strict order at depth \(p\) persists until the preceding bound
applies. To see the exhaustion of cases, a varying negative term
requires a close \(t\in[2h,2h+2]\). An interval at this \(t\) would
contain the cut in its interior. Also a centered block whose endpoint
difference is changing can touch an exterior cut only if it fills its
interval. These are precisely the two cases already estimated.
This proves (14b) in every case. The proposed partition is
the hull partition and has the retained information for the next step.

### Continuing the diagonal blocks

On an old block \(I=[a,b]\) strictly to one side of all close centers
(\(t\notin[2a,2b]\) for all close \(t\)), \(B_I/D_a\) is regular
on the open disc of depth \(p\). Indeed \(L_{II},R_{II}\) have no
such poles by (5), and the \(D_i/D_a\) have no zeros or poles there
by (13) and the information on old gaps. The same holds for any
singleton with the quotient interpreted as 1. Its determinant
therefore has constant valuation. The Gauss observations show that
the first inequality of (12) persists while the block stays separate,
since \(\mu_I-\lambda_a\) is constant.

For a centered nonsingleton \(I=[a,t-a]\) in the interval at \(t\),
use instead
\[
                         (Z-t)B_I/D_a .                        \tag{15}
\]
The only possible pole in the disc is \(t\), by (5), (13) and
the definition of the interval. At \(t\), (9) and the simple zero
of \(D_a\) show regularity. Its determinant has constant valuation
by reflection, or by (9) and (13). By (14),
\(M_t-\lambda_a+s=E_a(t)\) is constant. Thus a bound at any depth
of the step persists at all larger depths in that step. This applies
also to a newly formed central block as soon as the bound has been
proved at the moment of merging.

### Continuing the off-diagonal factors

We give details because a pole outside the interval where the hull
moves could otherwise destroy strictness. Start with a block \(I=[a,b]\)
at depth \(p\), and consider \(P^N_{h,I}\). In the open disc any
pole must be at a close integer \(t\) by (5). If \(t\le2a\) there is
none, and if \(2a<t\le2b\) for a nonsingleton, then \(t=a+b\).
In this case (8) cancels the poles inside the block. Indeed for
\(i<t/2\) in \(I\) subtract \(\rho_i/(Z-t)\) times column \(t-i\)
from column \(i\) on all rows, with the latter reflected columns
regular at \(t\). This leaves \(P^N\) unchanged, and the changed
diagonal block remains unit lower triangular and is regular at \(t\).
This reasoning also applies immediately after a merger.

For \(t>2b\), the inverse \(N_{II}^{-1}\) is regular at \(t\), so
only simple poles occur. We first bound the ones for which \(I\)
lies outside the interval at \(t\). In the residue sum from (8) take
a nonzero term with \(i\in I,\ j=t-i\le h,\ r=j-i\). Then \(Q_i(t)\)
contains a multiple of \(m\), and
\[
 E_i(t)\ge 2r+v(r)+p+1-\lfloor\log_2(3r)\rfloor.               \tag{16}
\]
Indeed the valuation sum over \(3r\) consecutive integers is at least
\(v((3r)!)\), with at least \(p+1-\lfloor\log_2(3r)\rfloor\)
additional levels if this difference is positive. Use
\(v((3r)!)\ge v((2r)!)+v(r!)\) in (7).

Write \(\sigma\) for the binary digit sum. Both \(N_{h,j}(t)\) and
row \(i\) of \(N_{II}^{-1}(t)\) have valuation at least
\(1-\sigma(r)\). For the inverse expand in increasing chains from
an index \(l\le i\) to \(i\), of total length \(u=i-l\).
A jump \(x\to y\) uses denominator offsets \(t-z\) with
\(2x<z\le x+y\) in (5). These sets are disjoint along the chain
and lie in \([r+1,r+2u]\). Their valuation sum is at most
\(2u+\sigma(r)-\sigma(r+2u)\) by the factorial formula.
The numerators pay at least \(2u\) by (6). The same argument for
the single jump from \(j\) to \(h\) uses absolute offsets on the
other side of \(t\). Thus every such residue has valuation **greater**
than \(p+1\), since
\[
 2r+v(r)+2-2\sigma(r)>\lfloor\log_2(3r)\rfloor .
\]
For \(r=1,2,3\) check directly. For \(r\ge4\) use
\(2\sigma(r)\le r+1\) (the least integer with \(l\) ones is
\(2^l-1\)) and \(3r<2^{r+1}\).

It remains to consider a left block inside the interval at \(t\).
Its reflection \(I'=[t-b,t-a]\) is a block at depth \(p\). Put
\(\overline E=|I|^{-1}\sum_{i\in I} E_i(t)\). We claim
\[
                     v(\operatorname{res}_t P^N_{h,I})
                            \ \ge\ \overline E.                \tag{17}
\]
In this case \(B_I/(Z-t)\) is regular at \(t\) with invertible value
\(V\). In fact \(B_I/D_a\) is regular throughout the open disc with
determinant of constant valuation, as in the diagonal argument.
Evaluating the bound at depth \(p\), then using (10) and (14), gives
\[
 v(V)\ge\mu_I(p)-\lambda_a(p)+c_t-E_a(t)=c_t-\overline E,\qquad
 v(\det V)=|I|(c_t-\overline E).
\]
Cofactors give \(v(V^{-1})\ge\overline E-c_t\). In the eliminated
matrix \(B_{[a,t-a]}\), the rows \(I'\) and columns \(I\) equal
\(P^L_{I',I}B_I\), where a row set denotes stacking the rows.
Equation (9) therefore gives
\[
  \operatorname{res}_t P^L_{I',I}=(-1)^{e+1}2^{c_t}J V^{-1}.
\]
Transposing gives the same formula with \(V^{-\mathsf T}\) for
\(R^{\mathsf T}\). This proves (17) on the reflected block.

Earlier rows have zero residue. On later rows, put \(T_{j i}=\rho_i\mathbf1_{j=t-i}\)
for \(j\in I', i\in I\). By (8) the residue on \(I'\) is
\(N_{I'I'}(t)T N_{II}^{-1}(t)\), and on row \(h>\max I'\)
it is \(N_{h,I'}(t)T N_{II}^{-1}(t)\). Thus the latter is
\(P^N_{h,I'}(t)\) times the former. We verify strict positivity of
the valuation of this multiplier even for
arbitrarily distant rows. Write \(b'=t-a\), \(r_*=2b'-t<m/3\).
If \(h+b'<t+m\), all possible poles for this right block are outside
the open disc by (5), so (12) at \(p\) suffices. Otherwise for any
\(j\in I'\), put \(r=2j-t,\ u=h-j\). Then
\(u\ge m-r_*>2r_*\). The denominator offsets for \(N_{h,j}(t)\)
are \(r+1,\ldots,r+u\), with valuation sum at most
\(v((u-1)!)+\lfloor\log_2(r+u)\rfloor\) by counting multiples.
Thus its valuation is at least \(2u-\lfloor\log_2(r+u)\rfloor\).
For row \(j\) of the inverse on \(I'\), a chain of length \(w\)
ending at \(j\) uses disjoint offsets in \([r-2w+1,r]\), all
positive. Their valuation sum is at most \(v(r!)<r\).
Since \(u>2r\) and \(\lfloor\log_2(r+u)\rfloor\le u\),
this more than suffices for integrality. This proves (17).

The left block has \(\mu_I=M_t+s-\overline E\) until absorbed.
Thus \(\overline E>p\), and the polar term in (17) has positive
valuation until the merger and nonnegative valuation there. All
other possible polar terms have strictly positive valuation throughout
the step by (16) and the chain bound. On subtracting these finitely
many polar terms for a fixed entry, the regular remainder has positive
valuation at depth \(p\) by (12), and keeps it throughout. This
proves exactly the off-diagonal bounds needed up to the merger.

### The instant of merging

At that instant each participating block has the common mean \(M_t\).
In each lower triangular matrix \(N\) split off the diagonal blocks
\(N_{II}\) on the right. The remaining matrix is unit block lower
triangular with entries \(P^N\) below the blocks. On the union being
merged it is integral, with integral inverse. Thus the new \(B\)
is the direct sum of the old \(B_I\)'s multiplied on each side by
integral matrices. It has valuation at least \(M_t\) and its determinant
has exactly the required valuation. For rows past the union, the new
\(P^N\) is the concatenation of the old rows multiplied by the inverse
of this unit block triangular matrix on the union. Those old rows
are strictly positive in valuation. Indeed the only possible equality
in (17) beyond \(I'\) would require a unit in \(P^N_{h,I'}(t)\),
and both bounds in the preceding tail argument were strict.

The new block continues by (15). For its new exterior rows the
central pole cancels by (8), and it is outside every other close
interval. The estimate (16) therefore applies to all remaining
poles. Subtract their principal parts now starting at the merger depth,
where strictness was just proved. This gives strictness until the next
merger. These arguments are local to each finite interval, with only
finitely many mergers there per step. They prove (12) by induction
on the digits, including ties at the end of a step.

## Returning to the classical space

The cut after \(d=d_K\) is never lost. Every merger has endpoints
\(a,b\) adding to some \(t\equiv K\bmod m\), with
\(Q_a(t)=[3a+e-t,3b+e-t)\) free of multiples of \(m\).
If \(a\le d<b\) this interval contains \(K-t\), a contradiction.
On the first \(d\) indices the grouping stabilizes as the valuations
in (11) stabilize. Indeed all its offsets are strictly below \(K\).
The leading triangular squares are regular at \(K\) since
\(i+j\le2d<K\).
In the upper rectangle through column \(2d\) a possible pole at \(K\)
is removable by (8), since \(i\le d_K\). Thus (12) specializes to
the classical parameter, with strictness for the outside factors.
For a rational function regular at \(K\) the Gauss valuation eventually
equals the valuation at \(K\) if nonzero there, and tends to infinity
otherwise.

The final \(\lambda_i\) is the valuation of the \(i\)-th factor in
(1). In detail, write \(Y=2K+e\). Taking the even factors of the
factorials in (1), the valuation is
\[
 3i+v\left(
 \frac{(Y-4i)!(Y-4i-2)!(Y-6i-1)}
 {(Y-6i)!(Y-3i-1)!}\right).
\]
Cancel the common factors \(Y-4i,Y-4i-1\) in the two products
and take the even factors again. The numerator offsets left are
\(4i+2,\ldots,6i-1\) and \(6i+1\), the denominator offsets are
\(3i+1,\ldots,4i-1\), with empty ranges allowed. This gives
(11) at infinity.

Use the scaled classical basis
\(64^j\Delta^j E_4^{K-3j-e} E_6^e\). In the \(B^K A^e\) coordinates
its columns are
\[
                      G^j(1+4G)^{K-3j-e}(1-8G)^e.
\]
Write \(V\) for the matrix of coefficients through degree \(2d\),
\(V_0\) for its top square. Thus \(V\) is the identity with zero
padding modulo two. Since \(G\) has order one and (2) vanishes for
\(j>2i\), the matrix recovered from the first \(d\) output coefficients
of \(U\) is \(V_0^{-1} C_{[1,d],[1,2d]}(K)V\).
The correction to \(T_2\) comes from \(2^{k-1}f(q^2)\).
In the unscaled basis the first \(d\) Fourier rows are integral unit
triangular, so after scaling the correction has valuation at least
\(k-1+6-6d\ge6d+5\).
Every pivot valuation is smaller. Indeed the positive sum in (11)
counts at most \(i\) consecutive positive integers below \(K\), hence
is at most \(v((i-1)!)+\lfloor\log_2 K\rfloor\) by counting multiples.
Use \(K\le3d+3\) and \(\lfloor\log_2 K\rfloor\le d+2\).

Splitting off diagonal blocks as at a merger gives the classical
matrix in the form
\[
             \mathcal L\,\operatorname{diag}(B_I)\,\mathcal R,
             \qquad \mathcal L,\mathcal R\equiv 1\bmod 2 .
\]
Indeed the two exterior factors before the correction are the block
unit triangular factors of (12) composed with \(V_0^{-1},V\),
respectively, retaining the rectangular upper factor. The correction
can be absorbed on the right, since \(2^{-\mu_I}B_I\) is integral
with unit determinant by (12) and the determinant identity. Here
\(\mu_I\) is integral, since all entries have integral valuation
and a nonintegral mean would force strictly larger determinant valuation.

Conjugate to put the block diagonal on the right. Every column in
block \(I\) is divisible by \(2^{\mu_I}\). After dividing out these
powers the reduction is block diagonal with invertible blocks.
Consequently every principal minor of size \(n\) has valuation at
least the sum of the first \(n\) grouped slopes. At each block end
the leading minor attains that valuation, and all other principal
minors of that size have strictly larger valuation. Summing principal
minors proves (1), with no requirement of equality of coefficient
valuations inside a segment. \(\square\)

In particular this includes \(2^a+4,\ 2^a+8\) and every fixed
positive multiple of \(2^a\) in the stated weight range. Even
the first of these families need not have distinct slopes. At
weight 36 the increments are \(3,9,9\). The binary induction proves
integrality of all the grouped slopes as well.

## A merger of previously joined blocks

For \(e=0,\ K=2^{19}+29\), take \(t=29\). At depth 18 the
indices 10 through 19 lie in its interval. The five \(E_i(t)\),
starting at 10, are \(18,20,13,10,2\). Thus the first two left
pivots have offsets \(0,-2\) from the midpoint and are already
joined. The next three offsets \(5,8,16\) and their negatives form
the middle block. At depth 19 the first two offsets become \(1,-1\).
The two outside pairs meet the six middle indices to make a block
of size ten and slope 57. Controlling the two residues separately
would require the smaller threshold 18. The inverse of the two by
two block in (17) gives the needed threshold 19.

## Review, replay and limits

On 2026-12-29 a separate internal AI reviewer reconstructed BC1 from
commit `d36158da29e8dd94855acda30a8c3d2adc1f04e6`, the repository and
the cited sources, without the author's conversation. The review
covered the level-two identities of M3, the factorization in M16,
the primary references above, (8) at the support boundary, (9),
the block induction, the strict estimates after (17) and the
specialization through column \(2d\).

The reviewer identified a reversed inequality in the exterior cuts
argument. The first pivot of a block is at least its mean and the
last is at most its mean. Thus a positive gap from the last pivot
to the next first pivot need not give ordered means. The correction
(14a)–(14b) subtracts **both** endpoint differences. The reviewer
rechecked the corrected argument, including the case of simultaneous
mergers. This repairs the induction for (12) without changing the
theorem statement.

A further internal reconstruction on 2026-12-29 used the revised proof
at `7554d9faa`, M3, M16 and the primary parameter identities.
It checked the two normalizations in (2)–(4), the support exception
in (8), the orders of the bordered minors in (9), the initial depth,
reflection and preservation of the cuts. In particular (14b) uses
the old internal gaps only before an adjacent interval fills. After
that the estimate subtracts the two losses even for simultaneous
mergers. For (17) the inverse of the leading coefficient \(V\)
controls the reflected residue. Multiplying by the normalized right
block controls the later rows. At specialization it suffices to pass
to the limit entrywise on the fixed rectangle, including its
removable boundary poles. The scaled correction is strictly above
every block mean. No further gap was found in this reconstruction.
All three controls below were rerun successfully in the same WSL
environment. This remains an internal audit.

Run from the repository root with CPython 3.12.3, python-flint 0.9.0
and PARI/GP 2.15.4.

~~~sh
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_buzzard_calegari.py
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/audit_buzzard_calegari.py
gp -q -f -s 512M < research/arithmetic/audit_buzzard_calegari.gp
~~~

The [checker](check_buzzard_calegari.py) uses the [Fourier series
routines](check_maeda_projectors.py) for \(\Delta,E_4\), and the
divisor sum for \(E_6\). The internal run passed the following tests.

* All even weights from 12 through 256 and weights 260, 264, 384,
  386, 512, 516, 520, 576, including the empty space at 14.
  In positive dimension it compares the rectangular action with
  even Fourier coefficients, then the actual characteristic polygon
  with (11) and the factorial increments. It checks \(T_2\Delta=-24\Delta\)
  in weight 12 and detects a damaged vertex in weight 148.
* The trace rank (3) for \(3\le t\le32\) and both \(e\).
* Exact rational factorizations through 21 rows and 42 columns at
  \(K=2^p+t\), \(p=8,12,16,19,20\), \(t=13,17,29,30\), both \(e\).
  These check the entry and determinant bounds on the grouped blocks
  and strictness on the remaining rows of both triangular factors.
  They concern the specified prefix only.

The [polynomial check](audit_buzzard_calegari.py) starts at (2) over
\(\mathbb Q[x]\) with \(Z=t+x\). It uses fraction-free elimination
on the matrix and its transpose, without (4) or (5). Write
\(\Delta_b\) for the leading determinant of order \(b\).
For \(I=[a,b]\), bordering the leading square of size \(a-1\) and
dividing by \(\Delta_{a-1}\) gives the entries of \(B_I\).
Replacing a column in the leading square of size \(b\) by the
restriction of column \(h>b\), then dividing by \(\Delta_b\),
gives an entry of the Cramer solution. Its last \(|I|\) coordinates
are \(R_{II}^{-1}R_{I,h}\) by upper triangularity, hence the transpose
of \(P^{R^{\mathsf T}}_{h,I}\). On the transposed input they give
\(P^L_{h,I}\) in the same way.

The check uses both orientations for \((t,e)=(3,1),(5,0),(6,0),
(6,1),(17,0),(29,0),(29,1)\), with the exact rectangles and depths
listed in the script. It tests (8), (9), (12) and the endpoint
identities and bounds for the indicated finite prefixes. At \(t=29\),
\(e=0\), it finds the three blocks above at depths \(18,37/2\)
and their union at depths \(19,20\). The Gauss discs centered at
\(29\) and \(2^{19}+29\) agree through depth 19. Depth 20 here uses
center 29 only. For \(I=[10,11]\), \(I'=[18,19]\) it checks the
matrix identity in (17), detects an omitted transpose and finds
minimum residue valuation 19 on \(I'\), compared with 18 for the
individual entry at \((19,10)\). The residues on rows 20 through 42
have valuation strictly greater than 19.

The [PARI check](audit_buzzard_calegari.gp) compares the characteristic
polynomial of PARI's Hecke matrix with the reciprocal of (1) via
\(\texttt{newtonpoly}\) for the same 131 weights. In each positive
dimension it expands PARI's cusp basis in the \(B^K A^e G^j\)
coordinates by solving a series system, and checks both the rectangle
(2) and the Hecke correction. Replacing \(2^{k-1}\) by \(2^{k-2}\)
in the correction makes the check fail at weight 24.

The author and the separate AI reviewer each ran all three checks
in the same WSL environment. All returned exit status zero. The
catalogue pins the current proof and scripts. These are finite
controls. The unrestricted statement depends on the written induction.
No external human review or formal verification has been recorded.
