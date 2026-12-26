# A prime conductor test for the axial roots in partial degrees (16,24)

**Theorem PlanarAxialClusterExclusion.**
For a hypothetical noninvertible characteristic-zero planar Keller
pair of partial degrees \(16,24\), the squarefree factor \(A\)
in \(h=A^{28}\) cannot have \(12,24\) or \(28\) roots.
In particular its degree \(r=2s\) is at least fourteen and the
geometric degree \(21r\) is at least \(294\).

**Corollary PlanarPartialTwentyFourCutoffElevenSeventySix.**
A planar Keller pair over a characteristic-zero field with both
partial degrees at most \(24\) in one variable is invertible
if the leading coefficient of every component of partial degree
\(24\) has degree strictly below \(1176\) in the other variable.
The same numerical criterion for differential orders implies
generation by a first Weyl algebra pair with nonzero scalar
commutator.

The axial cover has ramification index \(7s-1\) at infinity.
When this index is prime, reducing at that very prime forces
collisions. The logarithmic differential determines the sizes
and distances of the resulting groups of roots. In particular
one group contains more than half of the roots of \(A\).
We use the leading derivative classes first, then a change of
local coordinate to recover further residue conditions inside
that group. No enumeration of the individual covers is required.

## A logarithmic differential at its conductor prime

Take the [axial equation](PLANAR_AXIAL_TREE_CLASSES.md#counting-the-axial-covers)
for monic polynomials \(A,U\) of degrees \(2s,5s\) with
\(2A U'-5A'U=t\ne0\) constant. We may choose algebraic
representatives and change the coordinate affinely, restoring
monicity, as in the [axial field argument](PLANAR_AXIAL_GALOIS.md).
All root, derivative and scalar ratio data needed below are
algebraic, including after any such normalization by the roots.

Suppose \(p=7s-1\ge41\) is prime and fix a place over \(p\),
with \(v(p)=1\). Work in finite extensions of \(\mathbb Q_p\)
as needed. Write \(D=AU\). Its \(p+1\) roots \(x_i\) are
distinct, and with weights \(w_i=-5\) on \(A\) and \(2\) on \(U\),
\[
      \frac{t}{D(X)}=\sum_i\frac{w_i}{X-x_i},\qquad
                  w_i D'(x_i)=t.                              \tag{1}
\]
For comparison, [Bouw, Wewers and Zapponi, Section 4](https://arxiv.org/pdf/0801.1418v1)
relate logarithmic differentials with one zero to Belyi maps.
Their good differential in characteristic \(p\) has conductor
prime to \(p\). Here the characteristic-zero conductor is \(p\)
and a model with distinct reductions is impossible.

Normalize two roots at maximal distance to zero and one,
so all roots are integral and at least two reductions occur.
Expansion of (1) at infinity gives
\[
  \sum_i w_i x_i^j=0\quad(0\le j<p),\qquad
  \sum_i w_i x_i^p=t.
\]
Thus \(v(t)\ge1\), by raising the first moment to the power \(p\)
modulo \(p\) in the valuation ring.

We use two elementary facts about residues.

* For integral roots grouped by reduction, the sum of the
  residues of \(f(X)dX/D(X)\) at the roots in one group is
  integral for integral polynomial \(f\). It reduces to the
  residue at the corresponding multiple root of the reduced
  denominator. Indeed, writing \(D=D_i E_i\) for the group
  and its complement, reduce \(f/E_i\) modulo \(D_i\), possible
  over the valuation ring since their resultant is a unit.
  Take the coefficient of degree \(\deg D_i-1\) of the
  remainder, by partial fractions. This formula is regular
  as a function of the roots whenever the groups are separated.
  It also applies with further denominator factors that are
  units modulo \(D_i\).
* Over the residue field, let \(D_0\) be monic of degree
  \(M\le p+1\) with at least two distinct roots, each of
  multiplicity \(<p\). The residues of \(dX/D_0\) cannot
  all vanish. Otherwise integrating the higher partial
  fractions gives a primitive vanishing at infinity with
  denominator degree at most \(M-2<p\). Its order at infinity
  is then at most \(M-2\), yet differentiation of its first
  term forces that order to be \(M-1\).

Call the groups of equal reduction clusters. A singleton is
impossible by \(w_i D'(x_i)=t\), so their sizes are \(<p\).
For a cluster \(i\) let \(a_i,u_i\) count the roots of \(A,U\)
respectively, \(m_i=a_i+u_i,\ h_i=m_i-1\), and \(W_i=2u_i-5a_i\).
The sum of residues of \(dX/D\) in that cluster is \(W_i/t\).
Thus all \(W_i\) are multiples of \(p\), and at least one ratio
is a unit. Since \(10s<2p\), the only possible values are
\(0,p,-p\). Consequently \(v(t)=1\). The total positive weight
is \(10s\), so there is exactly one cluster of each sign and
all others have \((a_i,u_i)=(2k,5k)\). In the negative cluster
\(a_i\ge p/5>s\).

Within cluster \(i\) every difference of distinct roots has
valuation \(1/h_i\). To see this, let \(\delta>0\) be the
smallest such valuation and write \(X=c+\pi Z\) with \(c\)
one root and \(v(\pi)=\delta\). Equation (1) gives
\(h_i\delta\le1\). If the inequality is strict, each group
of equal reduction in the \(Z\)-coordinate has weight sum
divisible by \(p\). In fact
\[
 \pi^{h_i}\frac{dX}{D(X)}
  =\frac{dZ}{\prod_{j\in i}(Z-z_j)\,E_i(c+\pi Z)},\qquad
                 z_j=(x_j-c)/\pi ,
\]
where \(E_i\) is the outside factor. On each new group the
sum of residues is integral and equals its integer weight sum
times \(\pi^{h_i}/t\). Divisibility by \(p\) now makes this
sum reduce to zero. The outside factor reduces to a nonzero
constant. The second residue fact applied to the \(m_i\)
scaled roots gives a contradiction. Equality \(h_i\delta=1\)
forces every distance valuation to attain the minimum by (1).

## The ramification bound and derivative classes

**Proposition PlanarAxialClusterValuations.**
With this normalization let \(L=\operatorname{lcm}_i h_i\).
One can choose the two normalizing roots in the two clusters
of nonzero weight. Then all roots lie in an unramified
extension of \(\mathbb Q_p(p^{1/L})\). A necessary condition is
\[
                 \frac{L}{h_i}(a_i-1)\pmod5
                 \quad\text{independent of }i.                \tag{2}
\]
In particular if \(p\not\equiv1\bmod5\), at least one
weight-zero cluster has \(k\equiv3\bmod5\) in \((2k,5k)\).

We prove the field assertion because differences of known
valuation alone need not bound the ramification of a field.
Choose one root \(c_i\) in each cluster, fixing the indicated
two at \(0,1\), and write the other roots in it as
\(c_i+\pi_i z_j\) with \(\pi_i=p^{1/h_i}\) from one fixed
\(L\)-th root. Give the chosen root coordinate \(z_j=0\).
The reductions within each cluster are distinct.
Put \(t=p\tau\) and let \(R_{ik}\) be the sum of residues
of \((X-c_i)^k dX/D(X)\) in cluster \(i\). Use the equations
\[
 \begin{aligned}
    W_i/p &=\tau R_{i0} &&\text{for all but one cluster},\\
    \sum_{j\in i} w_j z_j^k
       &=(p/\pi_i^k)\tau R_{ik} &&(1\le k\le h_i).
 \end{aligned}                                                \tag{3}
\]
The right sides are integral regular functions in these
coordinates. The omitted equation follows from the sum.
Modulo the maximal ideal the \(R_{ik}\) depend only on the
centers, so the Jacobian is block triangular. The inner blocks
are Vandermonde matrices on the nonchosen \(z_j\), with nonzero
weights on columns and factors \(1,\ldots,h_i\) on rows.

For the center block write \(D_0=\prod_i(X-c_i)^{m_i}\) over
the residue field, using the same letters for reductions.
A variation \(b=\delta\tau/\tau,\ v_i=\delta c_i\) in the
kernel makes all residues of
\[
           \left(b+\sum_i \frac{m_i v_i}{X-c_i}\right)
                              \frac{dX}{D_0}
\]
zero. All poles have order at most \(m_i+1\le p\), so partial
fractions give a primitive \(g/D_0\) vanishing at infinity.
The differential has order at least \(p-1\) there. The primitive
has order at least \(p\), since a smaller positive order would
differentiate without cancellation. Thus \(\deg g\le1\).
Comparing the coefficients at each center gives \(v_i=-g(c_i)\).
The two fixed centers force \(g=0\), hence all variations vanish.

The system is square, with one unknown \(\tau\), all but two
centers and \(h_i\) inner coordinates per cluster. Adjoin the
finite residue data by an unramified extension. The invertible
Jacobian lifts the solution there by successive linear solves.
Uniqueness holds even in a further ramified extension, by the
invertible linear term on differences of solutions with the
same reduction. Thus the original roots lie in the stated field.

The scalar field \(N\) of the
[five normalized classes](PLANAR_DERIVATIVE_CLASSES.md#the-field-of-the-moment-ratios)
is unramified at these primes. For each even and odd monic
scalar pair of degrees \(14,21\), the bracket gives (1) for
its 35 roots with weights \(-3,2\). Normalize a most distant
pair to \(0,1\). If any roots collide, the constant in (1)
has positive valuation, so every group weight is a multiple
of \(p\). None can equal \(\pm p\). For \(p>42\) this follows
from the total positive weight \(42\). For \(p=41\) the
equations \(2u-3a=\pm41\) have no solution with
\(u\le21,\ a\le14\) nonnegative. All weights would sum to zero
in each group, impossible by the two residue facts.
The distinct reductions now lift over an unramified field
using moments \(1,\ldots,33\) on the 33 free roots, again
with invertible Vandermonde Jacobian. Centering at the mean
of the fourteen roots restores parity. The monic even polynomial
has a nonzero degree-twelve coefficient in this centered frame.
Scaling to set it to one requires only its value, since both
the even polynomial and the odd polynomial divided by the
variable use only even powers. The remaining normalization
of the bracket uses field operations. This recovers the gauge
defining \(N\).

Adjoining \(\mu_5,\mu_{17}\) also costs no ramification.
The [derivative class argument](PLANAR_DERIVATIVE_CLASSES.md#separating-the-residue-sums)
requires every fifth-power class of derivatives to contain
at least \(s\) roots after adjoining the scalar data. The
additional seventeenth roots have degree prime to five, so
cannot merge classes by the norm. At a root \(x\) of \(A\)
in cluster \(i\), \(v(A'(x))=(a_i-1)/h_i\). By the field
bound a ratio that is a fifth power has valuation in
\((5/L)\mathbb Z\). The negative cluster alone contains more
than \(s\) roots, all with the same valuation. Any other
valuation class would have fewer than \(s\) roots. This proves
(2). Every cluster has roots of both kinds by the weight
equations and primality of \(p\).

For the last assertion, \(2h_i=7a_i+W_i-2\), so
\(h_i\equiv a_i-1+W_i/2\bmod5\).
If \(5\nmid L\), a zero-weight cluster gives residue \(L\)
in (2), different from either nonzero-weight cluster.
With just two clusters equality requires \(h_1+h_2\equiv0\bmod5\),
where their sum is \(p-1\). If \(5\mid L\) and no zero-weight
cluster has \(5\mid h_i\), a nonzero-weight cluster attaining
the highest five-adic order gives a nonzero residue in (2).
For \(p\not\equiv1\bmod5\) there is also a cluster of smaller
order, since either a zero-weight cluster occurs or
\(h_1+h_2=p-1\). Its residue is zero, a contradiction.
Finally \(5\mid 7k-1\) means \(k\equiv3\bmod5\).

## Interpolation inside the negative cluster

**Proposition PlanarAxialClusterMoments.**
Keep the prime hypothesis. Put \(a=a_i,\ u=u_i,\ m=a+u,\ H=m-1\)
in the negative cluster and normalize its center to zero and
the positive center to one. Write \(b_j\) for the other
centers in the residue field, including one. Define
\[
  B(X)=\prod_{j\ne i}(1-X/b_j)^{a_j},\qquad
  C(X)=\sum_{d=0}^{H-1}\frac{H}{H-d}
                          [X^d]B(X)^{-7/2}\,X^d .
\]
Use series with constant term one, truncated below \(X^H\).
Here \(a\le H<p\), since \(u\ge1\). The powers with fractional
exponents are defined by the binomial series in degrees below
\(p\), or by their logarithmic derivatives. For some \(0\le n<a\)
one must have
\[
  [X^{n-j}]\, B(X)^{1/2}\, C(X)^{(3a+n-H)/H}=0
             \qquad(0\le j\le\min(n,a-s-2)).                  \tag{4}
\]

The key is to separate the motion of the cluster from its
internal positions. We first find an integral polynomial
\(\theta(X)=X+q_2 X^2+\cdots+q_H X^H\) such that
\[
                 \sum_{l\in i} w_l\theta(x_l)^k=0
                                      \quad(1\le k<H).         \tag{5}
\]
Divide these equations by \(t\). By (1) the new left sides
are sums of residues of \(\theta^k dX/D\) in the cluster
and have integral coefficients in the \(q_j\). Write \(E\)
for the monic product of all outside factors of \(D\).
Modulo the maximal ideal the equations become
\[
          [X^{H-k}](\theta/X)^k\, E(0)/E(X)=0,\quad 1\le k<H ,
\]
where the factor \(E(0)\) is a unit. In descending \(k\)
these determine \(q_{H-k+1}\) successively with coefficient
\(k\), so lift uniquely by the same nonsingular linear solves.
Let \(\lambda=\theta(x_{l_0})\) for a nonzero root in the
cluster. Then \(v(\lambda)=1/H\) and the numbers
\(z_l=\theta(x_l)/\lambda\) reduce to distinct elements.
Two of them equal zero and one. They all lie in an
**unramified** extension of \(\mathbb Q_p\), since (5) after
scaling gives \(H-1\) weighted moment equations on the \(H-1\)
other coordinates with invertible Vandermonde Jacobian.

Write \(F\) for the compositional inverse of \(\theta\) at zero,
integral with linear coefficient one, and \(Z(X)=\theta(X)/X\).
For reductions in the next calculation we suppress bars.
In the residue field \(E(X)/E(0)=B(X)^{7/2}\) through degree
\(H-1\), because \(2m_j=7a_j+W_j\) with \(p\mid W_j\).
The reduced equations for \(\theta\) imply
\[
       \theta'(X)=Z(X)^m B(X)^{-7/2},\qquad
       Z(X)^{-H}=C(X)                       \pmod {X^H}.     \tag{6}
\]
Indeed \(\theta^{-m}d\theta\) has the same leading coefficient
as \(X^{-m}B^{-7/2}dX\), and multiplying by \(\theta^k\)
for \(1\le k<H\) gives the same zero residue. For the first
form this follows by differentiating a power, since \(k-H\)
is invertible. The triangular basis \(1,\theta,\ldots,\theta^H\)
then gives agreement through powers \(X^{-m},\ldots,X^{-2}\).
Differentiating \(\theta^{-H}=X^{-H}Z^{-H}\) yields the
second equality in (6).

### The first surviving moment

Let \(I\) index the \(a\) roots of \(A\) in this cluster,
and \(A_o\) the monic outside factor of \(A\). The
[global residue equations](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#compatibility-between-different-high-roots)
allow any polynomial of degree at most \(s-2\) as test function.
Use \(A_o(X) X^j\) for \(0\le j\le a-s-2\), killing all
outside terms exactly. For \(l\in I\) put
\[
 d_l^*=\prod_{k\in I,\ k\ne l}(z_l-z_k),\qquad
 R(Y)=\prod_{k\in I}
        \frac{F(Y)-F(\lambda z_k)}{Y-\lambda z_k}.
\]
Each divided difference is integral as a convergent power
series at arguments of positive valuation. Its reduction as a
series in \(Y\) is \(F(Y)/Y\). The factor at \(Y=\lambda z_k\)
equals \(F'(\lambda z_k)\). Consequently
\[
 A'(x_l)=\lambda^{a-1}d_l^* A_o(x_l)
                    R(\lambda z_l)/F'(\lambda z_l).
\]
In the global sums the derivative enters as \(A'(x_l)^{-6/5}\)
with compatible fifth-root choices. Factoring out the common
scalars therefore gives
\[
   \sum_{l\in I} v_l\, W_j(\lambda z_l)=0,\qquad
   W_j(Y)=F(Y)^j
      \left(\frac{A_o(F(Y))}{A_o(0)}\right)^{-1/5}
      R(Y)^{-6/5} F'(Y)^{6/5}.                             \tag{7}
\]
The series powers use the branch reducing to constant term
one. Such roots exist integrally by the nonzero derivative
modulo \(p\) at one in the equation \(T^5=1\), and the arguments
at \(\lambda z_l\) reduce to one. Here \(v_l\) is proportional
to the scalar moment \(M_l\) times \((d_l^*)^{-6/5}\), absorbing
any remaining fifth roots of unity individually. All \(d_l^*\)
are unramified units. We show that the scalar moment ratios
are unramified too.

In the separated scalar model above, keep the translated
coordinate in which the first polynomial is even and the
second odd, with both polynomials monic. Their bracket is a
unit by (1), since every root difference is a unit. To make
these brackets equal requires only roots of units. Explicitly,
scaling every root by \(b\) and restoring monicity multiplies
the bracket by \(b^{34}\) and the moment by \(b^{42}\).
Thus ratios of scales are thirty-fourth roots of unit ratios
and lie in unramified extensions since \(p\ge41\). Any common
scale cancels in the moment ratios. All scalar moments are
nonzero by [residue compatibility](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#compatibility-between-different-high-roots).
We can therefore scale the \(v_l\) together so they are
integral in an unramified extension with at least one unit,
even if individual scalar moments reduce to zero.

Take the first \(n\ge0\) for which
\(S_n=\sum_{l\in I} v_l z_l^n\) is a unit. The Vandermonde
matrix on the distinct reductions gives \(n<a\). For \(d<n\)
we have \(v(S_d)\ge1\) by unramifiedness. In the expansion of (7) the summand
\(\lambda^d [Y^d]W_j\, S_d\) therefore has valuation greater
than \(n/H\) for \(d<n\), and the same holds for \(d>n\)
by integrality. Thus \([Y^n]W_j\) has to reduce to zero.

### Reading the coefficient

Work in the residue field through degree \(n<H\). With
\(X=F(Y)\), we have \(Y=XZ(X)\), \(R(Y)=(X/Y)^a\), and
\(F'(Y)=(X/Y)^m B(X)^{7/2}\) by (6). Thus
\[
      W_j(Y)=X^j(X/Y)^{6u/5} B(X)^4
             =X^j Z(X)^{-3a} B(X)^4 ,
\]
since \(2u-5a=-p\). Extract the coefficient of degree \(n\)
by taking the residue of \(W_j(Y)dY/Y^{n+1}\) and changing to
\(X\). This substitution preserves the residue directly since
the higher pole terms have primitives for \(n<p\), and
\(dY/Y\) has residue one. Equation (6) gives
\[
     [Y^n]W_j=[X^{n-j}]B^{1/2} Z^{H-3a-n}
             =[X^{n-j}]B^{1/2} C^{(3a+n-H)/H}.
\]
This proves (4).

## The three primes and the cutoff

The [checker](verify_axial_clusters.py) enumerates the solutions
to \(2u_i-5a_i=\pm p\) and all partitions of the remaining
half-count of \(A\)-roots into positive \(k\)'s. Each entry
in the last column lists \((a_i,u_i)\) in the unique type
passing (2), starting with the negative cluster.

| \(r\) | \(p\) | Types | Excluded by (2) | Type for (4) |
|---:|---:|---:|---:|---|
| 12 | 41 | 3 | 2 | \((11,7),(1,23)\) |
| 24 | 83 | 14 | 13 | \((17,1),(1,44),(6,15)\) |
| 28 | 97 | 14 | 13 | \((21,4),(1,51),(6,15)\) |

For the first row \(B=1-X\). In the other two rows
\(B=(1-X)(1-TX)^6\) with \(T\) the inverse of the remaining
center. For each of the \(11+17+21=49\) choices of \(n\)
the entries in (4) have constant nonzero gcd over
\(\mathbb F_p[T]\), also testing the constant case. For
example at \(p=41,\ n=10\) the four entries are \(2,39,10,35\).
Thus even allowing every value of \(T\) in the algebraic
closure, no row can vanish simultaneously. This proves the
exclusions.

The [previous root bound and transfer](PLANAR_SCALAR_RAMIFICATION.md)
already force even \(r\ge12\) with geometric degree \(21r\).
The degree-\(24\) member of a surviving reduced pair has
leading coefficient \(A^{84}\), now of degree at least
\(84\cdot14=1176\). The [cap-24 reduction](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md)
and [numerical Weyl transfer](PARTIAL_DEGREE_FOURTEEN_AND_WEYL_TRANSFER.md#the-weyl-to-plane-transfer-with-partial-degrees)
give the corollary as for the preceding cutoff. The prime
hypothesis fails at \(r=14\) and the unrestricted cap remains
open.

Run `python3 verify_axial_clusters.py` in this directory with
python-flint. The internal check used Python 3.12.3 and
python-flint 0.9.0. It uses exact finite-field arithmetic
and no stored list of axial covers. The recurrence for a
series power \(V=F^e\) is \(F V'=e F' V\) with \(V(0)=1\).
