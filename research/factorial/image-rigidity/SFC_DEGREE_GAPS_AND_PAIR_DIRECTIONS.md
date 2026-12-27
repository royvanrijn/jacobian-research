# Arbitrary degree gaps and generic pair directions

Let \(I=\{n,\ldots,n+s-1\}\), \(M=n+s-1\), and fix the list of
multiplicities of the distinct total degrees, in increasing order.
Assume each multiplicity is one or two. Write \(b\) for the number
of degrees and \(h=s-b\ge1\) for the number of pairs. For ordinary
columns \(\alpha_j\) in any dimension write
\[
  S=\max_{i<j}\sum_\nu
       \frac{(\alpha_{\nu i}-\alpha_{\nu j})^2}
            {\max(\alpha_{\nu i},\alpha_{\nu j})},
  \qquad D=h2^{s-1}.
\]
Omit joint zeros and suppress constant rows. For \(S<1/2\) the
row minima \(a_\nu\) are positive. Take the Gram matrix \(R\)
of the paired differences normalized to unit length in
\(\langle u,v\rangle_a=\sum_\nu u_\nu v_\nu/a_\nu\).
A good window means that no nonzero coefficient vector makes all
the ordinary factorial moments \(\Lambda(F^m)\), \(m\in I\), vanish,
where \(F=\sum c_j X^{\alpha_j}\), \(\Lambda(X^\alpha)=\prod\alpha_\nu!\).
We work over \(\mathbb C\), which suffices by embedding the
finitely generated coefficient field.

**Theorem 1 (exceptional directions).** There is a compact
exceptional set \(\mathcal E\) in the space of real correlation
matrices of size \(h\). It is a countable union of intersections
of that space with proper real algebraic hypersurfaces over
real algebraic numbers. On any compact subset of its complement,
all sufficiently small \(S\) give good windows uniformly over
the dimension and all integer degree gaps. The cutoff is computable
for compact rational semialgebraic subsets. For \(h=1\) the
exceptional set is empty. For \(h\ge2\) and small \(r>0\), the
directions of all failures with \(S\le r\) are covered by sets
of total volume at most
\[
                 C\, r^{1/(MD)}(1+\log(1/r))^{b-1}.             \tag{1}
\]
Volume here is ordinary Lebesgue measure in the \(h(h-1)/2\)
off-diagonal entries. The covers also contain \(\mathcal E\).
The constants depend only on \(s,n\).

Volume in these coordinates alone would give little information
about integral columns. The next assertion counts actual
translations. In particular it applies when the dimension
forces all correlation matrices to be singular.

**Theorem 2 (independent integer translations).** Fix \(q\)
coordinates, nonzero real directions \(v_g\) for the pairs and
\(0<\kappa\le1/2\). Suppose there is one coordinate in which
every \(v_g\) is nonzero. Let \(A\) be a positive integer.
Outside a fraction
\[
               O\!\left(A^{-2\kappa/(MD)}
                          (1+\log A)^{b-1}\right)               \tag{2}
\]
of integer \(a\in[A,2A]^q\), the window is good **simultaneously**
for every support with those minima, the specified multiplicity
list, pair differences parallel to the specified directions and
all row spans at most \(A^{1/2-\kappa}\).
The constant can depend on \(s,n,q,\kappa\) and the directions.
For two paired degrees and no other groups, the shared-coordinate
condition can be dropped for arbitrary fixed integral pair directions,
by the [rational-angle theorem](SFC_TWO_PAIR_RATIONAL_ANGLES.md).

These are fixed-start statements. One can use the actual term
count as \(s\). Finitely many sublists and starts can also be
treated together by taking a union of their exceptional sets.
The exceptional equations concern a limiting system. Their
vanishing does not assert an exact factorial failure.

## 1. Scaling the columns and rows

Let \(d_g\) be the total degrees less the common minimum monomial
degree, and \(\Delta_j=d_{j+1}-d_j\). Assign consecutive orders
to the groups from left to right, as many as the multiplicity.
Let \(y_j\) be the half-integer between the last order assigned
to group \(j\) and the first assigned to \(j+1\). Choose positive
scalars \(u_1=1,\ u_{j+1}=u_j y_j^{-\Delta_j}\). At an order \(m\)
assigned to group \(i\), put
\[
               w_{mg}=\frac{m^{d_g}u_g}{m^{d_i}u_i}.
\]
Thus \(w_{mi}=1\). For \(g>i\) the weight is a product of
\((m/y_j)^{\Delta_j}\) over the intervening gaps. For \(g<i\)
use \((y_j/m)^{\Delta_j}\). All bases are bounded above by
\(\theta=1-1/(2M)<1\). The weights are rational and at most
one. Allow each gap independently to take the additional value
\(\infty\), setting the corresponding powers to zero. This
gives a compact family of matrices \(w\), since a sequence of
positive integers has either a constant subsequence or one
tending to infinity. Infinite gaps split the matrix into
consecutive blocks. Replacing every gap larger than \(L\) by
infinity changes every entry by at most \(\theta^L\).

Use variables \(A_g\) for the \(b\) constants and \(B_g\) for
the \(h\) paired contrasts. For any real symmetric matrix \(G\)
on the pairs define
\[
  P_m=\sum_g w_{mg} A_g,\qquad
  V_m=\sum_{g,k\ {\rm paired}}w_{mg} w_{mk}G_{gk}B_gB_k .
\]
For each order choose a squared node \(\lambda_m=x_m^2\),
where \(\operatorname{He}_m(\sqrt m\,x_m)=0\), using the monic
probabilists' Hermite polynomial. Set
\[
       Q_m=P_m^2+\lambda_m V_m,\qquad
       \mathcal R_\lambda(w,G)=\operatorname{Res}_{m\in I}(Q_m).  \tag{3}
\]
The covariance convention is \(G/m\) and the square in \(V_m\)
is bilinear. For \(G\) positive semidefinite the square of the
Gaussian moment of order \(m\) of the corresponding affine
phase factors as
\[
       \left(\mathbb E(P_m+\sum_{g\ {\rm paired}}w_{mg} B_g Z_g)^m
         \right)^2
       =\prod_{x:\,\operatorname{He}_m(\sqrt m\,x)=0}
                                      (P_m^2+x^2V_m),           \tag{4}
\]
where the centered \(Z_g\) have that covariance. This follows
by expanding \(\exp(zP_m+z^2 V_m/(2m))\) and pairing opposite
nodes. The zero node, when present, occurs once.

The resultant is zero exactly when these quadrics have a
nonzero common complex vector. We use the irreducibility,
incidence description and multidegrees in
[Sturmfels, Theorem 4.4 and its proof](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Sturmfels/cbms.pdf).
It has degree at most \(D\) in \(G\). Indeed scaling all
\(B_g\) by \(z\ne0\) multiplies the universal resultant by
\(z^{h2^s}\). This invertible substitution preserves its
irreducible zero hypersurface, so acts by a scalar, found by
testing the list of pure squares with degree \(2^{s-1}\) in
each equation. On (3) this amounts to scaling \(G\) by
\(z^2\). Thus the dependence on all entries before setting
the diagonal is homogeneous of degree \(D\), unless identically
zero. Changing the sign of a single \(B_g\) similarly leaves
the resultant unchanged.

## 2. Uniform nonvanishing at rank one

Let \(J\) be the all-ones matrix. For all allowed gaps, including
infinite gaps, and all node choices,
\[
                     |\mathcal R_\lambda(w,J)|\ge c>0.          \tag{5}
\]
Indeed in one finite block the weights are obtained from
ordinary powers by nonzero row and column scalings. With
\(G=J\) each quadric factors into two linear forms. Selecting
one per row amounts to selecting signs of the Hermite nodes.
The determinant for any sign choice is nonzero by the
[even-monomial argument](SFC_MULTIPLE_DOUBLED_DEGREE_INDEPENDENT_HEIGHTS.md#2-the-matrix-at-the-independent-height-limit).
Explicitly, after removing common scalars it is a rational
homogeneous multiaffine polynomial in the signed nodes.
The coefficient on any set of as many even orders as pairs
is a product of invertible power matrices' determinants on
complementary rows. Each block has enough even orders.
With no pairs this is just power interpolation. Thus every
block forces its own variables to be zero. There are finitely
many node choices and the family of weights is compact,
proving (5). The same proof works with any fixed
\(G=uu^\mathsf T\) with all \(u_g\ne0\) by rescaling \(B_g\).

Define \(\mathcal E\) by vanishing of at least one (3) for
at least one weight matrix, including infinite gaps, at \(G=R\).
Compact projection gives closedness. There are countably
many weight matrices, and (5) gives properness even on the
affine space with diagonal one. For \(h=1\) the only matrix
is \(J\). By splitting at infinite gaps this is exactly the
failure set of the contiguous sublist test in
[the uniform Gaussian transfer theorem](SFC_UNIFORM_NEARBY_DEGREE_BLOCKS.md#1-a-test-allowing-larger-groups).
In one direction a nonzero vector has a nonzero block. In
the other, isolate a failing sublist by setting its outer
gaps to infinity, and take zero coefficients off it.
The cited theorem gives the computable cutoff on compact
rational semialgebraic subsets of the complement.

## 3. From a factorial failure to a small resultant

For finite gaps, apply the
[exact change of basis and estimate (4)](SFC_UNIFORM_NEARBY_DEGREE_BLOCKS.md#3-exact-bases-and-a-dimension-free-estimate).
In the resulting coefficients of constants and linear terms
write each group as \(u_g(A_g,B_g)\), omitting \(B_g\) on
singletons. Divide each phase by \(m^{d_i}u_i\) at its assigned
row, and scale the entire coefficient vector to maximum
modulus one. These are invertible transformations. In every
row the normalized coefficients are bounded by one, irrespective
of their relative sizes before the change of basis.
At a factorial failure each corresponding Gaussian moment is
\(O(\sqrt S)\), by summing the mixed-product estimate over
at most \(s^m\) terms and using
\(\sum_\nu(\max_j\alpha_{\nu j}-a_\nu)^2/a_\nu\le s(s-1)S\).
By (4) we can choose \(\lambda\) so that all \(Q_m\) at this
same vector are \(O(S^{1/M})\).

If \(z_j\) is a coordinate of modulus one in the vector \(z\),
subtract \(Q_m(z) X_j^2/z_j^2\) from each quadric, writing
\(X_j\) for its formal variable. The new list has zero
resultant. On the bounded coefficient box the fixed resultant
polynomial is Lipschitz, proving
\[
                   |\mathcal R_\lambda(w,R)|\le C S^{1/M}.      \tag{6}
\]
This proves the compact-complement assertion even without a
description of the compact subset. The same estimate applies
to \(G=\operatorname{diag}(l_g) R\operatorname{diag}(l_g)\)
for positive \(l_g\) bounded above and away from zero, by
rescaling the \(B_g\) inversely and renormalizing the vector.
Constants can then depend on these bounds.

All bounds here may be made effective for fixed algebraic
data. For example compute the universal resultant polynomial
by elimination, or by linear algebra on its known degrees.
In the latter method impose the separate degrees \(2^{s-1}\)
and require vanishing after solving each generic equation
for its pure first-square coefficient at a point with first
coordinate one. Equate polynomial coefficients in the remaining
variables and coefficients. This determines a one-dimensional
space, since the chart is dense in the incidence variety
(the equations impose one independent linear constraint per
form at every projective point) and the irreducible resultant
has those degrees. Normalize on pure squares. Polynomial
coefficient sums bound all Lipschitz constants on fixed boxes.
For a positive lower bound in (5), enumerate gaps through
\(L\) and infinity. Once the finite minimum exceeds twice
the Lipschitz error from \(\theta^L\), half the minimum
suffices. Compactness proves termination.

## 4. Volume and integer counts

We need an elementary polynomial sublevel estimate, a weak form
of the Remez inequality (compare
[Yomdin, Theorem 1.1](https://arxiv.org/pdf/0911.1937)).
On a fixed bounded box in \(\mathbb R^k\), a polynomial \(p\)
of degree at most \(D\) with \(|p(y)|\ge c>0\) at a fixed
point \(y\) has sublevel volume
\[
          \operatorname{vol}\{|p|\le t\}\le C(t/c)^{1/D}.       \tag{7}
\]
To see this use a ball of radius \(B\) centered at \(y\)
containing the box. Along any ray from \(y\) in the ball,
a sublevel set of length \(l>0\) supplies \(D+1\) nodes
separated by \(l/(2D+2)\), since deleting \(D\) intervals of
twice this length cannot exhaust the set. Interpolation at
the center bounds \(c\) by
\((D+1)t((2D+2)B/l)^D\). Integrate in polar coordinates
using the bound \(B^{k-1}\) on the radial density.

For a proposed failure with \(S\le r\), truncate gaps at
\(L=O(1+\log(1/r))\) chosen to give \(\theta^L\le r^{1/M}\).
By (6) and Lipschitz continuity we need only cover the sublevel
sets \(|\mathcal R_\lambda|\le C' r^{1/M}\) for the truncated
weights. They cover \(\mathcal E\) as well, by truncating a
vanishing system. Apply (7) to the off-diagonal entries using
(5) at \(J\). There are at most \((L+1)^{b-1}\) weight choices
and a fixed finite number of node choices. This proves (1).

For Theorem 2 take the \(v_g\) of Euclidean length one
and write \(z_\nu=A/a_\nu\in[1/2,1]\). Use the unnormalized
matrix
\[
                   G(z)_{gk}=\sum_\nu z_\nu v_{g,\nu}v_{k,\nu}.
\]
It is a diagonal rescaling of \(R\) as in Section 3, with
\(1/\sqrt2\le l_g\le1\) after orientations. Constant rows can
be retained in this formula since the directions vanish there.
Now \(S\le q A^{-2\kappa}\), and the same truncation uses
\(L=O(1+\log A)\). Every failure therefore requires
\[
             |\mathcal R_\lambda(w_{\rm trunc},G(z))|
                                    \le C A^{-2\kappa/M}.       \tag{8}
\]
These are polynomials of degree at most \(D\) in \(z\).
At the coordinate vector of the common varying coordinate,
\(G(z)\) is a rank-one matrix with all diagonal entries
positive. Hence (5) applies at this fixed point, which may
be outside the box.

The \(z\) points of distinct translations are separated in
maximum norm by at least \(1/(4A)\). Thicken each point of
(8) by a cube of radius \(1/(10A)\). They are disjoint, and
the uniform Lipschitz bound extends (8) to the cubes with
a larger constant since \(2\kappa/M\le1\). Apply (7) on
a fixed enlarged box and sum over truncated weights and
node choices. Each cube has volume \((5A)^{-q}\), giving (2).
No union over exponent offsets is required.

The same count holds if some fixed \(z\) with all entries
positive gives a normalized matrix outside \(\mathcal E\).
Indeed the compact weight family then gives the same positive
lower bound at this point, and diagonal rescaling preserves
nonvanishing. For two paired degrees alone and integral
directions take \(z=(1,\ldots,1)\). The squared correlation
is rational, and the [two-pair result](SFC_TWO_PAIR_RATIONAL_ANGLES.md)
proves nonvanishing there. This is the last assertion of
Theorem 2.
