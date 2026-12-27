# Even-order variances and growing factorial windows on rays

Fix \(s\ge2\) distinct nonnegative integral offsets \(b_j\) in
any number of variables and a positive integral direction \(a\).
Consider the columns \(Ta+b_j\) at positive integers \(T\).
Suppose each total degree of the offsets occurs once or twice.
Let \(b\) count the degree groups and \(h=s-b\) the pairs.
Write \(d_g\) for the group degrees and choose an oriented
difference \(v_g\) in each pair. The rational Gram matrix
\[
           G_{gk}=\sum_\nu v_{g,\nu}v_{k,\nu}/a_\nu
\]
is indexed only by pairs. Its diagonal is positive. We allow
\(h=0\) with the empty matrix.

Put \(I=\{n,\ldots,n+s-1\}\), \(M=n+s-1\), and let \(E\)
be its even orders. With \(A_g\) for all groups and \(B_g\)
for pairs, set
\[
    P_m=\sum_g A_g m^{d_g},\qquad
    V_m=\sum_{g,k\ {\rm paired}}G_{gk}B_g B_k m^{d_g+d_k}.       \tag{1}
\]
The Gaussian test passes if the only common zero of the
following \(s\) equations over \(\mathbb C\) is \(A=B=0\),
\[
    \mathbb E\left(P_m+\sum_{g\ {\rm paired}} B_g m^{d_g} Z_g\right)^m
                 =0\quad(m\in I),\qquad Z\sim N(0,G/m).        \tag{2}
\]
A good factorial window means that no nonzero coefficient vector
of a polynomial \(F\) on the translated columns makes every
\(\Lambda(F^m)\), \(m\in I\), vanish, where
\(\Lambda(X^\alpha)=\prod_\nu \alpha_\nu!\). As usual the
complex conclusion implies the same over any characteristic-zero
field by embedding the coefficient field.

**Theorem 1 (exact high-order test).** For
\(n\ge\max(10,2^s+2)\), (2) passes if and only if
\[
                    V_e(B)=0\quad(e\in E)
                       \quad\Longrightarrow\quad B=0.          \tag{3}
\]
In each parity of \(n\), either (3) fails for every start or
it holds outside an effectively computable finite set. The
alternative is decidable for the fixed data. For \(h\le3\)
the second alternative always holds. Condition (3) also holds
whenever the number of even orders is at least the number of
distinct sums \(d_g+d_k\) for paired indices with \(G_{gk}\ne0\).

**Theorem 2 (simultaneous windows).** There is an effective
constant \(C>0\) depending on the fixed data such that for
every start passing (2), the factorial window is good if
\[
            \log T\ \ge\ C M^{s+1}\log(2M).                    \tag{4}
\]
In particular, for at most three pairs and any number of
singletons, every sufficiently large \(T\) gives **all**
good windows in the range
\[
          n_0\le n\le c\left(\frac{\log T}{\log\log T}
                                              \right)^{1/(s+1)}
                                                                    \tag{5}
\]
for some \(c>0\) and fixed \(n_0\). One may include all
subsets of the support with their own window lengths. For
at most one pair, or for two pairs and no singletons,
one may take \(n_0=1\).

The [common-ray theorem](SFC_COMMON_TRANSLATION_DOUBLED_DEGREE_BLOCKS.md)
uses a regular set of \(h\) high even variances as a sufficient
condition at a prescribed start. Here the exact high-order test
uses **all** the even rows together. Its necessity comes from
the odd Gaussian moments of a centered phase. The converse
uses the fact that allowing a nonzero mean consumes a parameter
for every additional row at which the variance vanishes.
The test concerns Gaussian failure. A failed test provides no
conclusion about exact factorial zeros.

## 1. Removing the mean

If (3) fails, take \(A=0\) and a nonzero witness \(B\).
Then (2) vanishes at every odd order by symmetry and at
every even order by its zero bilinear variance. This works
at every start. Conversely, as in the
[Gaussian factorization](SFC_DEGREE_GAPS_AND_PAIR_DIRECTIONS.md#1-scaling-the-columns-and-rows),
a zero of (2) selects numbers \(\lambda_m\), one square
of a root of \(\operatorname{He}_m(\sqrt m\,x)\) per order,
such that
\[
                    P_m^2+\lambda_m V_m=0\qquad(m\in I).       \tag{6}
\]
Here \(\operatorname{He}_m\) denotes the monic probabilists'
Hermite polynomial. Only odd indices can select zero.

Assume (3). Prescribe any set of odd indices \(O\) to have
zero nodes, and set \(U=I\setminus O\). Replace the nonzero
\(\lambda_m\) by algebraically independent indeterminates
\(X_m\), \(m\in U\). These equations have no nonzero solution
even over the algebraic closure of the function field.
Indeed \(A=0\) would force \(B=0\) by (3). Otherwise let
\(J\subset U\) be the rows with \(V_m=0\). The vanishing
of \(P_m\) on \(O\cup J\) imposes \(|O|+|J|\) independent
linear conditions on \(A\). If at least \(b\) conditions
occur then \(A=0\), by invertibility of each square power
matrix on distinct orders. This is the
[positive power interpolation property](SFC_FACTORIAL_INTERACTION_WINDOWS.md#2-interpolation-relative-to-absolute-term-size).
Below \(b\) conditions, normalize one nonzero entry of \(A\)
to one. The field generated over \(\mathbb Q\) by this
normalized \(A,B\) and the parameters on \(J\) has
transcendence degree at most
\[
             b-|O|-|J|-1+h+|J|=|U|-1.
\]
But it contains every remaining \(X_m=-P_m^2/V_m\), a
contradiction. This argument uses only the rationality of the
entries in (1).

Consequently the homogeneous resultant of the quadrics is a
nonzero polynomial over \(\mathbb Q\) in the \(X_m\), of
degree at most \(2^{s-1}\) in each variable. We use
[Sturmfels, Theorem 4.4 and its incidence proof](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Sturmfels/cbms.pdf)
for the zero locus and the separate degrees. Equivalently
one can run the same argument with algebraically independent
complex numbers. At the stated high orders, by
[scaled Hermite field isolation](SFC_SCALED_HERMITE_ROOT_ISOLATION.md),
each nonzero \(\lambda_m\) has degree \(\lfloor m/2\rfloor>
2^{s-1}\) even over the fields generated by all the other
nodes. Substituting these values cannot annihilate the
polynomial. Otherwise regard it as a polynomial in one
variable, and the degree bound forces every coefficient
to vanish at the other nodes. Repeat to reach a contradiction.
This proves (3) is sufficient.

## 2. A finite classification of the starts

With the parity fixed, \(E\) consists of \(l\) orders
\(x,x+2,\ldots,x+2(l-1)\) with \(l\ge h\), where \(x\) is
the first even order. For \(h=0\) there is nothing to test.
Otherwise divide \(V_t\) by \(t^{2d_*}\) for the least paired
degree \(d_*\), obtaining polynomial forms \(W_t\) also
defined at zero. Take the resultant of \(h\) linear combinations
\[
                  \sum_{j=0}^{l-1} Y_{ij} W_{x+2j},
                              \qquad 1\le i\le h,              \tag{7}
\]
with independent indeterminates \(Y_{ij}\).
At any fixed integer \(x\), this resultant vanishes identically
in \(Y\) exactly when the \(l\) forms have a common projective
zero. Indeed such a zero works for all combinations.
Otherwise a putative projective solution of (7) for independent
\(Y\) has some nonzero \(W_{x+2j}\). It expresses all \(h\)
parameters in that column by the remaining parameters and
\(h-1\) projective coordinates, contradicting algebraic
independence. Thus the coefficients of the resultant in \(Y\)
are the required finite list of univariate polynomials in \(x\).
Unless they all vanish identically, their common positive
even integer roots form an effectively computable finite set.
At the finitely many remaining low starts one can check (2)
directly by (6) across finitely many node choices.

For one pair (3) always holds. Two pairs cannot give zero
variance at two distinct positive arguments. After dividing
by the smaller degree power and scaling variables by the
square roots of the diagonal entries, the variance is
\(u^2+2\rho uv t^\Delta+v^2t^{2\Delta}\), with \(\Delta>0\)
and \(|\rho|\le1\). If \(uv\ne0\), both roots in \(t^\Delta\)
have the same modulus. The zero-coordinate cases are immediate.
For three pairs specialize (7) at \(x=0\). The first form
\(W_0\) forces the variable of least degree to be zero.
The next two forms at 2 and 4 then force the other two
variables to vanish by the two-pair calculation. Thus the
resultant is not identically zero. This argument does not
require the Gram matrix to be invertible.

Finally a nonzero \(B\) makes \(V_t\) a nonzero polynomial.
The highest occupied degree contributes a unique top term
with nonzero coefficient. The number of distinct powers is
at most the stated sum count, so that many distinct positive
zeros are impossible by power interpolation. For instance
\(\lfloor s/2\rfloor\ge h(h+1)/2\) suffices for (3) with
arbitrary pair directions.

## 3. Uniform control of the Gaussian equations

For a start passing (2) and any node choices, the resultant
\(\mathcal R\) of (6) is nonzero. Its coefficients before
substitution are fixed integers up to the rational denominators
in the data (1) and the displayed powers of the integer orders.
In this section constants may depend effectively on \(s,a,b_j\)
but are independent of \(n\), the nodes and \(T\).

All conjugates of \(\lambda_m\) have absolute value at most
four. In fact \(\operatorname{He}_m\) is the characteristic
polynomial of the symmetric tridiagonal matrix with zero
diagonal and off-diagonal entries \(\sqrt j\) for \(1\le j<m\),
by expanding the determinant and using the Hermite recurrence.
The row sums of absolute values are at most \(2\sqrt m\).
Also \(m\lambda_m\) is an algebraic integer by the monic
integral Hermite polynomial. Each field degree is at most \(m\),
so the field of the chosen squares has degree at most \(M^s\).

Take a common denominator \(D_0\) of the entries of \(G\),
using one for an empty matrix. Multiplying equation \(m\)
by \(D_0m\) gives algebraic integer coefficients. Their
absolute values in all embeddings are bounded by a fixed
power of \(2M\), since the offsets are fixed. The same holds
for their resultant, a fixed polynomial in those coefficients.
Its norm has absolute value at least one, so after undoing the
row scalings by multihomogeneity we get
\[
           |\mathcal R|\ge\exp(-C_1 M^s\log(2M)).               \tag{8}
\]
All polynomial coefficient bounds can be obtained, for
example, by the construction of the
[universal resultant in Section 3](SFC_DEGREE_GAPS_AND_PAIR_DIRECTIONS.md#3-from-a-factorial-failure-to-a-small-resultant).

Normalize \((A,B)\) to maximum modulus one. If all quadrics
have modulus at most \(\delta\le1\) there, change the
coefficient of the square of a largest coordinate in each
quadric by at most \(\delta\) to make all vanish there.
On this coefficient box the resultant has Lipschitz bound
at most a fixed power of \(2M\), by bounding its derivatives
term by term. From (8), for **every** node tuple at least
one quadric at this vector has modulus at least
\(\exp(-C_2 M^s\log(2M))\). In particular select in each
row the squared node making the quadric smallest in modulus.
At the row supplied by the bound, all factors in the squared
Gaussian moment have at least this modulus. Thus the maximum
absolute moment in (2) is at least
\[
                      \exp(-C_3 M^{s+1}\log(2M)).              \tag{9}
\]

## 4. Comparison with the exact translated phase

Use the [mixed product estimate (4)](SFC_UNIFORM_NEARBY_DEGREE_BLOCKS.md#3-exact-bases-and-a-dimension-free-estimate)
with common baseline \(Ta\) and offsets \(b_j\).
This estimate still holds for a baseline below the row minima.
Indeed after omitting identically zero offset rows, let
\[
                \epsilon^2=\sum_\nu
                       \frac{(\max_j b_{j,\nu})^2}{Ta_\nu}.
\]
The three bounds used in its proof hold unchanged. The sum
of the reciprocal baseline entries is at most \(\epsilon^2\),
and the offsets and their pairwise differences have weighted
norm at most \(\epsilon\). In particular \(\epsilon=O(T^{-1/2})\).
Rows with constant positive offsets can also be retained.

More explicitly, after stripping \(\prod_\nu(mTa_\nu)!\)
and absorbing the nonzero factors \((Ta)^{b_j}\) into the
coefficients, each term of group \(g\) has phase
\(m^{d_g}Y^{b_j}\), with independent unit-rate Gamma variables
of shapes \(1+mTa_\nu\) divided by \(mTa_\nu\) for \(Y_\nu\).
For a pair oriented from \(b_i\) to \(b_j\), use the basis
\[
             Y^{b_i},\qquad \sqrt T\,(Y^{b_j}-Y^{b_i}).
\]
Its second member is \(\sqrt{G_{gg}}\) times the unit-direction
divided difference in the cited estimate. This gives covariance
\(G/m\) in (2). The change on coefficients is invertible
and independent of the order. The first member alone works
on singletons.

Normalize the new coefficient vector \((A,B)\) as in Section 3.
For \(\epsilon\le1/(128M)\), each row moment differs from
(2) by at most
\[
                    T^{-1/2}\exp(C_4 M\log(2M)).               \tag{10}
\]
Indeed there are at most \(s^m\) ordered products, each
weighted by at most
\((M^{\max d_g}\max(1,\max_g\sqrt{G_{gg}}))^m\), with the
empty multiplier taken as one. The mixed error before these
weights is at most \(256m\,3^m(s!2^s)^m\epsilon\) by that
estimate. Choose \(C\) in (4) large enough for the condition
on \(\epsilon\) and to make (10) strictly smaller than (9).
This proves Theorem 2 at every passing start.

For \(h\le3\), Theorem 1 gives a fixed \(n_0\) above which
every start passes. Inverting the sufficient inequality (4)
gives (5) with \(c\) small enough. If \(h=0\) all starts
pass by power interpolation. For \(h=1\) use the
[even-monomial determinant](SFC_MULTIPLE_DOUBLED_DEGREE_INDEPENDENT_HEIGHTS.md#2-the-matrix-at-the-independent-height-limit),
since the single variance can be rescaled to a square with
unit coefficient. For two pairs alone apply the
[rational squared-angle exclusion](SFC_TWO_PAIR_RATIONAL_ANGLES.md),
since \(G_{12}^2/(G_{11}G_{22})\) is rational. These cases
therefore allow \(n_0=1\). Every sublist in the corresponding
assertions has the same or a smaller number of pairs and is
covered with its own term count. A single term is immediate.
There are finitely many sublists, so common constants suffice.

## 5. A persistent obstruction with rational directions

**Proposition (four or more pairs).** For every positive
multiple \(h\) of four, there are \(2h\) ordinary columns
in five variables, in \(h\) pairs, with fixed integral
translation direction for which (2) fails at **every** start.

Use direction \(a=(1,1,1,1,1)\) and the degree labels
\[
                      j\in\{0,1,\ldots,h-2,h\}.
\]
For even \(j\) use offsets \(j e_5+e_1,\ j e_5+e_2\).
For odd \(j\) use \(j e_5+e_3,\ j e_5+e_4\).
The degrees are \(j+1\), and the two types of differences
are orthogonal vectors of squared norm two.

There are exactly \(h\) even orders, forming an arithmetic
progression. Divide them into successive groups of four
and in each assign signs \(+,-,-,+\), writing the signs
as \(\sigma_t\). The signed sum is zero. Consequently
\[
                L(X)=\prod_{t\in E}(X-\sigma_t t)
\]
has zero coefficient at \(X^{h-1}\), so all its powers are
available labels. Take all means zero and choose the contrast
at label \(j\) to be the coefficient of \(X^j\) in \(L\)
for even \(j\), and \(\mathrm i\) times that coefficient for
odd \(j\). Choose identical orientations within each type.
Then
\[
          V_m=2m^2\big(L_{\rm even}(m)^2-L_{\rm odd}(m)^2\big)
              =2m^2 L(m)L(-m),
\]
where the subscripts denote even and odd parts. The leading
coefficient is nonzero and \(V_m=0\) on every even order
in the window. Thus (3) fails and the centered Gaussian
moments vanish throughout it. The coefficients here can
change with the window. Deciding whether a Gaussian zero
of this kind lifts to exact factorial zeros requires further
information beyond (2).
