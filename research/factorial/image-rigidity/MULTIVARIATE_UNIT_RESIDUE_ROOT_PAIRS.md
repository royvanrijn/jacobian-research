# Two-root certificates with actual factorial unit digits

Fix a prime \(p\), with valuation \(v(p)=1\), and the degrees \(n,N\)
of two consecutive factorial moments. The coefficients in their
constant-normalized arrays have integral valuations \(w_{j,k}\).
Write the coefficients as \(p^{w_{j,k}}u_{j,k}\), with \(u_{j,k}\)
a unit, and fix \(L\ge1\). Retain \(w_{j,k}\) and
\(u_{j,k}\bmod p^L\). A lift of these data is an array over
\(\overline{\mathbb Q}_p\) having these valuations and unit digits.
The congruence uses \(p^L\mathcal O\) in the valuation ring
\(\mathcal O\) of \(\overline{\mathbb Q}_p\), allowing ramified
lifts.

The exact test below reduces existence of such a lift with two
distinct common roots to a decision in two valued variables.
A practical sufficient certificate for absence of any such lift
uses optimal assignment scaling and Smith pivots of the full
Sylvester shifts. On the [frozen terminal-fifteen probes](MULTIVARIATE_TROPICAL_SYLVESTER_TERMINAL_FIFTEEN.md),
this certificate excludes all 258 prime/profile combinations that
survive the Newton even-degree test, first residual widths and the
[complete valuation-only pair test](MULTIVARIATE_VALUED_ROOT_PAIRS.md).
Five require just one unit digit. An infinite ordinary progression
illustrates a one-digit exclusion at a fractional slope.

For actual ordinary factorial polynomials, a common root forces
two distinct common roots. The real even moment is strictly
positive on the real axis, so complex conjugation supplies the
second root. A rational common factor therefore has degree at
least two, and reduction of the pair-lift question at any prime
is valid by embedding the algebraic common roots in
\(\overline{\mathbb Q}_p\).

## Exact feasibility in two valued variables

In either degree, choose rational representatives \(a_k\) for the
retained coefficients, with \(v(a_k)=w_k\). For any tentative pair
of common roots with sum \(S\) and product \(P\), let
\(M_k(S,P)\) be the column of the two coefficients of the
remainder of \(X^k\) modulo \(X^2-SX+P\). The coefficients are
polynomials in \(S,P\), by the recurrence
\((B_{k+1},A_{k+1})=(-P A_k,B_k+S A_k)\) when the remainder
at \(k\) is \(B_k+A_kX\). Put
\[
          E=\sum_k a_kM_k,\qquad
          C_k=p^{w_k+L}M_k .
\]
The condition that lifts match the retained unit digits and vanish
at both roots is precisely
\[
                       -E\in \sum_k\mathcal O C_k.              \tag{1}
\]
Indeed the unknown perturbation at position \(k\) is
\(p^{w_k+L}\) times an arbitrary element of \(\mathcal O\).
This also permits different \(L_k\) at different positions, by
using \(L_k\) in the corresponding column.

The column span over the fraction field has rank two because
\(M_0,M_1\) are the coordinate columns. Choose an index pair
\(i,j\) attaining the least finite value
\(b=\min_{r<t}v(\det(C_r,C_t))\). Cramer's rule gives an integral
expression for every column in the basis \(C_i,C_j\). It also
gives (1) exactly when
\[
                    v(\det(E,C_k))\ge b\quad\text{for all }k.   \tag{2}
\]
The inequalities for \(i,j\) suffice in that basis. This is
the inhomogeneous version of the two-root evaluation condition
for free unit residues.

Impose (2) in each degree at the same \(S,P\), with \(P\ne0\)
and \(S^2-4P\ne0\). The second condition ensures that the quadratic
has two distinct roots. The minimum in (2) can be encoded by a
finite disjunction over the minimizing index pair. The resulting
existential sentence has just two field variables, polynomial
inequalities, and valuation comparisons with rational coefficients.
The effective quantifier elimination of
[Kuhlmann, Lombardi and Perdry, Theorem 3.16](https://arxiv.org/pdf/2202.05512)
therefore decides the question. Their coefficient-field hypotheses
hold for \(\mathbb Q\) with its \(p\)-adic valuation. Quantifier
elimination also shows that the algebraic closure of this coefficient
field with the chosen valuation has the same answer inside
\(\overline{\mathbb Q}_p\), by applying the quantifier-free formula
there. This argument proves finite decidability, with no complexity
bound asserted. The calculation below uses a direct sufficient
certificate and does not implement quantifier elimination.

## Assignment scaling of the Sylvester shifts

Let \(m=n+N\), and use the square Sylvester array of \(m\) shifted
coefficient rows in ascending index order. Write \(w_{ij}\) for its
entry weights, interpreting structural zeros as infinite. Its
support has a perfect matching because all the endpoint
coefficients are nonzero. As in the
[tropical matching method](MULTIVARIATE_TROPICAL_SYLVESTER_TERMINAL_FIFTEEN.md),
one full optimal assignment gives integral row and column
potentials \(u_i,v_j\), along with a column matching \(\sigma\),
such that
\[
 g_{ij}=w_{i,\sigma(j)}-u_i-v_{\sigma(j)}\ge0,\qquad
                         g_{ii}=0 .
\]
Regard the finite \(g_{ij}\) as a directed edge weight. For a fixed
removed row \(r\), take the shortest distances \(d_i\) to \(r\).
Replace infinite distances by the maximum finite distance.
The reduced entry exponents
\[
                              e_{ij}=g_{ij}+d_j-d_i            \tag{3}
\]
are nonnegative. Nonnegativity on the reachable set follows from
the distance inequalities. There is no finite edge from an
unreachable vertex to a reachable one, and replacing the infinite
distances preserves the inequalities on the other edges.
The changes in (3) are independent row and column scalings by
powers of \(p\).

On the \((m-1)\times m\) array with row \(r\) removed, put the
literal coefficient unit times \(p^{e_{ij}}\) at each finite entry
and take the result modulo \(p^L\). Structural zeros remain zero.
This reduced matrix is determined by the prescribed coefficient
unit digits. An \((m-1)\times(m-1)\) submatrix with every Smith
exponent strictly less than \(L\) gives a certificate for every
lift of those digits. To see the stability, perform integral
row and column operations on a representative matrix over
\(\mathbb Z_p\) to diagonalize that submatrix. The operations
preserve entrywise congruence modulo \(p^L\mathcal O\). On a
matching lift the transformed submatrix is a diagonal with
valuations less than \(L\) plus entries in \(p^L\mathcal O\).
Factoring out the diagonal gives a matrix reducing to the
identity, which has nonzero determinant. Its Sylvester matrix
therefore has rank at least \(m-1\), incompatible with two
common roots. The check works for truncated Smith pivots over
\(\mathbb Z/(p^L)\): a least-valuation pivot is cleared by an
integral quotient, computed modulo \(p^{L-v(\mathrm{pivot})}\).
Column pivot labels retain the certified original submatrix.

At \(L=1\) the rank test uses only the tight entries \(e_{ij}=0\)
and the actual coefficient units in \(\mathbb F_p\). This
detects every minor whose least-weight determinant sum is
nonzero modulo \(p\). For a column deletion labelled \(s\)
which admits a matching, an alternating path in the full
matching runs from \(s\) to the deleted row \(r\).
A shortest such path produces a tight matching under (3),
with all unused diagonal edges tight as well. Hence the least
weight of that square minor after the scaling is zero.
The determinant of its tight entries is exactly its signed
least-weight sum with the actual units. A deletion with no
matching gives zero in the tight rectangular matrix too.
This gives a single rank test for all column deletions once
the row is fixed. At \(L>1\) the criterion uses additional
units and also permits several nonzero Smith exponents.

This comparison uses the whole Sylvester array. The existing
[truncated Newton Smith sieve](MULTIVARIATE_GCD_FREE_TRUNCATED_SMITH_SIEVE.md)
instead supplies local degree caps separately at chosen
Newton slopes. The two computations use the same principle
that Smith exponents below the retained precision are stable,
with different diagonal scalings and different rank questions.

## Terminal-fifteen replay

The replay uses the same 324 ordinary profiles and the same
20,662 prime/profile combinations as the valuation experiment.
The tested primes are the full coefficient prime support for
each profile. The profiles are numerical near misses chosen
in the earlier search; all the arithmetic certificates here
are exact. The classes in the table are disjoint.

| First successful test | Prime/profile combinations |
| --- | ---: |
| Newton even-degree allocations | 4,723 |
| First residual widths | 15,672 |
| Complete mixed-characteristic valuation-only pair test | 9 |
| Unit-residue assignment-scaled pivots | 258 |

The final class comes from 178 different profiles. The first
successful digit counts in the last class, for depths one
through eight, are \(5,167,24,13,20,4,24,1\).
Every profile already had a certificate from an earlier test
at some prime. The gain is at specific prime/profile
combinations. The comparison does not address primes outside
the retained coefficient supports or unbounded ordinary profiles.

The [replay](verify_multivariate_unit_residue_pairs.py) computes
each unit by a signed factorial-ramp ledger and checks every
new certificate input using direct stripped ramp multiplication.
It checks the weights independently with Legendre's formula.
It also computes the exact integer determinant of the selected
matrix at its residue representatives by fraction-free
elimination. The determinant valuation agrees with the sum of
the recorded Smith exponents. The [receipt](multivariate_unit_residue_pairs_verification.json)
retains the first successful precision, row and column
deletions, largest Smith exponent, and valuation of that
determinant for each added certificate.

## An infinite first-digit progression

Use terminal \(15\), \(p=7\), and core
\((0,2),(2,6),(3,0),(9,10)\). For
\[
                       t=16+635433081993402u,\qquad u\ge0
\]
with \(u\) integral, append \(t\) increasing unit-gap rows of
larger height \(\operatorname{round}(500000t/859837)\) and
\(t+4\) decreasing unit-gap rows of larger height
\(\operatorname{round}(1000000(t+4)/2513659)\).
The signed added gap is \(-4\). The maximum relative gap
tends to zero, and the strength and signed bias tend to
\(4233333/10^6,-793985/10^6\), respectively. These parameters
give one of the earlier Gaussian near misses.

At \(t=16\) the two larger heights are \(9,8\).
The period is \(6\cdot 7^2\operatorname{lcm}(859837,2513659)\).
Both height increments are divisible by \(7^2\), and every
initial ramp integer in the two tail rows has \(7\)-valuation
at most one. All ramp valuations and stripped units modulo
\(7\) are therefore fixed. The multiplicities change in
multiples of six, so the total coefficient units modulo \(7\)
are fixed as well. The coefficient valuations are affine in
\(t-16\): the lower rates are all zero, while the upper rates
are one at indices 6 and 13 and zero elsewhere. These indices
are off the initial Newton polygon. Thus the original edges
and first residual data persist.

The shared slopes are \(1/7\) and \(1/2\). Two distinct
slopes make the valuation-only pair test admit a lift.
At \(1/7\) the stripped first residual binomials are
\(5+2X^7\) and \(5+5X^7\) if the original spaced
indices are used, so that slope has no common unit root.
At \(1/2\) both first residues have the binomial
\(1+X^2\) after normalization. The degree-two allocation
here survives the Newton and first residual tests.

Write \(\pi^2=7\) and scale \(z=\pi^{-1}X\) at \(1/2\).
Divide each parent by its common chart power of \(\pi\),
then strip \(X^{10}\) in order \(14\) and \(X^9\) in order
\(15\) on the unit group. Divide by the chart constant
coefficients. The two expressions modulo \(\pi^2\) are
\[
                 1+X^2+2\pi X^3,\qquad
                 1+X^2+3\pi X.
\]
Only the valuations and the first coefficient-unit digits
are used in these expressions. A common unit root would
reduce to \(x\) with \(x^2=-1\), and subtracting the equations
and dividing by \(\pi\) would give \(2x^3-3x=0\). The latter
value reduces to \(-5x\), which is nonzero. This deletes the
last shared slope for every lift of the first-digit data
throughout the progression.

The progression replay checks all raw affine data, the invariance
of the supports and unit digits, and the displayed residue
obstruction. Run the finite comparison and progression check
from the repository root with Python 3.12.3 and the standard
library.

~~~sh
python3 research/factorial/image-rigidity/verify_multivariate_unit_residue_pairs.py
~~~

General adaptive-prime coverage and any uniform coefficient
precision bound for unrestricted profiles remain open.
