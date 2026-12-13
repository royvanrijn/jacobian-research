# The rank of the denominator part of a horizontal minor

For the [disk test](CM_NEWTON_ADELIC_JET_COMPARISON.md), the first
coefficient with a denominator does not tell us how much that prime
can cost in a growing determinant. The reductions of all costly
columns come from one line bundle. Counting its sections lowers
the required score. A different determinant then rules out even
this lower threshold for disks carrying the actual vectors.

## A corrected threshold from the conjugate line

Keep the notation of the test. Let \(U\subset C\) be an open curve
containing \(x\) on which the abelian scheme with real multiplication
is defined. Set
\[
 s=2g(C)+\#(C-U)(\overline K),\qquad c=\frac1{2s},\qquad
 A_* = 3-3Dc .
\]
One has \(s\ge3\). Otherwise the universal cover of the complex base
is the sphere or the plane, and each lifted period map to the upper
half-plane is constant by boundedness in disk coordinates, contrary
to the nonzero Kodaira–Spencer components at \(x\).

**Theorem (rank correction).** For arbitrary admissible multipliers
of the disk test,
\[
 A_i\le1-Dc,\qquad
 q:=\frac{A_*-A}{1-c}\ge0,\qquad
 \limsup_{X\to\infty}\frac{E(X)}X\le\min(1,2q/(1+q)).
 \tag{1}
\]
Thus \(A>2-(3D-1)c\) suffices for positive lower density, and
approaching \(A_*\) suffices for density one. The lower limit of
the denominator constant is at least \(11/6-\min(1,2q/(1+q))/3\).
These are sufficient analytic conditions. No attainment is asserted.

**The line and its degree.** Use a fixed rank-two bundle \(V\)
extending the summand with logarithmic connection along \(Z=C-U\).
Here and below \(Z\) is reduced. For the existence, apply
[Katz](https://web.math.princeton.edu/~nmk/old/nilpconn.pdf),
Theorem 14.1 to the proper smooth abelian scheme in degree one,
then Proposition 11.3 and (11.2.1) to the direct summand. The local
logarithmic lattices glue with the given bundle off the boundary.
They may be chosen over a number field. For instance at each geometric
boundary point approximate a complex local change of basis to
sufficient jet order to preserve the lattice (and hence logarithmic
stability). For fixed Laurent bounds this requires only a finite
jet with fixed determinant order and vanishing of the negative
coefficients of the transformed logarithmic matrix. These are finite
algebraic conditions over \(\overline K\), solvable there by the
Nullstellensatz. Laurent polynomials in a local parameter realize
the jets. Auxiliary extensions for these choices do not alter \(D\)
or the counting field. We use geometric degrees after reduction.

Spread out the bundles, maps, fixed rational frames and pointed
charts away from finitely many places. At any remaining finite
place of residue characteristic \(p\), including nonsplit places,
the curvature defines
\[
 \psi:V\longrightarrow V\otimes\Omega^1_C(\log Z)^{\otimes p}
\]
on the reduced curve. Indeed \(p\)-linearity is Katz (5.2.0),
and at a puncture both \(\nabla_{z\partial_z}^p\) and
\(\nabla_{(z\partial_z)^p}\) preserve the logarithmic lattice.

We give details of the rank statement because counting only split
places would change the constant. Work on the completed disk at
\(x\), taking the Frobenius source summand which maps to this target
label. It need not have the same label. The embeddings are permuted
at unramified good primes. Frobenius and Verschiebung respect the
action with that permutation. The source Hodge line is killed modulo
\(p\), and the full Frobenius has rank three on reduction, so each
block has rank one and elementary divisors \(1,p\). In adapted
frames write \(\bar\Phi(t)=a(t)e_2^t\) with \(a(t)\) primitive.
It is horizontal on reduction since the source connection is pulled
back by \(t\mapsto t^p\). This line is killed by \(\psi\), and
\(\psi\) has trace zero because the determinant has the horizontal
trivialization from the polarization (the real multiplication
summands are orthogonal and nondegenerate). The trace assertion also
follows by applying the connection to the exterior square.

For nonvanishing let \(M(t)\) denote the target fundamental matrix
and \(M_0\) the twisted source fundamental matrix, normalized to the
identity. The [crystalline formula](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
gives
\[
 pM(t)=\Phi(t)M_0(t^p)\,p\Phi(0)^{-1}.
\]
Through degrees below \(p^2\) it is integral. On reduction the last
constant matrix has rank one with image the source Hodge line.
The degree \(p\) coefficient of the product is nonzero modulo \(p\):
the constant term of \(M_0\) contributes zero after applying
\(\bar\Phi(t)\), and \(e_2^t M_0'(0)e_1\) is a unit by the source
Kodaira–Spencer condition. The usual recursion identifies
\(-p![t^p]M\) modulo \(p\) with \(\psi(\partial_t)(x)\) by applying
the \(p\)-th covariant derivative to the truncation below \(p\).
Thus the generic curvature is nonzero nilpotent. Its saturated
kernel \(L_p\) coincides formally at \(x\) with the line generated
by \(a(t)\). For \(J<p^2\), the same formula puts
\(pY_i\bmod(p,t^J)\) in this line, with no truncation loss.

The nonzero induced map
\(V/L_p\to L_p\otimes\Omega^1_C(\log Z)^{\otimes p}\) gives
\[
                -\deg L_p\le p(s-2)/2-\deg V/2.           \tag{2}
\]
All constants from \(V\) and the rational frame are fixed as \(p\)
varies.

**Counting columns.** Use the nonzero minor of the test with
\(R=2hn,\ J=R+C_0\). For \(p>\sqrt J\) multiply the matrix by
\(p\) and reduce. The rows below \(p\) vanish. Every column is
evaluation on the same truncated section of \(L_p\) by a row
\(t^j g_a e_b^t\). Restricted to \(L_p\) these rows are global
sections of
\[
        L_p^\vee((n-1)(t)_\infty+G)
\]
for a fixed effective \(G\) absorbing the poles of the dual frame
and \(g_a\), away from \(x\). Dimension is at most the positive
part of degree plus one. By (2) the rank is bounded by
\[
 \min\big((J-p)_+, R/2+p(s-2)/2+O(1)\big).
\]
If that rank is \(r\), integral row reduction makes at least
\(R-r\) rows of the scaled square minor divisible by \(p\).
Undoing the scaling costs at most \(r\) powers in the determinant,
since we work at the original unramified places. The rank estimate
is unchanged by geometric residue-field extension.

**Prime weights.** Up to \(O(1)\) per prime below \(J\), the
maximum cost is now
\[
 w_R(p)=(R-p)_+-\tfrac12(R-sp)_+ .
\]
Its sum against \(\log p\) is \((1-c)R^2/2+o(R^2)\) by the prime
number theorem. At failed degree-one places for the label the
cost is zero. Small primes and any additional fixed good places
cost \(o(R^2)\) as in the test. Sum with the original local weights
and keep the same selected-place estimates. Writing
\(I_i(X)=\int_0^X E_i(u)\,du\), with \(E_i\) the failed weight for
the label, the product formula gives
\[
  I_i(R)-\tfrac{s}{2}I_i(R/s)
       \le (1-Dc-A_i)R^2/2+o(R^2).
\]
The left side is nonnegative. Bounded spacing extends the estimate
to real endpoints. Sum over labels and take upper limits after
normalizing by \(R^2/2\). The rescaled term contributes at most
\(c\) times the same finite upper limit, so
\(\limsup 2\int_0^R E(u)\,du/R^2\le q\).
The maximizing subsequence argument in the test gives (1).
The [denominator identity](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
gives the last assertion. \(\square\)

## Why the better threshold is still hard to reach

By [comparison with primitives](CM_NEWTON_DISK_SCORE_OBSTRUCTION.md),
in positive genus \(A\le3-D\), already below the new threshold
since \(D\ge3,\ s\ge3\). In genus zero in fact \(s\ge4\) by the
monodromy argument below. The same exclusion holds there if each label
omits two common points on its disks, since \(3-3D/4\le
2-(3D-1)/(2s)\). Here the pair can depend on the label.

There is a second restriction which needs no common omitted points.
Suppose now that \(C\) has genus zero. At each selected finite place
and for each label let \(0<\rho_{iv}\le1\) be any radius on whose
**open** source disk the actual vector \(Y_i(\phi)\) is meromorphic
(quotients of analytic functions on each strictly smaller closed
disk). Positive radii always exist. Put
\[
       B_i=\sum_{v\in B,\ v\ \mathrm{finite}}d_v\log(1/\rho_{iv}).
\]

**Theorem (cost of continuing only a line).** With the neat level
and nonzero Kodaira–Spencer coordinates of the test,
\[
 A_i\le 1-D/3+\frac{5-1/h}{12}B_i .                      \tag{3}
\]
In particular even the improved positive-density threshold requires
\[
 \frac{5-1/h}{12}\sum_i B_i>D-1-(3D-1)/(2s)>0 .
\]
If all three vectors continue on their open disks, (3) excludes the
threshold. This restriction applies also to attempts to reach the
threshold by varying the parameter.

**Monodromy.** On the complex punctured sphere the rank-two
monodromy is generated by unipotents by Katz Theorem 14.1 and
neatness. Each real rank-two representation preserves the alternating
form. It has no common complex invariant line. Indeed if all generators
were trivial the period map would be bounded in disk coordinates
and extend to the sphere. Otherwise the invariant line must be real,
the unique eigenline of a nonidentity unipotent. Sending it to infinity
makes the monodromy act by real translations on the upper half-plane.
The exponential \(\exp(i\tau)\) of the lifted period coordinate then
has single-valued modulus, so \(-\operatorname{Im}\tau\) is a
single-valued harmonic function bounded above. It extends subharmonically
across the punctures and must be constant on the sphere. In both
cases the period map would be constant, contradicting the nonzero
partial Kodaira–Spencer coordinate.

In particular three punctures cannot suffice. Three unipotent
generators with product one would force the product of the first
two to have trace two. Nontrivial unipotents with distinct fixed
lines have product of trace \(2+ab\) in the basis of those lines,
with \(a,b\) their nonzero off-diagonal entries. Thus the generators
would have a common invariant line, also if one were trivial.

At an archimedean disk the projective vector continues by hypothesis.
On the complement of the preimages of punctures it is the line of
the continued horizontal vector by uniqueness. A loop around such
a preimage acts by a conjugate of a power of local unipotent monodromy.
It must preserve the initial Hodge line, which is nonreal in the
Betti real structure by the Hodge decomposition. Hence it acts
trivially on the summand. These loops generate on a slightly enlarged
disk with finitely many points removed. Regular singularity now gives
meromorphic continuation of the vector. Indeed in a logarithmic
frame a single-valued horizontal section grows at most polynomially
by integration along radii from a fixed circle, so has at most a pole.
The change back to the given frame is meromorphic.

**One extra block.** Take \(R=3hn\) columns, the products of
\(t^j g_a\) with \(1,u_i,w_i\). A nonzero combination is
\(P+QY_i\) for scalar \(P\) and row \(Q\), with pole bounds
\((n-1)(t)_\infty+G\). For zero \(P\) or zero \(Q\) use the
original order bound or the scalar pole bound. Otherwise iterate
covariant differentiation on \((P,Q)\) in the dual of the direct
sum of the trivial system and the rank-two system. The first
three rows are independent over the function field. Indeed any
first dependence would make the span of the preceding rows
differentially stable. Its fiber at a generic nonsingular point of the
connection is monodromy invariant, projects onto both summands by
irreducibility, and must have dimension three. A two-dimensional
such space would give a nonzero equivariant map from the irreducible
dual to the trivial factor. This is impossible. The determinant
of the three rows has pole degree at most \(3hn+O(1)\), and
multiplication by a local fundamental matrix with first column
\((1,Y_i)^t\) bounds the order of the combination by that degree
plus two. Thus there is again a nonzero minor in \(J=R+O(1)\) rows.

At good primes only the \(2R/3\) vector columns can cost a power
of \(p>\sqrt J\). With the row cutoff this gives the bound
\(8D/9\) after normalization by \(R^2/2\), as for two primitives.
At infinity one common multiplier clears the poles of all three
blocks. At a selected finite place abbreviate \(\rho_{iv}\) to
\(\rho\). On any closed disk of radius \(\eta<\rho\) in the value
group the original multiplier is meromorphic, by dividing a continued
weighted germ by the corresponding nonzero meromorphic germ.
Multiply it by a polynomial with constant term one to clear the
poles of all the scalar germs \(b(g_a\circ\phi)\) on that disk.
The weighted vector blocks remain analytic on the full unit disk.
The complementary-minor bound uses only the germ of this multiplier.

In the transformed determinant, a scalar column of exponent \(j\)
and row index \(l\) now costs at most a fixed factor times
\(M_{iv}^j\eta^{j-l}\), since \(\phi(0)=0\).
The \(R/3\) scalar columns occupy distinct rows with sum at most
\(5R^2/18+O(R)\). Their exponents sum to
\(hn(n-1)/2=R^2/(18h)+O(R)\). Vector columns keep the full-disk
estimate. Taking \(R\to\infty\) before \(\eta\uparrow\rho\)
therefore gives, in the notation of the primitive comparison,
\[
       L-H/3\le 8D/9+(5-1/h)B_i/9 .
\]
Combine with \(L\le H\) with weights \(3/4,1/4\) to obtain (3).
\(\square\)

The remaining possibility in this approach requires genus zero,
large total loss for lifting projective solutions to vectors at
finite places, and failure of the common omission bound. A
projective continuation alone has not been shown to control those
finite radii. Neither determinant proves that such choices exist
or that the ordinary primes have positive lower density.

## A sharp local example

The leading rank loss in the two-block calculation can be exact,
even for a point with complex multiplication. Use the
[Legendre recursion](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
at \(\lambda=2+t\), with \(h=1,\ g_1=1,\ J=R=2n<p^2\) and
\(p\ge5\). For \(p\equiv1\bmod4\) the rank of the full scaled
matrix modulo \(p\) is exactly
\[
             \min((2n-p)_+,n+(p-1)/2).
\]
For \(p\equiv3\bmod4\) it is zero. This is a local example with
three punctures, outside the neat cubic hypotheses.

Indeed translation gives the curve \(y^2=x^3-x\). The trace modulo
\(p\) is the coefficient of degree \(p-1\) in
\((x^3-x)^m,\ m=(p-1)/2\), by summing the quadratic character.
It is nonzero exactly for even \(m\), by binomial expansion.
The ordinary and nonordinary first denominators therefore give
the initial order \(p\) or zero reduction throughout this range.
Here the Kodaira–Spencer entry is a unit by the displayed recursion.

Put \(H=\sum_{j=0}^m\binom mj^2\lambda^j\) in characteristic \(p\).
The coefficient recurrence gives \((\lambda(1-\lambda)H')'=H/4\).
The polynomial is squarefree: it is nonzero at zero and one
(use \(\binom{2m}m\) at one), and at any other multiple root the
leading second derivative cannot cancel since \(m<p\).
Consequently \((-H',H)\) generates the conjugate line, since
multiplication by \(\lambda(1-\lambda)\) makes this vector horizontal
in the recursion, and the curvature has one-dimensional kernel as
above. In the ordinary case \(pY\) modulo \(p,t^J\) is therefore
this generator times \(t^p\) times a unit when \(J>p\).
The shifts of its two entries by polynomials of degree below \(n\)
span all polynomials of degree below \(n+m\) when \(n\ge m\):
coprimality leaves exactly \((n-m)_+\) dimensions of relations.
Reduction modulo \(t^{J-p}\) proves the formula. When \(n<m\)
there are no costly rows.

The [exact check](verify_cm_newton_horizontal_minor_rank.py) uses
rational recursions and modular elimination for eight primes and
four sizes per prime. At \(p=41,n=82\) it gives rank 102 among
123 potentially costly rows. This checks column rank only. The
valuation of a chosen characteristic-zero determinant can have
further cancellation.
