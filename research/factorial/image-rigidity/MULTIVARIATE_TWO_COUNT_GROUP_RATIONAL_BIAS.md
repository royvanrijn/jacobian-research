# Two independent count groups at rational-bias Gaussian contacts

Fix a finite ordinary two-monomial core, adjacent orders \(n,N=n+1\)
with \(n\ge2\), and a finite list of shared row types
\[
             (a_i(M),a_i(M)+d_i),\qquad a_i(M)=\beta_i M+\alpha_i .
\]
Here \(d_i\ne0\) is an integer, and \(\beta_i>0,\alpha_i\) are
rational. Give type \(i\) multiplicity
\[
             c_{i,1}r_1+c_{i,2}r_2+s_i ,
\]
where the \(c_{i,g}\) are nonnegative integers and the \(s_i\) are
fixed integers. Restrict to integer \(M>0,r_1,r_2\ge0\) for which
the exponents and multiplicities are ordinary. Assume
\[
 \sum_i d_i c_{i,g}=0\quad(g=1,2),\qquad
 h=\sum_i d_i s_i,\qquad
 A_g=\sum_i\frac{c_{i,g}d_i^2}{\beta_i},\quad
 B_g=\sum_i\frac{c_{i,g}d_i}{\beta_i},\qquad
 A_1B_2-A_2B_1\ne0 .
\]
The following divisor rank condition concerns the two count
directions together.

**Theorem.** Assume the divisor rank condition below. At every
positive physical Gaussian reference contact of the core with twist
\(h\) and rational signed bias \(\lambda_*/T_*\), a neighborhood
of \((T_*,\lambda_*)\) and a height threshold exclude ordinary
physical common roots for this template. The neighborhood and cutoff
are computable from the specified algebraic clocks and rational bias. The exclusion is uniform
over the two admissible multiplicities. Both limiting count groups
may contribute positive curvature, and the theorem also allows one
of their limiting shares to vanish. The proof makes no simplicity
or transversality assumption on the reference roots.

The statement concerns one pair of orders and one specified contact.
It allows unrestricted prime factorizations of the moving row ramps.
For a fixed core and template, the statement applies to the finite
set of positive rational-bias contacts below the absolute cutoff.
Irrational-bias contacts and zero strength require separate arguments.
The [several-multiplicity codimension bound](MULTIVARIATE_MULTIPLICITY_AX_CODIMENSION.md)
already excludes varying count branches at codimension greater than
two. The quadratic common-factor locus has codimension two. Here
integer counts supply an additional algebraic constraint at that
codimension.

## The exact coefficient coordinates

Write \(u=1/M\), \(p_g=u r_g\), and \(\Lambda=N/n\). For each row
use the signed finite sum
\[
 R_{i,j,k}(u)=\sum_{\ell=1}^{kd_i}
       \log\!\left(1+\frac{\ell}{j a_i(1/u)}\right),\qquad
 H_{i,j,k}=R_{i,j,k}-kR_{i,n,1},\qquad j=n,N .
\]
For a negative upper endpoint \(m\), the sum is the negative of
the sum over \(m+1\le\ell\le0\). The logarithms vanish at zero.
After dividing by the order-\(j\) tail constant and scaling the
argument once by the inverse of the lower tail first multiplier,
the original parents are proportional to polynomials with coefficients
\[
 b_{j,k}\,\Lambda^{hk\mathbf1_{\{j=N\}}}
              \exp\bigl(G_{j,k}+r_1L_{j,k,1}+r_2L_{j,k,2}\bigr),
 \qquad
 G_{j,k}=\sum_i s_i H_{i,j,k},\quad
 L_{j,k,g}=\sum_i c_{i,g}H_{i,j,k}.
 \tag{1}
\]
Here \(b_{j,k}\) are the exact core coefficients. For the normalization,
the stripped row factor at index \(k\) is
\((j a_i)^{kd_i}\exp R_{i,j,k}\). Its quotient by the \(k\)-th
power of the lower first factor leaves
\(\Lambda^{kd_i}\) in the upper order and one in the lower.
The balance assumptions make the total twist \(h\) independent of
the counts.

Delete the three coordinates \((n,0),(n,1),(N,0)\), whose
\(H\)-values are zero, and let \(s=n+N-1\) be the number of
remaining coordinates. The **divisor rank condition** is that the
\(2s\) rational functions
\[
             \exp L_{j,k,g}\in\mathbb Q(u)^\times
\]
are multiplicatively independent modulo constants. It is checked
by factoring the finite row ramps and taking the rational rank of
the stacked matrix of their orders at finite irreducible divisors.
Each function tends to one at \(u=0\). Independence is preserved
on any analytic branch on which \(u\) is nonconstant.

Every term of \(L_{j,k,g}\) and \(G_{j,k}\) is \(O(u)\).
Substitute \(r_g=p_g/u\) in (1). The coefficient arrays are
holomorphic in \((u,p_1,p_2)\). The linear term of
\(R_{i,j,k}\) is
\[
 \frac{k^2d_i^2+kd_i}{2j\beta_i}\,u .
\]
With
\[
       T=A_1p_1+A_2p_2,\qquad \lambda=B_1p_1+B_2p_2,
\]
the multiplier contribution at \(u=0\) is
\[
 \exp\!\left[\frac{T}{2}\left(\frac{k^2}{j}-\frac{k}{n}\right)
              +\frac{\lambda k}{2}\left(\frac1j-\frac1n\right)\right].
\]
This is the Laurent monomial map in the
[common first-coefficient chart](MULTIVARIATE_DIFFUSE_CLOCK_PRIME_HEIGHT.md#the-two-eliminants-in-rational-coordinates)
with \(q=e^{-T/(2nN)},v=e^{-\lambda/(2nN)}\). On sequences of
admissible bounded-curvature profiles the \(p_g\) are bounded,
since each repeating group has a positive strength direction.
The actual curvature and bias differ from \(T,\lambda\) by \(O(u)\)
on bounded \(p\)-sets, by the affine endpoint formulas. Thus an
accumulating sequence approaching the specified reference clocks
has \(p\) converging to the unique central values given by the
invertible two-direction matrix. At least one of those values is
positive, since \(T_*>0\).

## A polynomial constraint on the integer count branches

Let \(\theta=T_*\). At rational bias the central \(p_g\) are
rational multiples of \(\theta\). The two central clocks are
algebraic by the
[finite physical exception theorem](MULTIVARIATE_DIFFUSE_PHYSICAL_EXCEPTION_POINTS.md).
Use centered logarithmic clock variables \(W,V\), so that
\(p_1,p_2\) are rational linear combinations of \(W,V,\theta\).
The central multipliers are fixed algebraic numbers, since
\(e^{t\theta}=q_*^{-2nNt}\) is algebraic for every rational \(t\).

Let \(\mathcal A\) be the resultant of the two monic off-diagonal root
quotient polynomials, and \(\mathcal D\) the physical resultant
of (1). An actual ordinary common root is nonreal by strict
even-moment positivity, so it forces both equations. At \(u=0\)
the angular equation depends only on \(W\) and is nonzero as an
analytic function. This follows by specializing the uncentered
polynomial in \(q\) to \(q=0\), where the two endpoint binomials
have disjoint off-diagonal quotient sets since the orders are
coprime. At \(u=W=0\) the physical equation is a nonzero analytic
function of \(V\). The corresponding polynomial in the raw
upper argument multiplier has nonzero constant term.
These facts give an isolated central clock slice.

For the integer argument, lift the Taylor coefficients to
\(K[\Theta]\) for a fixed number field \(K\), keeping the central
exponentials fixed and interpreting \(\Theta\) as \(\theta\) at
specialization. For each affine row logarithm its expansion
\(\log(1+\ell/(j a_i(1/u)))\) has rational coefficients
and begins at degree one. In the exponent in (1), a term at
order \(u^a\) has \(\Theta\)-degree at most one before
exponentiation. The central exponential has algebraic constant
and rational centered exponents. Consequently the order-\(u^a\)
coefficients of the moment arrays, and then of the two
eliminants, have \(\Theta\)-degree at most \(a\). The weaker bound of \(2a\) will suffice.

Here the two formal preparations can be performed before
specializing \(\Theta\). Lift \(u^a\Theta^b\) for \(0\le b\le2a\)
to a degree-\(a\) monomial in \(U_0,U_1,U_2\) specializing to
\(U_g=u\Theta^g\). Prepare \(\mathcal A\) in \(W\), producing
a monic polynomial \(P_W\) of degree \(a_0\). Take the norm of
\(\mathcal D\) in the free quotient by \(P_W\). At \(U=0\)
this norm is \(\mathcal D(0,0,V)^{a_0}\). Prepare it in \(V\)
to give a monic polynomial \(P_V\) of degree \(b_0\).
These operations take place in the formal power series ring
over \(K\). At \(\Theta=\theta\) the formal preparations agree
with the convergent ones by uniqueness. Reduction first in
\(W\) and then in \(V\) supplies a free finite analytic algebra
with basis \(V^i W^j\), \(0\le i<b_0,\ 0\le j<a_0\). Every
actual local common point evaluates this algebra. The construction
is the one used for
[two opposed heights](MULTIVARIATE_OPPOSED_EFFECTIVE_RATIONAL_CONTACTS.md#a-finite-analytic-algebra-at-the-contact),
now with both count fractions varying at one common height.

For a polynomial \(J\in\mathbb Q[M,r_1,r_2]\) of total degree
at most \(D\), form
\[
       J^\sharp=u^D J(1/u,p_1/u,p_2/u).
\]
It is polynomial in \(u,p_1,p_2\). In the centered coordinates
its coefficients have \(\Theta\)-degree at most \(D\).
Reduction in the finite algebra is linear in the dividend and
performed in the lifted parameter ring before specialization.
Thus each order-\(u^a\) coefficient of the remainder has
\(\Theta\)-degree at most \(D+2a\). To make the remainder vanish
through order \(2D-1\) costs \(O(D^2)\) rational linear conditions
on the \(\binom{D+3}{3}\) rational coefficients of \(J\).
The constants here depend on \(K,a_0,b_0\) and not on \(D\).
Take \(D\) large and a nonzero solution \(J\), scaled to have
integer coefficients.

At actual nearby common points, boundedness of \(W,V\) and
analyticity of the finite remainder give \(J^\sharp=O(u^{2D})\).
It follows that \(J(M,r_1,r_2)=O(u^D)\), hence it vanishes
for sufficiently large ordinary samples by integrality. This
clearing uses no lower bound on either individual \(p_g\).
The two preparations also put all local common points at \(u\ne0\)
on finitely many analytic graphs after finite ramification, by
the [Puiseux branch argument](MULTIVARIATE_OPPOSED_DIFFUSE_PUISEUX_HEIGHT_BRANCHES.md#finitely-many-puiseux-branches).
On a branch containing infinitely many ordinary samples, \(J=0\)
holds identically by the analytic identity theorem after clearing
poles. All Sylvester minors for common-factor degree at least
two likewise vanish identically, since they vanish at each such
sample.

## Excluding all branches with a positive count fraction

On the proposed branch denote the \(2s\) logarithms
\((L_{j,k,1},L_{j,k,2})\) by \((L_1,L_2)\), with \(s\)
components in each column. Write \(Y=r_1L_1+r_2L_2\).
Use [Ax, On Schanuel's conjectures, (SP), p. 252](https://annals.math.princeton.edu/1971/93-2/p03).
For a nonempty list of analytic germs with rational rank \(b\)
modulo constants it gives transcendence degree at least \(b+1\)
over \(\mathbb C\) for the germs and their exponentials.
One applies the power-series statement to a rationally
independent list after subtracting constants. The equivalent
one-derivation statement is stated as Theorem 1.1 in
[Kowalski's extension of Ax's theorem](https://www.math.uni.wroc.pl/~pkowa/mojeprace/ax0.pdf).
All the germs
\(L_1,L_2,Y\) are holomorphic in the ramified branch parameter
by their order at zero and boundedness of the count fractions.
Since \(\exp L_g\) is rational in \(u\), Ax shows that the
\(2s\) entries of \((L_1,L_2)\) are algebraically independent
over \(\mathbb C(u)\).

The torus of coefficient arrays in (1) with a common factor
of degree at least two has codimension at least two in the
\(s\) free coefficients. For fixed lower coefficients, a
candidate monic quadratic divisor belongs to a finite list.
Requiring the upper polynomial to vanish modulo that divisor
imposes two independent linear equations in its \(z,z^2\)
coefficients, because the divisor has nonzero constant
coefficient. The finite incidence over lower coefficients
gives the claimed codimension. The prefactors \(b_{j,k}\),
\(\Lambda^{hk}\) and \(\exp G_{j,k}\) are nonzero and
algebraic over \(\mathbb C(u)\), so the same dimension bound
applies to \(\exp Y\) over that field.

Let \(\ell\) be the rational dimension of the space of
linear relations modulo constants among \(L_1,L_2,Y\).
Such a relation can be written
\[
       a\cdot(L_1,L_2)+b\cdot Y=c,\qquad
       a\in\mathbb Q^{2s},\ b\in\mathbb Q^s,\ c\in\mathbb C .
       \tag{2}
\]
Its projection to the row \(b\) is injective by independence
of the divisor logarithms.

If \(\ell=0\), the Ax lower bound is \(3s+1\). Adjoin \(u\),
the divisor logarithms, the two counts and \(\exp Y\).
The counts have transcendence degree at most one over
\(\mathbb C(u)\) by the nonzero polynomial \(J\).
The total upper bound is \(1+2s+1+(s-2)=3s\), a
contradiction.

If \(\ell=1\), relation (2) gives an affine line in the two
counts over \(\mathbb C(u,L_1,L_2)\). Solving for \(r_2\)
in terms of \(r_1\), the slope is
\(-b\cdot L_1/(b\cdot L_2)\). It is transcendental over
\(\mathbb C(u)\), since the two linear forms involve separate
sets of independent logarithms. The line cannot make the
nonzero polynomial \(J(1/u,r_1,r_2)\) vanish identically as
a polynomial in the free count. In fact, if its highest
homogeneous part in the counts is \(J_d\), the coefficient
at order \(d\) after the line substitution is \(J_d(1,t)\),
with \(t\) the transcendental slope. This coefficient is
nonzero. Thus both counts are algebraic over
\(\mathbb C(u,L_1,L_2)\). The upper bound is \(3s-1\) while
Ax gives \(3s\).

Finally suppose \(\ell\ge2\). Choose two independent rows
\(b\) in (2). Apply the same invertible rational change of
basis to \(L_1,L_2\), putting these rows in the first two
positions. The two equations solve for the counts as rational
functions of the \(2s\) divisor logarithms, since the determinant
of the \(2\times2\) count matrix is a nonzero polynomial
in independent variables. Regard those rational functions
as a map on \(\mathbb A^{2s}\). Its image has dimension at
most one. Indeed \(J=0\), and \(u\) and the entries of
\(L_1,L_2\) are algebraically independent over \(\mathbb C\).
After clearing \(u\) from \(J\), at least one nonzero
coefficient polynomial in the counts must vanish on the
image.

For a fixed pair of counts in that image, the two selected
relations are affine-linear equations in the logarithm
variables. In the two columns formed by the first two
coordinates of \(L_1\), their coefficient matrix is
\(r_1 I_2+C_1\), with a fixed rational matrix \(C_1\).
In the corresponding \(L_2\) columns it is \(r_2 I_2+C_2\).
If either count varies on the image curve, its displayed
matrix has nonzero determinant on a dense open part of the
image. The fiber dimension there is at most \(2s-2\).
The complement of that open part in the curve is finite
and has preimage in a proper closed subset of the domain
of the rational map. The dimension theorem on the dense
open part would give domain dimension at most \(2s-1\),
contradicting the \(2s\) independent logarithm variables.
Both counts are therefore constant. This is inconsistent
with \(p_g=u r_g\) having a positive limit for at least one
group.

These cases exclude every accumulating branch. If the
stated height threshold and neighborhood did not exist,
choosing increasing integer heights and shrinking
neighborhoods would produce one of the excluded sequences.

## Computing a neighborhood and height cutoff

The algebra obtained by the two preparations is finite free, with
basis \(V^iW^j\) in the ranges above. In this basis take the ideal
generated by the remainder of \(J^\sharp\) and the remainders of
all corank-two Sylvester minors. After extending scalars to
\(\mathbb C((u))\), this ideal is the unit ideal. Indeed every
geometric point of a proper ideal would give a convergent
Puiseux branch of the two monic preparations. Both centered
clocks tend to zero on such a branch because the central
preparations are pure powers. The branch would satisfy
\(J=0\) and the minors. The Ax argument excludes these complex
branches directly, without using integrality once \(J\) has
been imposed.

The finite Taylor data are computable over \(K(\Theta)\) by
formal preparation, norm, and division. At specialization
\(\Theta=\theta=-2nN\log q_*\), Hermite–Lindemann makes
\(\theta\) transcendental, so this specialization is injective.
Solvability of a linear system in the finite-basis multiplication
matrices descends the unit ideal identity from
\(\mathbb C((u))\) to \(K(\Theta)((u))\).
For \(s=0,1,\ldots\), search for a finite ideal combination
using Laurent coefficients with exponents \(-s,\ldots,0\)
in each basis coordinate, whose result is \(1\bmod u\).
At step \(s\) this is finite linear algebra over \(K(\Theta)\)
using the entries of orders \(-s,\ldots,0\). The search
terminates by truncating an actual Laurent series solution.
The earlier integer auxiliary \(J\) is likewise found by
finite Taylor linear algebra with a search over \(D\).

For effective analytic bounds, use the nested-contour
construction for the two opposed heights described in
[the finite analytic algebra proof](MULTIVARIATE_OPPOSED_EFFECTIVE_RATIONAL_CONTACTS.md#a-finite-analytic-algebra-at-the-contact).
In the present coordinates the row logarithms have explicit
convergence radii from the finite lists of affine factors.
The algebraic central coefficients determine the leading
orders of the two preparations by an exact search. Strict
contour bounds from those orders and Rouché's theorem
supply small rational radii for the \(W,V,u\) discs, and
the contour remainder formula bounds the analytic basis
coordinates on smaller discs. The real value of \(\theta\)
and the finitely many expressions in \(K(\theta)\) used by
the certificates have computable bounds. For a denominator
the interval search for a positive absolute lower bound
terminates by injectivity of specialization.

Cauchy estimates now bound \(J^\sharp\) at a local ordinary
collision by \(C_1|u|^{2D}\), with computable \(C_1\).
Thus the integer \(J\) must vanish for small enough \(|u|\).
For the Laurent combination, first clear its finite poles.
Its analytic error vanishes through order \(s\) after
multiplication by \(u^s\). The same estimates, followed by
division by \(u^s\), bound the evaluated error by
\(C_2|u|\). A common point with \(J=0\) and the minors
would therefore satisfy \(1\le C_2|u|\). This gives a
computable positive punctured-disc cutoff. The affine
endpoint estimates and the invertible clock matrix put
every sufficiently high admissible ordinary profile in
the required local \(p\)-chart whenever its physical
strength and bias belong to a sufficiently small
computable neighborhood. This yields the stated cutoff
in the integer height. No numerical cutoff is evaluated here.

## A template with opposite signed bias directions

Take the two groups
\[
\begin{array}{c|c|c}
\text{group}&\text{row}&\text{multiplicity}\\ \hline
1 &(M,M+2)&r_1\\
1 &(2M+11,2M+10)&2r_1\\
2 &(M+22,M+20)&r_2\\
2 &(2M+60,2M+61)&2r_2
\end{array}
\]
Their signed gaps vanish separately. The two pairs
\((A_g,B_g)\) are \((5,1)\) and \((5,-1)\). Their literal
factor roots in \(M\) lie in the four disjoint intervals
\([-2,0]\), \([-11/2,-5]\), \([-22,-20]\), and
\([-61/2,-30]\).

In each long gap-two row, after stripping its smaller-end
factorial, the two factors in each adjacent coefficient step
have offsets \(\ell/j\) from the smaller base, with \(\ell\)
two consecutive integers. Choose a noninteger offset.
This divisor is exclusive to that step at its order and
does not occur in the other order, since \(n,N\) are coprime.
The step counts give a basis of the raw constant-normalized
coefficient space at that order. Reversing the row gives
the same rank by index reversal and constant normalization.
The roots in the other rows lie in the other intervals and
cannot change the rank of these columns. The common
first-coefficient normalization is a surjective linear map
from the raw two-order log-coefficient space to the \(s\)
free log-coordinates. Thus each group has full row rank,
and disjoint divisor supports give the stacked rank \(2s\).
The theorem excludes ordinary lifts at each positive
rational-bias core contact in \(|\lambda_*|\le T_*/5\) for
this template.
