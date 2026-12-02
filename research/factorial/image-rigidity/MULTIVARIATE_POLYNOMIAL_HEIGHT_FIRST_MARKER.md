# A real first-marker test for polynomial row heights

Take a finite ordinary two-monomial core and finitely many
additional unequal row types with fixed positive gaps
and orientations. Let their smaller exponents be real
polynomials \(\ell_i(T)\) with rational coefficients,
either nonnegative constants or nonconstant polynomials
with positive leading coefficients. The multiplicities
are arbitrary nonnegative integers. A type with a positive
multiplicity is called active. Only ordinary integer values
of the active rows are used in the conclusions.

**Theorem.** Assume at least one active \(\ell_i\) has odd
degree. With any fixed admissible vector of multiplicities,
only finitely many integer heights have a common root at any
order. Even with independently varying multiplicities, the
number of exceptional integer heights \(0\le T\le H\) is at most
\(C_k(1+ED)^{a_k}\log^{b_k}(2+H+M_H)\), where \(k\) is the
number of types, \(E\ge1\) bounds their polynomial degrees,
\(D\ge1\) bounds the gaps of the nonconstant height types, and
\(M_H=1+\max_{i,\,0\le t\le H}\max(0,\ell_i(t))\).
The effective constants depend only on \(k\).

The same conclusions hold under a more general real marker
condition. For each terminal below the absolute cutoff, and
each allowed nonempty set of active types, require that at
least one active \(\ell_i(T)+1/N\) have a real zero. Its
largest real zero among all active types can be used regardless
of multiplicity of that zero.

## Virtual positive specialization at the first marker

Fix multiplicities and orders \(n,N=n+1\), with \(n\ge2\).
As in the [affine first-marker proof](MULTIVARIATE_AFFINE_BASE_RAY_ALL_DIRECTIONS.md),
strip the factorials at the smaller endpoint in every order
to obtain two polynomials in \(T,z\). At order \(j\), the
moving row of gap \(d_i\) contributes
\[
            \prod_{h=1}^{d_i k_i}(j\ell_i(T)+h)
\]
at index \(k\), where \(k_i=k\) for increasing and
\(k_i=j-k\) for decreasing rows. The fixed core coefficients
are positive. For admissible integer \(T\) these arrays
are the original moments up to nonzero scalar factors.

Let \(T_*\) be the largest real zero of the finitely many
active \(\ell_i(T)+1/N\). A positive-leading odd-degree
polynomial passes through \(-1/N\), ensuring existence in
the stated main case. For \(T>T_*\) all active
\(\ell_i(T)>-1/N\), by their eventual positivity and the
definition of \(T_*\). Thus at \(T_*\) every lower factor
\(n\ell_i(T_*)+h\) is positive, and the only vanishing upper
factors are the first factors \(N\ell_i(T)+1\) in the marked
rows with \(\ell_i(T_*)=-1/N\).

Write \(q_i\) for the positive order of vanishing of such
a first factor at \(T_*\). Its first nonzero Taylor
coefficient there is positive, by positivity on the right.
Let \(u\) and \(v\) be the sums of \(q_i\) times the
multiplicity over increasing and decreasing marked rows,
respectively. The vanishing orders of the upper coefficients
are \(v\) at zero, \(u\) at \(N\), and \(u+v\) at every
interior index. Divide that polynomial by
\((T-T_*)^{\min(u,v)}\). The resulting polynomial at \(T_*\)
is a positive constant or positive multiple of \(z^N\)
when \(u\ne v\), and a positive endpoint binomial when
\(u=v\). The lower specialization has positive endpoints
and still has degree \(n\). This gives coprimality immediately
in the unbalanced cases.

If \(u=v\), some marked row occurs in each orientation.
In each marked row the initial lower Gamma shape is
\(1+n\ell_i(T_*)=1/N\). Reserving one Beta factor from each
orientation as in the
[balanced affine specialization](MULTIVARIATE_AFFINE_BASE_RAY_ALL_DIRECTIONS.md#balanced-cohorts-have-a-positive-geometric-specialization)
turns the lower coefficients into a nonconstant positive
geometric moment sequence, up to a scalar. The other
factors are positive Gamma moments irrespective of \(q_i\).
The lower nonreal arguments lie strictly between consecutive
rays of the upper endpoint binomial by the cited geometric
angle boxes. The opposite parities exclude a shared negative
real argument. Thus the two specialized polynomials are
coprime also in the balanced case.

The fixed-degree resultant of the lower polynomial and
the divided upper polynomial is nonzero at \(T_*\),
even in a degree-drop case, by the product formula with
the lower leading coefficient nonzero. Hence the original
resultant is a nonzero polynomial in \(T\). It has finitely
many admissible zeros. Terminal two follows from real
positivity of an even ordinary moment, and the
[absolute eventual angular cutoff](MULTIVARIATE_EFFECTIVE_ABSOLUTE_EVENTUAL_ANGLES.md)
handles all sufficiently large terminals.

For fixed counts put \(S=\sum_i r_i d_i\deg\ell_i\), with
constant types contributing zero. At order \(j\) each stripped
coefficient has \(T\)-degree at most \(jS\). A term of the
Sylvester determinant for terminal \(N=n+1\) uses \(N\) lower
coefficients and \(n\) upper coefficients, so the nonzero
resultant has degree at most \(2nNS\). There are at most
\(2S\sum_{N=3}^{J-1}N(N-1)\) exceptional heights across all
orders, where \(J\) is the absolute cutoff. This bound counts
all admissible intervals together.

For example, at \(n=2,N=3\), take one increasing unit-gap
row with smaller exponent \(((3T+1)^3-1)/3\), and three
decreasing unit-gap rows with smaller exponent \(T\).
At \(T_*=-1/3\) their respective orders of vanishing are
three and one, so \(u=v=3\). The lower specialization is
\(4z^2/9+2z/81+64/729\) and the divided upper one is
\(54z^3+216\).

## Independent multiplicities

The
[freezing and Pfaffian block argument](MULTIVARIATE_AX_FREEZING_POLYLOG_HEIGHTS.md)
uses only two facts about the affine heights. The
factorial-stripped coefficients are products of fixed-degree
positive polynomials to variable powers on the admissible
real domain. No resultant vanishes identically when the
counts are fixed integers at an admissible witness.
Both hold here by the preceding specialization. Split into
the finitely many possible active sets, and in the real
box restrict to \(\ell_i(T)\ge0\) for those types. The base
polynomials of their logarithms are then positive.
Inactive types are omitted.

At a collision the [absolute curvature twelve bound](MULTIVARIATE_ABSOLUTE_CURVATURE_12.md)
gives \(r_i<12(\ell_i+d_i)/d_i^2\le12(\ell_i+1)\le12M_H\).
The logarithms use \(O(kJ^2)\) auxiliary coordinates. Their
base polynomials have degree at most \(EJD\) even if some
constant-height gaps exceed \(D\), since those bases are
constant. The admissibility inequalities have degree at
most \(E\). Thus the restricted sub-Pfaffian format depends
only on \(k,J\), and the degree is \(O_{k,J}(1+ED)\).
The block theorem and the locally constant height argument
give the stated polynomial dependence on \(ED\) and
polylogarithmic dependence on the height bound of the
integer witnesses. Coprimality transfers to every
characteristic-zero field through the rational resultant.

If \(A=1+\max_i\|\ell_i\|_1\) for the coefficient norm,
then \(M_H\le A(1+H)^E\). Consequently the exceptional
count is \(H^{o(1)}\) even for a sequence of templates with
fixed \(k\) and \(E,D,\log A=H^{o(1)}\). This estimate counts
exceptions in the entire integer box. A density statement
relative to admissible heights requires a lower bound for
the number of admissible heights. Finiteness of the exception
set over varying counts in a fixed template remains open.

The same bounds apply to a common nonconstant polynomial pullback
\(\ell_i(T)=g_i(v(T))\) over \(\mathbb Q\) if the \(g_i\) satisfy
the first-marker hypotheses. For fixed integer multiplicities the
resultant is a nonzero polynomial in the outer parameter by the
first-marker argument, and substitution of a nonconstant polynomial
preserves nonzero polynomials. This supplies the nonidentity needed
for Ax freezing on each admissible interval of the pulled-back
template. The degree and counting arguments use the degrees of
the composed \(\ell_i\). For example \(v(T)=T^2\) allows
positive-slope affine outer heights, even when the pulled-back
heights never reach a negative first-marker value on the real axis.
