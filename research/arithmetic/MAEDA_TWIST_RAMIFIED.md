# Twisted central values when three ramifies

**Theorem M84 (Two ramified comparisons).**
Let \(D=3d>0\) be a fundamental discriminant divisible by three.
Then \(-d\) is fundamental and \(3\nmid d\).
For a normalized level-one cusp eigenform \(f\) of weight
\(k=2w\ge12\) with \(w\) even, use the plus coefficients \(c_f(n)\)
of [M78](MAEDA_TWIST_THREE.md). At every prime \(\mathfrak p\)
of the Hecke field above three the following ratios have nonzero
denominators, are integral and satisfy
\[
 \begin{array}{ll}
 d\equiv1\bmod3,\ d>4:
   & c_f(D)/c_f(12)\equiv-h(-d)\pmod{\mathfrak p},\\
 d\equiv2\bmod3:
   & c_f(D)/c_f(24)\equiv L(-1,\chi_D)/3\pmod{\mathfrak p}.
 \end{array}
\]
Here \(h(-d)\) is the class number of \(\mathbb Q(\sqrt{-d})\).
The second right side belongs to \(\mathbb Z_{(3)}\).
A nonzero residue gives \(L(f\otimes\chi_D,w)\ne0\) for **every**
such \(f\). The excluded case \(d=4\) has ratio one.

The first step is to average the period over the unique index-three
sublattice on which the form vanishes modulo three. This preserves
the sum over classes and removes extra solutions of the residual
equations. The second step is to change the degrees in the proof
of M78.1 so that the stabilizer still gives a relation between two
directions in highest degree.

## The index-three sublattice

Use the half-cross notation \(Q=[a,b,c]\), the right action
\(Q*g=(Q\circ g)/\det g\) and matrices \(S,U,R\) of M78.
Put \(m=w-1\). Choose \(u=2\) if \(d\equiv1\bmod3\), and \(u=1\)
if \(d\equiv2\bmod3\). We work on
\[
 \mathcal Q_u=\{Q\in\mathbb Z_3^3:ac-b^2=3u\}.
\]
The root \(s_D\equiv1\bmod3\) of \(s_D^2d=-4u\) exists by simple
root lifting. It takes integral forms of discriminant \(D\) to
\(\mathcal Q_u\) by scaling.

Use the unscaled polynomial \(P\) from M78.1 after the linear map
on periods, in the completion at \(\mathfrak p\). Write
\(P(Q;r,s)\) for its additive extension to paths of rational cusps.
On an edge \(e(0)\to e(\infty)\) with \(e\in\mathrm{SL}_2(\mathbb Z)\)
its value is \(P(Q*e)\). This is well defined by the path integral
and reflection argument in [M78.1](MAEDA_TWIST_THREE.md#a-period-congruence-at-three).
Equivalently, two decompositions give equal polynomials before
the linear map, so equality persists on 3-adic arguments. It satisfies
\[
 P(Q*\gamma;r,s)=P(Q;\gamma r,\gamma s)
                  \quad(\gamma\in\mathrm{GL}_2(\mathbb Z)).
\]
For determinant minus one this uses \(P(Q*R)=P(Q)\) and reflection
of both endpoints. The Hecke identity in M78.1 has the path form
\[
 \sum_g P(Q*g;g^{-1}r,g^{-1}s)
       =\ell^{-m}a_\ell(f)P(Q;r,s),\qquad \ell=2,7,
\]
with a positive determinant basis matrix \(g\) for each index-\(\ell\)
sublattice of \(\mathbb Z^2\). For \(0\to\infty\) the representatives
\(\operatorname{diag}(1,\ell)\) and
\(\left(\begin{smallmatrix}\ell&-i\\0&1\end{smallmatrix}\right)\)
give exactly the edge sums there. Changing bases does not affect a term.
Equivariance and the permutation of lattices give the identity for
each edge, hence each path.

Reduction of \(Q\) modulo three has rank one. Let \(g_Q\) be a basis
matrix of determinant three for the inverse image in \(\mathbb Z^2\)
of the radical line. Define
\[
 (WP)(Q;r,s)=P(Q*g_Q;g_Q^{-1}r,g_Q^{-1}s).
\]
The form \(Q*g_Q\) is integral at three with determinant \(3u\).
This assignment is independent of basis and retains path additivity,
equivariance and oddness under \(Q\mapsto-Q\). Indeed for a change
\(\gamma\) on \(Q\) one may take \(\gamma^{-1}g_Q\), changing basis
by a determinant minus one matrix when necessary. The second sublattice
in the original coordinates is \(3\mathbb Z^2\), since on it
\(Q/3\) vanishes modulo three and it has index three inside the
first sublattice. Thus \(W^2=1\).

The two Hecke operations commute with \(W\). In either order the
composite matrices run once over bases up to change of basis of
index-\(3\ell\) lattices with reduction the specified radical line.
Indeed each quotient is cyclic of order \(3\ell\), so has unique
intermediate subgroups of both orders. At a first step of index
\(\ell\) the radical transports by the inverse basis matrix modulo
three. This proves the claimed commutation also on paths, since the
polynomial arguments and endpoints use the product and its inverse.

Write \(P^+=(P+WP)/2\). This function preserves the projected sum of
closed cycles of discriminant \(D\). To see this first work before
scaling the forms. An integral form \(Q\) of this discriminant goes
to the integral form \(Q'=Q*g_Q\) of the same discriminant. Indeed
the three coefficients of \(Q\circ g_Q\) are divisible by three
even in full-cross notation. Equivariance and the second sublattice
calculation give an involution on proper classes. With the Pell
matrices of [M78](MAEDA_TWIST_THREE.md#passing-from-edges-to-shintani-cycles),
\(\gamma_{Q'}=g_Q^{-1}\gamma_Qg_Q\), by substitution with the same
positive Pell solution. The transferred path goes from
\(\gamma_{Q'}g_Q^{-1}\infty\) to \(g_Q^{-1}\infty\).
The value of \(P(Q';\gamma_{Q'}r,r)\) is independent of \(r\)
by equivariance and additivity. Summing proves the claim. Scaling
by \(s_D\) preserves the radical and multiplies both periods by
\(s_D^m\).

The edge function \(P^+(Q;0,\infty)\) is nonzero. On the patch
\(3\mid a\) one can take \(g_Q=\operatorname{diag}(1,3)\), fixing
both endpoints. Identical vanishing would give
\(P(a,b,c)+P(a/3,b,3c)=0\) there. Homogeneity extends this to an
open subset in three variables by varying the determinant through
\(3u(1+3\mathbb Z_3)\). Thus it is a polynomial identity, impossible
since each monomial gets a nonzero multiplier \(1+3^j\) for some
integer \(j\) and \(P\ne0\).

## A weighted degree bound

Divide \(P^+\) by an edge value of least valuation on the compact
surface. These values are continuous since only the radical modulo
three determines the choice of matrix. The reduction is a nonzero
locally constant function \(h\) satisfying (A) of M78.1 and \(Wh=h\).
It is odd under negation. When \(u=1\) there is also the constraint
\[
                         h([2,-1,2])=0.
\]
This form is fixed by \(U\), so the triangle relation gives zero
**before** reduction, in characteristic zero.

Lift \(h\) to \(F(g)=h([1,0,3u]*g)\) on
\(\mathrm{PGL}_2(\mathbb Z_3)\). For \(a\) a unit we can take
\(g=\left(\begin{smallmatrix}a&b\\0&1\end{smallmatrix}\right)\).
Otherwise \(c\) is a unit and we first use \(S\). Thus every value
is represented, with the representative modulo 27 determined by
the form modulo 27. The right equations and the constant-coset
argument of M78.1 force both residual eigenvalues to be \(1+\ell\).

As there, choose \(n\ge3\) so \(F\) factors modulo \(3^n\).
Use the same kernel \(K\) of reduction modulo three and coordinates
\(L^y A^x B^z\), with
\[
 L=\begin{pmatrix}1&0\\3&1\end{pmatrix},\qquad
 A=\operatorname{diag}(4,1),\qquad
 B=\begin{pmatrix}1&3\\0&1\end{pmatrix}.
\]
Give \(l=L-1,\ a_0=A-1,\ b_0=B-1\) weights \(3,2,1\), respectively.
In the residue-field group algebra of \(K\), let \(J_r\) be spanned
by words of weight at least \(r\). These ideals form a multiplicative
filtration ending at zero by nilpotence of the augmentation ideal.
In the associated graded algebra \(l\) is central and
\[
               a_0 b_0-b_0 a_0=b_0^3.
\]
Indeed \(AB=B^4 A\), and \(LA=AL^4\) gives a difference of weight
at least nine. The commutator \(LBL^{-1}B^{-1}\) is the identity
modulo nine with off-diagonal entries divisible by 27. The coordinate
formulas in M78.1 show that its \(L,B\) exponents are multiples of
nine and its \(A\) exponent a multiple of three. It differs from 1
by an element of \(J_6\), as required. In particular \(b_0^3\)
is central in the graded algebra by characteristic three.

It follows that the ordered products \(l^j a_0^i b_0^k\) of weight
at least \(r\) with individual exponents below \(3^{n-1}\) form a
basis of \(J_r\). Reorder words in each graded piece, using that
the correction \(b_0^3\) has fewer occurrences of \(a_0\), and lift
successively until the filtration ends. Independence follows from
the triangular expansion in group elements. As in M78.1, degree
at most \(r\) means vanishing on all \(J_{r+1}g\) by linear extension
of evaluation. The coefficients on each coset are the evaluations
on these ordered products times \(g\), in the basis
\(\binom xi\binom yj\binom zk\) of weight \(2i+3j+k\le r\).

The left stabilizer contains
\(\tau=\left(\begin{smallmatrix}1&-9u\\3&1\end{smallmatrix}\right)\).
The initial class of \(\tau-1\) in weight three is
\(l-u b_0^3\), by the coordinates \(y=1,\ z=-3u,\ 4^x=(1+27u)^{-1}\).
This class is central. If the exact degree \(r\) of \(F\) is at
least eight, some word of weight \(r\) has nonzero evaluation on
some coset. In top weight we may replace \(l\) by \(u b_0^3\)
by the stabilizer, then order the remaining letters as \(b_0^k a_0^i\).
Some such word has nonzero evaluation. It has a suffix of weight
eight, taking four \(a_0\)'s if possible and otherwise filling out
the weight with \(b_0\)'s. For the prefix \(\alpha\) of weight
\(r-8\), the function \(g\mapsto F(\alpha g)\) has exact degree
eight and satisfies the same right equations. Its top coefficients
satisfy
\[
         u_{i,j+1,k}-u\,u_{i,j,k+3}=0 \qquad(2i+3j+k=5),
\]
since \(\alpha(\tau-1)=(\tau-1)\alpha\) modulo \(J_{r-4}\).
Here \(u_{i,j,k}\) denotes a binomial coefficient of the function
on any given coset.

In degree at most eight all binomial indices are below nine, so
the coordinates need only be read modulo nine, hence the matrix
modulo 27. Use the same six \(S,R\) orbit representatives as in
M78.1, with 41 coefficients each. For each of the 24 lifts modulo
three evaluate the triangle at all \(L^y A^x B^z g\) with
\(2x+3y+z\le8\) and nonnegative coordinates. For the Hecke rows
use the same points with \(g\) among the six representatives.
The rank on 246 variables is 216. For either \(u\) the top
stabilizer equations raise this to 219, unchanged on setting all
weight-eight coefficients to zero. This contradicts exact degree
eight and proves \(r\le7\). Thus \(h\) factors modulo 27.

## The remaining line and its cycle

Keep one variable for each of the 324 forms modulo 27 with
\(ac-b^2=3u\) and first unit among \(a,c\) congruent to 1 modulo
three. Negating the form negates the value. Every such form lifts
by solving for the coefficient opposite the unit. When \(a\) is a
unit, take \(t\in\{0,1,2\}\) equal to \(b/a\) modulo three. The
transfer uses
\[
 g_Q=\begin{pmatrix}3&-t\\0&1\end{pmatrix},\qquad
 Q*g_Q=[3a,b-at,(c-2bt+at^2)/3],
\]
with edges from \(t/3\) to infinity. Otherwise use
\([a/3,b,3c]\) on the original edge. Compute the divided coefficient
by first lifting \(c\) or \(a\) respectively modulo 81 with the
chosen representatives of the other entries. It suffices to test
one lift of each form since the actual function satisfies the
equation at every lift.

| Rows appended | Cumulative rank for \(u=1\) | Cumulative rank for \(u=2\) |
|---|---:|---:|
| \(S\) | 162 | 162 |
| Triangle | 269 | 269 |
| \(R\) | 304 | 305 |
| At 2 | 320 | 321 |
| At 7 | 321 | 322 |
| \(W=1\) | 322 | 323 |
| Fixed point of \(U\) when \(u=1\) | 323 | 323 |
| Principal cycle at 24 or 12 respectively | 324 | 324 |

For the last row use \(Q=X^2-DY^2/4\) with \(D=24,12\) respectively.
The first Pell solutions are \((10,2),(4,1)\), giving paths from
\(5/2,2\) to infinity, and the respective \(s_D\) modulo 27 are
16 and 22. These rows suffice for the whole sum. Indeed minimizing
\(|a|\) and translating as in M78 gives \(4a^2\le D\).
For \(D=24,\ |a|=2\) the full cross coefficient is necessarily
zero by integrality, and the form takes a value of absolute value
one on \((1,1)\). Hence every class is represented by \(Q\) or
\(-Q\). Their cycles agree by oddness and reversal, and the possible
multiplicities one and two are both units.

Consequently the normalized projected cycle at the reference
discriminant is a unit. The relation between sums and coefficients
in M78 holds for all the positive fundamental discriminants here
by the same level-one Shintani formula and the nonzero sum at 5.
The transfer preserves these sums. In the quotient of two sums the
factors \(s_D^{-m}\) reduce to one. Thus in either family all
ratios to the reference are integral with residues independent of
\(f,w\), since the line just computed remains a line after any
residue-field extension.

## Arithmetic of the residue

To identify this residue take the [weight-twelve bracket of M78](MAEDA_TWIST_THREE.md#identifying-the-residue-and-counting-discriminants).
For \(D=3d\) its coefficient is
\[
 c(D)=45\sum_{v^2+4r=D,\ r>0}(3v^2-d)\sigma_3(r).
\]
Write \(L_D=L(-1,\chi_D)\). The same Siegel formula gives
\(\sum \sigma_1(r)=-5L_D\). For \(d\equiv1\bmod3\) it follows
that \(c(D)/9\equiv dL_D\bmod3\). At 12 the coefficient is
1440, with \(1440/9\equiv1\bmod3\).

For \(d>4\) in this family put \(\chi=\chi_{-d}\) and
\(A_j=\sum_{1\le x\le d,\ x\equiv j\bmod3}\chi(x)\).
Then \(A_1=-A_0,\ A_2=0\). By the
[class number formula used in M76](MAEDA_TWIST_NONVANISHING.md#a-positive-density-family-beyond-the-unit-criterion),
\(B=\sum x\chi(x)=-d h(-d)\). Multiplication by three modulo
\(d\) gives \(\sum\chi(x)\lfloor3x/d\rfloor=4B/d\), since
\(\chi(3)=-1\). By oddness the left side equals
\(-2\sum_{x\le d/3}\chi(x)=2A_0\).
Thus \(A_0=-2h(-d)\). In the second Bernoulli formula group by
\(x+jd\) with \(j=0,1,2\). For \(x\equiv0,1,2\bmod3\)
the sums of \(j\chi_{-3}(x+jd)\) are \(-1,-1,2\), and those
with \(j^2\) are \(-3,-1,4\). Consequently
\[
 L_D=B/3-\sum_{x\equiv2\bmod3} x\chi(x)+dA_0/3
     \equiv -d h(-d)\pmod3.
\]
Here the middle sum vanishes modulo three since \(A_2=0\).
This gives the first ratio.

For \(d\equiv2\bmod3\), removing all threes from each \(r\)
leaves an integer congruent to two modulo three. Indeed for
\(3\nmid v\) this holds for \(r\), and for \(3\mid v\) it holds
for \(r/3\). Therefore
\[
  3\mid\sigma_1(r),\qquad 9\mid\sigma_3(r),\qquad
  \sigma_3(r)/9\equiv\sigma_1(r)/3\pmod3.
\]
To see this take a prime \(p\equiv2\bmod3\) occurring to odd
exponent \(2j+1\). Factor its divisor sum as
\((1+p^i)\sum_{b=0}^j p^{2ib}\) for \(i=1,3\).
Use \((1+p^3)/9\equiv(1+p)/3\bmod3\) by expanding about \(-1\),
and reduce all other factors by \(x^3\equiv x\bmod3\).
Thus \(L_D/3\) is integral at three and
\[
 c(D)/81\equiv -5d\sum \sigma_1(r)/3
                \equiv d L_D/3\pmod3.
\]
At 24 we have \(c(24)=-12960,\ L_{24}=-6\), so division by
\(c(24)/81\equiv2\bmod3\) gives the second ratio. This proves
M84 by the coefficient criterion of M78. \(\square\)

## Density

**Corollary M85.** Among positive fundamental discriminants
\(D\equiv3\bmod9\), at least half in lower natural density give
complete nonvanishing outside Xue's list. Among all positive
fundamental discriminants the lower density of complete nonvanishing
outside that list is at least \(1/4\). Both assertions allow fixed
compatible local specifications at finitely many primes away from
three as in [M79](MAEDA_TWIST_THREE.md#identifying-the-residue-and-counting-discriminants).

*Proof.* The map \(3d\mapsto-d\) is a bijection from this ramified
family to negative fundamental discriminants with three inert,
by removing or inserting the prime discriminant \(-3\).
It scales absolute discriminants by a constant and carries local
squareclasses away from three by multiplication by \(-1/3\).
Hence [Bhargava–Varma, Corollary 4(a) and §5.4](sources/bhargava-varma-1401.5875v1.pdf#page=3)
gives the mean size two of the 3-torsion subgroup in each resulting
family, just as in M79. At least half in lower density therefore
have class number prime to three. Apply M84 and remove the
zero-density list as in M79. In the squarefree count of M79 exactly
one of the eight allowed lifts modulo nine has \(D\equiv3\bmod9\),
also when the squarefree parameter is \(D/4\). This family is
disjoint from \(D\equiv2\bmod3\), so its contribution \(1/16\)
adds to the \(3/16\) of M79. \(\square\)

For the second family the extra division by three detects cyclotomic
lambda one in the imaginary quadratic field. [M87–M89](MAEDA_TWIST_IWASAWA.md)
give the same relative lower bound of one half there and raise
the all-weight positive bound to \(5/16\).

## Exact checks

Run the [checker](check_maeda_twist_ramified.py) from the repository
root with CPython 3.12.3 and the standard library.

~~~sh
python3 research/arithmetic/check_maeda_twist_ramified.py
~~~

It uses the edge and rank routines of [M78](check_maeda_twist_three.py)
and the exact character sums of [M71–M77](check_maeda_twist_nonvanishing.py).
The internal run obtained the displayed ranks, including a control
without the stabilizer, and checked the arithmetic at
\(D=12,21,24,33,57,69,93,105,129,141\). Only the rank tests enter
the finite reduction. The examples are checks on the formulas.
Independent review remains open.
