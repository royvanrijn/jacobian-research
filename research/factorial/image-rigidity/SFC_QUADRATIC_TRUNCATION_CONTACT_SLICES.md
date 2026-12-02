# Quadratic truncation contact in aligned polynomial frames

Let \(a(0)=H(0)=0\), \(a'(0)=H'(0)=1\) and
\(H'\mid\gcd(a,a')\) over a characteristic-zero field. Set
\(d=\deg a>e=\deg H\) and let \(b\) have degree at most two.

- If \(a\) has at most two distinct roots besides the marked root zero, then
  \(\operatorname{ord}_0(H-b(a))\le4\). With only one other root the
  bound is three.
- Suppose \(a\) has exactly three distinct roots besides zero. At each
  such root write \(R_i\) for its multiplicity in \(a\) and \(R_i-p_i\)
  for its multiplicity in \(H'\). If \(p_i\equiv1\pmod9\) for all three
  groups and \((R_1,R_2,R_3)\equiv(2,1,1)\pmod9\) after reindexing,
  then \(\operatorname{ord}_0(H-b(a))\le5\).
- Every aligned pair with \((d,e)=(5,2)\) has
  \(\operatorname{ord}_0(H-b(a))\le5\). Primitive pairs attain five.

The second result allows unbounded multiplicities and degrees. The general
[primitive marked contact target](SFC_POINTED_PENCIL_AND_CAUSTIC_DESCENT.md#6-two-precise-closing-targets-and-what-is-actually-missing)
remains open.

## Coefficients of the marked germ

In a splitting field write \(a=zA\) and let \(1/c_i\) be the distinct
nonzero roots of \(a\). The divisibility hypotheses give \(p_i\ge1\),
and normalization gives
\[
 A(z)=\prod_i(1-c_i z)^{R_i},\qquad
 P(z)=\prod_i(1-c_i z)^{p_i},\qquad
 H'=A/P,\qquad \sum_i p_i=d-e.
\]
Write \(B=H\circ a^{-1}\). Formal Lagrange inversion yields the
[marked coefficient formula](SFC_MONOMIAL_LINEAR_CONTACT_BOUND.md#1-setup-and-exact-identities)
\[
 g_m=(m+1)[t^{m+1}]B(t)=[z^m]P(z)^{-1}A(z)^{-m}.
\]
Thus a nonzero \(g_m\) with \(m\ge2\) gives contact at most \(m+1\)
for every quadratic truncation. One group gives
\(g_m=c_1^m\binom{mR_1+p_1+m-1}{m}\ne0\).

## Two groups

For two groups divide \(g_m\) by \(c_1^m\) and put \(x=c_2/c_1\).
Write
\[
 A_2=2R_1+p_1,\quad B_2=2R_2+p_2,\qquad
 A_3=3R_1+p_1,\quad B_3=3R_2+p_2 .
\]
Twice the quadratic moment and six times the cubic moment are
\[
\begin{aligned}
 f_2(x)&=A_2(A_2+1)+2A_2B_2x+B_2(B_2+1)x^2,\\
 f_3(x)&=A_3(A_3+1)(A_3+2)+3A_3(A_3+1)B_3x\\
 &\qquad+3A_3B_3(B_3+1)x^2+B_3(B_3+1)(B_3+2)x^3 .
\end{aligned}
\]
The quadratic has negative discriminant. A common complex root would
therefore force \(f_3=(k+\ell x)f_2\). Put
\[
 \lambda=A_3/A_2,\quad \mu=B_3/B_2,\quad
 r_A=A_3(A_3+1)/(A_2(A_2+1)),\quad
 r_B=B_3(B_3+1)/(B_2(B_2+1)).
\]
The constant and cubic coefficients give
\(k=r_A(A_3+2)\) and \(\ell=r_B(B_3+2)\). The two mixed coefficients
then give
\[
\begin{aligned}
 r_A\left(3\mu-2\frac{A_3+2}{A_2+1}\right)&=r_B(\mu+2/B_2),\\
 r_B\left(3\lambda-2\frac{B_3+2}{B_2+1}\right)&=r_A(\lambda+2/A_2).
\end{aligned}
\]
Both bracketed factors are positive. Since \(\lambda,\mu\le2\),
their product is at most
\((3\mu-2\lambda)(3\lambda-2\mu)
=\lambda\mu-6(\lambda-\mu)^2\).
Multiplying the two equalities gives a product
\((\mu+2/B_2)(\lambda+2/A_2)>\lambda\mu\), a contradiction.
The polynomials have rational coefficients in the aligned frame, so their
coprimality holds over every characteristic-zero field. This argument also
applies to any two pairs of positive real Gamma shapes with the same ratio
bounds. For ordinary two-group frames, the contact consequence also follows
from the repository's more general
[terminal-three two-monomial result](MULTIVARIATE_TWO_MONOMIAL_NONDIVISIBILITY.md).

## Three groups in the indicated congruence class

At the model \((R_i,p_i)=((2,1),(1,1),(1,1))\), set \(c=c_1\),
\(x=c_2+c_3\) and \(y=c_2c_3\). Then
\[
 g_m=[z^m](1-cz)^{-(2m+1)}(1-xz+yz^2)^{-(m+1)}.
\]
The degree-two equation is
\[
 g_2/3=2x^2+5cx+5c^2-y.
\]
Substitute \(y=2x^2+5cx+5c^2\) in the next two equations. The
binomial expansion gives
\[
\begin{aligned}
 g_3&=-2(10x^3+43cx^2+64c^2x+28c^3),\\
 g_4&=-5(16x^4+90cx^3+195c^2x^2+180c^3x+51c^4).
\end{aligned}
\]
Modulo three these expressions are \(x^3+cx^2+c^2x+c^3\)
and \(x^4\), respectively. A common zero over \(\overline{\mathbb F}_3\)
therefore has \(x=c=0\). The first equation then gives \(y=0\).
The only corresponding point in the \(c_i\) coordinates is zero.

For every triple of congruence classes in the statement, the coefficient
of \(z^k\) in a factor of the formula for \(g_m\) is
\(\binom{mR_i+p_i+k-1}{k}c_i^k\). For \(m=2\), these binomial
coefficients modulo nine depend only on \(mR_i+p_i\bmod9\), since
\(k\le2\). Thus \(g_2\) is divisible by three coefficientwise and
\(g_2/3\) has the same reduction as in the model. For \(m=3,4\), the
binomial coefficients modulo three also depend only on
\(mR_i+p_i\bmod9\) because \(k\le4<9\), by the binomial theorem in
characteristic three. Hence \(g_3,g_4\) have the same reductions as
in the model.

The three integral homogeneous forms \(g_2/3,g_3,g_4\) have no
common projective zero in characteristic zero. In fact, if they had a
common projective zero over any characteristic-zero field, they would
have one over \(\overline{\mathbb Q}\) by working in a projective chart
and applying the Nullstellensatz. Embed its number field of definition
in \(\overline{\mathbb Q}_3\), scale the coordinates to be integral
with at least one unit, and reduce. This would give the excluded
projective zero over \(\overline{\mathbb F}_3\).

## The degree-five quartic-moment certificate and attainment

If \((d,e)=(5,2)\), \(H'\) has one simple root.
There are three linear factors in \(P\), counted with multiplicity.
Label the one at the root of \(H'\) by \(1-cz\). Then
\(A=(1-cz)^2(1-c_2z)(1-c_3z)\), with repeated coefficients
permitted. This is the model above, and the argument excludes common
zeros without any distinctness assumption on the three coefficients.

For attainment take \(c=1\) and let \(x\in(-1,0)\) be a root of
\(10x^3+43x^2+64x+28\), which has values \(-3\) and \(28\)
at the endpoints. Put \(y=2x^2+5x+5\) and take \(c_2,c_3\) to be the
roots of \(T^2-xT+y\). Since \(y>2\), they are distinct nonreal
conjugates and nonzero. The model has \(g_2=g_3=0\) and \(g_4\ne0\).
Taking the quadratic Taylor truncation of \(B\) therefore gives
contact exactly five. The pair is primitive since \([K(z):K(a,H)]\)
divides both five and two.

The [standard-library replay](verify_sfc_quadratic_truncation_contact.py)
checks the exact model expansions and reductions using their binomial sums.

```sh
python3 research/factorial/image-rigidity/verify_sfc_quadratic_truncation_contact.py
```
