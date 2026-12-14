# A uniform polynomial obstruction for the Orevkov series

The [uniform theorem](#uniform-obstruction) excludes the polynomial
system (1) at every positive index, even with no degree bound on the
polynomial \(g\). It covers the
second residue class raised in [Adachi II, §7(a)](sources/adachi-2612.01005v1.pdf)
and gives a separate proof for the first class at the polynomial level.
The finite calculation below is a second route for six small indices,
including the five rank experiments mentioned there. Together with
[the boundary reduction](OREVKOV_BOUNDARY_REDUCTION.md), this excludes
the full series \(\mathfrak S(e)\) at its admissible indices. The
proof is internal, with no formal verification, independent replay
or external review claimed.

## The polynomial equations

**Theorem (six finite Jacobian obstructions).** Work over \(\mathbb C\).
Let \(e\in\{2,5,8,11,14,17\}\), \(d=4e,\ n=3e+1\). Choose scalars
\(u,c,\lambda,v,m,b,C\) with \(C\ne0\) and a monic polynomial
\(\psi\) of degree \(e\). Set
\[
 a=x-uz,\quad \beta=a^3z-ma^2-ba,\qquad
 t=z(x^2-z^2)+2z(cx-\lambda z)+vz-mx.
\]
There is no polynomial \(g\) of degree at most \(d\) with
\[
 J(g,t)=g_x t_z-g_z t_x=a\psi(\beta)-C.                 \tag{1}
\]

This is an algebraic statement independent of any existence or
classification theorem for Keller maps. In particular \(v\) is free,
and we impose no nonvanishing assumptions on \(c,\lambda\) or \(u\).

### The triangular calculation

Write \(t_i,g_i\) for the homogeneous pieces of degree \(i\).
For \(w=0,\ldots,5\) put \(k=d-w\). In degree \(k+1\), subtract
\(J(g_{k+1},t_2)+J(g_{k+2},t_1)\) from the right side of (1), with
pieces above \(d\) zero. The remaining target must be \(J(g_k,t_3)\).
For a monomial \(x^i z^{k-i}\) this operator has coefficients
\(3i-2k\) at \(x\)-degree \(i+1\) and \(-3i\) at \(i-1\).
Thus descending elimination determines the coefficients successively,
leaving a condition at \(x\)-degree zero. If \(3\mid k\) there is one
additional condition at \(2k/3+1\). Set the free coefficient at
\(2k/3\) to zero. This is legitimate for a putative solution by
subtracting a multiple of \(t^{k/3}\), whose leading form has that
coefficient one. This subtraction preserves (1) and every higher piece.

Let \(h=[T^{e-1}]\psi(T)\). The right side in these six degrees
contains precisely the terms
\[
 {e-j\choose r}{e-j-r\choose s}\,
 h^j(-m)^r(-b)^s a^{n-3j-r-2s}z^{e-j-r-s},
 \quad 4j+2r+3s=w,\quad r+s\le e-j
\]
for nonnegative \(j,r,s\). Indeed the coefficient of \(\beta^{e-j}\)
first enters at weight \(4j\), so only \(j=0,1\) occur. The constant
term has weight \(d+1\).

At weight zero the single remaining condition, made monic, is
\(f(u)=0\), of degree \(n\). At even \(e\) it has a simple factor
\(u\), treated separately below. Let \(F=f/u\) in these cases and
\(F=f\) otherwise. Compute in \(\mathbb Q[u]/(F)\). A unit in this
ring is nonzero at **every** complex root of \(F\). No irreducibility,
squarefreeness or numerical root isolation is needed.

1. At weight one the condition is linear homogeneous in \(c,\lambda\)
   with unit coefficient of \(\lambda\). At weight two there are two
   affine conditions on \(v,m\) with unit determinant. Their matrix
   is independent of \(c,\lambda\), since \(v,m\) act only on
   \(g_d\) or the first correction of \(\beta^e\). The remaining
   terms are homogeneous quadratic in \(c,\lambda\).
2. If \(c=0\) this forces \(\lambda=v=m=0\). Then \(dt\) vanishes
   at the origin, contradicting (1). Otherwise scale to \(c=1\).
   Explicitly replace \(x,z\) by \(cx,cz\), divide \(t,g\) by
   \(c^3,c^d\), divide \(m,v,b,C\) by \(c^2,c^2,c^3,c^{d+1}\)
   respectively, and use \(c^{-4e}\psi(c^4T)\).
3. Solve the first two layers, then the single affine equations in
   \(b\) at weight three and \(h\) at weight four. Both coefficients
   are units. At weight five **each** of the two remaining conditions
   has unit left side when written with right side zero. This contradicts
   (1) at every nonzero root.

The exact calculations in these steps are given by
[the checker](verify_orevkov_series.py). It obtains the affine columns
by differences at zero and one, checks every inverse by multiplication,
and substitutes every solved layer back into its homogeneous equation.
The determinants and residuals are tested over the rationals. Run
from the repository root with Python 3.12 and python-flint 0.9.0.

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_orevkov_series.py
~~~

| \(e\) | \(9e\) | \(\deg F\) | \(u=0\) root | Unit residuals at weight five |
|---:|---:|---:|:---:|---:|
| 2 | 18 | 6 | yes | 2 |
| 5 | 45 | 16 | no | 2 |
| 8 | 72 | 24 | yes | 2 |
| 11 | 99 | 34 | no | 2 |
| 14 | 126 | 42 | yes | 2 |
| 17 | 153 | 52 | no | 2 |

### The zero root

At \(u=0\) the first condition is a nonzero multiple of \(c\).
With \(c=0\) the weight-two matrix remains invertible and the solution
has \(m=0\) at \(\lambda=1\), as checked over \(\mathbb Q\).
Homogeneity gives \(m=0\) for all \(\lambda\), including zero.
The rest is the parity argument of [II, Lemma 6.1 and Proposition
6.5](sources/adachi-2612.01005v1.pdf), included to make its scope clear.

Now \(t\) is even in \(x\), and \(\beta=x^3z-bx\) is odd. The even
part of (1) has left side \(J(g_{\rm odd},t)\) and right side
\(x\psi_{\rm odd}(\beta)-C\). In particular \(g_{\rm odd}\ne0\).
Its top form \(G\) of degree \(k\ge1\) has nonzero Jacobian with
\(t_3\) since the only possible kernel is spanned by the even form
\(t_3^{k/3}\), by the elimination above. So the right side must have
degree at least two. If \(j\) is the highest odd exponent of \(\psi\)
with nonzero coefficient, then \(k=4j\) and \(J(G,t_3)\) is a nonzero
multiple of \(x^{3j+1}z^j\). This is impossible. In descending
elimination at even \(x\)-degrees, the targeted row \(3j+1\) forces
a nonzero odd coefficient of \(G\), and each lower even row forces
another nonzero odd coefficient down to degree one. Indeed \(3i-2k\)
never vanishes for odd \(i\). Row zero then fails. This finishes
the proof.

## Uniform obstruction

**Theorem (all positive indices).** For every integer \(e>0\),
equation (1) is impossible with \(g\in\mathbb C[x,z]\) of arbitrary
degree, \(C\ne0\) and \(\psi\) monic of degree \(e\). No other scalar
is constrained. Keep \(d=4e,\ n=3e+1\).

The proof uses weight zero alone for multiples of three. It treats
the two remaining residue classes together up to weight two.
At weights one and two, respectively, two independent residues become
available in the two classes. In the second class we use one more
weight than in the finite calculation, eliminating a coefficient by
minors so that its pivot need never be assumed nonzero.

### Necessary conditions from a differential

Put \(y=x/z,\ s=1/z,\ L=y-u,\ D=y^2-1,\ \delta=u^2-1,\ V=v-um\).
Then \(t=z^3 P,\ \beta=z^4 Q\), where
\[
 P=D+2s(cy-\lambda)+s^2(V-mL),\qquad Q=L^3-ms^2 L^2-bs^3 L.
\]
Use \(w=0\) for \(3\mid e\), \(0\le w\le3\) for \(e\equiv1\pmod3\) and \(0\le w\le6\)
for \(e\equiv2\pmod3\). Write \(w=3l+r,\ 0\le r<3\) and set
\[
 A=A_r=1+(4e-r)/3,\qquad \alpha=A-l,\qquad
 R=L(Q^e+h s^4 Q^{e-1}),\qquad h=[T^{e-1}]\psi(T).
\]
The coefficient
\[
                   [s^w]\, R P^{-\alpha}                         \tag{2}
\]
must be the \(y\)-derivative of an element of
\(D^{-A}\mathbb C[y,1/D]\). Indeed
\[
 d(g t^{-\alpha}\,dt)=J(g,t)t^{-\alpha}\,dx\wedge dz,\qquad
 dx\wedge dz=z\,dy\wedge dz .
\]
Expand formally at \(z=\infty\), differentiating the symbol \(D^{-A}\)
by the power rule. All powers of \(z\) are integral since \(3\alpha\)
is an integer. The coefficient of \(z^{-1}dy\wedge dz\) on the left
comes solely from the \(y\)-derivative, since a Laurent derivative
in \(z\) has zero residue. On the right the initial power is
\(4e+2-3\alpha=w-1\). Terms omitted from \(R\) enter at weight
at least eight or at \(4e+1\) for the constant \(-C\). Both exceed
the weights used, including when \(e=1\). This proves the assertion.
Only finiteness of the positive powers in the Laurent expansion was
needed from polynomiality of \(g\).

### Functionals and their ranks

For integral \(A\), use both residues \(I_B(F)\) of \(F D^{-B}dy\)
at \(y=1,-1\), separately, for \(B\in A+\mathbb Z\).
For nonintegral \(A\), first put \(I_A(1)=1\) and define the
functional on polynomials by
\[
 I_A(D F'+2(1-A)yF)=0.                                      \tag{3}
\]
Taking \(F=y^k\) determines the next moment since \(k+2-2A\ne0\).
Odd moments vanish and every even moment is nonzero. Extend by
\[
 2B I_{B+1}(F)= I_B(yF'+(1-2B)F),\qquad B=A,A+1,\ldots .    \tag{4}
\]
Indeed (3) at \(B\) applied to \(yF\) gives
\(I_{B+1}(DF)=I_B(F)\). Now
\(I_{B+1}(DF'-2ByF)=-I_B(DF'+2(1-B)yF)=0\), proving (3)
at the next exponent. Thus this gives a consistent functional on
the indicated space, killing every derivative there by writing the
primitive as \(F D^{1-B}\) with \(B\) sufficiently large. Lower
indices use multiplication by \(D\). Residues satisfy the same
relations by differentiation. Consequently (2) evaluates to zero
for every functional of its class.

Write \(M_k=I_A(L^k)\), \(X_r=M_n,\ Y_r=M_{n-1}\). Equation (3)
becomes
\[
 (k+2-2A)M_{k+1}+2u(k+1-A)M_k+k\delta M_{k-1}=0,             \tag{5}
\]
where the last term is absent at zero. Weight zero requires \(X_0=0\).

First exclude \(u=\pm1\). For nonintegral \(A_0\), (5) propagates a
nonzero value from \(M_0=1\) at every step. For integral \(A_0\),
the weight-zero integrand is
\((y-u)^{5e/3}(y+u)^{-1-4e/3}\). Its residue at \(-u\) is
\({5e/3\choose 4e/3}(-2u)^{e/3}\ne0\). Thus \(\delta\ne0\).

For the integral class \(r\equiv e\pmod3\) the two residue vectors
span \(\mathbb C^2\). At powers \(2A-2,2A-1\) the sums of the two
residues are respectively zero and one by the coefficient at infinity.
At power \(2A-2\) the residue at \(+1\) is
\[
 2^{1-2A}{2A-2\choose A-1}(1-u^2)^{A-1}\ne0
\]
by substituting \((y-1)/(y+1)\) as local parameter. This proves
independence there. Since \(n\ge2A-1\), the steps of (5) from
\(k=2A-1\) to \(n-1\) are invertible and preserve independence. If \(3\mid e\) this
contradicts the vanishing of \(X_0\) for both residues. This includes,
for instance, \(e=3\) with \(A_0=5,\ n=10\) and initial powers
eight and nine.

Henceforth \(3\nmid e\). For either nonintegral class the vector
\((X_r,Y_r)\) is nonzero, since two successive zeros would propagate
back to \(M_0\). Scale the class-zero functional to \(Y_0=1\).

### The coefficient rule

For the given class abbreviate
\(T(j,t)=(A)_t I_{A+t}(L^{n+j})\), where \((A)_0=1\) and
\((A)_{t+1}=(A+t)(A)_t\), also for negative shifts used below.
Here the second argument is an integer shift. With \(k=n+j\),
(4) and multiplication by \(D=L^2+2uL+\delta\) give
\[
\begin{aligned}
 2T(j,t+1)&=(k+1-2A-2t)T(j,t)+kuT(j-1,t),\\
 (A+t)T(j,t)&=T(j+2,t+1)+2uT(j+1,t+1)+\delta T(j,t+1).
\end{aligned}                                                    \tag{6}
\]
The first formula moves up from zero, the second down. At shift zero
use (5) from \(X_r,Y_r\), dividing only by \(k\delta\) going
backwards and \(k+2-2A\) for \(k\ge n\) going forwards.

For nonnegative \(j,i,s',p,q\) with \(j\le1\) and
\(4j+2i+3s'+p+2q=w\), expand
\[
 {e-j\choose i}{e-j-i\choose s'}h^j(-m)^i(-b)^{s'}
 \frac{(-2)^p(-1)^q}{p!q!}
 L^{n-3j-i-2s'}(cL+uc-\lambda)^p(V-mL)^q.                     \tag{7}
\]
Terms with \(i+s'>e-j\) count as zero. Replace each \(L^{n+a}\)
by \(T(a,p+q-l)\) and sum over all choices. The result must vanish.
Indeed expanding \(P^{-\alpha}\) introduces
\((A-l)_{p+q}\) and the exponent \(A-l+p+q\) on the denominator.
Multiplication by the common nonzero factor \((A)_{-l}\) gives (7)
with exactly the substitution above.

### Exceptional parameters and the first class

At weight one, applying (5) to eliminate \(M_{n+1}\) gives
\[
             (e+2)\lambda X_1+3n(u\lambda-c)Y_1=0.            \tag{8}
\]
If \(u=0\), weight zero forces \(n\) odd. Then either \(X_1=0\)
and \(Y_1\ne0\) by parity, or the two vectors span, so \(c=0\).
At weight two choose the functional killing odd powers of \(y\).
For integral \(A_2\) this is the difference of the residues, nonzero
on \(y^{n-1}\) by independence. The terms in \(v,\lambda^2\) vanish,
leaving
\[
 m\{-eI_{A_2}(y^{n-1})+A_2 I_{A_2+1}(y^{n+1})\}
   =m(n/2-e) I_{A_2}(y^{n-1})=0
\]
by differentiating \(y^nD^{-A_2}\). Thus \(m=0\), and the parity
argument in [The zero root](#the-zero-root) applies without any
restriction on \(e\).

Take \(u\ne0\). At weight three the coefficient of \(b\) is
\(-eT(-2,-1)=-2eu/(n-1)\) by (5) at \(k=n-1\) and (6) in
class zero. If \(e\equiv1\pmod3\), (8) gives \(c=\lambda=0\)
by the two residues. The only weight-three term left forces \(b=0\).
Under simultaneous negation of \(x,z\), \(t\) is now odd and
\(\beta\) even. The odd part of \(g\) in total degree must have
Jacobian \(-C\) with \(t\). If its top degree \(k\) lies in the
kernel described in the triangular calculation, subtract the matching
multiple of \(t^{k/3}\), which is odd. Descent ends at zero or with
a Jacobian of degree \(k+1\ge2\). Neither is a nonzero constant.

### Elimination in the second class

Let \(e\equiv2\pmod3,\ u\delta\ne0\). Use (7) over the rational
function field with indeterminates \(e,u\), keeping the two moment
coordinates of classes one and two separate. The following arithmetic
claims are verified by [the exact checker](verify_orevkov_uniform.py).
Each condition is cleared of its denominator and made monic in
lexicographic order \(e,u,c,\lambda,V,m,b,h,X,Y\). Every denominator
introduced is checked to have only nonzero constant factors, powers of
\(u,u-1,u+1\), and linear factors in \(e\) nonvanishing for \(e\ge2\).

1. At weight two both coefficients of \(X_2,Y_2\) must vanish.
   They are affine in \(V,m\) with determinant proportional to
   \((e+1)(e+4)\delta^2\). Solving gives quadratic forms in
   \(c,\lambda\), in particular
   \[
        m=\frac{n}{3\delta}\{u(c^2+\lambda^2)-2c\lambda\}.
   \]
   If both \(c,\lambda\) vanish then \(V=m=v=0\), so \(dt=0\)
   at the origin where the right side of (1) is \(-C\). Hence
   \([c:\lambda]\) is a projective point. Solve weight three for
   \(b\) using the nonzero coefficient found above.
2. Form four rows \(A',B',C',D'\) as follows. The first is the
   determinant of the weight-one and weight-four coefficient rows
   in \(X_1,Y_1\), since they kill the same nonzero vector. The
   next two are the coefficients of \(X_2,Y_2\) at weight five.
   The last is weight six with \(X_0=0,Y_0=1\). Substitute the
   solutions for \(V,m,b\). Each resulting row is \(f+ah=0\).
   Form the minors \(f_i a_j-f_j a_i\) for the row pairs
   \(AB,AC,BC,BD\), dropping primes on the labels. This imposes
   necessary equations even when some or all \(a_i\) vanish.
3. The four minors are homogeneous in \(c,\lambda\) of degrees
   \(6,6,6,7\), each with full degree in \(c\). Put \(\lambda=1\)
   and take the two resultants in \(c\) of \((AB,AC)\) and
   \((BC,BD)\) with those fixed degrees. Both must vanish. If
   \(\lambda=0\) the leading coefficients in each pair both vanish,
   which also kills the Sylvester determinant. No specialized degree
   is used to discard this point.
4. In simplifying the substitutions, minors and resultants discard
   only nonzero constants and factors from the list
   \[
          u,\ u-1,\ u+1,\ e,\ e+1,\ e+2,\ e+4,\ 3e-1,\ 3e+1 .
   \]
   The first remaining resultant factors into two polynomials in
   \(e,U=u^2\) of bidegrees \((6,6),(39,21)\). The second has
   bidegrees \((9,5),(55,28)\) for its factors. The checker multiplies
   the factors back. A solution must give a common \(U\) for one
   of the four cross pairs at the **same** \(e\). We use only this
   necessary direction, so extra roots introduced by the minors
   or resultants cause no problem.

At \(e=2\), (5) with \(A_0=11/3\) makes the weight-zero condition
proportional to
\(u(13u^6-63u^4+135u^2-405)\). After removal of \(u\) the gcd in
\(\mathbb Q[u]\) with the first remaining resultant specialized
at two is constant.

For the other indices take a pair \(G,H\) from step 4, clearing
rational constants. Its resultant \(W(e)=\operatorname{Res}_U(G,H)\)
has integer coefficients and degree at most
\[
      d_*=(\deg_e G)(\deg_U H)+(\deg_e H)(\deg_U G)
\]
by the two blocks of the Sylvester matrix. The following table gives
the start \(s_0\) used in each exact calculation.

| Bidegree of \(G\) | Bidegree of \(H\) | \(d_*\) | \(s_0\) | Nonzero forward differences including order 0 |
|---|---|---:|---:|---:|
| (6,6) | (9,5) | 84 | 5 | 85 |
| (6,6) | (55,28) | 498 | 182 | 479 |
| (39,21) | (9,5) | 384 | 22 | 385 |
| (39,21) | (55,28) | 2247 | 354 | 2102 |

The checker computes the integer resultants at every integer from
\(5\) to \(s_0+d_*\), verifying preservation of both \(U\)-degrees
at each evaluation. The values below \(s_0\) and at \(s_0\) are
nonzero. All nonzero entries \(\Delta^j W(s_0)\), \(0\le j\le d_*\),
have the same sign as \(W(s_0)\), where \(\Delta W(i)=W(i+1)-W(i)\).
For an integer \(a\ge0\), expanding the shift \((1+\Delta)^a\)
and using \(\Delta^{d_*+1} W=0\) gives
\[
         W(s_0+a)=\sum_{j=0}^{d_*}{a\choose j}\Delta^j W(s_0).
\]
The term of order zero is nonzero and the others cannot cancel it.
Thus no cross pair has a common root for **any integer** \(e\ge5\).
This exhausts the second class and proves the theorem.

The internal run with Python 3.12 and python-flint 0.9.0 returned
the four rows above and a constant gcd at two. As a control, the
checker also computes (2) directly at two for three parameter tuples
per weight, using ordinary powers of \(y\) and the two local Laurent
expansions when applicable. It compares with (7) up to a common
nonzero scale per functional and weight. It rejects a denominator
\(e-20\) and the pair \(U-e,U-20\) with a planted common root.
These controls test the implementation separately from the degree
and sign argument.

### Symbolic cross-check

For a separate check of all six rows used in the second class, keep
\(e\) indeterminate. In (2) substitute \(LDs\) for \(s\) before
extracting the coefficient. After restoring the factor \((LD)^{-w}\)
the result is \(L^{n-w}D^{-\alpha-w}F\), where
\[
\begin{aligned}
 P_*&=1+2L(c(L+u)-\lambda)s+L^2 D(V-mL)s^2,\\
 Q_*&=1-mLD^2s^2-bLD^3s^3,\\
 F&=[s^w]P_*^{-\alpha}(Q_*^e+hLD^4s^4Q_*^{e-1}).
\end{aligned}
\]
Compute powers by \(B(B^a)'=aB'B^a\) in \(s\). With the same
prefactor remove multiples of
\[
 L^j\{(n-w+1+j)D+(1-\alpha-w)L D'\},
\]
now differentiating in \(L\). The product with the prefactor is
the derivative of \(L^{n-w+1+j}D^{1-\alpha-w}\). With
\(k=w-\lfloor w/3\rfloor\), reduce \(F,L^wD^k,L^{w-1}D^k\) by
increasing \(j\) from zero through the common maximal degree minus
two. Each pivot \((n-w+1+j)\delta\) is nonzero for the admissible
parameters. This leaves two coefficients per polynomial at a common
scale. The last two pairs represent \(X_r,Y_r\) under evaluation.
The checker verifies their determinant is invertible on this domain,
expresses the first pair in this basis, and sets \(X_0=0,Y_0=1\)
in class zero. In each weight it divides the two answers by their
polynomial gcd and checks that both quotients have only nonvanishing
factors. This comparison uses neither the shifted recurrence (6)
nor the binomial expansion (7) to construct the second answer.

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_orevkov_uniform.py
~~~

## Transfer to Orevkov maps

Use [Adachi I, Definition 1.1](sources/adachi-2612.00809v3.pdf).
The complex plane Keller map is noninjective, its branch curve has one
place at infinity with two characteristic pairs, it has one dicritical
component, and the specified boundary curve \(L_1\) is unsplit.
By Corollary 7.10(a) it suffices, under the first conditions, to
find a boundary component on a smooth projective compactification of
the range with exactly one curve above it in the normalization.
The [six-sheet boundary budget](SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md)
alone does not supply these hypotheses.

* **Small degree.** By I, §9 and Appendix A, degree \(N\le9\) forces
  \(N=9\) and the data \(\mathfrak S(1)\). By Theorem 8.1(c) and
  Proposition 8.2 the component degrees in suitable coordinates are
  \(64,48\). The retained plane theorem through degree 104 excludes
  these. Alternatively use [II, Theorem 1.1](sources/adachi-2612.01005v1.pdf)
  at \(e=1\), or the series exclusion below together with the small
  enumeration. This gives ten as a first conditional lower bound.
  The [small profiles](OREVKOV_SMALL_BOUNDARY_DATA.md#implications-for-maps)
  raise it to fifteen under the full boundary input of I.
  The [integer enumeration](OREVKOV_SMALL_BOUNDARY_DATA.md)
  also follows from a separate divisor calculation. The boundary
  theorem giving the integer system remains a preprint input.
  We have not replayed the author's Lean development.
* **Series.** Use the full data \(\mathfrak S(e)\) of II, Definition
  3.1, with \(e>0,\ 3\nmid e,\ N=9e\). The degree alone does not
  specify the data. The [series reduction](OREVKOV_BOUNDARY_REDUCTION.md)
  gives (1) directly. Thus the uniform theorem excludes every such
  datum. The lower bound \(N\ge180\) on this empty domain has no
  surviving cases. There is also a fallback argument for this bound.
  The reduction and the six finite obstructions rule out the six
  indices congruent to two below twenty. II, Theorem 1.1 would
  remove the first residue class.
* **Comparison with the preprint.** In II the chain of results is
  Proposition 3.7, Theorem 4.3, Lemmas 5.4 and 5.5, Proposition 5.7
  and (5.5)–(6.1), before the residue restriction. With
  \(z=\rho,\ x=\alpha+y_0\rho,\ u=y_0,\ c=c_1,\ m=\mu_3,\ b=\mu_2,\)
  \(C=c_0,\ s=q_1+q_2\), the coefficient is
  \(v=c_1^2-\lambda^2-s/2\). Indeed substituting
  \(x+c\pm(z+\lambda)\) for the two affine coordinates in (5.1)
  gives our \(t\) minus \(mc+s\lambda/2\). The checker expands this
  identity, including the constant. The change from \((\alpha,\rho)\)
  to \((x,z)\) has determinant one. Drop the constant and divide
  \(g\) by \(2\varepsilon\), which is nonzero.
* **Intermediate models.** For **every** \(e>0\), the
  [elliptic reduction](OREVKOV_BOUNDARY_REDUCTION.md#from-the-elliptic-surface-to-the-polynomial)
  and the uniform obstruction exclude (Cf1)–(Cf5) together with
  the single intersection point and multiplicity in (Cf6) of
  [II, Definition 4.1](sources/adachi-2612.01005v1.pdf). Rationality
  of the projective normalization need not be assumed. In particular
  the full six conditions are impossible. The
  [eleven-curve lemma](OREVKOV_BOUNDARY_REDUCTION.md#from-eleven-boundary-curves-to-the-elliptic-surface)
  therefore excludes any Keller pair on the affine plane with
  (A1)–(A4) of II, Definition 3.6. This also excludes the series
  by the boundary lemma. To extend this to other data as in II,
  §7(b), one must still obtain the requisite geometry, including
  the pole orders and the specified germ. A fiber of type
  \(\mathrm{IV}^*\) alone is insufficient.
* **Local tests.** [III, Theorem 1.1](sources/adachi-2612.01330v1.pdf)
  excludes three precise tuples \((N,n,d_H,\Gamma_D)\). They are
  \((16,5,3,\langle6,9,5\rangle)\), \((21,5,2,\langle8,12,7\rangle)\)
  and \((22,10,1,\langle4,6,3\rangle)\). The middle tuple gives
  component degrees \(72,108\) in suitable coordinates. Reversing this
  implication would require proving the boundary data for all remaining
  maps with those degrees.
* **Pencil test.** [IV, Theorems 1.1–1.3 and §6.4](sources/adachi-2612.01169v1.pdf)
  imposes three coprimality conditions and, for
  \(\tilde d'_1\in\{1,2\},\ d_H+n<\tilde d_D,\ d_\Lambda\ge2\),
  a comparison with the semigroup generated by \(d_\Lambda,\tilde d_2\).
  In the series \(\mathfrak S(e)\), \(d_\Lambda=1\), so that
  positive-genus obstruction does not apply.
