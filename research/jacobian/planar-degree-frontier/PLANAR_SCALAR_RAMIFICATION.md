# Ramification and the scalar moments in partial degrees (16,24)

**Theorem PlanarNonconstantScalarMoments.**
Consider a hypothetical noninvertible characteristic-zero planar
Keller pair of partial degrees \(16,24\). In the
[leading-root normalization](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#compatibility-between-different-high-roots),
the local scalar moments \(M_a\) cannot all be equal.
Equivalently the normalized scalar polynomials \(p_a\) cannot
all be identical. This holds for every root count. It allows
distinct scalings of the same scalar class.

**Proposition PlanarFrobeniusResidueTest.**
Let \(A\) be an algebraic monic representative of the squarefree
leading factor, up to affine change, with integral coefficients
and squarefree reduction at a chosen place over \(p=4021\).
Write \(r=2h=\deg A\), let \(q=p^8\), and use a finite field
\(k\) containing the reduced coefficients. In
\(D=k[y]/(A)\) put \(d=A'(y)\) and form the \(k\)-span \(V\)
of the iterates, including order zero, of
\[
  1,y,\ldots,y^{h-2}
       \qquad\text{under}\qquad
  \Phi(g)=d^{-6(q-1)/5} g^q .
\]
A Keller completion requires an element \(J\) of the annihilator
of \(V\) for the pairing
\[
                   (g,J)\longmapsto[y^{r-1}](gJ\bmod A)
\]
after extension to the algebraic closure, such that

* \(J\) is a unit in the extended algebra,
* \(dJ^5\) is nonconstant there,
* \((dJ^5)^{17(p-1)}\) is constant there.

In particular full rank excludes the configuration. In
codimension one it suffices to check a single generator of the
annihilator, since all three requirements are invariant under
nonzero scalar multiplication. This test takes place in the
coefficient algebra and applies even when all derivatives are
in a single fifth-power class.

**Theorem PlanarTenRootExclusion.**
A noninvertible characteristic-zero planar Keller pair of partial
degrees \(16,24\) cannot have \(r=10\). The 235 possible axial
classes all fail the Frobenius test. Together with the
[exclusions through eight roots](PLANAR_AXIAL_TREE_CLASSES.md),
this forces even \(r\ge12\) and geometric degree \(21r\ge252\).

**Corollary PlanarPartialTwentyFourCutoffOneThousandEight.**
Over a field of characteristic zero a planar Keller pair with
both partial degrees at most \(24\) in the same variable is
invertible when each degree-\(24\) member has leading coefficient
of degree strictly below \(1008\) in the other variable. The same
condition using differential order gives generation for a pair
in the first Weyl algebra with nonzero scalar commutator.

## Normalization of the moments

Use the [five simple lifts at 4021](PLANAR_TWO_ROOT_LAURENT_MATCHING.md#matching-the-middle-coefficient)
and the [scalar scaling formulas](PLANAR_DERIVATIVE_CLASSES.md#the-field-of-the-moment-ratios).
The five representatives have
\(p_i(z)=E_i(z^2)\), \(q_i(z)=zF_i(z^2)/f_i\) with
\(f_i=[t^{10}]F_i\). The field \(N\) of all their coefficients
embeds into \(\mathbb Q_p\). At root \(a\) the moment and scalar
bracket are \(\delta_a^{21}m_i\) and \(2\delta_a^{17}/f_i\),
where \(m_i\) is the moment of this representative.
The latter bracket is common to all roots.
In the order of the five lifts the residues of \(m_i\) and
\(m_i^{17} f_i^{21}\) are
\[
\begin{array}{c|rrrrr}
 m_i&1782&3364&3757&3592&284\\
 m_i^{17}f_i^{21}&3650&2179&3379&1922&3836 .
\end{array}
\]
Indeed \(m_i=2[t^6](t (F_i/f_i)^2 E_i'\bmod E_i)\)
by interpolation. These entries are checked in the
[arithmetic replay](verify_scalar_ramification.py).

Fix a base root \(a_0\). The ratios \(\mu_a=M_a/M_{a_0}\)
are algebraic and units at this place. The reductions of their
seventeenth powers are the corresponding
quotients of entries in the second row, by the common bracket.
In particular
\(\bar\mu_a^{17}\in\mathbb F_p^\times\). Since
\(17\mid 1+p+\cdots+p^7\), all \(\bar\mu_a\) lie in
\(\mathbb F_q^\times\). The fifth powers of the second row are
\(1968,1316,1547,2409,3089\), respectively. Thus
\(\bar\mu_a^5=1\) requires the same class as at \(a_0\).
Then \(\delta_a/\delta_{a_0}\in\mu_{17}\). Its power
\(5\cdot21\) reduces to one only if this ratio is one, since
this exponent is prime to seventeen and reduction is injective
on the seventeenth roots of unity. We have proved
\[
          \bar\mu_a^5=1\quad\Longrightarrow\quad
          p_a=p_{a_0},\quad q_a=q_{a_0},\quad \mu_a=1 .
\]
Conversely identical \(p_a\)
give identical \(q_a\) by the common bracket, since a difference
would be proportional to \(p_a^{3/2}\) and \(p_a\) has simple
roots. This also proves the stated equivalence for equality
of moments in characteristic zero.

## A single function on the double cover

Suppose now all moments agree. Work over an algebraically closed
field. By [residue interpolation](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#compatibility-between-different-high-roots)
there is a polynomial \(T(y)\) of degree at most \(h\) with
\(T(a)=C_a\ne0\) at each root. Write \(P_i=[x^i]P\), so
\(P_{16}=A^{56}\), and put
\[
          G=-A^4 P_{15}/(16P_{16}),\qquad H=G+T/8.
\]
At each root use \(u=A,\ t=xu^4\). The polynomial \(u^8P\)
in \(t\) has regular coefficients and reduces to
\(t^2(t-C_a)^{14}\). Its coefficient of \(t^{15}\) is
\(-16G\). Hence \(G\) is polynomial, \(G(a)=7C_a/8\), and
\(H(a)=C_a\). The opposite chart of the
[leading-root theorem](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#the-remaining-cover-and-the-degree)
has \(x=g(1/y)+y^{-7h}Z\), with both outputs regular at infinity
and the leading coefficient of \(P\) in \(Z\) a unit there.
Its next coefficient divided by the leading one is
\(16 y^{7h}(g-G/A^4)\). Thus \(H-A^4g=O(y^h)\).

On the smooth complete double cover \(S^2=A(y)\), take
\[
                   x=(H+S z)/S^8,\qquad \eta=T/S.
\]
The two substituted outputs, still denoted by \(P,Q\), are
polynomials in \(z\), with coefficients regular away from
the branch points. Indeed at either point above infinity
the opposite coordinate \(Z\) is bounded coefficientwise.
At the point over \(a\) take local parameter \(w=S/C_a\).
The Jacobian is
\[
 J_{z,w}(P,Q)=\frac{2\kappa}{C_a^5 d_a}w^{-6}
       \left(1-\frac{C_a^2 A''(a)}{d_a^2} w^2+O(w^4)\right),
       \qquad d_a=A'(a),\quad\kappa=J_{x,y}(P,Q).
\]
Here \(\eta=w^{-1}+(C_a T'(a)/d_a)w+O(w^3)\).
At this point the local scalar expansion has the form
\[
            P=w^{-2}p+w^{-1}U_a+V_a+O(w),\qquad
            Q=w^{-3}q+O(w^{-2})
\]
with \(p,q\) independent of \(a\). Indeed
\((t-C_a)/S=z+O(S)\). The parity and degree bounds at
orders zero, one and two relative to the leading terms follow
by substituting \(H+S z\) into the regular polynomials
\(S^{16}P,S^{24}Q\) in \(t\). In particular
\([z^{15}]P=2\eta\) and \([z^{16}]P=1\).

The even part in \(S\) of \(P\) minus \(\eta^2p\) now has no
poles and so is one polynomial in \(z\) with constant coefficients.
In particular the polynomials
\[
                    V_a-2(C_a T'(a)/d_a)p                    \tag{2}
\]
all agree. Apply the [two correction equations](PLANAR_TWO_ROOT_LAURENT_MATCHING.md#two-correction-equations)
with \(5\gamma^2\) there replaced by \(C_a^2 A''(a)/d_a^2\).
Only the Jacobian coefficient of relative order two uses this
parameter, and the calculation also allows it to be zero.
In that notation \(U_a\) is determined by the single scalar
\(b_a\). The coefficients of (2) in degrees \(2,4,\ldots,14\)
are
\[
               L_0+b_a L_1+b_a^2 L_2+l_a L_3+s_a L_4 ,
\]
where \(L_4\) is proportional to the coefficient vector of
\(p\), so both scalar corrections proportional to \(p\)
are absorbed by \(s_a\). The [diagonal rank test](PLANAR_TWO_ROOT_LAURENT_MATCHING.md#matching-the-middle-coefficient)
makes \(L_1,L_2,L_3,L_4\) independent. To use its gauge
one may simultaneously replace \(z\) by \(\lambda z\), divide
the two outputs by \(\lambda^{16},\lambda^{24}\), and replace
\(\eta,w\) by \(\eta/\lambda,\lambda w\) in the expansions.
This normalizes the common monic scalar pair without affecting
the equality in (2). Thus \(b_a\) is independent of \(a\).
It follows that \(U_a=U_*\) is independent of \(a\) too.

The remaining principal parts cancel in \(P-\eta^2 p-\eta U_*\).
Consequently \(P\) is a polynomial in \(z,\eta\) over the
constant field. Now \(\eta\) has exactly \(r\) simple poles,
at the branch points, and the double cover has genus \(h-1\).
Riemann–Hurwitz gives total ramification \(3r-4\) for \(\eta\).
The two points above infinity account for at most \(2r-2\).
For \(r>2\) there is a ramification point over a finite \(y\)
where \(A\ne0\). At that point \(P_y|_z=0\) for every \(z\).
The monic degree-sixteen polynomial in \(z\) has a critical
point, where the full bracket vanishes, contradicting
\(J_{z,y}(P,Q)=\kappa/S^7\). The
[two-root theorem](PLANAR_TWO_ROOT_LAURENT_MATCHING.md)
already excludes \(r=2\). This proves the theorem.

## Frobenius on the residue equations

Normalize the coefficients of the Keller pair using the chosen
representative \(A\). All required ratios are algebraic even
when the original coefficients are transcendental. Extend the
chosen place to include the normalized scalar data and fifth
roots. The normalized ratios \(c_a=C_a/C_{a_0}\) are units,
since \(c_a^5=d_{a_0}/d_a\). The scalar field \(N\) is Galois,
so the moment calculation applies for every extension of the
chosen place. Omit bars in the residue field. The moment
equations give the functional
\[
              g\longmapsto\sum_a g(a)c_a\mu_a/d_a
\]
vanishing on the starting monomials. Raising a vanishing sum
to \(q\) and using \(\mu_a^q=\mu_a\) multiplies the weight
\(c_a/d_a\) by \(d_{a_0}^{(q-1)/5}d_a^{-6(q-1)/5}\).
The common first factor cancels. This proves vanishing on
the entire span \(V\).

By interpolation the functional is the stated pairing with
the unique polynomial \(J\) of degree below \(r\) satisfying
\(J(a)=c_a\mu_a\). The pairing is nonsingular, as can also be
seen by taking the highest nonzero coefficient of each test
polynomial to degree \(r-1\) by a monomial. The polynomial \(J\)
is a unit modulo \(A\), and \(d_a J(a)^5=d_{a_0}\mu_a^5\).
Its seventeenth power has all value ratios in \(\mathbb F_p\).
If \(dJ^5\) were constant, all \(\mu_a^5\) would equal one,
contrary to the theorem and the reduction check above. This
proves the test.

## The ten-root passport

We use the [axial tree correspondence and lifting criterion](PLANAR_AXIAL_TREE_CLASSES.md#counting-the-axial-covers)
with \(r=10\), \(m=25\), \(n=34\). In the notation of
[Pakovich and Zvonkin, Proposition 1.4](../../foundations/extended-geometry/sources/pakovich-zvonkin-1509.07973v2.pdf)
the two partitions are \(2^{25},5^{10}\), with gcd one and
\(25+10\le51\). The degree of \(U^2-A^5\) is sixteen.
After the suppression described in the tree correspondence
we count plane trees on ten vertices of valence one, three
and five, with one marked cyclic gap at each trivalent vertex.
A cyclic order is oriented. A reflection is allowed only if
the resulting decorated plane tree is already isomorphic by
an order-preserving map.

The excess over valence one is eight, so the numbers of
five-valent and trivalent vertices are \((2,0),(1,2),(0,4)\).
The internal vertices, those of valence at least three, form
a tree. In the following count an end trivalent vertex has
three choices of gap relative to its internal edge. A trivalent
vertex on an oriented path with two distinguished internal
neighbors has **six** choices, from the two orders of the
neighbors relative to its leaf and the three gaps.

| Internal tree | Count | Justification |
|---|---:|---|
| Two five-valent vertices | 1 | Each has four indistinguishable leaves. |
| Path with five-valent middle vertex | 18 | Four cyclic distances between ordered internal edges and three choices at each end, divided by two for exchanging the ends. |
| Path with five-valent end vertex | 18 | The different ends distinguish the neighbors of the middle vertex, giving \(6\cdot3\). |
| Four trivalent vertices on a path | 171 | \(3^2 6^2\) choices on an oriented path. Reversal fixes \(3\cdot6\) assignments, giving \((324+18)/2\). |
| Four trivalent vertices forming a star | 27 | The marked central gap orders the three ends, each with three choices. |

In the second row an exchange fixing the data would require
equal distances in a cycle of length five. In the fourth row
the first end and first internal decoration determine their
opposites under reversal. The sum is \(235\). A second count
in the checker roots each tree at an ordinary leaf and lists
the cyclic neighbors at each subsequent vertex starting after
the parent. It takes the least encoding over all choices of
root leaf. The resulting 235 codes have 216 with a unique
minimizing leaf and 19 with two.

## Exhaustion and the Frobenius ranks

Take \(A=y^{10}H(1/y)\) with
\(H(t)=1+t^2+\sum_{j=3}^{10}a_jt^j\).
The [finite checker](verify_scalar_ramification.py) gives
representatives in this gauge. As before we prove completeness
by attaining the tree count. The required equations are
\[
         [t^i]H^{5/2}=0\quad(26\le i\le33),\qquad
         [t^{34}]H^{5/2}\ne0 .                                  \tag{3}
\]
The checker uses the [axial expansion and simple lift check](verify_axial_tree_classes.py)
to verify (3) and invertibility of its eight-by-eight Jacobian
in \(a_3,\ldots,a_{10}\). As in the previous lifting argument,
the Jacobian of the eight equalities has entries
\((5/2)[t^{i-j}]H^{3/2}\). Thus the given representatives lift
to characteristic zero over unramified extensions by successive
linear solves. With \(U\) the polynomial part of \(A^{5/2}\),
equation (3) gives \(2AU'-5A'U\) constant nonzero and the
specified degree of \(U^2-A^5\). These are genuine axial classes.

In the even family all odd \(a_j\) vanish and the parameter
\(c=a_4\) has nineteen distinct values. In the other family
the parameter \(b=a_3\) satisfies \(F(b^2)=0\), with \(F\)
of degree 216 and 432 distinct nonzero values of \(b\).
The coefficient lists in the checker specify both parameter
equations and every remaining coefficient in ascending order.
The even family uses polynomials in \(c\). The other family
uses polynomials in \(b^2\) with an additional factor \(b\)
on the odd coefficients. Between two centered monic members
with \(a_2=1\) only the change of sign of the argument is
possible. Thus distinct \(c\) in the even family and distinct
\(b^2\) in the other give at least \(19+216=235\) inequivalent
lifts, exhausting the upper bound. This also covers any axial
class initially presented over an arbitrary algebraically
closed characteristic-zero field by the embedding argument
of the tree correspondence.

Here are the ranks in the ten-dimensional coefficient algebra.
The parameter degrees are for \(c\) or \(b\), before identifying
signs. Each irreducible factor is checked in its own finite
field, so the remaining conjugates follow by Frobenius.

| Family | Parameter degree | Factors | Rank | Degree of \(\gcd(J,A)\) in codimension one |
|---|---:|---:|---:|---:|
| Even | 4 | 1 | 9 | 4 |
| Even | 15 | 1 | 10 | |
| Other | 2 | 2 | 9 | 3 |
| Other | 4 | 1 | 10 | |
| Other | 7 | 2 | 10 | |
| Other | 125 | 2 | 10 | |
| Other | 160 | 1 | 10 | |

For clarity the checker starts from \(1,y,y^2,y^3\)
and adjoins the next block of four iterates until reaching
full rank or until a whole block is dependent on earlier ones.
In the latter case the span is stable by semilinearity. When
the rank is nine it solves for a nonzero annihilating functional
by back substitution. The coefficient functional of degree
\(i\) is represented under the pairing by the polynomial
quotient of \(A\) by \(y^{i+1}\). Indeed its product by
\(y^j\) has coefficient one at degree nine for \(j=i\)
and zero for \(j<i\). For \(j>i\), reducing modulo \(A\)
leaves a polynomial of degree at most \(j-1\).
The checker also tests the resulting \(J\) against every
pivot directly.

Every row either leaves no nonzero functional or forces a
vanishing weight at a root. Both violate the proposition,
proving the ten-root exclusion. The
[partial-degree reduction and Weyl transfer](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#the-remaining-cover-and-the-degree)
give the corollary from \(84r\ge1008\). The first remaining
root count is twelve. The nonconstant moment requirement
applies at all larger counts too. The rank test uses a good
place as specified, and the table is confined to ten roots.

## Finding and checking the finite data

A useful way to generate the parameter lists starts with a
shorter system of weighted equations. In the formal expansion
at \(t=0\) put \(B=H^{5/2}\) with \(B(0)=1\) and
\[
                 R=H^5\sum_{j\ge0}\frac{34}{34+j}
                                      [t^j](H^{-7/2})t^j .
\]
Indeed \(U/A^{5/2}\), expressed in \(t=1/y\), has derivative
a nonzero constant times \(t^{33}H^{-7/2}\).
Expanding its square and using the degree-sixteen difference
shows that \(R\) modulo \(t^{34}\) is a constant multiple
of \(t^{16}(U^2-A^5)(1/t)\). Consequently \(R_{17},\ldots,R_{33}\)
vanish, where subscripts denote coefficients. One can generate
these equations by
\[
  (34+i)R_i=34 B_i+\sum_{j=2}^{\min(10,i)}
                       (6j-i-34)a_j R_{i-j},\qquad R_0=1 .
\]
This follows by differentiating \(R/H^5\).

For the search work modulo \(4021\) with \(a_2\) free and
weight \(j\) on \(a_j\). Use the equations on \(R\) and the
eight equalities of (3). A weighted standard basis with
division by \(a_2\) when possible, followed by setting
\(a_2=1\), gives a small affine system. Separate \(b=0\)
and \(b\ne0\), then eliminate to \(c\) and \(b\), respectively.
No assumption on the success of the saturation or elimination
is needed for verification.

Run `python3 verify_scalar_ramification.py` in this directory
with Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.0.
The internal replay verified the scalar table, tree count,
simple lifts, squarefree reductions and rank table. It imports
the earlier lift checks and uses the parameter lists embedded
in the checker. The double-cover and field arguments are
written proofs.
