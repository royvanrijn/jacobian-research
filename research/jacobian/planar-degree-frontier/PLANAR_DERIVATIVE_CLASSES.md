# Fifth-power classes of the leading derivatives in partial degrees (16,24)

**Theorem PlanarDerivativeClassBound.**
Suppose a characteristic-zero planar Keller pair of partial degrees
\(16,24\) is noninvertible. Use the normalization
\(h=A^{28}\) of the [leading-root theorem](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md).
Write \(r=\deg A\), and set \(d_a=A'(a)\) at each of its \(r\)
distinct roots. For **any** field \(K\) in the ambient algebraic
closure containing the roots of \(A\) and the fifth roots of unity,
and any one root \(a_0\),
\[
 \dim_{\mathbb F_5}\langle [d_a/d_{a_0}]:A(a)=0\rangle
             \ \le 2 \qquad\text{in } K^\times/K^{\times 5}.
\]
More precisely there is a finite extension \(L/K\) of degree
indivisible by \(25\) in which the \(d_a\) belong to at most
two fifth-power classes. If there are two, each contains exactly
half the roots.

**Theorem PlanarQuarticRootExclusion.**
In the same setting \(r\ne4\). Thus by the
[two-root exclusion](PLANAR_TWO_ROOT_LAURENT_MATCHING.md)
\(r\) is even and at least six. The geometric degree \(21r\)
of such a pair is a multiple of \(42\) at least \(126\).

**Corollary PlanarPartialTwentyFourCutoffFiveOhFour.**
Over a field of characteristic zero a planar Keller pair with
both partial degrees at most \(24\) in the same variable is
invertible if every component of partial degree \(24\) has
leading coefficient of degree strictly below \(504\) in the
other variable. For a first Weyl algebra pair with nonzero
scalar commutator the corresponding condition using differential
order implies generation.

The point of the class bound is to separate the two algebraic
extensions in the residue equations. The number of scalar covers
limits how much fifth-power information can disappear on adjoining
their data. For the quartic the derivative ratios already have
rank three, witnessed at the prime \(13\).

## The field of the moment ratios

Use the [residue compatibility proposition](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#compatibility-between-different-high-roots).
It gives \(C_a,M_a\ne0\), \(d_a C_a^5\) constant and the equations
\[
  \sum_a \frac{a^j}{d_a}\frac{C_a}{C_{a_0}}\frac{M_a}{M_{a_0}}=0,
                     \qquad 0\le j\le r/2-2.                 \tag{1}
\]
Here \(M_a\) is the sum of the squares of the values of the
monic odd \(q_a\) at the roots of the monic even \(p_a\).
All scalar brackets \(2p_a q_a'-3p_a'q_a\) are the same.

Recall the [five normalized classes](PLANAR_TWO_ROOT_LAURENT_MATCHING.md#matching-the-middle-coefficient).
Exactly five pairs \(E_i,F_i\) satisfy the scalar equations in
the gauge used there. In particular the \(t^6\) coefficient of
the monic \(E_i\) is one. The field \(N\) generated over
\(\mathbb Q\) by all their coefficients is Galois of degree
dividing \(5!\). Indeed the solutions are algebraic by finiteness
and the action on the five pairs is faithful. Put
\(f_i=[t^{10}]F_i\), and use monic representatives
\[
             p_i(z)=E_i(z^2),\qquad q_i(z)=z F_i(z^2)/f_i .
\]
Their moments \(m_i\) lie in \(N\) by symmetry in the roots of
\(p_i\). For the class \(i=i(a)\) there is a nonzero scale
\(\delta_a\) with
\[
 p_a(z)=\delta_a^7 E_i(z^2/\delta_a),\qquad
 q_a(z)=\delta_a^{10} z F_i(z^2/\delta_a)/f_i.
\]
Thus \(M_a=\delta_a^{21}m_i\), and the scalar bracket is
\(2\delta_a^{17}/f_i\). Consequently
\[
     (\delta_a/\delta_{a_0})^{17}= f_{i(a)}/f_{i(a_0)}.
\]
Adjoin to \(KN\) the seventeenth roots of unity and these scale
ratios to obtain \(L\). The degrees after \(KN\) divide \(16\)
and successive powers of \(17\), by the splitting fields of the
binomials once the roots of unity are present. Since
\([KN:K]\mid 120\), we have \(25\nmid [L:K]\). All
\(M_a/M_{a_0}\) belong to \(L\), even if the absolute scale
at \(a_0\) is transcendental.

## Separating the residue sums

In the splitting field over \(L\) of the fifth roots
\(C_a/C_{a_0}\), each ratio is an eigenvector for the Galois
group, since its fifth power is \(d_{a_0}/d_a\) and \(\mu_5\)
lies in \(L\). Two characters are equal exactly when the quotient
of the eigenvectors lies in \(L\), equivalently when the
corresponding \(d_a\) agree modulo fifth powers in \(L\).
Distinct character spaces are linearly independent. Indeed a
shortest relation among nonzero vectors of different characters
could be shortened by acting by a group element distinguishing
two characters and subtracting the first eigenvalue times the
relation. This is the roots-of-unity setting of
[Carr and O'Sullivan, Theorem 1.3](https://fsw01.bcc.cuny.edu/cormac.osullivan/Research/LinearIndependence5.pdf).

Thus (1) holds separately on each class. A class of size
\(n\le r/2-1\) gives a square Vandermonde system in its first
\(n\) equations, impossible since the weights are nonzero.
Every class therefore contains at least \(r/2\) roots. This
proves the assertion about the classes over \(L\), and bounds
the dimension spanned by ratios there by one.

The kernel of \(K^\times/K^{\times5}\to L^\times/L^{\times5}\)
has dimension at most one. Otherwise two independent classes
would have fifth roots in \(L\) generating two distinct cyclic
extensions of degree five over \(K\). Indeed a nontrivial such
radical generates a Galois extension with group of order five
because \(\mu_5\subset K\). In the same cyclic extension the
two characters would be powers of one another, making the
classes dependent. Distinct extensions would give degree \(25\)
in \(L\), impossible. This proves the claimed bound over \(K\).

## The axial equation leaves one quartic

Assume \(r=4\). Center \(A\) by translation and write
\(A=y^4+b y^2+c y+e\). The axial polynomial \(B_0\) has
degree fourteen and is divisible by \(A\). Dividing it by \(A\)
and making the quotient monic gives a polynomial \(U\) of
degree ten with
\[
                2A U'-5A'U=\text{nonzero constant}.
\]
At infinity \((U/A^{5/2})'\) is a constant times \(A^{-7/2}\).
Taking the branch with leading term \(A^{5/2}\sim y^{10}\)
gives \(U/A^{5/2}=1+O(y^{-13})\). Hence the coefficients at
\(y^{-1},y^{-2}\) in \(A^{5/2}\) vanish. Put \(w=b^2-4e\).
Expansion of \((1+b t^2+c t^3+e t^4)^{5/2}\) in degrees
eleven and twelve gives, after removing nonzero scalar factors,
\[
       c(3w^2-8bc^2)=0,\qquad w^3-24bc^2 w+8c^4=0 .
\]
If \(c=0\) the quartic is a square. Thus \(c\ne0\), and the
equations give \(w,b\ne0\). Substituting \(c^2=3w^2/(8b)\)
in the second gives \(w^3(9w-64b^2)/(8b^2)=0\).
Rescale the coordinate so \(b=6\), choosing its sign to give
\(c=64\). Then \(e=-55\). Such affine changes and restoration
of monicity preserve the Keller hypothesis up to nonzero scalars,
and multiply all derivatives by the same factor. We may therefore
apply the class bound directly to
\[
                        A=y^4+6y^2+64y-55 .
\]

## Three independent derivative ratios

Take \(K\) to be the splitting field of this \(A\) over
\(\mathbb Q\) with \(\mu_5\) adjoined. Its degree divides
\(24\cdot4\). The quartic is irreducible modulo three since
it is coprime to \(y^9-y\) there, so the Galois group acts
transitively on its four roots.

Fix a place above \(13\) with valuation normalized by \(v(13)=1\).
The reduction is \((y-5)^3(y+2)\). The root reducing to \(-2\)
has derivative of valuation zero. For each of the others
\(s=a-5\) has positive valuation. The expansion
\[
       A(5+s)=s^4+20s^3+156s^2+624s+1040
\]
forces \(v(s)=1/3\), since the least valuation must occur at
least twice and \(v(1040)=1\). In the derivative the unique
lowest term is \(60s^2\), giving \(v(d_a)=2/3\).
By transitivity any chosen root can be the simple one on
conjugating the place.

Label the roots \(a_0,\ldots,a_3\). Use three places making
\(a_1,a_2,a_3\) simple in turn. On \(d_{a_i}/d_{a_0}\)
for \(1\le i\le3\) the valuation matrix is
\((-2/3)I_3\). Its reduction modulo five is legitimate because
the ramification indices divide \([K:\mathbb Q]\), prime to five.
Every fifth power has valuation zero modulo five. These three
ratios are therefore independent, contradicting the bound.
This proves the exclusion.

The [leading-degree and Weyl transfer](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#the-remaining-cover-and-the-degree)
now gives the corollary, since \(84r\ge504\) and the
degree-24 member is retained in the reduced profile. The
first remaining root count is six. The class bound is necessary
for every higher count. A rank of at most two does not establish
existence of a Keller completion.

## Replay

Run `python3 verify_derivative_classes.py` in this directory.
The [checker](verify_derivative_classes.py) verifies the axial
expansion and substitution, irreducibility test, local coefficients
and the valuation minor. The field and residue arguments are
written proofs. The internal arithmetic replay used Python
3.12.3 with SymPy 1.14.0.
