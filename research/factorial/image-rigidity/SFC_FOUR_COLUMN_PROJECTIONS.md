# Four-column factorial windows by projection onto two rows

Let \(b_0,b_1,b_2,b_3\) be four distinct nonnegative integral
exponent columns of equal total degree in any dimension. Write
\(\Lambda(X^\alpha)=\prod_i\alpha_i!\).
Translate the columns by \(L_{\rm ht}=Ta\) for a positive integral
direction \(a\). Good windows mean that there is no nonzero
common complex coefficient vector for the factorial moments of
the indicated orders on those columns. This also suffices over
every characteristic-zero field by embedding the coefficient
field.

## 1. Results

**Theorem 1 (four columns).** Suppose the four offsets are not
all collinear. Outside a proper algebraic set in the reciprocal
direction \((1/a_i)_i\), independent of the start, there is a
constant \(D\) depending on the direction and offsets such that
for every \(n\ge1\) and \(\log T\ge D M^2\) the following windows
ending at \(M\) and starting at \(n\) are good.

* For affinely independent offsets the length is four.
* For a collinear triple with one offset off its line the length
  is four, without any requirement that a row be constant on the
  triple.
* For a planar circuit (a planar quadruple with no collinear
  triple) the length is five.

For a planar circuit let \(\rho\) be its unique affine relation
up to scaling. If some row satisfies
\[
                        \sum_j\rho_j b_{ij}^2\ne0,              \tag{1}
\]
then **length four** works at every prescribed start outside
a proper algebraic set which may depend on the start, for all
sufficiently large \(T\). The conclusions include every sublist
with its own support size for the shorter lists.

All these assertions extend to a list of size \(s\) obtained by
adjoining columns removable successively by rows constant on
the survivors and different on the removed column. Use length
\(s\) in place of four and \(s+1\) in place of five. In each
case with length \(s\), on independent integer translation
grids of side \(N\) a proportion tending to one of the vectors
works simultaneously on every sublist with actual term count
through any terminal bound \(o(N^{1/(s+1)})\).

For example, the homogeneous offsets
\((0,0,3),(1,1,1),(2,2,-1),(1,2,0)\), after adding
\((0,0,1)\) to all four to make them nonnegative, have a
collinear triple with no row constant on it. A circuit with (1)
is \((0,0,3),(1,0,2),(0,1,2),(2,1,0)\).
The rectangle given by all four products of one variable from
each of two disjoint pairs has identically zero trace. The
five-order result applies, and the four-order assertion for
that configuration remains outside this proof.

We prove the theorem by verifying the
[leading cumulant test](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md)
in affine dimension three and the
[stationary tests for circuits](SFC_AFFINE_CIRCUIT_WINDOWS.md)
or a [collinear triple](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md)
in affine dimension two. The projection calculations themselves
only use integrality. The transfer from critical values to the
exact shifted factorial moments uses homogeneity.

## 2. First four stationary forms

Move a chosen column to zero by subtracting it from every column
and denote the resulting signed offsets by \(d_j\). Write \(c_j\)
for the coefficient variables. For weights \(w_i\ge0\), use
\(p_j=(\sqrt{w_i}d_{ij})_i\), omitting rows of weight zero.
We use the stationary value \(F(z)=\sum F_h z^h\) of
\[
      z\sum_j c_j e^{p_j\cdot x}
           -\sum_i \frac{e^{\sqrt{w_i}x_i}-1-\sqrt{w_i}x_i}{w_i}
\]
at the branch through zero. The forms \(F_h\) are polynomial
in the weights even at a zero weight, by the recursion
\(y_i=1+w_i z\sum_j d_{ij}c_j y^{d_j}\) and
\(F'(z)=\sum_j c_j y^{d_j}\). A common shift of the offsets
does not affect simultaneous vanishing through any given degree,
by the [formal reparametrization](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#4-a-specialization-proving-regularity).

Set
\[
  S=\sum_j c_j,\quad L=\sum_j c_j p_j,\quad
  H=\sum_j c_j p_j p_j^{\mathsf T},\quad
  U=HL-\tfrac12(\sqrt{w_i}L_i^2)_i .
\]
Here \(L\) is the gradient and pairings are complex bilinear.
Expansion at zero gives
\[
 \begin{split}
 F_1&=S,\qquad 2F_2=L\cdot L,\\
 6F_3&=3L^{\mathsf T}HL-\sum_i\sqrt{w_i}L_i^3,\\
 24F_4&=12 U\cdot U+4\sum_j c_j(p_j\cdot L)^3-\sum_i w_i L_i^4 .
 \end{split}                                                   \tag{2}
\]
Indeed the stationary point is \(zL+z^2 U+O(z^3)\).
At degree four the unknown cubic displacement cancels between
the linear term of the phase and the quadratic rate, leaving
\(-U^2/2+U\cdot(HL-(\sqrt{w_i}L_i^2)_i/2)=U^2/2\)
in addition to the pure third and fourth derivatives.

## 3. Exclusion in a two-row projection

**Lemma 2 (planar calculation).** For four distinct integral
points of affine dimension two in two coordinates, there are
positive weights, indeed all outside a proper algebraic exception,
such that \(F_1=\cdots=F_4=0\) implies \(L=0\).
At the affine relation the two eigenvalues of \(H\) are distinct.

*Proof.* Write the points as \((x_j,y_j)\), the weights as
\(1,b^2\), \(b>0\). One coordinate can be renamed as the first.
If the relation has a nonzero quadratic sum on some coordinate,
use that one first. The matrix of the relation is nonzero.
For a circuit it is invertible by the
[circuit determinant](SFC_AFFINE_CIRCUIT_WINDOWS.md#1-statements),
and for a collinear triple it is a nonzero rank-one matrix
by the three-point Vandermonde determinant. Scaling the second
coordinate by \(b\) therefore gives distinct real eigenvalues
except possibly at finitely many \(b\). Indeed a nonzero
off-diagonal entry persists and two diagonal entries cannot
agree identically unless both vanish.

Suppose \(L\ne0\) at a common zero. Normalize the isotropic
gradient to \(L=(1,i)\) or \((1,-i)\). Write \(t=\pm i b\)
with matching sign, \(z_j=x_j+t y_j\), and use brackets for
\([g]=\sum_j c_j g(x_j,y_j)\). Equations (2) through degree
three become
\[
       [1]=0,\qquad [x]=1,\qquad [y]=-1/t,\qquad
                   [z^2]=(1-t)/3 .                            \tag{3}
\]
Here \(z=x+t y\) inside brackets. The last equation determines
the remaining coefficient since the quadratic form of the
relation is nonzero on the isotropic line. In two dimensions
a real symmetric matrix vanishes on that line only when it is
scalar. Thus the solution is rational in \(t\), and we can
test whether the fourth equation is an identity.

Put \(R=[x^2-t^2y^2]\). In (2) we have
\(L\cdot U=-(1-t)/6\), \(\overline L\cdot U=R-(1+t)/2\),
and \(U\cdot U=(L\cdot U)(\overline L\cdot U)\).
The pure rate term \(1-t^2\) cancels and the last condition is
\[
                      4[z^3]-2(1-t)R=0.                       \tag{4}
\]

First suppose \(\sum\rho_j x_j^2\ne0\). The matrix of the
four functionals \(1,x,y,x^2\) is invertible. Thus \(t c_j\)
has a limit \(K_j\) at zero, with
\(\sum K_j=\sum K_j x_j=\sum K_j x_j^2=0\) and
\(\sum K_j y_j=-1\). If the four \(x_j\) are distinct,
\(\sum K_j x_j^3\ne0\) by Vandermonde. Then \(R\) is bounded
and (4) has a pole at zero.

Otherwise \(x\) takes exactly three values since on two values
\(x^2\) is affine in \(x\). Translate the repeated point's
first coordinate to zero and call the other values \(p,q\).
The \(K_j\) at these two values vanish. Therefore \(t[xy]\)
and \(t[x^2y]\) tend to zero. It follows that
\([x^2]\to1/3,\ R\to1/3\), and
\([z^3]\to(p+q)/3-pq\) since
\(x^3=(p+q)x^2-pq x\) at all four points. Three times the
left side of (4) tends to
\(4(p+q)-12pq-2\), which is two modulo four. Thus the left
side of (4) is again a nonzero rational function.

Finally let both diagonal sums vanish. With one vertex at zero
we have on the four points
\[
                x^2=a x+b_1 y,\qquad y^2=c x+d y ,
\]
since the affine functions span the annihilator of the relation.
Now \([x^2]=a-b_1/t,\ [y^2]=c-d/t\) and
\[
                2t[xy]=(1-t)/3-[x^2]-t^2[y^2].
\]
If \(b_1\ne0\), then \([xy]\sim b_1/(2t^2)\).
In \([z^3]\) the term \([x^3]=a[x^2]+b_1[xy]\)
has a double pole. No other term has a double pole since
\([x^2y]=a[xy]+b_1[y^2]\), \([xy^2]=c[x^2]+d[xy]\)
and \([y^3]=c[xy]+d[y^2]\). Also \(R=O(1/t)\), ruling
out the identity. If \(c\ne0\) exchange coordinates.
If both vanish the four distinct points make a rectangle
with nonzero side coordinates \(a,d\). Substitution into
(4) gives \(2(d^2t^2-a^2)\), again nonzero. The finitely
many excluded ratios can be removed simultaneously for both
isotropic lines, proving the lemma.

## 4. Restoring a third coordinate

**Lemma 3 (affine dimension three).** Four affinely independent
integral offsets pass the ordinary leading cumulant test for
generic positive weights, without a removal assumption.

*Proof.* First find two rows whose projection has four distinct
points spanning a plane. If some row has four different entries,
take any other row independent of it modulo constants. If one
has three different entries, take a row distinguishing the
tied pair. If every nonconstant row has two entries and some
such row singles out one column, delete that column. The
remaining three are affinely independent and pass the ordinary
test at positive weights by the
[circumradius bound](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#5-all-triples-and-independent-heights).
Here and below the stationary version of that calculation only
needs integral offsets. Apply the single-column adjunction in
[Section 8 of the circuit argument](SFC_AFFINE_CIRCUIT_WINDOWS.md#8-from-open-sets-to-the-asserted-windows)
and the lemma follows directly. In the remaining case two
different partitions into two pairs give the required rectangle.

Choose a third row raising the affine rank to three and give
it weight \(\epsilon>0\), with all unselected weights zero.
The first two weights satisfy Lemma 2. Suppose there are common
zeros as \(\epsilon\downarrow0\), normalized to maximum
coefficient modulus one. Take a convergent subsequence. By
Lemma 2 the planar coefficients in the limit give the nonzero
planar affine relation. In particular with \(l\) the planar
gradient and \(Z\) the third component of the gradient before
multiplication by \(\sqrt\epsilon\), we have
\[
       l\to0,\qquad Z\to Z_0\ne0,\qquad l\cdot l=-\epsilon Z^2.
                                                               \tag{5}
\]
The nonzero limit follows from the rank gain. Write \(H_0\)
for the planar Hessian in the limit.

If the planar points form a circuit, the
[rank increase result](SFC_AFFINE_CIRCUIT_WINDOWS.md#9-increasing-rank-by-one)
applies. Explicitly, \(H_0\) is a complex
nonzero multiple of a real symmetric matrix with distinct
nonzero eigenvalues. In (2) the third row contributes errors
of order \(O(\epsilon\|l\|+\epsilon^2)\) in the third and
fourth equations after their planar quadratic terms are kept.
Indeed the off-diagonal block of \(H\) is \(O(\sqrt\epsilon)\)
and the last diagonal entry \(O(\epsilon)\). Terms of order
\(O(\|l\|^3)\) can also be discarded. Since
\(\epsilon=O(\|l\|^2)\) by (5), dividing by \(\|l\|^2\)
forces a limit \(u\ne0\) of \(l/\|l\|\) to satisfy
\[
                 u^{\mathsf T}H_0u=u^{\mathsf T}H_0^2u=0.
\]
In the eigenbasis this is an invertible linear system on the
two squared coordinates of \(u\), impossible.

It remains to consider a planar projection with three points
on a line. Choose one of those points as origin. Let \(e,f\)
be real orthonormal directions along and perpendicular to the
weighted line and write \(l=B e+V f\). The fourth point has
nonzero perpendicular coordinate \(b_*\). Its coefficient
is exactly \(V/b_*\). The planar Hessian tends to
\(\lambda e e^{\mathsf T}\), \(\lambda\ne0\).
The terms of \(H\) that join \(f\) to \(e,f\) or to the
third coordinate arise only from the fourth point. In particular
\(H_{ff}=b_* V\), \(H_{ef}=O(V)\), and
\(H_{f3}=O(\sqrt\epsilon\, V)\).

Let \(r_0=\max(|B|,|V|)\). By (5), \(\epsilon=O(r_0^2)\).
The planar part of \(U\) in (2) is
\((H_{ee} B)e+O(r_0^2)\), and the third component is
\(O(\sqrt\epsilon\,r_0+\epsilon^{3/2})\).
The cubic summand in \(24F_4\) is
\[
           O\big((|B|+\epsilon)^3+|V|r_0^3\big)
\]
because the three points on the line pair with the full
gradient by \(O(|B|+\epsilon)\). The rate term is \(O(r_0^4)\).
Since \(|H_{ee}|\) is bounded below, the fourth equation gives
\[
       |B|^2=O(|B|r_0^2+r_0^4+|B|^3),
       \qquad B=O(r_0^2).
\]
Consequently \(|V|=r_0\) for small \(\epsilon\). In the third
equation all terms involving the third coordinate cost
\(O(r_0^4)\) by the displayed Hessian bounds and (5).
Thus
\[
         0=\left(3 b_*-\sum_{i=1}^2\sqrt{w_i} f_i^3\right)V^3
                                                    +O(r_0^4).  \tag{6}
\]

We can choose the first two weights so the parenthesis is nonzero
in addition to satisfying Lemma 2. Indeed let \(v\) be an
integral direction along the unweighted line, \(p\) the
unweighted fourth point, and
\(\sigma^2=w_1v_1^2+w_2v_2^2\). Choose
\(f=(-\sqrt{w_2}v_2,\sqrt{w_1}v_1)/\sigma\).
Vanishing of the parenthesis is equivalent to
\[
      3\det(v,p)(w_1v_1^2+w_2v_2^2)=w_1v_1^3-w_2v_2^3.
\]
If both \(v_i\ne0\), an identity would require
\(3\det(v,p)=v_1=-v_2\), giving \(3(p_1+p_2)=1\).
If one \(v_i\) is zero the identity would require three times
one integer coordinate of \(p\) to equal one. All are impossible.
This contradiction to (6) finishes the lifting argument.

Therefore some weight choice, allowing zeros on unused rows,
passes the ordinary test. The maximal minor criterion in
[the leading cumulant proof](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#2-a-lower-bound-on-a-system-of-forms)
shows that nonvanishing persists outside a proper polynomial
zero set, including at generic positive weights.

## 5. Transfer and precise scope

For affine dimension two, choose two rows inducing an isomorphism
on the difference plane. Setting all other weights to zero gives
Lemma 2. The projected eigenvalues remain distinct at nearby
positive weights. For a circuit, (1) of the
[circuit theorem](SFC_AFFINE_CIRCUIT_WINDOWS.md#1-statements)
persists there. Indeed locally at the relation the quadratic parts
of \(F_2,F_3\) in the two gradient coordinates have an invertible
matrix on the squares in an eigenbasis, with error cubic in the
gradient, and away from the relation use compactness.
The same reasoning applies to a collinear triple with one extra
point, where exactly one eigenvalue is zero. More explicitly
use gradients in the two-dimensional weighted span. They,
together with the relation coefficient, parametrize \(S=0\).
The rank of this span remains two even at the projection and
an orthonormal frame can be chosen continuously nearby. Formula
(2) gives the claimed quadratic parts, proportional to
\(\sum B_i^2,\sum\lambda_i B_i^2\) at unit relation coefficient.
This justifies persistence also at the boundary with zero weights.

For the collinear triple case the second test of the
[constrained cumulant theorem](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#1-statements)
is automatic. Its only form \(P_2\) is half the squared
perpendicular length of the additional offset times the square
of its coefficient. It is nonzero on nonzero inputs. The
[chart specialization argument](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#7-directions-and-deletions)
gives the generic conclusion. To include further removable
columns, the first additional point off the line need not have
a separating row. We supply the required extension below.

For a planar circuit use Theorems 1 and 2 of the circuit
argument. Every proper sublist passes the ordinary test, and
the trace condition is unchanged under a common shift since
\(\sum\rho_j=\sum\rho_j b_j=0\). For affine dimension three
use Lemma 3 and the ordinary leading cumulant theorem with its
[quantitative improvement](SFC_QUANTITATIVE_LOGARITHMIC_INVERSE.md#1-statements).
All proper sublists are affinely independent. Additional
removable columns preserve this argument by the ordinary
adjunction proof in Section 8 of the circuit theorem.

## 6. Adding a separating row to a passing line test

**Lemma 4 (line test under adjunction).** Suppose the two tests
of the constrained cumulant theorem pass at some weights for a
collinear triple with \(r\ge1\) further points. They pass at some
weights after adding one column distinguished by a row constant
on the entire old list.

*Proof.* Use the notation of the
[line calculation](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#3-removing-the-singularity-at-the-affine-dependence),
with \(k=r+1\), one linear coefficient \(B\), quadratic coefficient
\(C\), remaining vector \(V\), and old size \(s=k+2\).
Move the triple base to zero. The separating row now has zero
entries on the old list and a nonzero integer entry \(p\) on
the new column. Give this row weight \(1/\delta\) and use
new contrast coefficient \(\delta Y\). This leaves all old
tests unchanged on setting \(Y=0\). As in
[the separating row elimination](SFC_AFFINE_CIRCUIT_WINDOWS.md#7-restoring-the-additional-columns),
first eliminate this one coordinate. The extra term in the action
is \(\delta\) times the stationary value of
\[
           zY(e^{p y+d'\cdot y'}-1)-(e^y-1-y).
\]
Here \(y'\) denotes the other coordinates. At \(y'=0\) the
degree \(h\) part is \(\gamma_h(zY)^h\) for \(h\ge2\), with
\[
              \gamma_h=\frac{p^h}{h(h-1)}
                              \binom{ph-1}{h-2}>0 .
\]
These numbers are strictly log convex by the
[triangular calculation](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#5-choosing-the-separating-weights).

Denote the new forms by a superscript \(+\), suppressing their
dependence on \(\delta\). They are analytic at \(\delta=0\).
For \(v=\|V\|,\ l=|Y|\), constrained stationarity gives
\[
 P_h^+(V,Y)=P_h(V)+\delta\gamma_hY^h+
       O\big(\delta v(v+l)^{h-1}+\delta^2(v+l)^h\big).          \tag{7}
\]
Indeed the homogeneous term at first order in \(\delta\)
with \(V=0\) comes from evaluating at \(y'=0\). Throughout
this proof \(P_h(V)\) also denotes the higher constrained
coefficients defined by the same recursion beyond the old test.

The new constrained test holds for all small positive \(\delta\).
Otherwise take a sequence of zeros normalized by \(v+l=1\).
The old test gives \(v\to0\). For \(v>0\) some \(2\le h\le k\)
satisfies \(|P_h(V)|\ge c v^h\), hence \(v=O(\delta^{1/k})\)
by (7), also true when \(v=0\). Row \(k+1\) then has the
single leading term \(\delta\gamma_{k+1}Y^{k+1}\), impossible.

For the other test suppose there are nontrivial failures as
\(\delta\downarrow0\) with \(\max(|B|,|C|,v,\delta l)=1\).
For \(h\le k+3\), \(h\ge2\),
\[
 F_h^+=F_h(B,C,V)+\delta\gamma_hY^h+
          O(\delta(1+l)^{h-1}+\delta^2(1+l)^h).
\]
This follows as in (7) by homogeneity. If \(l\to\infty\),
row \(k+3\) gives \(\delta l^{k+3}=O(1)\), so all old test
rows reduce to the old ones in the limit. If \(l\) is bounded
the same is immediate. Thus \(B,V\to0\) and we may rotate to
\(C=1\). With the old coefficient adjustment
\(\Delta=B-B_*(V)\), the line estimate (6) in the cited proof
gives \(v^k+|\Delta|^2=O(\delta(1+l)^{k+2})\).
For \(l\to\infty\) the old \(F_{k+3}\) is therefore
\(O(\delta l^{k+2})\) by the line expansion (5), which makes
the new row \(k+3\) impossible. If \(l\) tends to a finite
positive limit, at \(B=V=0\) the full old stationary point
is zero. Thus in rows \(h=k+1,k+2,k+3\)
\[
                     0=\Delta^2/2+\delta\gamma_hY^h+o(\delta).
\]
Dividing by \(\delta\) and taking limits contradicts strict
log convexity.

Finally let \(l\to0\). Use the **new** adjustment polynomial
in \(V,Y\), constructed through degree \(k+2\) by the same
division by \(1-z\) as in the line calculation. Write \(d\)
for the modulus of the new adjusted coefficient \(\Delta_+\).
For \(2\le h\le k+2\) we have
\[
 \begin{split}
 F_h^+={}&P_h^+(V,Y)+O(v^{h+1}+\delta(v+l)^{h+1})\\
         &+O(d(v^h+\delta(v+l)^h))+
                      \Delta_+^2(1/2+o(1)).
 \end{split}                                                   \tag{8}
\]
The two error orders before the square follow from the
polynomial division through degree \(k+2\). Every term involving
\(Y\) in them vanishes at \(\delta=0\), hence carries a factor
\(\delta\). This also follows by subtracting the Taylor series
at \(\delta=0\) and using analyticity.

Row \(k+2\) gives \(d^2=O(v^{k+2}+\delta(v+l)^{k+2})\).
For \(v>0\) choose a row with \(|P_h(V)|\ge c v^h\),
\(2\le h\le k\). Equations (7)–(8) give
\(v^h=O(\delta(v+l)^h)\) after absorbing the smaller terms.
Thus \(v=O(\delta^{1/k}l)\) also when \(v=0\).
If \(l=0\) all that remains is the old test. Otherwise
\(v^{k+1}=o(\delta l^{k+1})\) and \(d^2=o(\delta l^{k+1})\).
Row \(k+1\) again has a single leading term
\(\delta\gamma_{k+1}Y^{k+1}\), a contradiction. This proves
Lemma 4.

Iterate the lemma in reverse removal order. On sublists retaining
the original triple and its fourth point the same argument applies.
If just the triple remains from the original four, use the
[successive removal theorem for triples](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#1-statements)
or the triple theorem alone. The other proper original sublists
are affinely independent and use ordinary adjunction, or simple
removal down to one when none of the original columns remain.
The chart argument gives generic weights, and the height estimates
hold simultaneously on the finitely many sublists after adjusting
constants. In the sharp-length cases the
[grid bound](SFC_TRANSLATION_GRID_WINDOWS.md) applies because for
each prescribed window one can choose a positive integral ray
outside the exceptional set. This completes Theorem 1.
