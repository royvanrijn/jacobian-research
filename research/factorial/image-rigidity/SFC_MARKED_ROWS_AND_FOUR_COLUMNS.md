# Sharp translated windows from marked rows and a final pair

Fix distinct nonnegative integral exponent columns \(b_j\).
For a common nonnegative integral translation \(L\) the factorial
functional is \(\Lambda(X^\alpha)=\prod_i\alpha_i!\).
After division by \(\prod_i(mL_i)!\), the moment of order \(m\)
of \(\sum_j c_j X^{L+b_j}\) becomes
\[
 B_m(c,L)=\sum_{|k|=m}\binom mk c^k
     \prod_i (1+mL_i)_{\sum_j k_j b_{ij}},\qquad
 (u)_h=u(u+1)\cdots(u+h-1).                                    \tag{1}
\]
The product for \(h=0\) is one. A witness for a list of \(s\)
columns at \(n\) is a complex \(L\) such that the \(s\) forms
(1) from \(n\) through \(n+s-1\) have no nonzero common complex
coefficient vector. We only specialize polynomials at these
heights. Negative heights do not represent factorial integrals.

**Theorem 1 (four columns on grids).** Every list of four
equal-degree offsets spanning at least an affine plane has a
witness at every positive start. The same holds for all sublists
at their own lengths. Two consequences are as follows.

* For each fixed start, outside a proper algebraic set of
  directions \(a\), the sharp windows hold at \(L=Ta\) for all
  sufficiently large positive integers \(T\) on each positive
  integral ray. The exceptional set can depend on the start.
* Choose each \(L_i\) independently and uniformly on an arbitrary
  set of \(N\) distinct nonnegative integers. With probability
  tending to one, **every** window ending through any
  \(M=o(N^{1/5})\) holds on all sublists with length equal to
  the actual number of terms.

These are characteristic-zero conclusions. They include all
planar circuits with identically zero trace polynomial, in
particular the rectangle of products of one variable from each
of two disjoint pairs. The
[four-column projection theorem](SFC_FOUR_COLUMN_PROJECTIONS.md)
gives an exception independent of the start in a growing range
on a fixed ray, with one extra order for planar circuits. The
grid argument here gives sharp length for such circuits and
does not give that uniform ray assertion. Four collinear columns
are outside Theorem 1.

We will use rows that jointly isolate one column, and an
alternative stopping rule with two columns left. Both work
without degree restrictions. They refine the
[strict minimum argument](SFC_TRANSLATION_GRID_WINDOWS.md#2-a-specialization-using-rows-with-a-strict-minimum).
For comparison, the equivalence in
[Edo and van den Essen, Theorem 2.25](https://arxiv.org/pdf/1304.3956v2)
uses the family \(X_1\cdots X_s\sum_j c_j X_j\).
It does not supply the needed assertion for a rectangle with
independent translation heights. Our argument uses the two
unassigned orders directly.

## 1. Specializing several rows together

**Theorem 2 (marked rows).** For \(s\) columns, choose a removal
order ending with one or two survivors. At step \(j\) mark
a nonempty set \(I_j\) of previously unused coordinate rows.
On each of these rows the removed column \(j\) attains the
minimum \(a_i=b_{ij}\) among all columns still present just
before removal. Require that every later column, including every
survivor, has strictly larger entry in at least one of these
rows. Different later columns can use different rows.

Assign to the steps distinct orders \(m_j\) from the window
\(n,\ldots,n+s-1\) with the following compatibility.

* For a different step \(h\) with \(m_j\mid m_h\), require
  \(b_{ih}\le a_i\) on each \(i\in I_j\).
* With one survivor, require that no assigned order divides
  the order left over.
* With two survivors, leave \(n,n+1\) unassigned. On a marked
  row call the smaller surviving entry \(p_i\). For each
  survivor require at least two rows where it is strictly
  larger than the other. Count unmarked rows freely, and
  count a marked row only when \(p_i=a_i\). For each survivor
  at least one counted row must be marked at order \(n+2\).

Then the list has a witness at \(n\). In the case of two
survivors, the divisibility compatibility is automatic for
\(n\ge\max(1,s-4)\), since \(2(n+2)>n+s-1\).
In particular these tests can be applied to arbitrarily long
lists, with arbitrary unequal total degrees.

*Proof.* Take \(L_i=-a_i-1/m_j\) for \(i\in I_j\).
On unmarked rows take zero with one survivor. With two
survivors take \(L_i=-p_i+\tau\) on unmarked rows, where
\(p_i\) again denotes the smaller surviving entry and
\(\tau>0\) is sufficiently small. The perturbation prevents
accidental zero factors on earlier pure terms. We will take
the limit only after removing scalar factors on the last pair.

At order \(m_j\), after all earlier coefficients vanish, each
term using some later column has total exponent in a marked
row at least \(m_j a_i+1\). Its rising factorial is zero.
The pure term of the removed column survives, since its own
marks have exactly \(m_j a_i\) factors. For another mark
\(i\in I_h\), the number \(m_j L_i\) is nonintegral unless
\(m_h\mid m_j\). In that event the entry of column \(j\)
is at most \(a_i\), and the first zero factor would occur
at index \(m_j a_i+m_j/m_h\). The unmarked rows give no
zero for sufficiently small positive \(\tau\), or for the
zero heights in the one-survivor case. Thus the coefficients
are forced to zero in the specified order. With one survivor
its last pure term is nonzero by the divisibility condition.

With two survivors strip the factors \((1+mL_i)_{m p_i}\)
at \(m=n,n+1\). They are nonzero for the marked heights and
for sufficiently small positive \(\tau\) on unmarked rows.
For the remaining positive differences \(d_i\) between the
surviving entries, the row factors are
\[
              (\epsilon_{i,m})_{d_i k},\qquad
          \epsilon_{i,m}=1+m(L_i+p_i),                         \tag{2}
\]
where \(k\) counts copies of the larger entry in that row.
At \(\tau=0\) these parameters are positive. On each counted
row they are at most one, and on a row marked at \(n+2\)
that is counted they equal \(1-m/(n+2)\). Lemma 3 below
excludes simultaneous vanishing at \(\tau=0\) for the stripped
pair. By compactness on the coefficient unit sphere the
exclusion persists for small positive \(\tau\). This finishes
the proof.

## 2. An angular exclusion for the final pair

**Lemma 3 (two consecutive orders).** For \(m=n,n+1\) consider
the two forms
\[
    \sum_{k=0}^m \binom mk A_m(k)B_m(m-k) X^k Y^{m-k}.
                                                                    \tag{3}
\]
Each of \(A_m(k),B_m(k)\) is a product of factors
\((\epsilon)_{d k}\) with \(\epsilon>0\) and integral \(d\ge1\).
On **each** side require one factor with
\(\epsilon=1-m/(n+2)\) and another with \(0<\epsilon\le1\).
The remaining factors are arbitrary of the indicated type.
Then the two forms have no common nonzero complex vector.

*Proof.* At a common zero both coordinates would be nonzero.
For one side divide each product at \(k\) by the power \(k/m\)
of its value at \(m\), and do the same on the other side at
\(m-k\). Every individual normalized factor is at most one
by log convexity of the rising factorial sequence starting
at one. If \(0<\epsilon\le1\), replacing \(d\) by one can
only increase the normalized factor. Indeed the consecutive
ratios of \((\epsilon)_{dk}/(\epsilon)_k\) are
\[
 d^d\frac{k+\epsilon/d}{k+\epsilon}
                    \prod_{j=1}^{d-1}(k+(\epsilon+j)/d),
\]
nondecreasing in \(k\). Likewise
\(r_k=(\epsilon)_k/k!\) is log convex. Thus replacing
\(\epsilon\) by one after this reduction also gives an
upper bound.

Use one ordinary factorial on each side and retain the other
pair of factors with \(e=1-m/(n+2)\), both reduced to \(d=1\).
For \(1\le k<m\), the normalized coefficient including the
binomial factor is bounded by
\[
         \binom mk^{-1}\frac{r_k r_{m-k}}{r_m}
           \ \le\ \binom mk^{-1}\frac{em}{m-1+e},
            \qquad r_j=(e)_j/j!.                              \tag{4}
\]
The maximum of the product is at an endpoint by log convexity.
Write \(C_m=\sum_{k=1}^{m-1}\binom mk^{-1}\) and put
\[
        S_n=\frac{2C_n}{n+1},\qquad S_{n+1}=\frac{C_{n+1}}{n+1}.
\]
These bound the respective sums in (4), with \(C_1=0\).

In fact \(S_n,S_{n+1}<1\) and
\[
                       (n+1)S_n+n S_{n+1}<2 .                 \tag{5}
\]
For \(1\le n\le5\) substitute
\(C_1,\ldots,C_6=0,1/2,2/3,2/3,3/5,31/60\), respectively.
For \(m\ge4\), the two outer terms and the bound
\(1/\binom m2\) on all others give \(C_m\le4/m\).
Thus for \(n\ge6\) the left side in (5) is at most
\(8/n+4n/(n+1)^2<2\).

At a zero of (3) divide by the larger modulus of the two pure
terms. Each interior modulus is bounded by its normalized
coefficient since the geometric interpolation of the two
endpoint moduli is at most the larger. If \(\theta=\arg(X/Y)\),
the pair of pure terms therefore satisfies
\(|1+\rho e^{\pm i m\theta}|\le S_m\) for some \(0<\rho\le1\).
The distance of the angle \(m\theta\) from an odd multiple
of \(\pi\) is at most \(\arcsin S_m\), by the distance to
the ray. Multiply the two angle estimates by \(n+1,n\)
respectively and subtract. The resulting integer multiplying
\(\pi\) is odd. Hence
\[
    \pi\le(n+1)\arcsin S_n+n\arcsin S_{n+1}
          \le\tfrac\pi2\big((n+1)S_n+nS_{n+1}\big)<\pi .
\]
This proves the lemma.

## 3. Planar circuits with zero trace

**Proposition 4 (two orientations).** Every equal-degree planar
circuit of four columns with identically zero trace polynomial
has a witness at every positive start by Theorem 2.

*Proof.* Let \(\rho\) be its nonzero affine relation. On the
two-dimensional space of affine functions on the plane modulo
constants consider the symmetric bilinear form
\[
                        (u,v)=\sum_j \rho_j u(b_j)v(b_j).
\]
Constants pair to zero with every affine function. This form
is nonsingular. In affine coordinates \(0,e_1,e_2,p\) with
relation coefficient one at \(p\), its matrix is
\(pp^{\mathsf T}-\operatorname{diag}(p)\), of determinant
\(p_1p_2(1-p_1-p_2)\ne0\) by minimality of the dependence.

The trace hypothesis says that every coordinate row is
isotropic for this form. These rows span, so choose two
independent ones \(x,y\). Since \((x,y)\ne0\), every
nonconstant row is a nonzero multiple of one of them modulo
constants. Equal total degrees imply that the sum of all
rows is constant. Thus **each direction occurs with both
signs**. We may choose separate rows minimizing and maximizing
either coordinate. The four planar points in these coordinates
are still distinct with no collinear triple.

For each of \(x,y\) the squared function on the points is
affine since its values annihilate \(\rho\). In particular
\(x^2=A x+B y+C\). If two \(x\)-values coincide the
corresponding \(y\)-values differ, forcing \(B=0\). Thus
there are just two \(x\)-values, each occurring twice.
The same dichotomy holds for \(y\).

Suppose first that \(x\) takes four values, interchanging
the roles if necessary. When \(y\) also takes four values,
\(B\ne0\), so \(y\) is strictly convex or strictly concave
quadratic in \(x\). Some extreme of \(x\) is therefore also
an extreme of \(y\). Remove this shared extreme at order
\(n+3\) using an \(x\)-row, then the opposite \(x\)-extreme
at \(n+2\) using the opposite row. Of the last two points
remove one at \(n+1\) using the orientation of \(y\) minimized
by the **first** removed point on the original list. The only
possible divisibility between assigned orders is at \(n=1\),
when \(2\mid4\). The first point has smaller entry in the
row used at order two, exactly as required in Theorem 2.

If \(y\) takes two values, remove an \(x\)-extreme at \(n+3\).
Next use the \(y\)-row minimized on the pair containing this
first point, removing its partner at \(n+1\). Of the last
two points remove the one farther in \(x\) from the first point using
the opposite \(x\)-row at \(n+2\). At \(n=1\) the first
point ties its partner on the row used at order two, again
giving compatibility.

Finally suppose both coordinates take two values. The four
points form a rectangle. Label the two levels in each
coordinate by zero and one in increasing order. At \(n+3\)
mark two rows minimizing \(x,y\), removing \(00\). At \(n+2\)
mark two opposite rows, removing \(11\). On the remaining
pair \(01,10\), each column is larger on exactly one row
from each set of marks, with the smaller surviving entry
always the marked minimum. Thus the two-survivor rule applies
even if there are no other rows. This proves the proposition.

## 4. Consequences

For affine dimension three, a collinear triple with a fourth
point off its line, and planar circuits with nontrivial trace,
use [the four-column theorem](SFC_FOUR_COLUMN_PROJECTIONS.md#1-results)
at the chosen start. A positive integral direction outside
its algebraic exception exists because the reciprocal positive
integer lattice is Zariski dense, giving a witness. Proposition 4 supplies the
remaining case. Sublists of size at most three have witnesses
by the [translation grid theorem](SFC_TRANSLATION_GRID_WINDOWS.md).

A witness gives a nonzero polynomial maximal minor in the
heights by the [Macaulay argument](SFC_TRANSLATION_GRID_WINDOWS.md#1-a-polynomial-detecting-failure).
Use its top homogeneous part to exclude directions. On each
remaining ray the polynomial has finitely many zeros, and
a finite product includes all sublists. The same grid theorem
bounds the failure probability through \(M\) by
\(4^3 2^4 D M^5/N\), where \(D\) is the common degree.
Embedding the finitely generated coefficient field proves
the characteristic-zero assertion. This proves Theorem 1.

The two-survivor specialization also handles longer lists.
For example start with a rectangle on four rows and add
columns removable successively by strict minima on distinct
other rows. Mark these first at orders \(n+s-1,\ldots,n+4\)
in descending order. The original rectangle need only be
visible on the four reserved rows, with opposite orientations
as above. Other rows and degrees are arbitrary. The marked
row test gives the full-list grid estimate at every
\(n\ge\max(1,s-4)\). A conclusion for every sublist requires
witnesses on those sublists separately.
