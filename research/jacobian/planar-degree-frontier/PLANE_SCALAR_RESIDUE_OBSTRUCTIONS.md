# Residues for a lower coefficient of the planar Keller equation

Over \(\mathbb C\), consider two Laurent expansions in \(r\) with polynomial
rows in \(w\) through the orders under consideration,
\[
 U=r^m\sum_{k\ge0}r^{-k}U_k,\qquad V=r^n\sum_{k\ge0}r^{-k}V_k,
 \quad J_{r,w}(U,V)=\kappa r^{m+n-1}f(w),\quad 1\le m<n.
\]
Write \(A=U_0,B=V_0\), so \(mAB'-nA'B=\kappa f\ne0\).
The aim is to eliminate the *new* companion coefficient while keeping
the freedom in all previous rows. The use of a global residue condition
alongside a local Keller equation is motivated by
[Niedbala Giraudin, Sections 4–6](sources/niedbala-giraudin-f2-2611.00685v1.pdf).
Here the residues are taken on the parameter line of a single leading pair.

## Scalar reduction

**Lemma PlaneScalarDeformation.**
At order \(k>0\) put \(d=U_k,g=V_k\),
and
\[
 H=-\sum_{i=1}^{k-1}((m-i)U_i V_{k-i}'-(n-k+i)U_i' V_{k-i}).
\]
The remaining equation is
\[
 mAg'-nBd'+(m-k)B'd-(n-k)A'g=H.                       \tag{1}
\]
Set \(D=m+n-k,\ S=mAg-nBd\). For \(D\ne0\) all rational solutions
are parametrized by a rational \(S\) using
\[
 \kappa f d=A'S-mA(S'-H)/D,\qquad
 \kappa f g=B'S-nB(S'-H)/D.
\]
Indeed (1) is \(S'-D(A'g-B'd)=H\). Solve the two linear equations
using the leading bracket as determinant. Conversely substitution
recovers both equations. At \(D=0\) one needs \(S'=H\), then the
single relation \(mAg-nBd=S\). For rational \(H\) the first step
is possible exactly when all finite residues of \(H\,dw\) vanish,
by partial fractions. Even when \(H\) is polynomial, the relation
and the prescribed coefficient spaces still matter.

## An exact test at the order of the second power

**Theorem PlaneScalarResidueHyperplane.**
Suppose
\(f=w,\ A(0)=B(0)=0,\ a=\deg A\ge2,\ b=\deg B,\ mb=na\).
At \(k=n\) take \(H(0)=0,\ \deg H\le a+b-1\).
Allow \(d(0)=0,\ \deg d<a,\ \deg g\le b\).
For a *specified* \(d\), (1) admits such a \(g\) exactly when
\[
 M_j=[w^{-1}]_\infty\, w^j
        \frac{H+nBd'+(n-m)B'd}{A}=0,\qquad 0\le j\le a-2.    \tag{2}
\]
The first functional is independent of \(d\) and equals
\([w^{-1}]_\infty H/A\). With \(d\) free, this single condition is
necessary and sufficient. If it holds the possible \(d\)'s form an
affine line in the direction
\[
                            A'-A/w .                         \tag{3}
\]
One may set \(g(0)=0\) freely. Prescribed higher coefficients of
\(g\) must be checked separately.

**Proof.** The leading bracket gives simple roots at zero for both
polynomials, and all other roots of \(A\) are simple and disjoint
from those of \(B\). The quotient in (2) must equal \(mg'\).
It is regular at zero, and its only possible finite poles are simple
at the other \(a-1\) roots of \(A\). The Laurent coefficients in (2)
are the sums of the residues there weighted by powers of the roots.
The Vandermonde matrix is invertible. Removing all finite poles gives
a polynomial of degree at most \(b-1\), which integrates as required.

At any nonzero root \(\alpha\) of \(A\), the bracket and its derivative give
\[
 nB=-\kappa w/A',\qquad (n-m)B'/B=n(1/w-A''/A')
 \quad\text{at }\alpha .
\]
Thus the residue of the \(d\)-part of the quotient at that root is
\[
 -\kappa\left(\frac{(wd)'}{(A')^2}-\frac{wd A''}{(A')^3}\right)(\alpha)
 =-\kappa\,\operatorname{Res}_{\alpha}\frac{wd}{A^2}\,dw .
\]
The last differential is regular at zero and at infinity, so its
finite residues sum to zero. This proves the assertion about \(M_0\).

For the homogeneous kernel, the scalar reduction gives
\(\kappa wd=A'S-AS'\). With the constant of \(g\) removed, \(w^2\mid S\).
For \(s=\deg S\ne a\) the right side has degree \(a+s-1\), so
\(s\le1\). If \(s=a\) first subtract a multiple of \(A\) and repeat.
Thus \(S\) is a multiple of \(A-A'(0)w\), giving (3). Conversely this
choice of \(S\) gives the claimed bounds on both polynomials by the
scalar formulas (the \(A\) term in \(g\) gives a constant).
The map from the \(a-1\) coefficients of \(d\) to the moments has rank
\(a-2\). Its image is therefore the entire hyperplane \(M_0=0\).
This also proves the assertions when \(a=2\).

Two uniform exclusions follow. No such row exists for
\(H=\lambda(A'-A/w)+A T\) with \(\lambda\ne0\) and \(T\) polynomial
within the stated bounds, since \(M_0=(a-1)\lambda\).
If one admitted particular solution \(d_*\) of (1) is known, any
other proposed row differing by a nonzero polynomial of degree
at most \(a-2\) is impossible. The latter test uses the full set of
moments. A sum of residues alone would miss it.

## An unbounded family of incompatible opposite charts

**Corollary PlaneScalarShiftExclusion.**
Under the leading hypotheses
of the theorem, let \(U_i=0\) for \(0<i<n\), with no such restriction
on \(V_i\). Put \(t=1/r\). Require no negative powers of \(r\)
in \(U(r,W+\ell(t))\), where \(\ell(0)=0,\ \deg\ell<n\).
If for some \(2\le j<a\) the coefficient \([t^n]\ell^j\) is nonzero,
there is no completion through order \(n\), regardless of the leading
cover. In fact the coefficient of \(r^{m-n}\) requires
\[
 d=-\sum_{j=2}^{a}([t^n]\ell^j)\,A^{(j)}/j! .
\]
It is nonzero of degree between 1 and \(a-2\), by the least contributing
\(j\). Now \(H=0\) and (1) at zero forces \(d(0)=0\) since
\(B'(0)\ne0\). This contradicts (3). More generally the same proof
applies after subtracting known particular rows with the same forcing
if the remaining discrepancy has this degree range.

For instance \(m=2,n=3,a=2L,b=3L,\ L\ge2\) and
\(\ell=c_1t+c_2t^2,\ c_1\ne0\) always meet the shift condition.
Leading covers really exist for every \(L\). Take a tree on \(2L\)
black vertices with \(L-1\) trivalent vertices and \(L+1\) leaves
(start with an edge and replace a leaf by a trivalent vertex with two
new leaves repeatedly). Subdivide every edge with a white vertex,
using edges of weight one. Attach one white leaf of weight two to
each of \(L\) black leaves. Choose any plane ordering. The partitions
are \(3^{2L-1}1\) and \(2^{3L-1}\), of weight \(6L-2\) with \(5L-1\)
parts in total and collective gcd one. By
[Pakovich and Zvonkin, Assumption 1.1 and Proposition 1.4](../../foundations/extended-geometry/sources/pakovich-zvonkin-1509.07973v2.pdf)
we get coprime monic polynomials \(wP_0^3,Q_0^2\), placing the simple
root at zero, with difference of degree \(L\).
The quotient \(Q_0^2/(wP_0^3)\) differs from one to order \(5L-2\)
at infinity, so its logarithmic derivative has order \(5L-1\).
Over the denominator \(wP_0Q_0\) of that degree its numerator is a
nonzero constant. Multiplication by \(w\) gives exactly the bracket
for \(A=wP_0,B=wQ_0\). The unshifted leading pair alone satisfies
the bracket and all missing-row conditions. The exclusion concerns
the additional opposite chart. It does not assert that every Newton
configuration with these numerical degrees has missing rows.

## Regression on both degree-185 admissions

**Proposition PlaneResidueRegression185.**
For the 248 leading pairs in
[the degree-185 proof](PLANAR_TOTAL_DEGREE_185.md#the-248-leading-classes)
the seven moments \(M_1,\ldots,M_7\) recover both exclusions.
Use \(m=3,n=4,a=9,b=12\) and the notation and first three normalized
rows of [the four-row lemma](PLANAR_TOTAL_DEGREE_185.md#four-further-rows).
Here \(H(0)=0,\deg H\le20\). Determine \(d=U_4\) directly from each
admission, with \(d(0)=0\) by (1).

* For the two fractional shifts use
  \(d_j=-(2j+1)s_0 u_{2,j+1}-\binom{2j+2}2s_0^2u_{0,j+2}\)
  for \(1\le j\le8\). The seven moments have rank seven in the seven
  columns of the original fractional test other than \(\mu\), including
  \(h^4\).
* For the polynomial chart use the negative of the contribution of
  rows zero through three in equation (6) of that proof. Merge
  \(ac+b^2/2\) as there, now writing \(a,b,c\) for the shifts.
  The columns \(a\nu,ac+b^2/2,h\nu\) have rank three.
  The \(hc\) column is dependent in characteristic zero as well.
  Indeed for a solution \(U_4\) of the row equation the moments are
  the linear \(d\)-part of (2) applied to the proposed row minus
  \(U_4\). The \(\mu\) direction dies by (3), and identity (5)
  of the four-row lemma puts the \(hc\) direction in the remaining
  \(h\nu\) span. Equivalently differentiate the infinitesimal
  variation there before applying the moments. Eliminating the three
  columns leaves four equations with no \(b^2\), whose weight-six
  multiples have rank 90 in the weight-ten space omitting \(b^5\).

The ranks are checked at the seven factor representatives modulo 10007.
The unit minors lift on the same simple branches as in the original proof,
including the first three elimination matrices. The weight-ten support
and column identity hold before reduction, so the lifted equations span
\(h^{10}\). Both tests contradict \(h=1\). These are necessary equations
even if \(V_4\) has further prescribed coefficients.

Run **python3 verify_scalar_residue_185.py** and
**python3 verify_total_degree_185.py** here with Python 3.12.3 and
python-flint 0.9.0. The [residue checker](verify_scalar_residue_185.py)
shares the [leading data and elementary operations](verify_total_degree_185.py),
recomputes rows one through three, and divides at infinity without
solving for either fourth row by the bracket. It checks the kernel
direction, the zero sum and ranks \(7,3,90\) at factors of degrees
\(1,1,4,4,13,59,166\). The original checker gives \(8,4,90\) before
removing the free fourth-row parameter. This is an internal regression
using the same leading classification. The unbounded shift corollary
does not assume these ranks or cover the nonzero early rows used here.
