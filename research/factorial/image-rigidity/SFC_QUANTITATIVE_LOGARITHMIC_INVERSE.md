# A quadratic exponent for the height of translated windows

The [leading cumulant criterion](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md)
uses a determinant in \(s\) variables to control the coefficient
equations at a terminal order \(M\). For the two systems coming
from logarithmic inverses one can avoid that determinant.
This gives a range of starts proportional to \(\sqrt{\log T}\)
for any fixed support size satisfying the criterion. The constant
can depend on the support size.

## 1. Statements

Consider either one of the following systems, with complex parameters
of maximum modulus one.

1. For fixed \(d\ge1\) and parameters \(A_1,\ldots,A_d\), put
   \(P(z)=\sum_{j=1}^d A_j z^j/j!\) and
   \(L_m=[z^m]\exp(mP(z))\).
2. Take \(d=3\), parameters \(A,B,C\), and put
   \[
     P(z)=Az+\frac{B^2z^2}{2(1-2Cz)},\qquad
     L_m=[z^m]\frac{\exp(mP(z))}{\sqrt{1-2Cz}} .
   \]
   Then \(m!m^{-m}L_m=\mathbb E(A+B Z_m+C Z_m^2)^m\)
   for \(Z_m\) centered real normal of variance \(1/m\).

**Theorem 1 (uniform magnitude).** In either system there is
an effective \(D_d>0\) such that at every \(n\ge1\)
\[
                     \max_{n\le m<n+d}|L_m|
                               \ge\exp(-D_d n^2).               \tag{1}
\]
The same estimate holds, with a larger constant, for the coefficients
multiplied by \(m!m^{-m}\). The second assertion follows already from
\(m!m^{-m}\ge m^{-m}\) and \(m<n+d\).

**Theorem 2 (factorial windows).** In Theorem 1 of the
[translated window theorem](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#1-statements),
with the same assumptions, one can replace the height requirement
by
\[
                          \log T\ge D M^2.                    \tag{2}
\]
Here \(M=n+s-1\), and the same effectivity convention applies.
For successive separation by rows the density-one assertion holds
for upper bounds \(M=o(\sqrt{\log T})\). For **all** fixed
homogeneous triples in any dimension, (2) suffices throughout
\(T\le L_i\le 2T\), including sublists with their own lengths,
and on every positive integral ray with a ray-dependent constant.
For collinear homogeneous triples with arbitrary offsets and
dimension, the absolute distance condition there improves to
\(\max S_{jk}\le\exp(-D M^2)\).

The key to (1) is that very accurate inversion on a small disk
is incompatible with either a critical point or two equal images
some bounded distance away. This first gives a coefficient of
appreciable size somewhere before order \(O_d(n)\). We then
choose a circle on which a single term controls the displacement
and its derivative. If the first \(d\) possible terms were all
too small, the controlling order would force too many attracting
fixed points.

## 2. A lower bound on a disk

Use \(R(t)=t\) in the first system, and
\(R(t)=t/(1+Ct/2)^2\) in the second. Set
\[
 f(t)=R(t)e^{-P(R(t))}=t e^{-H(t)},\qquad
 H(t)=\log(t/R(t))+P(R(t)).
\]
The logarithm is zero at the origin. As in the
[residue calculation](SFC_LOGARITHMIC_INVERSE_RIGIDITY.md#1-contact-from-a-gap),
if \(u\) is the inverse germ of \(f\), then
\[
 c(z)=\log(u(z)/z)=\sum_{m\ge1}(L_m/m)z^m,\qquad c(f(t))=H(t).
\]
In the second system the change of variable gives
\(tR'(t)/R(t)=\sqrt{1-2C R(t)}\), also for \(C=0\).
Let \(Q=\sum_{m<n}(L_m/m)z^m\) with zero constant term and put
\[
 g(z)=z e^{Q(z)},\qquad h(z)=Q(z)-H(g(z))=\sum_{j\ge n} a_j z^j.
\]
Thus \(f(g(z))=z e^{h(z)}\).

There is an effective fixed radius \(r>0\) on which \(c,Q,h\)
are holomorphic and uniformly bounded, with
\[
                 \tfrac12|Q-c|\le |h|\le 2|Q-c|.               \tag{3}
\]
Indeed on a small fixed disk in \(t\), \(H,H'\) have uniform
bounds from their explicit expressions. Shrink it until
\(|f'-1|<1/2\), giving injectivity by integration along segments
and an inverse on the disk of half the radius by Rouché.
There \(c=H\circ u\). On a smaller disk the Taylor bounds for
\(c\) bound all truncations \(Q\). Finally
\(h=Q-c-(H(z e^Q)-H(z e^c))\), and the derivative of
\(v\mapsto H(z e^v)\) is bounded by \(1/2\) along the segment
from \(c\) to \(Q\) for small enough \(|z|\). In particular
\(h=(Q-c)U\) with \(U\) holomorphic and bounded by two there,
by the integral of the derivative along this segment.

We claim that for any sufficiently small fixed \(\rho>0\),
\[
                 \sup_{|z|\le\rho}|h(z)|\ge e^{-E n}            \tag{4}
\]
for an effective \(E\) depending on \(\rho,d\). On a smaller
fixed disk in \(t\), (3) bounds
\(J(t)=Q(f(t))-H(t)\) in modulus by twice the supremum in
(4). On any of the larger closed disks used below we have
\(|J|\le e^{E_1 n}\), since \(H,f\) are bounded there and
the coefficients of \(Q\) are bounded exponentially in their
index by Cauchy's estimate.

We recall the propagation estimate to clarify uniformity. On
three concentric disks with fixed strictly increasing radii
\(r_1,r_2,r_3\) the middle supremum is bounded by the first
raised to \(\theta=\log(r_3/r_2)/\log(r_3/r_1)\) times the
third raised to \(1-\theta\). This follows by comparing
\(\log|J|\) on the annulus to the harmonic interpolation of
the two boundary log bounds. Thus an initial bound \(2e^{-E n}\)
implies an arbitrarily small bound \(e^{-K n}\) on the middle
disk for \(E\) large enough, even after any fixed finite chain
of such steps. We use the following obstructions.

* In the first system \(1-tP'(t)\) has a root \(t_0\) in a
  fixed disk. Indeed some nonconstant coefficient has modulus
  at least \(1/(d-1)!\). If all roots have modulus greater
  than \(R_0>1\), expansion in reciprocal roots bounds every
  such coefficient by \(2^d/R_0\). Take
  \(R_0>2^d(d-1)!\). At \(t_0\), \(f'=0\), so
  \(J'(t_0)=-H'(t_0)=-1/t_0\). Propagate smallness to radius
  \(2R_0\) using outer radius \(3R_0\). Cauchy's estimate at
  \(t_0\) contradicts this derivative.
* In the second system with \(|C|\le1/100\), \(H\) is regular
  and bounded uniformly on \(|t|\le16\). The numerator of
  \(1-zP'(z)\) after multiplication by \((1-2Cz)^2\) is
  \[
                 (1-Az)(1-2Cz)^2-B^2z(1-Cz).
  \]
  Either \(|A|=1\) or \(|B|=1\), so its linear or quadratic
  coefficient has modulus greater than \(9/10\). The reciprocal
  root bound with degree three gives a root of modulus at most
  four, since the first two bounds for roots outside four
  would be \(3/4\) and \(3/16\). This root \(z_0\) is away
  from the pole and has a preimage under \(R\) of modulus
  less than eight, by comparing \(t\) and \(z_0(1+Ct/2)^2\)
  on \(|t|=8\). Again this is a critical point of \(f\)
  with \(J'=-1/t\). Propagate to radius twelve using outer
  radius sixteen to obtain the same contradiction.
* For \(1/100\le|C|\le1\) work in \(v=Ct/2\). The two points
  \(v=\pm i\) have the same \(R\)-value \(1/C\) and hence
  the same \(f\)-value. The function \(H\) contains the term
  \(2\log(1+v)\), so its values there differ by \(i\pi\),
  using the branch along the imaginary segment. On the closed
  \(1/4\)-neighborhood of this segment, \(H,f\) are uniformly
  bounded since \(1+v,1-v\) stay away from zero. The initial
  disk in \(v\) contains a disk of fixed positive radius.
  Propagate along the segment using disks of radii \(a,2a,4a\)
  with centers at steps at most \(a\), where \(a\le1/16\)
  fits this initial disk. Small values of \(J\) at both ends
  contradict their difference.

This proves (4), with constants obtainable by the indicated
bounds, including in degenerations of the degree.

## 3. Selecting one order and producing attracting points

Choose \(B_0\ge2\) so \(|a_j|\le B_0^j\) for \(j\ge1\), and fix
\(\rho<1/(4B_0)\) in (4). A geometric tail bound implies that
for a fixed large integer \(K\) some \(p\in[n,Kn]\) satisfies
\(|a_p|\ge e^{-K n}\). In detail take \(K\) so the tail after
\(Kn\) on radius \(\rho\) is at most \(e^{-E n}/2\) and
\(Kn e^{-Kn}<e^{-En}/2\) for all \(n\).

Suppose all \(|L_m|\) for \(n\le m<n+d\) are at most
\(e^{-D n^2}\), where \(D\) will be sufficiently large.
The bounded factor \(U\) in (3) and Cauchy's estimate through
degree \(d-1\) give
\[
                 |a_j|\le C_d e^{-D n^2}\quad(n\le j<n+d).
\]
Thus \(p\ge n+d\). For \(x\ge x_0>0\) consider the largest
of \(\log|a_j|-jx\) for \(n+d\le j\le 2Kn\), omitting zero
coefficients. Increasing the fixed \(x_0\) if necessary, the
lines with \(j>2Kn\) never win there. Indeed
\[
  \log(|a_j|e^{-jx})\le j(\log B_0-x)<-Kn-Knx
                       \le\log(|a_p|e^{-px})
\]
for \(x>2\log B_0+1\). Take \(x_0\) larger than this threshold
with \(B_0 e^{-x_0}<1/100\) and \(e^{1-x_0}<r\), keeping the
annulus below inside the uniform disk of Section 2.

The upper envelope has at most \(2Kn-1\) corners. In
\([x_0,x_0+50Kn]\) choose an interval \([x-10,x+10]\)
on which one index \(\ell\) wins throughout. Put \(r_*=e^{-x}\)
and \(b=|a_\ell|r_*^\ell\). Comparing at both endpoints gives
\[
     |a_j|r_*^j\le b e^{-10|j-\ell|}\qquad(j\ge n+d).
\]
Also \(b\ge\exp(-Kn(1+x))\). Thus the very same comparison
holds at \(n\le j<n+d\) by choosing \(D\) large enough in
terms of \(x_0,K,d,C_d\), since \(x\le x_0+50Kn\) and
\(\ell\le2Kn\). This is where the quadratic exponent enters.

On \(r_*e^{-1/\ell}\le|z|\le r_*e^{1/\ell}\), summing the
geometric bounds gives
\[
 |h(z)-a_\ell z^\ell|< b/100,\qquad
 |zh'(z)-\ell a_\ell z^\ell|<\ell b/100 .
\]
Indeed both relative errors are bounded by
\(2e\sum_{k\ge1}(1+k)e^{-9k}<1/100\).
Rouché on the two circles shows that \(h(z)+b\) has exactly
\(\ell\) zeros in the annulus, counted with multiplicity.
At each, \(|zh'(z)+\ell b|<\ell b/50\) and
\(0<\ell b\le\ell(1/100)^\ell<1\). They are simple and give
\(\ell\) distinct nonzero attracting fixed points of
\(e^b f\circ g\), with multipliers \(1+zh'(z)\).

This contradicts the rational approximation and basin count in
[logarithmic inverse rigidity](SFC_LOGARITHMIC_INVERSE_RIGIDITY.md#1-contact-from-a-gap).
Indeed the approximants to \(f\) have at most \(d\) critical
values outside \(\{0,\infty\}\) by the derivative counts there.
For \(C\ne0\) the quadratic substitution is just the rescaling
of the one in that proof, and for \(C=0\) use the polynomial
case of degree at most two. The approximants to \(g\) contribute
at most \(n-1\). Multiplication by \(e^b\) preserves the
exceptional set. All \(\ell\ge n+d\ge2\) attracting points
persist for large approximants, which is impossible. This
proves (1).

## 4. Transfer to exact factorial moments

In [the cumulant comparison (7)](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#3-from-gamma-cumulants-to-a-polynomial-exponential)
the coefficients \(A_h\) have maximum modulus one. Apply (1)
with \(d=s\), including the factorial prefactor. The comparison
error \(T^{-1/s}\exp(C_3 M\log(2M))\) is strictly smaller
than the lower bound under (2) with sufficiently large \(D\).
The same compact exhaustion outside the algebraic exception
gives the density assertion. Noncollinear homogeneous triples
satisfy this cumulant test on every compact box of positive
weights, as do homogeneous pairs.

For collinear homogeneous triples use (1) with its second
normalization in the
[distance comparison](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#5-all-triples-and-independent-heights).
There the error is at most
\(\sqrt{6\max S_{jk}}\,\exp(O(M\log(2M)))\) when the smallness
condition on the distance holds. The improved distance bound,
with large enough \(D\), ensures both that condition and strict
domination by (1). For fixed offsets on a fixed ray or throughout
the comparable box, \(\max S_{jk}=O(1/T)\). Enlarging constants
for the finitely many sublists proves Theorem 2. No part of this
estimate removes the growth requirement on \(T\) for unbounded
starts.
