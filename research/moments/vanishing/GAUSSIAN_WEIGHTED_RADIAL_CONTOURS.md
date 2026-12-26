# A weighted sum of local Gaussian contour integrals

The [invariant-core argument](GAUSSIAN_INVARIANT_CORE_SCALAR_CLASSIFICATION.md)
produces several ramified points over one target value. Projecting
onto an inverse-derivative vector fixes the relative weights of all
their rays. The weights required below are essential.

## Several beta integrals

**Lemma MB.** For rational \(0<\alpha<1/2\), algebraic \(A_i,B_i\)
and positive real algebraic \(p_i\), a nonempty finite sum
\[
            \sum_i p_i e^{A_i}M(\alpha,1/2;B_i)
\]
is nonzero. Here \(M\) is the Kummer series
\(\sum_{n\ge0}(\alpha)_n x^n/((1/2)_n n!)\).

**Proof.** Use [the beta-integral proof of WE](GAUSSIAN_W_AFFINE_LOOP_OBSTRUCTION.md#an-arithmetic-noncancellation-lemma)
for the individual blocks. To specify the input, set
\(\beta=1/2-\alpha\) and
\(f_i(z)=e^{A_i z}M(\alpha,1/2;B_i z)\).
Use \(f_i,f_i'\) for \(B_i\ne0\), and only \(f_i\) for \(B_i=0\).
The former block is obtained from the probability measure with
density proportional to \(x^{\alpha-1}(1-x)^{\beta-1}\) on
\(0<x<1\) by the substitution \(v=A_i+B_i x\) and the kernel
\(e^{zv}\). The latter is a point mass. The differential system and
E-function estimates in WE are blockwise and give a system over
\(\overline{\mathbb Q}(z)\) regular at 1 for the concatenation.
Merge identical ordered segments and identical points. If
\(\alpha=\beta\), merge reversed segments as well.

Here is the extra independence argument for arbitrary finite families.
Apply the formal transformation \(z^n/n!\mapsto s^{-n-1}\) to
a putative polynomial linear relation. It sends a segment block to
\(L_i,sL_i-1\), where \(L_i\) is the Cauchy transform of its measure,
and multiplication by \(z\) to \(-\partial_s\). At the two endpoints
\(a=A_i,\ b=A_i+B_i\), the nonanalytic part of \(L_i\) on a
suitable continuation is a nonzero constant times
\[
                (s-a)^{\alpha-1}(s-b)^{\beta-1}.             \tag{1}
\]
The first-order equation and nonzero singular coefficient are proved
in WE. Thus paths can avoid just the finite set of endpoints and
points, even if segments intersect.

For a chosen segment continue to the first endpoint on a branch
with nonzero coefficient in (1). Project onto the eigenvalue
\(e^{2\pi i\alpha}\) of a small positive turn about that endpoint.
This operation is polynomial in continuation, by interpolation on
the distinct numbers among \(1,e^{2\pi i\alpha},e^{2\pi i\beta}\).
Indeed each local summand is analytic or meromorphic plus one
fractional-power class. In particular all point masses drop out.
The surviving pieces are differential operators on (1), or on the
corresponding powers for segments sharing this endpoint. Continue
these powers to the second endpoint and project onto
\(e^{2\pi i\beta}\) there. This isolates the chosen block, including
when many other segments share one of its endpoints. A reversed
segment with distinct exponents was removed by the first projection.

The resulting identity says that
\(P_i(-\partial_s)+Q_i(-\partial_s)s\), with \(s\) acting first in
the second term, kills (1). If either polynomial were nonzero,
the highest derivative would have a nonzero affine or constant
coefficient. The most singular power forces that coefficient to
vanish at both distinct ends, an impossibility. Finally the separate
poles of the point transforms give independence for all remaining
point blocks. This proves independence over \(\mathbb C(z)\).
[Beukers, Theorem 3.2 and Corollary 1.4](https://annals.math.princeton.edu/2006/163-1/p08)
give independence of the retained values at 1 over the algebraic
numbers. The positive weights stay nonzero upon merging. This proves
MB.

## The weighted rays

Fix \(r\ge2,\ \omega=e^{2\pi i/r}\), and finitely many analytic germs
\[
 F_i(q,z)=z^r+q B_i(z)+q^2 C_i(q,z),\qquad H_i(q,z),\qquad
 h_i=H_i(0,0)\ne0
\]
with algebraic Taylor coefficients. The list is nonempty. For
\(q=\tau e^{i\theta}\), \(\tau>0\), take
\(z_j=\delta^{1/r}e^{2i\theta/r}\omega^j\), \(0\le j<r\),
where \(\delta>0\) is sufficiently small, and put
\[
 I_{ij}=\int_0^{z_j}e^{-F_i(q,z)/q^2}H_i(q,z)\,dz,\qquad
 V(q)=\sum_i\overline{h_i}\sum_{j=0}^{r-1}\omega^{-j}I_{ij}.
                                                               \tag{2}
\]
Take straight segments. Indices on rays are cyclic.

**Lemma MR.** It is impossible that
\(V(q)=O(e^{-c/\tau^2})\) for some \(c>0\) locally uniformly in
every direction. The same holds with \(I_{i,j+1}-I_{ij}\) in
place of \(I_{ij}\).

Indeed the latter substitution multiplies the sum by
\(\omega-1\). The following argument extends the local estimates of
[WR](GAUSSIAN_W_AFFINE_LOOP_OBSTRUCTION.md#a-local-estimate-on-several-rays)
to weighted, possibly coincident clusters. In particular a direction
separating constant terms need not separate the spatial maxima.

### Removing the first constants

Group the \(i\) by \(b=B_i(0)\). For each group subtract \(q b\)
from its phases and denote its resulting sum by \(V_b\). Thus
\(V=\sum_b e^{-b/q}V_b\). For any small angular sector one can
freeze the endpoints at its central angle. The change to each
normalized integral is \(O(e^{-c_1/\tau^2})\) for some \(c_1>0\),
by joining along the small endpoint arc, where the rotated leading
real part stays positive. The resulting sums are holomorphic in
that sector. On the fixed segments their normalized integrands
are bounded in modulus by a constant times
\[
        \exp(-c_2 s^r/\tau^2+C s/\tau+C),\qquad s=|z|,
\]
so the sums have size at most \(\exp(o(1/\tau))\), uniformly on
closed subsectors. This follows by maximizing over \(s\ge0\), or
by separating \(s\) small from \(s\) bounded away from zero.

Suppose the asserted smallness of \(V\). Choose an angle with a
unique maximizing **group** for \(\Re(-b e^{-i\theta})\). This
includes a single group. On a small open sector about that angle,
after dividing out its exponential the chosen \(V_b\) must be
\(O(e^{-c_3/\tau})\), for some \(c_3>0\).

This slower exponential bound propagates to any fixed direction,
with possibly smaller positive constant. To see it, work in the
scaled variable \(q=\epsilon u\) about the unit circle in \(u\),
with \(\epsilon>0\). On a disk in the first sector the logarithm
of the modulus of the fixed-endpoint sum is at most \(-c_4/\epsilon\)
for small \(\epsilon\). On a larger concentric disk within its
sector, bounded away from zero and infinity, the upper bound is
\(o(1/\epsilon)\). The three-circles inequality preserves a
strictly negative multiple of \(1/\epsilon\) on any intermediate
disk. More explicitly, choose a fixed small radius \(a>0\) so
disks of radius \(4a\) at unit points fit in sectors of endpoint
control and the initial disk of radius \(a\) has the negative bound.
Pass from \(a\) to \(2a\) using \(4a\) as outer radius, then move
the center by less than \(a\). On the new disk of radius \(a\)
one may reset the endpoints since the cost is
\(O(e^{-c_5/\epsilon^2})\). A finite chain reaches any desired
angle. Continue the ray numbering along the chain. Cyclic relabeling
of all rays multiplies the sum by a common unit. This proves the
propagation without assuming holomorphy of a moving endpoint
as a function of its angle.

We henceforth use only that group, with the constants removed.
Write \(B_i(0)=0\) again. We will contradict even this slower
bound.

### Spatial terms below half the order

Let \(l\) be the minimum vanishing order of the \(B_i\), counting
zero functions with order infinity. First let \(1\le l<r/2\).
Pick a leading coefficient \(b=[z^l]B_i\) of largest modulus.
Choose the angle and one ray \(e^{i\gamma}\) with
\[
   r\gamma-2\theta=0,\qquad
   \arg(-b)+l\gamma-\theta=0 \pmod {2\pi}.
\]
Such angles exist since \(2l\ne r\), and both rotations are
algebraic by integer powers. With \(\epsilon=\tau^{1/(r-l)}\),
\(\lambda=\epsilon^{-(r-2l)}\), substitute
\(z=e^{2i\theta/r}\omega^j\epsilon s\). On the chosen ray the
exponent divided by \(\lambda\) tends to
\(-s^r+|b|s^l\) for the chosen coefficient. The real maximum \(M>0\)
occurs at a simple interior stationary point. For every other term
the limiting real maximum is smaller unless its rotated coefficient
is exactly the same positive real number. This compares the whole
finite list. The tail is controlled by
\(\lambda(-s^r+C s^l)+O(1)\) since the spatial disk is small and fixed.

For each contribution attaining \(M\), the scaled exponent is
analytic near the maximum in \(s,\epsilon\). The complex critical
point moves analytically. Translate a short interval parallel to
itself to pass through that point. The joining pieces and the
complement have a strict gap in real part. On the translated interval
the real part falls from the critical value by at least a positive
constant times the squared real displacement. Rescaling by
\(\lambda^{-1/2}\) and applying dominated convergence therefore
give the weighted contribution
\[
  \epsilon\lambda^{-1/2} e^{2i\theta/r}
      e^{L_{ij}(\epsilon)}
                (C_* |h_i|^2+o(1)),                          \tag{3}
\]
where \(C_*>0\) is common and \(L_{ij}\) is \(\lambda\) times
the scaled critical value. The orientation factor \(\omega^j\)
has canceled. The Laurent coefficients of \(L_{ij}\) are algebraic
by implicit inversion at the algebraic maximum.

Retain the lexicographically largest tuple of real parts of the
negative-power coefficients, most singular first. Divide by the
common positive real exponential from that tuple. The others tend
to zero relative to it. Group the retained terms by their identical
imaginary negative parts. In each group the sum of
\(|h_i|^2\exp([\,\epsilon^0\,]L_{ij})\) is nonzero by
Lindemann–Weierstrass after grouping equal constants. In the
variable \(x=1/\epsilon\), distinct groups have phases differing
by a nonconstant real polynomial. The average of its complex
exponential on \([X,2X]\) tends to zero by integration by parts,
using the leading term of the derivative. The mean square of the
sum thus tends to the positive sum of squared group moduli, with
the common factor removed. Along a sequence (3) gives exponential
growth since the top real coefficient is \(M\). This contradicts
the propagated bound.

### Terms at or above half the order

Now let \(l\ge r/2\), including infinity. Use positive \(q\) and
\(z=\omega^j q^{2/r}s\). After division by \(q^{2/r}\), the sum
of (2) in the chosen group tends to
\[
 \sum_i |h_i|^2 e^{-C_i(0,0)}
       \sum_j\int_0^\infty
        \exp(-s^r-b_i\omega^{jr/2}s^{r/2})\,ds ,
\]
where \(b_i=[z^{r/2}]B_i\) for even \(r\), and the term containing
\(b_i\) is omitted for odd \(r\). Domination follows from
\(\exp(-s^r+C s^{r/2}+C)\). For odd \(r\) nonvanishing follows
from Lindemann–Weierstrass. For even \(r\) average the two signs.
Expansion of the hyperbolic cosine, as in (5)–(6) of WR, gives
the sum up to a common nonzero factor as
\[
             \sum_i |h_i|^2 e^{-C_i(0,0)}
                          M(1/r,1/2;b_i^2/4).
\]
For \(r=2\) the Kummer factor is an exponential. For larger even
\(r\) apply MB. This again contradicts the propagated bound and
proves MR.

The argument is an internal written proof. Its arithmetic steps
use algebraic phase coefficients. It makes no claim of the same
noncancellation for arbitrary transcendental constants.
