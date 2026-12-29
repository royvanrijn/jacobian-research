# Differentials and rotation at infinity in positive genus

Let \(F=(A,B)\) be a complex polynomial plane map with nonzero
constant Jacobian. Put \(L=\mathbb C(x,y)\) and fix
\[
 \mathbb C(A,B)\subsetneq E\subseteq L,\qquad
 n=[E:\mathbb C(A,B)],\qquad N=[L:\mathbb C(A,B)] .
\]
On the smooth projective curve of \(E/\mathbb C(B)\), let \(g\)
be the genus and \(m_1,\ldots,m_r\) the orders of the distinct poles
of \(A\). Thus \(\sum m_i=n\). We use the
[positive genus and pole results](PLANE_RATIONAL_TARGET_CURVES.md)
so in particular \(g\ge1\). Subtract a polynomial in \(B\) from \(A\)
as in PlaneCriticalScale so that
\[
                  \lambda=\frac{\deg A}{\deg B}=\frac pq,
                  \qquad (p,q)=1,\qquad q\ge2.
\]
Degrees here are total degrees on the source plane. This changes
neither the field nor the poles nor their orders. All results apply
in any polynomial target frame with this last reduction understood.

**Theorem PlaneSliceGenusBounds.**
For every such intermediate field, including the full source field,
\[
            q\le 4g+2,\qquad (q-1)(r-2)\le 2g.                    \tag{1}
\]
For \(r\ge2\) one has \(q\le4g\). If \(q>g+1\), the numbers
\(q m_i/\gcd(p,m_i)\) are all equal and their common value
is at most \(4g+2\), or at most \(4g\) for \(r\ge2\).

If \(g=1\), then some finite affine \(B\)-fibre is reducible and
\[
             2\le r\le4,\qquad \min_i m_i < p/q,\qquad q\le4 .
                                                                    \tag{2}
\]
In particular a slice with \(p<q\) has genus at least two.

For the full field the restrictions are stronger.

**Theorem PlaneEllipticPoleProfiles.**
If \(E=L\) and \(g=1\), then the multiset of pole orders occurs
in the following table. Each \(s,t\) in a row divides \(p\).

| \(q\) | Pole orders of \(A\) | Conditions |
|---|---|---|
| 3 | \(p/s,p,p\) | \(s>3,\ s\equiv1\bmod 3\) |
| 2 | \(2p/s,2p\) | \(s>4,\ s\equiv1\bmod 4\) |
| 2 | \(p/s,p,p\) | \(s>2\) |
| 2 | \(p/s,p,p,p\) | \(s>2\) |
| 2 | \(p/s,p/t,p,p\) | \(s,t>2\) |

These are necessary possibilities. There is no assertion of
realizability. More precisely, for a small pole with parameter \(s\)
(or \(t\) in its place), the coefficient \(c_{i,1}\) in (4) below
has degree **exactly** \((s-1)/H\), with \(H=4\) in the second row
and \(H=q\) in the others. At all remaining poles it is a
nonzero constant. Thus these numbers count the vertical orders
of the polynomial differential multiplier along the components
carrying the respective poles, summed over all finite levels.

In particular \(N\ge7\) in genus one. For \(N=6\)
every target coordinate has full slice genus at least two and
finite ramification sum at least nine. Indeed the table gives the
sheet bound by addition, and Riemann–Hurwitz gives
\(N+2g+r-2\) for the finite sum. The
[coupled slice argument](PLANE_COUPLED_SLICE_ROTATION.md)
raises nine to ten by cyclotomic multiplicity alone and excludes
six sheets using a polynomial pencil. It also identifies both
capped covers in every frame reduced on both sides.

The argument has three parts. A holomorphic differential varying
over the base gives a polynomial on the original plane. Integrating
near infinity bounds its Taylor coefficients at **every** marked
pole. A turn of the base rotates groups of finite critical values.
It acts periodically on the surfaces left after removing those
groups and filling their boundary circles. Finally the polynomial
Jacobian pairs a small pole with larger poles by expansion on the
source. Only the last step requires the full field.

## Polynomial coefficients of differentials

We recall the model used here. Normalize
\(\mathbb P^1_B\times\mathbb P^1_A\) in \(E\). Over the finite
\(B\)-line, near \(A=\infty\), this is smooth with disjoint pole
sections. In local coordinates on each section we have
\[
                      A=z_i^{-m_i},\qquad B=b .                   \tag{3}
\]
Indeed the nonproper values of \(F\) satisfy
\(|a|\le C(1+|b|)^\lambda\) by
[PlaneCriticalScale](PLANE_RATIONAL_TARGET_CURVES.md#the-scale-of-the-nonproper-values).
Off this set the finite normalization in \(L\) gives the affine
cover, and the intermediate normalization gives its quotient cover.
This follows also by taking the blocks of the finite étale cover
locally over a simply connected open set and using normality.
Over a bounded base disk and a sufficiently large exterior the
cover is a union of punctured disk covers. Filling them by (3)
gives the normal extension. The sections are individually labelled
and the roots in (3) can be chosen consistently along the finite
base. In fact the whole exterior
\(|a|>C'(1+|b|)^\lambda\) retracts onto one circle for sufficiently
large \(C'\). The disk covers there are the indicated power maps,
by the classification of connected covers, also holomorphically
since the covering projections are locally biholomorphic.

We will use two other properties of this model. In the full
normalization every component of a finite fibre meets the affine
source and contains a pole. Finiteness forces each component to
map onto the projective \(A\)-line. Over a general point of that
line all sheets are affine since the nonproper set is finite over
\(B\). The affine plane embeds as an open set by the quasi-finite
birational form of Zariski's main theorem applied to its map into
the normalization. This map exists since elements integral over the
target ring are regular on the normal affine source. Each affine
fibre component therefore closes up to one of these components.
At a full pole over an intermediate pole, the map in (3) is
\(z_i=\xi w^{M/m_i}\) for the full pole order \(M\), with
\(\xi^{m_i}=1\). This follows by comparing the two power maps.
These arguments require no smoothness of the normalization away
from the pole sections.

**Proposition PlaneSliceDifferentialJets.**
There is a basis of holomorphic differentials over \(\mathbb C(B)\)
on the projective slice of \(E\) of the form
\[
       \eta=U\,dA,\qquad U\in E\cap\mathbb C[x,y].
\]
Here and below \(dA\) on a slice is the relative differential.
For each basis element, write at (3)
\[
 \eta=\sum_{k\ge1} c_{i,k}(b)z_i^{k-1}dz_i .
\]
Then
\[
 \begin{split}
       &c_{i,k}\in\mathbb C[b],\qquad
            \deg c_{i,k}<\frac{pk}{q m_i}\quad(c_{i,k}\ne0),\\
       &\sum_{i=1}^r c_{i,jm_i}=0\qquad(j\ge1).                   \tag{4}
 \end{split}
\]
The bound holds simultaneously at all poles in the displayed
trivializations. It need not survive multiplication of a basis
element by an arbitrary function of \(B\).

Take a smooth projective resolution \(S\) of the model, preserving
its smooth finite pole neighbourhoods and making the support of
the fibre \(D_\infty\) over \(B=\infty\) a normal crossings divisor.
Keep the multiplicities in \(D_\infty\). We have
\(H^0(S,K_S)=H^1(S,K_S)=0\). Indeed \(S\) is dominated by the
plane, so a resolved rational map from a blowup of the projective
plane pulls back holomorphic one-forms and two-forms injectively
in characteristic zero. Both spaces vanish on the blowup by
extension across points on the plane. Hodge symmetry and Serre
duality give the stated vanishing in degree one.

For a general finite smooth fibre \(D_b\), adjunction and the
cohomology sequence of
\[
  0\longrightarrow K_S\longrightarrow K_S(D_b)
       \longrightarrow K_{D_b}\longrightarrow0
\]
identify global sections of the middle term with the holomorphic
differentials on \(D_b\). For
\(\Omega\in H^0(S,K_S(D_\infty))\) use \(\Omega/(B-b)\)
in the middle term. Thus a complex basis of those \(g\) two-forms,
written \(\Omega=U\,dB\wedge dA\), gives the claimed relative
basis by residue. In particular it is a basis on the generic
fibre since it specializes to one on general fibres.

The rational map from the affine plane to the proper surface \(S\)
is defined at the generic point of every prime divisor by properness.
There \(B\) is finite. Thus the pulled back two-form is regular at
every such prime, and the Keller identity and normality make \(U\)
polynomial. This step uses the full affine source even for a
proper intermediate field.

Choose a real number \(\beta<1\) close enough to one that
\(\beta>1-1/e\) for each multiplicity \(e\) in \(D_\infty\).
Then
\[
        \int_{|B|>1}|B|^{-2\beta}|\Omega|^2<\infty,               \tag{5}
\]
where the norm squared denotes the positive volume density of a
two-form. At a local component of multiplicity \(e\) the exponent
in the complex transverse variable is at least
\(-2e(1-\beta)>-2\). At crossings the two estimates multiply.
This proves (5) by compactness.

On the entire finite base the Taylor coefficients in (4) are
holomorphic, by (3) and regularity of \(\Omega\). For \(|b|>1\)
the chart contains the disk \(|z_i|<c|b|^{-\lambda/m_i}\)
for a fixed \(c>0\). Integrate (5) first on that disk. Orthogonality
of the monomials in \(z_i\) gives, for each \(k\),
\[
   \int_{|b|>1}|c_{i,k}(b)|^2
               |b|^{-2\beta-2\lambda k/m_i}\,d{\rm area}(b)<\infty .
\]
Applying angular orthogonality again, a nonzero Taylor coefficient
of \(b^l\) requires \(l<\beta+\lambda k/m_i-1<\lambda k/m_i\).
This gives polynomiality and the strict bound. Finally the sum
of the residues of \(A^j\eta\) is zero. Its only possible poles
are (3), giving the second line of (4).

### Why an elliptic slice needs a small pole

In genus one \(\eta\) has no zero on the compact generic slice.
Consequently \(c_{i,1}\ne0\) for every \(i\). At each pole,
\[
 U=-\frac{z_i^{m_i+1}}{m_i}
       \big(c_{i,1}(b)+c_{i,2}(b)z_i+\cdots\big).                \tag{6}
\]
On the affine plane the polynomial \(U\) has only vertical zeros,
meaning components of finite \(B\)-fibres. On the generic slice
of the intermediate field, its zeros can occur only over
\(A=\infty\), since \(U=\eta/dA\). Pullback of this *function*
cannot cause a horizontal affine zero. In particular possible
ramification in the map to the intermediate curve causes no
problem here.

On any full component over \(b_0\) containing a pole above \(i\),
the order of \(U\) along the component is exactly
\(\operatorname{ord}_{b_0} c_{i,1}\). To see this, pull (6) to
the full polar chart and divide out its fixed power of \(w\).
The remaining holomorphic factor has no horizontal zero divisor
there. Away from the section the chart is in the affine source,
and the section itself is not a zero divisor of the remaining
factor since \(c_{i,1}\ne0\) generically. Hence near the point
it is a power of \(b-b_0\) times a unit. Restriction to \(w=0\)
gives the claimed order.

If all components on each level had the same order, then by
reducedness of every \(B\)-fibre and unique factorization \(U\)
would be a constant times a product of powers of \(B-b_0\).
On the generic curve \(U\,dA\) would still have poles. This
proves that some level has unequal orders, hence is reducible,
and \(r\ge2\) since all components contain poles. Some \(c_{i,1}\)
must have positive degree. Now (4) forces \(m_i<\lambda\).
This argument also applies when the full generic curve has
genus greater than one and \(E\) has slice genus one.

## A cyclic action after cutting out the critical values

**Lemma PlaneSliceRotation.**
There are \(R\ge1\) compact connected Riemann surfaces of genera
\(h_\nu\), with the poles partitioned among them, at least one
per surface. Each has a finite order automorphism fixing its
poles and lying over the rotation \(u\mapsto e^{2\pi i p/q}u\)
of a sphere. On the surface containing pole \(i\) its multiplier
there and its order are respectively
\[
           e^{-2\pi i p/(q m_i)},\qquad
           H_\nu=\frac{q m_i}{\gcd(p,m_i)}.                       \tag{7}
\]
On the union of the fibres over \(u=0\) the permutation has
cycle sizes equal to the orders of the poles of \(B\) on the
opposite general \(A\)-slice of \(E\). For some integer \(c\)
one has
\[
       g=\sum_\nu h_\nu+qc-R+1,\qquad c\ge R-1.                  \tag{8}
\]

Here is the construction. Write \(b=T e^{2\pi i t}\) for a
large fixed \(T>0\), \(0\le t\le1\), and use
\(a=T^\lambda e^{2\pi i\lambda t}u\).
All finite critical values in this moving coordinate approach
a **finite set** in \(\mathbb C^*\), stable under the stated
rotation. Indeed each polynomial parametrization of the
nonproper set has degrees \(pk,qk\) by the proof of
PlaneCriticalScale. Along it \(a^q/b^p\) tends uniformly to a
nonzero constant as \(|b|\) tends to infinity. Take all the
\(q\)-th roots of these constants, dropping duplicates.
By [PlaneSlicePoles](PLANE_RATIONAL_TARGET_CURVES.md#passing-to-an-intermediate-sphere)
this suffices for the intermediate critical values. We take \(T\)
beyond the finitely many exceptional levels for the smooth family.

Delete disjoint open round disks of the same small radius about
these points in the \(u\)-sphere, missing zero and infinity.
At \(t=0\) take the inverse image of the remaining sphere with
boundary. Each connected component contains a pole because it
covers the base, including infinity. Away from infinity it is an
unbranched cover. Continue the sheets through \(0\le t\le1\) at
fixed \(u\) by lifting paths off the nonproper set. On returning
to the original slice this gives a biholomorphic lift of the
rotation on the region with boundary, since locally it is given
by inverse branches. At infinity (3) gives exactly the multiplier
in (7), with no extra permutation from continuation of the
\(b\)-trivialization. Thus the poles and hence the components
are fixed individually. At \(u=0\) the path runs around a large
\(b\)-circle with \(a=0\). The cylinder argument (3) with the
two target coordinates exchanged identifies the cycle sizes,
even if zero is an exceptional level in that direction.

Fill each boundary circle by a disk covering the deleted target
disk by a power map, branched at its centre only. More explicitly
the connected annular collars are power covers of round annuli,
which extend across the interior by the same powers. The lift
of the rotation extends holomorphically as well, since in these
coordinates it acts between matching covers by a constant rotation.
Its \(q\)-th power is a deck transformation of a finite cover,
so the lift has finite order. At a fixed point the multiplier of a
finite order automorphism has precisely that order. A nonidentity
germ tangent to the identity would retain a nonzero first higher
coefficient under iteration, multiplied by the number of iterates.
This proves (7) for the resulting closed surfaces.

To recover the original genus, use the actual inverse images
of the deleted disks in place of the filling disks. For each
connected piece of genus \(v\) with \(l\) boundary circles count
\(v+l-1\). These numbers repeat around each orbit of \(q\)
target disks. Indeed the family of compact surfaces over the
path is smooth and proper and the moving boundaries avoid all
branch points. A vector field lifting the path tangent to these
boundaries gives a trivialization by integration, using compactness.
It carries each outside component to itself on return, by its
pole labels. Thus the sets of outside components joined by the
pieces also repeat. Let \(c\) be the sum of the counts over one
representative disk of each orbit. The joins for these representatives
already connect all \(R\) outside components since the full surface
is connected and the repeats make the same joins. Each piece
reduces the number of components by at most \(l-1\), giving
\(c\ge R-1\). Euler characteristic under gluing along circles
gives (8).

### Genus and fixed points

We prove PlaneSliceGenusBounds. Put \(r_\nu\) equal to the number
of marked poles on surface \(\nu\). Riemann–Hurwitz for the cyclic
quotient gives
\[
             2h_\nu\ge(H_\nu-1)(r_\nu-2)
                        \ge(q-1)(r_\nu-2)
\]
when \(r_\nu\ge2\), and the last bound holds trivially for one
pole. Summing and using
\(g\ge\sum h_\nu+(q-1)(R-1)\) proves the second inequality of
(1). If \(q>g+1\), (8) forces \(R=1,\ c=0,\ h_1=g\).
All pole orders then give the same \(H\) in (7).

We include the cyclic order estimate with a fixed point.
For the classical bound compare
[Kulkarni, *A note on Wiman and Accola–Maclachlan surfaces*, §1](https://www.acadsci.fi/mathematica/Vol16/vol16pp083-094.pdf).
For positive genus \(g\), a quotient of positive genus gives
\(2g-2\ge H-1\) from a fixed point. For a sphere quotient let
the branch orders be \(H,e_2,\ldots,e_k\). There must be at
least three, and
\[
             2g-1=H\left(-1+\sum_{j=2}^k(1-1/e_j)\right).
\]
For \(k\ge4\) this gives \(2g-1\ge H/2\). For three, write the
other orders as \(e,f\). Their least common multiple is \(H\),
since the three branch loops multiply to one in the cyclic group
and the first has order \(H\). Thus
\[
      H/e+H/f-H/2\le2 .
\]
Indeed if \(1/e+1/f-1/2>0\), replace \(H\) by \(ef\) on the
left and use \((e-2)(f-2)\ge0\). This gives \(H\le4g+2\).
With a second fixed point one may put \(e=H\), yielding
\(2g=H(1-1/f)\ge H/2\). This proves the asserted estimates,
including when \(q\le g+1\) where the bounds on \(q\) are automatic.
The small pole argument above now completes (2).

### The two ways genus one can occur

We record the exact orders needed below. For \(g=1\), (8)
leaves just the following cases.

* One surface has genus one, \(R=1,\ c=0\). The order \(H\)
  is \(2,3\) or \(4\) by the two fixed poles and the bound just
  proved. The derivative is the same at every fixed point, since
  the action on a nowhere vanishing holomorphic differential
  is by one scalar. There are exactly \(4,3,2\) fixed points for
  \(H=2,3,4\) respectively. For the prime orders this follows by
  Riemann–Hurwitz, and for four the bound on \(r_\nu\) applied to
  all fixed points gives at most two.
* For \(R>1\) one has \(q=2,\ R=2,\ c=1\), and both surfaces are
  spheres. In a representative disk a single annulus joins the
  two outside components and all other pieces are disks, by the
  count defining \(c\). Each sphere therefore has two distinct
  filling centres, corresponding to the two joining annuli,
  exchanged by the automorphism. Its square fixes them and a
  pole, hence is the identity on the sphere. Both orders are
  two. Each sphere has exactly two fixed points since a nontrivial
  Möbius involution is conjugate to a half-turn.

In particular in both cases (7) gives one common order \(H\) and
one common multiplier at all the poles. In the case \(H=q=2\)
there are four fixed points in total, each over zero or infinity.
If \(r=2\), the two other fixed points require two simple poles
in the opposite direction by PlaneSliceRotation.

## The other poles forced by a small pole

The following calculation uses polynomials on the source plane.
It refines the leading polynomial calculation by keeping the
permutation of the roots over the \(x\)-line. For comparison see
[Guccione, Guccione, Horruitiner and Valqui, Proposition 3.13(2)
and Lemma 3.14](https://arxiv.org/pdf/1708.09367v2) on final major
roots, the proportional degrees, and the absence of a common root.
We give the calculation directly for a pole on a general level.

**Lemma PlaneSmallPoleCompanions.**
On the full generic slice, every pole of order less than \(p/q\)
belongs to a group of poles of orders
\[
           p\theta/s,\quad
           \underbrace{p\theta,\ldots,p\theta}_{j},\qquad
           1+sj=qk,\quad s\mid p,\quad s>q\theta,                 \tag{9}
\]
where \(\theta,j,k\) are positive integers and the first is the
given pole. Groups constructed this way from distinct small poles
are disjoint. The same calculation gives \(pk/s\) poles of order
\(q\theta\) in the opposite direction. Their orders sum to the
sum in (9).

Choose linear coordinates in which the \(y\)-degrees of \(A,B\)
are their total degrees, with constant leading coefficients.
Fix a general level \(B=b_*\), and take a Puiseux root
\(y=\alpha(x)\) representing the small pole above \(x=\infty\).
Indeed \(x\) is finite on the affine level as a map to the
line by monicity, and the escaping ends have \(x\to\infty\).
Write \(a_0=\deg_x A(x,\alpha(x))>0\), using largest exponents.
For \(y=\alpha(x)+x^\mu w\) let \(a(\mu),b(\mu)\) be the largest
exponents of \(A,B-b_*\) with \(w\) indeterminate. These are
continuous piecewise linear maxima of the Taylor coefficient
degrees plus \(i\mu\) for the term in \(w^i\). Let \(\delta\)
be the largest \(\mu\) for which \(a(\mu)=a_0\).
It is rational and the leading polynomial for \(A\) there is
nonconstant with nonzero constant term.

For \(\mu>\delta\) while \(b(\mu)>0\), the two leading
polynomials vanish at \(w=0\). As in
[PlaneCriticalScale](PLANE_RATIONAL_TARGET_CURVES.md#the-scale-of-the-nonproper-values),
the coefficient of \(x^{a+b-1}\) in the transformed Jacobian
must vanish, since at zero it cannot be the nonzero constant
coefficient required by \(J(A,B)x^\mu\). Comparing highest
\(w\)-powers gives \(a/b=p/q\) by the slope argument starting
at large \(\mu\). In detail the degrees are the slopes on each
open linearity interval, hence the ratio is constant there and
continues across the break points. Thus \(b\) cannot reach zero
before or at \(\delta\), since \(a\ge a_0>0\).

At \(\delta\) let \(P,Q\) denote the two leading polynomials.
Now \(P(0)\ne0,\ Q(0)=0\), and \(Q\) is nonconstant since its
exponent is positive. Write
\[
                 a_0=p\ell,\qquad b(\delta)=q\ell .
\]
The Jacobian coefficient \(\ell(pP Q'-qP'Q)\) is nonzero as a
polynomial, since otherwise \(Q^p/P^q\) would be constant.
Consequently
\[
 \delta=(p+q)\ell-1,\qquad pP Q'-qP'Q\in\mathbb C^\times .
\]
All roots are simple, with no common root. The degrees are
\(pk,qk\) by cancellation at the top (both degrees are positive).
Use the part of \(\alpha\) of orders strictly above \(\delta\)
as the new centre, writing the substitution as
\[
                 x=t^d,\qquad y=y_0(t^d)+t^{d\delta}w .
\]
This change from the original centre translates \(P,Q\) by a
constant, so from now on we use these translated polynomials.
Take \(D\) the least common denominator of the exponents in
\(y_0\) (one for the empty sum), and \(d\) the least common
denominator after including \(\delta\). Then \(s=d/D\),
\(\gcd(s,d\delta)=1\), and \(\theta=d\ell\) is integral since
both \(p\theta,q\theta\) are integers.

Each root of \(Q\) lifts uniquely to a series in \(t^{-1}\)
solving \(B=b_*\) by simplicity. Along that series \(A\) has
pole order \(p\theta\) in \(t^{-1}\). The conjugations
\(t\mapsto\zeta t\), \(\zeta^d=1\), preserving the truncation
are exactly \(\zeta^s=1\). On the root labels they act by
multiplication by \(\zeta^{d\delta}\), as seen by substituting
\(\zeta t\) in the lifted series and reading the coefficient of
\(t^{d\delta}\). Thus nonzero roots give orbits of length \(s\)
within this chart, and have trivial stabilizer among all \(d\)
conjugations. Each such orbit gives one pole of order \(p\theta\).
For a zero root the stabilizer has order \(s\) by uniqueness
of lifting. Its pole order is \(p\theta/s\), since the series
descends to the parameter \(t^{-s}\) with no further stabilizer.
This is the ordinary Puiseux orbit count, equivalently the index
of the value group after using a nonprimitive parameter.

Only the zero root can give the small pole, so \(s>q\theta\).
It follows that \(s\mid p\theta\), and
\(\gcd(s,\theta)=1\) since \(d\delta=(p+q)\theta-d\).
Hence \(s\mid p\). The remaining \(qk-1>0\) roots give exactly
the \(j\) orbits in (9). The \(P\)-roots are all nonzero and
likewise lift for a general finite \(A\)-level, because the
leading exponent is positive. They give the stated opposite
orders. The two sums both equal \(pqk\theta/s\).

For disjointness, any lifted \(Q\)-root recovers the same
\(a_0=p\ell\) in \(x\)-degree, hence the same \(\delta\).
The terms above that exponent recover \(y_0\) up to conjugation.
Thus two groups sharing a pole have conjugate charts and the
same unique small pole. This proves the lemma.

### Derivation of the table

Take a small pole given by (2). The companion of order
\(p\theta\) in (9) gives \(H=q\theta\) by (7). Comparing the
two equal multipliers at the small pole and its companion gives
\[
                         s\equiv1\pmod{H}.                         \tag{10}
\]
Thus \(1+j\) is divisible by \(q\). If \(q=4\), then \(H=4\)
and at most two poles are fixed, contradicting \(1+j\ge4\).
For \(q=3\) we get \(H=3,\ \theta=1\) and exactly three poles,
giving the first row. For \(q=2,\ H=4\), there are two poles
and \(\theta=2\), giving the second row.

It remains to consider \(q=H=2\). Then \(\theta=1\) and \(j\)
is odd. If \(r=2\), the group (9) exhausts all poles. The
opposite poles supplied by the lemma also exhaust the degree
and all have order two. This contradicts the two simple opposite
poles forced by the rotation. Thus \(r=3\) or \(4\). By (7) all
orders divide the odd number \(p\), so any order other than \(p\)
is at most \(p/3\), hence small. Each such order requires a
distinct companion of order \(p\) by disjointness in (9).
This gives the remaining alternatives in the table.

### Exact orders on the finite fibres

At a pole of order \(p\theta\), (4) gives
\(\deg c_{i,1}<1/(q\theta)\). For the small pole in its group
the corresponding upper bound is \(s/(q\theta)\). To see why
the degree there attains the largest permitted integer we use
the factorization on the original plane.

Write the genus-one multiplier \(U\) as a constant times a product
of irreducibles \(G\), repeated with multiplicity. Each \(G\)
divides some \(B-b_G\). In the chart of (9) let \(e_G\) be its
largest exponent of \(t\) before specializing \(w\), and set
\(u_0=\sum_G e_G\). For any root \(\gamma\) of \(Q\) let
\(l_\gamma\) count the factors whose leading polynomial vanishes
there. On lifting \(\gamma\) to \(B=b\) with \(b\) variable the
leading term of \(U\) is
\[
           C_\gamma t^{u_0-q\theta l_\gamma}
              \prod_{G\ {\rm counted\ at}\ \gamma}(b-b_G),
              \qquad C_\gamma\in\mathbb C^\times .              \tag{11}
\]
Indeed for an uncounted factor its leading term survives.
For a counted one, the leading term of \((B-b_G)/G\) survives
because \(Q\) is squarefree, and has exponent \(q\theta-e_G\).
Divide \(b-b_G\) by this complementary factor. This proves
(11) without making any assumption on the other punctures.

The lift represents one pole \(i\) on general levels, since
simplicity gives a family of roots near \(\gamma\) and the
poles are individually labelled. In (6) the leading term of
\(z_i\) is a constant times \(t^{-p\theta/m_i}\) because the
leading coefficient \(P(\gamma)\) of \(A\) is constant and
nonzero. One may compare on a small connected disk of general
\(b\)'s, choosing a continuous root there. Thus (11) gives
\(l_\gamma=\deg c_{i,1}\) by polynomial identity, and
\[
           u_0-q\theta l_\gamma=-p\theta-p\theta/m_i .
\]
At a nonzero root we get \(u_0=-p\theta-1\). At zero this forces
\(l_0=(s-1)/(q\theta)\), as asserted. All orders in the table
which are not small have already given degree zero. Together
with the component calculation following (6) this completes
PlaneEllipticPoleProfiles.

## Application to families of rational members

For a family admitting a
[selection](PLANE_RATIONAL_TARGET_CURVES.md#consequences-for-one-rational-component-and-for-graphs),
take \(E\) to be its incidence field. Equations (1)–(4) hold
in every reduced target frame. In the case of the
[images of general source lines](PLANE_RATIONAL_TARGET_CURVES.md#what-an-unrestricted-extension-would-require)
the selected parameter generates \(L\), so the table applies
as well. The denominator \(q\) and the genus can be compared
without any sheet cutoff.

For example, for every odd \(d\ge3\) consider the family
\[
           (a-s^2)^2=(b-s^3)^d,\qquad
           a=s^2+y^d,\qquad b=s^3+y^2 .
\]
This is an irreducible family of rational members, birationally
parametrized as displayed since \(2,d\) are coprime. Its incidence
field is \(\mathbb C(s,y)\) and its order is \(3d\) by the degree
in \(s\) and primitivity. In these coordinates both slices have
positive genus. The \(a\)-slice has genus \((d-1)/2\) by the
double cover of the \(y\)-line, and the \(b\)-slice is the elliptic
curve \(y^2=b-s^3\). All top parameter forms in the weighted
[test at infinity](PLANE_RATIONAL_TARGET_CURVES.md#a-test-without-a-rational-slice)
in the displayed frame split, since the top terms come from
\(a^2\) or \(-b^d\) or both and have no \(s\) before homogenization.
But on the elliptic slice \(s,y\) have pole orders two and three
at the unique point at infinity. Thus \(a\) has just one pole
of order \(3d\). This contradicts (2) for any selection, even
if the incidence field would be a proper intermediate field.
This example tests the two indicated coordinate slices and the
leading forms in that frame. It makes no claim about the genus
after all polynomial coordinate changes.

The [unrestricted selection question](PLANE_RATIONAL_TARGET_CURVES.md#what-an-unrestricted-extension-would-require)
remains open. A periodic action here is obtained on the capped
surfaces. It need not act on the original smooth slice. In higher
genus a holomorphic differential can have horizontal zeros, so
the vertical factor argument following (6) does not give a small
pole. A further obstruction would have to control those zeros
or use additional information on the pieces over the deleted disks.
