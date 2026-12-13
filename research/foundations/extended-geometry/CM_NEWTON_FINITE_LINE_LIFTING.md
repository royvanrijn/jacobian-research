# Finite-place continuation of the horizontal Hodge line

Consider the genus-zero case of the
[horizontal minor criterion](CM_NEWTON_HORIZONTAL_MINOR_RANK.md).
Keep the neat Hilbert modular family on \(U\subset C=\mathbf P^1_K\)
with real cubic action by \(F\), and work geometrically at a finite
place \(v\mid p\), over \(\mathbf C_p\). Write \(Y\) for one rank-two
horizontal column. On a source disk a meromorphic projective
continuation means continuation of the line through \(Y\), allowing
poles of its affine coordinate. The disk data in the test give this
and a lift to \(C\) by [taking ratios](CM_NEWTON_DISK_SCORE_OBSTRUCTION.md).
The lift can have ramification and need not be defined over a
discretely valued field.

## Where a loss of vector radius can occur

**Theorem (finite-place lifting bound).** Suppose the projective
line continues on the open unit disk with the given lift. Then
\(Y^{\otimes e}\) continues meromorphically on the same disk with
the following choices of \(e\).

| Residue characteristic | Sufficient exponent |
|---|---:|
| \(2\) | \(4\) |
| \(3\) | \(9\) if \(F=\mathbf Q(\zeta_9)^+\), otherwise \(3\) |
| \(7\) | \(7\) if \(F=\mathbf Q(\zeta_7)^+\), otherwise \(1\) |
| All others | \(1\) |

If the family has geometrically constant full \(m\)-torsion for
some \(m\ge3\) prime to \(p\), one can take \(e=1\) as well.
For \(e=p^a>1\) one may take
\[
             \rho_{iv}=p^{-a-1/(p-1)}                      \tag{1}
\]
as a vector radius in the test, and \(\rho_{iv}=1\) for \(e=1\).
The table gives upper bounds on possible loss, with no assertion
that each is attained.

**Removing poles of the scalar equation.** Work on any strict closed
subdisk centered at zero with radius in the value group, rescaled
to one. The connection is regular singular with unipotent local
monodromy by the neat level and
[the monodromy argument](CM_NEWTON_HORIZONTAL_MINOR_RANK.md).
Use logarithmic lattices with nilpotent residues at the missing
points. To see the normalization algebraically, in a logarithmic
lattice the residue eigenvalues are integers by unipotence and the
regular singular exponent formula. Indeed the monodromy matrices
on shrinking complex circles are conjugate and converge in the
logarithmic frame to the exponential of minus the residue times
\(2\pi i\), by the rescaled equation on a circle. Elementary changes of lattice
shift them to zero. Dividing lifts of an invariant generalized
eigenspace by the parameter
shifts its eigenvalues down by one, leaving the complementary
eigenvalues unchanged, by block triangularity. To shift up use the
opposite modification or a common twist. One can first twist to
make all eigenvalues nonnegative and then decrease the positive
ones. These operations are over algebraic extensions, so the same
residues work at \(v\). Ramification multiplies the residue.

Take a meromorphic generator \(V\) of the continued line agreeing
with \(Y\) at zero. In local lattice frames remove its common
zeros and poles. The connection preserves the line by the identity
of germs. Its scalar coefficient has at most a simple pole, whose
residue is an eigenvalue of the ambient residue and hence zero.
Only finitely many adjustments are needed on the closed disk,
by one-variable preparation as in the primitive comparison. They
are made simultaneously by multiplying by powers of linear factors
and normalizing at zero. We thus have
\[
        Y=yV,\quad y(0)=1,\qquad y'=f y
\]
with \(f\) analytic on the closed disk and \(V\) meromorphic in the
original frame. This assertion about \(y\) starts as a germ.

**A semistability test for one torsion factor.** For a sufficiently
large unramified prime \(\ell\ne p\), take a degree-one prime
\(\lambda\mid\ell\) of \(F\), avoiding the conductor of the action
and the polarization degree. Pass to the connected geometric
Galois cover trivializing \(\mathcal A[\lambda]\), compactifying
by normalization. Its group \(G\) embeds into
\(\mathrm{SL}_2(\mathbf F_\ell)\) by the polarization and geometric
constancy of roots of unity. Both curve and action are defined after
finite extension of constants.

At any vertical discrete valuation of this function field of
residue characteristic \(p\) the abelian variety has semistable
reduction. Here are details of the one-factor assertion.
Use [Silverberg–Zarhin](https://arxiv.org/abs/alg-geom/9706002),
Propositions 2.3 and 4.3, Theorem 4.2 and §5, in their discrete
valuation setting. After a finite Galois extension giving semistable
reduction, let \(B\) denote the geometric identity component of the
special fiber. Its toric rank is zero or three: a nonzero torus
has rational character space with a unital \(F\)-action. Thus \(B\)
is an abelian threefold or a torus of dimension three. The original
inertia acts through a finite group of automorphisms of \(B\)
commuting with the action. Its action on \(T_\ell B\) identifies
with that on the saturated invariants of the smaller inertia in
the generic Tate module. Triviality on the \(\lambda\)-torsion
therefore gives triviality modulo \(\ell\) on this invariant
\(\lambda\)-lattice. The kernel of reduction at odd \(\ell\)
is torsion free by the matrix logarithm. This lattice is nonzero:
in the good case it has rank two, and in the toric case the
character space is free of rank one over \(F\).

If an inertia automorphism differs from the identity, the difference
is an isogeny. Indeed its positive-dimensional image has \(F\)-action
and must have dimension at least three. In the abelian case one can
see the divisibility directly: the degree polynomial on the image
restricted to \(F\) is a multiplicative polynomial of degree twice
the dimension, nonzero at one. Over the normal closure it is a
monomial in the three embeddings with equal exponents by Galois
invariance. For a torus use characters. An isogeny cannot kill a
nonzero Tate component. Hence inertia is trivial on \(T_\ell B\)
and the cited faithful inertia criterion gives semistability.
With full prime-to-\(p\) level \(m\ge3\) one may instead use the
identity cover, by the same argument on the full Tate module for
an odd divisor of \(m\), or modulo four at \(2\) if \(4\mid m\).

**Good residue disks upstairs.** Fix any integral coordinate model
of the base projective line, allowing an arbitrary fractional linear
coordinate over a finite extension. By
[Liu, Theorem 4.5](https://doi.org/10.1112/S0010437X05001557),
after finite extension the finite map of smooth projective curves
has a finite semistable model dominating the prescribed models.
Above a dense open of the original special projective line the
modified target is unchanged. The source is normal and finite
over that open, hence is the normalization there and the group
acts. Exclude finitely many geometric points so that all points
above are smooth on the special fiber and the disks avoid branch
points and deleted horizontal divisors.

At the generic point of each component above this open, spread
out the identity component of the semistable Néron model. This
uses finite presentation over the local DVR, including the group
maps and the identification on the generic fiber. Shrinking again,
in the good case we have an abelian scheme, and in the toric
case a smooth separated group whose special fibers are tori
(spread out the splitting over a finite separable residue extension
and restrict to its étale locus). All these deletions exclude only
finitely many target residue classes. Each remaining open residue
disk downstairs pulls back to a disjoint union of open residue
disks upstairs by finiteness and smoothness at the points in
question. Each maps finitely étale onto the disk in characteristic
zero. This uses no separability of the map on special fibers.

We detail why the Gauss–Manin summand on each upstairs disk has a
horizontal basis. Use a smooth formal coordinate \(T\) centered at
a lift of its special point, over the integers \(O\) of a finite
extension. Rational frames can be taken regular and invertible
throughout the generic disk by excluding the reductions of their
finitely many exceptional points.

* **Abelian reduction.** Here is the degree-one Taylor argument,
  so ramification of \(O\) imposes no small-radius restriction.
  Compare the abelian scheme over \(O[[T]]\) with the constant
  one from \(T=0\) modulo \(T^{n+1}\). On affine charts of the
  central fiber lift the identity to maps from the constant
  thickening to the varying one, compatibly in \(n\), by smoothness.
  Use an affine cover from the total family with affine intersections.
  In relative de Rham degree one a cocycle consists of closed forms
  \(\omega_i\) and functions \(g_{ij}\) with
  \(dg_{ij}=\omega_j-\omega_i\) and Čech coboundary zero.
  Pull forms back by the local lifts \(h_i\). For the overlap use
  \[
        h_i^*g_{ij}+\int_{h_i}^{h_j}\omega_j .
  \]
  The integral is the formal difference of a primitive near the
  diagonal, zero on the diagonal. In smooth local coordinates
  expand in the differences and integrate along the straight
  segment. A term of difference degree \(d\ge1\) has denominator
  at worst \(d\), by integrating the homogeneous part of degree
  \(d-1\). Closedness gives the primitive identity by differentiation.
  Uniqueness gives coordinate independence and additivity on
  triples of nearby lifts. Thus the formula gives a cocycle and
  changing lifts adds a coboundary. All differences are in \((T)\),
  so \(\operatorname{lcm}(1,\ldots,n)\) clears the coefficient
  denominators through order \(n\).

  For precision, this comparison is horizontal. Lift the relative
  forms to absolute ones over \(O\) and write their pullbacks by
  \(h_i\) as \(\alpha_i+b_i\,dT\). The Gauss–Manin derivative
  is obtained from the \(dT\)-parts of the absolute coboundary.
  Locally its form is \(\partial_T\alpha_i-db_i\). On overlaps
  the derivative of the integral contributes the endpoint
  \(b_j(h_j)-b_j(h_i)\) (here these denote the \(dT\) coefficients
  along the two lifts of the same absolute form), plus the
  integral of the derivative form. This follows by differentiating
  the segment integral, or by integrating the mixed part of the
  absolute exterior derivative. Thus differentiating the comparison
  differs from comparing the derivative by the coboundary of the
  \(b_i\). Work formally before truncating. This proves horizontality
  and the initial map is the identity.

  Choose integral cohomology generators spanning after inversion
  of \(p\), using properness and base change for the abelian scheme.
  The cleared cocycles take values coefficientwise in the fixed
  finite central de Rham module, since the constant complex splits
  coefficientwise. The generators can be taken to be a basis on
  the disk, by spreading a basis at the vertical generic point
  and shrinking the special open. In a fixed central basis the
  comparison coefficients thus grow at most linearly in the index
  in absolute value, up to a constant. They converge on \(|T|<1\).
  The determinant cannot vanish there by local uniqueness for the
  scalar determinant equation. This proves the claimed triviality.

* **Total toric reduction.** After splitting the special torus at
  the chosen point, lift its identity to a map from the constant
  formal torus to the smooth group over \(O[[T]]\), completing
  for \((\pi,T)\) with \(\pi\) a uniformizer. Such compatible lifts
  exist by smoothness and affineness of the source at each nilpotent
  step. No group law on the lift is required. On the generic fiber
  this gives an analytic map from the product of the unit polycircle
  \(|X_1|=|X_2|=|X_3|=1\) with the open disk into the abelian
  family. Indeed the completed source ring consists of series in
  \(T\) with restricted Laurent coefficients over \(O\), converging
  on every smaller closed product.

  Pull back degree-one de Rham classes and take the constant
  Laurent coefficients in the basis \(dX_j/X_j\). Exact relative
  forms have zero such coefficients. On each smaller closed
  product the source is affinoid, so the pulled-back classes are
  represented by global relative forms by affinoid acyclicity.
  The resulting maps glue and are horizontal: pullback commutes
  with the absolute de Rham differential defining Gauss–Manin,
  and in the product taking constant coefficients commutes with
  \(\partial_T\). At zero the invariant forms of the smooth group
  map onto the three residue coordinates, since in integral bases
  the matrix is invertible modulo \(\pi\) by the special identity.
  Thus each rank-two summand, having a nonzero Hodge line, has
  a nonzero horizontal functional.

  The determinant is horizontally trivial by polarization.
  Consequently such a functional gives also a horizontal vector
  spanning its kernel. It is nowhere zero by local uniqueness.
  On any smaller closed disk choose an analytic complement mapping
  to one (the two entries generate the unit ideal). Its derivative
  is a scalar times the horizontal vector. Integrating this scalar
  on a slightly smaller disk gives a horizontal complement, since
  \(|1/j|_p\le j\). Normalize at zero and use uniqueness on overlaps.

**Descent and transfer.** Put \(N=\exp(G)\), with \(N=1\) for
the identity cover. On any of the good residue disks downstairs
a continued horizontal line becomes constant in a horizontal basis
upstairs. Indeed its affine coordinate has zero derivative, hence
is constant as a meromorphic function on a disk. Even for a line
given only after pullback further to a source disk, a horizontal
basis downstairs after taking a finite cover is useful as follows.

On the rescaled closed source disk choose an integral coordinate
model of \(C\) so the lift reduces to a nonconstant rational map
on residue classes away from finitely many exceptions. To see this,
write a nonconstant coordinate as \(P/Q\) with analytic numerator
and denominator. Normalize \(Q\) to Gauss norm one, take a unit
coefficient \(Q_j\), subtract \(P_j/Q_j\) from the quotient and
divide by the Gauss norm scale of the new numerator. Its reduction
is nonzero and cannot be proportional to \(\bar Q\).
Approximate the two scalar choices to strict relative accuracy
in this normalization by algebraic numbers over the local field,
so the model exists over a finite extension. Thus all but finitely
many source residue disks map into good target disks.

Over each such source disk pull back the finite étale \(G\)-torsor.
A connected component need no longer be a disk, but the pulled-back
horizontal basis exists on it, and zero derivative still implies
constancy by local expansions and connectedness. The continued
line in that basis is constant. A horizontal generator is acted
upon by a character of the component stabilizer in \(G\), since
the line descends. Its \(N\)-th tensor power descends, by translating
to the other components and finite étale descent. Hence the scalar
equation \(b'=Nfb\) has a nowhere vanishing analytic solution there,
in the frame \(V^{\otimes N}\). One can exclude reductions of
the finitely many frame exceptions as well.

Define \(P_0=1,\ P_{j+1}=P_j'+NfP_j\). At any center \(z_0\)
in these classes, \(P_j(z_0)/j!\) is a Taylor coefficient of the
unit solution normalized to one at \(z_0\). Its absolute value is
at most one: a zero-free series on the open unit disk is dominated
by its constant term on every smaller closed disk. Therefore
\(\|P_j/j!\|\le1\) on the original closed disk, since a nonzero
normalized reduction polynomial cannot vanish on cofinitely many
residue classes. Evaluation at zero gives convergence of \(y^N\)
on the open disk. Its constant term is one and it is a unit.
This transfers across **all** the excluded residue disks, including
those containing punctures. Taking the binomial root of order
\(N/p^{v_p(N)}\) costs no radius, since the exponent is in
\(\mathbf Z_p\). Exhaustion proves the assertion with \(e=p^{v_p(N)}\).
For \(a>0\) the coefficients of the \(p^a\)-th root have valuations
\(-aj-v_p(j!)\) at index \(j\). Since the unit minus one is bounded
by the source radius, this gives (1).

**Choice of auxiliary prime.** The prime-to-\(\ell\) part of the
exponent of \(\mathrm{SL}_2(\mathbf F_\ell)\) divides
\(\operatorname{lcm}(\ell-1,\ell+1)\), by the split and norm-one
tori and the possible signs of unipotents. Chebotarev over \(F\)
allows degree-one \(\lambda\) with \(\ell\) in any residue class
acting trivially on \(F\cap\mathbf Q(\zeta_m)\) modulo the indicated
modulus \(m\), since higher-degree primes have density zero.
Use \(3\bmod 8\) for \(p=2\). For odd \(p\ge5\) choose a class
different from \(\pm1\bmod p\) if possible. The intersection
is trivial or cubic, and its subgroup has more than two elements
except for the real cubic at \(7\). There use \(8\bmod49\).
At \(3\) use \(2\bmod9\) unless the real cubic of conductor nine
occurs, when \(10\bmod27\) works. These give exactly the stated
upper bounds. \(\square\)

## Consequence for the density test

In the notation of the horizontal minor bound put
\[
   \Lambda=\frac1{3D}\sum_i B_i,\qquad
   \Lambda_0=\frac{4}{5-1/h}
       \left(1-\frac1D-\frac{3-1/D}{2s}\right).
\]
Attainment of the positive-density threshold requires
\(\Lambda>\Lambda_0\), for **every** permitted choice of the vector
radii. Thus it is impossible if
\[
 \frac1{3D}\sum_{i,v:\ e_{iv}>1}
       d_v\big(v_p(e_{iv})+1/(p-1)\big)\log p
           \ \le\ \Lambda_0 .                              \tag{2}
\]
Use any proved exponents, in particular the table, and count only
the selected finite places. In particular full **family** level at
a prime \(\ell>3\) other than the exceptional cyclotomic seven
rules out the method entirely: away from \(\ell\) use the identity
cover, at \(\ell\) use the table. The torsion assumption on the
single counting fiber does not imply this family hypothesis.
Even without extra level only two or three rational characteristics
can now supply the required discrepancy. Inequality (2) is an
exclusion test. Large upper bounds on loss supply no lower bound
on the analytic score or on the ordinary density. [Cusp omission](CM_NEWTON_CUSP_OMISSION.md) excludes attainment in all cases.

## A necessary test on at most fifteen coefficients

Use the primitive generator \(V\) in the logarithmic lattices as
above, in the **original source parameter** \(z\). Write
\(y=1+\sum_{j\ge1}b_jz^j\) and put
\[
 d_N=\max\big(0,\ \max_{1\le j\le N} j^{-1}\log |b_j|_v\big),
 \qquad C_v=(a+1/(p-1))\log p
\]
when \(e=p^a>1\), with \(\log 0=-\infty\). Put both quantities
zero at places where \(e=1\). These numbers \(d_N\) are independent
of a normalized primitive generator: the change is a unit with
constant term one, whose coefficients and inverse coefficients
are integral on the open unit disk. If the generator is constructed
only on strict subdisks, the following estimates apply there in
rescaled coordinates, followed by a limit. For the test as stated
in the original source parameter a generator can be chosen on the
closed disk, since the continued projective data are given on a
neighborhood.

**Corollary (finite coefficient obstruction).** Let \(\rho\) be
the maximal open vector radius capped at one. Then
\[
         d_N\le\log(1/\rho)\le d_N+\frac{C_v}{N+1}.         \tag{3}
\]
In particular, for a disk system reaching the positive-density
threshold, some \(b_j\) must be nonintegral in the following ranges.

| Real cubic field | A necessary index range at some exceptional place |
|---|---:|
| Neither special field | \(1\le j\le9\) |
| \(\mathbf Q(\zeta_9)^+\) | \(1\le j\le12\) |
| \(\mathbf Q(\zeta_7)^+\) | \(1\le j\le15\) |

Indeed \(y^e\) is a unit on the open disk, so any meromorphic
extension of \(y\) there is a unit on its domain. On each smaller
disk this bounds the coefficients by the inverse radius to their
degree, giving the left inequality. For the converse let \(P\)
be the truncation of \(y\) through \(N\). On each radius
\(r<\exp(-d_N)\), \(P\) is a unit dominated by one and so is
\(y^e/P^e\). This last series differs from one in orders at least
\(N+1\), so on a disk of radius \(r'<r\) its difference from one
has norm at most \((r'/r)^{N+1}\). If that bound is less than
\(\exp(-C_v)\), take the binomial root as in (1) and multiply
by \(P\). Taking limits gives (3).

In this application \(D\ge6\). The cubic field is contained in
\(K\), and \(K\) cannot be real at any embedding because of the
full odd prime torsion on the counting fiber. At a real embedding
complex conjugation on the homology lattice of the complex torus
has a negative eigenspace of dimension three by anticommutation
with the complex structure, and a primitive negative eigenvector
stays nonzero modulo the odd prime. Thus \(D\) is even. Using also
\(s\ge4\), we have \(\Lambda_0\ge23/60\). The weighted average
of the error terms in (3) for the corresponding \(N\) in the
table is bounded respectively by
\[
 \frac{3\log2+(3/2)\log3}{10},\qquad
 \frac{3\log2+(5/2)\log3}{13},\qquad
 \frac{3\log2+(3/2)\log3+(7/6)\log7}{16}.
\]
Each is strictly below \(23/60\) (use \(\log2<0.694,\ \log3<1.099,
\log7<1.946\), for example by the exponential series).
Consequently integral jets throughout the indicated range are
incompatible with \(\Lambda>\Lambda_0\). More generally the
weighted average of the measured \(d_N\) must exceed the difference
between \(\Lambda_0\) and the displayed error. This test assumes
the analytic disk and its primitive line frame. It does not certify
continuation from finitely many original Gauss–Manin coefficients.
\(\square\)

## A strict gap at two

**Proposition (Legendre disk).** In the Legendre family pulled
back by \(\lambda=t^2\), let \(t_0\) be a primitive cube root of
unity at two. The horizontal Hodge vector has meromorphic radius
exactly \(1/2\) in \(t-t_0\). Its projective line continues at least
on \(|t-t_0|_2<2^{-3/4}\).

This is a nonconstant elliptic example on a rational base. One may
take three copies with the regular action of an order in a real
cubic field (use the positive trace pairing for a polarization).
Those factors are linked. The example tests the local lifting step
and makes no independence or global score assertion.

Use the [Legendre system](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
with second coordinate divided by two. With \(L=\lambda(1-\lambda)\)
the connection equation is
\[
 Y'=\tfrac12 M Y,\qquad
 M=\begin{pmatrix}0&-1/L\\-1&2L'/L\end{pmatrix},\qquad
 Y(\lambda_0)=e_1,\qquad \lambda_0=t_0^2 .
\]
Here primes mean differentiation in \(\lambda\). All entries have
integral expansions on the open unit disk as \(L(\lambda_0)\) is
a unit. Set \(D_0=I,\ D_{n+1}=2D_n'+D_n M\).
Then \(Y^{(n)}=2^{-n}D_nY\) and \(\bar D_n=\bar M^n\).
In \(\lambda=\lambda_0+4Z\), the \(n\)-th term has factor
\(2^n/n!\) of valuation the number of ones in the binary expansion
of \(n\). Hence on the level of formal series
\[
 \overline{(Y-e_1)/2}=\sum_{k\ge0}\bar M(\lambda_0)^{2^k}e_1 Z^{2^k}.
\]
Substitute \(t=t_0+2z\), so \(Z=t_0z+z^2\).
With \(c=1/\overline{L(\lambda_0)}\) the first coordinate in degree
\(2^k,\ k\ge2\), becomes
\[
 c^{2^{k-1}}\bar t_0^{2^k}+c^{2^{k-2}}
       =c^{2^{k-2}}(c\bar t_0^4+1)^{2^{k-2}}\ne0 .
\]
Indeed \(c\bar t_0^4=\bar\lambda_0/(1-\bar\lambda_0)\ne1\)
in characteristic two. Thus the series has radius exactly one in
\(z\). A meromorphic continuation to a larger disk of \(t\)-radius
below one could have no poles, by comparing leading orders in
the regular first-order equation. This proves the vector assertion.

For the line use the tensor square. Its equation has matrix
\(N/2\) for \(N=M\otimes I+I\otimes M\).
In characteristic two \(\bar M^2=(1/\bar L)I\), hence
\(\bar N^2=0\) identically. The operator \(P\mapsto 2P'+PN\)
on integral matrix series therefore has square divisible by two.
The corresponding \(D_n\) for the tensor square is divisible by
\(2^{\lfloor n/2\rfloor}\). Dividing by \(2^n n!\) gives radius
at least \(2^{-3/2}\) in \(\lambda-\lambda_0\). On the stated
\(t\)-disk both \(2t_0(t-t_0)\) and \((t-t_0)^2\) are strictly
smaller than this radius. Ratios of the tensor coordinates recover
the line. On strict closed disks clearing poles of the ratio gives
exactly the common germ multiplier allowed in the disk test.

The [finite check](verify_cm_newton_line_gap.py) uses exact
recursion over \(\mathbf Q[t_0]/(t_0^2+t_0+1)\) before substitution
and reduction of the scaled series modulo two.
It checks both coordinates through order 256 in \(z\), with nonzero
first-coordinate reductions in degrees \(4,8,\ldots,256\).
It does not establish a radius by finite sampling.

The guaranteed separation gives a log ratio approaching
\((\log 2)/4\). Even if supplied at every dyadic place for all labels,
that amount alone is below \(\Lambda_0\): for \(s\ge4,D\ge3\)
and \(h\ge1\) the latter is at least \(4/15\). The example gives
a lower bound on separation, not an upper bound on the projective
radius. In particular it does not show that the necessary loss
can be realized together with a sufficiently high global score.
