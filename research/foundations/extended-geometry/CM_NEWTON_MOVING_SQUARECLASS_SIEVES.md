# Two sieves for moving Frobenius cofactors

Let \(B/K\) be a polarized abelian threefold with geometric rational
endomorphism algebra a totally real cubic field \(F\), all defined over
\(K\). Put \(L=F^{\rm nor}\). Count good absolute degree-one primes
\(v\) with \(X/2<p=Nv\le X\) split in \(F\), outside fixed exceptional
sets. At exactly one failed factor put
\[
 b_v=N_F(a_v)/p,\qquad d_v=-N_F(a_v^2-4p)/p,\qquad
 c_v=\operatorname{sf}(d_v),
\]
where \(a_v\) is the relative trace and sf denotes positive squarefree
part. These are integers with \(0<|b_v|\le8\sqrt p\),
\(0<d_v\le64p^2\), both prime to \(p\). We use the
[relative Frobenius description](CM_NEWTON_DYADIC_FROBENIUS_FIELD_ISOLATION.md).
All upper bounds are in the ambient prime count. No equidistribution
conditioned on failure is used.

**Theorem (moving lists).** Let \(0\le\delta<1/13\).
For any list of at most \(X^\delta\) positive squarefree integers,
the number of one-failure places with \(c_v\) on the list is
\[
                 \ll_{B,K,\delta,\epsilon}
                 X^{1-(1-13\delta)/14+\epsilon}.
\]
Thus the same power saving applies to \(c_v\le p^\delta\), and
to [return isogenies](CM_NEWTON_SPLIT_ISOGENY_RETURNS.md)
of degree at most \(p^\delta\), since a short return forces
\(c_v\) at most its degree. Even a single class may vary at full
Weil size. This improves the [projective square sieve](CM_NEWTON_FROBENIUS_DISCRIMINANT_SIEVE.md)
in both the degree cost and the aggregation of classes.

**Theorem (moving subspaces and simultaneous independence).**
Let \(V\subset L^\times/L^{\times2}\) have dimension \(r\), possibly
depending on \(X\). For \(z_v=b_v,-d_v,-b_vd_v\) respectively put
\(j=1,1,2\). The number of one-failure places with \([z_v]\in V\) is
\[
 \ll_{B,K}\frac{X}{\log X}
       \min\left(1,\left(\frac{\log(2+r)}{\log X}\right)^j\right).
\]
In particular a fixed positive proportion of one-failure places
in the dyadic interval forces at least \(X^\eta\) places for some
\(\eta>0\) depending on the proportion and the fixed data, whose
fields
\[
 L\left(\sqrt{\sigma(a_v)^2-4p}\ (\sigma:F\hookrightarrow L),
                        \sqrt p,\sqrt{b_v}\right)
\]
have joint degree \(32^k\) over \(L\) for \(k\) selected places.
This improves the [logarithmic subfamily bound](CM_NEWTON_DYADIC_FROBENIUS_FIELD_ISOLATION.md#growing-disjoint-subfamilies-of-augmented-fields)
and includes the trace cofactor. Neither theorem excludes the
unrestricted bulk.

## Arithmetic inputs and their scope

We use [OpenAI, ERH, Theorem 1.1 and Corollary 1.2](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf)
as an external theorem. Theorem 1.1 puts the zeros in the open
critical strip of **every** number-field Dedekind zeta function on
the critical line. Corollary 1.2 covers finite-order Hecke zeros
and finite-image Artin zeros and poles in the strip. This does
not supply Artin holomorphy or GRH for arbitrary symmetric powers
of the rank-two compatible systems. We use only Theorem 1.1,
including for nonnormal fields. The pin matches the PDF blob
`6d405a2fb3399f6a47c2b7ce703a712a78b405cd`.
The [release history](https://github.com/openai/math/blob/main/history.md)
checked on 13 December 2026 listed the December 12 release.
This is a statement and application check, with no local kernel
replay or independent verification of the full ERH proof.

For an extension \(M/J\) Galois and a conjugacy class \(C\),
[Lagarias–Odlyzko, Theorem 1.1](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf)
bounds the error for \(\pi_C(x)\) about
\((|C|/|G|)\operatorname{Li}(x)\) by an absolute constant times
\[
 (|C|/|G|)\sqrt x\log(|D_M|x^{[M:\mathbf Q]})+\log|D_M|.
 \tag{1}
\]
In particular we can count prime ideals of an arbitrary field
by taking the trivial extension. For fields below contained in
torsion fields of level \(m\) with fixed base data, ramification
is supported on a fixed set and primes dividing \(m\).
For degree \(n\ll m^{O(1)}\), \(\log|D_M|\ll n\log(2m)\):
locally the different exponent is at most \(e-1+e v_\ell(e)\)
by the Eisenstein derivative over the unramified part. For
nonnormal subfields use the root discriminant bound of the
containing Galois closure of polynomial degree, by the tower law.
For a Galois closure the ramification index divides its degree,
so the sum of the \(v_\ell(e)\log\ell\) costs is logarithmic.

At all sufficiently large auxiliary primes, simultaneously with
any fixed finite Galois conditioning extension, use the product
of the full common-determinant groups. Indeed
[Serre, Theorem 1 and §3.1](https://www.college-de-france.fr/media/jean-pierre-serre/UPL8570957518086251784_independance.pdf)
gives independence after finite extension by bounded rank and
potential semistability. Apply this over the conditioning field.
[Lombardo, Theorem 1.4](https://arxiv.org/pdf/1411.1703)
over the resulting fixed field still applies by the geometric
endomorphism hypothesis, beyond its fixed bound, ramification
and the order index. Hence the subgroup fixing the conditioning
field already surjects onto every such finite product, proving
the assertion on every conditioning coset.

## A bounded character with a low-degree prime count

Write \(Y=X^\theta\), \(\theta=(1+\delta)/14\), and take the
\(P\asymp Y/\log Y\) primes \(\ell\in[Y,2Y]\) split in \(L\).
For the quadratic character \(\chi_\ell\) and a residual Frobenius
tuple \(g\) at \(v\), define
\[
 T_\ell(v)={\bf1}_{\chi_\ell(p)=-1}\chi_\ell(-p)
                \prod_{i=1}^3(\#\operatorname{Fix}_{\mathbf P^1}(g_i)-1).
\]
At nonsquare determinant no discriminant vanishes. The fixed-line
counts are zero or two, so \(|T_\ell|\le1\) everywhere and
\(T_\ell(v)=\chi_\ell(c_v)\) on that determinant range for
one-failure places. This cutoff removes the scalar-matrix error
of size \(\ell\) in each permutation character. By (1) in
\(L(\sqrt p)/\mathbf Q\), uniformly in \(p\) in the interval,
\(\chi_\ell(p)=-1\) for \((1/2+o(1))P\) of these primes.
Here \(p\) is unramified in \(L\), the quadratic field is disjoint,
and the compositum has bounded degree and log discriminant \(O(\log X)\).

For distinct auxiliary primes we claim
\[
       \sum_v T_\ell(v)T_{\ell'}(v)\ll \sqrt X\,Y^6\log(2X).
 \tag{2}
\]
The sum here is over **all** degree-one places of \(K\) in the
interval outside fixed bad primes, dropping the split condition.
Expand the two products of fixed-line counts minus one. For each
term the tuple of chosen lines is a transitive set of size
\(n\le(\ell+1)^3(\ell'+1)^3\), since the individual special linear
groups already act transitively. Its stabilizer cuts out a field
\(J/K\) of degree \(n\). The product of fixed-line counts counts
the relative degree-one primes of \(J\) above \(v\), by Frobenius
orbits. In the stabilizer both determinant squareclasses are
independently surjective, by triangular matrices. Thus the two
nonsquare conditions on these primes have joint mass \(1/4\)
in a biquadratic extension of \(J\). The signs \(\chi_\ell(-p)\)
are constant under those conditions. Applying (1) gives a common
main term up to the expansion signs, and error
\(O(n\sqrt X\log(2X))\). Removing absolute higher degrees costs
\(O(n\sqrt X)\) by counting rational characteristics up to
\(\sqrt X\). The common terms cancel by the alternating sum.
This proves (2) without summing a degree-\(Y^{18}\) class table.

## Summing the list before bounding correlations

Discard repetitions and entries above \(64X^2\), leaving \(R\)
entries \(c\). Each hit contributes \(\gg P^2\) to
\[
       \sum_v\sum_c \left|\sum_\ell T_\ell(v)\chi_\ell(c)\right|^2.
\]
Use the same enlarged ambient set as in (2). The diagonal costs
\(O(RPX)\). Put \(B_{\ell\ell'}=\sum_c\chi_\ell(c)\chi_{\ell'}(c)\).
Then
\[
 \sum_{\ell,\ell'}B_{\ell\ell'}^2
  =\sum_{c,c'}\left(\sum_\ell\chi_\ell(cc')\right)^2
  \ll_L RP^2+R^2Y\log^2(2X).
\]
Indeed only \(O_L(R)\) pairs have \(\sqrt{cc'}\in L\), by the
finite number of quadratic subfields and uniqueness of squarefree
representatives. For every other pair use (1) on
\(L(\sqrt{cc'})/\mathbf Q\), taking the difference of the two
classes above the identity of \(L\). The log discriminant is again
\(O_L(\log X)\). Primes dividing \(cc'\) contribute zero to the
character sum and at most \(O_\theta(1)\) omitted primes.
Cauchy–Schwarz bounds the sum of absolute matrix entries by
\(P\) times the square root of the display. Thus after division
by \(P^2\), (2) bounds the hit count up to logarithmic factors by
\[
          RX/Y+\sqrt X\,Y^6(\sqrt R+R/\sqrt Y).
\]
Since \(\delta<\theta\), the chosen \(\theta\) balances the first
two powers at \(1-(1-13\delta)/14\). This proves the first theorem.

## Sifting away a moving linear span

Take \(U=|N_F(a_v)|,\ W=-N_F(a_v^2-4p)\) on the ambient primes.
At a large auxiliary prime \(\ell\), use one of three witness events:
\[
 (v_\ell(U),v_\ell(W))=(1,0),\quad (0,1),\quad
                      \text{either of these}.
\]
Assign valuation infinity at zero. These events depend only on level
\(\ell^2\). Their masses are
\(\rho_\ell=j r_\ell/\ell+O(\ell^{-2})\), where \(r_\ell\) counts
degree-one primes over \(\ell\) in \(F\). To see this, condition on
the uniform common determinant. In a component of size \(q\) the
trace \(t\) has probability
\((q+\chi_q(t^2-4d))/(q^2-1)\) by counting the two off-diagonal
entries. Trace zero and discriminant zero are incompatible there,
and each has mass \(1/\ell+O(\ell^{-2})\) in degree one after
averaging over \(d\). Higher degrees and double hits cost
\(O(\ell^{-2})\). A nonscalar hit lifts to order at least two
with probability \(1/\ell\) in degree one, since the trace and
determinant differentials are independent and the discriminant
derivative in trace is nonzero at its roots. Scalar mass is
\(O(\ell^{-3})\). This verifies the
[local counts](CM_NEWTON_SPLIT_COFACTOR_PRIME_FACTORS.md#local-probabilities).

Consider the rational squareclasses mapping to \(V\). They form
a space of dimension at most \(r+O_L(1)\), by the quadratic
subfield argument. Inside it take the span of the classes actually
counted, with a basis chosen among those classes. Every basis
integer has absolute value \(O(X^{5/2})\). The union \(S_0\) of
their prime supports satisfies
\[
             \sum_{\ell\in S_0}\log\ell\ll_L (r+1)\log X.
\]
At every large \(\ell<X/2\) outside this set, a counted prime
must avoid the corresponding witness, since division by \(p\)
and a sign do not affect its parity.

First assume \(r\ge c_0\log X\) for any sufficiently small
fixed \(c_0>0\). Use \(Z=X^{1/500}\), \(y=Z^a\) with \(a>0\)
a sufficiently small absolute constant. Retain the large auxiliary
primes through \(y\) outside \(S_0\) with positive \(\rho_\ell\).
For a squarefree product \(m\le Z^2\) of these primes, the count
with all its witnesses equals the split main term times
\(\prod_{\ell\mid m}\rho_\ell\), with error
\(O(\sqrt X\,m^{20}\log^2(2X))\). Indeed the field \(KLK(B[m^2])\)
over \(K\) has degree \(O(m^{20})\) by the common determinant
description. Sum (1) over classes, retaining the class mass in
the first term and using at most the degree many classes for the
additive term. The higher-degree removal is harmless.

Here is the upper sieve explicitly. For each witness indicator \(I_\ell\)
put \(f_\ell=(\rho_\ell-I_\ell)/(1-\rho_\ell)\),
\(g_\ell=\rho_\ell/(1-\rho_\ell)\). Extend both multiplicatively to
squarefree products. In the independent model \(f_m\) are orthogonal
with mean squares \(g_m\). On avoidance
\(\sum_{m\le Z}f_m=G:=\sum_{m\le Z}g_m\). Summing the square and
dividing by \(G^2\) therefore bounds the count by
\[
           O\left(\frac{X}{G\log X}
                    +Z^{44}\sqrt X\log^2(2X)\right).
\]
Indeed each pair of products expands in indicators at levels dividing
their least common multiple, with coefficient absolute sum at most
\(mn\le Z^2\) for indices \(m,n\), by taking all auxiliary primes
large and using \(I_\ell^2=I_\ell\). The error saves a fixed power.

The full product \(\prod(1+g_\ell)\) loses at most half its mass
on restricting to \(m\le Z\), since the mean of \(\log m\) is
\(\sum\rho_\ell\log\ell\ll\log y\) and \(a\) can be taken small.
The prime ideal theorem in fixed \(F\) with the error from (1)
gives \(\sum_{\ell\le t}r_\ell/\ell=\log\log t+O_F(1)\)
by partial summation. The omitted support costs at most
\(\log\log(2+r)+O_{L,c_0}(1)\) in this sum: up to
\((2+r)^3\) use the same estimate, above it use the bound on
\(\sum_{S_0}\log\ell\) and \(r\ge c_0\log X\). Consequently
\(G\gg(\log X/\log(2+r))^j\), as claimed.

For smaller ranks a separate elementary square sieve avoids any
support loss. For each of the three signed quantities there are
\(O_L(2^r)\) possible rational classes. For an individual class
with signed squarefree representative \(c\), use split auxiliary
primes \(\ell\asymp Y_0=X^{1/100}\). Test the quadratic character
of \(c\) times the residual expression for \(z_v\), using
\(d^{-1}\prod t_i\) for \(b_v\) and
\(d^{-1}\prod(t_i^2-4d)\) for \(-d_v\), with \(d\) the common
determinant. The test is one on a hit except at \(O(1)\) primes
by the polynomial sizes. Its group mean is \(O(1/\ell)\):
for either expression containing the trace norm, simultaneous
scalar multiplication by a nonsquare reverses the character
and gives mean zero. For the discriminant alone, at fixed \(d\)
the average of \(\chi_\ell(t^2-4d)\) in one factor is
\(-\#\{t:t^2=4d\}/(\ell^2-1)\) by the trace count and
\(\sum_t\chi_\ell(t^2-4d)=-1\) (count \((t-u)(t+u)=4d\)).
Use independence across two distinct auxiliary primes. Squaring
the sum of tests on all ambient primes and dividing by the square
of the number of auxiliary primes costs
\[
 O(X\log X/Y_0+X/Y_0^2+\sqrt X\,Y_0^{20}\log^2(2X))
\]
by (1) at level \(\ell\ell'\) for the off-diagonal terms.
This saves a power even after summing the classes if \(c_0=1/200\).
It completes the estimate, with the trivial count for large ranks.

Now start with a positive proportion, select distinct characteristics
and use the [five-color isolation](CM_NEWTON_DYADIC_FROBENIUS_FIELD_ISOLATION.md#isolating-the-residue-characteristics).
This retains a fixed positive proportion. At each step take for \(V\)
the span of the two cofactor classes of each selected place. Until
\(X^\eta\) places have been selected the union of the three bad
sets has size at most \(O_{B,K}(\eta+\eta^2+o(1))X/\log X\).
Choose \(\eta\) small enough to leave another place. This constructs
\(2k\) independent classes. Every selected characteristic is larger
than all \(|b_v|\) for large \(X\) and divides none of the \(d_v\).
At places over that characteristic the three corresponding
discriminants have the three singleton parity tests, all other
generators giving zero. Hence the \(3k\) discriminants are independent
modulo the \(2k\) classes. The product of each triple equals
\(-p d_v\), so adjoining the indicated roots gives precisely this
rank \(5k\) Kummer extension. This proves the second theorem.

## Other consequences and limits of the import

The same Dedekind theorem supplies the zeta hypotheses of the
[trace sieve](CM_NEWTON_TRACE_COFACTOR_SIEVE.md) including the
varying bounded-degree splitting fields, the
[thin-set estimate](CM_NEWTON_SPLIT_THIN_TRACE_EXCLUSIONS.md),
the [square-root strips](CM_NEWTON_MOVING_COFACTOR_PROFILES.md)
and the [relative field ramification law](CM_NEWTON_FROBENIUS_DISCRIMINANT_SIEVE.md).
In particular the trace range \(\delta<1/10\) and profile width
\(\nu<1/42\) no longer need a separate GRH conjecture. The latter
uses Malik–Prabhu's stated general-field version in Remark 2,
whose detailed proof there is given only over the rationals.

For the [joint normal laws](CM_NEWTON_SPLIT_COFACTOR_PRIME_FACTORS.md),
the image argument above works with any fixed conditioning extension.
For the absolute normal closure \(M_m\) there, the fixed number
of conjugate torsion fields gives degree \(n\ll m^{O(1)}\).
Its log discriminant is \(O(n\log(2m))\) and root discriminant is
\(m^{O(1)}\) for \(m\ge2\). For \(m=(\log X)^{o(1)}\) all three
are \((\log X)^{o(1)}\). Thus even before the ERH import,
Lagarias–Odlyzko Theorem 1.3's threshold
\(\log X\ge10n(\log|D_{M_m}|)^2\) holds. Theorem 1.4 in the
absolute normal case bounds \(1-\beta_0\) below by
\(\min((4\log|D_{M_m}|)^{-1},(c_5|D_{M_m}|^{1/n})^{-1})\)
if an exceptional zero occurs. Both errors after summing classes
are \(O(X\exp(-c(\log X)^{1/3}))\). For \(m=X^{o(1)}\), (1)
gives summed error \(X^{1/2+o(1)}\). The fixed-coset weight is
bounded by \([K:\mathbf Q]\). These bounds suffice for every fixed
moment at the two respective cutoffs. For the increasing Bonferroni
order in the squareclass corollary, its smaller cutoffs give
\(n,\log |D|,|D|^{1/n}\le(\log X)^{1/10}\) in the first case
or \(n\le X^{1/20}\) in the second, and the term counts there still
leave the stated savings. This checks the growing-level inputs.
The new moving-subspace estimate gives the stronger ambient
\(O((\log X)^{-j})\) exceptional fraction for fixed subgroups.
The [pairwise Sato–Tate result](CM_NEWTON_SATO_TATE_COFACTOR_BULK.md)
removes sub-Weil cofactor ranges over its totally real bases. Its
fixed-scale distribution does not contradict polynomially many
independent squareclasses at full size. In particular neither
independence conclusion supplies the moving trace cancellation
needed for ordinary density one.

## Finite regression

From this directory run
`python3 -I verify_cm_newton_flag_sieve.py` with assertions enabled.
An internal run on CPython 3.12.3 enumerated every invertible matrix
for primes 3, 5, 7, 11 and 13, respectively 48, 480, 2016, 13200
and 26208 matrices. It counted fixed projective points directly,
checked zero centered sum at each determinant and verified that
exactly the scalar matrices violate the uncut character identity.
For example (I) at 3 fixes four lines and has zero discriminant.
This checks the local cutoff only. The estimates use the proof above.
