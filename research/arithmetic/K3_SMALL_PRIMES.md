# Two small primes for a rank-one K3 surface

Let \(X/\mathbf Q\) be a projective K3 surface. Write \(N_X\) for its
geometric Néron–Severi lattice, \(T_X=N_X^\perp\) in integral second
cohomology with twist \(1\), and \(E_X=\operatorname{End}_{\rm Hdg}(T_{X,\mathbf Q})\).
Use the cup product throughout. A Hodge isomorphism here is rational
and need not preserve the pairing. For good reduction at \(s\) let
\(\rho_s\) and \(\delta_s\) be the rank and signed determinant modulo
rational squares of the **geometric** Néron–Severi lattice of the reduction.
Take \(B\ge1\) integral, divisible by every bad prime. Extra exclusions
are allowed. For several surfaces use the union of their bad primes.

**Theorem (Two ordinary primes).**

Assume the imported Dedekind ERH and the rank-one uniform residual image
statement below. If \(\operatorname{rk}N_X=1\) and \(E_X=\mathbf Q\), there
are distinct primes
\[
 p,q\ge5,\qquad \gcd(pq,B)=1,\qquad
 \max(p,q)\ll(\log(2B))^2
\]
of ordinary reduction with
\[
                 \rho_p=\rho_q=2,\qquad \delta_p\ne\delta_q .
\]
All geometric divisor classes on both reductions are Frobenius fixed.
One auxiliary prime, fixed independently of \(X,B\), already distinguishes
the two determinant classes locally. Conversely, the two ranks and
distinct square classes at any two good primes at least five certify
**both** hypotheses on \(X\).

[Charles, Proposition 18 and Remark 19](https://arxiv.org/pdf/1111.4117)
give infinitely many such ordinary pairs in this case. His proof in
§4 separates the local discriminants by controlling eigenspaces in
sufficiently small neighborhoods. To bound the primes uniformly, we
force both types of eigenspace at the first residual level. The degree
of the resulting field is then absolutely bounded. We use a smoothed
Chebotarev theorem that counts enough primes to discard every exclusion.

The companion results below give [simultaneous pairs and squared trace
tests](#simultaneous-certificates) and a [single-prime Hodge test at
arbitrary Picard ranks](#a-single-prime-at-arbitrary-picard-ranks).
The constants depend on the indicated uniform cutoffs. No practical
numerical search limit is claimed.

## A class outside a prescribed set

**Lemma (Prime with exclusions).**

Let \(L/\mathbf Q\) be finite Galois of degree \(n\le N\), unramified
outside the primes of an integer \(m\ge2\). Under Dedekind ERH, every
conjugacy class occurs at some \(s\nmid m\) with
\[
 s\le U(N,m):=
 \left(1.075N\log(Nm)+\sqrt{2Nk\log(Nk)}+2N+15\right)^2,
 \qquad k=\omega(m).
 \tag{1}
\]
In particular \(U(N,m)\ll_N\log^2(2m)\).

We use exactly the [imported ERH, Theorem 1.1](../foundations/extended-geometry/CM_NEWTON_MOVING_SQUARECLASS_SIEVES.md#arithmetic-inputs-and-their-scope)
for Dedekind zeta functions. The unsmoothed bound in
[Grenié–Molteni, Theorem 1.1](https://arxiv.org/pdf/1709.07609)
has a \(\log x\) multiplying the discriminant term. Use instead their
[bound for the \(k+1\)-st prime, v2, theorem on p. 2](https://arxiv.org/pdf/1906.01994#page=2).
For \(g=n/|C|\), there are at least \(k+1\) distinct unramified primes
in the class \(C\) up to
\[
 \left(1.075\log|D_L|+\sqrt{2gk\log(gk)}+2g+15\right)^2 .
\]
The base is \(\mathbf Q\), so these are rational primes. At most \(k\)
divide \(m\), including those unramified in \(L\). For geometric Frobenius
request the inverse of the arithmetic class.

At a ramified prime \(t\), the different exponent over the maximal
unramified local subextension is at most \(e-1+e v_t(e)\), where \(e\)
is the ramification index. Indeed a uniformizer generates the totally
ramified extension, and the nonzero terms of the derivative of its
Eisenstein polynomial evaluated there have distinct valuations modulo
\(e\). The leading term gives the upper bound. Taking norms and summing
over places gives \(v_t(D_L)\le n(1-1/e+v_t(e))\), since \(L\) is Galois.
As \(e\mid n\), we have \(\log|D_L|\le n\log(mn)\). This proves (1)
using \(g\le N\), and \(k\le\log m/\log 2\) gives the asserted order.
\(\square\)

## Two fixed lines in the commutator group

**Lemma (Residual rotations).**

Let \(r\ge1\), let \(\ell>10^6+10r\) be prime and let \(V\) be any
nondegenerate quadratic space of dimension 21 over \(\mathbf F_\ell\).
Prescribe either square class for the norm of a line. Given a set
\(S\subset\mathbf F_\ell\) of size at most \(45+2(r-1)\), there is
\(g\in\Omega(V)=[\operatorname{SO}(V),\operatorname{SO}(V)]\) with

- a simple eigenvalue \(1\) on a line of the prescribed type,
- all other eigenvalues of multiplicative order greater than \(882\),
- \(\operatorname{tr}g\notin S\).

A hyperbolic plane represents both nonzero types. Choose the desired
line \(D\) there. Split \(D^\perp\) into nine hyperbolic planes and one
nondegenerate plane, which can be split or anisotropic. Indeed over
a finite field of odd order every nondegenerate ternary form is isotropic.
For a diagonal form, the sets of values of \(ax^2\) and \(-c-by^2\)
both have size \((\ell+1)/2\) and meet. Split off a hyperbolic plane
and repeat.

On a split plane take the rotations \(\operatorname{diag}(z,z^{-1})\)
with \(z\in\mathbf F_\ell^\times\). The form of an anisotropic plane is a
multiple of \(x^2-dy^2\) for a nonsquare \(d\). Use multiplication by
a norm-one \(z\in\mathbf F_{\ell^2}^\times\), again with eigenvalues
\(z,z^{-1}\). The parameter groups have orders \(\ell-1,\ell+1\).
In the first case swap the isotropic coordinates, and in the second
apply field conjugation. This involution inverts the rotations and
has determinant \(-1\). Extend it by \(-1\) on \(D\) and identity
elsewhere to get \(j\in\operatorname{SO}(V)\). For a rotation \(h\)
extended by identity,
\[
                         h j h^{-1} j^{-1}=h^2 .
\]
Thus every square in either rotation group lies in \(\Omega(V)\).

Each group offers at least \((\ell-1)/2\) squares. At most
\(\sum_{a=1}^{882}a=389403\) elements have order at most \(882\),
by counting roots of \(z^a=1\). Choose rotations with square parameters
of higher order on nine planes. On the last plane the total trace
has the form \(c+z+z^{-1}\). Each forbidden value costs at most two
parameters. The stated cutoff leaves a choice. The product of rotations fixes
exactly \(D\), with algebraic multiplicity one. \(\square\)

## From a residual line to a geometric divisor

Write \(T_{X,\ell}=T_X\otimes\mathbf Z_\ell\). Take \(r=1\) and fix \(\ell\) as in the lemma, also above
\(C_{\rm im}(1)\) of the [uniform image theorem, (1) and (3)](K3_UNIFORM_IMAGE.md).
We use only nondegeneracy and
\[
 \bar\rho_{X,\ell}(G_{\mathbf Q})\supseteq\Omega(T_X/\ell T_X).
\]
Changing minus cup product to cup product preserves the group and the
distinction between the two types. The primitive ample generator \(v\)
is Galois fixed since Galois preserves the ample ray. Its square is a
unit at \(\ell\) by the same cutoff, so twisted cohomology splits
integrally there as \(\mathbf Z_\ell v\perp T_{X,\ell}\).

Apply the lemma for both types with
\(S=\{a-1:-22\le a\le22,\ a\in\mathbf Z\}\bmod\ell\).
Take the conjugacy classes in the **actual** image. Every conjugator
is orthogonal, so the line types survive and the classes are disjoint.
The residual field over \(\mathbf Q\) has degree at most \(\ell^{441}\)
and is unramified outside \(m=6\ell B\) by smooth proper base change.
No field used to construct the spin representation has to be adjoined.
By (1) each class occurs at a prime \(s\nmid m\) bounded by
\(U(\ell^{441},6\ell B)\). These give distinct \(p,q\).

Let \(A_s\) be geometric Frobenius on twisted cohomology. The untwisted
trace \(a_s\) is integral with \(|a_s|\le22s\), and the characteristic
polynomial is integral before twisting. See
[Bogomolov–Zarhin, §1.1 and Lemma 1.4](https://arxiv.org/pdf/0902.1548).
If \(s\mid a_s\), then \(\operatorname{tr} A_s=a_s/s\) is an integer
in \([-22,22]\), excluded modulo \(\ell\) by the trace condition on
\(T_X\) and the extra \(1\) on \(v\). Thus the reduction is ordinary.

On \(T_{X,\ell}\), the determinant is \(+1\) because it is a sign
reducing to \(+1\). Reciprocal pairing in odd dimension forces an
eigenvalue \(1\), simple by reduction. The characteristic polynomial
on this summand is rational of degree 21, by twisting and dividing
out \(t-1\) on the ample line. A root of unity of order \(a\) therefore
has \(\varphi(a)\le21\), so \(a\le2\varphi(a)^2\le882\).
The inequality follows by multiplying \(t^b/\varphi(t^b)^2\) over
prime powers, each at most one except for \(2^1\), which contributes
two. Such a root retains its order modulo \(\ell\) since \(\ell>882\).
The residual condition excludes every order except one.

Let \(w_s\) generate the intersection of the rational fixed line in
\(T_{X,\ell}\otimes\mathbf Q_\ell\) with the lattice. This generator
is primitive by saturation, so it reduces to a generator of the
prescribed line. In particular \(w_s^2\) is a unit of the prescribed
square type. Here and below a vector square denotes its self-pairing.

The [divisor Tate theorem, Charles, Corollary 2](https://arxiv.org/pdf/1206.4002)
applies since \(s\ge5\). It identifies the two-dimensional fixed
space with the span of divisors over \(\mathbf F_s\). Every geometric
divisor is fixed by a power of Frobenius, and there are no other
root-of-unity eigenvalues. Thus the geometric rank is two and Frobenius
fixes the whole lattice, which is torsion-free. In local square classes,
\[
                      \delta_s=[v^2 w_s^2]\quad
                 \text{in }\mathbf Q_\ell^\times/\mathbf Q_\ell^{\times2}.
 \tag{2}
\]
The two vectors need only be a rational local basis since a change
of basis multiplies the determinant by a square. The factor \(v^2\)
is common, and the two unit types remain distinct over \(\mathbf Q_\ell\).
This proves the existence assertion.

## Checking the certificate from point counts

For any two good primes as in the converse, specialization injects
rational divisor classes and preserves intersections, by compatibility
of cycle classes with smooth proper base change and nondegeneracy in
characteristic zero. Rank two upstairs would make both injections
isometries over \(\mathbf Q\), contrary to the distinct discriminants.
Projectivity gives rank at least one. This is the argument of
[van Luijk, proof of Theorem 3.1](https://arxiv.org/pdf/math/0506416v2#page=4).
Now \([E_X:\mathbf Q]\mid21\). By Zarhin as recalled in
[Charles, §2.2 and Theorem 1(2)](https://arxiv.org/pdf/1111.4117#page=3),
\(E_X\) is totally real or CM. Odd degree excludes CM and makes the
dimension over \(E_X\) odd. Applying the specialization inequality
and divisor Tate at either prime gives \(2\ge1+[E_X:\mathbf Q]\).
This proves the converse.

Here is a test using only the two full twisted Frobenius polynomials.
Write \(P_{X,s}(t)=\det(tI-A_s)\). From point counts over
\(\mathbf F_{s^j}\), \(1\le j\le22\), the trace formula gives
\[
  \operatorname{tr}(A_s^j)
     =\frac{\#X_s(\mathbf F_{s^j})-1-s^{2j}}{s^j}.
\]
Newton identities recover \(P_{X,s}\). At the primes constructed above
\[
             P_{X,s}(t)=(t-1)^2 R_s(t)
 \quad\text{with }R_s\text{ free of cyclotomic factors}.
\]
This polynomial condition alone gives rank two. Indeed an ample line
splits off over \(\mathbf Q_\lambda\) for any prime \(\lambda\ne s\),
so the other \(1\) is simple on its complement. Apply divisor Tate as
above. One may check the degree-20 remainder by testing
\(\Phi_a\) with \(\varphi(a)\le20\), hence \(a\le800\).

The [alternating form calculation](ZHENG_QUARTIC.md#discriminants-by-an-alternating-form)
gives the local class
\[
           \delta_s=[-R_s(1)R_s(-1)]
             \quad\text{in }\mathbf Q_\lambda^\times/\mathbf Q_\lambda^{\times2}.
 \tag{3}
\]
Indeed on the orthogonal complement \(W\) of the divisor plane,
\(A_s-A_s^{-1}\) is invertible and skew-adjoint. Composing with the
pairing gives an alternating form of square determinant. The operator
has determinant \(R_s(1)R_s(-1)\) since \(\dim W=20\) and
\(\det(A_s|_W)=1\) by reciprocal pairing. The full determinant is
\(-1\) modulo squares by comparison with the unimodular K3 lattice
of signature \((3,19)\). This proves (3). It also gives the rational
class, since a rational nonsquare stays nonsquare at infinitely many
primes by Chebotarev in its quadratic field. For the constructed pair
the difference is already visible at \(\lambda=\ell\) by (2).
No knowledge of \(v^2\) is needed to run the test.

For example, the [two quartic reductions at 5 and 7](ZHENG_QUARTIC.md)
have \(R_s(1)R_s(-1)=81/5^2,288/7^2\), respectively. Formula (3)
returns \(-1\) and \(-2\) modulo squares, already distinct at \(3\).
Both untwisted traces are \(s\) in that example. Ordinarity is an
extra feature of the existence theorem and unnecessary for the test.

## Simultaneous certificates

**Theorem (Common primes and Hodge separation).**

Fix \(r\) rank-one surfaces over \(\mathbf Q\) with scalar Hodge
endomorphisms and pairwise nonisomorphic rational transcendental Hodge
structures. With Dedekind ERH and the uniform joint image input, one
pair \(p,q\ge5\) outside \(B\), each \(\ll_r\log^2(2B)\), gives the preceding
ordinary rank-two certificate for every surface. At **each** of the
two primes \(s\) the \(r\) integers
\[
         u_s(X_i)^2,\qquad
         u_s(X)=\#X_s(\mathbf F_s)-1-s^2-s
 \tag{4}
\]
are pairwise distinct. In particular for two such surfaces, the least
common good prime outside \(B\) separating the squares is
\(O(\log^2(2B))\). If the two transcendental structures are isomorphic,
the squares agree at every common good prime.

For the last assertion, \(u_s(X)/s\) is the twisted transcendental
trace. A Hodge isomorphism \(f\) spans the rational Hodge Hom line.
This line is Galois stable by the
[absolute Hodge action](K3_FREY_MAZUR.md#the-galois-action-on-hodge-maps),
applied after extension by zero on the algebraic line. The action
has finite image in \(\mathbf Q^\times\), hence is by signs.
Consequently the two representations differ up to isomorphism by a
quadratic or trivial character. At a good prime use a Frobenius lift
in a realization of residue characteristic different from \(s\).
This explains the square in (4). A plain trace mismatch could come
from a twist.

For existence take a common \(\ell\) above the rotation cutoff and
the threshold \(P(1,r)\) of the
[uniform joint image theorem, (3) and Large primes](K3_SIMULTANEOUS_BRAUER_GROWTH.md#the-uniform-joint-image).
The residual image over \(\mathbf Q\) contains \(\prod_i\Omega(V_i)\)
since this already holds over the spin field compositum. For the
first class choose the square line in each \(V_i\), and for the second
the nonsquare line in each. Within each class choose factors successively,
adding to \(S\) both signs of every earlier transcendental trace.
This uses at most \(2(r-1)\) further exclusions. The shared spinor
character poses no obstruction because every factor is a commutator
product. Use (1) with \(N=\ell^{441r}\) and \(m=6\ell B\) on the
joint residual field over \(\mathbf Q\). The single-surface proof
applies in each coordinate. Distinct squared traces modulo \(\ell\)
give distinct integer squares in (4) since \(s\ne\ell\). \(\square\)

## A single prime at arbitrary Picard ranks

**Theorem (One-prime Hodge test).**

Let \(X,Y/\mathbf Q\) be any two projective K3 surfaces. Under Dedekind
ERH and [uniform lifting and recurrence](K3_FREY_MAZUR.md), if their
rational transcendental Hodge structures are nonisomorphic then there
is a common good prime \(s\ge5\), \(s\nmid B\), with
\(s\ll\log^2(2B)\) such that
\[
 \begin{split}
  3^{-22}P_{Z,s}(1+3t)&\in\mathbf Z_3[t]\qquad (Z=X,Y),\\
            \#X_s(\mathbf F_s)&\ne\#Y_s(\mathbf F_s).
 \end{split}                                                       \tag{5}
\]
Conversely (5) at even one common good prime \(s\ge5\) rules out a
rational Hodge isomorphism. The first line is a divisibility test
on rational coefficients. It avoids having to compute a level
structure to verify the witness.

A Hodge isomorphism on the transcendental parts extends to one on
the full twisted cohomologies, by choosing any isomorphism of their
equal-dimensional rational Picard spaces. Conversely a full Hodge
isomorphism carries Picard spaces to Picard spaces by Lefschetz
\((1,1)\), and induces an isomorphism of the quotients, identified
with the transcendental parts. Neither direction requires a pairing.

By [Madapusi Pera, §§1.1–1.3 and Proposition 4.6(3)](sources/madapusi-pera-1301.6326v3.pdf)
and the [Galois action on Hodge maps](K3_FREY_MAZUR.md#the-galois-action-on-hodge-maps),
the full space of rational Hodge maps is stable under Galois, with
finite image acting by conjugation on the étale realizations. In
particular its Frobenius eigenvalues are roots of unity. In the
3-adic realization they are among the ratios of eigenvalues on the
two cohomologies, by the tensor description of Hom. Under (5), all
of the latter eigenvalues belong to \(1+3\overline{\mathbf Z}_3\)
because the displayed polynomials are monic integral. This group
contains no nontrivial torsion. For \(v_3(x)\ge1\), \(x\ne0\),
raising \(1+x\) to a prime-to-3 positive power preserves the valuation
of its difference from \(1\), and cubing increases it by exactly one
by the binomial theorem. Hence Frobenius acts trivially on Hodge Hom,
being of finite order in characteristic zero there. A full isomorphism
would now intertwine Frobenius and force equal counts. This proves
the certificate direction.

For existence, let \(K/\mathbf Q\) be the field cut out by the actions on the two
full twisted cohomologies modulo 3. It is Galois of degree at most
\(D=3^{2\cdot22^2}\). Fix \(\ell>\max(3,C(D))\) for the recognition
theorem. If there is no Hodge isomorphism then in particular there is
no \(K\)-compatible one. By conditions 2 and 4 of that theorem, some
\(\sigma\in G_K\) has different traces on the two full residual
modules modulo \(\ell\). Indeed equality throughout \(G_K\) would
give equality at almost every good place of \(K\).

Let \(L\) be the compositum of \(K\) and the two full residual fields
at \(\ell\) over \(\mathbf Q\). This extension of \(\mathbf Q\) is
Galois of degree at most \(D\ell^{2\cdot22^2}\), unramified outside
\(6\ell B\). Apply (1) over \(\mathbf Q\) to the class of the image
of \(\sigma\), prescribing geometric Frobenius. The resulting prime
splits completely in \(K\) and retains the trace mismatch. Thus on
both 3-adic lattices Frobenius is \(I+3M\) with \(M\) integral,
which gives the first line of (5) by taking \(\det(tI-M)\).
The mismatch modulo \(\ell\) gives the second line by the trace
formula. All degree bounds are absolute. \(\square\)

## Scope of review

These are written implications of the indicated inputs. The first
theorem uses only the single-surface residual containment, the common
pair uses its joint counterpart, and (5) uses residual recognition at
bounded field degree. The converse tests use classical inputs alone.
Independent review remains due for the two rotation types, the
cyclotomic and determinant tests, the excluded primes in (1), and the
passage from arithmetic to rational Hodge isomorphisms. No external
formal development was replayed and no priority claim is made.
