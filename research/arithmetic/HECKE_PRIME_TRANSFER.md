# What a minimum can detect on the 431 prime twists

There is a modified ternary theta series whose minimum selects precisely
the primes surviving the first pairing **among the three-cycles**. It
also selects three eighths of the split primes in the same local classes.
This loss is optimal for the single-character transfer argument. On the
survivors the new minimum is constant. The **second** bit has an extra
term, the parity of a sum over square shifts. We give its summands in a
fixed ring of sixteen elements.

Use \(E=[1,-1,1,-9,-8]\), \(a=73\cdot239=17447\),
\(A=E^{(-a)}\) and \(V=E[2]\). Write \(\pi:G_{\mathbb Q}\to S_3\)
for the action on \(V\), equivalently on the roots of \(t^3-t-8\).
Call identity Frobenius split and a three-cycle inert. Let
\(\Sigma=\{2,73,79,239,431,743\}\) and \(\mathcal M_0\) consist of
positive integers that are unit squares at every member of \(\Sigma\).
Its primes are split or inert since the sign field is
\(\mathbb Q(\sqrt{-431})\). The inert ones are the admissible primes.
Write \(B_j(m)\) for the lifting bits of \(A^{(m)}\) on the
[marked plane](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
and \(\mathcal P\) for the admissible primes with \(B_1=0\).

A minimum test below always compares with **all** indices in a local
prescription, including prime powers.

* A single transferred minimum cannot by itself enforce membership
  in \(\mathcal P\) on primes. An external Frobenius test can.
* Even allowing a separate test for inertness, changing the vector in
  the [same Waldspurger space](#keeping-the-same-central-values)
  cannot make a survivor minimal. The construction below changes the space.
* A minimum followed by fixed Frobenius filters cannot detect \(B_2\)
  on [squarefree products](#products-and-individual-primes).
  On primes alone this last exclusion uses the short-sum assumption (C).
  The unrestricted individual distribution remains open.

## Transfer including square indices

[Sublette, v3, Proposition 6.1, pp. 11–13](https://vmosaic.com/research/files/prime-twists-v3/prime-twists.pdf#page=11)
uses quadratic unit classes containing no square. The 14 December 2026
version is a proposed proof under review. We derive the needed statement
here, allowing squares. No assertion about constructing a Heegner point
or the general prime-twist conjecture is used.

Let \(S\) be finite containing 2. Prescribe one odd residue modulo 8
and one nonzero quadratic sign at each odd member of \(S\), defining
\(\mathcal M\). Take a positive \(D\) supported on \(S\) and \(M\)
divisible by 8 and all primes in \(S\). Write \(F[b]=[q^b]F\),
\(q=e^{2\pi iz}\), \(\theta(z)=\sum_{j\in\mathbb Z}q^{j^2}\).
Require a power series converging in the open unit disc with
\[
      W(z)=F(z)\theta(DMz)\in M_2(\Gamma_0(N),\xi)
\]
for a single character, with level supported on \(S\) (enlarge the
level to include all of \(S\)). Suppose the \(F[Dn]\) on \(\mathcal M\)
belong to a number field and are integral at a fixed place over two.
Use \(v(2)=1,\ v(0)=\infty\).

**Proposition (Transfer including squares).**
Suppose \(w=\min_{n\in\mathcal M} v(F[Dn])\) is finite. The prime
minimum set is a union of classes in a fixed finite Galois quotient.
Any nonempty prime minimum set has positive density. It is nonempty
if a nonsquare attains the minimum, or if
\(1\in\mathcal M\) and \(v(F[D])>w\). At squarefree \(n\in\mathcal M\)
the minimum test depends only on the separate Frobenius classes of the
factors in the same quotient.

**Proof.** For \(n\in\mathcal M\) the positive shifts stay in the
prescription and equality \(n=Mj^2\) is impossible. Thus
\[
 W[Dn]=F[Dn]+2\sum_{0<Mj^2<n,\ j>0}F[D(n-Mj^2)]
              \equiv F[Dn]\pmod {v\ge w+1}.                         \tag{T1}
\]
Use [Deligne–Serre, §§1.6–1.9, 2.7 and Theorem 6.1](https://www.numdam.org/article/ASENS_1974_4_7_4_507_0.pdf#page=14)
at weight two and [Stein, Theorems 5.8–5.10](https://wstein.org/books/modform/modform/eisenstein.html).
Decompose into translates of primitive cusp forms and the Eisenstein
basis. Away from the level each has multiplicative eigenvalues \(t_i(n)\)
with \(t_i(1)=1\) and
\[
 t_i(p^j)=t_i(p)t_i(p^{j-1})-p\xi(p)t_i(p^{j-2})\qquad(j\ge2).
\]
For the Eisenstein pair \(\alpha,\beta\) these come from
\(\sum_{d\mid n}\alpha(n/d)\beta(d)d\), with \(\alpha\beta=\xi\)
on units. The trivial pair uses the weight-two differences with
coefficients proportional to \(\sigma_1(n)-d\sigma_1(n/d)\)
for level divisors \(d>1\), giving eigenvalue \(1+p\).
Since \((n,D)=1\), the coefficient at \(D\) of \(T_n W\) equals
\(W[Dn]\). Hence, on \(\mathcal M\),
\[
 W[Dn]=\sum_i b_i t_i(n).
\]
One may take algebraic \(b_i\) even if only these coefficients are
known algebraic. Solve on a basis of the rows \((t_i(n))_i\) over
the common number field. The complex solution ensures consistency.

Take the attached two-dimensional 2-adic representations, using
\(\alpha\oplus\chi_{\rm cyc}\beta\) for Eisenstein series. They preserve
lattices by compactness, are unramified outside \(S\), and have common
unit determinant \(\delta=\chi_{\rm cyc}\xi\). Their trace tuple
\(T(g)\) equals \((t_i(p))_i\) at arithmetic Frobenius \(g_p\).
For componentwise multiplication, Cayley–Hamilton gives
\[
 T(g)T(u)=T(gu)+\delta(u)T(gu^{-1}),\qquad
 \Phi(g)=\sum_i b_i T_i(g).                                        \tag{T2}
\]
Indeed \(Y+\det(Y)Y^{-1}=\operatorname{tr}(Y)I\). Take traces after
multiplication by the matrix for \(g\).

Use a finite quotient recording all quadratic labels and the matrices
modulo \(\varpi^j\) with \(jv(\varpi)+\min_i v(b_i)>w\). Zero summands
can be omitted. This precision keeps even the effects of denominators
in the \(b_i\). Products of integral traces are stable to the same
precision, independently of the number of factors. By Chebotarev,
\(v(\Phi(g))\ge w\) on the prescribed fibre, and equality is precisely
the prime test there. For squarefree \(n\) use the product of the
individual trace tuples **before** applying the linear functional.

For a minimizer, expand the prime-power recurrences into monomials
in the tuples \(T(g_p)\). The scalar coefficients are integral and
each exponent retains its parity. Reduce each nonempty monomial to
single traces by (T2). Every resulting word has the required quadratic
labels, since inversion preserves them. An empty monomial is possible
only for a square. It contributes a multiple of \(\sum_i b_i=W[D]=F[D]\)
when \(1\in\mathcal M\). Under either stated sufficient condition
some single trace must therefore attain \(w\). Its class suffices.
\(\square\)

The exception at squares is real. For \(D=1,\ M=8,\ S=\{2\}\)
and \(n\equiv1\bmod8\), take \(F=\theta^3\). The product is the
rank-four theta series of \(\langle1,1,1,8\rangle\), level 32.
The coefficient at 1 is 6. Every positive coefficient is even and
every nonsquare coefficient is divisible by four by independent
sign changes in at least two nonzero coordinates.

[Burungale–Tian v2, Definition 7.7 and §§10.4–10.6](https://arxiv.org/pdf/2611.11566v2#page=74)
use a different minimum. Under their lower bound they first subtract
weights \(0,1/2,1\) for inert, partially split and split factors.
Proposition 10.9 assumes zero empty symbol and a symbol-one set of
least weight. Removing two transpositions gives the divisibility of
**all** translated coefficients by two in Lemma 10.8. After dividing
by two they can multiply by \(\theta\) without changing the residue.
Conjugate the two transpositions to agree. Both products in (T2)
are then split, and one replacement retains symbol one with the
other primes fixed. This does not yield an inert prime. In their
setup Proposition 10.6(3) even gives the empty symbol for every
admissible inert-only set. Neither their auxiliary support conditions
nor their general lower bound are needed below.

## The cost in split primes

Take \(S\supseteq\Sigma\) and a prescription \(\mathcal M\subseteq
\mathcal M_0\), allowing either sign at auxiliary odd primes.
For any series in the proposition let \(\alpha_i\) be the relative
density of its prime minima among inert primes in \(\mathcal M\)
with \(B_1=i\), and \(\beta\) the relative density of its minima
among split primes there.

**Theorem (Sharp split-prime bound).**
The three conditioning sets have equal positive density. One has
\[
               \boxed{\quad\beta\ \ge\ \tfrac38
                      |\alpha_0-\alpha_1|.\quad}                   \tag{T3}
\]
In particular at most \(8/11\) of the prime minima can be in
\(\mathcal P\) when the prime minimum set is nonempty. Both bounds
are attained by the [modified series below](#an-optimal-modification).

**Proof.** Work with uniform elements in the joint quotient from the
proposition and [Theorem G](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
for the one plane. Use a basis \(x,y\) of Selmer cocycles,
\(d\gamma=y\smile x\) unramified outside \(\Sigma\) and the
additive Weil pairing \(e\). Write \(U(g)=(x(g),y(g))\in V^2\).
On \(H=\ker\pi\), \(U\) is onto, also after fixing trivial quadratic
labels. Indeed the evaluation module \(V^2\) has no trivial quotient.
The commutator of two elements with evaluations \((v,0),(0,w')\),
\(e(v,w')=1\), has zero evaluation and changes \(\gamma\) by one.
It fixes even the maximal abelian quotient. These assertions follow
also from the multiplication rule
\[
 \gamma(gh)=\gamma(g)+\gamma(h)+e(y(g),\pi(g)x(h)).
\]
For \(\pi(g)=c\) of order three put
\(b(g)=\gamma(g)+e(cy(g),x(g))\). This is the conjugacy-invariant
first reading since \((c-1)^{-1}=c\) and the base bit is zero.
On the prescribed fibre it gives \(B_1\).
Over the fixed quadratic labels the three even permutations have
equal frequency since \(S_3\) has abelianization of order two.
The commutator halves each inert fibre. Chebotarev gives the assertion
on populations.

Let \(Q(X,Y)=e(Y,X)\). For \(g,u\) with the same three-cycle \(c\),
\[
             b(g)+b(u)+b(gu)=Q(U(gu^{-1})).                        \tag{T4}
\]
To see this, conjugate both by an element of \(H\) making \(U(u)=0\).
This is possible since \(1+c\) is invertible, and does not change
\(U(gu^{-1})\) since \(gu^{-1}\in H\). Now \(U(gu)=U(g)\) and the
formula follows from \(c+c^2=1\). This identity works before any
local signs are imposed.

Fix \(u\) over \(c\) with \(U(u)=0\) and all quadratic labels trivial.
For \(k\in H\) put \(u'=kuk^{-1}\), so \(U(u')=(1+c)U(k)\).
Choose \(g\) uniformly over \(c\) with the prescribed labels and
\(U(g)=s\). Then \(gu^{-1}\) and \(g(u')^{-1}\) are uniform on the
split fibres with respective evaluations \(s\) and
\(s'=s+(1+c)U(k)\), since the two permutations being divided agree.
We can realize any \(s'\). The two inert products \(gu,gu'\) are
likewise uniform on their respective evaluation fibres over \(c^2\).
Each has both bits \(b\) equally often. The conditional minimum
rates there are exactly \(\alpha_i\), independently of the evaluation.
Indeed conjugation by \(H\) translates evaluations transitively over
a three-cycle and preserves both tests, and conjugation by a lift of
a transposition exchanges the two cycles.

Take \(Q(s)\ne Q(s')\). By (T4) the coupled bits on \(gu,gu'\) are
opposite, as \(b(u)=b(u')\). The probability of disagreement of their
minimum indicators is at least \(|\alpha_0-\alpha_1|\). For example,
the expected indicator times \((-1)^b\) is
\((\alpha_0-\alpha_1)/2\) for each, and the two signs are opposite.
But (T2) gives
\[
       \Phi(gu)-\Phi(gu')=\delta(u)
          \big(\Phi(g(u')^{-1})-\Phi(gu^{-1})\big).
\]
All four arguments have the prescribed labels. The equation may be
read modulo \(v>w\) using any consistent lifts. Thus disagreement
requires at least one of the two split products to be minimal.
Writing \(\beta_s\) for the conditional split rate at evaluation \(s\)
in the group gives \(|\alpha_0-\alpha_1|\le\beta_s+\beta_{s'}\).

Average over the ten pairs of vectors with \(Q=0\) and the six with
\(Q=1\), independently, and call the two average rates \(r_0,r_1\).
Then \(\beta=(10r_0+6r_1)/16\ge(3/8)(r_0+r_1)\), proving (T3).
Only conjugacy-invariant averages are used as prime densities.
Finally \(\alpha_1+\beta\ge3\alpha_0/8\), giving the asserted fraction.
\(\square\)

## An optimal modification

Let \(G=\sum C(n)q^n\) be the
[Gross theta eigenform](../combinatorics/CODE_THETA.md#the-form-and-the-uniform-identity).
We first locate its minimum and interpret **every** height. Use the
[absolute calibration (11)](HECKE_PRIME_SPIN.md#absolute-central-values-and-full-group-orders)
and the [ordinary comparison (6)](HECKE_431_ORDINARY.md). This route
uses the internal 431 ordinary theorem with its stated inputs and
requires no proposed general BSD formula. For squarefree
\(m\in\mathcal M_0\), \(-am\) is an odd fundamental discriminant
inert at 431. With length infinite for infinite Selmer, they give
\[
  2v_2(C(am))=2+\sum_{\ell\mid m}\dim V^{\pi(g_\ell)}
              +\operatorname{length}_{\mathbb Z_2}
                \operatorname{Sel}_{2^\infty}(A^{(m)}/\mathbb Q).     \tag{T5}
\]
The two initial Tamagawa factors at 73 and 239 are two each.

For inert-only \(m\), including 1, the marked plane persists.
When the length is finite, the primary group is a pair of equal
cyclic groups by Kummer and alternation. If their order is \(2^h\),
the first nonzero bit is \(B_h\), by the lifting radicals. Indeed
the residual images from \(2^j\)-Selmer have dimensions two through
\(j=h\) and zero thereafter. If the length is infinite, the divisible
part supplies a nonzero class at every stage, since there is no
rational two-torsion. No alternating form on the plane can then be
nonzero. Thus on these products
\[
 B_h\text{ is the first nonzero bit}\ \Longleftrightarrow\
 v_2(C(am))=h+1,\qquad
 C(am)=0\ \Longleftrightarrow\ \text{all lifts survive}.             \tag{T6}
\]
In particular \(C(a)=0\) by the rational points at the base.
This argument alone does not distinguish the sources of infinite
Selmer length.

On an inert prime in \(\mathcal M_0\), the valuation is at least
two with equality at \(B_1=1\). On a split prime it is at least
two by (T5), with equality exactly for zero two-Selmer. This last
test is \(Q(U(g_p))=1\). In fact the old localizations are \(x(g_p)\)
and \(y(g_p)\) in the unramified space \(V\). Dependence leaves a
nonzero old class vanishing locally, hence still Selmer. If they
span, reciprocity against the old classes forces each new class
into the unramified space, its own orthogonal complement. At the
other places the local conditions agree by the imposed squares
and good reduction. The ramified local condition is transverse
by [Mazur–Rubin, Lemma 2.11](https://arxiv.org/pdf/0904.3709#page=7).
Thus the class vanishes locally and lies in the zero kernel on
the old plane.

Take \(D=a\) and \(M\) supported on \(S\), divisible by 8 and all
its primes, with \(aM\) a square, for example
\(M=a(4\prod_{\ell\in S,\ \ell\ {\rm odd}}\ell)^2\).
Then \(W=G\theta(aMz)\) has weight two and trivial character.
The square scaling preserves the theta multiplier on the raised
level and its fourth power gives the weight-two factor.
The minimum of \(v_2(C(an))\) on **all** of \(\mathcal M\) is two.
An inert prime of first bit one attains two. Any smaller minimum
would transfer to a prime by the proposition, since \(C(a)=0\)
in the square case. This also handles every imprimitive index.

**Theorem (Complementing the first bit).**
Let \(L=\mathbb Q(\sqrt{-431})\) and \(\chi\) be either cubic class
character cutting out \(\mathbb Q(V)/L\). Set
\[
 H(z)=\sum_{0\ne\mathfrak a\subseteq\mathcal O_L}
          \chi(\mathfrak a)q^{\mathrm N\mathfrak a},\qquad
 G_+(z)=G(z)+4 H(az)\theta(431z).                                  \tag{T7}
\]
Both \(G\) and \(G_+\) satisfy the transfer hypotheses with minimum
two. Their rates \((\alpha_0,\alpha_1,\beta)\) are respectively
\((0,1,3/8)\) and \((1,0,3/8)\). In particular (T7) attains the
\(8/11\) bound.

**Proof.** Use the [negative-discriminant weight-one construction](HECKE_WATKINS_TRANSVECTION_RAISES.md#the-exponent-is-positive).
The cubic field has discriminant \(-431\), so over \(L\) the normal
closure is unramified. The integral weight-one form \(H\) has
character \(\chi_{-431}\) and level 431. Its prime coefficients
on inert and split primes in our terminology are \(-1\) and \(2\),
by summing the two conjugate character values. It is a combination
of binary norm theta series by grouping ideals by class. Thus the
added term is ternary. After multiplication by \(\theta(aMz)\)
the two unary factors form a binary theta series of discriminant
\(-4\cdot431aM\), of character \(\chi_{-431}\) since \(aM\) is square
([Zagier, §3.1, even rank theta theorem](https://people.mpim-bonn.mpg.de/zagier/files/tex/UtrechtLectures/UtBook.pdf#page=32)).
The level has no new prime divisor and the product character is
trivial. The addition preserves divisibility by four on \(\mathcal M\).
Since \(\theta(431z)\equiv1\bmod2\), it toggles exactly the inert
prime tests after division by four. The split rate is \(6/16\) by the
localization calculation. This proves both minima and rates. \(\square\)

For example both 15193 and 19417 attain the new minimum although their
[second bits are opposite](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points).
Also \(G_+[a]=4\), so in the all-square case the prime attainment for
this modification comes from the explicit prime calculation.

## Keeping the same central values

**Proposition (Raised levels on the same component).**
Let \(4\mid N,\ 431\mid N/2\) and take any number-field valued
\(f\in S_{3/2}(N,1,\phi_E)\) in Waldspurger's notation, with
\(\phi_E\) the weight-two newform of \(E\). For any
\(p\in\mathcal P,\ p\nmid N\), with \(f[ap]\ne0\), there are
admissible primes \(r\) of positive density with \(B_1(r)=1\) and
\[
                        v(f[ar])\le v(f[ap])-1.
\]
One may require \(r\equiv p\) modulo any fixed integer prime to \(p\).
In particular no such \(p\) attains a finite minimum on a local
prescription containing it, with level primes included.

**Proof.** Require the congruence also modulo \(8N\) and the original
local moduli. In the compositum with this cyclotomic field the
commutator used in (T3) flips the first bit and fixes the congruence.
Chebotarev gives the primes \(r\). Apply
[Waldspurger, Corollaire 2, pp. 483–484](https://mate.dm.uba.ar/~nsirolli/files/waldspurger.pdf#page=109)
with the space and (H1) of p. 377. This is the cuspidal component
orthogonal to unary theta series with the prescribed good Hecke
eigenvalues. The principal series components of \(\phi_E\) are
unramified and the component at 431 is special, so (H1) holds.
The squarefree indices \(ap,ar\) have ratio a local square at every
prime of \(N\), including those dividing \(a\). The correcting
character at weight \(3/2\) is \(\chi_{-1}\), giving twists by
\(-ap,-ar\). The corollary compares the squared coefficients for
**every vector** of this space, with central values multiplied by
the square roots of the indices. The period scales inversely by
those square roots. Hence
\[
                  f[ap]^2 C(ar)^2=f[ar]^2 C(ap)^2 .
\]
By (T6) the two \(C\)-valuations at \(r,p\) are respectively two
and at least three. In particular \(C(ap)=0\) would force
\(f[ap]=0\). Taking valuations proves the assertion. \(\square\)

### A finite test across all 37 Gross lattices

**Proposition (Two rows over the local integers).**
Let \(R(p)=(R_i(ap)/2)_{i=1}^{37}\) in the
[notation of (9)](HECKE_PRIME_SPIN.md#an-independent-coefficient-test).
Both \(R(15193)\) and \(R(19417)\) lie in the \(\mathbb Z_{(2)}\)-span
of the same 29 admissible first-bit-one rows in the
[checker](hecke-slice-profiles/replay/check_prime_minimum.py).
Consequently no linear combination of all 37 series, even mixing
eigensystems, can take a strictly smaller valuation at either seed
than at every one of those competitors.

**Proof and replay.** For the matrix \(B\) of the 29 listed rows the
checker obtains rank 29 and solves \(vB=R(p)\) over the rationals.
It verifies the cleared identities with respective common denominators
\(220362995691073545927167024179083160987\) and
\(9580999812655371562050740181699267869\). Both are odd. Apply any
linear functional over a valued extension of \(\mathbb Q_2\) and
use the ultrametric inequality. No integrality of its weights is needed.

Run from the root with Sage 10.9, PARI/GP 2.15.4 and g++ 13.3.0.

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_prime_minimum.py
~~~

The checker verifies admissibility and the third entry of PARI
ellrank as in the [geometric examples](HECKE_PRIME_PAIRING.md),
including the point and the local obstruction at the seeds. It uses
the [same integer norm enumeration](HECKE_PRIME_SPIN.md#replaying-the-table)
on each diagonal lattice with weight one. This is a finite obstruction
to using the two seeds with these competitors present. Other seeds,
additional congruence restrictions and rules with exceptional primes
are outside this certificate.

## The second bit as a parity of square shifts

Use \(S=\Sigma,\ \mathcal M=\mathcal M_0\) and \(M\) as for (T7).
Return to \(W=G\theta(aMz)\). For \(n\in\mathcal M_0\) put
\(\lambda(n)=C(an)/4\bmod2\). We give a multiplicative matrix
calculation of this scalar, including at the nonsquarefree indices
introduced by (T1).

**Theorem (A fixed ring for the shifted terms).**
Put \(\mathcal R=\mathbb F_2[X,Y]/(X^2,Y^2)\).
For \(v\ne0\) let \(J(v)\) be the transvection fixing \(v\) on
\(V\), and set \(J(0)=0\). With the same primitive as in (T4), set
\[
 \rho(g)=(I+XJ(x(g)))(I+YJ(y(g)))(1+XY\gamma(g))\,\pi(g).
\]
Define \(t(1)=1\), \(t(\ell)=\operatorname{tr}\rho(g_\ell)\) off
\(\Sigma\), extend by \(t(\ell^j)=t(\ell)t(\ell^{j-1})+
t(\ell^{j-2})\) for \(j\ge2\) and multiplicatively across primes.
Then
\[
 \lambda(n)=[XY]t(n)\quad(n\in\mathcal M_0).
\]
For \(m\) any squarefree product of primes in \(\mathcal P\),
\[
 \boxed{\quad B_2(m)=\frac{W[am]}8+
                \sum_{j\ge1,\ Mj^2<m}[XY]t(m-Mj^2)\pmod2 .\quad}     \tag{T8}
\]
On primes in \(\mathcal P\) the first term is a finite Frobenius test. On
products of two distinct primes it depends only on the two separate
Frobenius classes.

**Proof.** The three nonidentity transvections sum to zero. In a
symplectic basis
\[
 J(v)=\begin{pmatrix}v_1+v_2&v_1\\v_2&v_1+v_2\end{pmatrix}.
\]
Thus \(J\) is linear, equivariant by construction and traceless,
with \(J(v)J(w')+J(w')J(v)=e(v,w')I\).
Moving a \(Y\)-factor past an \(X\)-factor in a product gives the
scalar \(1+XY e(y(g),\pi(g)x(h))\). This is precisely the correction
in the primitive, proving multiplicativity of \(\rho\). Each determinant
is one since the variables square to zero and the scalar squares to one.

On an inert element conjugate to zero evaluations as for (T4).
The \(XY\) coefficient of the trace is \(b(g)\) since a three-cycle
has trace one. On a split element it is \(Q(U(g))\) by multiplying
the matrices. These agree with the prime minimum readings of \(G\).
By (T1), \(\lambda(n)=W[an]/4\bmod2\). By continuity and Chebotarev,
on the entire prescribed fibre \(\Phi(g)/4\) is integral and its
residue equals \([XY]\operatorname{tr}\rho(g)\). Indeed primes
approximate each element up to conjugacy to arbitrary precision.

Now expand the recurrences and reduce the trace products as in
(T2). All final words have trivial quadratic labels, even if the
individual factors do not. In the weight-two calculation each
final \(\Phi\) is divisible by four and the constant term contributes
\(W[a]=0\). After division by four all scalar multipliers reduce
modulo two, with determinant one since the character is trivial.
Exactly the same trace identity holds for \(\rho\) over \(\mathcal R\),
and \([XY]1=0\). This proves the formula for \(\lambda\) without
any divisibility assumption on the individual \(b_i\).

First changes add on these products, so \(B_1(m)=0\).
By (T6), \(B_2(m)=C(am)/8\bmod2\), including \(C(am)=0\).
Every summand in (T1) before multiplication by two is divisible
by four. Divide by eight and reduce to obtain (T8). For the term
\(W[am]/8\bmod2\), take the quotient in (T2) at precision
\(jv(\varpi)+\min v(b_i)>3\). \(\square\)

Only the summation over \(j\) introduces factorization of new integers.
In particular, on each positive-density Frobenius refinement of \(\mathcal P\) where the
first term of (T8) is constant, half-density of the second bit is
equivalent to cancellation of the sign of that parity sum. The
[short-sum hypothesis (C)](HECKE_PRIME_SPIN.md#a-conditional-distribution-theorem)
would imply this cancellation on every such refinement.

## Products and individual primes

Count a test as false outside its local prescription. For
\(p,q\in\mathcal P\) distinct, the
[graph law (G)](HECKE_PRIME_PAIRING.md#the-graph-of-two-prime-twists)
makes \(B_2(pq)\) asymptotically fair even after fixing both
Frobenius classes in any fixed finite quotient and either Legendre
sign, whenever the cell has positive relative density in product order.
Use the class indicators as the two vertex weights in (G).
By the transfer proposition every finite list of minimum tests
on \(pq\) is constant on such cells after adjoining its quotients.
Hence no Boolean combination of those tests and fixed Frobenius
filters predicts the bit with asymptotic accuracy above one half,
or certifies either value on a union of cells of positive density.
By (T8) the square-shift parity itself is fair on these pair cells.
This argument needs no short-sum assumption.

On primes alone any such minimum rule is still a fixed Frobenius
test. Under (C) it therefore has the same limitation. Without (C),
(T3) rules out putting all prime minima on the first-zero inert row,
and Waldspurger rules out raising the minimum in the matched space.
Neither result rules out a different series **followed** by the
nonabelian row filter on primes alone. The unsolved step in (T8)
is the distribution of its parity over individual primes. Merely
minimizing over the filtered row no longer justifies the error
bound in (T1), since \(p-Mj^2\) need not stay on that row.
