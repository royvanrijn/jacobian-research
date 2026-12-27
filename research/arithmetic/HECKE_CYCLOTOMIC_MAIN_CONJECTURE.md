# The cyclotomic main conjecture at 2 in six twist families

The [six quartic-layer certificates](HECKE_RADO_FAMILY.md#six-tests-including-a-failure-of-base-vanishing)
give an integral characteristic ideal for every odd fundamental twist
prime to the respective conductor. The algebraic half of the same test
implies the residual condition of Burungale and Tian. These deductions
are separate. The first uses Kato's rational divisibility. The second
uses only residual cohomology. For the six models a further local
calculation determines the modified degree-two group at **every** layer.

## The integral equality

Let \(E/\mathbb Q\) have odd squarefree conductor \(N\), good ordinary
reduction at two, negative minimal discriminant with odd valuation at
every bad prime, and image \(S_3\) on \(V=E[2]\). Put
\(F_m=\mathbb Q(\zeta_{2^{m+2}})^+\), \(F_\infty=\bigcup_m F_m\),
\(\Gamma=\operatorname{Gal}(F_\infty/\mathbb Q)\) and
\(\Lambda=\mathbb Z_2[[\Gamma]]=\mathbb Z_2[[t]]\), with \(1+t=[5]\).
Write \(g_q=[\Gamma:\overline{\langle[q]\rangle}]\) for odd primes \(q\).
Let \(B_m\subset H^1(F_m,V)\) impose unramifiedness at every odd place
and zero projection to \(H^1(F_{m,2},V^-)\) for the ordinary étale
quotient. The algebraic test is
\[
           d=1+\dim_{\mathbb F_2}B_n<2^n\quad\text{for some } n\ge1.       \tag{1}
\]

**Theorem (Integral cyclotomic main conjecture).**
Assume (1) and either \(\operatorname{ord}_t R_n=d\) or
\(v_2(Y(0))=1\), with the primitive plus symbol and finite polynomial
of the [finite ordinary criterion](HECKE_RADO_FAMILY.md#adding-the-analytic-condition).
For every odd fundamental discriminant \(D\) prime to \(N\), including
\(1\) and allowing both signs, put \(E_D=E^{(D)}\) and
\(X_D=\operatorname{Sel}_{2^\infty}(E_D/F_\infty)^\vee\) with classical
Kummer conditions and contragredient action. Then
\[
 \boxed{\operatorname{char}_{\Lambda}X_D=(\mathcal L_D)},\qquad
 \mu(X_D)=0,\qquad
 \lambda(X_D)=d+2\!\!\sum_{\substack{q\mid D\\ a_q(E)\ {\rm even}}}g_q .
                                                                    \tag{2}
\]
This holds for the six models below with \(n=2\), including the curve
of conductor 433 where \(L(E,1)=0\). No rank or sign restriction enters.

Here \(\mathcal L_D\) is the ordinary measure pushed from
\(\mathbb Z_2^\times\) to its quotient by sign. With
\(\Omega_D=\int_{E_D(\mathbb R)}|\omega_{\min}|\) and \(\alpha_D\)
the unit root of \(X^2-a_2(E_D)X+2\), its interpolation is
\[
 \mathcal L_D(\mathbf1)=(1-\alpha_D^{-1})^2 L(E_D,1)/\Omega_D,\qquad
 \mathcal L_D(\chi^{-1})=\alpha_D^{-k}\tau(\chi^{-1})L(E_D,\chi,1)/\Omega_D
\]
for primitive even \(\chi\) of conductor \(2^k>1\), with all finite
Euler factors in the respective \(L\)-functions. Thus (2) is on the
real cyclotomic \(\mathbb Z_2\)-extension. It makes no claim over the
full group ring with its order-two factor or about leading coefficients.

**Proof.** Write \(P=\{q:q\mid D\}\) and \(r\) for the right side of
the formula for \(\lambda\). We check the algebraic and analytic
normalizations separately.

* By [the algebraic layer theorem](HECKE_RADO_FAMILY.md#an-algebraic-test-for-greenbergs-conjecture),
  the ordinary mapping fibre has degree-two module \(M_D\), free of
  rank \(r\) over \(\mathbb Z_2\). Its characteristic ideal is generated
  by the distinguished polynomial \(f_D\) of the action of \(t\).
  The key point of [the integral comparison (12)–(14)](HECKE_431_ORDINARY.md#comparison-with-the-ordinary-selmer-group)
  is the **order** bound on the errors, uniform in the layer for fixed
  \(D\). The classical and ordinary local cokernels compare through the
  torsion-free dyadic quotient. The degree-two kernels compare by
  inclusion. These comparisons commute with corestriction, which
  corresponds to dual restriction for the classical groups. The
  errors have finite inverse limits, since any finite set of distinct
  compatible sequences is separated at one common level. Thus they
  disappear at every height-one prime, including \((2)\). A bounded
  exponent would still allow \(\Lambda/(2)\). Additivity in the two
  exact sequences gives \(\operatorname{char}_\Lambda X_D=(f_D)\)
  without identifying the middle terms on specialization.
* For the period use [the two signs](HECKE_RADO_FAMILY.md#normalizing-the-two-signs)
  and [the measure construction](HECKE_431_ORDINARY.md#the-analytic-degree).
  Connected real locus makes the primitive positive period the full
  real integral. The optimal quotient has Manin constant a two-adic
  unit and the isogeny change has odd degree. The two primitive path
  symbols \(2\Re I/\Omega^+\) and \(2\Im I/\Omega^-\) agree modulo
  two. Twisting uses \(\Omega^{\operatorname{sgn}D}/\sqrt{|D|}\).
  The factor \(1/2\) in the translated symbol cancels because the
  two opposite masses are **summed**. Averaging them would change
  the ideal at \((2)\).

By [Kato, §§14.1, 17.3 and Theorem 17.4(1)–(2)](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=158)
use \(T_2 E_D(-1)\), \(r_{\rm Kato}=1\), untwist the dual and take
the real component after inverting two. Restriction and norm justify
this component change there. On the analytic side this evaluates at
\(\kappa\chi^{-1}\) with \(\kappa\) cyclotomic.
[Theorem 16.2](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=154)
uses the plus sign and \(2^k/\tau(\chi)=\tau(\chi^{-1})\).
The period ratio is a fixed nonzero scalar for rational differential
and Betti choices, discarded only over \(\Lambda[1/2]\).
The twists are modular and good ordinary. The two bounded series
agree up to this scalar by interpolation and Weierstrass preparation,
since infinitely many distinct finite characters cannot be zeros of a
nonzero bounded series. Thus \(f_D\mid\mathcal L_D\)
there. Part (3) excludes two. Since \(f_D\notin(2)\) and the displayed
measure is integral, cancellation of powers of two gives integral
divisibility.

By [the translate formula](HECKE_RADO_FAMILY.md#the-two-degrees-and-the-constant-term),
the reduction of the base measure modulo \(t^{2^n}\) and two is
\(R_n\). Under the polynomial test each even-trace prime adds \(2g_q\) to
the mod-two order on both sides and the other primes add zero.
Thus the quotient has nonzero constant modulo two. Under the other
test start at \(D=1\). With \(u=v_2(1-\alpha_1)\), the analytic
constant has valuation \(2u\), while [the specialization (15)](HECKE_431_ORDINARY.md#comparison-with-the-ordinary-selmer-group)
gives at least \(2u\) for \(f_1(0)\). Divisibility forces unit
quotient, so the polynomial test follows by \(d<2^n\). This proves
(2) without dividing by any possibly vanishing central value.

## Comparing the residual complexes

Take a fixed finite set \(S\) of rational primes containing those
dividing \(2N\). Global cohomology allows ramification over \(S\)
and infinity. Write \(G_{m,S}\) for the corresponding Galois group over \(F_m\). Define \(U_m\)
by imposing unramifiedness at all odd places and **zero full
localization** at two in \(H^1(F_m,V)\). Let \(K_m(S)\) be the
kernel of localization of \(H^1(G_{m,S},V)\) at all places over \(S\).
Then \(K_m(S)\subset U_m\subset B_m\).

**Theorem (One algebraic layer implies RF).**
Under (1), at every \(m\ge0\),
\[
 \dim H^2_{+,S}(F_m,V)
  =\dim K_m(S)+\sum_{v\mid S}\dim V^{G_{F_{m,v}}}
  \le d-1+2+\sum_{\ell\mid N}g_\ell
                  +2\!\!\sum_{\substack{q\in S\\q\nmid 2N}}g_q .      \tag{3}
\]
In particular [Burungale–Tian v2, Definition 3.10](https://arxiv.org/pdf/2611.11566v2#page=19)
holds, also for every elliptic curve over \(\mathbb Q\) with the same
residual module, including **all** quadratic twists. The bound is for
fixed support. Even without semistability or odd bad valuations, (1)
still implies (RF) for good ordinary \(E\) with irreducible \(V\)
and negative discriminant. There is no analytic test here.

**Proof.** In [Definition 3.5](https://arxiv.org/pdf/2611.11566v2#page=17)
the target of the fibre is ordinary cohomology at all real places.
Conjugation on \(V\) is a transposition, so \(V\) is free over
\(\mathbb F_2[C_2]\). Both \(H^1\) and \(H^2\) of the real target
vanish. Its degree zero contributes to degree one of the fibre.
Consequently \(H^2_{+,S}=H^2(G_{m,S},V)\). Finite Poitou–Tate
duality, [Milne I.4.10](sources/milne-arithmetic-duality-2006.pdf),
the Weil pairing and \(V^{G_{m,S}}=0\) give
\[
 0\longrightarrow K_m(S)^\vee\longrightarrow H^2(G_{m,S},V)
 \longrightarrow\bigoplus_{v\mid S}H^2(F_{m,v},V)\longrightarrow0 .
\]
Indeed the dual of the cokernel at local degree one is the strict
kernel. Local duality gives the dimensions in (3). At old odd primes
primitive multiplicative inertia fixes exactly a line, necessarily
fixed by the decomposition group. There is one dyadic place and at
most \(g_q\) places over each odd \(q\).

To compare directly with [the ordinary fibre (9)](HECKE_431_ORDINARY.md#a-group-with-exact-specialization),
first take minimal support \(S_0=\{q:q\mid 2N\}\). Its finite target
has \(H^2\) of dimension \(1+\sum_{\ell\mid N}\#\{v\mid\ell\}\).
The dyadic quotient is one-dimensional and unramified modulo two.
The old odd unramified subcomplex has zero \(H^2,H^3\). Exactness
therefore bounds global \(H^2\) by this target dimension plus
\(\dim H^2(C_m(V))\). By (10) of that calculation the latter
is \(1+\dim B_m\), the dimension modulo \(t^{2^m}\) of the residual degree-two module.
At \(n\), (1) excludes a free summand or any elementary divisor of
length at least \(2^n\). Thus its length is \(d\), giving
\(\dim B_m\le d-1\) for every \(m\), as used in (3).
In particular the large dyadic \(H^1\) is never added to the bound.

For the wider assertion, the identity in (3) still holds. In
[residual descent](HECKE_RADO_FAMILY.md#vanishing-by-residual-descent)
the union \(W\) of the \(B_m\) satisfies \(\dim W[t^{2^n}]\le d\).
Indeed the only possible obstruction to descending to \(B_n\)
is the one-dimensional space of dyadic characters trivial upstairs.
Real \(H^1\) vanishes. Each element is killed by a power of \(t\),
so a cyclic span of length at least \(2^n\) would contribute
\(2^n\) independent elements to this kernel. Thus \(\dim W\le d\),
giving the bound \(d+2+2\sum_{q\in S,\ q\ne2}g_q\) in general.

[Lemma 3.9](https://arxiv.org/pdf/2611.11566v2#page=19) identifies
boundedness with vanishing after extension to \(\mathbb F_2((t))\)
and permits fixed enlargement of support. For a different conductor
use the union of supports. [Lemma 3.11 and Remark 3.15](https://arxiv.org/pdf/2611.11566v2#page=20)
identify the vanishing cohomological \(\mu\) with fine Selmer
\(\mu=0\) here, since the real correction vanishes. No converse
from (RF) to (1) is used.

## A sharper calculation for the six residual representations

For a nonzero two-torsion point \(T\), let \(k=\mathbb Q(x(T))\)
and \(k_m=kF_m\). The dual of the quotient
\[
  \mathrm{Cl}^+(k_m)/
   \big(\mathrm{Cl}^+(k_m)^2\langle[w]:w\mid 2\rangle\big)            \tag{4}
\]
is \(U_m\). Indeed class field theory describes its characters by
unramifiedness at all odd primes and splitting at two, allowing
ramification at real places. Shapiro for the three roots and the
permutation splitting \(\mathbb F_2\oplus V\) give the same conditions
on both summands over \(F_m\). This works at ramified odd primes by
restricting to inertia and decomposing into its orbits. The constant
summand vanishes by odd narrow class number of \(F_m\)
([Burungale–Tian, Lemma 3.12](https://arxiv.org/pdf/2611.11566v2#page=20)).
This is the argument of [Lemma A.3](https://arxiv.org/pdf/2611.11566v2#page=86)
with splitting imposed only at two. Under the original semistable
hypotheses (1) therefore bounds their \(r_m\) by \(d-1\).
Their Proposition A.1(2) uses a single dyadic
prime in \(k(i)\), whereas ordinary reduction gives a fixed nonzero
point locally and hence at least two primes already in the cubic.

**Proposition (Exact residual localization).**
For the following models \(U_m=0\) for every \(m\ge0\). Thus (4)
vanishes, the localization in (3) is an isomorphism for every \(S\),
and the last column gives the eventual dimension of \(H^2_{+,S_0}\).
This residual calculation does not establish vanishing
of the full \(2^\infty\)-fine Selmer group.

| \(N\) | \([a_1,a_2,a_3,a_4,a_6]\) | \(d\) | dyadic primes \(s\) of \(k_2\) | classes tested | \(\sum_{\ell\mid N}g_\ell\) | eventual dimension |
|---:|:---|---:|---:|---:|---:|---:|
|307|[1,1,0,0,−1]|3|2|1024|1|2|
|431|[1,−1,1,−9,−8]|2|3|2048|4|6|
|433|[1,0,0,0,1]|2|2|1024|4|5|
|503|[1,−1,0,2,−1]|2|3|2048|2|4|
|537|[1,0,1,1,−1]|2|2|1024|2|3|
|741|[1,1,0,−2,−3]|3|2|1024|3|4|

**Proof.** We can even dispense with (1) for this calculation.
Restriction embeds each \(U_m\) into \(H^1(F_\infty,V)\), since
\(V^{G_{F_\infty}}=0\). If the union were nonzero, it would have
a nonzero class fixed by \(\operatorname{Gal}(F_\infty/F_2)\).
Indeed the orbit span of any nonzero class is a finite binary space
with action through a finite two-group, so its nonzero elements
cannot all have even orbit size. Inflation–restriction descends
that fixed class uniquely to \(H^1(F_2,V)\). Odd inertia is
unchanged. We must therefore exclude a nonzero class unramified
at all odd places whose **full** dyadic localization becomes zero
higher up. Indeed the descended class agrees there with the class
in the union by injectivity at a common finite layer. Testing for
zero only at the quartic layer could miss such a class.

Put \(\pi=\zeta_{16}+\zeta_{16}^{-1}\), \(a=2+\pi\), so
\(F_3=F_2(\sqrt a)\). As in the
[quartic calculation](HECKE_431_ORDINARY.md#the-algebraic-degree),
the descended classes give squareclasses in \(k_2\) with even
valuations outside two and square norm to \(F_2\).
At each \(w\mid2\) of \(k_2\) the checker verifies that \(a\) is
nonsquare. Consequently the compositum of \(k_{2,w}\) with the
local cyclotomic tower has a unique quadratic step given by \(\sqrt a\).
In fact any intersection larger than \(F_{2,2}\) would contain this
first step. By local Shapiro a representative \(z\) can become
trivial at two precisely if, independently at each \(w\),
\[
                  z\ \text{or}\ az\ \text{is a square in } k_{2,w}.    \tag{5}
\]

The [strict residual checker](hecke-slice-profiles/replay/check_strict_residual.py)
certifies the class group and generation by dyadic primes. Thus every
candidate is represented by a two-unit modulo squares. The signature
\((4,4)\) gives \(8+s\) binary generators including torsion. For
each model exactly one class is already locally square everywhere
above two and exactly **two** satisfy (5). They are \(1,a\).
Indeed \(N_{F_2/\mathbb Q}(a)=2\) by evaluating
\(X^4-4X^2+2\) at \(-2\). Thus \(a\) is a two-unit and its norm to
\(F_2\) from \(k_2\) is \(a^3\), nonsquare. Only the identity can
belong to the norm kernel. This proves the assertion at all layers.

For \(m\ge2\), the local invariants at two have dimension \(s-1\)
by the permutation splitting and the unchanged number of dyadic
orbits. Each old odd prime contributes \(\min(2^m,g_\ell)\), where
\(g_\ell=2^{v_2((\ell^2-1)/8)}\) by squaring modulo sign. For example,
at 431 the discriminant \(-431\) is a square in \(\mathbb Q_2\).
Ordinarity fixes a nonzero vector, and the discriminant forces even
permutations, so all of \(V\) is rational there. Thus for **all** \(m\)
\[
 \dim H^2_{+,\{2,431\}}(F_m,V)=2+\min(2^m,4).
\]
Already at \(m=2\) this gives six, while the ordinary fibre has
dimension two. For \(S=S_0\cup P\) the eventual dimension increases by
\(2\sum_{q\in P,\ a_q(E)\ {\rm even}}g_q\), since a sufficiently high
two-power of Frobenius kills its order-two part and preserves order
three.

## Burungale–Tian interpolation

**Corollary (Uniform denominators in the nonabelian families).**
For any fixed curve \(A/\mathbb Q\) with \(A[2]\simeq V\) under (1),
[Burungale–Tian, Theorem 4.8](https://arxiv.org/pdf/2611.11566v2#page=30)
gives the (RF) version of [Theorem B](https://arxiv.org/pdf/2611.11566v2#page=5).
Use their fixed \(\Sigma\) with all [§1.6 requirements](https://arxiv.org/pdf/2611.11566v2#page=12)
and fix the Beilinson–Kato normalization. For every family of
[Definition 1.2](https://arxiv.org/pdf/2611.11566v2#page=4), with
\(h_x=\prod_{q\notin\Sigma}(q^*)^{\alpha_q(x)}\) of finite support,
linear \(\alpha_q:\mathbb F_2^b\to\mathbb F_2\) and \(q^*=(-1)^{(q-1)/2}q\),
require **each** \(h_x\) positive, prime to \(\Sigma\) and a local square at every
prime in \(\Sigma\). There exist integers \(C_A\ge0,\beta_A\) independent of
the family and its dimension \(b\) such that
\[
 2^{C_A}L_{\mathcal F}\in\Lambda[G_b],
 \qquad G_b=\operatorname{Hom}(\mathbb F_2^b,\{\pm1\}).
\]
At a member of two-primary Selmer corank zero,
\(L_{\mathcal F,x}(0)=0\) exactly when \(L(A^{(h_x)},1)=0\).
For such a member with \(h_x\ne1\) and nonzero central value its
specialization has valuation \(D_A(h_x)+\beta_A\), with \(D_A\)
as in their Definition 3.3. This follows by (3) and their theorem.
For example, by Dirichlet one may take arbitrarily many distinct primes
\(q\equiv1\bmod 8\prod_{\ell\in\Sigma,\ \ell\ne2}\ell\)
and all their subproducts.

For \(A=E\) under the full hypotheses of (2), in particular on all
six base models, **every nonvanishing admissible member has
\(D_E(h_x)=0\)**. Indeed the full period equals their positive period,
old Tamagawa numbers are odd and there is no rational two-torsion.
[The central comparison (4)](HECKE_RADO_FAMILY.md#from-one-finite-layer-to-all-odd-twists)
gives finite Selmer length, hence rank zero and that length equals
\(v_2(\#\mathrm{Sha}[2^\infty])\) by Kummer. The only other contribution is
the sum of Tamagawa valuations at the new primes, exactly their
\(\tau(h_x)\). Thus the valuation above is constant \(\beta_E\)
on nontrivial nonvanishing members. The family determinant
\(L_{\mathcal F}\) and the one-variable measure \(\mathcal L_D\)
have different definitions. No equality between them or integral
unit normalization of the determinant is asserted.

## Evidence and scope

Run with Python 3.12.3 and PARI/GP 2.15.4 from the repository root.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_strict_residual.py
~~~

The first replay checks the algebraic and analytic inputs of (2).
The second enumerates all two-unit masks using exact local square
tests, with no modular symbols. Two internal negative controls at
431 were rejected by the kernel-size check, one omitting the \(az\)
alternative and one testing just the first dyadic prime.
The passage to all layers uses the written proofs. These checks are
internal. The application of Theorem 4.8 uses the stated preprint
result and is separate from the proof of (2).
