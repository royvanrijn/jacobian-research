# Visibility of every marked class at order four

Jetchev and Stein conjecture that every class in the Shafarevich–Tate group of
a modular abelian variety dies in some larger modular abelian variety
([Conjecture 7.1.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=19)).
For \(h=0\), "modular" means a quotient of some \(J_0(N)\), and the larger
variety must contain the first one. This note asks whether the series' dyadic
machinery can make **every** class of order dividing four visible, rather than
the cyclic summand that one congruent partner produces in Theorem III.11.5
(`th:visjac`).

The answer is partial:

- A spanning criterion reduces the question to three rational Kummer lines.
- Volume I supplies raising primes, of density \(2^{-8}\), at which the
  conductor-431 curve has two partners congruent to it modulo eight.
- For a quadratic twist of that curve where four stated hypotheses hold, every
  element of its 4-torsion Shafarevich–Tate group becomes visible in a quotient
  of the Jacobian at its own level.

Two of the hypotheses are not yet known to hold for any twist. One needs a
written extension of a Volume III theorem. The other needs a joint law across
two separation steps, which the series does not prove.

## What is known

- Jetchev and Stein prove the conjecture for elements of order 2 and 3 in
  the Shafarevich–Tate group of an elliptic curve over \(\mathbb Q\)
  ([Proposition 7.2.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=20)).
  Such a class is visible in an abelian surface by Klenke and by Agashe–Stein
  (order 2) and Mazur (order 3). The surface is isogenous to a product of two
  elliptic curves, hence modular. They also treat classes split by an abelian
  extension (Proposition 7.2.2), through restriction of scalars.
- For a prime \(p>3\), Tamiozzo proves that every class in \(\Sha(E/\mathbb Q)[p]\)
  is visible in a quotient of a modular Jacobian
  ([arXiv 2402.07317](https://arxiv.org/abs/2402.07317), Theorem 1.3.1). He
  assumes squarefree conductor, no complex multiplication, good ordinary
  reduction at \(p\), surjective residual image, and ramification at every
  \(q\mid N\) with \(q\equiv\pm1\bmod p\). The method shows that the classes
  coming from level-raised forms span the mod-\(p\) Selmer group. These are the
  bipartite Kolyvagin systems of Bertolini and Darmon. The primes 2 and 3 are
  excluded.
- At order four the abelian-surface route needs rational points on K3
  surfaces. Bruin and Fisher show that a class \(\xi\) of order 4 is visible
  through a 4-congruent curve exactly when a twisted Shioda modular surface
  \(S^\pm_{E,\xi}(4)\) has a suitable rational point. For a class in \(\Sha\),
  the surface \(S^+_{E,\xi}(4)\) has points everywhere locally, but whether it
  has rational points is unknown in general. In the reverse case a principally
  polarised surface is required. There they find local obstructions, so some
  classes of order four are visible in no principally polarised abelian surface
  ([Proposition 9.3](https://arxiv.org/pdf/1701.07528)).
- A claimed proof that every element of order four is visible in an abelian
  surface ([arXiv 1102.2980](https://arxiv.org/abs/1102.2980)) was withdrawn by
  its author because of an error in the proof of its Theorem 4.1. It is not used
  here.

So the order-four case is open, even for elliptic curves over \(\mathbb Q\).
Nothing below changes that in general.

## A spanning criterion

Work in \(J=J_0(N)\). Let \(A\) and partners \(B_1,\ldots,B_k\) be embedded
duals of optimal quotients in \(J\). For each \(i\), assume the pair \((A,B_i)\)
satisfies the setting and hypotheses of Proposition III.11.1
(`prop:graphtransport`) at precision \(r\):

- degree-one dyadic Tate factors;
- absolutely irreducible common residual representation, hence no rational
  residual torsion;
- a Galois matching \(M_{A,r}\simeq M_{i,r}\) of local Kummer conditions;
- projected Mordell–Weil rank one on both sides.

Assume also that the matching is the actual common subgroup
\(A[2^r]=B_i[2^r]\) of the marked branches in \(J\).

Write:

- \(S_j\) for the common \(2^j\)-Selmer group;
- \(K_{A,j},K_{i,j}\subset S_j\) for the projected rational Kummer images;
- \(R_A=K_{A,1}\) and \(R_i=K_{i,1}\) for the residual lines;
- \(X_A\) for the marked 2-primary summand of \(\Sha(A)\).

**Proposition (Spanning criterion for marked visibility).**
The kernel of \(H^1(\mathbb Q,A)\to H^1(\mathbb Q,J)\) contains
\[
 \Big(K_{A,r}+\sum_{i}K_{i,r}\Big)\big/K_{A,r}\ \subset\ S_r/K_{A,r}=X_A[2^r].
\]
Suppose \(S_r\) is free over \(\mathbb Z/2^r\) of rank \(\dim S_1\). If the
lines \(R_A,R_1,\ldots,R_k\) span \(S_1\), then every element of \(X_A[2^r]\)
is visible in \(J\).

With a single partner the visible subgroup of \(X_A\) in the graph quotient
\(Z\) is cyclic. So if \(X_A\simeq(\mathbb Z/2^r)^2\), one partner never makes
every element of \(X_A[2^r]\) visible through \(Z\).

**Proof.** Let \(Z_i\) be the graph quotient of \(A\times B_i\) and \(T_i\)
the image of \(K_{i,r}\). By Proposition III.11.1, \(T_i\) is the kernel of
\(H^1(\mathbb Q,A)\to H^1(\mathbb Q,Z_i)\). The graph subgroup consists of the
pairs \((a,-a)\) with \(a\) in the common subgroup, so addition
\(A\times B_i\to J\) factors through \(Z_i\). The inclusion \(A\subset J\) is
then the composite \(A\to Z_i\to J\), and \(T_i\) dies in \(H^1(\mathbb Q,J)\).
The kernel is a subgroup, so \(\sum_iT_i\) dies too.

For the spanning statement:

1. Let \(\iota\colon M_1\to M_r\) be the inclusion and
   \(\pi=2^{r-1}\colon M_r\to M_1\). Then \(\iota\pi=2^{r-1}\) on \(M_r\).
2. There is no rational residual torsion, so \(\iota_*\) is injective on
   \(H^1\).
3. Hence the kernel of \(\pi_*\) on \(S_r\) lies in \(S_r[2^{r-1}]\). Since
   \(S_r\) is free, \(S_r[2^{r-1}]=2S_r\). Conversely \(2S_r\) maps to zero in
   the \(\mathbb F_2\)-space \(S_1\).
4. So \(S_r/2S_r\to S_1\) is injective. Both sides have \(2^{\dim S_1}\)
   elements, so it is an isomorphism.
5. The map \(\pi_*\) sends the Kummer class of a point modulo \(2^r\) to its
   class modulo two, so it carries \(K_{*,r}\) onto \(R_*\).
6. If the lines span \(S_1\), Nakayama's lemma over \(\mathbb Z/2^r\) shows
   that the cyclic groups \(K_{A,r}\) and \(K_{i,r}\) generate \(S_r\). The
   quotient by \(K_{A,r}\) is then all of \(X_A[2^r]\).

For one partner the visible subgroup through \(Z_1\) is \(T_1\), a quotient of
the cyclic group \(K_{1,r}\). ∎

The pair at 13361 (Theorem III.11.2, `th:visibleorder`) therefore makes visible
exactly a cyclic summand of order \(2^{D-1}\) through its graph quotient. When
\(X_A\simeq(\mathbb Z/2^r)^2\) and the rank is one, \(S_1\) has dimension
three. So this mechanism needs at least two rank-one partners whose lines,
together with \(R_A\), span it.

## Raising primes with an order-four triangle

Use the notation of Theorem I.2.6.1 (`th:pairdegrees`):

- \(E=[1,-1,1,-9,-8]\), of conductor 431;
- \(q\in\mathcal Q\);
- \(f_\pm\), the new lines at level \(431q\) with \(U_{431}=1\) and
  \(U_q=\pm1\);
- \(d_\sigma=v_2(\sigma(q+1)-a_q(E))\).

Write \(\delta(x,y)\) for the largest \(n\) such that the two integral Galois
representations are isomorphic modulo \(2^n\).

**Proposition (Raising primes for order four).**
For \(q\in\mathcal Q\),
\[
 \delta(E,f_\sigma)=d_\sigma,\qquad
 \delta(f_+,f_-)=D=\min\{1+v_2(q+1),1+t_+,1+t_-\}.
\]
The function \(\delta\) satisfies
\(\delta(x,z)\ge\min\{\delta(x,y),\delta(y,z)\}\). Among all primes, the primes
\(q\in\mathcal Q\) with \(d_+=d_-=3\) have natural density \(2^{-8}\). For them,
\(\delta(E,f_\pm)=3\) and \(\delta(f_+,f_-)\ge4\). At \(q=31\), by contrast,
\(\delta(E,f_\pm)=2\).

**Proof.** The second formula is Theorem III.4.1 (`th:mutual`).

For the first, write \(d=d_\sigma\). On \(\mathcal Q\), Theorem I.2.6.1 gives
\(a_n(f_\sigma)\equiv a_n(E)\bmod 2^{d}\) for \(q\nmid n\), and
\(v_2(a_3(f_\sigma)-3)=d\).

- Upper bound: since \(a_3(E)=3\), the second fact gives \(\delta\le d\).
- Lower bound: the congruence holds at Frobenius elements for all primes
  outside \(2\cdot431q\). By Chebotarev, the traces agree modulo \(2^d\) on all
  of \(G_{\mathbb Q}\). The residual image is \(\mathrm{GL}_2(\mathbb F_2)\),
  which is absolutely irreducible. The trace Gram-matrix argument in the last
  paragraph of the proof of Theorem III.4.1 then gives an isomorphism modulo
  \(2^d\). It applies verbatim with \(E\) in place of one line, so
  \(\delta\ge d\).

Composing isomorphisms modulo \(2^{\min}\) gives the inequality.

For the density, Theorem I.2.6.1 shows that within \(\mathcal Q\), which has
density \(1/16\), the values \(d_\pm-2\) are independent with mass \(2^{-k-1}\)
at \(k\). So \(d_+=d_-=3\) has density
\(\tfrac1{16}\cdot\tfrac14\cdot\tfrac14=2^{-8}\).

For such \(q\), \(\Delta_+-\Delta_-=2(q+1)\) is a difference of two numbers of
valuation exactly three, so \(v_2(q+1)\ge3\). Also \(t_\pm=d_\pm+2=5\), so
\(D\ge4\).

At \(q=31\), \(a_{31}(E)=4\) gives \(d_\pm=2\), as recorded after
Theorem III.4.1. ∎

At 13361 the base curve agrees with the two lines only modulo four. There, a
one-digit comparison could match its Selmer groups with theirs only at level
one. When \(d_\pm=3\), it could match them through 4-Selmer. The two lines
themselves then match through at least 8-Selmer, by Theorem III.4.2
(`th:onedigit`).

## Every class of order dividing four on the twisted base curve

Fix such a \(q\). Fix an odd fundamental discriminant \(d\) with \(q\mid d\) and
\(431\nmid d\). Then \(E^{(d)}\) and \(f_\pm^{(d)}\) are new at the same level
\(N_d=431d^2\), the level of Theorem III.11.5.

In \(J_0(N_d)\), write:

- \(B_E\) for the embedded dual of the optimal quotient of \(E^{(d)}\);
- \(B_\pm\) for the embedded duals of the optimal quotients of
  \(f_\pm^{(d)}\), at their degree-one dyadic places.

\(E^{(d)}[2]\simeq E[2]\) is irreducible, so the isogeny class of \(E^{(d)}\)
has no rational 2-isogeny. Hence \(B_E\) is related to \(E^{(d)}\) by an
isogeny of odd degree.

**Theorem (4-torsion visibility for the twisted base curve, conditional).**
Assume:

1. **(H1)** The one-digit comparison of Theorem III.4.2 holds for the pairs
   \((E,f_\pm)\) at depth three, that is, their twists have equal local Kummer
   subgroups at precisions \(j=1,2\).
2. **(H2)** All three twists have coefficient rank one and finite 2-primary
   Shafarevich–Tate groups.
3. **(H3)** The common residual Selmer space \(S_1\) has dimension three, and
   \(\Sha(E^{(d)})[2^\infty]\) has no cyclic factor of order two.
4. **(H4)** The three rational residual lines \(R_E,R_+,R_-\) span \(S_1\).

Then every element of \(\Sha(B_E/\mathbb Q)[4]\) is visible in \(J_0(N_d)\).
Moreover, there is a finite subgroup \(G\) of odd order such that every element
of \(\Sha(E^{(d)}/\mathbb Q)[4]\) is visible in the quotient
\(J_0(N_d)/G\). This is the order-four case of Conjecture 7.1.1 for
\(E^{(d)}\), with the larger variety a quotient of the Jacobian of its own
level.

**Proof.**

*The Selmer group.* Since \(E[2]\) is irreducible, \(E^{(d)}(\mathbb Q)[2]=0\)
and \(\dim\Sha(E^{(d)})[2]=2\). By (H2), (H3) and the Cassels pairing, the
2-primary group is \((\mathbb Z/2^s)^2\) with \(s\ge2\). So \(S_2\) is an
extension of \((\mathbb Z/4)^2\) by \(E^{(d)}(\mathbb Q)/4\simeq\mathbb Z/4\).
It has order \(4^3\), exponent dividing four and at most three generators,
so \(S_2\simeq(\mathbb Z/4)^3\). Also \(S_2/K_{E,2}=\Sha(E^{(d)})[4]\).

*The common 4-torsion.* The full Hecke characters of \(E^{(d)}\) and
\(f_\pm^{(d)}\) at level \(N_d\) agree modulo 8:

- the good odd traces, by \(\delta(E,f_\pm)=3\), each multiplied by
  \(\chi_d(\ell)\);
- \(U_\ell=0\) for \(\ell\mid d\);
- \(U_{431}=\chi_d(431)\) on all three;
- \(T_2\): \(a_2(E)=-1\) and \(v_2(a_2(f_\pm)+1)=3\) by Theorem I.2.6.1, and
  the twist multiplies all three by \(\chi_d(2)\).

All three are new on the same ordinary block of odd level, with completions
\(\mathbb Q_2\) and residual image \(\mathrm{GL}_2(\mathbb F_2)\). Lemma
III.11.3 (`lem:vislattice`) with \(k=3\) then shows that each pair has the
same embedded 4-torsion. For \(B_E\) the dyadic branch is the whole 2-adic Tate
module, so the model comparison in the proof of Theorem III.11.5 reduces to
the odd isogeny above. For \(B_\pm\) it is the comparison made there.

*Visibility.* By (H1) and (H2), Proposition III.11.1 applies at \(r=2\) to
each pair \((B_E,B_\pm)\), with the matching taken from the actual common
subgroup. The spanning criterion with (H4) gives the claim for \(B_E\).

*Transfer to \(E^{(d)}\).* Let \(\phi\colon B_E\to E^{(d)}\) be an odd-degree
isogeny with kernel \(G\). Then \(E^{(d)}=B_E/G\) embeds in \(J_0(N_d)/G\). On
2-primary parts \(\phi_*\) is an isomorphism of \(H^1\), since \(G\) has odd
order. So each \(c\in\Sha(E^{(d)})[4]\) is \(\phi_*c'\) for some
\(c'\in\Sha(B_E)[4]\). The class \(c'\) dies in \(J_0(N_d)\), hence in
\(J_0(N_d)/G\). By the commuting square, the image of \(c\) there vanishes. ∎

The theorem is conditional. It proves nothing about a particular twist until
(H1)–(H4) are established for some \(d\).

## What remains open

- **(H1).** Theorem III.4.2 is stated for two newforms of the same odd
  squarefree level. Here \(E\) has level 431 and \(f_\pm\) have level \(431q\).
  At \(q\), both have residually trivial inertia and the twist ramifies, which
  is the second bullet of that theorem. Its proof proceeds place by place, by
  local type. A written extension to this pair of levels is still needed.
- **The event (H2)–(H4).** Theorem III.4.2 applies to \((f_+,f_-)\) with depth
  at least four. So the two lines have equal Selmer images through level
  three, and equal step-two forms. They cannot separate before step three.
  Hence (H4) forces two things:
  - the common step-one form vanishes;
  - the lines' common step-two form vanishes.

  Suppose the identity \(b_{0,r}+b_{1,r}=L\) from the proof of Theorem III.4.3
  (`th:separation`) extends to the pairs \((E,f_\pm)\) at \(r=2\). Since the
  depth \(\delta(f_+,f_-)\) is at least four, both pairs then have the same
  difference form \(L\), and (H4) requires \(b_{E,2}=L\). The two lines must
  still separate later, with distinct radicals independent of \(R_E\).
  Theorem III.4.3 proves only the first separation step of a single pair, and
  Volume III claims no joint independence beyond it.
- **No explicit twist.** Checking (H2)–(H4) for a specific \(d\) needs the
  rational Kummer lines of \(f_\pm^{(d)}\), whose coefficient fields are large.
  That computation has not been attempted. No prime \(q\) with \(d_\pm=3\) has
  been listed either.
- **Beyond this family.** Nothing here addresses order four for a general
  elliptic curve. There, the abelian-surface route rests on rational points on
  K3 surfaces.
