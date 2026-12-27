# Visibility of every two-primary class on twists of the conductor-431 curve

For every \(s\ge2\) there are positive-density families of rank-one
twists of \(E=[1,-1,1,-9,-8]\) with
\[
  \Sha(E^{(d)}/\mathbb Q)[2^\infty]\simeq(\mathbb Z/2^s)^2
\]
whose entire two-primary group dies in \(J_0(431d^2)\).
We use the [December finiteness theorem](HECKE_SIMULTANEOUS_VISIBILITY.md#from-radicals-to-rational-lines)
for rational lines. At \(s=2\) this realizes the four hypotheses
below with one raising prime and two opposite signs. One can take
\(q=10687\). The density argument does not identify a particular \(d\).

The two partners agree with each other longer than with \(E\).
[Choosing the prime](#two-separations-at-one-raising-prime) so that
inertia detects their first difference lets us compare both stages
against one partner. The [several-level construction](HECKE_SIMULTANEOUS_VISIBILITY.md)
also gives simultaneous visibility on the raised factors themselves.

Jetchev and Stein ask for an inclusion into a modular abelian variety
killing a given class ([Conjecture 7.1.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=19)).
Here a single inclusion works for the whole indicated group, with
\(h=0\) in their notation.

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

The statements below concern the indicated twist families only.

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

For such \(q\), \(\Delta_\sigma=\sigma(q+1)-a_q(E)\) gives
\(\Delta_+-\Delta_-=2(q+1)\), a difference of two numbers of
valuation exactly three, so \(v_2(q+1)\ge3\). Also \(t_\pm=d_\pm+2=5\), so
\(D\ge4\).

At \(q=31\), \(a_{31}(E)=4\) gives \(d_\pm=2\), as recorded after
Theorem III.4.1. ∎

At 13361 the base curve agrees with the two lines only modulo four. There, the
one-digit comparison guarantees matching with the base only at level
one. When \(d_\pm=3\), it gives matching through 4-Selmer. The two lines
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

## Two separations at one raising prime

**Theorem (Elliptic visibility with two opposite signs).**
For \(s\ge2\) put \(a=s+1,\ t=a+2\). Select
\[
 q\in\mathcal Q,\qquad d_+=d_-=a,\qquad v_2(q+1)\ge t .         \tag{5}
\]
This selection has natural density \(2^{-2s-6}\) among primes.
For each fixed such prime take the
[odd fundamental discriminants](HECKE_SIMULTANEOUS_VISIBILITY.md#the-family-and-its-density)
\(\mathcal D_{\{q\}}\), so \(q\mid d,\ 431\nmid d\) and
\(\operatorname{sgn}(d)\chi_d(431)=-1\). With relative density
\(C/8^t\), where \(C=\prod_{j\ge1}(1-2^{1-2j})\), the three
coefficient ranks are one, the groups are
\[
 \Sha(E^{(d)}/\mathbb Q)[2^\infty]\simeq(\mathbb Z/2^s)^2,
 \qquad X_+\simeq X_-\simeq(\mathbb Z/2^t)^2 ,
\]
and the three rational residual lines span. Here \(X_\pm\) are the
marked summands on the embedded duals for \(f_\pm^{(d)}\).
On this event the whole elliptic two-primary group is visible in
\(J_0(431d^2)\).

**Proof.** In the [simultaneous digit law of Theorem I.2.6.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
the two coordinates \(U'=(q+1)/2\) and \(V=(a_q(E)-q-1)/4\) are
independent Haar integers conditional on \(\mathcal Q\). We need
\(v_2(U')\ge s+2\) and \(v_2(V)=s-1\). These force the same valuation
\(s-1\) for \(V+U'\). Thus the prime density is
\(2^{-4}2^{-(s+2)}2^{-s}\).

Use \(f_+\) as base. The elliptic depth from it is \(a\).
Both signs have last unramified precision \(t\) at \(q\), and their
[mutual depth](HECKE_JOINT_PRIMARY.md#the-mutual-depth-of-the-two-lines)
is \(t+1\) by (5). In particular the two first comparisons are at
steps \(s\) and \(t\). Work before the common twist when computing
the difference cocycles, since it cancels.

The leading class \(Z_E\) at depth \(a\) is nonzero by exactness
(a coboundary could be removed by a basis change at digit \(a\)).
It vanishes on inertia at \(q\), since \(E\) is good and \(t>a\).
For \(Z_-\) at depth \(t+1\), match the signs through that precision
and write, for the same tame generator and arithmetic Frobenius lift,
\[
  \rho_\pm(\tau)=1+2^t M_\pm,\qquad F_\pm=\rho_\pm(\mathrm{Frob}_q).
\]
The two matrices \(M_\pm\) are primitive and equal modulo two.
The Steinberg quotient has eigenvalue \(\pm1\), so
\(M_\pm(F_\pm\mp I)=0\). If the two \(M_\pm\) agreed modulo four,
then \(F_+\equiv F_-\bmod4\) would give \(2M_+=0\bmod4\), impossible.
It follows that
\[
                 Z_-(\tau)=(M_--M_+)/2\bmod2\ne0 .
\]
No coboundary changes this value, as residual inertia is trivial.
Thus \([Z_E]\) and \([Z_-]\) are independent. This is the use of
the stronger selection (5). For a smaller mutual depth the inertia
test need not work.

Take initial dimension three and require the first \(t-1\) forms of
\(f_+\) to vanish. The [unequal-depth lemma](HECKE_SIMULTANEOUS_VISIBILITY.md#first-differences-at-unequal-depths)
now makes \(b_{E,s},b_{+,t},b_{-,t}\) independent uniform alternating
forms on that three-space. In particular no condition is imposed on
a later elliptic pairing. Requiring the three radicals to be a basis
gives
\[
               \frac{8C}{21}\,8^{-(t-1)}\frac{21}{64}
                    =\frac{C}{8^t}.
\]
The [rational-line calculation](HECKE_SIMULTANEOUS_VISIBILITY.md#from-radicals-to-rational-lines)
identifies this history with exactly the specified groups, ranks and
lines, using the finiteness input. The [integral realization](HECKE_SIMULTANEOUS_VISIBILITY.md#matching-inside-the-primitive-jacobian)
at \(k=a\) gives the common \(2^s\)-torsion in the primitive
Jacobian and a common free Selmer group of rank three at that
precision. The spanning criterion applies to the elliptic target,
which is [isomorphic to its embedded dual](HECKE_SIMULTANEOUS_VISIBILITY.md#the-elliptic-model).
The two transported generators give a basis of the elliptic primary
group. ∎

At \(s=2\), (5) has prime density \(2^{-10}\) and \(t=5\).
The common integral comparison through \(j=2\) gives (H1).
The above rank and group event gives (H2)–(H4), with finiteness
of the full two-primary groups in (H2) from the same external input.
Its relative density is \(C/32768\). No assertion about all primes
of elliptic depth three, or about a general elliptic curve, is needed.

### A raising prime for the order-four case

For \(q=10687\) the trace is \(-104\), so that
\(q+1-a_q=10792,\ -q-1-a_q=-10584\) both have valuation three,
and \(v_2(q+1)=6\). To check the
[eligibility and normalization](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
in the [class-number-one field at 431](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex),
reduce \(y^3-y-8\) modulo \(q\). Its factors are
\(y+3333\) and the irreducible \(y^2+7354y+5095\). The norm of
\(6y-13\) on the quadratic factor is \(9111\bmod q\), a nonsquare.
The generator \(3y^2+11y+1\) has norm \(q\), is \(301=45^2\bmod431\)
at the double root \(-12\), and has ordered residues \(1,3,5\bmod8\).
Thus \(q\in\mathcal Q\) and (5) holds.

Run
`python3 research/arithmetic/hecke-slice-profiles/replay/check_visibility.py`
from the root. The [finite check](hecke-slice-profiles/replay/check_visibility.py)
uses integer arithmetic (Python 3.12.3). It verifies the displayed
prime data, the trace at 11 and 168 spanning triples among 512.
It does not compute Selmer groups of an individual twist or verify
the distribution theorems.
