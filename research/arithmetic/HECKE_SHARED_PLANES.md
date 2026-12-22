# Shared Selmer planes at higher lifting steps

Two different graph twists can have exactly the same marked Selmer plane.
Their first forms then move together. **From the second pairing on,
the two surviving forms are independent at every fixed step.** For the
[explicit pair](#two-curves-with-the-same-plane) below, both planes
survive the first two steps with probability \(1/8\). Conditional on
this, the sum of the third pairings is a fair bit.

Four curves reveal a different phenomenon. Even with the same graph
and initial forms, one can force the four second bits to have even
sum or allow all sixteen patterns equally. In both constructions
the third bits are independent if all four planes survive.

## The vertex test

Use the [graph at 431](HECKE_PRIME_DEPTH.md#graphs-from-selmer-ranks)
and \(E=[1,-1,1,-9,-8]\). For vertex sets \(I_i\) take the quadratic
twists \(E_i=E^{(\Delta_{I_i})}\) by the signed products congruent to
one modulo four. In the common space \(H^1(\mathbb Q,V)\), \(V=E[2]\),
the [whole two-Selmer spaces](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero)
are \(S_i=\ker\Gamma[I_i]\), extended by zero in vertex coordinates.
Write \(U=\sum S_i\). All dimensions and pairings below are binary.

Take one common positive squarefree twist \(m\), supported on good
three-cycle primes and locally square at two, infinity and all old
bad primes. Probabilities are relative natural densities among these
products up to \(Y\), equivalently by maximum conductor. Write
\(F_{i,j}=2^{j-1}\operatorname{Sel}_{2^j}(E_i^{(m)})\subset S_i\).
The alternating pairing \(B_{i,j}\) on \(F_{i,j}\) is the Cassels–Tate
pairing on two lifts multiplied by \(2^{j-1}\), with radical \(F_{i,j+1}\).
A history specifies actual forms, including their domains.
[Theorem G](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
gives the first tuple by adding the restrictions of one uniform
alternating form on \(U\) to the initial forms at \(m=1\).

**Theorem (A test at every vertex).**
Fix \(j\ge2\) and a history through
\(j-1\). On \(T_j=\bigoplus_i\bigwedge^2 F_{i,j}\) form the map
\[
  M_j(t)=\left(\sum_i t_i,\ \left(\sum_{i:v\in I_i}t_i\right)_v\right)
          \quad\text{in copies of }\bigwedge^2 U.
\]
If \(M_j(t)\ne0\), the sign of \(\sum_i B_{i,j}(t_i)\), extended by
zero off the history, has sum \(o(N(Y))\), where \(N\) counts the
admissible products. Thus conditional on a positive-density history
each such bit is fair. More precisely, frequencies of tuples in the
same coset of \((\ker M_j)^\perp\) differ by \(o(1)\). No limit on the
other characters is needed. This holds also for exactly \(s\ge j\)
prime factors with \(s\) fixed, including individually admissible factors.
For a cancelling total wedge detected at a vertex, \(s\ge j-1\) suffices
for this sign estimate.

Whenever \(M_j\) is injective the next tuple is uniform on the full
product of alternating spaces. A sufficient condition at all steps is
linear independence of the columns \((1,\mathbf1_{I_i})\) for the sets
containing each given pair of vertices, checked separately for each pair.
Indeed apply the test to each exterior coordinate. In particular any
two or three distinct sets qualify. Through height \(h\) in the injective
case the probability of a specified compatible history is
\[
  2^{-\dim(\sum_i\wedge^2 S_i)
     -\sum_{j=2}^h\sum_i\binom{\dim F_{i,j}}2}.
\]
Compatibility means the first tuple belongs to the affine space of
Theorem G and each subsequent domain is the preceding radical. This
formula also holds at fixed \(s\ge h\). It follows by finite Fourier
inversion and induction. Probabilities of flags alone follow by summing
over forms with the required radicals.

### Translation on fixed auxiliary varieties

Here is the extension of the proof of
[Theorem H](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order)
that we need. The distinction between fixed and moving fields matters.
Fix a finite list of principally polarised varieties \(B\) whose
\(W=B[2]\) have filtrations by copies of \(V\). Allow extra fixed bad
places in \(\Sigma\). For \(h,h'\) acting trivially on every \(W\) put
\[
  L_B(a,b)=e_W(a(h),b(h'))+e_W(a(h'),b(h)).
  \tag{1}
\]
Evaluations here are independent of representatives. At step \(k\ge1\)
the tuple of forms can be translated by the simultaneous restrictions
of (1), preserving all earlier forms, with error \(o(N(Y))\) in counts.
The same is true with exactly \(s\ge k\) factors. One can partition by
the product's local square labels at extra fixed transvection primes.
In these parts the two-Selmer spaces refer to that label.

We give the details that extend the argument. There is no rational
two-torsion. At every moving prime the full local \(H^1\) is zero by
the filtration, since inertia on \(V\) is trivial and a three-cycle
has no fixed vector. This applies also after the restrictions below.
At fixed places compare by a locally square ratio. Thus the two-Selmer
spaces are fixed in the indicated parts. Symmetric pairings suffice
on the auxiliary varieties. The proof of the radical rule uses the
kernel and naturality statements of
[Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
and skew symmetry of Cassels–Tate under principal polarisation.
On binary values skew symmetry gives symmetry even without a rational
theta divisor.

As in [the proof of H](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex),
allow disjoint moving comparison pairs of primes \(p_r,q_r\), twists
by excluded primes and restrictions of scalars from composites indexed
by subsets \(J\) of those pairs, using \(\sqrt{p_rq_r}\).
The torsion is \(W[C_2^J]\) with orthogonal coordinate pairing and
coordinate sum \(\pi_J\). Translate by \(\pi_J^*L_B\) on the full
index sets only. One may arrange that \(h,h'\) fix all these
quadratic fields by multiplying by inertia at the moving primes.
This does not change evaluations of projected cocycles with values
in \(W\). Locally they are coboundaries and inertia acts trivially
on \(W\).

At the first step take primitives for the input pairs as in
[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374).
The varying primes have invertible Frobenius minus one. For ratios
nontrivial at excluded comparison or reference primes use the
coboundary lift in equations (3.5)–(3.6), as in H. If \(a=dP\)
locally and \(d\gamma=a\cup b\), the extra term pairs the twist
character with the fixed local character \(P\cup b+\gamma\).
For a nontrivial extra label use one reference product of that label,
separating divisibility at its primes. These terms only use quadratic
labels and constants. In particular no vanishing of local cohomology
at an old graph vertex has been assumed.

Starting with \(h\), commute successively with inertia at one prime
of each moving pair. The resulting element \(u\) acts trivially on
every coefficient module. At each commutation the cocycle value is
multiplied by the inertia difference. Their product kills every
proper subset and on a full subset gives the constant vector with
entry \((\pi_J a)(h)\). Thus \([u,h']\) fixes all actions, cocycles
and quadratic labels. The coboundary equation for the primitives
gives exactly (1) on the full subsets and zero elsewhere. This
argument permits arbitrary fixed \(W\), including a nontrivial
extension of copies of \(V\).

For clarity, the rest of the counting argument uses the following
features of H.

* The commutator is central in the finite field cut out by actions,
  cocycles, labels and primitives. On their joint kernel before the
  primitives, each primitive is a conjugation-invariant character.
  Chebotarev pairs the two signs above each label for any character
  nontrivial on the translations. The squarefree product count of H
  then applies on each allowed product label. Fixed reference primes
  can first be separated into divisibility cases.
* For \(k>1\) correlate twists by distinct new primes \(p,q\) of
  equal label. The comparison below replaces each sum by a step
  \(k-1\) pairing on the restriction with the new index. Partition
  by forms through \(k-2\). The two original history indicators at
  step \(k-1\) use factors omitting that index. The added translation
  on the other factors pulls back under coordinate sum. It preserves
  existence and orthogonality of lifts and changes the test by exactly
  the original translation. Extend the test by zero on formal tuples
  where the indicators or lifts fail. Its Fourier expansion therefore
  uses only characters changing under the enlarged translations.
  This proves negligible cross terms by induction. The divisor variance
  bound of H applies unchanged, using primes trivial at all fixed places
  to preserve the part. For a finite set of these primes with
  \(L=\sum 1/(p+1)\), the normalised limsup is at most \(2/\sqrt L\).
* For fixed \(s\) use [P14](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
  with the extra labels fixed on each prime before differencing.
  The bounded filtration length bounds all cohomology dimensions
  uniformly since adjoining moving primes does not enlarge the
  allowed \(H^1\) for \(V\). The primitive field still has bounded
  degree and log discriminant \(O(1+\log Z)\) for small primes
  bounded by \(Z=Y^{1/\log\log Y}\). The same central commutator
  works in the exceptional-zero argument. Conjugation by \(h'\)
  normalises \(\langle u,[u,h']\rangle\) and multiplies \(u\) by
  the inverse commutator, so the unique exceptional character
  there kills that commutator. Thus the uniform large-prime estimate
  and the box summation of P14 apply with one variable for each
  step. This argument uses three-cycles throughout. The active
  indices of [Smith I, Definition 4.19](https://arxiv.org/pdf/2207.05674#page=33)
  require identity Frobenius.

### Lowering the pairing

For a polarised isogeny \(\phi:B\to A\) with
\(\psi=\phi^\dagger,\ \psi\phi=2\), suppose \(x,y\in F_{B,j}\)
die under \(\phi\) on two-torsion cohomology. On \(T=F_{A,j-1}\)
write \(C=B_{A,j-1}\), \(K=\ker(\psi|_T)\). Then
\[
 B_{B,j}(x,y)=C(X,Y),\qquad \psi X=x,\quad\psi Y=y,
 \qquad X,Y\perp_C K.                                      \tag{2}
\]
Indeed a \(2^j\)-lift \(u\) of \(x\) gives \(\phi u\) killed by
\(2^{j-1}\), so take \(X=2^{j-2}\phi u\). Orthogonality follows
from \(\langle\phi u,k\rangle=\langle u,\psi k\rangle\), and
naturality gives (2). The possible differences lie in \(K\cap K^\perp\).
Adding a form vanishing against \(K\) preserves the choices.
For \(B=B_0\times B_0^{(d)}\) take the sum-and-difference isogeny
to the restriction of \(B_0\) from \(\mathbb Q(\sqrt d)\).
Then \(\psi=(\pi,\pi)\) on two-torsion, for coordinate sum \(\pi\).
On a common pair (2) computes the sum of the two entries.

### Proof of the vertex test

The first coordinate is H. Suppose \(\sum_i t_i=0\). Write the
tests as pairs \(x_i,y_i\), repeating curves and their vertex sets
as necessary. Use the [cancelling-wedge construction](HECKE_PRIME_DEPTH.md#cancelling-wedges)
at this step. We explain why it still works. The matrix
\(\sum x_i y_i^{\rm tr}\) is symmetric with even incident edge
sums by the graph kernel equations. It is a sum of \(zz^{\rm tr}\)
on supports inducing even degrees, by splitting cycles along chords
and then using nonedges and singletons. As in that construction,
attach auxiliary graphs with Selmer space the single line of
each \(z\). Their ramified Kummer conditions at the added vertices
persist under unramified twisting there. **A Selmer line lifts at
every step** by alternation and the radical rule. Thus the pairs
\((z,z)\) can still be appended. So can \((x_i,0),(0,y_i)\) on
copies of the current curves. These additions change no vertex test.
After zero padding, the rows of the two tuples together are totally
isotropic and extend to a self-dual binary code \(L\) as in H.

On the product \(B\) of the copies use \(A=B/(V\otimes L)\)
with the descended principal polarisation of H. Both tuples die
under \(\phi\) on cohomology. We have
\[
  0\longrightarrow V^{\oplus n}/(V\otimes L)
   \xrightarrow{\ \phi\ } W=A[2]\xrightarrow{\ \psi\ } V\otimes L
   \longrightarrow0 .
\]
For \(g\) fixing \(V\) let \(d_i(g)\) be the twist bit on copy \(i\).
For \(Z\in W\) write \(Z=\phi R\) with \(R\in B[4]\) and
\(2R=\psi Z\). The common action on \(E[4]\) contributes to
\((g-1)R\) a single linear map applied coordinatewise to \(2R\),
hence an element of \(V\otimes L\). Only the twist signs remain.
Weil duality gives
\[
  (g-1)Z=\phi((d_i(g)(\psi Z)_i)_i),\qquad
  e_W((g-1)Z,Z')=\sum_i d_i(g)e_V((\psi Z)_i,(\psi Z')_i).
                                                               \tag{3}
\]
In particular the action factors through the residual and quadratic
fields.

Take \(g\) in inertia at vertex \(v\) with nontrivial quadratic
inertia. It fixes \(V\) and \(d_i(g)=\mathbf1_{v\in I_i}\).
Take \(h,h'\) fixing all these actions. In (1) replace \(h\)
by \([g,h]\). On \(W\) this replaces \(a(h)\) by \((g-1)a(h)\).
On the original elliptic curves the translation vanishes. By (3)
the translation on the quotient factors through \(\psi\), and
adds to (2) the evaluation of
\(\sum_{i:v\in I_i}t_i\) against the form
\[
  (x,y)\longmapsto e_V(x(h),y(h'))+e_V(x(h'),y(h)).
\]
Such forms span the alternating forms. Over the residual field
evaluation on any finite space of global \(V\)-classes fills
\(\operatorname{Hom}(U,V)\) by \(H^1(S_3,V)=0\), simplicity and
\(\operatorname{End}_{S_3}V=\mathbb F_2\). Adjoining quadratic
fields cannot shrink this image since it has no trivial quotient.
Thus a nonzero vertex sum can be flipped.

Partition by all forms through \(j-2\) on the enlarged list.
Translation at \(j-1\) fixes the remaining elliptic history and
preserves the orthogonal lift conditions. As above set the function
to zero on inadmissible formal tuples. The sign changes, proving
the estimate. This proves the theorem.

### Computing the second-step probabilities

There is a useful explicit form of H's finite rule for **any graph
list**. Work in unrestricted conductor order, fixing a possible first
tuple. For each cancelling character the conditional mean of its
sign is a finite weighted sum of numbers
\[
                        0\quad\text{or}\quad \pm 2^{-r/2},          \tag{Q}
\]
where \(r\) is the binary polar rank of a quadratic polynomial
on a space of prime labels. Here are the polynomial and the weights.

Use the quotient in (2) at \(j=2\). Partition by any extra local
square labels needed for auxiliary vertices. On a part choose a
fixed reference product of that label. Separate the divisibility
pattern at its primes. The first forms of the curves and the
first form \(C\) on the quotient are affine functions of the
**sum** of the remaining prime labels by the cancelling-wedge
argument of H. The labels include primitive bits and local square
bits, including unit bits at the reference primes. Comparing to
the reference twist gives the fixed term. By the same squarefree
count as in G the label sum is uniform on the binary span of the
occurring labels. In detail the prime sets are Frobenian, and for
each character nontrivial on this span a positive-density set of
primes has negative sign. The squarefree product counts on the
generated group therefore give equal main terms. Impose local
labels and the first tuple by affine equations. For a fixed part
the relative weight is the fraction of the span satisfying these
equations times
\[
   \prod_{p\mid m_0,\ p\mid m}\frac1{p+1}
   \prod_{p\mid m_0,\ p\nmid m}\frac p{p+1},
\]
where \(m_0\) is that part's reference product. These are the
divisibility weights before imposing the labels, by the Euler
factors in H. Normalise over the parts. At fixed factor count
one uses the convolution of the prime-label distribution instead
of assuming a uniform sum.

The key simplification is that the restriction \(C|_K\) in (2)
is constant on a part. Indeed the kernel classes can be represented
with values in the isotropic submodule \(\ker(\psi:W\to B[2])\).
This follows by exactness since the image \(V\otimes L\) in
\(B[2]\) is a direct summand as Galois module. Choose zero cup
primitives for pairs in this kernel. At a three-cycle the local
coboundary solutions can also be taken in that submodule by the
filtration. Thus all terms in the variation vanish, including
at the reference primes.

Choose a complement of the radical in \(K\), with basis \(k_i\)
and constant invertible pairing matrix \(D\). Fix arbitrary
preimages \(X,Y\) for the two tuples. Existence of orthogonal
lifts on the specified history says that both pair trivially
with the radical. Write \(c_X=(C(k_i,X))_i\) as a column, and
likewise \(c_Y\). Correcting both preimages in this complement,
the value in (2) is
\[
                  Q=C(X,Y)+c_X^{\rm tr}D^{-1}c_Y.
\]
Use zero correction for an empty complement. Thus \(Q\) has degree
at most two on the allowed affine space. After choosing an origin,
the polar form is \(Q(x+y)+Q(x)+Q(y)+Q(0)\). A radical direction
changing the value gives mean zero. Otherwise pass to the
nondegenerate quotient and split off symplectic pairs. Each
pair with terms \(uv+au+bv\) contributes \((-1)^{ab}/2\) to
the sign average. Include the constant sign to get (Q).
Fourier inversion with H's vanishing for noncancelling characters
recovers the tuple law.

## Two curves with the same plane

**Corollary (A third-pairing sum at 431).**
Take the two twists with parameters
\[
 d_0=-73\cdot239=-17447,\qquad
 d_1=d_0\cdot641\cdot857=-9584282639.
\]
Write \(P=\langle x,y\rangle\) for the classes of \(73,239\).
For admissible \(m\), let \(\mathcal E\) specify that both first and
both second forms vanish. Then
\[
 \Pr(\mathcal E)=\tfrac18,\qquad
 \Pr\big(B_{0,3}(x,y)+B_{1,3}(x,y)=1\mid\mathcal E\big)=\tfrac12.
\]
Both conclusions hold with exactly \(s\ge2\) twisting primes.
For unrestricted products or fixed \(s\ge3\), each ordered third
pair has conditional probability \(1/4\). In particular the outcome
where the first curve stops at eight and the second lifts to sixteen
has unconditional probability \(1/32\). On that outcome the first
has rank zero and \(\Sha[2^\infty]\simeq(\mathbb Z/8)^2\) by the
[lifting rule](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order).

The induced graph has only the edge \(641\)–\(857\). Its two-endpoint
block is invertible, so both kernels are exactly \(P\).
The conductors \(431d_i^2\) differ, excluding a rational isogeny.
The curves are geometrically isomorphic, as are all these graph twists.
The two first forms at \(m=1\) are zero. By G the common bit vanishes
half the time. The two second bits are then independent and fair, so
the specified history has probability \(1/8\). The vertex \(641\)
detects the sum on \(x\wedge y\) at step three. In this example the
quotient used in (2) is simply the restriction from
\(\mathbb Q(\sqrt{641\cdot857})\). The two-prime assertion for the
sum does not require equidistribution of either individual third bit.

In fact let \(J_i\) be the first step with nonzero bit on curve
\(i\), allowing infinity. In unrestricted conductor order the full
joint law is
\[
 \Pr(J_0=u,J_1=v)=
 \begin{cases}
  1/2 & u=v=1,\\
  2^{1-u-v} & 2\le u,v<\infty,\\
  0 & \text{otherwise}.
 \end{cases}
\]
After a shared zero first bit, the two waiting times are independent
geometric variables of parameter \(1/2\), by the history formula.
The upper density of either wait extending past step \(h\) is at
most \(2^{1-h}\) by the union bound. Thus almost every product
gives rank zero on both curves with respective primary groups
\((\mathbb Z/2^{J_i})^2\). This last limit uses unrestricted products.

### Arithmetic check

Run from the repository root with Python 3 and PARI/GP 2.15.4.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_shared_planes.py
```

The [checker](hecke-slice-profiles/replay/check_shared_planes.py)
uses the field, unit and local tests of
[the graph routine](hecke-slice-profiles/replay/check_selmer_line.py).
It checks the kernels, torsion and conductors and calls
[PARI ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
with seed 1. Its third entry is the dimension of
\(\Sha[2]/2\Sha[4]\), hence the rank of the first pairing by Kummer
and the radical rule. The second plus third gives the Selmer dimension
here because rational two-torsion is zero.

| Twist | Conductor | Two-Selmer dimension | First rank |
|---:|---:|---:|---:|
| \(-17447\) | 131195455679 | 2 | 0 |
| \(-9584282639\) | 39591002166526062662351 | 2 | 0 |
| \(58697\) (control) | 1484940595679 | 2 | 2 |

The internal replay also checks (3) on the extended binary Hamming
code and the character and norm calculations on a square. These
finite tests do not compute second or third pairings or establish
any limiting frequency.

## Four curves on a common plane

**Theorem (Four shared planes).**
Suppose four distinct graph twists have the identical two-Selmer
space \(P=\langle x,y\rangle\). Use unrestricted admissible products,
or a fixed count of at least the step being tested. At every step
\(j\ge3\), conditional on any positive-density earlier history, the
bits on the surviving planes are independent and uniform.

For completeness the joint law through the second step is as follows.
The first bits differ by fixed constants. If at most three planes
survive, or the four vertex indicators have nonzero sum, the next
bits are independent. In the remaining case the distribution is
uniform within each parity of the four second bits. The two parity
masses are determined by the finite first-pairing calculation of
[H for cancelling wedges](HECKE_PRIME_DEPTH.md#cancelling-wedges).
Indeed the vertex test kills all nonconstant characters except
possibly the sum of all four. That sum is read from first forms on
two fixed restrictions by (2), even at prime twists. At fixed factor
count one counts their prime labels with the product label fixed,
as in P14. Thus this describes the distribution to every fixed depth
for lists of at most four distinct twists with the same plane.

### A kernel that cannot grow

Only the four-term test remains. In the exceptional configuration
write the curves as \(B,B^{(a)},B^{(b)},B^{(ab)}\) with independent
signed vertex products \(a,b\) modulo squares. They remain independent
over the residual field since its only quadratic subfield is
\(\mathbb Q(\sqrt{-431})\). Group the curves in two rows of ratio \(a\).
Their restrictions from \(\mathbb Q(\sqrt a)\) are \(A,A^{(b)}\),
with common two-torsion \(W=V[C_2]\) and maps
\[
  0\longrightarrow V\xrightarrow{\iota}W
   \xrightarrow{\pi} V\longrightarrow0
\]
given by diagonal and sum. The map \(\iota\) is injective also on
\(H^1\) since \(V\) has no rational invariants. Suppress \(m\).

If the two curves of a row survive to step \(j\ge3\), then for
\(2\le l\le j-1\)
\[
 \pi F_{A,l}=P,\qquad F_{A,l}\cap\ker\pi=\iota P,\qquad
 F_{A,l}=F_{A,2}.                                             \tag{4}
\]
Indeed \(\psi=(\pi,\pi)\) gives containment of the image in \(P\),
and (2) gives surjectivity even at \(j-1\). If \(k\in F_{A,2}\)
is in the kernel, take \(v\in\operatorname{Sel}_4(A)\) with \(2v=k\).
Then \(\psi v\) is killed by two, hence belongs to the two-Selmer
space of the row. Therefore \(k=\phi\psi v\in\iota P\).
Conversely \(\iota P\subset F_{A,j}\) by applying \(\phi\) to lifts
on one curve. This proves (4) and makes every lift in \(F_{A,j-1}\)
orthogonal to its kernel. The same holds for the other row.

### Different spaces on the two restrictions

Partition by the first forms on the restrictions. Denote their
second spaces by \(T_0,T_1\). If they differ, take lifts \(X_i,Y_i\)
of \(x,y\) in them. Then
\[
  X_0+X_1=\iota z,\qquad Y_0+Y_1=\iota w
\]
for global \(V\)-classes, at least one outside \(P\) by (4).
Choose \(h,h'\) fixing all coefficient modules with \(P(h)=0\).
Formula (1) at step \(j-1\) is zero on both elliptic rows. On
the sum of the two evaluations in (2) it gives
\[
                 e_V(z(h),y(h'))+e_V(w(h),x(h')).
\]
This follows from adjointness of diagonal and sum. Choose the
evaluations to make it one, as in the vertex proof. The translation
fixes the first forms on the restrictions since \(j-1\ge2\).
Consequently this part contributes zero in the limit.

### Equal spaces on the two restrictions

Now take common lifts \(X,Y\in T_0=T_1\). Apply (2) a second time,
to \(A,A^{(b)}\). The four-term sum is a single step \(j-2\)
evaluation on the restriction from the biquadratic field of \(a,b\),
on orthogonal lifts of \(X,Y\). Call this variety \(R\).
The composite of the two sums on \(R[2]\) sends those lifts to
\(x,y\).

There is one conditioning issue. The last prescribed elliptic forms
are at step \(j-1\), one step **above** this evaluation.
Fix the elliptic histories through \(j-2\) and expand the remaining
four zero-bit indicators in characters on subsets of the four curves.
On the restrictions require the common \(T_i\) to have the image
and kernel in (4), and \(X,Y\in F_{A,j-1},F_{A^{(b)},j-1}\).
These are necessary tests using only forms through \(j-2\).
Compute the second reduction on this enlarged event, extending by
zero if orthogonal lifts fail. It agrees with the desired sign on
the original event, which is all that the expansion requires.

* For an odd subset use (1) at step \(j-1\) on the original curves
  with all lower forms on the enlarged list fixed. It changes each
  elliptic bit by one. The extended evaluation uses only lower forms.
* For an even subset pair its curves arbitrarily. Replace each pair
  of step \(j-1\) bits by (2) at step \(j-2\). This only uses
  restrictions from quadratic subfields of the biquadratic field.
  The empty subset needs none.
  At step \(j-2\) replace \(h\) in (1) by
  \([g_b,[g_a,h]]\), with \(g_a,g_b\) fixing \(V\) and changing
  the two independent signs separately. On cocycles the operator is
  \((g_b-1)(g_a-1)\). It kills every quadratic subfield module,
  including the one for \(ab\) where it is a squared difference.
  On \(R[2]\) it is the full group norm. The resulting translation
  pulls back from \(V\) by the composite sum. It leaves all tests
  and orthogonality conditions invariant and flips the evaluation
  on \(x,y\). Here \(h,h'\) fix the biquadratic and residual fields
  and have the requisite free evaluations on \(P\).

At \(j=3\) the last translation acts on first forms. It fixes both
row restrictions, hence even the partition by \(T_i\). All statements
about formal tuples use the zero extension in the proof of (1).
Every Fourier term therefore cancels. This proves the four-curve law.

## The same graph with two different second laws

**Proposition (Realising both laws).**
Start with the explicit pair \(B,B^{(a)}\) above, \(a=641\cdot857\).
There are infinitely many choices of a disjoint edge \(p,q\)
with no edges to the four old vertices such that for \(b=pq\)
all four initial bits on \(B,B^{(a)},B^{(b)},B^{(ab)}\) vanish
and, conditional on survival to step two, the second tuple is
uniform on the eight even patterns. There are also infinitely many
such edges giving the uniform law on all sixteen patterns.
Thus the probabilities of common survival to step three are
\(1/16\) and \(1/32\), respectively. The next tuple in each case
is uniform on all sixteen patterns. Use the same sampling as in
the four-curve theorem.

### Choosing the two new primes

Here first work at \(m=1\). Take the row restriction \(A\)
as above. Write \(\Sigma_0\) for the old places including two
and infinity. Let \(C=H^1(G_{\mathbb Q,\Sigma_0},V)\) be the finite
space of classes unramified outside them. It contains the old
vertex classes and the class \(a_*\) of the
[Selmer matrix lemma](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/graphs.tex).
Choose \(X,Y\in\operatorname{Sel}_2(A)\) over \(x,y\) by (2)
using the two zero first forms. The kernel here consists of
diagonals of classes in \(C\), by exactness and unramifiedness
of \(W\) away from \(\Sigma_0\).

Choose a transvection prime \(p\) split in \(\mathbb Q(\sqrt a)\)
such that every class of \(C\) is locally zero there and
\(\delta_p=0\) in the matrix lemma. It is a graph vertex with no
old adjacencies. We may prescribe in addition either
\[
  \text{(i)}\quad X_p=Y_p=0,\qquad
  \text{or}\qquad
  \text{(ii)}\quad X_p\ne0,\quad Y_p=0 .
\]
Subscripts denote localisation. To see the simultaneous choices,
first fix a residual reflection, make \(a\) split and make \(431\)
a square at \(p\). These quadratic prescriptions are independent
over the residual field. The diagonal formula in the matrix lemma
is \(\delta_p=\ell_p(\alpha)+\chi_{431}(p)\), using
\(-\operatorname{disc} F\) of square class \(431\). Include
\(\alpha\) among the finitely many old classes if necessary.
Over the residual and quadratic fields we can set all their
cocycle values at this Frobenius to zero by the evaluation argument.
For this lift of Frobenius, \(X,Y\) have diagonal values.
Multiplication by \([g,h]\), with \(g\) fixing \(V\) and interchanging
the \(a\)-indices and \(h\) fixing both actions, preserves every
old \(V\)-value and adjusts the two diagonal values by
\(x(h),y(h)\) independently, up to the invertible reflection.
Since \(a\) splits, diagonal coinvariants are a line in the two
copies of the reflection coinvariants. This gives both choices.

Take a finite Galois field unramified outside \(\Sigma_0\)
recording these actions, cocycles, all old square labels and the
following additional data. Include all two-Selmer cocycles of
\(A,B,B^{(a)}\) and primitives for the first pairings on these
spaces. Such primitives exist and can be made unramified outside
\(\Sigma_0\) by the argument of G. Impose a Frobenius class
as above in this field, taking any lift of the prescribed data.
Chebotarev gives infinitely many \(p\). Choose \(q\ne p\) with the
same Frobenius class in this field and adjacent to \(p\).
Indeed the vertex class of \(p\) is ramified there and the field
is unramified there. Evaluation on the kernel of this field is
therefore nonzero, hence all of \(V\) by simplicity. This lets
us prescribe the off-diagonal entry at \(q\) while keeping that
Frobenius class. Chebotarev again gives infinitely many choices.
In particular \(pq\) is locally square at the old places and
is the signed product. The four graph kernels are \(P\).

### Keeping the first forms fixed

We spell out the local variation used here since the new primes
are transvections. For two inputs locally zero at \(p,q\),
choose \(a_1=dP\) locally for the first and let
\(d\gamma=a_1\cup a_2\). In Morgan's (3.5)–(3.6) the local
coboundary lift gives the cup of the twist character with
\(P\cup a_2+\gamma\). The latter is an unramified character.
Changing \(P\) by an invariant makes no difference since \(a_2\)
is locally trivial. The bit is its value on Frobenius since the
twist ramifies. This value agrees at \(p,q\) by matching the
Frobenius classes. More explicitly one may choose the primes
above them to have identical Frobenius elements and use the same
solution for \(P\). The terms cancel. The old local terms vanish
by squareness, and all other terms by unramifiedness. This proves
equality on the indicated inputs without assuming invertibility
of Frobenius minus one at a transvection.

Apply this to \(x,y\) on each elliptic row member to get four zero
initial bits. By G the four move together. In case (i) every
class of \(\operatorname{Sel}_2(A)\) is locally zero at both new
primes, by the description of its kernel and lifts. The two
restrictions have the same two-Selmer space and first pairing,
as we now check.

At \(p,q\) the module \(W\) is locally two copies of \(V\).
The old local Kummer condition is unramified and the new one is
the pair of ramified graph lines, transverse to it. Away from the
two primes the conditions agree. A kernel class of
\(\operatorname{Sel}_2(A^{(b)})\) is \(\iota z\) with \(z\)
unramified outside \(\Sigma_0,p,q\). Subtracting the vertex
classes of \(p,q\) with appropriate coefficients removes the
ramification and leaves a class of \(C\). There is only one
inertia coordinate at a transvection. Since \(C\) is zero locally
at both primes, the ramified graph conditions force both
coefficients to vanish by invertibility of the edge matrix.
Thus the kernel classes are locally zero and the two kernels
coincide. This kernel argument works in both cases.

In (i) the old lifts \(X,Y\) are also allowed in the new space.
Both images under \(\pi\) lie in \(P\), so the spaces agree.
The preceding variation calculation gives equality of the
first forms there. This equality persists under all admissible
\(m\) by Morgan's formula, using the same two-torsion, cocycles,
pairing and primitives, with \(m\) locally square at \(p,q\).
Consequently (2) gives identical second sums for the two rows.
The vertex test makes the eight even patterns equiprobable.

### Separating the second sums

In case (ii) take a lift \(X'\) of \(x\) on \(A^{(b)}\).
Such a lift exists by (2). It has nonzero inertia at at least
one of \(p,q\). Otherwise it would be locally zero at both by
transversality. Then \(X+X'=\iota z\) with \(z\in C\), contradicting
\(X_p\ne0\). Choose \(h\) in that inertia group detecting \(X'\).
It fixes \(W\) and \(V\), and \(X'(h)\) is diagonal and nonzero.
It kills the evaluations of all old Selmer classes and both
kernels. For the new row its values are diagonal, since the
projected classes are in \(P\) and unramified there.

In (1) choose \(h'\) fixing both actions, with \(x(h')=0\)
and \(y(h')\) pairing to one with the diagonal entry of \(X'(h)\).
On either restriction (1) vanishes against the kernel, since a
kernel class evaluates diagonally at \(h'\) and to zero at \(h\).
It fixes all elliptic first forms and the old row form and flips
the reduced entry on the new row. The same calculation works for
all \(m\) since the two-Selmer spaces stay fixed. Thus the
four-term character also cancels. This gives all sixteen patterns.
The assertions about the next step follow from the four-curve
theorem.

## Scope

These are proofs for fixed lists and fixed finite depths. The
rectangle constructions choose primes by Chebotarev. They make no
claim about the smallest such primes. The complete law for
arbitrary lists with noninjective vertex test is open here.
For instance on a common plane a sum over all eight corners of
a three-dimensional cube of twists evades both the total and the
vertex tests. Separate four-curve laws do not determine this
eight-term character. The arguments also leave the individual
third bits on twists by a single moving prime open.
