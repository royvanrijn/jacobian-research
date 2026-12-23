# Unbounded exponent with every rational group fixed at four

Fix \(E=[1,-1,1,-9,-8]\), \(A=E^{(-17447)}\) and
\(T=A^{(19417)}\). Write \(X(B/K)=\Sha(B/K)[2^\infty]\).
The [pencil at 19417](HECKE_PRIME_PAIRING.md#the-local-obstruction-at-19417)
gives first failure two, so \(T\) has rank zero and
\(X(T/\mathbb Q)=(\mathbb Z/4)^2\).

Use [the admissible primes](HECKE_PAIRING_CUBES.md#the-family-and-the-meaning-of-probability)
\(\mathcal U_0\). They are \(1\bmod 8\), nonzero squares at
\(431,73,79,239,743\), with \(X^3-X-8\) irreducible modulo the
prime. Use positive square classes supported on these primes,
omitting 19417 from the new choices. For \(r\) independent
classes \(u_i\) put
\[
 F=\mathbb Q(\sqrt{u_1},\ldots,\sqrt{u_r}),\quad
 G=\operatorname{Gal}(F/\mathbb Q),\quad \Lambda=\mathbb Z_2[G],
 \quad X=X(T/F).
\]
Call the field *admissible* here. The rational condition is
\[
 \operatorname{rank} T^\chi(\mathbb Q)=0,\qquad
 X(T^\chi/\mathbb Q)\simeq(\mathbb Z/4)^2
 \quad\text{for every character of }G.                         \tag{1}
\]
The superscript denotes the quadratic twist, including \(T\) for the
trivial character. Over \(F\) all these curves are isomorphic.

**Theorem (Sharp exponent in the admissible family).**
For every \(r\ge1\) the maximum exponent of \(X\) under (1) is
\[
 \boxed{2^{2+D_r}},\qquad
 D_r=\max_{0\le k\le r}\{\min(2k,r-k)-v_2(k!)\}.                 \tag{2}
\]
Infinitely many totally real fields of degree \(2^r\) attain it for
this **fixed** \(T\), with rank zero over the field. In fact one can
take disjoint blocks of a common sufficiently large even size and
obtain positive lower proportion in the product ordering of
[the cube law](HECKE_PAIRING_CUBES.md#the-family-and-the-meaning-of-probability).

| Degree | 2 | 4 | 8 | 16 | 32 | 64 | 128 | 256 | 512 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Maximum exponent | 4 | 8 | 16 | 16 | 16 | 32 | 32 | 64 | 128 |

In particular \(D_{3k}\ge 2k-v_2(k!)=k+s_2(k)\), where \(s_2\)
counts binary ones. Taking the maximum in (2) gives
\(D_r=r/3+O(\log(r+2))\). The unboundedness holds even if one
allows arbitrary totally real multiquadratic fields. The sharp upper
bound uses local descent and is asserted in the indicated family.

Three steps prove the theorem. Alternation gives a single integral
relation. Its inverse controls the exponent. To realise the necessary
coefficients of the relation, we move to three auxiliary twists where
a third pairing is defined. The auxiliary directions are discarded
before forming the field in the theorem.

## One relation determines the integral action

**Proposition (Equivariant pairing).**
Let \(F/\mathbb Q\) be totally real and multiquadratic, split at \(2,73,239,431\), and ramified only at good odd
primes of \(T\) acting by three-cycles on \(T[2]\).
These conditions give the common binary Selmer plane.
Suppose every character has finite first failure
\(h_\chi\) on the common plane, so its rational group is
\((\mathbb Z/2^{h_\chi})^2\) by [the lifting rule](HECKE_PAIRING_CUBES.md#the-family-and-the-meaning-of-probability).
Then for a non-zero-divisor \(f\in\Lambda\),
\[
 X\simeq(\Lambda/(f))^2,\qquad v_2(\chi(f))=h_\chi .            \tag{3}
\]
The ideal is intrinsic. Specialising any of the generators of
\(G\) to \(+1\) or \(-1\) gives the corresponding relation over the
smaller field for the indicated twist. In particular
\(|X|=2^{2\sum_\chi h_\chi}\).

**Proof.**
Character decomposition gives rank zero. Finiteness of \(X\)
follows from [the degree formula](HECKE_SELMER_SPECTRUM.md#what-survives-multiplication-by-the-field-degree). The residual \(S_3\) field
has imaginary quadratic subfield and hence trivial intersection
with \(F\). There is no two-torsion over \(F\). At the specified split
places the local conditions agree, and at good odd unramified
places the Kummer condition is detected on inertia.
At a ramified prime the residue degree in every intermediate field
is one or two. The three-cycle or its square still has no invariants.
Local duality and the local Euler characteristic give zero first
cohomology on \(V=T[2]\), hence at all two-power precisions.
This also covers the old twist prime 19417. In particular every
rational twist has the same binary local conditions as \(T\).
Thus for **every**
subgroup \(H\) and sign character \(\eta\) of \(H\), restriction
from the corresponding twist over \(F^H\) identifies its primary
group with \(X^{H,\eta}\) by inflation–restriction. The intermediate
twist has rank zero and finite primary group by the same isogeny.

Signed trace is adjoint to signed restriction and therefore induces
an isomorphism from signed coinvariants to that intermediate group,
by perfectness of the alternating Cassels–Tate pairings. We use
[Morgan–Smith, Theorem 1.3(ii) and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
and [their Shapiro comparison, Theorem 4.5 and Example 4.6](https://arxiv.org/pdf/2206.13403#page=13).
In particular \(N_G X=X^G\). Choose \(x,y\) mapping to generators
under ordinary trace to \(\mathbb Q\). They generate \(X\) over
the local ring \(\Lambda\) by Nakayama.

Write the pairing as \(\langle\ ,\ \rangle\) with values in
\(\mathbb Q_2/\mathbb Z_2\). Form
\[
 L(v,w)=\sum_{g\in G}\langle v,gw\rangle g
        \quad\text{in }\mathbb Q_2[G]/\Lambda .
\]
This is bilinear over \(\Lambda\) since all group elements are their
own inverses. It is alternating even at two. Indeed for \(g\ne1\),
\(\langle v,(1+g)v\rangle\) is the self-pairing of the trace to
\(F^{\langle g\rangle}\), hence zero. Subtract the identity term.

Lift \(L(x,y)\) to \(b\in\mathbb Q_2[G]\) and set
\(I=\{z\in\Lambda:zb\in\Lambda\}\). Pairing a relation between
\(x,y\) against both of them gives exactly the two conditions
that its coefficients belong to \(I\). The converse uses
perfectness, taking the identity coefficient. Thus the kernel of
\(\Lambda^2\to X\) is \(I\oplus I\).

Here principality needs proof. The map on invariants is onto by
\(N_G X=X^G\), so \(H^1(G,I)=0\) by the regular source.
The full lattice \(I\) has invariant rank one. Thus
\(\dim_{\mathbb F_2}(I/2I)^G=1\). Its binary dual has cyclic
coinvariants and is cyclic by Nakayama. Dimension \(|G|\) forces
that dual to be regular. Dualising back and lifting a basis makes
\(I\) free of rank one over \(\Lambda\). For a generator \(f\),
signed coinvariants now give (3). The order follows by taking the
determinant of multiplication by \(f\) over \(\mathbb Q_2\).
The same coinvariant argument gives specialisation, including the
group action of the complementary factors. The annihilator of
\(X\) is \((f)\), proving uniqueness up to a unit.

There is also a finite way to recover the relation. Modulo
\(\mathbb Z_2\), \(\chi(b)\) is the pairing of the two signed
traces, generators on the rational twist. Thus its valuation is
\(-h_\chi\). In particular \(bf\in\Lambda\) has odd augmentation
and \(b^{-1}\) is itself a generator of \(I\). For (1) take any two
classes in \(\operatorname{Sel}_{2^{r+2}}(T/F)\) whose traces
generate on \(T\). This precision suffices since the sum of
the signed restriction–trace operators equals \(2^r\) and each
trace is killed by four. The finite Selmer group identifies with
\(X\) at that precision by rank zero and absence of two-torsion.
Compute the \(2^r\) pairing entries of \(L(x,y)\), lift and invert.
This determines the integral action even when the small set of
bits below only determines the largest elementary divisor. \(\square\)

## The first ambiguity is biquadratic

Write \(g_i\) for the generator acting on \(\sqrt{u_i}\) alone,
\(t_i=1-g_i\), \(t_D=\prod_{i\in D}t_i\), and \(f=\sum f_Dt_D\).
These monomials form an integral basis and \(t_i^2=2t_i\).
Under (1) scale by an odd constant to take \(f_\varnothing=4\).
The values at the characters are all \(4\bmod 8\). Taking
differences gives \(4\mid f_i\) and \(2\mid f_{ij}\).
The bits
\[
        p_{ij}=f_{ij}/2\bmod2,\qquad q_{ijk}=f_{ijk}\bmod2       \tag{4}
\]
are unchanged by multiplying \(f\) by any unit. Indeed lower
coefficients contribute zero at the required precision and
overlapping factors contribute an extra two.

For \(r=1\) this gives \((\Lambda/4)^2\). For \(r=2\) there are
exactly two possibilities. Write \(f=4V+2p_{12}t_{12}\) with
\(V\) a unit. Dividing by \(V\) multiplies \(t_{12}\) by an odd
scalar since both \(g_i\) act on it by \(-1\). The residual
multiple of \(4t_{12}\) can be removed by multiplying by a unit
\(1+at_{12}\), as \(t_{12}^2=4t_{12}\).
Hence the full list, with both rows realised below, is

| \(p_{12}\) | \(X\) over \(\Lambda\) | underlying group |
|---|---|---|
| 0 | \((\Lambda/4)^2\) | \((\mathbb Z/4)^8\) |
| 1 | \((\Lambda/(4+2t_{12}))^2\) | \((\mathbb Z/2)^2\oplus(\mathbb Z/4)^4\oplus(\mathbb Z/8)^2\) |

Indeed multiplication by \(t_{12}\) in the \(t\)-basis has only
one nonzero row, \((1,2,2,4)\). The second relation has Smith
valuations \(1,2,2,3\) on one copy. Both groups have order \(2^{16}\).
The form of the second row alone supplies no arithmetic example.

## How large can the denominator be?

At a character put \(z_i=t_i/2\in\{0,1\}\) and write \(z_D\) for the
squarefree monomial. In the algebra of functions on the character cube,
\[
 U=f/4=1+\sum_{D\ne\varnothing}c_D z_D,\qquad
 v_2(c_D)\ge\max(1,|D|-2).
\]
Here \(c_D=2^{|D|-2} f_D\). Evenness follows by Boolean inversion
from the odd values of \(U\). Write \(U^{-1}=\sum_D d_D z_D\).
The least \(a\) with \(2^a/f\in\Lambda\) is exactly
\[
 a=2+\max_D\bigl(|D|-v_2(d_D)\bigr),                            \tag{5}
\]
including \(d_\varnothing=1\) and putting \(v_2(0)=+\infty\).
This is the logarithm to base two of the exponent by (3).

Expand \(U^{-1}\) as a convergent geometric series in \(U-1\).
Group terms by the set of **distinct** nonconstant monomials used,
say \(z_{S_i}\) for \(1\le i\le k\), with union \(D\).
For multiplicities \(j_i\ge1\) of sum \(n\), their contribution is
\[
 (-1)^n\frac{n!}{\prod j_i!}\prod c_{S_i}^{j_i}.
\]
It has valuation at least
\(\sum v_2(c_{S_i})+v_2(n!)\), since \(v_2(j_i!)\le j_i-1\).
Subtracting this bound from \(|D|\) gives at most
\(\min(2k,r-k)-v_2(k!)\). Indeed \(|S_i|-v_2(c_{S_i})\le2\)
and each nonzero coefficient costs at least one.
This proves the upper bound in (2).

If every \(c_{S_i}\) has valuation one, the sum for this fixed set
has valuation **exactly** \(k+v_2(k!)\). Divide by the term at
\(n=k\). For \(n\ge k+2\) all terms are even. At \(n=k+1\)
the ratio after summation is
\(-(k+1)\sum_i c_{S_i}/2\), even because either \(k+1\) is even
or there are an even number of odd summands.

For \(D_r>0\) let \(r_0\) be the smallest dimension giving the
same maximum. An optimising \(k\) there must have
\(r_0=3k\) or \(3k-1\). If \(r_0>3k\) the same \(k\) worked one
dimension earlier. If \(r_0\le3k-2\), \(k-1\) worked there too.
In particular \(k\) is unique. Partition these \(r_0\) directions
into triples, with a final pair in the second case. Set precisely
the corresponding bits in (4) to one, with all other pair and triple
bits zero. Consider \(d_{[r_0]}\) on this face. Equality in the bound
requires \(k\) distinct terms, all of valuation one, of sizes at most
three. Covering the face requires all triples, or triples and one
pair, with at most one repeated index in the all-triples case.
The prescribed bits leave exactly the chosen partition. Its
contribution has the exact valuation just proved and cannot cancel.
Thus (5) attains (2) already on this face. Extra directions
preserve the lower bound by specialisation.

Abstractly, one can take
\[
 f=4+\sum_{\text{chosen triples }D} t_D+
           2\sum_{\text{chosen pairs }D}t_D .
\]
Each character value is \(4\bmod8\). The module in (3) even carries
a perfect alternating pairing, the identity coefficient of
\((v_1w_2-v_2w_1)/f\bmod\Lambda\). Pair against all translates
of the coordinate vectors to see nondegeneracy. The arithmetic
argument will prescribe (4). It does not require this particular
lift of those bits.

## Recovering the bits on three auxiliary faces

Take two more independent directions \(b,c\) and temporarily enlarge
the field by both square roots. Index its four parallel faces by
\(a=1,b,c,bc\) and put
\[
 T_a(I)=T^{(a\prod_{i\in I}u_i)}.
\]
Assume all first failures are finite, equal to two on the face
\(a=1\) and at least three on the other three. On these last faces
let \(B_a(I)\) be the third pairing bit of \(T_a(I)\), so it is one
exactly at first failure three. Write
\(\partial_D B=\sum_{I\subseteq D} B(I)\) in \(\mathbb F_2\).

Use one generator of the relation (3) over the enlarged field.
Its four specialisations are \(f^a=\sum f^a_D t_D\).
For \(a\ne1\), the evaluation of \(f^a/8\) modulo two is \(B_a\).
Taking the integral alternating difference at indices \(D\)
before reduction gives
\[
 \partial_D B_a =
  \begin{cases}
     f^a_D/2\bmod 2 & |D|=2,\\
     f^a_D\bmod 2   & |D|=3 .
  \end{cases}
\]
In fact the integral difference is \(2^{|D|}f^a_D/8\).
The three-index coefficients of all four faces agree modulo two,
since specialisation substitutes zero or two. For a pair \(D\),
\(f^1_D-f^b_D-f^c_D+f^{bc}_D\) is a multiple of four by the
same substitution. All four pair coefficients are even. Therefore
the required bits over the **original** field are
\[
 \boxed{\quad q_{ijk}=\partial_{ijk}B_b,\qquad
 p_{ij}=\partial_{ij}(B_b+B_c+B_{bc}).\quad}                    \tag{6}
\]
A single change of face would leave an error at the precision
needed for the pair. Two changes remove it. Only rational pairings
occur on the right.

## Realising the bits by twists

**Proposition (Simultaneous prescription of pairs and triples).**
For any fixed \(r\) and any word in the \(\binom r2+\binom r3\)
bits (4), there exist fixed \(b,c\) and disjoint new blocks
\(u_1,\ldots,u_r\) satisfying the hypotheses of (6) and giving that
word. For every sufficiently large fixed even block size the new
blocks have positive lower proportion in product order.

**Proof.**
We specify the distribution input in detail since the three
auxiliary twists have the **same** residual plane \(S\). Treating
their pairings as independent would give an invalid proof.

### The weighted input

We use [the estimate on one subset](HECKE_PAIRING_CUBES.md#the-estimate-on-one-subset)
with fixed initial twists of \(A\). At height \(t\ge2\), take
a nonempty active block set \(I\) with \(|I|\le t\le s|I|\)
and \(s\) primes per block. The following sign has mean \(o(1)\)
against a bounded product of weights each omitting a block of \(I\),
and against additional individual prime weights.

* Take an **odd** number of fixed admissible twists, each further
  twisted by the product on \(I\). Take the sign of the sum of their
  height-\(t\) bits, extended by zero unless each plane survives
  through \(t\).
* All primes in the fixed twists are excluded from the variables.
  We may also exclude any fixed finite set.

To check this version, place the fixed twisting primes, including
19417, in the excluded set \(D\) of
[Theorem H, “What the induction keeps”](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Use its list at \(d=0\). This allows products of primes in \(D\) as
fixed twists, with common coordinate sum the identity on \(S\).
The earlier history is exactly zero on the listed planes. A common
translation by the nonzero alternating form on \(S\) reverses this
character because the list has odd size. Thus the
[box estimate of P14](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
applies. Choose \(t\) active primes meeting the blocks of \(I\)
and including the largest prime of this subset. Each single-prime
weight omits another active prime. Freezing the outside primes,
imposing order intervals and summing over the product cutoff are
exactly the steps of the one-subset estimate. No uniformity in a
growing \(s\) is used. At height one we only use fixed first-form
labels and their prime densities.

### Choosing the two extra directions

Use two blocks of four primes for \(b,c\). Require zero first bits
on the two singles, hence also the product, since \(T\) has first bit
zero and changes are additive. These singles have positive limiting
joint probability by the fixed first colours of the primes.
Require first failure three at \(T^{(b)},T^{(c)},T^{(bc)}\).
This still has positive limiting probability. For the pair first
impose third bit one on survival and then second bit zero, using
the identity (4) of [the cube law](HECKE_PAIRING_CUBES.md#from-the-estimate-to-a-joint-law)
in this order to remove the two tests with a factor \(1/4\).
The singleton requirements each omit a block of the pair.
Repeat on the singles, with the first-bit indicators retained
as individual prime weights after binary Fourier expansion.
This gives a factor \(4^{-3}\) conditional on the first bits.
Fix one such \(b,c\).

### Keeping the second pairings constant

Let the \(r\) new blocks vary outside the fixed support. For each
\(a=b,c,bc\) take the fixed variety
\(R_a=\operatorname{Res}_{\mathbb Q(\sqrt a)/\mathbb Q}T_{\mathbb Q(\sqrt a)}\).
For each block separately require zero **change** on twisting by it
in the first forms of \(T,R_b,R_c,R_{bc}\).
These are additive conditions with values in a fixed binary space
of dimension \(L\le1+3\binom42=19\). Indeed the fixed Selmer
dimensions are two and four by
[(2) in the cube argument](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height)
at height two. The additivity proof there uses
[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
with the coboundary adjustment at the fixed admissible bad primes.
In particular each single-prime vector is a fixed Frobenius label.
This use of the restriction of scalars concerns only *first* forms.
There is no assertion that higher forms are determined by prime labels.

For fixed even \(s\) the \(r\) zero sums have limiting probability
at least \(2^{-Lr}\). To see this, the labels in finitely many
prime positions have the limiting product law of their Chebotarev
frequencies. One can use the small-prime boxes in the one-subset
estimate, applying the fixed-set prime number theorem in each
interval and at the final cutoff, then letting the interval ratio
tend to one. For a single block with label law \(\mu\), Fourier
inversion gives \(2^{-L}\sum_\xi \widehat\mu(\xi)^s\ge2^{-L}\).
In subsequent averages the zero-sum indicators are finite sums of
products of single-prime weights.

All first bits on all four faces now vanish by additivity, since
they vanish at the four origins. For every \(I\) and \(a\ne1\),
the first form on the twist of \(R_a\) is
\[
 \pi_a^*\big(B_2(T_1(I))+B_2(T_a(I))\big).
\]
Here bits stand for forms on \(S\). This is exactly the quadratic
comparison (2) at height two. The coordinate sum \(\pi_a\) is
surjective and unchanged under the residual identifications.
The form is unchanged from the origin. Consequently the two bits
add to one. It suffices to force \(B_2(T_1(I))=1\) for the
\(m=r+\binom r2\) singles and pairs. The quadratic law on the
first face then gives this value everywhere and zero on the
other faces. This application of the law uses a translated origin
with first bit zero, as is also immediate by taking one difference
and applying additivity to a first form.

The \(m\) conditions cost a factor \(2^{-m}\). Remove the pairs
before the singles by the weighted estimate at height two.
At each removal the history indicator is automatic under the
retained first-form constraints. All other second-bit conditions
omit a block of the current subset. We have reached the required
survival on the three auxiliary faces, without assuming that any
of their nonempty vertices have finite first failure yet.

### Prescribing (6) and ensuring finite first failure

Keep these constraints. Put \(M=\binom r2+\binom r3\).
Every nonconstant Fourier character of the \(M\) requested bits
has negligible average with the constraints. To see this, expand
the differences on the right of (6).

* If a triple is selected, take this triple as \(I\). Its full
  vertex contributes exactly the third sign on the \(b\)-face.
  Every other factor, including all second-bit conditions, omits
  a block of \(I\), apart from the individual prime weights.
* Otherwise take any selected pair as \(I\). Its full vertex
  contributes the product of the three third signs. On the fixed
  first-form conditions, survival through three on these three
  planes is **equivalent** to the one second-bit condition on \(I\).
  Absorb that condition into the zero extension of the joint sign.
  All remaining subset conditions omit a block of \(I\).

In the triple case the zero extension is legitimate since the
pair and singleton conditions imply the entire quadratic law.
In either case signs off their defining histories can be set to
zero. We use the weighted input at \(t=3\) on one or three twists.
It follows by Fourier inversion that the limiting lower proportion
for any word together with these conditions is at least
\[
                         \eta=2^{-19r-m-M}.                    \tag{7}
\]
The right sides of (6) are defined on this event. We still need the
integral relation over the enlarged field in order to read them as
coefficients.

Choose \(H\ge3\) so large that \(3(2^r-1)2^{-(H-1)}<\eta\)
and use any fixed even \(s\ge H\). For any one nonempty \(I\)
and any fixed \(a\ne1\), the **unconditional** upper proportion
of survival through \(H+1\) on \(T_a(I)\) is at most \(2^{-(H-1)}\).
Indeed test the vanishing bits at heights \(H,H-1,\ldots,2\),
leaving the first survival indicator bounded by one. Here treat
all \(s|I|\) prime positions of \(I\) as **one block**, with the
outside positions frozen and then summed as in the one-subset
estimate. No omitted-block weights from the prescription are kept.
This is why the estimate also works for \(|I|>t\).
A union bound leaves positive lower proportion with all first
failures finite. The auxiliary origins were fixed at height three.
Now (3) and (6) apply. The selected \(u_i\) give the desired field
without adjoining \(\sqrt b,\sqrt c\). Finitely many previously
used primes can be excluded at each repetition, giving infinitely
many fields. This proves the proposition and, by the partition
argument, the theorem. \(\square\)

## What is determined

The auxiliary search is by finite tests. One can enumerate disjoint
blocks for \(b,c\) until their three first failures are three, then
enumerate new blocks, testing the rational faces through \(H\)
and (6). The proof gives termination for the indicated block sizes.
It gives no small search bound. In particular the exponent-eight
biquadratic row is an arithmetic existence result, with no numerical
biquadratic radicands certified here. The rational group orders alone
do not select even that row. In higher degree (3) gives a full module
test, while the prescription controls specified low coefficients.
The [higher auxiliary pairing test](HECKE_PROPER_SUBFIELDS.md)
realises both lifts above the regular proper-subfield diagram,
even with compatible pairings, restrictions and traces on every
proper field. Realisation of arbitrary lifts remains separate.

For a totally real multiquadratic field outside the local hypotheses,
(1) still gives rank zero, finiteness and the general bound \(2^{r+2}\)
from the sum of signed restriction–trace operators. To use (3) one
must justify descent of the local conditions. Extra invariant Selmer
classes need not be accounted for by the rational twists by formal
isogeny arguments alone. The [transposition construction](HECKE_SHA_EXPONENT.md)
attains this larger bound in every degree.

## Replay

From the repository root run

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_pairing_cubes.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_equal_four.py
~~~

The first checker includes the rational input at 19417. The second
tests the two integral biquadratic actions, inverse denominators,
the character specialisations in (6) and the finite binary changes
of coordinates used in the prescription. Its variable cubes are
formal. The arithmetic existence argument uses Theorem H and P14,
independently of these finite algebra tests.
