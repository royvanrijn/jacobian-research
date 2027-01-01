# Codes in two-primary Tate–Shafarevich groups of fixed order

For \(E=[1,-1,1,-9,-8]\) write \(E_D=E^{(D)}\) and
\[
 X(D)=\operatorname{Sha}(E_D/\mathbb Q)[2^\infty],\qquad
 G_r=(\mathbb Z/2^r)^2,\qquad
 b(D)=v_2\left(\frac{L(E_D,1)}{\Omega_{E_D}\prod_\ell c_\ell(E_D)}\right).
\]
Use the full real period and finite Tamagawa factors as in the
[ordinary comparison at 431](HECKE_431_ORDINARY.md). Here order always
means the order of \(X(D)\). We do not fix the odd part of Sha.

One twist per bit suffices. Decode zero as \(A=G_1\oplus G_3\) and one
as \(B=G_2\oplus G_2\). All ten prime positions in each twist are fixed
except for one common prime \(q\). On the coded family every coordinate has
rank zero, two-Selmer dimension four, order 256 and \(b(D)=8\).
The sizes of the subgroups killed by four are 64 and 256 respectively.

There is a bias to overcome. Among these two groups the successive
alternating-form model favours \(A\) by **20 to 1**. We give three versions
of the message law.

* For any finite alphabet one can choose distinct groups of equal model
  probability, still using one twist per symbol. Filtering just by the
  tuple of isomorphism types then gives approximate uniformity along
  common cutoffs for every code.
* For \(A,B\) themselves a finite Frobenius condition gives an exactly
  uniform preliminary word. Requiring just \(b(D)=8\) in each output
  realizes that word, with the same model success probability for every
  word. The prime law after this test again has a common-cutoff error.
* **With deterministic thinning**, even the original \(A,B\) give an
  exact limiting uniform word law through **all** cutoffs on a set of
  positive upper prime density. The thinning can use just the group
  types and the ordering and sizes of primes in the prepared row.
  The ambient lower density and convergence on the unthinned family
  remain separate questions.

At order 256, [Theorem 3](#what-can-rotate-at-order-256) gives
fourteen products such that in every late proportional interval
one of them supplies **both** letters. Under a short character sum
hypothesis [Theorem 4](#spin-tests-on-two-fixed-supports) gives the
individual density of \(B\) and isolates a remaining third sign for
\(A\). With the choice of common product allowed to depend on the
prime, [Theorem 5](#uniform-words-if-the-common-product-may-be-selected)
gives all words at each prime in a positive-density Frobenius set.

[Theorem 6](#reading-the-absolute-third-sign) reads an individual
third sign with one initial value per local part. The new scalar
lift uses three quadratic norm equations and finite descent tests.
For an independent pair the moving field has degree 128 over
the fixed reference field, with joint linear disjointness for
distinct moving primes. On the [signed three-cycle family](#fixed-supports-on-the-signed-three-cycle-family)
the primes 887 and 463 give \(A\) and \(B\) on the same four
fixed vertices. Theorem 7 gives the second law under the short-sum
hypothesis. The prime estimate for the third sign remains open.

## Fixed supports

**Theorem 1 (Codes at constant valuation).**
Fix integers \(m,d,H\ge1\) and \(d\le T\le dH\). Use any nonempty alphabet
\(\mathcal A\) of distinct partitions
\[
     1\le r_1\le\cdots\le r_d\le H,\qquad \sum_i r_i=T,
     \qquad X_r=\bigoplus_i G_{r_i}.
\]
Fix a tolerance \(\delta>0\). There are sets \(I_1,\ldots,I_m\) of
\(2d\) old primes each, a common product \(P\) of \(2H-1\) further primes
and a positive natural density Frobenius set \(\mathcal Q\) such that,
with **the same supports for all words**,
\[
       D_j(q)=-Pq\prod_{p\in I_j}p,\qquad q\in\mathcal Q,
\]
every word \(w\in\mathcal A^m\) occurs with positive upper density
among all primes. Occurrence means \(X(D_j(q))\simeq X_{w_j}\)
simultaneously. At every occurrence
\[
  \operatorname{rank}E_{D_j(q)}(\mathbb Q)=0,\quad
  \dim\operatorname{Sel}_2=2d,\quad
  |X|=2^{2T},\quad b(D_j(q))=2T,\quad
  v_2(c(|D_j(q)|))=H+d+T .                                      \tag{1}
\]
Here \(c(n)\) is the level 1724 coefficient in the
[one-prime theorem](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group).
The old pool can have size \(O_d(\sqrt m)\).

Along one unbounded sequence of cutoffs, the word law relative to
\(\mathcal Q\), with one extra outcome for all other histories, is
within \(\delta\) in total variation of the model with word masses
\(p_w=\prod_j p(w_j)\) calculated below. For **every** nonempty code
\(C\subseteq\mathcal A^m\), conditioning on occurrence of a member of
\(C\) gives the corresponding conditional model to arbitrary accuracy
by taking the preparation sufficiently accurate. No linearity, balance
of symbols or variation of a coordinate is required.

**Proof.** Use the [finite table construction](HECKE_SHA_TABLES.md#finite-tables)
with positions indexed by the **coordinates**, never by the message.
Use one table output with \(d\) slots, all active, and take \(m\)
points as its inputs. Take an independent old graph on \(2d\) disjoint parts of
size \(Q\), a power of two at least \(\max(2,\sqrt m,2d-1)\) and minimal
with this property. Assign distinct points in \(\mathbb F_Q^2\) to
the coordinates. In successive parts take the vertex given at this
point by distinct forms from \(v,u+\lambda v\) (\(\lambda\in\mathbb F_Q\)).
Any two positions recover the point, so no pair of old vertices is
reused. The [prime graph](HECKE_RADO_VALUES.md) realizes the independent
graph with primes \(1\bmod4\) nonsquare modulo 431. Each marked kernel
is its full coordinate space and its basis wedges are private. This
proves joint exterior-square injectivity. Disjoint supports of size
\(2d\) would also work.

Apply [Theorem 2](HECKE_SHA_PROGRAMMING.md#3-prescribing-every-finite-height).
All fixed primes are \(1\bmod4\), \(q\) is \(3\bmod4\), and all are
nonsquares modulo 431. The \(H\) isolated edges preserve the marked
spaces. The twists have negative odd fundamental discriminants with
\(2(H+d)\) prime factors. A history on \(F_1=\operatorname{Sel}_2\) chooses an alternating
form on \(F_j\) with radical \(F_{j+1}\) at each step. For a letter
\(r\), require
\[
      \dim F_j=2n_j,\qquad n_j=\#\{i:r_i\ge j\},\qquad n_{H+1}=0 .
\]
An orthogonal sum of planes first paired nontrivially at their
respective \(r_i\) is one witness. The event includes **all** forms
with these dimensions. The [lifting rule](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group)
gives rank zero and exactly \(2(n_j-n_{j+1})\) factors of order \(2^j\).
Conversely, the indicated group already accounts for the entire
two-Selmer dimension by Kummer and vanishing rational two-torsion.
Thus the rank is zero and these dimensions follow from the group.
The two-primary Selmer length is \(2T\). The ordinary comparison and
the coefficient identity (1) of the one-prime theorem give (1) here.
The period quotient before Tamagawa correction also has a constant
valuation \(2(H+d)+2T\), since each transposition contributes one.

Mapping histories to words or the extra outcome contracts total
variation. Take the initial error smaller also than half the least
word mass. Each word then has positive frequency along the same cutoffs
in a row of positive prime density. For \(p_C=\sum_{w\in C}p_w\) and
error \(\delta<p_C\), division of the event counts by the code count
costs at most \(2\delta/(p_C-\delta)\) in total variation. This proves
the assertions, including the simultaneous choice for finitely many
codes. The row alone need not give a codeword at every prime.

Among rank-zero outputs with exponent dividing \(2^H\), the number
of possible letters at fixed \(d,T,H\) is exactly the number of these
partitions. Indeed the lifting rule forces even
multiplicities, and the construction realizes them all. For \(d=1\)
or \(H\le2\) there is no choice. With \(d=2,T=4,H=3\) the two
possibilities are precisely \(A,B\), and (1) gives coefficient valuation
nine. Adding the same \(h\ge0\) to every part and to \(H\) hides the
distinction even through the first \(h\) forms, which then all vanish.
The new common \(T\) is \(T+dh\).

## The probability of a group

Write \(a_j=n_j-n_{j+1}\), \(L_s=\prod_{i=1}^s(1-2^{-i})\) and
\(R_s=\prod_{i=1}^s(1-2^{-2i})\), with empty products one. Then
\[
 p(r)=\frac{L_{2d}}{\prod_{j=1}^H R_{a_j}}\,
       2^{-\sum_{j=1}^H\binom{2n_{j+1}}2}.                       \tag{2}
\]
In dimension \(2n\), to have radical dimension \(2b\), choose the
radical and a nondegenerate alternating form on the quotient of
dimension \(2a=2(n-b)\). Counting ordered independent vectors and
dividing by the number of bases gives
\(2^{4ab}L_{2n}/(L_{2b}L_{2a})\) choices for the radical.
Every nondegenerate alternating form has a symplectic basis.
In dimension \(2i\) its first two vectors can be chosen in
\((2^{2i}-1)2^{2i-1}\) ways, then one recurses on their orthogonal
complement. Dividing the number of ordered bases by the resulting
product gives \(2^{\binom{2a}2}L_{2a}/R_a\) forms. Divide the product
of the two counts by \(2^{\binom{2n}2}\). The transition
probability is \(2^{-\binom{2b}2}L_{2n}/(L_{2b}R_a)\), which
telescopes to (2).

In dimension four the 64 forms have ranks \(0,2,4\) with counts
\(1,35,28\). The two types follow different paths.

| Type | Dimensions through \(F_4\) | Probability |
|---|---|---|
| \(A\) | \(4,2,2,0\) | \((35/64)(1/2)(1/2)=35/256\) |
| \(B\) | \(4,4,0,0\) | \((1/64)(28/64)=7/1024\) |

Thus even an exact model law on the whole row would give conditional
probabilities \(20/21,1/21\) at order 256. For these symbols alone a
binary code has uniform conditional model law precisely when it has
constant Hamming weight. Replacing bits by \(AB,BA\) works at once
if two twists per bit are wanted.

### Equal probabilities with one twist per letter

There are arbitrarily large equal-mass alphabets already at \(d=3\).
For \(K\ge1\) take \(H=4K-1\) and the \(K\) triples
\[
          (i,\ 3K+1-2i,\ 3K-1+i),\qquad 1\le i\le K .             \tag{3}
\]
They are strictly increasing, have sum \(6K\), and have constant
difference \(3K-1\) between last and first. For a sorted triple
\((x,y,z)\) the exponent in (2) is
\(9(x-1)+5(y-1)+(z-1)=5(T-3)-4(z-x)\).
All three nonzero drops are one, proving equality. A smaller binary
example is \((1,4,4),(2,2,5)\) with drops one and two in opposite
orders. These give order \(2^{18}\) and two-Selmer dimension six.
For \(d=2\) and fixed \(T\), increasing the smaller part by one
multiplies (2) by \(1/16\), with a further factor \(R_1^2/R_2=4/5\)
when the parts become equal. Thus \(d=3\) is minimal for two distinct
equal-mass types in one coordinate in this model.

## A uniform preliminary message at order 256

There is another option when the alphabet must be \(A,B\).
One can specify the message by a finite Frobenius test **before**
requiring the common valuation. Only the group is needed to decode.

Use \(d=2,H=3\) and add two auxiliary plane readings per coordinate
to the list for Theorem 2 of the one-prime note. Use separate old
nonedges with private wedges, for example disjoint new pairs. These
are tests only. Their first bits give a label in \(\mathbb F_2^2\).
To retain the square-root pool bound use six parts and \(Q\ge 5\)
in the projection construction. At the same point use parts 1–4 for
the output and pairs of parts \(1,5\) and \(2,6\) for the two tests.
Every basis wedge remains private. The output twists are unchanged in size.

In each coordinate the output first form and label have 256 equally
likely values, independently in **natural density** relative to
\(\mathcal Q\). Indeed the first-step case of the
[commutator argument in Lemma 4](HECKE_SHA_PROGRAMMING.md#the-cancellation-needed)
with \(d=0\) there gives zero average for each nontrivial character
for each fixed ordinary choice. It preserves all the extra localization
conditions defining \(\mathcal Q\). The first forms are finite
Frobenius tests by (5)–(6) there.

* For zero admit seven distinct rank-two forms each with label \(00\).
* For one admit the zero form with any label, and three distinct
  rank-four forms each with label \(00\).

For any nonempty binary code \(C\) keep the first tests spelling a
word of \(C\). Each such word has relative density \((7/256)^m\)
in \(\mathcal Q\), so the preliminary law is exactly uniform.
Now ask **only** for \(b(D_j)=8\) at every output. Rank four in the
first form forces order 16 and fails this test. Rank two forces type
\(A\) on success and the zero form forces \(B\), by the two possible
partitions. Even without assuming a finite group, survival beyond
step three would give length at least \(4+2+2+2=10\) by the lifting
rule, so success is decided within the prescribed history.

Given the preliminary zero, model success costs \(1/4\). Given the
preliminary one, it costs \((4/7)(28/64)=1/4\). This explains the
three rank-four choices. Each joint word and success event has model
mass \((7/1024)^m\). Theorem 1's total variation argument for the
enlarged list gives arbitrarily close conditional uniformity along
common cutoffs, with positive upper density for every successful
word. The preliminary density does not prove a natural density for
success. Extra tests are unnecessary for the next result.

For instance the nonlinear code \((u,v,uv)\) gives \(000,010,100,111\).
Their raw model masses are in the ratio \(8000:400:400:1\).
The preliminary test gives four equiprobable words and the model
success probability given each word is \(1/64\). All successful
outputs show the valuation vector \((8,8,8)\).

## Exact relative frequencies by selection

**Theorem 2 (Uniform words at all cutoffs after thinning).**
In Theorem 1 let \(W=\mathcal A^m\) and \(p_*=\min_{w\in W}p_w>0\).
For any \(0<\eta<1\) the preparation can be chosen to admit a single
subset \(\mathcal S\subseteq\mathcal Q\) consisting of occurrences with
\[
 \lim_{X\to\infty}
 \frac{\#\{q\in\mathcal S:q\le X,\ w(q)=w\}}{\#\{q\in\mathcal S:q\le X\}}
       =\frac1{|W|}\quad(w\in W),                                 \tag{4}
\]
and, along the common cutoffs in Theorem 1, **each** retained word
has frequency at least \((1-\eta)p_*\) relative to \(\mathcal Q\).
Thus the preparation and thinning can precede the choice of code.
Restricting to any nonempty \(C\subseteq W\) gives uniform law on \(C\)
in (4) and positive upper density among primes for every word.
One can instead balance just \(C\), with \(p_*=\min_{w\in C}p_w\).
The same argument applies to the successful preliminary messages.
In that version one can select using just the preliminary Frobenius
words and the common valuation test, without inspecting higher forms.

Two ingredients matter. Every large dyadic interval can be divided
into many bins while retaining the **average over preparations** in
the history theorem. A cap on the number kept from each bin prevents
a single incomplete bin from spoiling (4), even after a long gap.

### The history estimate in bins

For \(k\ge1\) divide \([2^k,2^{k+1})\) into \(k^3\) equal half-open
intervals \(J\). Use the [finite array of choices](HECKE_SHA_PROGRAMMING.md#a-finite-array-of-choices)
with \(L\) alternatives at each of \(H-1\) stages. A path \(\mathbf u\)
specifies the ordinary choices and hence \(P\). The final
\(\mathcal Q\) is common to all paths for this \(L\).
For \(N_J=\#(\mathcal Q\cap J)>0\) write \(\nu_{\mathbf u,J}\) for
the empirical history law there and \(e_{\mathbf u,J}\) for its
total variation distance from \(\mu\), the successive independent
alternating-form model. Then
\[
 \lim_{L\to\infty}\limsup_{k\to\infty}\max_{J\text{ at }k}
             \mathbb E_{\mathbf u} e_{\mathbf u,J}=0 .             \tag{5}
\]
Empty bins may be skipped. For fixed \(L\) all sufficiently late
bins are nonempty.

To prove (5), repeat [Lemma 4 and the argument through (13)](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index)
with the final prime uniform in \(\mathcal Q\cap J\).
The only analytic change is at pairing step one. For fixed \(L\)
there are finitely many paths, comparison lists and characters
in this proof. Their first-step tests and the row are class functions
on finite Galois quotients. Take one finite Galois compositum \(M/\mathbb Q\).
By [Lagarias–Odlyzko, Theorem 1.3 and §9](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf)
the count of any conjugacy class of proportion \(\rho\) up to \(x\) is
\(\rho\operatorname{Li}(x)+O_{M,A}(x/(\log x)^A)\) for every fixed
\(A\). Indeed the degree and discriminant are fixed before \(k\)
grows, and a possible fixed exceptional zero has \(\beta_0<1\).
Subtract at the two endpoints with \(A=6\). The integral over a bin
is \(\asymp 2^k/k^4\), so uniformly in its position
\[
               N_J\sim \operatorname{dens}(\mathcal Q)
                              \int_J\frac{dt}{\log t}.
\]
The commutator translations preserve the row, so all the required
first-step signed averages tend to zero uniformly in the bin.

For higher steps the Cauchy–Schwarz bound (12) in that proof applies
with this probability measure on \(q\) throughout. The diagonal is
still bounded by \(1/L\). On each off-diagonal pair the orthogonal
lift identity (9) is pointwise. After partition by the earlier histories,
the sign change under (11) forces every Fourier term to have nonzero
projected sum at the preceding step. The enlarged lists and number
of terms have the same bounds independent of \(L,k,J\). Thus taking
the maximum over bins before the limsup gives the same recursion
\(\delta_j(L)^2\le 1/L+C\delta_{j-1}(L)\) for available bounds,
starting at zero. Weights can still depend on the path and the bin,
independently of \(q\) within it. In particular take the signs of the
pathwise deviations from each next uniform transition. Fourier inversion
and summation over the finite history tree as in (13) give (5).
Subtracting two estimates for **prefix** total variation would lose a
factor of order \(k^3\) here.

### Selecting a path and balancing the counts

Let \(Q_K=\sum_{k\le K}\sum_{J\text{ at }k} N_J\).
Fix a small \(\epsilon>0\) and then \(L\) so large that for all large
\(k\) the maximum in (5) is below \(\epsilon/2\). The weighted average
\[
        Q_K^{-1}\sum_{k\le K}\sum_{J\text{ at }k} N_J e_{\mathbf u,J}
                                                                    \tag{6}
\]
has expectation below \(\epsilon\) for all large \(K\), since the
initial bins have bounded total weight. Some **one** path has (6)
below \(\epsilon\) along an unbounded sequence of \(K\), by finiteness.
Fix it forever. Convexity gives the same bound on prefix total variation
at \(X=2^{K+1}-1\). This supplies the cutoffs of Theorem 1.

Process **all** bins in increasing order for this one path.
Initially the cumulative count \(t\) kept per word is zero.
In a bin \(J\) at level \(k\), let \(N_J(w)\) count the occurrences of
\(w\). Keep the first \(h_J\) primes of each word in the bin, where
\[
 h_J=\min\left(\min_{w\in W}N_J(w),\ 1+\lfloor t/k\rfloor\right),
 \qquad t\ \longleftarrow\ t+h_J .                                \tag{7}
\]
No special cutoffs enter this rule. The count from the bin is at least
\(N_J(p_*-e_{\mathbf u,J})\) per word unless the cap intervenes.

There are only \(O(k^2)\) bins at level \(k\) where the cap is attained.
The first such bin makes \(t\ge1\). Each further one multiplies \(t\)
by at least \(1+1/k\), whereas \(t\le2^{k+1}\) throughout the level.
Their combined weight is \(O_L(2^k/k^2)\) by the bin estimate. Up to
level \(K\) this costs \(o(Q_K)\), since \(Q_K\asymp_L 2^K/K\).
Consequently on the chosen sequence
\[
               t/Q_K\ge p_*-\epsilon-o(1).
\]
Choose \(\epsilon<\min(\delta,\eta p_*/2)\). This proves the claimed
upper-density guarantee and implies that \(t\) tends to infinity.
At a cutoff inside a bin, counts for every word lie between the
previous \(t\) and \(t+1+\lfloor t/k\rfloor\). Their ratios tend to
one through **all** cutoffs, proving (4). The rule uses the same
supports even in bins that contribute nothing.

## The remaining density question

[Smith, Assumption 1.1(1) and Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4)
gives the alternating transition law over nonzero integer twists
ordered by absolute value. The curve has no rational two-torsion.
This density theorem supplies no relative error on our thin prime
family. In (5) a bad path can depend on the bin. Even a very small
mean error over many paths permits one exceptional path at a time,
rotating through all paths in successively longer blocks. Each path
could then have arbitrarily small prefix frequency for some letter
at the ends of its exceptional blocks. This is a limitation of the
estimate, without a claim that the arithmetic behaves that way.

**Open question (Positive natural density).**
For the fixed supports of a suitable preparation, can one select
uniform words on a set of positive **natural** density among primes?
For an exact test of this strengthening, enumerate \(\mathcal Q\)
in increasing order. Write \(A_w(N)\) for the number of occurrences
of \(w\) in the first \(N\) terms, before thinning. For fixed
\(a>0\) one can select each word in a given code with natural density
\(a\) relative to \(\mathcal Q\) if and only if for every word and
every fixed \(0\le s<1\),
\[
 \liminf_{N\to\infty}
 \frac{A_w(N)-A_w(\lfloor sN\rfloor)}{(1-s)N}\ \ge a .              \tag{8}
\]
Necessity follows by subtraction. For sufficiency, at each occurrence
keep it if doing so leaves the retained count at most \(\lfloor aN\rfloor\).
The resulting count is
\[
        \min_{0\le j\le N}\{\lfloor aj\rfloor+A_w(N)-A_w(j)\}
\]
by induction. On any subsequence take a further one with the minimizing
\(j/N\to s\). If \(s=1\) the first term suffices. Otherwise replacing
\(j\) in \(A_w(j)\) by \(\lfloor sN\rfloor\) costs \(o(N)\), and (8)
gives the lower bound \(aN-o(N)\). Different words have disjoint
occurrences. This proves the criterion. Since \(\mathcal Q\) has
positive natural prime density, a common positive \(a\) is equivalent
to having a uniform selection of positive natural density among primes.
For the unthinned model law
one would want the actual limits \(A_w(N)/N\to p_w\). Neither
conclusion follows from (6). In particular (4) gives no positive
lower prime density.

## What can rotate at order 256?

Use four independent old vertices, with space \(S\) of dimension four.
Take \(n\ge4\) choices \(u_i\) at the first ordinary step and two
choices \(v_j\) at the second, \(0\le i<n,\ j=0,1\). Write
\[
 P_{ij}=p_1u_i p_2 v_j p_3,\qquad
 D_{ij}(q)=-P_{ij} q\prod_{p\in I}p,\quad |I|=4 .
\]
Each of these is a fixed support. In this section a frequency means
the number of hits divided by the number of row primes in the
interval of indices \((\lfloor sN\rfloor,N]\) in (8).

**Theorem 3 (Simultaneous supply on a finite array).**
One can make this preparation with the following properties.

* On any four rows \(i\) of the array, the union of the eight
  \(A\)-events contains a Frobenius set of relative density at least
  \(105/4096\) in \(\mathcal Q\).
* On **any four distinct cells**, the union of the four \(B\)-events
  contains a Frobenius set of relative density at least
  \(63/2^{19}\) in \(\mathcal Q\).
* For \(n=7\), in every sufficiently late interval for each fixed
  \(s<1\), **the same cell for both types** has frequencies at least
  \(105/2^{16}\) for \(A\) and \(63/2^{22}\) for \(B\). The cell may
  depend on the interval. For general \(n\ge7\), at least \(n-6\)
  cells work in each such interval.

The first two assertions use just first pairings on elliptic curves
and on quadratic and biquadratic restrictions of scalars. No estimate
on a spin at a single prime is used.

### Matching the first forms

Use [Lemma 3 and the finite array](HECKE_SHA_PROGRAMMING.md#a-finite-array-of-choices).
At each ordinary step take an infinite supply of alternatives before
retaining the indicated finite number. Keep alternatives with identical
first forms on every entry of the list entering that step, after
twisting by the new edge. This is pigeonholing on finite marked spaces.
In particular, at the second step include the restrictions comparing
**every** pair of first choices. Include all the corresponding
comparisons in the list for the last step.

Equality persists after the later edges. Indeed when exchanging
two alternatives the ratio is locally square at all earlier places
and the later vertices. At a later vertex this follows by reciprocity
from residues \(1\) or \(-1\) modulo the two alternatives, both of
which are \(1\bmod4\). The relative character is unchanged, and the
old classes vanish at both exchanged primes. The [local comparison
(5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison) therefore
uses the same two evaluations before and after the later edges.
One can keep the same primitive since the coefficient module and
cocycles agree and it was already unramified outside the old places.

Thus the elliptic first form \(C\) is common to every cell, uniform
on 64 values by the first-step translations. Put \(U=\operatorname{rad} C\).
For a horizontal comparison \(i,k\) write \(R_j\) for the restriction
from \(\mathbb Q(\sqrt{u_i u_k})\) at column \(j\), including the final
twist. Its marked two-Selmer space and first pairing are the same
at both columns. Write \(\rho\) for coordinate sum and \(\Delta\)
for diagonal. The [orthogonal lift formula (9)](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index)
at step two now gives the following identities of forms on \(U\).
\[
 C_{2,ij}=M+H_i+jV_0,\qquad M=C_{2,00},\qquad H_0=0 .              \tag{9}
\]
Indeed horizontal differences are independent of \(j\), and the
vertical difference at row zero is read on the restriction from
\(\mathbb Q(\sqrt{v_0v_1})\). All offsets are Frobenius tests.
This does not assert that \(M\) is one.

Given \(C\), the \(n-1\) horizontal offsets and \(V_0\) are
independent uniform forms in natural density. For \(H_i\) use the
[commutator translation (11)](HECKE_SHA_PROGRAMMING.md#the-cancellation-needed)
with inertia at \(u_i\), \(i\ne0\). Of the comparisons with row
zero it changes only the one indexed by \(i\), by a pullback
\(\rho^*\beta\). The orthogonality tests are preserved and the
offset changes by \(\beta|_U\). Inertia at \(v_1\) works for
\(V_0\). The final commutator fixes the localizations for the
entire array. These translations are bijections on a common finite
Galois quotient, so give the assertion by Chebotarev. Any row can
serve as origin.

### A second difference on a plane

Suppose \(C\) has radical a plane \(U=\langle x,y\rangle\).
Fix a pair \(i,k\) with \(H_i=H_k\). There is a Frobenius bit
\(L_{ik}\) such that whenever the four second forms on these two
rows vanish,
\[
              \sum_{r\in\{i,k\},\,j=0,1} C_{3,rj}(x,y)=L_{ik}.    \tag{10}
\]
The bit is defined even when the four second forms do not vanish.
For disjoint such pairs the bits are independent and fair given
\(C\) and all the offsets in (9).

Here is the lift argument for a **proper** radical. Let \(T\) be
the common two-Selmer space of \(R_j\), \(D\) its first form,
\(K=\ker(\rho|_T)\) and \(T'=\operatorname{rad}D\). We have
\(\Delta S\subset K\) and \(D(Z,\Delta s)=C(\rho Z,s)\) by adjunction
for the embedding of either elliptic factor. Hence \(\rho K^\perp
\subset U\). The step-two comparison gives equality, and on
\(K^\perp\) reads the sum of the two second forms on \(U\).
Their equality makes \(K^\perp\) totally isotropic. Since
\((K^\perp)^\perp=K+T'\), we get \(\rho T'=U\).

In fact \(K\cap T'=\Delta U\). For \(k_0\) in the intersection take a
four-Selmer lift \(z\) with \(2z=k_0\). With the sum-and-difference
isogeny \(\phi\) of the comparison, \(\phi^\dagger z=(a,b)\) is
killed by two, hence \(a,b\in S\). Then
\(k_0=\phi\phi^\dagger z=\Delta(a+b)\). Pairing \(z\) with
\(\Delta s\) by either embedding gives \(C(a,s)=C(b,s)\) for
all \(s\in S\), so \(a+b\in U\). Conversely \(\Delta U\subset T'\)
by adjunction. This uses the Kummer-compatible naturality in the
[lifting rule](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group).

Choose common lifts \(X,Y\in T'\) of \(x,y\), using just the
first-form data. When the elliptic second forms vanish, every such
lift is orthogonal to \(\Delta U\) for the second pairing on \(R_j\).
Indeed pairing against \(\Delta s\), \(s\in U\), gives the elliptic
second pairing of the projection against \(s\) by adjunction on a
four-Selmer lift. The step-three comparison gives the horizontal
sum as \(C^{R_j}_2(X,Y)\). Now compare \(R_0,R_1\) at step two.
Their second sum on \(X,Y\) is always defined and is an orthogonal
first pairing on the biquadratic restriction. This defines \(L_{ik}\)
and proves (10).

Use successive inertia differences at \(u_i,v_1\) in (11) of the
one-prime proof. Their product kills every one-field module and
the biquadratic modules for the other disjoint pairs. On the chosen
module it is the full norm. It preserves the choices of \(X,Y\)
and the final orthogonality tests, and adds \(\beta(x,y)\) to the
last evaluation. Taking this bit to be one proves the asserted
conditional law. In particular we have not conditioned a Chebotarev
count on the unknown value of \(M\).

### Counting the two events

On four rows, require rank two for \(C\), the four horizontal
bits split two and two, \(V_0=0\), and \(L_{ik}=1\) on each
equal pair. The relative density is
\[
              \frac{35}{64}\,\frac38\,\frac12\,\frac14
                       =\frac{105}{4096}.
\]
Whatever \(M\) is, one pair of rows has all four second forms
zero. Its third bits sum to one, so at least one group is \(A\).
With the other value of \(M\) the other pair would work.

For \(B\) take \(C=0\). Identify the second forms with six bits,
and write \(Q(Z)=Z_{12}Z_{34}+Z_{13}Z_{24}+Z_{14}Z_{23}\).
Nonsingularity means \(Q=1\), and its polar form is nondegenerate.
For any four distinct cells subtract the first offset from all four.
The remaining three offsets are either independent uniform six-bit
vectors or two independent uniform vectors and their sum. Indeed a
relation amounts to a nonempty even subset with even incidence
at each row and column in (9). Only a rectangle allows one.

In the independent case require the third vector to be the sum of
the first two. In both cases require polar product one for the first
two. These tests have joint conditional probability at least
\((63/64)(1/2)(1/64)\). On the resulting affine plane of four
forms the sum of the four Pfaffians is one, regardless of the
translate. At least one group is \(B\). Including the probability
\(1/64\) of \(C=0\) gives the second bound.

A positive-density Frobenius test has that same limiting frequency
in every fixed proportional interval by subtraction. There are only
finitely many tests. Eventually at most three cells are below the
stated \(B\) threshold, since four such frequencies would sum to
less than half the union bound. Similarly at most three rows have
both cells below the \(A\) threshold. Deleting those rows and every
row with a deficient \(B\) cell leaves at least \(n-6\) rows.
This proves Theorem 3. Already for \(n=4\), if the choice of cell
may depend on the prime, the two disjoint first-form tests give
positive natural density for each letter after selecting a witnessing
cell and thinning by (8).

## Spin tests on two fixed supports

Keep column zero and two rows \(0,1\) from this preparation. Put
\[
 \mathcal D=\{q\in\mathcal Q:\operatorname{rank} C=2,\ H_1=0\}.
\]
It is Frobenian with relative density \(35/128\). On it write \(b\)
for the common second bit. When \(b=0\), write \(c_i\) for the third
bit of row \(i\) on the common plane. The group is \(A\) precisely
when \(c_i=1\) on this event.

**Theorem 4 (Individual second forms and a relative third sign).**
Assume [the short real character sum conjecture (C)](HECKE_PRIME_SPIN.md#a-conditional-distribution-theorem)
for every fixed exponent. On **each fixed cell**, given the first
form, the second form is uniform on its radical in natural prime
density. In particular \(B\) has relative density \(7/1024\) on
\(\mathcal Q\). On \(\mathcal D\) the bit \(b\) is fair, and on
\(b=0\) the bit \(c_0+c_1\) is fair. These conditional uniformities
persist under any further fixed Frobenius tests of positive density
on their respective first-form strata.

The reductions to directed residue symbols below are unconditional.
For the prime sums we use (C) in the form of Koymans–Milović,
§2.5. For each fixed \(k\ge3\), sums of nonprincipal real Dirichlet
characters of modulus at most \(R^k\) on intervals of length at
most \(R\) are \(O_k(R^{1-\delta_k})\) for some \(\delta_k>0\).
Their [Theorem 1](https://arxiv.org/pdf/1809.09597#page=2) assumes
a Galois field and excludes inverse pairs. Here we use the extension
to directed relations proved in the individual spin argument.

### Two local corrections on the restriction

Write \(p=p_3\). Start just before the last edge. Let \(B_0\) be an
elliptic member or the horizontal quadratic restriction. Put
\(B_r=B_0^{(-pr)}\) and \(W=B_0[2]\). Use \(T\) for the fixed
two-Selmer space of \(B_0\) and \(B_r\), locally zero at \(p,r\).
The correction space we need consists of fixed classes of
\(\operatorname{Sel}_2(B_0^{(p)})\) whose values span the whole
unramified local cohomology on \(W\) at every final \(r\).
Each member of \(T\) still satisfies the conditions after inserting
just \(p\). It vanishes there, the old vertex and dyadic square
classes are unchanged, and the unramified twist at 431 preserves
the Kummer condition as in [Lemma 3](HECKE_SHA_PROGRAMMING.md#why-no-new-classes-enter).
The comparison field splits at 431 and at \(p,r\).

On an elliptic member use \(a_p\), since the only new edge is \(pr\).
On the restriction we need **two** classes. Before inserting \(p\),
coordinate sum maps \(T\) onto \(S\) by equality of the two elliptic
first forms and the [sum and intersection sequence](HECKE_FIXED_FOUR.md#3-comparing-two-third-primes)
([Morgan–Smith, (8.4) and Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=35)). After inserting \(p\) on
both curves their two-Selmer spaces are both \(S+\langle a_p\rangle\)
by the graph formula. The same sequence says that the image of
the new coordinate sum is the radical of the sum of the two
first pairings on this space. It contains \(S\) by persistence of
\(T\). An alternating form cannot have rank one, so the image
contains \(a_p\) too. Take a fixed lift of \(a_p\) and \(\Delta a_p\).
At \(r\) the unramified space is two copies of a line. The lift
has nonzero sum and the diagonal spans the kernel. This supplies
both corrections without a spin involving the moving singleton \(a_r\).

### Transport and asymmetry

We detail the application of the [four-prime cochain calculation](HECKE_FOUR_SPIN.md#2-transporting-the-lifts-within-a-ray-class)
and the [simultaneous transport](HECKE_FOUR_THIRD.md#3-transport-with-one-unramified-correction).
Work on a fixed first-form stratum, including first forms on the
restriction when used. Consider a sum of second evaluations on
pairs \(Z,Z'\in T\) in the appropriate first radicals. Make a
separate copy for each simple wedge. The two cases needed are

1. a nonzero bivector on one elliptic radical, and
2. one restriction evaluation on lifts \(X,Y\) projecting to \(x,y\)
   as in (10), optionally plus the elliptic bit \(b\).

In case 2 the lifts in the first radical exist on all of \(\mathcal D\)
by the proof of (10). Their second evaluation \(d\) agrees with
\(c_0+c_1\) when \(b=0\). Thus the sign on that event, extended
by zero, is \(\big((-1)^d+(-1)^{d+b}\big)/2\).

For each input cocycle allow all shifts by \(dP\), \(P\in W\),
where \(d\) here denotes coboundary. At a marked moving prime
there is exactly one \(P\) allowing a four-Selmer lift with this
double and locally zero as a cocycle. Indeed the local curve is
a ramified twist of a good curve, or two such factors. On each
factor the group modulo two is generated by local two-torsion
and the generator has no half by inertia acting as \(-1\) on
four-torsion. Hence a lift with zero local reduction in cohomology
is a coboundary. Its inertia vector on a tame generator is independent
of lift for a fixed double because \(T\) is unramified. Changing
the double by \(dP\) shifts this vector by \(P\). With vector zero,
the local coboundary comes from \(W\) and can be subtracted globally.

For each choice of shifted inputs take binary primitives
\(d\gamma=Z'\smile Z\) and \(d\eta_l=Z'\smile U_l\) for the
correction classes \(U_l\) just constructed, using the Weil pairing.
All inputs are Kummer on \(B_0^{(p)}\), so isotropy and Brauer
injectivity apply. Remove extra odd inertia as in the
[local comparison](HECKE_SHA_PROGRAMMING.md#the-local-comparison).
Use a common finite Galois field \(M_0\) for these data, all
first-form and row tests, any extra Frobenius tests and \(\sqrt{-1}\).
At a representative \(g\) for a Frobenius class require the shifted
\(Z,Z'\) to vanish on \(g\), and make \(\gamma(g)=0\) by adding
the character of \(-1\) if needed. Here \(r\equiv3\bmod4\).
The inputs and \(\gamma\) now vanish on the absolute group of
\(J=M_0^{\langle g\rangle}\). The zero-inertia test descends to
the marked degree-one prime in \(J\), since conjugating the lift
by an element fixing this marking transports its inertia vector
linearly when the doubled cocycle vanishes there.

Use the primes of \(J\) with symbol \(g\) in \(M_0/J\), of constant
multiplicity \(|C_{\operatorname{Gal}(M_0/\mathbb Q)}(g)|/|\langle
g\rangle|\) per rational prime of the class. Refine by narrow ray
class with modulus 8 above two and exponent one over the fixed
odd bad primes, including \(p\) and ramification of \(M_0\).
For a choice of shifts admitting simultaneous normalization take
a reference \(\mathfrak w\) in the class with those lifts. Skip
empty choices. As in the transport proof, write
\((z)=\mathfrak q/\mathfrak w\) with the ray and sign conditions,
so \(N z=q/w\). The permutation Kummer cocycle of \(z\), with
basis at \(h\langle g\rangle\) mapped to \((1,Z(h),\gamma(h))\),
gives \((\chi,U,L)\) with
\[
       dU=Z\smile\chi,\qquad dL=Z'\smile U+\gamma\smile\chi,
       \qquad \chi=\chi_{q/w}.
\]
The shifted four-lift at \(w\) transports as
\(Z_4+U+\chi Z+\sum_l\delta_l U_l\), with \(\chi Z\) pointwise.
The first three terms have unramified \(W\)-valued discrepancy
at \(q\), killed in cohomology by the corrections above. At \(w\)
all corrections are unramified and the new curve is good. At the
old places \(q/w\) is square, \(U\) is a coboundary modulo a
multiple of \(Z\), and the \(U_l\) are Kummer there since \(-w\)
is locally square at the old vertices, \(p\), two and 431.
At infinity use vanishing on each real factor. Thus normalization
propagates over the whole marked ray class, also for the other
input. There is no additional lift indicator.

In [the evaluation (7)](HECKE_FOUR_THIRD.md#the-sign-after-the-lift-tests)
replace \(U_*\) by \(U+\sum_l\delta_l U_l\) and \(L_*\) by
\(L+\sum_l\delta_l\eta_l\). The two differential equations hold
with these substitutions. The split local lifts and the diagonal
and anti-diagonal lifts at \(q,w\) in that calculation apply
componentwise, since both moving places split in the comparison
field. Each \(\eta_l\) restricts to a quadratic character over
\(J\) with equal values at the two markings by the ray condition.
Thus the extra terms cancel, leaving for each summand the change
\[
        \sum_{v=q,w}\big(\Gamma(\operatorname{Fr}_v)/2+
                                      L(\operatorname{Fr}_v)\big),
 \qquad d\Gamma=Z'_4\smile Z_4,\quad \Gamma\bmod2=\gamma .
\]
Here the primitive on four-torsion is chosen as in that calculation,
unramified at the marked \(w\). Its half on the absolute group of
\(J\) is a character because both lifts there take values in the
two-torsion, isotropic for the four-Weil pairing.

Using the same \(z\) throughout, the remaining moving symbol is
\[
       \left(\frac{\prod_{h\langle g\rangle:\ \sum\gamma(h)=1}
                                h(z)}{\mathfrak q}\right)_J .       \tag{11}
\]
As in [the signed prime average, (8)–(9)](HECKE_FOUR_THIRD.md#4-a-signed-prime-average),
the evaluation at \(\mathfrak w\) is a fixed residue test on the
generator, the character factors give ray tests, and replacing
\(z\) by an integral generator divided by a fixed denominator
uses only a finite unit adjustment. The corrected prime value is
independent of generator by the pairing identity. The row is
bi-invariant under \(\langle g\rangle\) and excludes the identity.

On the subgroup fixing the modules the sum of the indicators at
\(h,h^{-1}\) equals \(\sum e_W(Z'(h),Z(h))\). In case 1 this is
nonzero somewhere by joint evaluation on \(S\), since two linear
functionals detect any nonzero bivector, including one of rank four.
In case 2 take \(h_1,h_2\) fixing all modules and evaluating on
\(x,y\) as \((v,0),(0,w')\) with \(e(v,w')=1\).
For inertia \(g_1\) at \(u_1\) the commutator \(k=[g_1,h_1]\)
evaluates as \((\Delta v,0)\) on \(X,Y\) and as zero on elliptic
inputs. The inverse sum at \(kh_2\) differs from that at \(h_2\)
by one. Thus in both cases there is an asymmetric edge. The
[directed relation estimate (6)–(8)](HECKE_PRIME_SPIN.md#the-relation-on-embeddings)
under (C) gives mean zero. Summing the finitely many classes and
undoing the marking multiplicities proves Theorem 4 by Fourier
inversion. In particular uniformity at \(C=0\) gives
\((1/64)(28/64)\). Fixed proportional intervals follow by subtraction.

### Weaker tests and the missing absolute sign

For the lower bound for \(B\) alone there is a smaller test. At
\(C=0\) let \(Z\) count the planes of \(S\) where \(C_2\) is
nonzero. For ranks \(0,2,4\) it equals \(0,16,20\), respectively.
Indeed for each vector outside the radical there are eight partners
pairing to one, and each plane is counted six times. Thus
\[
             \Pr(B\mid C=0)\ \ge\ (\mathbb E[Z\mid C=0]-16)/4 .
\]
This holds empirically. A common positive margin over 16 on the
intervals suffices. For example fair signs on the 35 simple wedges
give \(35/2\) and a lower bound \(3/8\) on this stratum. It would
suffice for the **sum** of their 35 signed means to stay below
3 by a fixed margin. This avoids all rank-four bivectors in (11).

For \(A\) consider the signed mean \(m_i\) of \((-1)^{c_i}\) on
\(\mathcal D,\ b=0\) within an interval. Under (C) that sample
has relative frequency \(35/256+o(1)\) in \(\mathcal Q\). On it
Theorem 4 gives
\[
                      |m_0|+|m_1|\le1+o(1).                       \tag{12}
\]
Indeed the two signs agree half the time, so both their mean sum
and their mean difference have absolute value at most \(1+o(1)\).
Let \(\mathcal L\) be the closure of the union over **fixed** \(s\)
of the subsequential limits of \(m_0\). If \(1\notin\mathcal L\),
row zero satisfies (8) for both letters. If \(0\notin\mathcal L\),
row one does, by (12). In either case the positive margin is
uniform in \(s\) by compactness, since the \(A\) contribution from
this sample is \((35/512)(1-m_i)+o(1)\). Hence failure on both
supports under (C) forces **both 0 and 1** into this one set of
limits. Even convergence of the single prefix mean \(m_0\) to an
unspecified value would suffice, by subtraction. Neither (C) nor
the required control of this absolute third sign is proved here.

One can weaken the analytic inputs explicitly. Use the simple-wedge
margin above on each of the two supports, and require only a fixed
positive lower bound \(\rho\) on the mean over \(\mathcal D\) of
\[
  \frac{1+(-1)^b-(-1)^d-(-1)^{b+d}}4
          =\mathbf1_{\{b=0,\ c_0\ne c_1\}},
\]
in the sense of (8). Each signed term reduces to (11). If \(a_i\)
is the interval frequency **within** \(\mathcal D\) of \(A\) on
support \(i\), then \(a_0+a_1\ge\rho-o(1)\). It suffices that the
closed set of fixed-\(s\) limit points of \(a_0\) have diameter
less than \(\rho\). Indeed if it contains zero its maximum is
strictly below \(\rho\), so the second support works. Otherwise
the first works. This criterion needs neither unbiased spins nor a
specific value for the absolute third frequency.

There is an exact limitation on using just the comparisons through
height three. For each \(q\) add the restriction of one arbitrary
alternating form \(\beta_q\) on \(S\) to **every** elliptic third
form in the array. This keeps all first and second forms, all
third differences on common inputs and all tests (9)–(11).
In particular even exact second spin data and all the relative
third signs allow the following formal modification. In successive
blocks ending at indices \(N_t\) with \(N_{t-1}/N_t\to0\), designate
each cell infinitely often. Extend that cell's third form to \(S\)
and use it as \(\beta_q\). The cell then has zero third form and
no \(A\) throughout its block, and every cell has lower \(A\)
frequency zero. This concerns the information in the stated
identities. It does not construct modified arithmetic pairings.

## Uniform words if the common product may be selected

There is a different way to use the comparison fields. One can
decide from first-pairing data alone that **every** word is available
at a prime, though identifying a witnessing product can require
higher pairings.

**Theorem 5 (All words at each prime of a Frobenius set).**
For the alphabets of Theorem 1 and \(H\ge2\), fix \(\epsilon>0\).
There are fixed coordinate supports \(I_i\), one finite list of
common products \(P\) as in Theorem 1, and a Frobenius subset
\(\mathcal Q'\) of relative density \(>1-\epsilon\) in the prepared
row such that at **every** \(q\in\mathcal Q'\) the law of the whole
history tuple for a uniform choice of product has total variation
distance \(<\epsilon\) from \(\mu\). One may require every history
tuple to be present at every such prime.

Consequently any nonempty code admits exactly uniform limiting
frequencies on a set of positive natural prime density if the
common \(P\) can be selected from the list for each prime.
For example, cycle through the desired words in order on
\(\mathcal Q'\) and use the first witnessing product for each.
All outputs still satisfy (1). When \(H=1\) the only alphabet
letter is obtained on the nondegenerate first-form test with
one fixed product.

**Proof.** Use the array for (5), now with a different choice
of ordinary alternatives than in Theorem 3. Choose \(L\) divisible
by the number of possible first tuples. At the last ordinary
step distribute its \(L\) alternatives equally over the first
tuples for one fixed preceding path. This is possible by the
\(d=0\) commutator argument of Lemma 4 of the one-prime theorem,
with the second vertex at this step in \(\mathcal P_1\).
The congruences, splitting and localization tests on the entire
list are preserved. For two alternatives the difference of their
elliptic first tuples is identical for every preceding path and
after every final edge. Indeed the exchange character splits at
all those other vertices, and the same old cocycles and primitives
on the initial spaces give the difference as in Theorem 3.
Thus the first tuple is exactly uniform over paths for every \(q\).

For fixed \(L\) label the row by all first forms on the entire
finite comparison list after the final twist. The labels are
Frobenian. Give each occurring label its relative Chebotarev
mass, ignoring finitely many ramified primes. From each label
choose **any one** prime having it, together with the whole array
of actual histories at that prime. Denote expectation on these
representatives by \(\mathbb E_\ell\). The choice may maximize a
discrepancy separately for each label since the arrays are finite.

For a signed history test \(f\) as in
[Lemma 4, (10)](HECKE_SHA_PROGRAMMING.md#the-cancellation-needed),
with nonzero projected wedge sum and \(j-1\) ordinary steps left,
we claim
\[
 \mathbb E_\ell\left|\mathbb E_{\mathbf u} f(\mathbf u,q_\ell)\right|
                  \le d_j(L)\qquad(j\ge2),\quad d_j(L)\to0 .      \tag{13}
\]
The absolute value is **inside** the label average. At step one
use only the signed estimate \(\mathbb E_\ell f=0\), which is exact
because the entire test is part of the label. For the induction
write the remaining choices as \(u,\mathbf v\), move the
\(\mathbf v\) average outside the absolute value by the triangle
inequality, and apply Cauchy–Schwarz in \((\ell,\mathbf v)\).
The square is bounded by
\[
 L^{-1}+L^{-2}\sum_{u\ne u'}
 \left|\mathbb E_{\ell,\mathbf v}
                 f(u,\mathbf v,q_\ell)f(u',\mathbf v,q_\ell)\right|.
\]
For each pair the pointwise orthogonal comparison and the
zero extension on failed lift tests give exactly the Fourier
expansion used after (12) in Lemma 4. Every term has nonzero
new projected sum by the translation on the new full sets.
The coefficients depend on the pair and the formal earlier
history, whose indicator is kept inside the test. The expansion
has bounded size independent of \(L\). For \(j=2\) take the signed
step-one expectation. Otherwise (13) bounds each signed average
by the triangle inequality. Hence \(d_2\le L^{-1/2}\) and
\(d_j^2\le L^{-1}+O(d_{j-1})\) for \(j>2\), using the enlarged
list bounds as in Lemma 4. No weight depending jointly on the
last prime and the averaged choice has been inserted.

Fix any earlier ordinary choices and apply (13) on the last
\(j-1\) ordinary steps. Average the bounds over those earlier
choices. As in the proof of (5), exterior-square injectivity
persists on the radicals. Fourier inversion therefore bounds
the label mean of the absolute error of every child mass from
its parent mass divided by the number of children. Summing
through the finite tree from the exactly uniform first tuple
gives
\[
 \mathbb E_\ell\max_{q\text{ of label }\ell}
     \left\|\operatorname{Law}_{\mathbf u}
              (\text{histories at }q)-\mu\right\|_{\rm TV}=o_{L\to\infty}(1).
\]
Here the representatives were chosen to attain the maxima.
Take a threshold smaller than \(\epsilon\) and the least model
atom. Markov's inequality discards labels of total mass less
than \(\epsilon\) for sufficiently large \(L\). The remaining
finite union gives \(\mathcal Q'\). This is an existence
argument for the union, with no bound on finding the maximizing
representatives. The quantifiers still allow the witnessing
product to depend on \(q\). The fixed-product question (8)
remains open.

## Reading the absolute third sign

Keep **one** support and change the moving prime from \(w\) to \(q\).
This detects a shift depending on the prime, invisible in (10).
It costs a lift of a scalar cochain from two to four. The extra digit
of that cochain at the two ramified primes is the missing observable.
At height three it can be obtained by quadratic norm equations over
one fixed field. The field in which one evaluates Frobenius still
depends on \(q\).

Use either of the following families.

* Fix one output of Theorem 1. The moving primes are transpositions
  on the prepared row.
* Take an edgeless pool as in the
  [signed three-cycle theorem](../combinatorics/THETA_THREE_CYCLES.md#signed-three-cycle-twists).
  For each output fix \(2d\) vertices \(I\) and use
  \(D(q)=-q\prod_{p\in I}p\) on the entire negative three-cycle
  family \(\mathcal Q_-\). Its density is \(1/6\). The marked space
  is again fixed, now without auxiliary edges. For these supports
  replace the last valuation in (1) by \(d+T\) by
  [the signed coefficient identity (3)](../combinatorics/THETA_THREE_CYCLES.md#reading-one-form-on-many-supports).

For comparing two primes use the same local square classes of
\(-q,-w\) at \(\Sigma\), consisting of two, infinity, 431 and
the fixed primes. This is a finite partition by progressions.
Write \(C_j^r,F_j^r\) for the form and its domain at \(r\).
All residual classes are locally zero at the moving prime.
In the first family this follows from isolation of the last edge.
In the second it follows from the three-cycle action.

**Theorem 6 (Two local evaluations at every height).**
Let \(q\ne w\) belong to the same part and take
\(x,y\in F_h^w\cap F_h^q\), \(h\ge1\). Put \(N=2^h,\ m=N/2\),
\(A_0=E_{D(w)},\ V=E[2]\), \(\chi=\chi_{q/w}\) with values lifted to \(0,1\),
and \(\varepsilon=1-2\chi\). Use the reference action on \(A_0[N]\) and write
scalar values in \(\mu_N\) additively. Subscripts indicating reduction of
the level are suppressed. Use the Weil pairing in vector cups.
Choose the following data.

1. Take \(N\)-Selmer cocycles \(X,Y\) on \(A_0\) lifting \(x,y\),
   both identically zero at \(w\), and an \(N\)-Selmer cocycle
   \(X'\) on the \(q\)-twist with the same residual cocycle as \(X\).
   Write \(X'(g)=\varepsilon(g)gP-P\) at \(q\).
   Put
   \[
        u=(\varepsilon X'-X)/2,\qquad
        Df=df-2f\smile\chi\quad\text{for one-cochains }f.
   \]
   The first product is pointwise. Division by two of an even
   coordinate at level \(N\) gives a coordinate at level \(m\).
2. Choose a level-\(N\) primitive \(\Gamma\) and a level-\(m\)
   scalar cochain \(z\) satisfying
   \[
    d\Gamma=Y\smile X,\qquad
    Du=X\smile\chi,\qquad
    Dz=-Y\smile u-\Gamma\smile\chi .                             \tag{14}
   \]
   Take \(\Gamma\) unramified outside \(\Sigma\), and \(z\)
   unramified outside \(\Sigma\) as well, including at \(q,w\).
   Unramified here means inflated from the residue group.
   The choices are joint. The construction below adjusts one
   binary digit at a time.

Set \(\lambda_w=\Gamma,\ \lambda_q=\Gamma+Y\smile P\) locally.
Then each numerator below is divisible by \(m\), and
\[
 \boxed{\quad C_h^q(x,y)=C_h^w(x,y)+
     \sum_{\ell=q,w}
       \frac{\lambda_\ell(\operatorname{Fr}_\ell)-
                    2z(\operatorname{Fr}_\ell)}{m}\pmod 2 .\quad} \tag{15}
\]
Here and below use arithmetic Frobenius. The scalar term involving
\(P\) uses the cup with a **zero**-cochain, hence \(gP\) on the
right of the pairing. In particular with \(h=3\) the denominator
is four and \(z\) takes values in \(\mu_4\). One initial bit per
nonempty part for the specified inputs suffices. No survival
assumption is needed on the complement of the two inputs.

### The differential and the local terms

**Proof.** At a ramified twist of an odd good prime the local group
modulo \(N\) is generated by its rational two-torsion. Indeed the
open pro-odd subgroup is uniquely two-divisible and inertia acting
by \(-1\) excludes a rational point of order four. A Kummer class
reducing to zero is therefore a coboundary. This gives the two
normalizations at \(w\), and \(P\) after matching the residual
cocycle of \(X'\) by a global coboundary. A primitive for the first
equation of (14) exists by Kummer isotropy and the Brauer injection.
At an extra odd place, including \(w\), its inertia is a homomorphism
since the cup is unramified. Subtract the appropriate multiple of
the \(N\)-th root Kummer cocycle of that prime. This kills the tame
inertia and makes the primitive unramified there. These are the
same corrections as for the
[four-torsion primitive](HECKE_FOUR_SPIN.md#3-evaluating-the-pairing).

Use normalized inhomogeneous cochains. With \(A_0[N]\) and
\(\mu_N\) written in coordinates, reduction from level \(2N\)
to \(N\) means doubling on points and squaring on roots.
Inclusion in the opposite direction multiplies coordinates by
two. The right action in (14) comes from
\((\varepsilon X')(gs)=\varepsilon(s)(\varepsilon X')(g)
+g(\varepsilon X')(s)\). Subtract \(X\) and divide by two to
get the middle equation. At \(q\) put \(n=u-P\chi\), so that
\[
       2n=dP-X,\qquad
       dz+Y\smile n+(\lambda_q-2z)\smile\chi=0\pmod m .          \tag{16}
\]
The cochain \(n\) is unramified. At \(w\) the second equation
holds with \(n=0,\lambda_w=\Gamma\) since \(Y=0\).
For unramified \(z\), evaluate on \((g,\tau)\) with
\(\chi(\tau)=1\) on inertia. This forces
\(\lambda_\ell=2z\bmod m\). In particular \(dz=-Y\smile n\)
there. Also \(d\lambda_\ell=-2Y\smile n\) at level \(N\),
so \((\lambda_\ell-2z)/m\) is an unramified binary character.

We first prove (15) whenever the data exist. Lift \(u,z\)
arbitrarily to cochains \(U,Z\) at level \(N\), and put
\[
  b_*=(DU-X\smile\chi)/m,\qquad
  e_*=(DZ+Y\smile U+\Gamma\smile\chi)/m .                       \tag{17}
\]
Here \(b_*\) is \(V\)-valued and \(e_*\) is binary. If \(f\) lifts
\(X\) to level \(2N\), use \(f'=\varepsilon(f+2U)\) there for
\(X'\), writing \(2U\) for inclusion in level \(2N\).
With \(d'\) the twisted differential, expansion gives
\[
 d'f'(g,s)=\varepsilon(gs)
     \left(df(g,s)+2(DU-X\smile\chi)(g,s)\right).
\]
Thus the two binary lift defects differ by \(b_*\).
Moreover \(de_*=y\smile b_*\). Indeed \(d\chi=2\chi\smile\chi\),
\(d(DZ)=-2DZ\smile\chi\), and the differential of the other
two terms in the numerator of \(e_*\) is
\[
 -Y\smile(DU-X\smile\chi)
       -2(Y\smile U+\Gamma\smile\chi)\smile\chi .
\]
This proves the primitive identity after division, including the
twist term on \(Z\).

Apply [Morgan–Smith, Definition 3.2, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=11)
to \(0\to V\to E[2N]\to E[N]\to0\) on each twist, with
Kummer conditions and other input \(y\). Use the
[cup interchange in the central evaluation](HECKE_PRIME_SPIN.md#a-four-coordinate-lift)
to put \(y\) on the left. Explicitly for a binary vector two-cocycle
\(b\), the differential of \(e(b(g,s),y(gs))\) is the sum of the
two cup orders. For \(b=dl\) locally this cochain differs from
\(l\smile y+y\smile l\) by \(d(e(l(g),y(g)))\).
Thus (17) supplies the primitive for the **sum** of the two
pairings. Taking local Kummer lifts \(f_v,f'_v\) of \(X,X'\)
as cocycles replaces \(U\) in \(e_*\) by
\(U_v=(\varepsilon f'_v-f_v)/2\). Indeed the sum of the two
local discrepancies is \((U-U_v)/m\) in binary coordinates.
We can use any local lift of \(z\) for \(Z\), since a change
adds a binary coboundary after division.

At the split places in \(\Sigma\), \(U_v\) is Kummer by
compatibility with inclusion of torsion. The numerator becomes
\(dZ+Y\smile U_v\), zero in local \(H^2(\mu_N)\) by isotropy.
Its quotient gives zero by injectivity of
\(H^2(\mu_2)\to H^2(\mu_N)\) into the same Brauer group.
At good places away from \(q,w,\Sigma\) take unramified lifts.

At \(q\) lift \(P\) to \(\widetilde P\) at level \(2N\), take
its twisted coboundary and take \(f_q\) unramified. Then
\(U_q=n_*+\widetilde P\chi\) with
\(2n_*=d\widetilde P-f_q\), and \(n_*\) unramified. At \(w\)
we again use \(Y=0\). Taking \(Z\) unramified, the local numerator
in both cases is
\[
       dZ+Y\smile n_*+(\lambda_\ell-2Z)\smile\chi ,
\]
where the middle term is zero at \(w\). The first two terms
together are divisible by \(m\) by (16) and give an unramified
binary two-cocycle after division. Their invariant vanishes.
The last term gives precisely the Frobenius bit in (15) since
the second character is ramified. This proves the formula.

### Constructing the scalar lift

Reduce the chosen \(X,Y,X',P,\Gamma\) to each lower level.
For \(j=1\) the level-one scalar is vacuous. Suppose we have
\(z\) modulo \(t=2^{j-1}\) and want to reach \(2t\), with \(j<h\).
At height \(j\) both pairings vanish by survival through \(h\).
By the formula just proved the two local bits agree. If both are
one, reverse both as follows.

* At \(j=1\) add the \(N\)-th root Kummer cocycle of \(-1\)
  to \(\Gamma\).
* At \(j>1\) add \((t/2)\chi_{-1}\) to \(z\bmod t\).

These changes preserve the equations already imposed. Both primes
are \(3\bmod4\), so the changes make
\(\lambda_\ell-2z=0\bmod 2t\) at both places, as unramified
cochains. This simultaneous correction is where the signs of the
prime discriminants enter.

Lift \(z\) arbitrarily to \(Z\) modulo \(2t\), taking an
unramified lift wherever \(z\) is unramified. Now the obstruction
\[
           (DZ+Y\smile u+\Gamma\smile\chi)/t\bmod2
\]
is a binary two-cocycle by the differential calculation with
\(U=u\bmod 2t\). At the split places \(u\) is Kummer by the
same inclusion argument, so the binary class vanishes there by
isotropy and the injection into \(H^2(\mu_{2t})\). At \(q,w\) the potentially ramified
term just vanished. Everywhere else the cocycle is unramified.
Hence it is globally exact by Brauer injectivity. Correct \(Z\)
by \(t\) times a binary primitive, killing its extra odd inertia
by quadratic characters of the corresponding rational primes.
This includes \(q,w\), since the obstruction there is inflated
from the residue group. This proves existence by induction.
The terminal sum is independent of every allowed choice by (15).
\(\square\)

### Three norm equations for the third bit

There is a description of (15) using only fixed reference data,
ordinary Kummer extensions and three norm equations per residual
choice. In particular there is no need to supply a moving
eight-Selmer cocycle as an oracle. We spell out the descent checks
because just picking three norm solutions independently would not
give the sign.

Set \(h=3\). On the reference side fix \(X,Y\), and include both
possible choices of \(\Gamma\) above. Take a fixed finite Galois
field \(K\) carrying the level-eight actions, cocycles and primitives,
including \(\mu_8\). It may be chosen unramified outside
\(\Sigma,w\). Keep \(w\) fixed for all \(q\) on this part with the
given surviving inputs. To compute the bit, seek a pair \(u,z\)
modulo four satisfying (14), unramified off \(\Sigma,q,w\), with
\(z\) unramified also at \(q,w\). At \(\Sigma\) impose just
the four-Kummer condition on \(u\). Form
\[
                         X'=\varepsilon(X+2u).
\]
Require \(X'\) to be unramified at \(w\) and a coboundary
at \(q\), retaining \(P\). Then \(X'\) is an eight-Selmer
cocycle. Indeed (14) gives the cocycle equation. At \(\Sigma\)
use splitting and inclusion, and at the remaining good places
use unramifiedness. Conversely the proof of Theorem 6 supplies
such a choice.

On \(G_K\) the three coordinates \(f_i\) of \((u,z)\) in fixed
bases satisfy
\[
           f_i(gs)=\varepsilon(s) f_i(g)+f_i(s)\pmod4 .           \tag{18}
\]
Write \(f_i\bmod2=\chi_{a_i}\), \(a_i\in K^\times/K^{\times2}\).
Only classes of even valuation off the primes over
\(\Sigma,q,w\) occur. This is a finite list of bounded size
independent of \(q\). In fact the kernel of all valuation parities
maps into the two-torsion of the ideal class group by halving
the divisor, with kernel the units modulo squares. At most
\([K:\mathbb Q]\) new parities are allowed at \(q\).

Let \(d=q/w\), so \(L=K(\sqrt d)\) is quadratic by ramification
at \(q\). For each coordinate solve
\[
                N_{L/K}\alpha_i=a_i .                            \tag{19}
\]
To see necessity, let \(k_i\) be the Kummer cocycle of a fourth
root of \(a_i\) in \(\mathbb Z/4\) using a primitive fourth root of unity in \(K\).
Then \(d((f_i-k_i)/2)=\chi_{a_i}\smile\chi\) in binary cochains.
Thus the quaternion algebra \((a_i,d)\) splits. Here we use
the elementary cup interpretation of the norm criterion.
The coboundary of
\((\sqrt{a_i})^{\chi(g)}\) in multiplicative notation is the
cup sign times \(a_i^{\chi(g)\chi(s)}\). The latter factor set
on the quadratic quotient splits exactly for a norm. To check
necessity on the absolute group, trivialize the
splitting cochain on \(G_L\) by Hilbert 90. Its value on the
other coset then lies in \(L^\times\) and has norm \(a_i\).

Conversely define \(t_i(g)\) by
\[
 g\sqrt{\alpha_i}=(-1)^{t_i(g)}
       (\sqrt{\alpha_i})^{\varepsilon(g)}
       (\sqrt{a_i})^{\chi(g)} .
\]
Composition gives \(dt_i=\chi_{a_i}\smile\chi\). All solutions of
(18) with that reduction are exactly
\[
       f_i=k_i+2t_i+2\chi_{\beta_i},\qquad
                  \beta_i\in K^\times/K^{\times2}.               \tag{20}
\]
The correction classes again range over a bounded list. Outside the
allowed places their inertia must cancel the inertia of the first
two terms, prescribing all those valuation parities. The list is
empty or a coset of the earlier finite group. This handles extra
primes of a norm solution without an assumption about its support.

For clarity, the following finite procedure enforces descent.
On \(\mathbb Z/4\oplus A_0[4]\oplus\mu_4\) use
\[
 g(a,v,c)=(a,gv-aX(g),\,gc+e_4(Y(g),gv)+a\Gamma(g)).
\]
The first equation of (14) gives the group law. For
\(T=(\chi,u,z)\), (14) is equivalent to
\(T(gs)=\varepsilon(s)T(g)+gT(s)\).
The simultaneous kernel of \(\chi,f_1,f_2,f_3\) on \(G_K\)
is normal there by (18), of index at most \(2\cdot4^3=128\).
It must be normal over \(\mathbb Q\) too for a global solution,
since \(G_K\) acts trivially on the displayed module. Discard
failures. On the resulting finite quotient try the values on
one representative of each coset of \(G_K\), extend by the
displayed rule and check it on all products, fixing the first
coordinate to \(\chi\). Check the stated local conditions on the
decomposition and inertia groups, using the fixed Kummer images
at \(\Sigma\). Every global solution occurs, and any passing
choice gives (15). Thus the moving extension over \(K\) needed
for a passing test has degree at most 128. This bound concerns
one test, with no bound of 128 on the degree of \(K\).

At unramified places (20) reads the action on fourth and square
roots by residue field powering, and (15) takes the indicated
unramified local values even above the two ramified primes.
This describes the extra arithmetic beyond (11). The norm
solutions vary with the prime. A fixed-field Chebotarev argument
on the reference data does not estimate their contributions.

### Exact degree and independent local choices

The varying field has additional structure. For independent
\(x,y\) the bound 128 above is **attained for every passing test**.
More generally fix \(h\ge2,\ m=2^{h-1}\), and compare \(q,w\)
simultaneously in any list of outputs in the same family. Use
\(l\) independent left inputs in \(H^1(\mathbb Q,V)\) and
\(b\) evaluations with linearly independent wedges there.
A left input may be used several times on one output, with
identical \(X,X',u\). Use one \(z\) per evaluation. For example
on a surviving space of dimension \(k\ge2\) take the entries
\(i<j\) in a basis. Then \(l=k-1,\ b=\binom k2\).
Disjoint supports allow concatenation. Let \(K\) carry all the
fixed data at level \(2^h\) as above, including the two possible
primitives for each evaluation. The field \(L_q\) over \(K\) cut
out by the common kernel of \(\chi\), the \(u\)'s and the \(z\)'s
satisfies
\[
  \operatorname{Gal}(L_q/K)\simeq
      (\mathbb Z/m)^{2l+b}\rtimes\{\pm1\},                         \tag{20a}
\]
with inversion action. For fixed reference data these fields
are jointly linearly disjoint over \(K\) for distinct \(q\).

Indeed the module after (20) works modulo \(m\) with one first
coordinate, one middle block per left input and one last coordinate
per wedge. The group law follows coordinatewise. On \(G_K\) the
rule for \(T\) is the right version of the indicated semidirect
product law, converted to the usual left one by multiplying the
vector by \(\varepsilon\). Its kernel is normal over \(\mathbb Q\).
Take a tame inertia generator \(\tau\) at \(q\). Since \(K\) is
unramified there, \(\tau\in G_K\) and its first coordinate is one.
For any absolute Galois element \(s\),
\[
         T(s\tau s^{-1})=\varepsilon(s)(sT(\tau)-2T(s)).
\]
Modulo two the conjugates therefore give the orbit of \(T(\tau)\)
under the fixed binary module. This is the entire affine slice
with first coordinate one. On elements fixing \(V\), the middle
translations are arbitrary by
[joint evaluation](HECKE_SHA_PROGRAMMING.md#relations-and-uniformity).
Commutators fix these coordinates and translate the last ones
by the evaluations of simple dual wedges on the \(b\) given
wedges. They span all \(b\) bits by independence. This proves
the orbit assertion even with repeated left inputs.

Products of two such conjugates give translations spanning
\(\mathbb F_2^{2l+b}\) on reduction. Any lifts of a basis give
an invertible matrix over \(\mathbb Z/m\), proving (20a).
In particular the inertia groups over \(q\) generate the whole
relative group. For any other moving prime the resulting field is unramified
over \(q\) since all cochains are unramified away from the
fixed places and their own moving prime. The intersection with
their compositum is therefore trivial over \(K\). Induction
gives the joint assertion.

This also exhibits a precise local freedom. In the quotient over
\(\mathbb Q\), fix the inertia image at \(q\) and the image of
a Frobenius lift in the quotient forgetting the last digits
of all \(z\)'s. The \(2^b\) possible lifts are obtained by
multiplication by the last-coordinate vectors with entries in
\(\{0,m/2\}\) in (20a). They are central by the module action.
They preserve the tame relation, \(\chi,X'\), the local
coboundary choices \(P\) and the unramified condition on \(z\).
They change the \(q\)-terms of (15) by all binary vectors, once
each. This is a count of **labelled local lifts**. For an actual
prime only its own Frobenius is available. Disjointness permits
Chebotarev tests at a fresh prime in any finite collection of
these fields. It gives no such distribution at the prime defining
each field.

## Fixed supports on the signed three-cycle family

**Theorem 7 (Second forms and the remaining prime test).**
Use the second family of Theorem 6 with the coordinate sets of
Theorem 1 on an edgeless pool, so distinct coordinates share at
most one vertex. The first forms are independent uniform forms
on \(\mathcal Q_-\), also in each compatible fixed progression.
Under (C), given these first forms, the second forms are jointly
uniform on their respective radicals in natural density. The latter
conclusion persists on any fixed positive-density Frobenius
refinement of the first stratum. Thus already with just four
fixed primes the relative natural density of \(B\) under (C)
is \(7/1024\).

**Proof.** The signed first theorem gives the first assertion by
privacy of every pair of vertices. For the second, take a nontrivial
Fourier character of the tuple of second forms and write it as
a sum on simple wedges \(x\wedge y\), using a separate copy for
each evaluation. Its total wedge in the old space is nonzero.
Partition by the square classes at \(\Sigma\), using the union
of the fixed supports. We apply (15) at \(h=2\).

First make a finite Galois field \(M\) containing all residual
actions, first tests, refinements, \(i=\sqrt{-1}\), all binary
representatives of the inputs up to coboundary, and primitives
\(d\gamma=y\smile x\) for these choices. The primitives exist
by Kummer isotropy on the old twists. Remove extra odd inertia as
above. For each Frobenius representative \(g\) normalize the inputs
to vanish at \(g\) by invertibility of \(g-1\) on \(V\). Add
\(\chi_{-1}\) as necessary to make every \(\gamma(g)=0\).
These choices vanish on the preimage of \(\langle g\rangle\).

In \(J=M^{\langle g\rangle}\) take marked degree-one primes with
symbol \(g\) in \(M/J\), partitioned by narrow ray class as for
(11). Choose a reference \(\mathfrak w\) in each occurring class
**after** this partition. Four-Selmer lifts \(X,Y\) at \(w\) exist
by the first tests and can be made zero there with the prescribed
reductions. Indeed a local primitive of either lift reduces to an
invariant, hence to zero. Arrange \(\Gamma\bmod2=\gamma\) by
adding a fourth-root Kummer cocycle. The binary discrepancy is
unramified off \(\Sigma\) and thus has such a lift supported there.

For \((\alpha)=\mathfrak q/\mathfrak w\) with the ray and sign
conditions use the permutation Kummer construction of (11),
mapping the basis element at \(a\langle g\rangle\) to
\((1,x(a),\gamma(a))\) in the binary reduction of the module
above. This gives \((\chi,u,z)\) in (14) since
\(N_{J/\mathbb Q}\alpha=q/w\). At the two marked primes the
only odd valuation is at the identity embedding, so \(u,z\)
are unramified there in the normalized local frame. At \(\Sigma\)
the permutation cocycle is a coboundary, so \(u\) is locally
Kummer modulo a multiple of \(x\), itself Kummer. Consequently
\(X'=\varepsilon(X+2u)\) is four-Selmer, using local vanishing
at \(q,w\) by the filtration with factors \(V\).
At \(q\), \(P\bmod2=0\) by the same absence of invariants,
and \(Y\bmod2=0\) there. Thus \(Y\smile P=0\bmod4\).

Formula (15) now gives (11) with row \(\sum\gamma(a)\), up to
the initial bit, a fixed character and a residue test at \(w\).
Indeed \(\Gamma/2\) is a character over \(J\) since the two
four-lifts there take values in the isotropic two-torsion.
At either marking \(z\) multiplies the square-root signs on
the indicated embeddings. The identity embedding is excluded.
A change of generator leaves the corrected evaluation unchanged
by (15). On elements fixing \(V\) the inverse sum of the row is
\(\sum e(y(a),x(a))\). Joint evaluation on the old space makes
this one somewhere, since two linear functionals detect the
nonzero total wedge. The [directed estimate under (C)](HECKE_PRIME_SPIN.md#the-relation-on-embeddings)
applies with the fixed residue, sign and class weights just as
for (11). Undo the constant marking multiplicities and sum over
the finite partition. Fourier inversion proves the claim.
\(\square\)

### A test without an initial bit

For two primes \(q,r\) on the same support in a single local
part, denote the sum of the two quotients in (15) by
\(D_h(q,r;x,y)\), taking \(w=r\). Set the diagonal to zero.
Equivalently add the evaluations with any common fixed reference
on which the inputs survive. This lets one use a fixed \(K\)
in (19)–(20) on each part. In a finite nonempty sample of survivors
put \(p=\Pr(C_h^q(x,y)=1)\). Sampling twice with replacement gives
\[
             \Pr(D_h=1)=2p(1-p),\qquad
             \mathbb E(-1)^{D_h}=(1-2p)^2 .                       \tag{21}
\]
The two primes vary on the **same support**. This removes the
unknown reference bit while retaining sensitivity to the
prime-dependent change after (12).

Here is a sufficient interval test with explicit losses.
Fix a compatible progression giving one local part and take all
frequencies relative to its row. Use \(d=2,T=4\), fix **one**
rank-two first matrix and a basis \(x,y\) of its radical.
Require the following bounds in the liminf sense of (8), with
positive constants independent of \(s\).

* On the zero first matrix the mean number of planes with nonzero
  second bit is at least \(16+\delta\).
* The specified rank-two matrix with zero second bit has frequency
  at least \(\alpha\) in the row. Among pairs of these primes in
  the interval the proportion giving one in the sum in (15) for \(h=3\)
  is at least \(\eta\).

Then the same support supplies \(B\) with interval lower bound
\(\delta/256\) and \(A\) with bound \(\alpha\eta/2\).
Use the plane count after (11), the \(1/64\) first mass, and
\(2p(1-p)\le2p\) in (21). Criterion (8) gives a uniform selection
of positive natural density. Under (C) one can take
\(\delta=3/2,\ \alpha=1/128\) by Theorem 7. Only the positive
disagreement bound on the norm evaluations is then needed in this
test. The bound asks for no particular bias or limiting value.

### A sufficient estimate for exact word laws

On the same signed family the following stronger estimate would
suffice for all fixed alphabets of Theorem 1. In one compatible
progression fixing the old local data, take any prescribed history
of forms through height \(j-1\), \(2\le j\le H\), having positive
lower relative density. For each nonzero tuple of bivectors on
the surviving spaces, sum the two local quotients of (15) at height
\(j\) over a simple-wedge decomposition of the tuple. Write
\(D_j^*(q,r)\) for this bit. The required estimate is
\[
              \sum_{q,r\in R_N}(-1)^{D_j^*(q,r)}=o(|R_N|^2),       \tag{22}
\]
where \(R_N\) consists of the primes with this history among the
first \(N\) row primes. All supports stay fixed. By (21) the sum
is exactly the square of the corresponding Fourier sum. Thus (22)
at each step gives the independent uniform transition by Fourier
inversion, and every child has positive density. Induction from
the signed first theorem gives the precise masses (2) in natural
density. Thinning by (8) gives exact uniform words for any code
at any common relative mass up to the least word mass.

At order 256 one can reduce the number of tests. Return to
\(m\) for the word length. For each binary
word prescribe in each \(A\)-position the specified rank-two
first matrix and zero second bit. In each \(B\)-position prescribe
zero first matrix and allow a fixed list of **16** of the 28
nonsingular second matrices. Under (C) these tests have joint
relative mass \(64^{-m}2^{-\#A}4^{-\#B}\) for word length \(m\).
Use (22) at height three only on this union of histories, for
each nonempty subset of the \(A\)-positions. Uniformity of those
third bits gives a factor \(2^{-\#A}\) for all ones, so every
successful word has relative mass **\(256^{-m}\)**. These events
are disjoint by the first matrices. Every code is then exactly
uniform on their union, with rank zero, two-Selmer dimension four,
order 256 and \(b(D)=8\) in each position. This last assertion is
conditional on the stated estimates. Even the one-coordinate
positive disagreement bound is open here. Formula (21) explains
why simply averaging the two-prime expression cannot by itself
prove cancellation.

### Two groups on one explicit support

Take \(I=(13,181,241,653)\) and \(D(q)=-q\prod_{p\in I}p\).
Use the [zero-offset certificate](../combinatorics/THETA_THREE_CYCLES.md#an-explicit-four-prime-pool)
for the first form. The columns list the raw pair coefficients
in lexicographic order, the full coefficient and the dimension
of the first radical.

| \(q\) | 12 | 13 | 14 | 23 | 24 | 34 | 1234 | \(\dim F_2\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 | 4 | 24 | 20 | 28 | −8 | 4 | −128 | 2 |
| 463 | 0 | 0 | 0 | 8 | 96 | −48 | −704 | 4 |
| 887 | 44 | −16 | 4 | 0 | −12 | −8 | −320 | 2 |

The pair entries divided by four give the first matrix modulo
two. The length is twice the valuation of the full entry minus
four. Thus \(q=463,887\) both give length eight, with types
\(B,A\) respectively, rank zero and \(b(D)=8\). At 23 length
ten and first radical dimension two force \(G_1\oplus G_4\),
so the third bit is zero. At 887 it is one. The rows need
not have matching local classes or radical planes. These are
individual witnesses obtained by the coefficient comparison.
They do not evaluate the norm equations or prove an interval
bound.


## Finite checks

Run the [exact model check](hecke-slice-profiles/replay/check_sha_shape_codes.py)
from the repository root with Python 3.12 and no third-party packages.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_sha_shape_codes.py
~~~

It enumerates the alternating matrices through dimension six, compares
all terminating paths through height seven there with (2), and checks
the order-256 first tests and equal-mass examples. The proof of (4)
uses the bin estimate and the deterministic cap. The internal run with
Python 3.12.3 matched 119 terminating dimension paths and both success
masses among the 256 first tests. It checked (3) for sizes 1 through 16.
For Theorems 3 and 4 the same run counted the 35 plane tests,
checked 2,016 polar pairs at all 64 origins and split the 1,001
four-cell choices into 21 rectangles and 980 independent cases.
It checked both origins and all odd third-bit assignments on the
active rectangle for each of the three passing patterns among the
64 offset and parity choices. These finite checks neither compute
a prime preparation nor establish a density.

For (14)–(20) and the [single-support examples](#two-groups-on-one-explicit-support)
run the [cochain and lattice checks](hecke-slice-profiles/replay/check_sha_absolute.py).

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_sha_absolute.py
sage -python research/arithmetic/hecke-slice-profiles/replay/check_sha_absolute.py --examples
~~~

The internal Python 3.12.3 run tested 10,240 tetrahedra with
vertex potentials and independent lift choices (seed 431, heights
one through five). It checked 18,720 local expressions including
680 reversals on dropping the correction, and 256 products and
4,096 associativity tests for the root signs in (20). It
also generated the full binary orbits of sizes 8, 128 and 4,096
for basis sizes two through four, and checked all 512 lifts of a
three-vector translation basis modulo four. The second
run with Sage 10.9 and g++ 13.3.0 repeated these checks and used
the [direct lattice counts](../combinatorics/replay/check_code_theta.py)
at the 21 indices in the table. The largest was 328,454,919,403. The separate
[67-index offset check](../combinatorics/replay/check_theta_three_cycles.py)
was replayed with the same tools.
These finite tests do not check global descent, compute a moving
norm solution or supply a prime estimate.
