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
These finite checks neither compute a prime preparation nor establish
a density.
