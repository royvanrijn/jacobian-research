# Who wins a game from the canonical model?

Work in ZFC with a proper class of supercompact cardinals. Write \(V\)
for this universe and \(N\) for the Berkeley group's canonical inner
model. These are **conditional deductions** from the canonical model
inputs specified below. They do not independently verify the recent
stationary tower arguments.

## Theorem 1. External determinacy and the winner in the club measure

For any nonempty \(X\in N\) and \(A\in N\) with \(A\subseteq X^\omega\),
let I and II alternate playing one element of \(X\), starting with I,
who wins exactly on \(A\).

1. In \(V\) one player has an ordinary winning strategy.
2. In \(N\) let \(U_X\) be the trace of the ambient club filter on
   the countable subsets of \(X\). Let \(W_i(A)\) consist of the nonempty
   countable \(z\subseteq X\) on which player \(i\) wins with payoff
   \(A\cap z^\omega\). Then
   \[
   i\text{ wins in }V \quad\Longleftrightarrow\quad W_i(A)\in U_X.
   \]
3. In \(V\), \(A\) is universally Baire on the discrete alphabet \(X\)
   in the sense of absolutely complementing trees. The same ground
   strategy wins for this interpretation after any set forcing.

For example, the conclusion allows moves in \(\mathcal P(\mathbb R)^N\).
The measure gives \(N\) a way to identify the winner even when the strategy
used by \(V\) is unavailable in \(N\). The further question is whether
that player has a nondeterministic winning strategy in \(N\).

**Internal transfer.** Theorems 6 and 8 reduce this question to two
requirements. The first is selection of ordinary winning strategy
codes on countable restrictions, allowed to depend on enumerations.
The second is internal realization of club sets. Full elementarity
of the generic ultrapower is unnecessary for this implication.
Proposition 8.1 rules out direct descent of the well-ordered collapse
table in general. Propositions 9 and 10 give selection results on
\(\mathcal P(\mathbb R)^N\). On \(\theta=\Theta^N\), Proposition
11 supplies both codes for joint supremum and order type payoffs.
Theorem 13 proves the order type projection of club equality.
Corollary 14 settles the joint projection for singular \(\theta\)
and reduces it to the supremum projection under a completeness
hypothesis. For arbitrary ordinal games Theorem 15 gives an
equivalent game of enumerating local witnesses on the same alphabet.
The regular case and general requirements remain open.

The distinction already matters in a two-move example. Let I name a
nonempty set of reals and II name an element, ignoring later moves and
using disjoint tags with the first illegal move losing. Choice gives
II an ordinary strategy in \(V\). In \(N\) such a strategy would select
from every nonempty subset of the reals, hence well-order the reals
by successive removal. That contradicts AD, since along such a
well-order one can diagonalize against all integer-game strategies,
reserving a fresh losing play for each. Each strategy admits as many
plays as there are reals, so using the initial ordinal of that size
ensures fresh plays. II can still play nondeterministically in \(N\)
by allowing every member of the announced set.

The idea is to make the alphabet countable, then record how conditions
decide the strategy's moves. A countable part of this table must work
against **every** play on its alphabet, including plays outside the small
extension that supplied the strategy. The stationary tower gives precisely
this assertion on a club. During play one can then build the relevant
countable set and meet its dense sets as the opponent reveals moves.

## Inputs and comparison

- [A canonical model of set theory](https://math.berkeley.edu/~goldberg/Papers/CanonicalModel.pdf)
  (Berkeley Inner Model Theory Group, 27 December 2026), Definition 2.2,
  Theorem 2.3, Proposition 2.4, the parameter observation in the proof of
  Lemma 2.6, Theorem 2.8, Corollary 2.11 and §2.7. We use closure of \(N\)
  under ambient countable sequences of its elements, the surjections in \(N\)
  from the sets \(C_\eta\) of canonical subsets of ordinals, definability
  over the expanded model from a canonical set of ordinals, AD
  there, and the club measure. The real coding results use the full
  \(\mathrm{AD}_{\mathbb R}\) in Corollary 2.11. The tower and
  collapse inputs are stated below. Theorem 2.10 treats sets of reals. Its proof motivates the use of
  a single ground parameter for the payoff. We compare Proposition
  3.12, p. 18, with the internal supremum game in (5)–(6).
- [Determinacy beyond the continuum](https://math.berkeley.edu/~goldberg/Papers/DetCon.pdf)
  (same group, 26 December 2026), §§2–3 and Theorem 4.8. Theorem 3.2 uses
  AD, the internal quasi-club ultrafilter and full elementarity of its
  associated generic ultrapower. Its strategy builds auxiliary generic
  information during play. Lemma 2 builds it in \(V\). Theorem 6
  adapts the two auxiliary plays inside \(N\), deriving the needed
  finite decisions from category on countable restrictions. Theorem
  4.8 of the preprint concerns internal nondeterministic reductions
  with a state bound. Our comparison
  below concerns ordinary reductions in \(V\).
- [Mohammadpour and Sargsyan, Dense ideals in forcing extensions of Nairian models](https://arxiv.org/abs/2611.28226v1),
  Lemma 2.7, Definition 3.8, Proposition 3.20, Theorems 6.4 and 6.7,
  Corollary 6.8. Their measure uniformization concerns arbitrary
  relations on the specified domains, with selection on a weakly
  comeager set below a stronger condition. Their §6 works with a
  minimal Nairian model in a parent satisfying
  \(V=L(\mathcal P(\mathbb R))\), \(\Theta_{\rm reg}\) and HPC.
  We have no identification with that setup. We use the finite
  tuple argument of Lemma 2.7 below with proof and restrict the
  witnesses to strategy codes. Compare also Lemma 3.14 and
  Theorem 3.22 on ordinal representatives. Lemma 12 below counts
  possible finite stems directly and does not assume full Łoś or
  regularity of \(\Theta\).
- [Koellner and Woodin, Large Cardinals from Determinacy](https://bpb-us-e1.wpmucdn.com/websites.harvard.edu/dist/f/94/files/2022/07/LCFD.pdf),
  Theorem 2.12 and its proof, pp. 26–27 (Solovay). We use the
  countably complete club ultrafilter on \(\omega_1\) under AD and
  the uniform production of a club from an integer game strategy.
- [Steel, The Derived Model Theorem](https://math.berkeley.edu/~steel/papers/dm.pdf),
  Definitions 1.15–1.16 and the proofs of Lemma 4.1 and Theorem 4.2
  (Woodin). We adapt the countable model argument to arbitrary letters
  by transporting **each** letter through the embedding. The determinacy
  proof does not require extending a homogeneity theorem to larger alphabets.
- [Neeman and Norwood, Happy and mad families in L(R)](https://pi.math.cornell.edu/~zbnorwood/files/hmlr.pdf),
  Lemma 17 (Solovay's factor lemma). For inaccessible \(\kappa\), any
  generic for a ground poset of size below \(\kappa\) found in a full
  Lévy collapse extension can be taken as the first stage, followed by
  a full Lévy collapse over that intermediate model.

No use is made of the HOD conclusion or of extendible cardinals.

## Reading the payoff after a collapse

Write \(\mathcal N\) for \(N\) with its club predicate. Choose in \(N\) a
surjection \(\pi:C_\eta\to X\). In \(V\) choose a section \(e\) of \(\pi\).
The preimage \(B=(\pi^\omega)^{-1}A\) belongs to \(N\). Fix a formula and
a canonical ordinal set \(S\) such that for \(u\in C_\eta^\omega\)
\[
 u\in B\quad\Longleftrightarrow\quad \mathcal N\models\psi(u,S).
\]
Here and below superscript \(\omega\) on a map denotes coordinatewise action.
Closure ensures that all ground plays are covered. This parameter use is
the one in Lemma 2.6, coding any finite list of canonical parameters and
ordinals into one set.

Take a supercompact \(\kappa\) as large as needed, with these data in
\(V_\kappa\). For any countable stationary tower generic \(G\) at \(\kappa\)
write \(j:V\to M\subseteq V[G]\) for its elementary embedding. Use the
following conclusions of Theorem 2.3 and the common extension constructed
in Theorem 2.31 and the proof of Theorem 2.3(4).

* \(T=j(S)\) and the function \(d\) on \(X\) given by \(d(a)=j(e(a))\)
  are fixed ground objects. Indeed each \(e(a)\) is canonical, so the top
  condition decides its entire image, and Replacement gives the function.
* In a common outer universe there is \(H\) generic for
  \(L_\kappa=\operatorname{Col}(\omega,{<}\kappa)\) over \(V\) with
  \(\mathcal N^M=\mathcal N^{V[H]}\) and
  \((\mathrm{Ord}^\omega)^{V[G]}=(\mathrm{Ord}^\omega)^{V[H]}\).
  The sequence equality uses the common countably distributive extension,
  a stronger input than agreement of theories. It applies also to sequences
  in any fixed ground set by a ground well-order.

In any full collapse extension \(W\) put
\[
 A^*_W=\{x\in(X^\omega)^W:\mathcal N^W\models\psi(d^\omega x,T)\},
\]
requiring the displayed parameters to belong to the expanded model for
the satisfaction test. For a matched \(W=V[H]\) all members of \(d[X]\)
and \(T\) belong to \(N^W\). The range \(d[X]\) is countable there by
closure and the collapse. Here Proposition 2.4 applies in \(W\) as
well, since the proper class of supercompacts above the size of the
forcing survives. In particular every sequence of these letters
in \(W\) belongs to \(N^W\). For every \(x\in (X^\omega)^W\) for which
\(y=(j\!\upharpoonright X)^\omega x\) belongs to \(M\), we have
\[
 x\in A^*_W\quad\Longleftrightarrow\quad y\in j(A).                 \tag{1}
\]
Indeed \(j(\pi)(d(a))=j(a)\), and \(d^\omega x\) is in the common inner
model. Apply the definition of \(j(B)\) there. This uses no assertion
that \(e\) belongs to \(N\), or that \(j(x)\) is defined on a new play.

In one such \(W\), AD in \(N^W\) determines the game on \(d[X]\) given
by \(\psi(-,T)\). This strategy wins against every play in \(W\) by the
same closure. Transport it by the bijection \(d:X\to d[X]\) in \(W\).
We obtain a winner \(i\) and an ordinary strategy on \(X\) in \(W\).

## A small table that works in every matched extension

The strategy is a subset of a ground set of size \(<\kappa\). The
\(\kappa\)-chain condition of the finite support collapse and regularity
of \(\kappa\) put its name on a bounded initial segment \(P\) of the
collapse. Indeed use one antichain per possible entry and bound the
union of their finite supports. Enlarge that segment to include the
support of a condition forcing the strategy to win for \(A^*\), and call
this condition \(p\). We may suppose \(P\) already collapses \(|X|\)
to countable.

Use a ground relation \(R(q,s,a)\) recording that \(q\le p\) in \(P\)
decides move \(a\in X\) at history \(s\) for \(i\). Totality, functionality
and legality of a table on finite ground histories are absolute to the
tail, so decisions are dense below \(p\) for each such \(s\), and
compatible decisions agree. If \(h\) is \(P\)-generic over \(V\)
containing \(p\), write \(R_h\) for the strategy given by these decisions.

**Uniformity.** In any \(W=V[H]\) as above, for *every* such \(h\in W\),
\(R_h\) wins for \(A^*_W\) against all plays in \(W\). Solovay's factor
lemma applies since \(|P|<\kappa\). It writes \(W\) as a full collapse
extension of \(V[h]\). Over \(V[h]\) the tail of the original collapse
is equivalent to a full collapse. Thus one may present \(W\) with
initial generic \(h\) and a tail generic. The forcing assertion at \(p\)
now applies. The definition of \(A^*_W\) depends only on the final
universe and ground parameters, so this change of presentation is harmless.

For the tail equivalence, absorb the omitted bounded product into one
later collapse coordinate of regular cardinality \(\lambda\) larger
than its size, below \(\kappa\). Both the enlarged coordinate and the
single coordinate have dense sets of size \(\lambda\) and collapse
\(\lambda\) to countable. In each Boolean completion recursively refine
the unit into a tree of maximal antichains with \(\lambda\) successors at
each node. At step \(n\) decide the \(n\)-th term of a name enumerating
the generic filter on the dense set, refining into \(\lambda\) pieces
using the collapse coordinate. These trees are dense since every
condition in the generic filter is eventually named. Both have order
\(\lambda^{<\omega}\).

The same absorption explains the factor lemma used above. A name
for \(h\) as a subset of a small ground poset has bounded support.
Factor this bounded collapse over \(V[h]\) by the intermediate model
theorem. The remaining quotient has size below \(\kappa\), since even
the Boolean completion of the bounded forcing has size below
\(\kappa\). Absorb the quotient into a later collapse coordinate by
the preceding argument. This leaves an extension by a full collapse.

## Reflection to countable sets

Take a transitive \(D=V_\theta\in V_\kappa\) containing \(X,A,P,p,R\),
the order of \(P\) and all its dense subsets, with room for finite tuples.
For a countable \(Z\subseteq D\) write \(z=Z\cap X\). Test descending
sequences of conditions in \(P\cap Z\) starting at \(p\) and meeting
every dense subset of \(P\) in \(Z\). Read the decisions of \(R\) along
the sequence at histories in \(z\), with answers in \(z\).

### Lemma 2. Simultaneous correctness for all local plays

On a club of such \(Z\) with \(z\ne\varnothing\), every
tested sequence reads a total winning strategy for \(i\) on \(z\) with
payoff \(A\cap z^\omega\).

**Proof.** By the stationary tower club test used in Theorem 2.8 it
suffices to check this at \(j[D]\) in \(M\) for every \(G\). The collapse
of \(j[D]\) is \(D\) with inverse \(j\!\upharpoonright D\), available in
\(M\). In particular \(j[D]\cap j(X)=j[X]\), and the dense sets tested
there are exactly the images of the ground dense sets. A tested
sequence pulls back to a descending sequence generating a \(V\)-generic
\(h\) for \(P\) through \(p\). The sequence belongs to \(V[H]\) by
countable sequence agreement, hence so does \(h\).

The decisions on \(j[X]\) are exactly those of \(R_h\) transported
letter by letter. Every play on \(j[X]\) in \(M\) pulls back to an
\(X\)-sequence in \(V[H]\), even if it is absent from \(V[h]\).
Uniformity and (1) prove the assertion for \(j(A)\). If the bad sets
were stationary one could take a tower generic through them, contradicting
this test. \(\square\)

## Playing in the ground universe

Choose countably many finitary operations on \(D\) such that every
countable subset closed under them lies in the good club. Include the
parameters as constants, an element of \(X\), and operations for finite
tuples. Recall the club argument in ZFC. Inside a closed unbounded
subset of the good sets, choose a countable member \(Z_s\) for every
finite \(s\subseteq D\), containing \(s\) and all \(Z_t\) for \(t\subsetneq s\).
Add operations enumerating \(Z_s\) from a tuple listing \(s\). A countable
closed set is the union of an increasing sequence of these club members.
Also add operations choosing a stronger condition in a given dense set
and a stronger condition deciding a given history together with its answer
whenever the inputs permit. Use default values elsewhere.

At each turn of \(i\), close the parameters and all letters seen so far
under these operations. The resulting countable hulls increase. Starting
at \(p\), extend the current condition to meet the next scheduled dense
sets from the hulls, then extend to decide the current response and play
it. Fix in \(V\) enumerations of the dense sets in each possible hull.
At turn \(n\) service entries \(k\) of lists from turns \(m\) with
\(m+k=n\), skipping missing entries. Each turn takes finitely many
extensions. All the choices can be fixed in \(V\), giving one strategy.

The union \(Z\) of the hulls is closed, includes the entire play, and
contains all the conditions used. The descending sequence meets every
dense set in \(Z\). Lemma 2 therefore gives the win, for either turn
parity. This proves part 1.

For part 2, the countable local games and every ordinary strategy on
them are absolute between \(N\) and \(V\) by sequence closure. A club
of countable subsets of \(X\) is closed under the ground winning
strategy. Its restriction wins on each such subset. Hence \(W_i(A)\)
belongs to \(U_X\), and the other winner is excluded by disjointness.
This argument uses only the club trace on sets belonging to \(N\).

## Complementing trees on the original alphabet

Here is a separate verification of part 3. Fix a size bound and take
\(\kappa\) above it as before. Consider all posets \(P\) of size below
\(\kappa\), recoded on ordinals below \(\kappa\). For each \(P\) take
names for elements of \(X^\omega\) given by one labelled maximal antichain
per digit. For such a name \(\dot x\), take every \(p\in P\) deciding
the bit \(b\in\{0,1\}\) of membership of \(\dot x\) in \(A^*\) after
forcing first with \(P\) and then with \(L_\kappa\). These \(p\) are
dense since the collapse over the intermediate universe is weakly
homogeneous and the assertion uses only parameters there. Below any
condition forcing \(\dot x\in X^\omega\) one may totalize the name
using a fixed default sequence elsewhere.

For each record \((P,\dot x,p,b)\) form the decision table for digits
below \(p\). There is a club of \(Z\) as in Lemma 2 such that **every**
tested sequence reads a total \(x\in z^\omega\) with
\(\mathbf 1_A(x)=b\). Indeed, at \(j[D]\) the generated \(h\) is again
in \(W=V[H]\). Solovay's factor lemma presents \(W\) as a full collapse
extension of \(V[h]\). The assertion forced at \(p\) therefore gives
\(\mathbf 1_{A^*_W}(\dot x_h)=b\), and (1) gives the desired bit at
the tower seed. This proof uses neither determinacy nor a strategy name.

Choose operations generating a subclub for each record as above. Make a
tree \(T_b\) projecting to the sequences read in this way. More explicitly
a branch supplies

- the fixed record, an enumeration of a nonempty \(Z\) closed under its
  operations, and a descending sequence starting at \(p\) indexed into
  that enumeration,
- for each operation and tuple of indices an index of the output, for
  each enumerated dense subset a stage meeting it, and for each digit
  a stage deciding that digit and an index for its value in \(Z\).

Each check uses finitely many entries. Interleave the countably many
witnesses, checking each requirement as soon as its indices and entries
are present. Use the record as a tag and take all finite approximations
passing the available checks. The records, enumerated elements and
indices come from ground sets, so these are set trees whose first
coordinate is in \(X\). The club assertion gives disjoint projections
in \(V\). The tree of pairs of witnesses with a common first coordinate
is thus well-founded and stays so in every forcing extension.

In a small extension \(V[g]\), take a name for any given \(x\) and a
deciding \(p\in g\). For this record choose a countable \(Z\) closed
under the designated operations, containing all letters of \(x\).
Also close it under choices of common stronger conditions in \(g\)
for pairs from \(g\), extensions in \(g\) meeting each ground dense
set, and digit decisions in \(g\) below \(p\). These additional
operations exist by genericity and choice in \(V[g]\). Starting with
\(p\), enumerate the requirements and take successive extensions
in \(g\cap Z\). This witnesses \(x\in p[T_b]\), where \(p[T]\)
denotes projection. We use closure under ground operations here,
without assuming that a new \(Z\) itself belonged to a ground club.

Thus the trees complement each other for every forcing of the stated
size, including trivial forcing. Two such pairs agree wherever both
complement, by the same well-foundedness argument on crossed pairs.
Finally the tree pairing a play following the ground strategy with a
witness for the losing projection is well-founded in \(V\), so remains
well-founded. Only finite histories enter the strategy. This proves
part 3. The extension of the payoff here is by trees on the **fixed**
ground alphabet. No identification with a recomputed \(N\) in an
arbitrary extension is asserted.

## Corollary 3. Lipschitz comparison inside the model

For \(A,B\in N\) on the same \(X^\omega\), put \(A\preceq B\) in \(N\)
if for \(U_X\)-almost every nonempty \(z\), there is a nonexpansive
reduction of \(A\cap z^\omega\) to \(B\cap z^\omega\). Nonexpansive
means that agreement on the first \(n\) inputs implies agreement on
the first \(n\) outputs. Then
\[
 A\preceq B\quad\Longleftrightarrow\quad
 \text{in }V\text{ some nonexpansive }f:X^\omega\to X^\omega
 \text{ satisfies }A=f^{-1}(B).
\]
In \(N\) this is a preorder with well-founded strict part, and either
\(A\preceq B\) or \(X^\omega\setminus B\preceq A\).

**Proof.** Apply Theorem 1 to the game where I writes \(x\), II writes
\(y\), and II wins if \(x\in A\) exactly when \(y\in B\). The payoff
for I belongs to \(N\) by interleaving. A strategy for II is a
nonexpansive map. A winning strategy for I gives a reduction of the
complement of \(B\) to \(A\) with one digit of advance. The same
arguments apply locally. Reflexivity and transitivity follow by
composition.

For completeness, here is the Martin–Monk argument for the strict
part. A strictly descending sequence would give, by countable
completeness, one nonempty countable \(z\) on which all comparisons
are strict. Write \(A_n\) for these restrictions. For each \(n\) take
a nonexpansive \(f_n\) reducing \(A_{n+1}\) to \(A_n\) and a contraction
\(g_n\) reducing its complement to \(A_n\). The latter comes from I's
win in the failed reverse comparison by AD. A contraction gains one
digit of agreement. Countable choices are available by DC in \(N\).

Given a binary sequence \(b\), use \(g_n\) at even \(n\), and at
\(n=2k+1\) use \(f_n\) or \(g_n\) according to \(b(k)\). Call the chosen
maps \(u_n\). There is a unique sequence \(x_n=u_n(x_{n+1})\) in
\(z^\omega\), obtained by composing from any distant constant tail.
Each finite prefix stabilizes because every second stage contracts.
Flipping one bit of \(b\) reverses membership of \(x_0\) in \(A_0\).

Such a flip set contradicts AD. Play nonempty finite binary blocks
alternately, with I winning on membership of their concatenation.
Against a putative winner run two copies of the winning strategy.
If I is the winner start with the same prescribed opening in both.
Give the opponent block 0 in one copy. In the other, give the opponent
block 1 followed in that same block by the first copy's prescribed
response. Thereafter copy each prescribed response into the other
game as the opponent's next block. The two concatenations differ
in exactly one bit and cannot both win for the same player. This
excludes descending sequences, and DC yields well-foundedness.
\(\square\)

## Proposition 4. An internal test for the missing strategy

Fix the player \(i\) selected by \(U_X\). In \(N\) let \(E\) consist
of countable partial move tables \(f\) for \(i\) passing the following
test. Change the game so that \(i\) must win the original game and
also respect \(f\) whenever a listed history is reached. Require the
club measure to select \(i\) for this changed game.

Theorem 1 says exactly that \(f\in E\) iff \(f\) extends to an ordinary
winning strategy in \(V\). Indeed, a strategy
winning the changed game can be adjusted to respect \(f\) also at
unreachable positions, since a first deviation on a reachable play
would already lose. This is a uniform test in \(N\) using \(U_X\).

There is a nondeterministic winning strategy for \(i\) in \(N\), with
an arbitrary set of states as in §2 of the second paper, iff in \(N\)
there is a nonempty partially ordered set \(Q\) with labels \(f_q\in E\)
such that

1. every descending \(\omega\)-sequence has a lower bound,
2. \(r\le q\) implies \(f_r\supseteq f_q\),
3. for every decision history \(s\) of \(i\), conditions with
   \(s\in\operatorname{dom}(f_q)\) are dense.

**Proof.** From \(Q\), use the current condition as state. At \(s\)
choose any extension \(r\) assigning \(s\), play \(f_r(s)\), and store
\(r\). A lower bound for the conditions of a completed play supplies
one partial table in \(E\) covering every decision made. An external
winning extension of that table certifies the outcome. This works
from every initial condition.

Conversely, fix an initial state of a winning multifunction. Conditions
are countable assignments of a move and an outgoing state to decision
histories, on domains closed under earlier decision prefixes. Require
each pair to be allowed at the history with incoming state given by
the preceding decision prefix, or by the fixed initial state at the
first decision. This convention can be used even at histories inconsistent
with earlier assigned moves. Order by extension and forget the states
for the label. Unions give lower bounds and finitely many missing prefixes
can be filled in order. In \(V\) one can complete any condition level
by level by choice. Every resulting play follows the multifunction, and
its state sequence and play belong to \(N\) by closure. Hence the label
belongs to \(E\). All original conditions and the ordering are defined
in \(N\). \(\square\)

This isolates the coherence required by the countably closed forcing
approach in [Taranovsky's original question](https://mathoverflow.net/questions/480783/a-version-of-determinacy-for-all-sets).
The labels alone need not be countably closed. In the binary game
where I must eventually play a 1, prescribe 0 on all I-histories in
the first \(n\) rounds. Every finite table extends to a win, but the
union forces I to lose. Even in this simple game one must restrict the
allowed chains.

## Strategy codes on enumerations

Two games enter the transfer. One is the given game. The other
produces an auxiliary sequence. Both have **fixed global payoffs**.
Even the second application
needs only a code for a strategy on a countable alphabet. There is also
a separate requirement on the club filter.

Work in \(N\) from now on. Write \(F_Y\) for the internal quasi-club
filter. Thus \(C\in F_Y\) means that II can nondeterministically make
the range of the two players' single-letter moves in \(Y\) belong to
\(C\). States are unrestricted. Write \(Y^+\) for the **nonempty finite
words** on \(Y\), and \([t]_y\) for the cone in \(y^\omega\) above a
finite word \(t\) in \(y\).

For a game on \(X\) and a surjection \(\pi:Y\to X\), consider the
following selection requirement.

* The player \(i\) is fixed. There is a partial function of \(g\in
  Y^\omega\) selecting a real code for an ordinary winning strategy
  for \(i\) on \(\pi[\operatorname{ran}g]\) with the restricted payoff.
  For \(U_Y\)-almost all nonempty \(y\), the function works on a
  comeager subset of \(y^\omega\).

Use \(\pi\circ g\) to enumerate the local moves, naming each by its
first index. A code lists an output index at every decision history
of indices, interpreted using these canonical names. Always discard
incorrect codes. There is no requirement that two enumerations of the
same set give the same strategy. Comeagerly many \(g\) enumerate \(y\).
One can equivalently ask for a nonmeager set of successes on almost
all \(y\). Indeed, AD gives the Baire property on each countable
alphabet, so on each such \(y\) some cone works. Normality gives a
common finite stem, which one prepends to the input, translating the
indices back on enumerations containing that stem.

Two facts about the club trace justify this argument and will be used again.

* A nonempty family of candidates in \(y^{<\omega}\) for almost every
  \(y\), given by a relation in \(N\), has a constant candidate working
  almost everywhere. Otherwise diagonally intersect the measure-one
  sets excluding each candidate. Diagonal intersections indexed by
  finite tuples are allowed by iterating normality and countable
  completeness. Conversely any measure-one assertion for each fixed
  tuple holds simultaneously for every tuple from almost every \(y\).
* Images under \(\pi\) project \(U_Y\) to \(U_X\). In \(V\), close
  countable sets under lifts of the operations generating a subclub
  on \(X\), using a section of \(\pi\). This proves the assertion on
  internal sets by the definition of the trace. In particular selection
  can only work for the player in Theorem 1.

For the Baire property used here one can argue directly. Play nonempty
finite blocks on the countable alphabet with II aiming at a given set
of concatenations. A win for II gives comeagerness, by the dense sets
described below. A win for I gives comeagerness of the complement
inside the opening cone by the same argument. Apply AD starting inside
each cone. The union of cones on which the set is comeager differs
from it by a meager set, since the cones with either verdict have
dense union and there are only countably many cones.

### Lemma 5. Reading decisions from finite words

Selection for the game along \(\pi\) is equivalent to the existence in
\(N\) of a table \(T(t,s)=a\) of partial decisions, where \(t\in
Y^{<\omega}\), \(s\) is a decision history in \(X\), and \(a\in X\).
Decisions persist under extension of \(t\), and for each \(s\) they
are dense in \(t\). Put
\[
 B_T=\{g\in Y^\omega:\text{the decisions along }g\text{ give a total
 winning strategy on }\pi[\operatorname{ran}g]\}.
\]
Test only histories on that alphabet and require their outputs to
belong to it. The last requirement on the table is that
\(B_T\cap y^\omega\) be comeager for \(U_Y\)-almost every \(y\).

**Proof.** Reading such a table gives the selector. Conversely let
\(\sigma_g\) be the selected strategy. Set \(T(t,s)=a\) if for almost
every \(y\), comeagerly many \(g\in[t]_y\) have a selected strategy
with \(\sigma_g(s)=a\). Fineness allows us to assume that the letters
of \(t\) are present and the letters of \(s\) are in \(\pi[y]\).
The Baire theorem gives uniqueness and persistence.

For fixed \(t,s\), on almost every \(y\) some answer in the countable
set \(\pi[y]\) occurs nonmeagerly in the cone. By the Baire property
it occurs comeagerly in a smaller cone. Use the first fact above on
the longer stem together with a preimage of the answer in \(y\).
This gives a global decision extending \(t\). Now diagonalize the
decision assertions and their density over tuples from \(y\), using
preimages for histories. More explicitly, for each fixed stem and
history there is an extending decision, so almost every \(y\) contains
such an extension and a lift of its answer by fineness. For almost
every \(y\) this works simultaneously for the local stems and
histories. For each fixed \(t,s\) with a defined output, almost
every \(y\) also contains a lift of that output and satisfies the
defining comeagerness assertion. Diagonalize these statements over
\(t\) and lifts of \(s\) as well. Thus comeagerly many enumerations
meet the decision sets for all local histories. Off a further countable
union of meager sets, all those decisions agree with the selected
strategy. This proves the claim about \(B_T\). \(\square\)

### Theorem 6. Transfer using only two selections

Suppose selection holds for the game on \(X\) along \(\pi:Y\to X\).
Take the table of Lemma 5. In a second game the players alternately
play words in \(Y^+\), starting with I. Player II wins if the
concatenation belongs to \(B_T\). Suppose selection holds for this
game along a surjection \(\rho:Z\to Y^+\). If \(F_Z=U_Z\), then
\(i\) has a nondeterministic winning strategy on \(X\) in \(N\).
In fact only one member of \(U_Z\) constructed below needs to be
in \(F_Z\).

**Proof.** For a countable \(z\subseteq Z\) let \(y_z\) be the set
of letters of the words in \(\rho[z]\). For almost every \(z\),
\(\rho[z]=y_z^+\) and \(B_T\) is comeager on \(y_z^\omega\).
Indeed the countable sets of words of the form \(y^+\) for \(y\)
in any given ambient club form a club on the word alphabet. Use
projection and Lemma 5. In the local block game II can meet the
successive dense open sets witnessing comeagerness. Thus the second
selection is for II.

For an enumeration \(h\) of \(z\) with such a selected block strategy,
read from it a sequence \(D_n(h)\) of dense upward sets of finite
words on \(y_z\), upward here meaning closed under lengthening. Any
infinite sequence meeting them all belongs to \(B_T\). Here is an
explicit reading rule. Enumerate all finite block histories ending
just before a challenger move, including the empty history, using
\(\rho\circ h\). For a history with concatenation \(v\), take all words
incompatible with \(v\) and all words extending
\(v^\frown b^\frown c\), where \(b\) is any nonempty challenger block
and \(c\) the prescribed response there. This is dense, since the
challenger can absorb any finite continuation of \(v\). A sequence
meeting all these sets can be parsed recursively as a play following
the strategy. Use the first available parsing at each step. This also
proves the block game fact used above.

In \(N\) form a relation \(H(u,p,n)\) on finite \(Z\)-words, finite
\(Y\)-words and integers. It holds when for almost every \(z\),
comeagerly many \(h\in[u]_z\) have the indicated reading defined
with \(p\in D_n(h)\). For every \(u,q,n\) we have
\[
 \exists u'\supseteq u\ \exists p\supseteq q\quad H(u',p,n).       \tag{2}
\]
Indeed for almost every \(z\), comeagerly many enumerations in the
cone admit such a \(p\) by density. There are only countably many
local \(p\)'s. On some subcone one works comeagerly, by the Baire
property. Press down the subcone stem and a finite tuple from \(z\)
coding \(p\), using singleton blocks for its letters.

Let \(C\) consist of the nonempty \(z\) with \(\rho[z]=y_z^+\)
where comeagerly many \(h\in z^\omega\) enumerate \(z\), yield the
winning block strategy, and satisfy **every** local implication
\[
 u\subset h\ \land\ H(u,p,n)\quad\Longrightarrow\quad p\in D_n(h)
 \qquad(u\in z^{<\omega},\ p\in y_z^{<\omega}).
\]
Here \(\subset\) on words means initial segment. Diagonal intersection
for \(H\), followed on each countable alphabet by countable
intersection of comeager sets, gives \(C\in U_Z\). This is the one
club requirement. Fix an internal nondeterministic strategy for II
witnessing \(C\in F_Z\).

Build a word \(g\) in \(Y^\omega\) during the original game and a run
of this club game on the side. Maintain a finite prefix \(q\) of
\(g\). At each decision of \(i\) do the following.

1. Append to \(q\) preimages under \(\pi\) of all letters of the
   current game history \(s\). Extend until \(T(q,s)=a\) is decided,
   then append a preimage of \(a\). The move to be played is \(a\).
2. Service a scheduled pair \(u,n\), with \(u\) a tuple of letters
   already in the club run. Use (2) to extend \(q\) to \(p\) and
   find \(u'\supseteq u\) with \(H(u',p,n)\). Retain \(p\) as the
   new prefix. Append also the letters occurring in the images under
   \(\rho\) of the club moves so far, even on a skipped requirement.
3. Feed every letter of \(u'\) (if scheduled) and a lift under \(\rho\) of the
   singleton block of every letter of the current prefix to the
   auxiliary I, one move at a time. Obtain the responses using the
   club strategy.

Schedule by a fixed enumeration with infinite repetitions of pairs
of a tuple of natural numbers and an integer. The tuple indexes club
moves and an unavailable index skips that requirement. Each turn
takes finitely many steps and includes at least one club round. The
word \(u'\) is used only to witness density, with no commitment to a
single growing \(h\).

All these operations use nonempty choices in \(N\). Store the finite
records and current club state. At the first decision ignore the
incoming record and start afresh with an allowed initial club state.
At unreachable inputs or unused parities one can give arbitrary
default outputs. This gives a total multifunction with a set of
states and works for either parity of \(i\).

Let \(z\) be the range of the club run. Then \(z\in C\) and
\(\operatorname{ran}g=y_z\) by the two directions of bookkeeping.
For each \(n\), the stems \(u'\in z^{<\omega}\) with
\(H(u',p,n)\) for some prefix \(p\) of \(g\) are dense. Choose
\(h\) meeting all these dense open requirements and the comeager
test defining \(C\). Then \(g\) meets every \(D_n(h)\), so
\(g\in B_T\). All original moves lie in \(\pi[y_z]\) and the play
follows the strategy read along \(g\). This proves the win. The
sequence \(h\) was needed only to verify a completed play. \(\square\)

This replaces both uses of generic witnesses in the proof of
Theorem 3.2 of *Determinacy beyond the continuum*. The second
selection supplies the dense sets witnessing local comeagerness.
The proof uses no generic elementarity. No strict separation
in consistency strength is asserted.

## How large must the alphabet for the codes be?

### Proposition 7. The club test by countable substructures

For any nonempty \(X\) we have \(F_X\subseteq U_X\). Moreover for
\(C\subseteq [X]^{\le\omega}\) in \(N\), membership in \(F_X\) is
equivalent to the following condition in \(N\). There is a set
structure in a countable language with domain \(D\supseteq X\), with
\(X\) distinguished by a predicate, such that
\[
 M\prec D,\quad M\text{ countable}\quad\Longrightarrow\quad
 M\cap X\in C.                                                     \tag{3}
\]

**Proof.** An internal nondeterministic win for II can be resolved
in \(V\) by choice, and every resulting play and state sequence is
in \(N\) by closure. Every nonempty countable subset closed under
the resolved strategy belongs to \(C\), since I can enumerate it.
This proves the inclusion.

Given an internal win take a sufficiently large transitive rank
segment in \(N\) with constants for the strategy, the alphabet and
an initial state. For a countable elementary substructure enumerate
its \(X\)-part as I's moves, choosing each allowed response and state
in the substructure by elementarity. All finite histories are there.
DC suffices and the range is exactly its \(X\)-part.

Conversely, from (3) let II build increasing countable elementary
substructures containing all letters played so far. At each step
include the previous domain as a subset. This uses only DC, by
iteratively adjoining witnesses to countably many existential
requirements and taking the union. Keep enumerations of their
nonempty \(X\)-parts and dovetail them as II's replies. The union is
elementary by the witness test and its \(X\)-part is exactly the
range of the play. Finite lists of structures and enumerations are
states, with a fresh start at the first response. \(\square\)

### Corollary 7.1. Fixed alphabet version of the transfer

More generally, in ZF + DC + AD suppose \(F_X\) is an ultrafilter
on the countable subsets of a nonempty \(X\). For every fixed
payoff on \(X^\omega\), assume selection along the identity as
defined above with \(F_X\) in place of \(U_X\). Then every game
on \(X\) is Taranovsky determined. This version does not assume
that \(X\) maps onto the finite words on \(X\).

Here are the changes needed outside the canonical setting. The
equivalence (3) used only ZF + DC. It gives fineness by naming a
letter and diagonal intersection as follows. Given \(C_t\in F_X\)
for all finite tuples \(t\) from \(X\), collect a set of witnessing
structures for (3) covering all tuples, keeping each structure
paired with its tuple. Take a sufficiently large transitive rank
segment with this relation and \(X\) named. Any countable elementary
substructure \(M\) contains, for each tuple from \(M\cap X\), a
corresponding witness \(\mathfrak D\). Its intersection with
\(\mathfrak D\) is elementary there by the witness test, since
satisfaction in the set structure is computed in the rank segment.
Choose the rank large enough to contain these satisfaction relations.
Thus \(M\cap X\) belongs to all the required \(C_t\). The same
argument on integer indices gives countable completeness. Local
winners exist by AD and the ultrafilter selects a unique side.

Use Lemma 5 with \(Y=X\). To supply the second selection, code the
block game as a game on \(X\). A singleton alphabet is trivial.
Otherwise fix two distinct markers. The current block writer uses
successive own turns to output a first letter, then a stop or
continue marker, then in case of continuation another letter, and
so on. Ignore the other player's moves until a stop, when control
passes to that player on the very next turn. An invalid marker or
never finishing a block loses for the writer. On completion of
infinitely many blocks use the block payoff. On any local alphabet
containing both markers a winning block strategy gives a winning
strategy in this game. Conversely, simulate a winning strategy on
honestly encoded opponent blocks, using a fixed dummy marker while
it writes. Its blocks must finish legally at reachable histories.
Fill in defaults elsewhere. Both transformations are uniform in the
enumeration and strategy code. Thus selection applies to one more
fixed payoff on \(X^\omega\).

Now in Theorem 6 use \(Z=X\), \(y_z=z\) and this block selector,
enumerating \(z^+\) directly by finite tuples of indices of \(h\).
Omit the test \(\rho[z]=y_z^+\). Code \(p\) by itself in (2), append
the club letters themselves to the growing sequence, and feed its
letters directly into the club game. There is no projection of
measures to check, and \(C\in F_X\) by construction. The rest of
the proof is unchanged. This establishes the fixed alphabet version.

To compare hypotheses, suppose one has full Łoś for the generic
ultrapower by the quotient on \(X^\omega\) in the preprint. The
relation between enumerations and winning codes for the selected
player has a domain whose complement is in the ideal of locally
meager sets. Therefore at the class of the identity function the
ultrapower satisfies the existence of a code. Take any representative
\(f\) of such a witness. Łoś applied to the code test says that the
ground set of inputs where \(f\) works belongs to the generic
ultrafilter. Hence it is positive for that ideal. Since \(F_X\) is
an ultrafilter, success is nonmeager on almost every local alphabet,
which suffices by the common stem argument. This comparison uses
Łoś for varying representatives, as in the transfer proof. It makes
no inference from elementarity on constant parameters alone.

### Theorem 8. An exact criterion on canonical ordinal codes

The following two requirements together are equivalent to unrestricted
internal TA under the canonical model inputs.

1. For every ordinal \(\eta\), \(F_{C_\eta}=U_{C_\eta}\).
2. For every game on a nonempty \(X\) in \(N\), selection holds
   along **some** surjection \(C_\eta\to X\) in \(N\).

Thus (3) asks whether every internal set containing an ambient club
on \(C_\eta\) contains the traces of all countable elementary
substructures of some internal structure. The substructures in this
test are absolute by sequence closure and absoluteness of satisfaction
for set structures.

**Proof.** Sufficiency follows by applying requirement 2 twice in
Theorem 6, allowing a different \(\eta\) the second time. For necessity,
if \(C\in U_X\), II has an ordinary external win in its club game.
Indeed, dovetail closure under countably many operations generating
an ambient subclub, scheduling every operation on every tuple of
earlier moves. An internal TA winner must be this player, since a
contrary win could be resolved in \(V\). This proves requirement 1
even on arbitrary \(X\).

For requirement 2 take an internal winning multifunction with state set
\(S\) and an initial state \(s_0\). Choose \(Y=C_\eta\) with surjections
onto \(X\) and \(S\), denoted by \(\pi\) and \(\lambda\), using
Proposition 2.4 of *A canonical model of set theory* on \(X\times S\).
For almost every \(y\), \(s_0\in\lambda[y]\), and at every history
on \(\pi[y]\) with state in \(\lambda[y]\) there is an allowed pair
in \(\pi[y]\times\lambda[y]\). For each fixed tuple of input codes
this follows by fineness using one witness, then diagonal intersection
handles all tuples. Given an enumeration \(g\) of \(y\), take the
first pair of indices in a fixed ordering of \(\omega^2\) supplying
an allowed pair. Recurse on finite histories from \(s_0\), using the
state at the preceding decision even at inconsistent histories.
This defines a winning ordinary local strategy and its code uniformly
from \(g\). \(\square\)

At a fixed alphabet \(X\), an internal strategy whose
state set is a surjective image of \(X\) gives selection along the
identity by the preceding proof. Unrestricted TA by itself gives the
larger alphabet in requirement 2. Dropping that enlargement would
need an argument about states.

For the partial tables of Proposition 4, Theorem 6 gives actual
internal witnesses once the two selections and club test are met.
Use the finite records of its strategy as states in the countable
assignments there. The ordering retains these records at every
decision prefix. Thus a union along a descending chain still carries
each of the finitely checked transitions. The external table \(R\)
in Lemma 2 alone does not give this construction. Its forcing,
name and operations generating a subclub were chosen in \(V\).
Even their individual countable traces, when in \(N\), do not
supply an internal family with the needed closure.

### Proposition 8.1. The collapse table need not descend

Even on \(X=\mathcal P(\mathbb R)^N\), the decisions in Lemma 2
cannot in general be put in \(N\) with their well-ordered condition
indices. In fact there is a game for which this already fails for
the first responses. Yet this game has both a table as in Lemma 5
on \(X\) and a countably closed system as in Proposition 4 in \(N\).

**Proof.** Let I open with \(D\in X\). II wins automatically if
\(D=\varnothing\), and otherwise must respond with \(\{r\}\) for
some \(r\in D\). Later moves do not matter. There is an external
ordinary win for II and an internal nondeterministic win allowing
all the indicated replies.

Take the collapse table \(R\) of Lemma 2. Every decision
\(R(q,\langle D\rangle,a)\) for nonempty \(D\) gives a singleton
\(a\) of the required kind. Indeed, take a good countable \(Z\)
containing \(p,q,D,a\), closed also under the dense set extension
operations of the ground universe proof. Starting with \(p,q\),
meet all the prescribed dense sets inside \(Z\). Local correctness
at the history \(\langle D\rangle\) gives the assertion. This
argument applies to every such decision, since the club may be
intersected with the club containing any given finite list.

If those first decisions were in \(N\) indexed by a well-order
in \(N\), take the first index deciding a response at each nonempty
\(D\). Density ensures existence and functionality ensures a unique
answer. Taking its unique member gives the forbidden choice function
of the opening example. In particular coding the finite collapse
conditions by ordinals in \(V\) cannot put that relation in \(N\).
Even a well-ordered subtable covering every opening would suffice
for the contradiction.

For Lemma 5 use the first singleton of a member of \(D\) seen in the
auxiliary word, with the empty set as default for the empty opening
and for later moves. Decisions are dense by appending one letter.
For almost every \(y\), every nonempty \(D\in y\) has such a
singleton in \(y\), by fineness for fixed \(D\) and then normality.
Almost every \(y\) also contains the default. Thus every enumeration
of such a \(y\) works. For Proposition 4 take all countable partial
tables obeying the first-response rule, ordered by extension. They
are externally completable by choice, have dense decisions, and
are closed under increasing unions of length \(\omega\). \(\square\)

More generally, any system in Proposition 4 with an internally
well-orderable dense subset yields an ordinary strategy in \(N\).
Start with the least member and always take the least member below
the current condition deciding the next history. The lower bound
argument of Proposition 4 applies verbatim. Thus the obstruction
also rules out that extra condition on a replacement order. It
leaves open constructions using other internal state sets.

## What real determinacy supplies

Use here the full \(\mathrm{AD}_{\mathbb R}\) conclusion of Corollary
2.11 of *A canonical model of set theory*. Identify reals with Baire
space. Every relation between reals has a uniformizing function on
its domain. Play a game in which I presents the input real and II
immediately supplies an output. II wins if the pair belongs to the
relation or the input is outside the domain. Ignore all later moves.
I cannot have a winning strategy.

### Proposition 9. Two selections on the original alphabet

Let \(X=\mathcal P(\mathbb R)^N\), or more generally let \(X\) be
nonempty with a surjection \(\rho:X\to X^+\). Suppose there are in
\(N\) a relation \(L\subseteq\mathbb R^2\) and a map
\(k:X^\omega\to\mathbb R\) such that
\[
  (g(r(0)),g(r(1)),\ldots)\in A
  \quad\Longleftrightarrow\quad L(k(g),r)
  \qquad(r\in\omega^\omega).                                      \tag{4}
\]
It suffices that (4) hold for every enumeration of almost every
nonempty \(y\) under \(U_X\). Then both selections of Theorem 6
hold with \(Y=Z=X\) and \(\pi\) the identity. Consequently the
single club test of that theorem suffices for internal determinacy
of each such game.

**Proof.** Use as a real parameter the pair of \(k(g)\) and the
equality relation on indices of \(g\). On first indices for this
relation the local strategy test quantifies only over reals and
integers with fixed predicate \(L\). Uniformize the relation of
these parameters to winning strategy codes for the selected player.
Use the result when correct. Theorem 1 and (4) give the first selection.

For the second, given \(h\) enumerating \(z\), concatenate the blocks
\(\rho(h(n))\) into an enumeration \(g\) of \(y_z\). On almost every
\(z\), (4) holds for this \(g\) and \(\rho[z]=y_z^+\). Record also
the block boundaries and the restriction of \(T\) to pairs of finite
words from \(y_z\), coding answers by first indices with separate
symbols for undefined and outside \(y_z\). These data fit in one
real. From them one can test \(B_T\) on **every** concatenation of
local blocks. For a subalphabet use just its first indices in \(g\),
reject any missing or out-of-range answer at a required history, and
test every play on those indices by (4). In particular the parameter
for the whole enumeration works even if a concatenation omits letters.
This gives a fixed relation on real parameters and local block
strategy codes, so real uniformization applies again. For
\(X=\mathcal P(\mathbb R)^N\), finite lists of sets of reals are
coded by tagging their elements and marking the length separately,
giving the required surjection. \(\square\)

For example, (4) holds for \(A=f^{-1}(D)\) with \(D\subseteq\mathbb R\)
in \(N\) and \(f:X^\omega\to\mathbb R\) continuous for the product
of discrete alphabets. Record, for each finite string of indices and
each output digit, the constant value on the corresponding cone of
index sequences when it exists. Continuity guarantees every digit
is read eventually. More generally one may use any fixed relation
on reals evaluated on the resulting code and the index sequence.

### Proposition 10. Selection with different real relations after a stopping time

Let \(X=\mathcal P(\mathbb R)^N\). Take a front \(P\) of histories,
meaning that each play meets exactly one \(s\in P\). Write \(A_s\)
for the remaining payoff for I after \(s\), keeping the actual turn
parity. Suppose (4) holds for each \(A_s\), allowing a different
relation \(L_s\subseteq\mathbb R^2\) at each \(s\) and a common map
\((s,g)\mapsto k_s(g)\) in \(N\). The almost-everywhere domains may
also depend on \(s\). Then selection for the original game holds on \(X\) itself.
If \(F_X=U_X\), the original game has an internal nondeterministic
winner.

**Proof.** For each \(s\), real uniformization as in Proposition 9
gives a function on real parameters returning local winners and codes.
Its graph is coded by a single letter of \(X\) via pairing of reals.
We do not choose a function for every \(s\) simultaneously.
For each fixed \(s\) take one admissible \(L_s\)
and one function for it. Almost every \(y\) contains the function
code by fineness and satisfies (4) for that same \(L_s\). Hence for
almost every \(y\) some such pair works. Diagonalize this
existential assertion over
\(s\in P\cap y^{<\omega}\). Test any proposed output directly
against \(A_s\) on the enumerated alphabet. Thus there is no need to
choose the relations \(L_s\) simultaneously either.

For each enumeration of such a \(y\), scan it for the first successful
code at each local stopping history. Now evaluate the tree before
the front by well-founded recursion. An infinite branch would miss
the front, and DC turns absence of branches into well-foundedness.
At each earlier node the player to move wins if some child is won by
that player. Use first indices to choose these children, then use
the selected tail strategy. This gives one function of the enumeration
producing the local winner and strategy, with arbitrary defaults on
unreached histories. Restrict to the winner given by Theorem 1.

Under the filter equality, apply Proposition 9 and Theorem 6
separately at each stopping history, exchanging the player names
and complementing the payoff when II moves first. Apply the same
recursion globally, allowing any winning child. At the front select
a winning tail strategy nondeterministically and remember it and its
current state. For a set of possible strategies take all witnesses of
least rank at each history, then use Replacement and Union. This
requires no choice of a family of tail strategies. \(\square\)

For example, after the first move \(D\) the payoff can be the
preimage of \(D\) under a continuous map of the remaining play,
with the family of maps in \(N\). The preceding cone construction
gives \(k_D\) uniformly. This really goes beyond a single \(L\).
Adapt the introductory example of *Determinacy beyond the continuum*.
Fix distinct digit letters \(d_n\), for instance singletons of
distinct recursive reals. After I opens with \(D\), II must produce
the digits of a real in \(D\) on II's successive turns, ignoring
I's further moves. Let II win automatically for \(D=\varnothing\).
A nondigit by II loses for nonempty \(D\). Each tail has (4), by
recording the digit interpretation of the enumerated letters in a
real and using \(D\) in the tail relation. II can also choose the
whole real nondeterministically at the first response and store it.
An ordinary internal strategy would select from all nonempty sets
of reals.

Even the almost-everywhere version of (4) fails for the full game.
For each nonempty \(D\in X\), if (4) held, fineness and countable
completeness would give a good \(y\) containing \(D\) and all digit
letters. Take one enumeration, and retain \(k(g)\), an index of
\(D\) and the sequence of digit indices. These real data define
\(D\) by testing **nonmembership** in \(L\) on the index sequence
for the play with II spelling the queried real and I repeating \(D\).
Thus a single relation with real parameters would give every
nonempty set of reals as a section. Adding an empty section would
give a surjection from \(\mathbb R\) onto its power set, contradicting
Cantor. No simultaneous choice of enumerations is needed.

### Alphabets covered by real moves

If a nonempty \(X\) is a surjective image of
\(\mathbb R\) in \(N\), every game on \(X\) has an internal
nondeterministic winner with states coded by reals. Pull back to
real moves and store the simulated history, allowing arbitrary lifts
of opponent moves. Every resulting play is the projection of a
winning real play. The club argument
in Theorem 8 gives \(F_X=U_X\) here. This covers \(C_\eta\) for
countable \(\eta\) by coding subsets with an enumeration, and all
nonzero ordinals below \(\Theta^N\) by definition of \(\Theta\).
Cantor rules out such a surjection for the whole power set of the reals.

## Ordinal moves and the first missing alphabet

Write \(\theta=\Theta^N\). All cardinal arithmetic and games below
are in \(N\) unless marked otherwise. The ordinal \(\theta\) is
an uncountable initial ordinal, since countable ordinals have real
codes and a bijection with a smaller ordinal would give a surjection
onto \(\theta\) from the reals. For an infinite initial ordinal
\(\lambda\), put
\[
 s(z)=\sup z\leq\lambda,\qquad t(z)=\operatorname{ot}(z)<\omega_1,
 \qquad t_a(z)=t(z\cap a).
\]
We take the order type of the **set of distinct moves** in ordinal
order. Repetitions and chronology do not enter these two statistics.
The moves themselves are unrestricted. For a statistic \(p\), write
\(p_*F_\lambda\) for the filter of sets whose preimages belong to
\(F_\lambda\), and similarly for \(U_\lambda\). Write
\(\mu_\lambda=s_*U_\lambda\), \(\nu_\lambda=s_*F_\lambda\).

For games decided by \(p(\operatorname{ran}x)\), TA for every target
is equivalent to \(p_*F_\lambda=p_*U_\lambda\). Indeed, either player
can run a witnessing II strategy for the desired range by changing
the turn order if necessary. To play first, open with a fixed letter.
Then feed the opening and the first opposing letter to two rounds
of the simulation.
Queue the two replies, output the first, and thereafter add a reply
for each opposing letter and output the oldest pending one. Every
letter on either side occurs eventually in both ranges. Conversely
a win by the opposite player to the \(U_\lambda\) verdict would
contradict external determinacy of the range game, by the club
argument in Theorem 8. This argument also applies to the identity
statistic on countable sets.

### Proposition 11. Both local codes for the joint statistic

For every \(B\subseteq(\lambda+1)\times\omega_1\) the payoff
\[
             (s(\operatorname{ran}x),t(\operatorname{ran}x))\in B
\]
satisfies (4) on **every** enumeration. In particular both selections
of Theorem 6 exist on the original alphabet, even without any club
equality on \(\lambda\).

**Proof.** From \(g\in\lambda^\omega\) take the real comparison table
on its indices. Use first occurrences to form a well-order with
type \(\tau=t(\operatorname{ran}g)\). Index its initial segments,
including the whole order, by the first omitted element or a top
symbol. For each such cut \(c\) let \(I_c\) be the corresponding set
of letters. Record in one real the comparison table and the matrix
\[
                 \mathbf 1_B(\sup I_c,\operatorname{ot}(I_d))
                 \qquad(c,d\text{ cuts}).
\]
For a sequence of indices, take the downward closure in this order
of the letters used, including the letters themselves. Its cut \(c\)
gives the correct supremum, also for a maximum or a gap in the
alphabet. The letters used have order type at most \(\tau\), so
are isomorphic to exactly one initial segment \(d\). Both tests
are relations on reals. In general \(c\) and \(d\) differ. This is
(4), and Proposition 9 applies since an infinite well-ordered
cardinal codes its finite words. The matrix requires neither a
choice of codes for ordinals below \(\omega_1\) nor a choice of one
strategy per countable set. \(\square\)

### Supremum and the two club filters

For \(\lambda\) regular uncountable **in \(V\)**, the pushforward in
Proposition 3.12 of *A canonical model of set theory* gives
\[
 S\in\mu_\lambda
 \quad\Longleftrightarrow\quad
 S\text{ contains an }\omega\text{-club of }\lambda\text{ in }V
 \qquad(S\subseteq\lambda,\ S\in N).                               \tag{5}
\]
Here an \(\omega\)-club is unbounded and closed under suprema of
strictly increasing \(\omega\)-sequences. Given an ambient club
witness on countable subsets, take countably many operations as in
the proof of Theorem 1. The points of cofinality \(\omega\) closed
under the operations form an \(\omega\)-club by regularity. At each
such point close a countable cofinal sequence under the operations
to see that the point belongs to \(S\). Conversely, closing under
the operation taking the next larger member of an \(\omega\)-club
suffices. In particular the trace is closed under intersections of
length less than \(\lambda\) in \(N\), by taking witnesses and
intersecting in \(V\). Each witness contains the points of cofinality
\(\omega\) of an ordinary club, obtained by closing under its next
point function.

The proof of Proposition 3.12 refers directly to Theorem 2.8,
which **restricts** the club filter of \(V\). The extra implication
needed here is
\[
 S\in\mu_\lambda \ \Longrightarrow\
 \text{some }D\in N\text{ as in (3) has }
 \sup(M\cap\lambda)\in S\text{ for every countable }M\prec D.             \tag{6}
\]
An \(\omega\)-club included in \(S\) belonging to \(N\) suffices,
by playing its next point above all earlier moves. For \(\lambda\)
regular uncountable in \(N\), such a club is even necessary for an
**ordinary** internal strategy for the supremum target. Close under
that strategy in \(N\) and let the opponent play cofinally at each
closure point of cofinality \(\omega\). This reasoning for ordinary
strategies cannot impose a well-order on the states in (6). We do
not infer either internal witness from (5), or ambient regularity
of \(\theta\) from its definition.

### Lemma 12. Bounding countable ordinals by shorter traces

Let \(\lambda\subseteq D\) be an uncountable cardinal and take a
nonempty subset \(Y\) of \(D\). Allow either of the following
cases.

* \(Y\) is well-orderable of cardinality \(<\lambda\), possibly
  contained in \(\lambda\).
* \(Y=\mathbb R\) and \(\lambda=\theta\).

For countable \(u\subseteq D\) write \(z=u\cap\lambda\), \(w=u\cap Y\),
suppressing tags. Suppose
\(b(w)<\omega_1\) and there is a function assigning to each
enumeration \(g\) of nonempty \(w\) a sequence listing all ordinals
below \(b(w)\), allowing a blank. Then for some \(\beta<\lambda\)
\[
                     b(w)<t_\beta(z)
                     \qquad U_D\text{-almost everywhere}.         \tag{7}
\]
In the real case (7) holds for **every** such \(b\), also
\(F_D\)-almost everywhere.

**Proof.** If the bound fails for every \(\beta\), then for each
\(a<\lambda\), \(t_a(z)<b(w)\) almost everywhere. Use \(\beta=a+1\)
and fineness at \(a\). On each such \(u\) with \(w\ne\varnothing\),
some entry \(n\) of the list equals \(t_a(z)\) on a nonmeager set of
enumerations in \(w^\omega\). By the Baire property this holds
comeagerly in a cone. Press down the stem and \(n\) as in Lemma 5
(for \(n\) use countable completeness). Thus a fixed pair \((p,n)\)
works for almost all \(u\). A pair can work for at most one \(a\),
since for \(a<a'\) fineness makes \(t_a(z)<t_{a'}(z)\) almost
everywhere, and two comeager sets in the same cone intersect.

For well-orderable \(Y\), least pairs give the impossible injection.
For \(Y=\mathbb R\), send each pair to the unique \(a\) it serves
and use a default elsewhere. This would give a surjection from
\(\mathbb R\) onto \(\theta\). Real uniformization supplies the list
function by choosing a real coding a well-order of type
\(b(\operatorname{ran}g)\) and reading off the ranks of its elements.
We can enlarge \(\beta\) to be positive.
Now (7) depends only on the trace on
\(\mathbb R\sqcup\beta\), a real-surjective set, so there it holds
for the quasi-club filter too. A structure witnessing (3) on the
smaller domain can be named in a larger rank segment as in Corollary
7.1, so the assertion lifts to \(F_D\). \(\square\)

### Theorem 13. Order type at the real-surjection boundary

Let \(K\) be the internal club filter on \(\omega_1\). For every
uncountable cardinal \(\lambda\) in \(N\), \(t_*U_\lambda=K\).
At \(\theta\) we have the stronger conclusion
\[
                        t_*F_\theta=t_*U_\theta=K.                 \tag{8}
\]
In fact, for \(D=\theta\sqcup\mathbb R\) and every internal family
\(B_w\subseteq\omega_1\) indexed by countable sets of reals,
\[
 \{u:t(z)\in B_w\}\in F_D
 \quad\Longleftrightarrow\quad
 \{u:t(z)\in B_w\}\in U_D
 \quad\Longleftrightarrow\quad
 \{w:B_w\in K\}\in U_{\mathbb R}.                                  \tag{9}
\]
Thus the order type can be tested even against a target varying with
the real part of the trace.

**Proof.** By Solovay's theorem under AD, \(K\) is an ultrafilter.
First take a club \(C\subseteq\omega_1\), and let \(f\) take each
ordinal to the next point of \(C\) strictly above it. For each
\(0<a<\lambda\) apply Lemma 12 to \(Y=a\) inside \(\lambda\) and
\(b(z\cap a)=f(t_a(z))\). The list is available by real uniformization
on the comparison table of the enumeration, since this determines
\(t_a(z)\). For \(a=0\) the bound follows by fineness and countable
completeness. Consequently \(f(t_a(z))<t(z)\) almost everywhere
for each \(a\). Diagonal intersection makes this simultaneous for
\(a\in z\). Those \(t_a(z)\) exhaust \(t(z)\), so \(t(z)\) is a
nonzero limit point of \(C\) almost everywhere. This proves the
assertion about \(U_\lambda\).

For (8) and (9) first observe that for any single function
\(d(w,\xi)<\omega_1\) with \(\xi<\omega_1\),
\[
             (\forall\xi<t(z))\ d(w,\xi)<t(z)
                         \qquad F_D\text{-almost everywhere}.     \tag{10}
\]
Fix \(0<a<\theta\) and temporarily take one surjection
\(\pi:\mathbb R\to a\). On a quasi-club \(\pi[w]=z\cap a\), by
naming the map in (3) and using elementarity for preimages. Apply
the real case of Lemma 12 to \(b(w)=d(w,t(\pi[w]))\). This proves
\(d(w,t_a(z))<t(z)\) on a quasi-club for each \(a\), including
\(a=0\) by using \(d(w,0)\). Diagonalize these **conclusions** as
in Corollary 7.1. No family of the maps \(\pi\) was chosen. This
gives (10), and the fixed next point function proves (8) by projecting
along (3). For this projection use a structure containing both
sorts and take its ordinal trace.

For the variable target suppose \(B_w\in K\) for almost every \(w\).
On exceptional \(w\) substitute \(\omega_1\). The real trace lies in
the original good set \(F_D\)-almost everywhere because \(F_{\mathbb R}=
U_{\mathbb R}\). We explain how to handle the possible lack of a
choice of clubs inside the \(B_w\).

Use Solovay's integer game for \(B_{\operatorname{ran}h}\) with
\(h\in\mathbb R^\omega\). Its proof gives a real witness, an I
strategy \(\sigma\), from which a club \(C(\sigma)\) inside the
target is defined uniformly. Indeed the proof bounds the order types
of the strategy's output columns given a bound on the earlier
opponent columns, using analytic boundedness. Take limit points of
the ordinals closed under the least such bounds. The opposing strategy
would give a club in the complement. See Koellner and Woodin,
Theorem 2.12, pp. 26–27. By real uniformization choose these
strategies as a function of \(h\) and denote the resulting club by
\(C_h\).

For fixed nonempty \(w\) and \(\xi<\omega_1\), the next point of
\(C_h\) above \(\xi\) is bounded below \(\omega_1\) for comeagerly
many \(h\in w^\omega\). Here is the category argument. For any
function into \(\omega_1\) on this space take the union of
basic opens on which it is bounded off a meager set. If this union
is dense, countability of the base and regularity of \(\omega_1\)
give the assertion. Otherwise on a disjoint nonempty open set each
bounded sublevel is meager, by the Baire property. On its square,
comparison of the two values by \(\leq\) has all sections meager in
one direction and comeager in the other, impossible by the Baire
property and the category theorem for sections. Indeed, a dense
open subset of the square has dense open sections for comeagerly
many inputs, by projecting its intersections with each basic open
in the second coordinate. Apply this to countably many dense opens
and then use an open approximation modulo meager sets.

Let \(d(w,\xi)\) be the least strict bound off a meager set, with
zero for empty \(w\). On the quasi-club in (10), one enumeration
\(h\) works simultaneously for the countably many \(\xi<t(z)\).
Thus \(C_h\) is cofinal below \(t(z)>0\) and \(t(z)\in B_w\).
If the last condition of (9) fails, apply this proof to the
complementary family. Proposition 7 now gives both equivalences.
\(\square\)

### Corollary 14. Supremum and order type together

1. If \(\operatorname{cf}^N(\theta)<\theta\), both the supremum and
   the joint statistic have equal projected filters. All their games
   are Taranovsky determined in \(N\).
2. If \(\mu_\theta\) is closed under intersections indexed by
   \(\omega_1\), equality for the joint statistic is equivalent to
   **just** \(\nu_\theta=\mu_\theta\). The completeness assumption
   holds in particular if \(\operatorname{cf}^V(\theta)>\omega_1\).
   For a regular cardinal of \(V\) greater than \(\omega_1\)
   the same reduction holds provided its order type projection
   satisfies (8).

**Proof.** In the first case, take a continuous strictly increasing
cofinal map \(e:\gamma\to\theta\) with \(\gamma<\theta\) the
cofinality, and one surjection \(\rho:\mathbb R\to\gamma\). In (3)
name both maps, so on a quasi-club
\[
                 \sup z=\sup e[\rho[w]].
\]
Indeed every ordinal of the trace is below a point of the cofinal
map in the trace and the arguments of the map in the trace are
exactly \(\rho[w]\). Apply (9) with section \(B_{\sup e[\rho[w]]}\)
of the joint target. Project the witnessing structure back to the
ordinal alphabet. This includes \(\gamma=\omega\), when \(\sup z\)
is \(\theta\) almost everywhere.

For the second case, for each \(\xi<\omega_1\) take the unique
\(\mu_\theta\)-large side of
\(\{\delta:(\delta,\xi)\in B\}\). Intersect these sides. On the
resulting large set \(S\) all sections \(B_\delta\) are the same
set \(E\). If \(\nu_\theta=\mu_\theta\), force \(s(z)\in S\)
and intersect with the quasi-club given by (8) for \(E\) or its
complement. The converse follows by ignoring order type. For the
cofinality claim, in \(V\) use a continuous increasing cofinal map
from the regular cofinality into \(\theta\). On an ambient club
the supremum is the image of the supremum of the index trace, by
the same closure argument. The pulled-back sets may be external. Each
contains an ambient \(\omega\)-club by the closure argument for (5), and
their intersection still does by regularity in \(V\). The argument
with constant sections applies verbatim at the other cardinals stated.
\(\square\)

### What remains for arbitrary games

In the regular case (6) at \(\theta\) remains an obligation. If
\(\omega_1\)-indexed completeness is unavailable, the constant
section argument also needs a replacement. Proposition 11 settles
the code issue for both statistics, independently of these gaps.

Even equality for the joint projection would leave a different test
for arbitrary range games. For instance the fine set \(0\in z\)
contains no large cylinder in the two statistics. Removing the
least element of an infinite set containing 0 preserves both
statistics. More substantially, II can force \(z\cap\omega_1\) to
be an ordinal by storing enumerations of the predecessors of each
countable ordinal seen and dovetailing them. No ordinary internal
strategy on \(\lambda\ge\omega_1\) does this. From each opening
\(0<\alpha<\omega_1\) close under the strategy, obtaining a
uniformly enumerated countable set containing \(\alpha\). I can
enumerate that set against the strategy, so it contains every
predecessor of \(\alpha\). First indices would then code a well-order
of type \(\alpha\) by a real uniformly in \(\alpha\). This would
inject \(\omega_1\) into the reals. Each digit is constant on a
member of \(K\), so countable completeness of \(K\) makes the whole
code constant on a large set. In particular even this quasi-club
cannot be witnessed using well-orderable states, which would allow
least choices.

For arbitrary payoffs on a regular well-ordered alphabet, Theorem
3.2 of *Determinacy beyond the continuum* assumes AD, an ultrafilter
**on the countable subsets** given by the internal club game, and
full elementarity of the associated generic ultrapower. Its proof
uses Łoś first for the local winning strategy and then for the dense
sets certifying local comeagerness in the Banach–Mazur argument.
Here the first filter hypothesis is equivalent to \(F_\lambda=
U_\lambda\) by inclusion. Corollary 7.1 allows selection for fixed
payoffs on the identity alphabet in place of the generic hypothesis.
Proposition 11 supplies both selections for its specified class.
For an arbitrary payoff the comparison table need not determine
membership and the cut matrix no longer specifies the game. Neither
the full filter equality nor the general selector has been obtained
by this argument. Failure of ordinary strategies does not refute
either or TA with unrestricted states.

### Theorem 15. A selection game on the same alphabet

For an infinite cardinal \(\lambda\), consider internal assignments
\[
             z\longmapsto {\cal W}(z)\subseteq{\cal P}(z^{<\omega})
\]
with \({\cal W}(z)\ne\varnothing\) for \(U_\lambda\)-almost all
\(z\). In the following game I and II still play single ordinals
below \(\lambda\). Write \(z\) for the final range of both sides.
II must enumerate, on designated turns, the words of some
\(R\in{\cal W}(z)\), with repetitions and blanks allowed.

Use a fixed schedule of II's turns with infinitely many free turns
and infinitely many slots of each finite length \(k\). A slot takes
\(k+1\) turns of II. Use the first as a flag, zero for blank and
one for listing the word formed by the next \(k\) letters. All other
flags lose. All letters, even fillers and flags, count toward \(z\).
Thus the relation is read by positive listings, each completed at
a finite stage.

The following are equivalent.

1. Every game on \(\lambda\) in \(N\) has an internal nondeterministic
   winner, with arbitrary states.
2. For every such assignment II has an internal nondeterministic win
   in this selection game.

Moreover, **identity selection** for all games on \(\lambda\) is
equivalent to this separate statement. For every such assignment
there is an internal function of \(g\) selecting a member of
\({\cal W}(\operatorname{ran}g)\) on comeagerly many enumerations
of almost every \(z\). Output relations are coded using indices of
\(g\). This last statement asks for a function, with no requirement
to list its output during play.

**Proof.** On each good countable alphabet containing 0 and 1,
II has an ordinary win. Enumerate the whole alphabet on free turns
and list one permitted relation on the other turns. This argument
is for one alphabet at a time. Thus the external winner is II by
Theorem 1. This proves necessity in the first equivalence since
an internal win can be resolved externally. For necessity in the
second assertion use the selected local II strategy against I
playing \(g\). The range is then exactly \(\operatorname{ran}g\).
The resulting list gives the requested relation.

For the converse in both assertions, fix a game and its externally
winning player \(i\). Use as \({\cal W}(z)\) all graphs of ordinary
local wins for \(i\), coding an entry by the history followed by the
answer. Theorem 1 gives the required domain. A function selecting
such graphs immediately gives identity selection.

For the strategic version simulate the winning II multifunction
on the side. At each decision of \(i\), send the letters of the
current history as successive I moves, then send zeros until the
list contains an entry for that history. Always run at least one
round. Use the answer and retain the simulation. The wait must
finish on every continuation. Otherwise DC gives a complete
auxiliary play with this history on its alphabet but no answer
for it, contrary to totality of the enumerated graph. Allow every
such finite simulation as a transition, starting afresh at the
first decision and totalizing irrelevant inputs. Every resulting
complete play lies on the final auxiliary alphabet and follows
the **one** graph enumerated there. This proves sufficiency without
selecting a family of strategies. \(\square\)

The empty-relation requirement \({\cal W}(z)=\{\varnothing\}\)
on a prescribed large set and \({\cal W}(z)=\varnothing\) elsewhere
already tests full quasi-club equality, up to the harmless coding
turns. Indeed a win gives the club target. Conversely run its club
strategy on the side, feeding all I letters and all blank fillers
as challenges and dovetailing all replies on free turns, so that
the two ranges agree. The additional content of Theorem 15 is
the ability to commit to entries of the relation as play proceeds.

### Corollary 16. An ordinal test for identity selection

In \(N\) let \(L_\lambda\) be the order type of functions
\(b:[\lambda]^{\leq\omega}\to\omega_1\) modulo \(U_\lambda\),
ordered by strict inequality almost everywhere. This is a
well-order by countable completeness and DC. Then
\[
 L_\lambda\geq\lambda^+,\qquad
 L_\lambda=\lambda^+\quad\Longleftrightarrow\quad
 \begin{gathered}
 \text{every such }b\text{ has a real well-order code for }b(\operatorname{ran}g)\\
 \text{selected internally on comeagerly many enumerations}\\
 \text{of almost every countable alphabet.}
 \end{gathered}
\]
In particular identity selection for all games implies the equality.

**Proof.** For each \(\alpha<\lambda^+\) separately fix an
injection \(e:\alpha\to\lambda\). The function
\(z\mapsto\operatorname{ot}(e^{-1}[z])\) represents rank \(\alpha\).
Indeed each strictly smaller value gives the position of a unique
element of \(e^{-1}[z]\). Its image under \(e\) presses down to a
constant by normality, and the functions from proper initial
segments of \(e\) are strictly ordered by fineness. These exhaust
the predecessors. The function itself has a code from \(g\) by
the induced comparison on first indices. This proves the lower
bound and sufficiency of the equality for ordinal codes.

Conversely, from a selected code list its elements' ranks, as in
Lemma 12. For any one \(b\) every predecessor \(c\) equals entry
\(n\) on a comeager part of some cone for almost every \(z\),
with one common stem and \(n\), by exactly the countable cover
and pressing down argument of that lemma. Its proof only requires
success on comeagerly many enumerations. Two distinct predecessor
classes cannot use the same pair. Taking least pairs embeds the
predecessors into \(\lambda^{<\omega}\times\omega\), so the rank
of \(b\) is below \(\lambda^+\). Finally apply Theorem 15 to the
families coding well-orders of type \(b(z)\) on subsets of
\(\omega\), coding the field and the ordering by words of lengths
one and two. Almost every \(z\) contains \(\omega\). \(\square\)

This isolates a consequence of the selector hypothesis using only
ordinal-valued functions. Compare the computation of the image
of \(\omega_1\) in Mohammadpour–Sargsyan, Theorem 3.22, with their
different domain, uniformization and regularity hypotheses. Here
even a failure of the rank equality would obstruct **identity**
selection only. Theorem 15 allows much larger states.

## Open question. Internal determinacy

Do both requirements of Theorem 8 hold? On \(\theta\), can (6)
be proved for every supremum target when \(\theta\) is regular in
\(N\)? For arbitrary games on that alphabet the exact test is
Theorem 15. Corollary 16 tests only the ordinal part of identity
selection. The general club problem is to obtain
(3) for general members of \(U_{C_\eta}\)
beyond the real-surjective case. For selection, seek the table of
Lemma 5 in \(N\), possibly on a larger canonical alphabet. For
\(\mathcal P(\mathbb R)^N\) the stronger question asks for the
identity alphabet and arbitrary payoffs, beyond (4). Proposition 8.1 excludes direct
descent of the collapse table in general. Extracting a replacement
with internal states from the tower remains open. No bounded-state version of
general TA, novelty claim or independent proof review is asserted.
