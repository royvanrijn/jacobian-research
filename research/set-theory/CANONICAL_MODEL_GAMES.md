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
  over the expanded model from a canonical set of ordinals, ordinary AD
  there, and the club measure. The tower and collapse inputs are stated
  below. Theorem 2.10 treats sets of reals. Its proof motivates the use of
  a single ground parameter for the payoff.
- [Determinacy beyond the continuum](https://math.berkeley.edu/~goldberg/Papers/DetCon.pdf)
  (same group, 26 December 2026), §§2–3 and Theorem 4.8. Theorem 3.2 uses
  AD, the internal quasi-club ultrafilter and full elementarity of its
  associated generic ultrapower. Its strategy builds auxiliary generic
  information during play. Here we build it in \(V\). Theorem 4.8 concerns
  internal nondeterministic reductions with a state bound. Our comparison
  below concerns ordinary reductions in \(V\).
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

## Open question. Internal determinacy

Can such a system of conditions be constructed in \(N\) for every
\(X,A\)? Equivalently, does \(N\) satisfy unrestricted Taranovsky
determinacy? The external strategy provides a system in \(V\) by taking
its countable restrictions. Each restriction is in \(N\), but collecting
precisely that family there would recover the whole strategy by union.

For the club game an internal nondeterministic win for II gives an
ordinary win in \(V\) by resolving choices there. Countable sequence
closure keeps the plays and state witnesses in \(N\). Closing under
the responses and scheduling all elements of a countable closed set
as I's moves shows that its outcome set belongs to \(U_X\). This gives
the inclusion of the internal quasi-club filter in \(U_X\). Equality
and the full generic elementarity used in Theorem 3.2 of the second
paper have not been established here. No bounded-state version, novelty
claim or independent proof review is asserted.
