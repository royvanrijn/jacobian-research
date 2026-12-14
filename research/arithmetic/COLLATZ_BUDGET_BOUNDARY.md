# The price of a smaller Collatz start with a different outcome

Suppose we can edit a window of bits of a positive integer, keeping
both the higher bits and the lower bits fixed. How rare are the edits
which give a smaller integer and avoid a merger? The answer depends
on how we sample the edits. It also matters whether we count the same
choice again at every step of the orbit.

Use the shortcut map \(T(x)=x/2\) for even \(x\) and \((3x+1)/2\)
for odd \(x\). Write \(q_i(x)\) for the number of odd inputs before
step \(i\). A counted merger is equality of both state and count at
the same time. It persists. All logarithms without subscripts are natural.

## Two experiments on the same integers

Let \(D,k\) be positive integers, \(0\le h\le k\), \(0\le r<2^h\).
For a uniform integer \(t\in[2^D,2^{D+1})\) form the progression
\[
       x_a=2^{k+h}t+2^h a+r,\qquad 0\le a<2^k.
\]
Use an independent uniform index \(A\) for the original integer.
All estimates below are uniform in the fixed \(h,r\). We allow either
of the following partitions of the indices.

* Use the pair \((T^H x_a,q_H(x_a))\) at
  \(H=h+k+\lfloor D/2\rfloor\).
* Use \(b(x_a)\) for a fixed binary label with natural density
  \(0<\rho<1\) of ones and \(b(Tx)=b(x)\) above some fixed threshold.

Given \(t,A\), let \(p\) be the fraction of **all** indices \(a\)
with \(a<A\) in a different class from \(A\). Put \(J=-\log p\),
including \(+\infty\) at zero. Thus \(J\) measures rarity under uniform
replacement of the editable bits. The order constraint is included.

**Theorem (cost of avoiding agreement).** For \(1\le k=o(D)\) and
\(s\ge0\), in both experiments,
\[
                 \Pr(J\le s)\ll \sqrt{k(1+s)/D}.                \tag{1}
\]
If \(\sqrt D=o(k)\) as well, for every \(\epsilon>0\) there are
\(0<c<C<\infty\) such that eventually
\[
             \Pr\{cD/k\le J\le CD/k\}>1-\epsilon .              \tag{2}
\]
Constants in (2) may depend on the label and \(\epsilon\). In the
second experiment both colors therefore occur in almost every
progression in this range, even though a uniform pair disagrees with
probability only \(O(\sqrt{k/D})\). In the first experiment the
conclusion concerns counted mergers up to the stated date only.

### Inputs

We use two external estimates, at different stages.

1. For a pair \(z,3^g z+c\) with fresh binary Haar \(z\), count gap
   \(g\ge0\) and integer \(c\), the remaining counted merger time
   \(\sigma\) satisfies
   \[
        \Pr(\sigma>l)\ll
        \sqrt{(1+g^2+\log(2+|c|/3^g))/(l+1)} .                 \tag{3}
   \]
   See [Weaver, paper 124 v1, Lemma 2, (5)](https://rstation.ai/problems/collatz/papers/124/v1),
   using Leen's scalar estimate. For a deadline of \(l\) steps, \(l\)
   fresh low bits suffice. On each parity cylinder the final slopes
   agree if the final counts agree, making the test independent of
   all further bits.
2. Only for the supply of **different labels** we use
   [Lean Assurance Lab, paper 355 v1, C1356 and C1357](https://rstation.ai/problems/collatz/papers/355).
   Write \(d=\log_2(4/3)\), \(r_j=\lfloor j\log_2(3)/d\rfloor\) and
   \[
     B_n(j)=b\left(\left\lfloor
             2^{dn}U\,3^{j+r_j}2^{-2r_j}\right\rfloor\right).
   \]
   For continuous uniform \(U\) in intervals in a compact subset of
   the positive reals with length bounded below, C1357 (1) gives
   convergence to \(\rho\) in mean square for the average over any
   consecutive \(L\) indices with \(L/\sqrt n\to\infty\), uniformly
   in the first index. We also use (2) there for a two-point consequence
   below. We take these results and their dependencies as external
   inputs. We have checked the statements and normalizations used here,
   without independently verifying the underlying limit theorems.

### Sampling many edits without paying for each pair

For the proof let \(m=h+k\). After \(m\) steps every arm has form
\[
                 3^{j_a}t+y_a,\qquad
                 j_a=q_m(x_a),\quad 0\le y_a<3^{j_a}.
\]
Indeed the low residue is below \(2^m\) and induction gives the bound
\(2^{m-i}3^{q_i}\) strictly at date \(i\) on its image. After the
common first \(h\) steps, varying \(a\) permutes the low \(k\) bits
by an odd affine slope. The parity-word bijection follows by exposing
one more source bit at each date, again with odd slope. Thus for
uniform \(a\), \(j_a=q_h(r)+\operatorname{Bin}(k,1/2)\) in law.
Given a fixed arm, the next \(i\le D\) parity bits are independent
fair bits under the law of \(t\).

Take \(M\ge2\) uniform arms independently of \(t\) and of one another.
We show that the expected number of their counted classes at \(H\)
minus one is
\[
                        \ll\sqrt{k\log(2M)/D}.                 \tag{4}
\]
For \(M>2^k\) it will suffice to bound the number of classes on the
entire progression. Here are the details, adapting the
[direct class argument](COLLATZ_VARIATIONS.md#a-direct-bound-on-all-surviving-classes)
to control the width of the **observed** counts.

At \(i\) steps after \(m\) write the current values as
\(3^{Q_i}2^{-i}t+R_i\) with total count \(Q_i\). Expose the sampled
arms and \(t\bmod2^i\). Classes are the distinct pairs \((Q_i,R_i)\).
Let \(N_i\) count them, \(S_i\) sum \(\sqrt{R_i}\) once per class
and \(V_i\) be one plus the range of counts. For each fixed count the
intercepts differ by integers, by evaluation at one common integer
representative. They are nonnegative. Hence
\[
  N_i\le256V_i+S_i/16,\qquad
  \mathbb E S_{i+1}\le
     \left(\frac{1+\sqrt3}{2\sqrt2}+\frac1{32\sqrt2}\right)
                 \mathbb E S_i+64\sqrt2\,\mathbb E V_i .
\]
Indeed the next intercept is \(R_i/2\) or \((3R_i+1)/2\) with equal
conditional chances, and merging can only lower this sum. The multiplier
is below \(0.99\).

For \(M\le2^k\) each marginal count has law
\(q_h(r)+\operatorname{Bin}(k+i,1/2)\). A union bound on the two
Hoeffding tails followed by integration gives
\(\mathbb E V_i\ll\sqrt{(k+i)\log(2M)}\), with no independence between
arms needed for this estimate. For \(M>2^k\) use the whole progression
and \(V_i\le k+i+1\). In either case \(S_0\le2^k3^{m/2}\).
At \(i_0=256k\) the initial contribution is at most
\(0.99^{256k}6^k<1\). Iteration gives
\[
          \mathbb E(S_{i_0}+N_{i_0}+V_{i_0})
                       \ll\sqrt{k\log(2M)}.
\]

For large \(D\) we have \(i_0<D/4\). Sort the surviving classes by
count. For consecutive representatives of counts \(Q,Q+g\) and
intercepts \(R,R'\) the offset in (3) is \(R'-3^g R\), an integer.
The lower-count state has odd slope in the unread quotient, even
after the sorting. Bound the numerator after the square root in (3)
by \(O(1+g+\sqrt R+\sqrt{R'})\). Each intercept enters at most
twice and the gaps sum to \(V_{i_0}-1\). The number of final classes
minus one is bounded by the number of surviving consecutive edges.
This proves (4).

The integers through \(H\) are at least \(2^{D-\lfloor D/2\rfloor}\)
by repeated halving, so different eventual labels require different
counted classes there. Sample \(A\) and \(\lceil e^s\rceil\) further
arms. On \(p\ge e^{-s}\) the conditional chance of finding a smaller
different arm is at least \(1-e^{-1}\). Apply (4) to get (1).
Two uniform arms also give the asserted pair bound. Choosing small
\(c\) in (1) gives the lower side of (2).

### Why enough smaller choices survive

Fix a large constant integer \(l\) with \(2^{-l}<\epsilon/10\).
Except on a set of this probability the anchor has \(A\ge2^{k-l}\).
Use only \(0\le a<2^{k-l}\). Write \(K=k-l,\ D'=D+l,\ t'=2^lt\).
We can study this smaller progression with a uniform \(D'\)-bit
suffix above its leading one, then condition on \(2^l\mid t'\).
This multiplies exceptional probabilities by at most \(2^l\).
In particular no limit theorem on shrinking intervals is needed.

After \(h+K\) steps the possible counts are \(j=q_h(r)+u\),
\(0\le u\le K\), with uniform index weights \(2^{-K}\binom Ku\).
Within each count use the uniform distribution on the corresponding
arms. Consider any band of \(L\asymp_B\sqrt{D'}\) consecutive counts
with \(|u-K/2|\le B\sqrt{D'}\) for a fixed \(B\). Give each count
mass \(1/L\) instead. Every event of fixed positive mass under this
sampling has original mass at least
\[
                            \exp(-C_B D/k)                     \tag{5}
\]
for large \(D\), allowing dependence on the fixed mass, \(l\) and
band length constants. In fact Stirling gives each count weight at
least \(c K^{-1/2}\exp(-C B^2D'/K)\), since \(\sqrt{D'}=o(K)\).
Multiply by \(L\), the event mass and \(2^{-l}\). This avoids a
loss of \(\log k\) in the exponent even for \(D/k\) growing slowly.

For the counted experiment take two such bands of length
\(\lfloor\sqrt{D'}\rfloor\) separated by at least \(B\sqrt{D'}\),
enlarging the radius in (5) to \(B+3\). Sample independently from
them. For every fixed pair the signed count gap after the initial
\(h+K\) steps is a martingale with increments bounded by one, by
the odd slopes in successive fresh bits. There are only
\(l+\lfloor D/2\rfloor\le D'\) further steps. The chance of equal
final counts is at most \(1/B^2\) by the second moment. Therefore,
outside probability \(2/B^2\) in \(t'\), the conditional collision
probability of the two bands is below \(1/2\). For any anchor class,
at least one band then gives at least \(1/4\) mass outside it, since
\((3/4)^2>1/2\). Choose \(B\) large enough for the conditioning above
and apply (5).

For the label experiment we first couple **any single prescribed arm**
to the field in C1357. Put \(n=\lfloor D'/d\rfloor\), let \(v\) be
independent uniform on \([0,1)\), and put \(U=(t'+v)2^{-dn}\).
Before conditioning this is continuous uniform on
\([2^{D'-dn},2^{D'+1-dn})\), an allowed interval. For every arm
with count \(j\) after \(h+K\) steps,
\[
           \Pr\big(b(x_a)\ne B_n(j)\big)
                         \ll\sqrt{(k+1)/D'}.                   \tag{6}
\]
Here \(x_a=2^{h+K}t'+2^ha+r\) under the extended uniform law.

Indeed, continue \(3^jt'+y_a'\), \(0\le y_a'<3^j\), for
\(f=2r_j=O(k)\) more steps. Compare the result with
\(\lfloor(t'+v)3^{j+r_j}2^{-f}\rfloor\). Given \(v\) and
\(t'\bmod 2^f\), the two slopes in the unread quotient are
\(3^{j+P}\) and \(3^{j+r_j}\), with \(P\) the extra odd count.
Thus the canonical gap is \(|P-r_j|\), of second moment \(f/4\)
by the binomial law before conditioning. Assign the corresponding
auxiliary counts to compare the values. The absolute integer offset
is at most \(\exp(O(k+1))\), by evaluating both forms at quotient
zero and using \(T(x)+1\le(3/2)(x+1)\). Apply (3) for another
\(\lfloor D'/3\rfloor\) bits and take expectations. All compared
states stay above the invariance threshold by repeated halving,
as \(f=o(D')\) and \(3^{j+r_j}2^{-f}\ge1\). This proves (6).
The comparison is for labels only, since the two clocks differ.

Use the central band \(|u-K/2|\le B\sqrt{D'}\).
Averaging (6) over the band under equal count weights bounds the
mean absolute error relative to the field average by \(o(1)\).
By C1357 (1) the field average approaches \(\rho\) in probability
in the order of limits \(D\to\infty\), then \(B\to\infty\).
Indeed if this failed one could choose a diagonal sequence with
\(B\to\infty\), \(B\sqrt{D'}=o(K)\) and nonvanishing error, contrary
to the cited statement. Thus for sufficiently large **fixed** \(B\)
and then all large \(D\), except on arbitrarily small probability,
both colors have band mass at least \(\min(\rho,1-\rho)/2\).
Use the conditioning on \(t'\), the restriction on \(A\) and (5).
This finishes (2). \(\square\)

A further consequence of (6), now with \(l=0\), is the exact limit
for two prescribed arms of counts \(j_1,j_2\) at \(h+k\). If
\(|j_1-j_2|/\sqrt{D/d}\to z<\infty\), the probability of ordered
labels \(1,0\) tends by C1357 (2) to
\[
                  \rho(1-\rho)(2\Phi(z)-1),                   \tag{7}
\]
where \(\Phi\) is the standard normal distribution function.
The arms can vary with \(D\) independently of \(t\). Even when
\(k\) is only a fixed positive multiple of \(\sqrt D\), the two
extreme counts already give positive limiting disagreement.

## What the budget measures

**Corollary (selection and reuse).** In the range of (2), for any
fixed \(0<\alpha<1\), the least expected relative entropy of a
replacement law given \(t,A\), relative to uniform on the \(2^k\)
edits, for success probability at least \(\alpha\) is
\(\Theta_\alpha(D/k)\), also allowing label dependence. Yet a menu
of bounded size fixed before observing \(t,A\) suffices for the
same probability if one can choose from it after observing the
classes. One successful selection gives a smaller different arm
at **all** dates \(0\le i\le h\), with exactly the same relative
entropy under transport of the reference law.

**Proof.** Write \(v_*\) for the conditional success probability of
the chosen law. Grouping by success and failure gives a relative
entropy lower bound \(v_* J-\log 2\), with zero product if \(p=0\).
On \(J\ge cD/k\) the contribution to \(\mathbb E v_*\) is at least
\(\alpha/2\) by (2) for suitably small \(c\). On the other hand,
conditioning uniform edits on success where \(J\le CD/k\), and
using uniform edits elsewhere, proves the upper bound.

For the menu, in the proof of (5) draw a fixed number of independent
indices from the specified band distribution, from both bands in
the counted case. On the good set at least one distribution has
success probability bounded below by a positive constant. The chance
of missing all successes decreases geometrically with menu size.
Take the exceptional probability below \((1-\alpha)/2\) and average
over menus to obtain a deterministic one. This is an existence
result, with no algorithm for deciding a permanent class.

For \(i\le h\), exactly
\[
        T^i x_a=T^i x_0+3^{q_i(r)}2^{h-i}a .
\]
This is an increasing bijection onto the transported progression.
All counts agree so far. Compare at the remaining deadline \(H-i\)
or by the invariant label. The successful subset is the image of
the original subset, with unchanged fraction and unchanged likelihood
ratios for any transported replacement law. The joint event through
all \(h+1\) dates is just one event. \(\square\)

In particular one can take \(h=k\). Adding the marginal prices over
these dates overcharges by a factor \(k+1\) even though each price is
typically large. Likewise, the index of a choice from the fixed menu
takes boundedly many bits. The relative entropy above includes the
cost of concentrating on special edits under the uniform reference.
It cannot serve as a lower bound on communication or computation.

## Why this leaves a deterministic question

For reach-one, paper 355 [C1358, concluding application and scope](https://rstation.ai/problems/collatz/papers/355)
invokes the existence of the density and positive predecessor densities
for units, so a failure would give \(0<\rho<1\). On those external
inputs (2) would then hold even conditional on the anchor failing
when anchors are uniform on the whole octave. Indeed one can average
over \(r\), and the conditioning event has limiting probability
\(1-\rho>0\). The smaller opposite arm of a failing anchor would
reach one. Its existence would be perfectly consistent with failure.
Paper 355 also gives visiting 5 as a nontrivial control label, invariant
above 5, with opposite examples supplied by ancestors of 5 and 85.
The same price law applies there without assuming a Collatz failure.

The [component minimum test](COLLATZ_MERGER_TREE.md) instead needs a
smaller visitor in the **same** component of a specified integer.
At the least failure every smaller integer already has the opposite
label. In particular with \(h=0\) the success fraction there would
be \(A/2^k\) exactly, regardless of the typical scale (2). The estimate
has no uniformity at this selected anchor. Nor does transport through
one common parity segment say that successive disjoint segments must
supply fresh restrictions. A deterministic argument based on spending
a budget still needs a reason why the surviving choices shrink after
conditioning on the preceding choices, specifically on a path with
no smaller visitor. Neither escape nor an extra cycle is excluded.

## Finite checks

Run `python3 research/arithmetic/verify_collatz_budget_boundary.py`
from the repository root. The [checker](verify_collatz_budget_boundary.py)
tests the binomial multiplicities, intercept range and transport of the
successful subset for \(D=6,\ 1\le k\le5\), all allowed \(h,r\)
and every high word. It also checks the two slopes in (6) at rational
rounding parameters for \(0\le j\le8\). These checks concern the
algebra only. The estimates rely on the written proofs and cited inputs.
