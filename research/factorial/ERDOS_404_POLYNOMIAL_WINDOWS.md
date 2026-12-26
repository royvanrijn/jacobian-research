# Matched factorial frequencies in polynomial windows

At \(p=257\) consider the binary lifting problem at a **prescribed**
multiple of \(p^r\). The following bounds use no random choice of
that multiple.

* Unconditionally, the logarithmic cost of the scalar sliding tests
  on \(W\) sites is at most \(W^{2/3+o(1)}\). The same exponent bounds
  the number of digits left unpaid in each of four disjoint families
  of binary factorial sums.
* With earlier all-divisible binary covers in the polynomial schedule
  below, every prescribed interior label costs at most
  \(W^{2/3+o(1)}\) in negative log normalized probability.
* At a missed target, \(\gg_p W^{1/3}\) distinct frequency prefixes
  would survive matching with that energy budget. On all except
  \(o(W)\) digits of interior jumps, at least \(W^{1/2-o(1)}\)
  different unit states would predict the **same actual new boundary
  digits**. These last states may be signed combinations. Only the
  original paths are required to carry matched mass.

The distinction between counting boundary digits and counting
frequencies matters twice. At a jump inside a short test one must
allow both strings to change. In the final prediction one must put
states of possibly different orders at a common precision before
comparing their predictions.

## The cost of the largest jump in a short test

Use \(J(n)=v_p(n!)\), and the [eight templates and full binary law](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#the-finite-third-coordinate)
\(\rho\). In each layer of \(p\) consecutive sites starting at a
multiple of \(p\), choose the mixed Taylor label uniformly for
each of the eight 29-site templates and a uniform binary witness
of that label. Take fair bits elsewhere, with all these choices
independent. In a single-template test use just that template on
each layer. For its sum \(V\) in units of the first factorial put
\[
 C_l=p^l\Pr(V=V'\bmod p^l),\qquad Z_l=C_l-C_{l-1}
      =\sum_{\alpha\bmod p^l,\ p\nmid\alpha}
             |\mathbb E e(\alpha V/p^l)|^2,
 \qquad e(x)=\exp(2\pi i x).
\]
Here \(V'\) is an independent copy. Write \(Z_l(n)\) for the test
starting at \(n\), keeping just the layers through the first end
at which the cumulative jump reaches \(l\).

The [Davis tail estimate, Section 2, equation (2)](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/)
averages a derivative constraint on a bounded jump profile for
\(k>8(B+1)\). Here the jumps can be comparable to the test length.
We use the [two simultaneous lifts (6)–(8)](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#adding-a-block-to-a-prescribed-suffix)
on either side of one large jump. We count over the positions
inside a given window, which is why the estimate holds at a fixed
start.

**Proposition (Sliding cost with one large jump).**
Take \(W=p^a\), a layer-aligned interval \([A,B)\) of length
at most \(pW\), and jumps \(v_p(Y)\le 2a\) at layer ends in
\((A,B]\). Put
\[
           L(a)=(1+a)^{99/100}\log^3(2+a).
\]
There are costs \(b_t\in[0,1]\) on digits \(1\le t\le J(B)-J(A)\)
with
\[
              \sum_t b_t\le p^{2a/3+O_p(L(a))}.                 \tag{1}
\]
On every aligned subinterval the costs dominate the clipped
relative increments \(\min(1,Z_i/C_{i-1})\) for each of the
eight templates beyond its first \(a\) digits, indexing \(t\)
in the ambient interval. Consequently the same right side
bounds \(\log_p C_d\) at the full precision \(d\) of each subinterval,
up to a constant factor.

**Proof.** Write \(e_n=J(n)-J(A)\). Charge one on the first \(a\)
digits. For \(t>a\) take the first layer start \(n\) (allowing
\(B\)) with \(e_n\ge t-a\). If \(e_n\ge t\), charge one. These
digits lie at jumps larger than \(a\), costing \(O_p(a)\) in
all by their spacing. Otherwise
\[
                   a-v_p(n)<l=t-e_n\le a .
\]
Use the sum of the eight \(Z_l(n)\) clipped at one. This works
by the [relative increment lemma](ERDOS_404_SLIDING_LEVELS.md#one-cut-for-each-fourier-level),
since for any subinterval where the digit lies past its first
\(a\) digits this cut lies inside it. Also \(C_i/C_{i-1}\le p\),
which gives the logarithmic assertion.

Write \(Y\) for the final layer end of the short test, and \(i\)
for the number of digits consumed from the jump there.
Let \(j=\lceil\log_p(2ap)\rceil+1\). There are at most \(a\)
layers, so among \(n,n+p,\ldots,Y\) at most one valuation can
exceed \(j\). Denote it by \(g\) when present. Fix a profile by
specifying \(n\bmod p^{j+1}\), the number of layers, \(l,i\),
and the value and position of \(g\) if present. There are only
polynomially many profiles in \(a\). Each pair \((n,l)\)
accounts for at most one digit. A profile containing \(g\)
therefore costs trivially \(O_p(1+p^{a-g})\), by spacing and
clipping.

For another bound, sum \(Z_l(n)\) over the **distinct** starts
modulo \(p^l\) in this profile. Use the actual pair of residues
of the start and the unit numerator, reading the layers from the
right. At a suffix of precision \(u\) we use its local start and
local numerator modulo \(p^u\). Prepending a block of valuation
\(d\) gives at most \(p^{2d}\) choices. Indeed for each of at
most \(p^d\) longer start residues \(n'\) the numerator satisfies
\[
        \alpha B(n')/p^d=\beta\bmod p^u,\qquad
                  B(X)=\prod_{i=1}^{x}(X+i),                     \tag{2}
\]
where \(x\) is the added length and \(\beta\) is the incoming
numerator. There are \(p^d\) lifts when the valuation is \(d\).
The amplitude factors into the suffix amplitude and the new
block amplitude. Intermediate states are determined by the final
pair.

For a run of jumps at most \(j\), the total multiplicative cost
in this nonnegative sum of squares is at most \(p^{O_p(L(a))}\).
To see this, if \(u<4j\), first add layers trivially until
\(u\ge4j\) or the run ends, at cost \(p^{O(j)}\). Then take
maximal blocks of valuation \(d\le u/2\). The sum of new squared
amplitudes over both lifts in (2), for each incoming pair, is
at most
\[
                 p^{O_p(j+(1+pd)^{99/100}\log^3(2+pd))}
\]
by the joint collision and two-lift estimates cited above.
Their proof only requires \(u\ge4j\) for this block, since the
block jumps are fixed on the incoming residue and \(2d\le u\).
The left endpoint itself can have a larger valuation. It is
excluded from \(B\). For all blocks except possibly the last,
\(d>u/2-j\ge u/4\). Thus the starting precisions grow
geometrically and the logarithmic costs sum to \(O_p(L(a))\).
One may discard the profile restrictions when bounding a block
sum, since every summand is nonnegative.

Start with the last layer. There are at most \(p^i\) numerators
and just one start modulo \(p^i\), since \(p^i\mid Y\).
Multiply the resulting bound by \(O_p(p^{a-l})\) for repetitions
of the start in the actual interval. Apart from the common
factor \(p^{O_p(L(a))}\), the following bounds result.

| Position of valuation \(g>j\) | Cost for the profile | Reason |
| --- | ---: | --- |
| Absent | \(1\) | \(i,a-l\le j\) |
| Initial start \(n\) | \(p^g\) | Only the repetition count can be large |
| Final jump at \(Y\) | \(p^i\le p^g\) | Only the initial numerator count can be large |
| Strictly inside | \(p^{2g}\) | Use (2) trivially at that jump between two short-jump runs |

In particular the inner case does not assume that the unit
\(B(n')/p^g\) was already known. Taking the better bound with
the spacing estimate costs at most \(O_p(p^{2a/3})\) before the
common factor, since \(\min(2g,a-g)\le2a/3\) for \(g\le a\)
and spacing costs \(O_p(1)\) above \(a\). Sum over the profiles
and templates to obtain (1).

**Corollary (A smaller set of unpaid positions).**
Four disjoint sets of tail sites each allow every prescription
of base-\(p\) digits off one fixed set \(E\), even after a fixed
translation, with
\[
               |E\cap[0,m)|\le m^{2/3+o(1)}.
\]
Every \(p\)-adic integer is representable with \(1!\) included,
binary choices outside a fixed set with at most \(X^{2/3+o(1)}\)
sites through \(X\), and nonnegative integral multiplicities
\(O_p(\log(n+2))\) on that set.

Indeed use (1) on \([p^a,p^{a+1})\) and pair the templates as in
[the four-support proof](ERDOS_404_SLIDING_LEVELS.md#four-disjoint-supports-of-full-dimension).
Charge whole layers of cost above \(1/8\), then the first \(a\)
digits or fewer in each maximal greedy block of cost at most
\(1/8\) in the remaining runs. For each template the final
normalized collision divided by that at the charged prefix
is at most \(\exp(1/8)<2\). Thus some fixed lower label has
more than half the upper group by the conditional collision
identity there. The two labels in a pair buy the whole upper
group by intersection. Use one witness per upper value and
account for its fixed lower part before choosing the digits.
There are \(O(1+\sum b_t)\) charges including block starts.
Even rounding each charge up through its last jump costs only
\(O(a+1)\) digits per charge. Summing the bounds gives the
stated exponent since \(J(n)\asymp_p n\). The [same correction
argument](ERDOS_404_SLIDING_LEVELS.md#a-sparse-relaxation-that-covers-every-target)
uses \(pj\) sites at each affected jump of size \(j\), with
total multiplicity \(O_p(\log(n+2))\) per site and a fixed
initial payment. The whole-jump count gives the improved site
bound. This part uses no induction past the finite base.

## Paying actual labels with polynomial caps

For \(1\le d\le18\) use the [verified base](ERDOS_404_DEPTH18_UNIFORM.md)
with width cap \(U_d=pd\). Define
\[
 R_0=19,\quad R_{i+1}=R_i^3,\qquad
 a_i=\lceil 9\log_p R_i\rceil,\quad U_d=p^{a_i}
                   \quad(R_i\le d<R_i^3).
\]
The binary hypothesis through \(s\) requires a cover at every
positive multiple \(Z\) of \(p^d\), for each \(d\le s\), using
\(U_d\) sites immediately preceding \(Z\). In \((Z-U_d)!\)
units it must hit every label through \(J(Z-1)-J(Z-U_d)+d\)
digits. The base widths fit by [ordinary padding](ERDOS_404_INTERIOR_MASS.md#law-induction-and-scale).
For \(d\ge19\) we have
\[
              U_d\le p d^9,\qquad U_d\le p^{\lfloor d/2\rfloor}.
\]
Indeed \(9\log_p R+1\le(R-1)/2\) at 19 and the right side
increases faster thereafter. In particular every cap fits
within \(p^d\). There is no assumption here that a previous
cover for a *larger* schedule shrinks to this cap.

**Proposition (Uniform interior payment with polynomial caps).**
For an integer \(a\) sufficiently large take \(p^a\mid A\),
\(A<B\le A+p^a\), and every jump in \((A,B]\) of depth at most
\(a\). Require \(S=p^{\lceil\log_p a\rceil+2}\mid B\).
Assume just the binary hypothesis through \(a\).
For \(d=J(B)-J(A)\) and the full binary law in \(A!\) units,
\[
   \min_y p^d\Pr_\rho(V=y\bmod p^d)
               \ \ge\ p^{-p^{2a/3+O_p(L(a))}}.                   \tag{3}
\]

**Proof.** Partition into cells of \(S\) sites. The [block
likelihood lemma](ERDOS_404_INTERIOR_MASS.md#from-digit-costs-to-a-uniform-probability)
gives \(1\le H=O_p(a^{59/64}\log^2(2a))\) and normalized mass
at least \(p^{-H}/2\) for any consecutive block of cells of
total cost at most \(\epsilon=p^{-3H}/8\). The startup proof
on the first \(S/p\) sites uses only bounds on cap lengths,
safety of the cut and existence of witnesses there. These
still hold with the smaller caps. For the continuation its only
cost input is domination of the clipped relative increments
past digit \(a\), supplied by (1).

Mark cells of cost greater than \(\epsilon/2\).
At each marked end \(Y\) of depth \(j\), take the interval of
length \(\max(S,U_j)\) ending there. When the length is \(S\),
every earlier jump of depth \(l\) inside the cell has its cap
available since \(p^l\) divides the distance from the left cut.
Pay backwards to determine the disjoint covers and then forwards
to subtract the actual chosen values. When \(U_j>S\) this is a
power of \(p\) dividing \(Y\), and \(Y-A\ge p^j\) ensures it fits.
In both cases the interval has every label and one witness
suffices at a price of at most \(\max(S,U_j)=O_p(a^9)\) in
negative log base \(p\), by the mask probability in the full law.

Keep just the maximal such intervals. They are disjoint by
alignment. In all remaining runs take greedy maximal blocks of
cost at most \(\epsilon\). Two consecutive blocks in a run
together cost more than \(\epsilon\), so the total number of
pieces is \(O(1+\epsilon^{-1}\sum b_t)\), counting marks as
well. Every piece has a uniform lower bound, which multiplies
in physical order even when the target in each piece depends
on earlier masks. Since \(H=O_p(L(a))\), (1) gives (3).

## Many paths after matching at the prescribed target

Set \(R=R_i,\ a=a_i,\ R\le r<R^3,\ W=p^a,\ s=R-1\).
Thus \(r^3<W\le p r^9\). At **any** \(N>0\) divisible by \(p^r\)
put
\[
 \begin{split}
 A&=N-W,\quad w_n=n!/A!,\quad D=J(W-1),\quad F=D+r,\quad Q=p^F,\\
 h&=r-s,\quad q=p^{D+s},\quad c=\lceil a/3\rceil,\quad
 P=p^c,\quad X=N-2P,\quad b=r+J(2P-1).
 \end{split}
\]
Here \(r<P,\ b=O_p(P),\ P\asymp_p W^{1/3}\). We have
\(a\le s\) and \(U_s\le P\), since for \(i>0\),
\(a_{i-1}=\lceil a_i/3\rceil\), and \(18p\le p^2\) at \(i=0\).
For \(0<d\le W\), \(v_p(N-d)=v_p(d)\) since \(a<r\).
All interior valuations and cuts use this identity, even when
\(p^{r+1}\mid N\).

Assume the binary hypothesis through \(s\). Use \(\rho\) on
\([A,X)\) and the [uniform terminal section and spare pool](ERDOS_404_MATCHED_FREQUENCY_PATHS.md#a-pool-and-a-single-law-for-every-suffix)
on \([X,N)\). In brief, protect the caps ending at depth
\(d\ge2\) in \((X,N-P]\). Their length is bounded by
\(P\sum_{d=2}^c U_d/p^d<P/100\) using the cap inequalities.
In each unprotected layer of \([X,N-P)\) take one spare site
outside the nine ordinary anchors. The section uses none of
these \(\gg_p P\) sites. Indeed the backwards placements fit
after \(X\) or \(N-P\) as appropriate, with \(U_s\) available
on the right. Take a uniform choice of one witness per label
through \(b-h\) digits in \(X!\) units, independently of \(\rho\)
on the left. Write \(\lambda\) for the combined law, and \(Z\)
for its sum in \(A!\) units.

Fix a target \(y\bmod Q\), put \(U=q\Pr_\lambda(Z=y\bmod q)\)
and for \(b\le l\le F,\ p^h\nmid v\) define
\[
 \Phi_l(v)=U^{-1}
    \sum_{k\equiv v\bmod p^l,\ k\bmod Q}
           e(-ky/Q)\mathbb E_\lambda e(kZ/Q).
\]
The section makes \(U\) invariant under every pool shift and
(3) on \([A,X)\) makes \(U>0\). These signed quantities include
the actual match to \(y\).

**Theorem (A cube root of matched prefixes).**
If \(y\) is missed by the binary masks on \([A,N)\), there are
\(\gg_p W^{1/3}\) fine frequencies \(k\bmod Q\), distinct modulo
\(p^b\), each satisfying, simultaneously for
\(T=p^j,\ c<j\le a,\ l=r+J(T-1)\),
\[
 \sum_{n=N-T}^{N-1}\sin^2(\pi k w_n/Q)
   +\log_p^+(1/|\Phi_l(k\bmod p^l)|)
          \ \le\ p^{2j/3+O_p(L(j))}+O_p(P^2).                    \tag{4}
\]
Here \(\log_p^+(x)=\max(0,\log_p x)\). In particular the
full-window bound is \(W^{2/3+o(1)}\).

**Proof.** Choose \(K=\lfloor P/(2p)\rfloor\) pool sites.
Every pool site has order between \(p^r\) and \(p^b\) modulo
\(Q\). Erasing any \(K\) or fewer roots at level \(b\) therefore
leaves absolute mass at least \(1/V_*\) on every remaining
cut of the tree, with \(V_*=p^{bK}\), by the
[matched cut lemma](ERDOS_404_MATCHED_FREQUENCY_PATHS.md#a-tree-at-one-target).
Indeed the filter for root \(z\) uses one distinct site \(w\)
and is \((\delta_w-e(zw/Q)\delta_0)/(1-e(zw/Q))\).
All terms of its product are allowed by the same law, and the
coarse term in inversion is unchanged. This costs
\(\log_p V_*=O_p(P^2)\).

For clarity, let \(E_T(v)\) denote the energy in (4), constant
on each indicated frequency class. The interior interval
\([N-T,X)\) qualifies for (3) at scale \(j\), since its start
is divisible by \(p^j\), its jumps are bounded by \(j\), and
\(p^{\lceil\log_p j\rceil+2}\mid P\) for large \(a\).
Orthogonality on the lifts of \(v\) first imposes the match
through \(F-l\) digits. The mass of this match times \(p^{F-l}\),
divided by \(U\), is at most \(p^{p^{2j/3+O_p(L(j))}}\)
by (3) and the uniform section. Thus \(|\Phi_l(v)|\) is at
most this factor times the absolute suffix amplitude.

Write \(f_i(v)\) for the absolute amplitude of template \(i\)
on \([N-T,X)\). For fixed \(v\bmod p^b\), summing \(f_i^2\)
over lifts modulo \(p^l\) costs at most \(C_{l-b}\) there.
Indeed orthogonality leaves a collision modulo \(p^{l-b}\)
times a phase of modulus one. Hence by (1) and Hölder,
\[
       \sum_{v\bmod p^l}\prod_i f_i(v)^{1/4}
                       \le p^{b+p^{2j/3+O_p(L(j))}} .
\]
As in [the all-site argument](ERDOS_404_INTERIOR_MASS.md#the-fine-shell-at-a-prescribed-failure),
the empty mask and each singleton have probability at least
\(\delta=1/(p^3 2^{29})\) in each template. Comparing these
pairs in the squared amplitude gives exponential damping on
every template site, and the remaining fair bits do as well.
After keeping the displayed quarter powers, the remaining
amplitude is at most \(\exp(-\delta^2(E_T(v)-2P))\), charging
the entire terminal section trivially.

Consequently both sums
\(\sum|\Phi_l|^{1/4}\) and
\(\sum|\Phi_l|\exp(\delta^2(E_T-2P))\) on fine nodes are
bounded by \(\exp(B_j)\) for \(B_j=p^{2j/3+O_p(L(j))}+O_p(P)\).
Put \(z=\log(8(a+1)V_*)\). Prune at the first event
\[
 E_T>2P+(B_j+z)/\delta^2
       \quad\text{or}\quad |\Phi_l|\le\exp(-4(B_j+z)/3).
\]
The two first-removal costs together over all levels are at
most \(2a e^{-z}<1/(2V_*)\). If at most \(K\) roots survived,
erase those roots and use the first removals on the remaining
paths as a cut, contradicting the lower bound. This gives
(4) with one extension for each surviving root.

## Signed predictions at different orders

**Theorem (A square root of states predicting the same digits).**
Under the same missed-target hypothesis, let \(a\) be sufficiently
large. At a single suffix precision \(u_0=t+J(2P-1)\) with
\(s<t\le r\), there are at least \(W^{1/2-o(1)}\) distinct
unit numerators in \(X!\) units with the following property.
On \([A,X)\), except at one common set of layer ends of total
jump length \(o(W)\), each state predicts the actual next
boundary digits and its own actual numerator lift by the
[two-center test](ERDOS_404_COMMON_BOUNDARY_PREDICTIONS.md#an-integer-combination-detecting-a-difference).
All these states are signed sums of the matched paths of (4)
after reduction to one common order. The prediction uses the
incoming digits, with actual continuations at exceptional ends
supplied separately.

**Proof.** Retain
\[
       k_0=\lfloor p^{a/3-a^{199/200}}\rfloor=W^{1/3-o(1)}
\]
paths. Write \(t_i=r-v_p(k_i)\) for their individual order
parameters, \(t=\max_i t_i\), and \(m=p^{u_0}\). For
\(D_X=J(X)-J(A)\) their numerators on the common grid are
\[
         z_i=(k_i/p^{r-t})\,\frac{X!}{A!\,p^{D_X}}\pmod m.
\]
They are distinct because the \(k_i\) are distinct modulo
\(p^b\), and at least one is a unit. Each \(z_i\) has additive
order \(p^{t_i+J(2P-1)}\), much larger than \(k_0^{3/2}\).

For independent fair signs the largest atom of
\(\sum_i\sigma_i z_i\bmod m\) is \(O_p((a/k_0)^{3/2})\).
If there are at least \(5a\) different valuations, condition
on all but one sign at each of \(5a\) such valuations. The
remaining sums are distinct by the least valuation at a
difference, so the bound is \(2^{-5a}\), sufficient since
\(2^{10}>257\). Otherwise condition off a single valuation
class of size at least \(k_0/(5a)\). Divide that class and
the modulus by the common power of \(p\) and use the
[distinct-unit sign lemma](ERDOS_404_COMMON_BOUNDARY_PREDICTIONS.md#distinct-unit-frequencies-from-signs).
There is no loss of a factor \(r-s\) for choosing an order.

At each site \(n\) let \(\theta_{in}\) be the centered phase
in turns of original path \(i\) and put
\(A_n=\sum_i\theta_{in}^2\). By (4) and
\(4\|x\|^2\le\sin^2(\pi x)\),
\[
             \sum_n A_n\le k_0 p^{2a/3+O_p(L(a))}.
\]
With probability at least \(3/4\) the signed real sums at
every site have squares at most \(2\log(8W) A_n\), by the
exponential moment bound for signs and a union bound. At
least half the signs give a unit by conditioning off one unit
summand. Thus at least a quarter give both, supplying the
claimed number of states by the atom estimate.

For a layer end \(Y\in(A,X]\) of depth \(g\) use the aligned
interval of length \(L_g=p^{1+\lceil\log_p g\rceil}\) ending
there. It fits since \(L_g\le p^g\) and \(p^g\mid Y-A\).
Declare the end exceptional if
\[
         2\log(8W)\sum_{Y-L_g\le n<Y} A_n
                           \ge 1/(36p^{13}g^3).
\]
The maximal exceptional intervals are disjoint. Each has
length \(O_p(g)\), and its entire jump sum is \(g+J(L_g-1)=O_p(g)\).
Since \(g\le a\), the total jump length charged is at most
\[
       O_p(a^4\log W)\, k_0 p^{2a/3+O_p(L(a))}=o(W),              \tag{5}
\]
using \(L(a)=o(a^{199/200})\). Elsewhere the centered phases of
each retained signed sum pass the unique prediction test.
The recurrence (2) is linear in numerators for a fixed boundary,
so the actual signed continuations supply the required descendants.
At a common order all of these predictions concern the very same
new digits of \(N\). Restriction back to \(X\) keeps the states
distinct. This proves the theorem.

## Remaining issue

A sufficient contradiction would force larger total jump length
than (5) for disagreements or undefined predictions among the
indicated signed sums of matched paths. Counting distinct states
alone gives no independence of their predictions. In particular
[the deep-jump example](ERDOS_404_COMMON_BOUNDARY_PREDICTIONS.md#why-testing-only-the-deep-jumps-cannot-work)
warns against testing only well-separated jumps. The intervening
layers and the signed matches to the requested target remain
essential. The estimates are asymptotic and a proof starting
beyond nineteen also needs a finite bridge. They do not prove
\(f(1,257)=\infty\).

## Exact checks

Run from the repository root with Python 3.

    python3 research/factorial/verify_erdos404_polynomial_windows.py

The [checker](verify_erdos404_polynomial_windows.py) tests the
schedule and placement inequalities, the four profile cases on
small actual factorial intervals and the mixed-order sign argument.
Its small-prime phase tests use a separate binary law to check
the arithmetic of the transfer. The asymptotic estimates and
the eight-template inputs are justified in the proofs and their
linked sources.
