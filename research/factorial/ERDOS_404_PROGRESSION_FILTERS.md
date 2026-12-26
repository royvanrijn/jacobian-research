# Removing structured lists of matched factorial frequencies

At \(p=257\), assume the earlier binary covers in the
[polynomial schedule](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps).
At a prescribed missed target, a short selection of the large
matched classes must have a dispersed random sum. In a nested
window of width \(W\asymp_p r^3\), at most \(W^{0.335}\) classes
suffice for a lazy sign sum with maximum atom below \(W^{-0.76}\).
Reweighting matched paths and allowing repetition strengthens
the atom bound to \(W^{-0.77}\), even after discarding all but
\(\lceil W^{0.334}\rceil\) of the sampled inputs.
This forces a **single** family of \(\gg W^{0.77}\) distinct unit
states predicting the actual new boundary digits outside a common
set of jumps of total length at most \(W^{0.995+o(1)}\).
Only the input classes need have matched mass.

The inverse Littlewood–Offord theorem is applied to **frequencies**.
The [earlier issue with the mask walk](ERDOS_404_MATCHED_RESIDUALS.md)
was an exponentially small concentration threshold. Here the
threshold is polynomial in the number of summands. Concentration
would organize the matched classes into coset progressions. A
factorial recurrence supplies enough separated interpolation
points to annihilate these progressions with legal masks.

## The cut at the prescribed target

Use the [nested window](ERDOS_404_TAYLOR_ESCAPE.md#a-necessary-list-size-at-every-divisible-boundary).
Take \(R\le r<R^3\) in the schedule starting at \(R=19\) and
iterating by cubing. Assume all-label covers for every positive
\(p^d\)-divisible boundary through \(d=R-1\), in the stated caps.
All assertions are for sufficiently large \(r\). Set
\[
 a=\lceil 3\log_p r\rceil,\quad W=p^a,\quad
 P=p^{\lceil a/3\rceil},\quad s_*=\lfloor(r/p)^{1/9}\rfloor .
\]
Thus \(r\le P<pr\). For any positive multiple \(N\) of \(p^r\),
write \(J(i)=v_p(i!)\) and
\[
 A=N-W,\quad B=N-3P,\quad X=N-2P,\quad w_n=n!/A!,\quad
 D=J(W-1),\quad Q=p^{D+r},\quad b=r+J(3P-1).
\]
If a target fails in the prescribed cap, pay up to \(A\) as in
the nested-window proof. Fix the resulting missed target \(y\)
in \(A!\) units. Use the same law \(\lambda\), uniform modulo
\(p^{D+s_*}\), and its deterministic spare pool. In the interval
\([B,X)\), every \(L\) consecutive whole layers have at least
\(L/2-O_p(a^{10})\) spare pairs at offsets 0 and 1. We need only
their first sites. Let \(G=\mathbb Z/p^b\mathbb Z\), \(e(z)=\exp(2\pi i z)\)
and \(\chi_v(x)=e(vx/Q)\) for \(v\in G\) and any sum of sites
from this interval. This is well-defined since \(p^{D+r-b}\)
divides every such weight.

Use the [matched coefficients](ERDOS_404_POSITIVE_FILTER_CUT.md#a-test-at-every-cut-of-the-same-target)
with the larger budget \(H=W^{0.66}\). Thus
\[
 \Phi(v)=\sum_{k\equiv v\bmod p^b,\ k\bmod Q}
       e(-ky/Q)\widehat\lambda(k),\qquad
 V=\{v\in G:p^{r-s_*}\nmid v,\ |\Phi(v)|>p^{-4H}\}.
\]
The cost of the law is \(W^{0.63+o(1)}\le H\). For every subset
sum \(x\) on the spare pool after the cut, failure implies
\[
          \left|1+\sum_{v\in V}\Phi(v)\chi_v(x)\right|
                      \le p^{-H}.                                   \tag{1}
\]
Indeed the other fine classes have absolute sum at most \(p^{-H}\)
by the sum of square roots bound, and the nonconstant coarse
amplitudes vanish. In particular no complex measure of mass one
on these masks, of total variation strictly below \(p^H\), can
annihilate all of \(V\). Each \(v\in V\) also has an extension
\(k_v\bmod Q\) with matched magnitude above \(p^{-12H}\) at
all cuts from \(B\) down to \(A\) and
\[
            \sum_{n\in\mathcal D}\|k_v w_n/Q\|^2\le6H\log p,         \tag{2}
\]
where \(\mathcal D\) is the independent pair of damping sites
on usable layers and \(\|z\|\) is distance to an integer.
This uses the first-small-node argument with the same increased
budget. In particular there is no averaging of \(N\) or \(y\).

## Many separated values from a sparse sequence of sites

The key estimate also applies to a frequency difference which
has lost some of its order. Use a sequence of sites
\(n_i=N-1-d_i\) in \([B,X)\), with \(d_0>\cdots>d_m\).
Assume that \(d_0-d_m\gg_p P\), and consecutive gaps are at
most \(g\), where \(1\le g\le W^{0.329}\). Assume \(k\) has
first phase \(k w_{n_0}/Q\) of exact denominator \(p^U\) with
\(U\asymp_p P\). Constants may depend on the comparison constants
for the span and order.

**Lemma (Separated subset phases).** For \(1\le l\le W\), the
sites have at least \(l\) binary subset sums \(x\) whose phases
\(kx/Q\) are pairwise separated modulo one by at least
\[
                        \delta=p^{-g(1+\log W)^4}.                   \tag{3}
\]

**Proof.** Write \(x_i\) for the centered representative of
\(k w_{n_i}/Q\), with vector \(\mathbf x=(x_i)\). Apply the
[irregular Taylor recurrence](ERDOS_404_TAYLOR_ESCAPE.md#an-integer-test-on-irregular-observations)
with \(h=\lceil U/r\rceil=O_p(1)\). Its cofactor matrix \(R_*\)
has one row per consecutive \(h+1\) observations. Both end entries
of each row are nonzero and the matrix satisfies
\[
 R_*\mathbf x\in\mathbb Z^{m+1-h},\qquad
 |(R_*)_{ij}|\le C=h!(1+d_0)^{h^2 g}=p^{O_p(g\log W)}.             \tag{4}
\]
This follows by multiplying each polynomial relation modulo
\(T^h\) by the phase at its first observation and setting \(T=N\).
All later denominators divide \(p^U\). The factorial growth test
there holds since the logarithm of the product up to the start
of the last \(h\) observations is \(\gg_p P\log W\), whereas
\(U+\log_p C=O_p(P)\).

We need two consequences. First, for any nonzero integer \(z\)
with \(\log_p |z|=o(P)\), some \(\|z x_i\|\ge 1/((h+1)C)\).
Indeed the new initial denominator exponent is \(U-v_p(z)>0\)
and the same \(h\) and growth bound work. Second, an integer
vector \(\mathbf y\) with \(\log_p(1+\|\mathbf y\|_\infty)=o(P)\)
and \(R_*\mathbf y=0\) must vanish. To check this, put
\(j_*=m-h+1\). Apply the real inversion step of the recurrence
proof to the suffix beginning at each \(0\le i<h\). The last
\(h\) observations determine the functional after multiplication
by the product from \(i\) to \(j_*\). Cramer's rule and the
coefficient sum of its truncated reciprocal give
\[
 |y_i|\le C\|\mathbf y\|_\infty
                      \frac{d_{j_*}!}{d_i!}\frac{d_i}{d_{j_*}}<1.
\]
The span lost by omitting the first \(h-1\) sites is \(O_p(g)\).
Thus the first \(h\) integers vanish, and the nonzero trailing
coefficient propagates the zeros.

Both uses of the recurrence rely only on the initial denominator,
\(p^U\mid N^h\), the later factorial ratios and the growth test.
In particular the proof of its inequality (2) works without a
lower bound on \(U-J(d_0)\). For the first use one may also
apply the original small-phase proof directly to the centered
values of \(z x_i\). If they all have magnitudes below the
threshold, their integer relations in (4) are zero over the
reals. The displayed inversion bound at \(i=0\) then violates
the nonzero initial denominator.

Take a maximal collection of individual sites whose full set of
binary subset phases has all pairwise distances at least \(\delta\).
If the conclusion fails, this collection has \(s<\log_2 l\) sites.
The case \(s=0\) violates the first consequence with \(z=1\).
Otherwise let \(\theta\) consist of their centered phases.
By maximality,
\[
               \mathbf x=M\theta+\mathbf a+\mathbf e,\qquad
     M_{ij}\in\{-1,0,1\},\quad\mathbf a\in\mathbb Z^{m+1},
              \quad\|\mathbf e\|_\infty<\delta .
\]
Indeed adding a new site must make two sums close, one using it
and one omitting it. On the chosen sites use the identity rows of
\(M\).

The matrix \(R_* M\) has full column rank. Otherwise, from a
maximal nonzero minor of order \(j<s\) and an additional column
one obtains a nonzero integer null vector \(\mathbf c\) of
norm at most \(s!((h+1)C)^s\) in the maximum norm, by clearing
denominators in Cramer's rule. In rank zero take a coordinate
vector. Then \(M\mathbf c\ne0\) violates the second consequence,
since \(g\log^2 W=o(P)\).

Choose an invertible square submatrix of \(R_* M\) on all \(s\)
columns and let \(z\) be its determinant. Each entry of the
matrix has magnitude at most \((h+1)C\). Multiply the corresponding
rows of (4), after the substitution for \(\mathbf x\), by the
adjugate. This gives
\[
 |z|\le s!((h+1)C)^s,\qquad
         \max_j\|z\theta_j\|\le s!((h+1)C)^s\delta .
\]
It follows that \(\max_i\|zx_i\|\le(s+1)s!((h+1)C)^s\delta\).
The factor before \(\delta\) is \(p^{O_p(g\log^2 W)}\).
This contradicts the first consequence and proves (3).

## One filter per translated progression

Put \(Y=N-5P/2\) temporarily as a real cut. Use two sets of
pool sites, one in each of
\[
 I=[N-23P/8,N-11P/4),\qquad
 J_*=[N-9P/4,N-17P/8).
\]
Each has span \(\gg_p P\) and gap at most \(g\le W^{0.329}\).
Here and below intervals with nonintegral endpoints use just the
indicated integer sites. For group elements define the valuation
using any nonzero representative modulo \(p^b\), with valuation
\(b\) for zero.

**Lemma (A filter for a translated progression).** Let \(1\le L\le W\),
\(c,d\in G\), and \(H_0\le G\) a subgroup of size at most \(W\).
On the two sets of sites there is a complex measure of mass one
annihilating every fine class in
\[
                H_0+\{c+jd:0\le j<L\}.
\]
It uses only legal subsets and has log base \(p\) of total
variation at most \(O_p(Lg(1+\log W)^4)\).

**Proof.** Each element of \(H_0\) has valuation at least
\(b-\log_p W\), so its phase on every site of the two sets is
zero modulo one. In fact the order of the single-site phase at
frequency 1 is \(p^{b_n}\), where
\(b_n=r+J(N-1-n)\). By \(J(v)=v/(p-1)+O_p(\log(v+2))\),
we have \(b-b_n\gg_p P\) throughout both intervals. For a fine
class its phase order exponent on both intervals is
\(b_n-v_p(c+jd)\gg_p P\), since fine means valuation below
\(r-s_*\). Every coset in the progression has either all or
no elements fine.

Put \(b_*=r+J(\lfloor N-1-Y\rfloor)\). If \(v_p(d)\ge b_*\),
every class in the progression gives identical phases on
\(J_*\), since \(b_n<b_*\) there. If there is a fine class,
choose one such class \(v\). By (3) with \(l=2\), some legal
shift \(y_v\) there has \(\|v y_v/Q\|\ge\delta/2\). Thus
\[
                \frac{\delta_{y_v}-\chi_v(y_v)\delta_0}
                     {1-\chi_v(y_v)}
\]
works, since \(|1-e(x)|\ge4\|x\|\). Here \(\delta_y\) denotes
a point mass. With no fine classes take just \(\delta_0\).

Otherwise \(b_n-v_p(d)\gg_p P\) throughout \(I\), because the
two intervals stay a positive fraction of \(P\) away from \(Y\).
Use (3) on \(I\) to obtain legal shifts \(x_i\), \(1\le i\le L\),
with \(z_i=\chi_d(x_i)\) separated by at least \(4\delta\) in
the complex plane. Let \(a_{ji}\) be the coefficient of degree
\(j\) in
\[
                     \prod_{l\ne i}\frac{Z-z_l}{z_i-z_l}.
\]
Thus \(\sum_i a_{ji} z_i^k=1_{j=k}\) for \(0\le j,k<L\)
by polynomial interpolation. In particular the measure
\[
              \gamma_j=\sum_i a_{ji}\overline{\chi_c(x_i)}
                                                \delta_{x_i}
\]
has transform \(1_{j=k}\) at \(c+kd\) and variation at most
\(L(2/(4\delta))^{L-1}\).

For each \(j\) with \(v_j=c+jd\) fine, take a shift \(y_j\)
on \(J_*\) with \(\|v_j y_j/Q\|\ge\delta/2\) as above. The
required measure is
\[
               \delta_0-\sum_{j:\ v_j\ {\rm fine}}
                    \gamma_j * \frac{\delta_{y_j}-\delta_0}
                                        {\chi_{v_j}(y_j)-1}.
\]
The right factors have mass zero and transform one at their own
class. The interpolation identity gives all the claimed zeros,
and the triangle inequality gives the stated cost. Within each
summand the two factors occupy disjoint intervals. Different
summands may use the same physical sites, since they are added
as alternatives.

## Inverse concentration on the actual matched list

Use independent variables \(\xi_v\) taking values \(0,1,-1\)
with probabilities \(1/2,1/4,1/4\). We use
[Koenig, Nguyen and Pan, Theorem 1.6(i), page 3](https://people.math.osu.edu/nguyen.1261/cikk/ILO-arXiv.pdf#page=3)
with \(\alpha=1/2,\ \epsilon=1/4,\ C=3\). For \(n\) inputs
in a finite abelian group, suppose the maximum discrepancy
\(\rho\) of their walk from the uniform point mass \(1/|G|\)
is at least \(n^{-3}\). For \(2n^{1/4}\le n'\le n\), the theorem
puts all but at most \(n'\) of the inputs in one proper symmetric
coset progression of bounded rank \(d\) and size
\[
             \le\max(1,O(\rho^{-1}(n')^{-d/2})).                   \tag{5}
\]
The condition \(n^{-3/4}\le\alpha\le1-n^{-3/4}\) holds for large
\(n\). Properness means that all sums of one subgroup element
and one element from each of the \(d\) integer intervals times
its generator are distinct. Symmetric intervals are centered
at zero. No torsion-free inference is needed.

**Theorem (A dispersed selection of matched frequencies).**
If the target is missed, there exists a subset \(U_0\subseteq V\)
of size at most \(\lfloor W^{0.335}\rfloor\) such that
\[
      \max_{z\in G}\Pr\left(\sum_{v\in U_0}\xi_v v=z\right)
                                                   < W^{-0.76}.    \tag{6}
\]

**Proof.** Write \(n_0=\lfloor W^{0.335}\rfloor\) and
\(n'=\lfloor W^{0.328}\rfloor\). If the assertion fails, take
any \(n\) distinct inputs from \(V\), \(2n'<n\le n_0\).
The discrepancy is at least \(W^{-0.76}-p^{-b}\ge W^{-0.76}/2\)
and hence at least \(n^{-3}\) for large \(W\). Also
\(2n^{1/4}\le n'\). The progression in (5) contains more than
\(n'\) distinct elements. Rank three or more is impossible
since \(0.76-3(0.328)/2=0.268<0.328\). The rank zero case
is a subgroup of polynomial order and has no fine elements.
We are left with the following possibilities.

| Rank | Maximum size up to a constant |
|---|---|
| 1 | \(W^{0.596}\) |
| 2 | \(W^{0.432}\) |

We first cover all but \(2n'\) classes of \(V\) by \(O(\log W)\)
such progressions. To see this for a remainder of size \(m>n_0\),
choose \(n_0\) elements uniformly without replacement. If no
allowed progression contains more than half of the remainder,
the probability that any particular progression captures at
least \(n_0-n'\) sampled elements is at most
\[
                    \binom{n_0}{n'}2^{-(n_0-n')}.
\]
Indeed prescribe the positions of those elements and bound
the probability by successive sampling. The number of possible
progressions is at most \((b+1)|G|^2 O(W^2)\), since the cyclic
group has one subgroup per order and the two lengths are at
most \(W\) for large \(W\). Its logarithm is \(O_p(W^{1/3})\),
whereas \(n_0\gg W^{1/3}\) with ratio tending to infinity and
\(n'\log n_0=o(n_0)\). The union bound contradicts (5).
Consequently one progression removes more than half. Already
the first such removal implies \(m=O(W^{0.596})\).
Repeat until at most \(n_0\) remain, then apply (5) directly
if more than \(2n'\) remain. This also covers the case of
an initially small list, allowing an empty cover.

We now annihilate every covered class, as well as the exceptions,
using disjoint sets of sites. Split the available first sites of
the deterministic pool in each of \(I,J_*\) cyclically into
three groups, for the two ranks and for the exceptions. Within
each group deal out the sites cyclically among the filters needed
there. With \(l\) filters, the gap including the distance to each
end of the interval is \(O_p(l+a^{10})\) in sites, by the spare
pair count. Each allocation thus spans \(\gg_p P\) and meets
the gap hypothesis in (3) for the counts below. Empty groups
are ignored.

* Rank one needs \(O(\log W)\) filters. The subgroup has
  polynomial order below \(W\). Use one translated progression
  per filter. The total log variation is at most
  \(W^{0.596+o(1)}\).
* For rank two, fix the shorter coordinate in all possible ways.
  Properness and the size bound give \(O(W^{0.216})\) lines per
  progression, with sum of lengths \(O(W^{0.432})\).
  The gaps are at most \(W^{0.216+o(1)}\). Summing the filter
  costs gives at most \(W^{0.648+o(1)}\) in log variation.
* Use one singleton filter per exception. The count and gaps
  are at most \(W^{0.328+o(1)}\), so the total log variation
  is at most \(W^{0.656+o(1)}\).

Convolve all these filters. No product repeats a site, the
mass is one and the log base \(p\) of the variation is strictly
less than \(H=W^{0.66}\) for sufficiently large \(W\).
This contradicts (1). In particular the proof uses the
actual signs of the matched sum in (1), even though (6)
is a property of the frequency locations.

## A single family through the interior

**Corollary (Common prediction from dispersed inputs).**
Under the same failure and earlier-cover hypotheses, some order
\(p^{D+t}\), \(s_*<t\le r\), has \(\gg W^{0.76}\) distinct
unit states at \(B\) which remain distinct throughout \([A,B)\).
Except at one common set of layer ends of total jump length
at most \(W^{0.995+o(1)}\), they all predict the actual new
digits of the boundary and their own next numerator. There is
no change of family. The omitted terminal strip of \(3P\) sites
also fits in that digit budget.

**Proof.** Take the extensions in (2) for the set in (6).
Put \(t=r-\min_{v\in U_0}v_p(v)\) and divide their frequencies
by \(p^{r-t}\). At the cut \(B\) this identifies the subgroup
of multiples of \(p^{r-t}\) in \(G\) with the numerator group
of order \(p^{b-r+t}\), up to a common unit. It preserves (6).
The sum has a unit numerator with probability at least \(1/2\),
by conditioning off one unit summand. Indeed any one residue
of its lazy sign modulo \(p\) has probability at most \(1/2\).

For each \(n\in\mathcal D\) write \(\theta_{vn}\) for the
centered phase of \(k_v\), and \(A_n=\sum_{v\in U_0}\theta_{vn}^2\).
The exponential moment of the signed sum at real argument \(s\)
is at most \(\exp(s^2 A_n/2)\), by
\((1+\cosh z)/2\le\exp(z^2/2)\). With probability at least
\(3/4\) all these sums have squares at most \(2\log(8W)A_n\)
by the exponential tail bound and a union bound. Reduction
modulo one can only decrease the distances. Thus at least a
quarter of the probability lies on unit states with this
common error bound, giving the count by (6). A state at an
earlier cut restricts to its state at \(B\) by the actual
factorial multiplier, so the states stay distinct.

Use the [adjacent pair test at offsets 2 and 3](ERDOS_404_POSITIVE_FILTER_CUT.md#reading-two-sites-per-layer)
at each end in \((A,B]\). As in the
[common error calculation](ERDOS_404_POSITIVE_FILTER_CUT.md#one-change-of-family),
the total jump length charged for tests going outside the interval,
meeting unusable layers or exceeding the small-error threshold
is at most
\[
        O_p\big(a^2(H+1)+a^2(p^2a)^{2p+4}\log(8W)\sum_n A_n\big)
           \le W^{0.995+o(1)}.
\]
Indeed \(\sum A_n\le 6 H n_0\log p\), each test spans at most
\(p^2a\) sites, and the threshold at depth \(g\le a\) is
\(1/(36(p^2g)^{2p+4})\). Every other step is uniquely predicted
from the state at that step, consisting of the boundary and local
numerator modulo \(p^{t+J(N-1-Y)}\) at the layer end \(Y\).
At charged steps one uses the actual continuations. The state
digits of the terminal strip cost \(O_p(P)\) in total.

## A distribution on matched paths with simultaneous bounds

We now keep track of the actual magnitudes at **every** cut. We
can spread probability over paths even if an adversary tests
many overlapping progressions and can stop different paths at
different cuts. This strengthens the
[capacity argument for individual classes](ERDOS_404_MATCHED_FREQUENCY_PATHS.md#a-tree-at-one-target).

Let \(u=\lfloor P/(32p)\rfloor\) and
\(\bar G=\mathbb Z/p^{b-u}\mathbb Z\). A root is the class
at \(B\) of a fine frequency modulo \(Q\). Subsequent nodes
are its classes at successive layer cuts going left to \(A\).
Their matched coefficients add from children to parent. Denote
a node's coefficient by \(\Phi_C(v)\) at cut \(C\).
At any cut,
\(\sum_v|\Phi_C(v)|^{1/2}\le p^H\), by subadditivity
and the bound for the full coefficients. Call a path retained
if its root is in \(V\) and all its subsequent nodes have
magnitude above \(p^{-12H}\). Every retained path satisfies (2).

The following three types of test sets in \(\bar G\) are
translates of a subgroup of order at most \(W\) plus the
specified progression. Lengths count terms. We allow repeated
values, including zero steps.

| Type | Progression | Exponent \(\tau\) |
|---|---|---|
| 0 | A point | \(0.328\) |
| 1 | One interval times a step, length \(\le W^{0.604}\) | \(0.026\) |
| 2 | Two intervals times two steps, product of lengths \(\le W^{0.4362}\) | \(0.002\) |

**Theorem (Simultaneous path and progression bounds).**
At a missed target there is one probability \(\rho\) on
retained paths such that, writing \(T=W^{0.659}\),
\[
 \begin{split}
 \rho(\text{path through }(C,v))&\le p^T|\Phi_C(v)|,\\
 \rho(\text{root reduces into }E\subseteq\bar G)&\le W^{-\tau}
                \quad\text{for every test set }E
                       \text{ of the indicated type}.               \tag{7}
 \end{split}
\]
In particular a collection of nodes meeting paths of probability
at least \(\eta\) has sum of absolute matched coefficients
at least \(\eta p^{-T}\). These nodes need not be at one cut.
The distribution \(\rho\) is a reweighting, with the displayed
domination cost. No such concentration bound is claimed for
the unmodified absolute coefficients normalized to sum one.

**Proof.** First, remove the roots reducing into any union of
\(O(W^\tau\log W)\) test sets of each type. The variation of
the mass-one filter needed has base-\(p\) logarithm at most
\(W^{0.6583+o(1)}=o(T)\). Indeed the inverse image of the
subgroup has order at most \(p^u W\). On both interpolation
intervals
\[
           b-b_n\ge P/(8(p-1))-O_p(\log W)>u+\log_p W .
\]
Thus this larger subgroup is still invisible on every probe
and consists only of coarse classes. The translated progression
proof applies unchanged with arbitrary lifts of the translations
and steps. For type 2 split each box into parallel lines along
its longer side. With separate cyclic allocations for the three
types as above, the exponents are as follows, ignoring \(o(1)\).

| Type | Number of lines and gap | Sum of lengths | Log variation |
|---|---|---|---|
| 0 | \(0.328\) | \(0.328\) | \(0.656\) |
| 1 | \(0.026\) | \(0.630\) | \(0.656\) |
| 2 | \(0.2201\) | \(0.4382\) | \(0.6583\) |

All gap exponents are strictly below \(0.329\). This removes
the indicated sets even when they overlap. Averaging (1) against
the filter of variation \(L\) gives
\[
       \sum_{v\in V\ \text{outside the union}}|\Phi_B(v)|
                       \ge 1/L-p^{-H}\ge p^{-o(T)}.                 \tag{8}
\]
Here and below the last lower bound means a quantity at least
\(p^{-W^{0.6583+o(1)}}\).

If (7) were impossible, there would be nonnegative prices on
the nodes and test sets such that every retained path costs
at least one but the sum of prices times their respective
bounds in (7) is less than one. A path pays for its nodes
and every test set containing its projected root. For clarity,
take the convex hull of path incidence vectors and the box
from zero up to the bounds. They are compact and disjoint.
At a closest pair, the box point is the coordinatewise
minimum of the hull point and the bounds. Their difference
is nonnegative and strictly separates the two sets by the
first derivative of squared distance on line segments. Scale
the difference to give minimum path cost one.

Call a projected root expensive if the prices of its test
sets sum to at least \(1/2\). The sum of type-\(i\) prices
is at most \(W^{\tau_i}\). The number of expensive points
is polynomial in \(W\), by summing test prices over points
and using the polynomial cardinalities in the table. Each
expensive point receives at least \(1/6\) in some type.
For each type with positive total price, sample
\(O(W^{\tau_i}\log W)\) sets independently in proportion
to price. For a point receiving
at least \(1/6\) there, the miss probability is at most
\(\exp(-c\log W)\) for an arbitrarily large fixed \(c\)
by choosing the implied constant. A union bound gives a
choice covering all expensive points. Remove these sets
by (8).

On every retained path from a remaining root, the node
prices alone now sum to at least \(1/2\). Pick a uniform
real threshold in \((0,1/2)\). From each remaining root
stop on first reaching this threshold in cumulative node
price, or earlier at the first node with magnitude at most
\(p^{-12H}\). Every branch stops. Each price stop at a
fixed node has probability at most twice its price. All
small stops together cost in absolute matched mass at most
\((W+1)p^{-5H}\), by the square-root bound at each cut.
By additivity the absolute root mass is bounded by the
sum of absolute stopped masses. Taking expectations bounds
the left side of (8) by
\[
        2\sum_{C,v}\text{price}(C,v)|\Phi_C(v)|
                  +(W+1)p^{-5H}\le 2p^{-T}+(W+1)p^{-5H}.
\]
This contradicts (8) and proves (7).

## Dispersion after deletions and changes of units

**Corollary (A robust walk at the prescribed boundary).**
Draw \(n_0=\lfloor W^{0.335}\rfloor\) independent paths from (7),
allowing repetition. For each position prescribe in advance
a menu of at most \(W^{0.0005}\) affine permutations of \(\bar G\)
with unit linear part, including the identity. With probability
\(1-o(1)\), the following holds simultaneously for every choice
after the draw. Keep any \(n\ge W^{0.334}\) positions and
apply any one allowed permutation per retained position to
its projected root. The lazy sign sum on these \(n\) inputs
in \(\bar G\) has maximum atom below \(W^{-0.77}\).

**Proof.** If the atom bound fails then (5) applies with
\(n'=\lfloor n/4\rfloor\). Indeed \(|\bar G|=p^{\Theta_p(P)}\),
so the discrepancy is at least \(W^{-0.77}/2\ge n^{-3}\).
At least \(3n/4\) inputs including multiplicities then lie in
one proper symmetric coset progression. In ranks 1 and 2 its
cardinality is at most \(O(W^{0.603})\) and \(O(W^{0.436})\)
respectively. Both are covered by the table for large \(W\).
Rank zero is a subgroup of order less than \(W\). In higher
ranks the size is \(O(W^{0.269})\), so even the point bound
of (7) gives probability \(O(W^{-0.059})\). The rank is
bounded, and all these estimates hold for the inverse image
under any one affine permutation since the test sets admit
translations and changes of unit.

For a fixed candidate progression the probability that a given
position can be sent into it is thus at most \(W^{-0.0015}\)
for large \(W\), by a union bound over the menu. The events for
different positions are independent. Put
\(m=\lceil 3W^{0.334}/4\rceil\). The probability of at least
\(m\) such positions is at most
\[
           \binom{n_0}{m} W^{-0.0015m}
                      \le (O(W^{-0.0005}))^m .
\]
The number of possible progressions has logarithm
\(O_p(W^{1/3})=o(m)\) since their rank is bounded, lengths
are at most \(W\) and \(\bar G\) is cyclic. A union bound
proves the assertion.

Take the identity menus and all positions in a successful draw.
Projection can only increase the maximum atom. Thus the
[common prediction argument](#a-single-family-through-the-interior)
gives \(\gg W^{0.77}\) distinct unit states, with the same
\(W^{0.995+o(1)}\) common error budget. Repeated inputs are
harmless since the signs are independent and every occurrence
is charged in the energy sum. The affine permutations in the
walk assertion are tests of dispersion. They need not preserve
the phase energy of the original paths.

## Scope and checks

The proof rules out a specific concentration mechanism for a
failure at one target, even when \(p^{r+1}\mid N\). It does not
prove that the simultaneous predictions are impossible. The
new states are combinations of matched frequencies and need
not retain any matched mass individually. An argument excluding
the remaining dispersed lists and a finite bridge above the
[base through depth eighteen](ERDOS_404_DEPTH18_UNIFORM.md)
are still needed for this route to infinity.

Run the [integer checks](verify_erdos404_progression_filters.py)
with Python 3 from the repository root.

    python3 research/factorial/verify_erdos404_progression_filters.py

These test the recurrence rank argument, separated subset phases,
interpolation with a nonzero translation, the subgroup and
low-order step cases, price stopping on a signed tree with
cancellation, and the exponent arithmetic. They are
finite checks of the proof ingredients.
