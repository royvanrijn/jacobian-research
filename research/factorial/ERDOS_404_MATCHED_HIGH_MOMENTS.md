# High moments after paying the actual factorial label

At 257 one can reduce the number of nearly maximal matched
Fourier amplitudes at order \(p^t\) to \(p^{t^{0.63+o(1)}}\).
The estimate holds for every requested label at every prescribed
divisible boundary, under the earlier-cover hypothesis. It also
gives a pointwise gap at all sufficiently high orders. There is
a version leaving the independent reserve of the
[positive phase law](ERDOS_404_MATCHED_PHASE_LAW.md) untouched.

Two features of the proof matter.

* On a low-cost block, split the startup request between four
  groups. Three can each be made exactly uniform on the remaining
  digits. This gives a Fourier estimate on all later sites in
  the block up to **one common frequency shift**.
* In a high moment, retain the integer sum at zero **and** the
  derivative congruence forced by the actual boundary. For a fixed
  integer sum, the derivative condition can be read one block at a
  time even though the next mask law depends on the earlier choices.
  This pays for the many possible multiples of \(p^r\) in the
  integer sum.

The [earlier count with single-layer payments](ERDOS_404_DEPTH17_UNIFORM.md#higher-moments-allowing-integer-carries)
gave a fixed positive linear loss in the exponent by discarding
constraints at every jump of depth at least six. That argument
also includes a Boolean energy estimate using
[Kovač, Theorem 1](https://arxiv.org/pdf/2206.01591v5#page=1).
Here the estimate needed for long adaptive blocks concerns
probabilities on a congruence class of a pair of integers. We
prove it directly. The moment order matters for the comparison.

## Statement

Use \(p=257,\ J(x)=v_p(x!)\) and \(e(x)=\exp(2\pi i x)\).
Take the [polynomial caps](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
starting at \(R_0=19,\ R_{i+1}=R_i^3\). For \(R=R_i\) and
\(R\le r<R^3\) assume all-label binary coverage through depth
\(R-1\) in those caps at **all** divisible boundaries. Take
\(r\) sufficiently large and \(N>0\) with \(p^r\mid N\). Set
\[
 u=\lceil \exp(\sqrt{\log r})\rceil,\quad
 L(t)=p^{\lceil\log_p(4t/\log_p t)\rceil},\quad
 W=pL(r),\qquad 0\le s\le \exp(\sqrt{\log r})
\]
with \(s\) integral. Use natural logarithms without subscripts.
On \([N-W,N)\) the weights are \(n!/(N-W)!\). Put
\(D=J(W-1),\ q=p^{D+s},\ M=p^{r-s}\). At a requested residue
\(b\bmod q\) use the representative in \([0,q)\), and let
\(Z\bmod M\) denote the high part of a mask sum \(b+qZ\).
Use \(\widehat\nu(k)=\mathbb E e(kZ/M)\) for its probability law.

**Theorem (Subexponential exceptional list at every matched label).**
There is one binary law per \(b\), projecting uniformly through
the first \(u\) high digits, such that for every
\(u^{20}<t\le r-s\), with \(B=pL(t)\),
\[
 \sum_{j\bmod p^t}
       |\widehat\nu_b(p^{r-s-t}j)|^{2K}
       \le p^{t^{0.63+o(1)}},\qquad
 K=\left\lceil B^2(\log B)^8\right\rceil.                         \tag{1}
\]
Alternatively leave template 5 on every usable layer as an
independent reserve, and use \(K=\lceil B^4(\log B)^8\rceil\).
The law in either case works for all \(t\) at once. The \(o(1)\)
is uniform as \(r\) grows. Both constructions retain the
[small-arc estimate and progression means](ERDOS_404_MATCHED_PHASE_LAW.md#a-restriction-on-the-earlier-carry-spectrum)
on these same laws.

In particular, at threshold \(1-1/K\) for **squared** amplitude,
there are at most \(p^{t^{0.63+o(1)}}\) exceptional frequencies.
At threshold \(1-c/B\) with any fixed \(c>0\), the full-site
construction gives at most \(p^{O_{p,c}(t/\log t)}\) such
frequencies. The latter uses a smaller moment below. A pointwise
consequence for the first threshold is
\[
       1-|\widehat\nu_b(k)|^2\ \ge\ p^{-t^{0.63+o(1)}}
                       \quad(\operatorname{ord}(k)=p^t).          \tag{2}
\]
This gap may tend to zero. No estimate here gives small total
absolute Fourier mass.

## Four groups at a local request

Take any shell \([N-pL,N-L)\) with consecutive power endpoints
as in the [physical allocation](ERDOS_404_MATCHED_INTERPOLATION.md#physical-allocation-and-changes-of-scale).
Write \(a=\log_p(pL)\). Partition it by the same block proof,
with the slightly smaller cost threshold specified next. Use
the [full binary law](ERDOS_404_INTERIOR_MASS.md#law-induction-and-scale)
as the initial product law. In particular every mask on one of
the eight templates has probability at least \(1/(p^3 2^{29})\).

Here are the quantitative inputs for this partition. Put
\(S=p^{\lceil\log_p a\rceil+2}\). On a block of whole \(S\)-cells
let \(g\) be its actual precision, the difference of \(J\) at
its two endpoints. The startup, the first \(S/p=O_p(a)\)
sites, reaches at least \(a\) digits. For
\(H=O_p(a^{59/64}\log^2(2a))\), \(H\ge1\), the
[startup estimate](ERDOS_404_INTERIOR_MASS.md#from-digit-costs-to-a-uniform-probability)
gives minimum normalized full mass at least \(p^{-H}\)
through \(a\), and normalized collision at most \(p^H\)
through \(a\) for each single template. The same proof with
the polynomial caps is justified in the interior payment result.
Require block cost at most \(\epsilon=p^{-5H}/100\). On any
such block each template satisfies
\[
           C_g-C_a\le p^H(\exp(\epsilon)-1),\qquad
           C_i=p^i\Pr(V=V'\bmod p^i),                            \tag{3}
\]
where \(V,V'\) are independent sums in block units. This follows
by multiplying the relative-increment bounds after \(a\).
By the [sliding estimate (6)](ERDOS_404_KLOOSTERMAN_JUMP.md#three-choices-of-the-sliding-cut)
and the marked-cell construction, the total marked length,
number of blocks and total startup length are each at most
\(L^{0.63+o(1)}\). Indeed \(\epsilon^{-1}=p^{o(a)}\).
The shell endpoints meet the alignment tests and all its
interior jumps, including the right endpoint, have depth at
most \(a<R\). On marked pieces use a fixed witness per request.

On an unmarked block with \(m\) sites let \(c_i\) be the actual
weight of site \(i\) in block units reduced modulo \(p^g\),
starting at \(i=0\). The active sites \(I\) are those after the
startup, omitting template 5 there in the reserve version.
Use \(\|\cdot\|\) for distance to an integer.

**Lemma (A common phase shift on the active sites).**
For each prescribed block residue modulo \(p^g\) there is a law
on its legal masks such that for every real phase vector \(\theta\),
\[
 \left|\mathbb E e\left(\sum_i\theta_i X_i\right)\right|
 \le \exp\left(-c_*\min_{\ell\bmod p^g}
      \min\left(1,\sum_{i\in I}\|\theta_i+\ell c_i/p^g\|^2\right)
          \right),                                                \tag{4}
\]
where \(X_i\) are its bits and \(c_*>0\) is independent of
the block and request.

**Proof.** Group templates into pairs \((0,1),(2,3),(6,7),(4,5)\).
Give the extra fair bits to the fourth group. On the startup only,
split the requested low \(a\) digits into four labels such that
every group's normalized mass there is at least \(p^{-H}/8\).
Such a split exists. For each group the contribution to normalized
mass at the request from labels lighter than this is at most
\(p^{-H}/8\), by convolution with the other groups. Sum over
the four groups and use the minimum full mass. The omitted
sites in the reserve version are beyond the startup and have
no effect on this argument.

For each of the first three groups keep the raw product law
conditioned on its chosen low label. In the raw law the normalized
full mass at every lift differs from the normalized low mass
by at most \(2p^H\epsilon\). Indeed the sum of absolute Fourier
coefficients above order \(p^a\) is at most this by (3) and
Cauchy–Schwarz on the pair. Thus conditional probabilities of
the lifts lie between \(1/2\) and \(3/2\) times uniform.
Reweight by the reciprocal of the ratio to uniform, obtaining
exact uniformity on the lifts. Each resulting law dominates
\(2/3\) of the raw conditional law. For the fourth group just
condition on its low label, keeping all its active sites under
their original law.

For any one group with active phase energy \(E\), the raw
conditional transform has modulus at most \(\exp(-c E)\).
The low condition involves only the startup. On every subsequent
template, the empty mask and each singleton have fixed positive
lower probabilities. Expand one minus the squared amplitude
on two independent draws and retain these pairs, using
\(\sin^2(\pi x)\ge4\|x\|^2\). Multiply over the independent
templates and bits. Domination by a fixed fraction therefore
bounds the transform of the reweighted law by
\(\exp(-c'\min(1,E))\), by the triangle inequality.

Now condition the four independent group sums to have the
requested total residue. The probability of this match is
exactly \(p^{a-g}\). In the Fourier formula for the conditional
transform, the denominator cancels the average over the
\(p^{g-a}\) characters, leaving a sum of products at shifted
phases \(\theta_i+\ell c_i/p^g\), up to unit complex factors.
One may use \(0\le\ell<p^{g-a}\), since all low labels are
fixed. Denote the four group moduli there by \(f_j(\ell)\).
By uniformity of each of the first three labels on its lifts,
Parseval gives \(\sum_\ell f_j(\ell)^2\le1\) for \(j\le3\).
Consequently
\[
 \sum_\ell \prod_{j=1}^4 f_j(\ell)
 \le \max_\ell \big(f_4(\ell)(f_1 f_2 f_3)(\ell)^{1/3}\big)
                      \prod_{j=1}^3\left(\sum_\ell f_j^2\right)^{1/3}.
\]
This gives (4), decreasing the constant if necessary.

Equivalently the fourth group's active sites may be drawn
first. Conditioning on the total leaves their law unchanged,
because a separate group has uniform lifts. Their contribution
above the startup enters the other choices only through the
remaining request. This order of sampling will matter below.

## Counting a block with its derivative

Within the suffix of length \(B=pL(t)\) consider one unmarked
block. At zero its successive factorial ratios are \(-d_i\),
\(1\le i\le m\), with \(B>d_1>\cdots>d_m\ge1\) consecutive
in reverse order. Define
\[
 P_i(X)=\prod_{j=1}^i(X-d_j),\quad v_i=P_i(0),\quad w_i=P_i'(0),
 \qquad L_*=v_m,\quad L_*'=w_m.
\]
Thus \(g=v_p(L_*)\) and \(c_i\equiv v_i\bmod p^g\) because
\(g\le J(B-1)=o(t)<r\). The final multiplier uses the step to
the first site of the next piece. For \(0\le j\le g\) use the
finite group
\[
  \Gamma_j=\mathbb Z^2/\langle(L_*,L_*'),(0,p^j)\rangle.
\]
Its order is \(|L_*|p^j\). Membership in a coset fixes the value
modulo \(L_*\) and, once the integer value is known, the derivative
modulo \(p^j\) with the appropriate carry.

**Lemma (Two-coordinate conditional count).**
Take \(K\) positive and \(K\) negative independent block draws
of (4) with possibly different incoming requests. The probability
that the signed sum of their value and derivative pairs lies in
any one coset in \(\Gamma_j\) is at most
\[
                  \frac{p^{g+O_p(\log^2 B)}}{|L_*|p^j}             \tag{5}
\]
for the respective \(K\)'s in (1). For the full-site version
at \(K=B^2\) replace the extra exponent \(O_p(\log^2 B)\)
by \(O_p(\log^2 B+m)\).

**Proof.** The dual phases on sites, including the endpoint
for convenience, are
\[
 \theta_i=\frac{h-\beta L_*'}{L_*}v_i+\beta w_i,\quad
  h\bmod |L_*|,\quad \beta\in p^{-j}\mathbb Z/\mathbb Z .
\]
Use representatives in \([0,1)\) for \(\beta\).
They satisfy
\[
             \theta_m=0\bmod1,\qquad
             \theta_{i+1}=-d_{i+1}\theta_i+\beta v_i.              \tag{6}
\]
The shifts in (4) permute the \(h\)'s since \(p^g\mid L_*\).
Take absolute values in inversion and bound the maximum over
shifts by their sum. Apart from \(p^g/|\Gamma_j|\), it suffices
to bound
\[
       \sum_{\beta,h}\exp\left(-c K\sum_{i\in I}\|\theta_i\|^2\right).
                                                                    \tag{7}
\]
Indeed the truncated energy in (4) costs at most an additional
\(|\Gamma_j|\exp(-cK)\) in this sum, negligible since
\(\log|\Gamma_j|=O(B\log B)\). The same minimum over shifts
works for every incoming request, so there is only one factor
\(p^g\) in the price.

For each fixed \(\beta\), sum half of the Gaussian exponent
over \(h\). Put \(z=S/p=O_p(\log B)\), the startup length
for this block. Site \(z\) is active. At the endpoint begin
with the unique residue modulo one. Move backwards to each
preceding active site \(i\) from the next index \(i'\), which
may be \(m\). Lifting \(h\) from modulus \(|L_*/v_{i'}|\)
to \(|L_*/v_i|\) gives an equally spaced grid in \(\theta_i\)
of size \(|v_{i'}/v_i|\). Its size is at most \(B\) for full
sites and \(B^2\) with the reserve, since the template 5
positions are isolated. For either stated choice of \(K\)
the sum over this grid costs at most \(1+O(B^{-3})\). Keep
the nearest point and charge the rest at distance at least
half a spacing. The untested lifts through the startup cost
\(|v_z|\le B^z\). This gives \(p^{O_p(\log^2 B)}\) uniformly
in \(\beta\). At \(K=B^2\) for full sites, a grid costs
\(O_p(1)\) by summing a Gaussian with spacing at least \(1/B\),
and we may count the choices of \(\beta\)
directly by \(p^j\le p^g\) with \(g\le m/(p-1)+O_p(\log B)\)
by counting multiples of powers of \(p\). This proves the
smaller-moment assertion.

To sum over \(\beta\) at the larger moments, put
\[
 I'=\{i\in I:i+1\in I\cup\{m\}\}.
\]
By (6) the other half of the exponent gives at least the damping
\[
       \exp\left(-c' K B^{-2}\sum_{i\in I'}\|\beta v_i\|^2\right).
                                                                    \tag{8}
\]
Read the states \(\beta v_i\bmod1\) from right to left,
starting at zero at \(m\). At step \(i\) to \(i-1\) there are
at most \(p^l\) possible predecessors, \(l=v_p(d_i)\), with
differences that are nonzero multiples of \(1/p^l\) for distinct
predecessors. There is no branching at \(l=0\). When \(l>0\),
site \(i-1\) beyond startup belongs to \(I'\) even with the
reserve, by the offsets at the end and start of a layer. In the
reserve case (8) costs at most \(1+O(B^{-3})\) per such step,
since \(p^l\le B\) and \(K\ge B^4(\log B)^8\). The sites in
the startup cost \(p^{O_p(\log^2 B)}\) trivially.

For full sites we explain why the cheaper \(K\) suffices.
Put \(a_*=\lceil\log_p B\rceil,\ H=p^2a_*\). At each
branch \(i\ge z+H\), group the possible histories on
\(i-H,\ldots,i-1\) by their immediate predecessor at \(i-1\).
Any two histories in different groups differ by at least
\(1/(4H^2)\) in circular distance at some site of this interval.
For \(l=v_p(d_i)>0\) use the last
\(H_l=p^{1+\lceil\log_p l\rceil}\le H\) sites. In particular
\(H_l\le p^l\). Write \(x_j\) for the phase differences in
forward order there, \(0\le j<H_l\), and \(T=-d_i\). Then
\[
        x_{j+1}=(T-H_l+j+1)x_j\bmod1,\qquad
        x_{H_l-1}\ne0,\qquad T x_{H_l-1}=0\bmod1 .
\]
If some \(T x_j\ne0\), take the last such \(j\). It is killed
by the next ratio and has \(p\)-power order. Since every \(1\le k<H_l\) has
\(v_p(T-k)=v_p(k)\), the last nonzero \(T x_j\) has
order at most \(H_l\), whereas
\[
           \|T x_j\|\le\|x_{j+1}\|+H_l\|x_j\|.
\]
This gives the required separation. If \(T x_j=0\) throughout
the shorter interval, then \(x_0\) there is nonzero of order
at most \(p^l\). For \(l=1\) this suffices. For \(l\ge2\),
if all distances are below \(1/(4H^2)\), centered lifts follow
the real recurrence with ratios \(-(H_l-1),\ldots,-1\), since
the products are below \(1/2\) in absolute value. But
\((H_l-1)!\ge p^l\) since \(H_l\ge pl\) and \(p=257\).
This is impossible.

Thus given the state at \(i\), at most one predecessor admits
any history with sum of squared distances below \(1/(100H^4)\)
on the test interval. Charge each choice its minimum such
energy divided by \(H\). These charges sum to at most the
actual energy in (8) since each site is used at most \(H\)
times. At a node only admissible histories need be considered.
The sum of the resulting factors over the children is at most
\[
               1+B\exp(-c' K/(100B^2 H^5))=1+O_p(B^{-3}).
\]
The first \(z+H\) sites cost at most \(p^{O_p(\log^2 B)}\)
even when the entire block lies there. At site zero the state
is \(\beta\) itself, so summing over the tree proves the desired
bound on (8). Combining with the uniform \(h\)-sum proves (5).

## Reading the two constraints from left to right

**Proof of the theorem.** Use consecutive power shells from
\(N-W\) to \(N-H_0\), \(H_0=p^{\lceil10\log_p u\rceil}\).
Pay forwards with (4) and the marked-piece witnesses, using
fresh randomness at each request. Use the last \(H_0\) sites
as in the [positive phase law](ERDOS_404_MATCHED_PHASE_LAW.md#the-law-and-the-estimate),
including the uniform payment digits. This only uses the cap
at depth \(s+u<R\) and interior covers. All products used for
changing units retain their actual unit parts.

Fix \(t\) and freeze all choices before \(N-B\). In the new
units of \((N-B)!\), put
\[
  D_B=J(B-1),\qquad F=D_B+s+t,\qquad
  l=\min(F,v_p(N)),\qquad h=F-l .
\]
Then \(h\le D_B\) and \(F\le2r\) eventually, since
\(D_B=O_p(t/\log t)\) and \(s+t\le r\).
The remaining sum \(X\) has a common label through \(D_B+s\).
Test two groups of \(K\) independent continuations with these
frozen choices. Agreement of their high sums modulo \(p^t\)
is equivalent to agreement of their sums of \(X\)'s modulo
\(p^F\), since dividing out the initial multiplier leaves a
unit. The unchanged low label and all fixed translations cancel.

Expand the signed difference as a polynomial of the boundary
variable with the reverse distances fixed. Let \(C,T\) be its
constant and derivative at zero. Agreement requires
\[
                 C+NT=0\bmod p^F,\qquad p^l\mid C.                 \tag{9}
\]
The remaining terms vanish even at higher divisibility. Since
the absolute site constants are \((B-1)!/j!\) for \(0\le j<B\),
there are at most \(1+6K(B-1)!/p^l\) possible multiples \(C\).
For each one \(T\) is fixed modulo \(p^h\), with no condition
when \(h=0\).

Read one such pair of requirements in physical order. At a
block let \(V,V'\) denote the constant and derivative of the
multiplier up to its start, \(e_0=v_p(V)\), and let
\(C_0,T_0\) be the known contributions of the preceding sites.
Use \(C_1,T_1\) for the signed block sums in block units and
\(C_2,T_2\) for the remaining sums in the next units. Then
\[
 \begin{split}
 R_1=(C-C_0)/V&=C_1+L_* C_2,\\
 T&=T_0+V'R_1+V(T_1+L_*' C_2+L_* T_2).
 \end{split}
\]
Nonintegral \(R_1\) is impossible. For
\(j=\min(g,\max(0,h-e_0))\) this determines one required
coset of \((C_1,T_1)\) in \(\Gamma_j\). Indeed, when \(j>0\)
divide the second requirement by \(V\) after subtracting the
known terms, rejecting failure of divisibility by \(p^{e_0}\).
This fixes \(T_1+L_*' C_2\bmod p^j\). Two possibilities differ
by an integer multiple of \((L_*,L_*')\) and a vertical multiple
of \(p^j\). Ignoring \(L_*' C_2\) would generally give the
wrong coset.

At this point the \(2K\) incoming requests can all be different.
Conditioning on the histories fixes them and leaves independent
block draws. Thus (5) applies to a necessary event observable
at the end of the block. The probabilities multiply as upper
bounds without conditioning on a future successful match.

Over all unmarked blocks there are at most \(B^{0.63+o(1)}\)
extra log-price digits in (5), by summing over the shells.
Omit the marked pieces and last \(H_0\) sites, whose length is
at most \(B^{0.63+o(1)}\) since \(H_0\le p t^{1/2}\).
Their lost log products and jump lengths are bounded by the
same power, absorbing \(\log B\). For the final sites stop
the product at \(N-1\), without multiplying by \(N\).
The product of all absolute ratios is \((B-1)!\), their
total valuation is \(D_B\), and the sum of the truncated
increments \(j\), counting also the omitted steps, is \(h\).
It follows that the probability of agreement is bounded by
\[
 \begin{split}
 &p^{B^{0.63+o(1)}}
     \left(1+\frac{6K(B-1)!}{p^l}\right)
              \frac{p^{D_B}}{(B-1)!\,p^h}\\
 &\hspace{35mm}\le p^{-s-t+t^{0.63+o(1)}} .                      \tag{10}
 \end{split}
\]
Here \(\log_p((B-1)!)\ge(4-o(1))t>F\), and \(K\) is polynomial.
The sum of the \(2K\)-th powers in (1) is \(p^t\) times the
agreement probability, by Parseval. Averaging over the frozen
choices preserves this bound by convexity. At \(K=B^2\) with
full sites the extra log price is \(O_p(B)\).

For the two list estimates, each exceptional term in the sum
contributes at least \((1-1/K)^K\) or \((1-c/B)^{B^2}\),
respectively. For (2), put \(\delta=1-|\widehat\nu_b(k)|^2\).
The loss at \(ik\) is at most \(i^2\delta\), by applying
\(|1-z^i|\le i|1-z|\) to the ratio of two independent phases.
If \(J_0\) is an integer strictly above the first list bound
with \(J_0=p^{t^{0.63+o(1)}}<p^t\), then
\(\delta>1/(KJ_0^2)\), since otherwise the first \(J_0\)
multiples would all be on the list.

Finally the small-arc proof applies to this very law.
Across all blocks we can sample the active fourth-group sites
independently in advance. After fixing the other random seeds
the payment depends on these sites only through their total
modulo \(q\). In fact subtracting that total at the outset
gives exactly the successive payment requests, since later
sites vanish at the earlier precisions and the current active
sites do not affect the startup split. The fourth group's own
startup can be sampled first given its chosen startup label.
The distribution of its high part together with the other
groups conditioned to pay the residual can be implemented
with seeds indexed by that residual. Use the same seeds for
identical requests.

The [collision proof on the product group](ERDOS_404_MATCHED_PHASE_LAW.md#retaining-the-residual-label-until-payment)
uses fair bits at the available starts and an independent
template 4 sum on the shells of interest. Both are present
here. Rather than a uniform section for template 4, we have
its raw law. It has the required collision bound. On a
consecutive active run its normalized collision through its
own precision is at most \(p^{a+1}\) by (3) on the subinterval,
charging the first \(a\) digits trivially. These bounds multiply
under concatenation by conditioning on the first piece and
using that the difference probability is largest at zero.
Charge omitted digits trivially, including startup, marked and
terminal digits. Thus in the notation of that proof
\(C(S\bmod q)\le p^{-d+o(d)}\). Its first graph collision
bound still holds because even after fixing one label, adding
the independent grid noise leaves maximum atom at most \(1/l'\)
for noise length \(l'\). The repeated-sum estimate uses only
the independent fair bits. Freezing any extra bits of template
5 in the full-site version changes none of these bounds.
This completes the proof.

## A separate earlier interval and the weighted overlap

**Corollary (A moment for earlier carries and a bound on nearly maximal overlap).**
An earlier law can be built on \([N-pW,N-W)\) independently
of every site in the matched window. Pay up to \(N-pW\)
first in the scheduled cap, as in the
[earlier carry placement](ERDOS_404_MATCHED_INTERPOLATION.md#consequences-at-the-fixed-target).
The new endpoint fits since \(pW=O_p(r/\log r)\) and is
aligned. Set \(d_0=J(pW-1)-D\). For any prescribed residual
label through \(d_0\) digits, use the same local payment law
on this one earlier shell. After subtracting the label and
dividing by the actual multiplier to \((N-W)!\) units, write
\(\rho\) for the carry law modulo \(Q=qM\). With
\(K_0=\lceil(pW)^2(\log(pW))^8\rceil\) on this earlier interval,
for any \(0\le j\le D+r\) and any \(v\bmod p^j\),
\[
 \sum_{\substack{a\bmod Q\\ a\equiv v\bmod p^j}}
             |\widehat\rho(a)|^{2K_0}
       \le p^{(D+r-j-v_p(N))_+ + r^{0.63+o(1)}} .                 \tag{11}
\]
Even at exact valuation \(r\) the exponent for the entire group
is \(O_p(r/\log r)=o(r)\). At \(p^{D+r}\mid N\) the displayed
additional loss vanishes. More importantly **at any boundary**
it vanishes on each class modulo \(M\), since \(r-s>D\)
eventually. Thus above every one of the high characters the
number of lifts with squared earlier amplitude at least
\(1-1/K_0\) is at most \(p^{r^{0.63+o(1)}}\).

Indeed the absolute ratio product is now
\(P=(pW-1)!/(W-1)!\), with \(\log_p P>J(pW-1)+r\)
for large \(r\). Summing over the lifts in (11) forces agreement
of the signed sums of carries modulo \(Q/p^j\), with a
unit-modulus factor depending on \(v\) that we discard in absolute
value. Set \(F=d_0+D+r-j,\ l=\min(F,v_p(N)),\ h=F-l\).
The number of possible integer constants is at most
\(1+O(K_0P/p^l)\), by summing the products ending at each
site backwards from the last ratio. The two-coordinate test
captures \(\min(h,d_0)\) derivative digits. It leaves
\((h-d_0)_+=(D+r-j-v_p(N))_+\) uncontrolled. Substitute
\(P,d_0,\min(h,d_0)\) in the product bound (10) and multiply
by \(Q/p^j\). This proves (11). The earlier shell may use all
its sites even when the matched window retains a reserve.

For the matched test take any additional compatible sums, for
example those from (11), and split by their labels \(y\bmod q\).
Use the [weighted overlap notation](ERDOS_404_MATCHED_PHASE_LAW.md#a-restriction-on-the-earlier-carry-spectrum)
at a fixed target of label \(b_*\). With conditional high laws
\(\eta_y\) and any probabilities \(\lambda_y\) on available labels,
put
\[
  A(k)=\sum_y\lambda_y|\widehat\eta_y(k)|^2,\qquad
  B_*(k)=\sum_y\lambda_y|\widehat\nu_{b_*-y}(k)|^2 .
\]
Jensen gives (1) with \(B_*^K\) as summand. In particular at
each \(t>u^{20}\), let \(E_t\) consist of order \(p^t\) characters
with \(B_*(k)\ge1-1/K\). The portion of the necessary overlap
on these characters is bounded by
\[
 \sum_{E_t}\sqrt{A(k)B_*(k)}
    \le \left(p^{t^{0.63+o(1)}}\sum_{E_t} A(k)\right)^{1/2}.      \tag{12}
\]
The bound holds simultaneously for any weighting, including
the one giving the normalized sum over all earlier lifts.

One can keep the earlier lifts in a separate version of this
estimate. Let \(\tau\) draw a low label uniformly and then use
the corresponding \(\nu_b\), retaining the **whole** value
modulo \(Q\). Use uniform \(\lambda_y\) in the definition
of \(B_*\), extending the sum over all labels whether or not
the earlier law hits them. This use of \(B_*\) needs no \(A\).
Parseval on the labels gives
\[
          \sum_{a\equiv k\bmod M}|\widehat\tau(a)|^2=B_*(k).
\]
In particular \(\widehat\tau\) vanishes on nonzero multiples
of \(M\). For any fixed \(t>u^{20}\), let \(F_t\) consist of
the lifts above \(E_t\) with
\(|\widehat\rho(a)|^2\ge1-1/K_0\). By (1) and (11)
\[
 \begin{split}
 |F_t|&\le p^{r^{0.63+o(1)}},\\
 \sum_{a\in F_t}|\widehat\rho(a)\widehat\tau(a)|
       &\le \left(p^{r^{0.63+o(1)}}
              \sum_{a\in F_t}|\widehat\tau(a)|^2\right)^{1/2}.
 \end{split}                                                       \tag{13}
\]
These are the actual factors in inversion of \(\rho*\tau\)
at the prescribed whole target. Under failure its nonconstant
terms must cancel one. The two sides of (13) use disjoint
intervals. Neither (11) nor (13) averages the boundary.

There is also a frequency-by-frequency bound without any
uncontrolled band of orders. Use a half mixture with another
terminal payment law uniform through \(u^{20}\) high digits.
For this second law take the same shell payments down to the
cut \(p^{\lceil10\log_p(u^{20})\rceil}\) and use the earlier
cover through \(s+u^{20}<R\) there. The larger inner interval
has length \(r^{o(1)}\), so any reserve for the mixture must
be restricted to sites outside it. At every nonconstant character of
order at most \(p^{u^{20}}\) the resulting squared amplitude
is at most \(1/4\). Above this range the
squared loss is at least half the loss in (2), by convexity.
The mixture therefore has a gap at least \(p^{-r^{0.63+o(1)}}\)
on **all** nonconstant high characters, at every low request.

The qualification in (11) matters. That estimate is for
individual frequencies of the earlier carry **before** its
coarse label is fixed. For squared label weights the earlier
quantity \(A(k)\) involves the sum over \(q\) lifts, normalized
by \(q\) times the label collision. Small individual amplitudes
can combine in that sum. Also (12) addresses only nearly maximal
terminal amplitudes. We have no bound below one on the entire
overlap required at a missed target. Repetitions in the moments
are independent tests of the same law and do not give disjoint
sets of physical masks. The infinite induction and the bridge
above [depth eighteen](ERDOS_404_DEPTH18_UNIFORM.md) remain open.

## Integer checks

Run the [checker](verify_erdos404_matched_high_moments.py) from
the repository root with assertions enabled. The internal run
used CPython 3.12.3.

    python3 research/factorial/verify_erdos404_matched_high_moments.py

The checker verifies preservation of a probe law at each of five
toy requests. It enumerates 69,424 dual points in small examples
and tests the recurrence (6) and invariance under the low shifts.
In the coset tests, dropping the derivative carry would change
the derivative residue 3,000 times.

The actual test takes \(B=9p\), \(r=12\) and
\(N=c p^{r+e}\) for \(c=1,\ldots,6\) and
\(e=0,1,4,7,8,21\). It evaluates signed sums by the actual
recurrence and verifies their constant, derivative and successive
cosets. Of 180 block checks, 114 use zero derivative digits,
12 use one and 54 use two. The final test checks 30,540 nonzero
backward phase differences, including samples at 257. These
are tests of identities and indexing. They provide no effective
cutoff for the asymptotic estimates.
