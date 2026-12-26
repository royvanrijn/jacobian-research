# Paying a prescribed lower label under the full binary law

At \(p=257\) the same probability law can give every binary mask
positive weight, control a fractional Fourier moment and pay **every**
requested coarse label at a controlled cost. The cost is in the
exponent of the normalized probability.

* Assuming just the earlier all-divisible covers, the exponent on a
  window of length \(W\) is \(O_p(W^{385/512})\).
* For a strengthened induction on minimum probabilities the cost is
  \(o_p(W^{43/64})\). The induction has a verified initial range through
  depth eighteen. Its step at the **fine** digits is open.

This brings the exponent \(43/64\) from a first loss of probability
somewhere in a window to the actual fine frequencies at a first
failure of that stronger induction. We retain the simultaneous paths
and the prescribed boundary. The argument does not give a contradiction
on those paths.

The main estimate counts the expensive short intervals according to the
depth of their right endpoint. A deep jump can require a large earlier
cover. In the frequency calculation its unpaid part occurs at the
**end** of the test, where the corresponding digits have already
been excluded from the available averaging steps. Charging that loss
twice would spoil the stronger induction.

## Law, induction and scale

Write \(J(m)=v_p(m!)\). On a layer \([n,n+p)\), \(p\mid n\),
use the eight disjoint templates of the
[sliding-level proof](ERDOS_404_SLIDING_LEVELS.md#one-cut-for-each-fourier-level).
Each has 29 sites. For mask polynomial
\(P_I(X)=\sum_{i\in I}\prod_{u=1}^i(X+u)\), choose the label
\((P_I(0)\bmod p^2,P_I'(0)\bmod p)\) uniformly, then choose
uniformly among **all** its masks. Every label exists. Use independent
fair bits on the remaining sites. All layers and templates are
independent. This is the [full binary law](ERDOS_404_FREQUENCY_TREE.md#a-searchable-spectrum-at-the-actual-boundary)
\(\rho\). In particular all template masks have probability at least
\(\delta=1/(p^3 2^{29})\), and every specified mask on \(L\) sites
of whole layers has probability at least \(p^{-L}\). Indeed on a
layer the lower bound is \(p^{-24}2^{-p}\ge p^{-p}\).

In an aligned interval \([A,B)\) use values \(n!/A!\). Its ordinary
precision is \(D=J(B)-J(A)\). At a terminal depth \(d\) with
\(p^d\mid B\), one may truncate the last jump, taking instead
\(D=J(B-1)-J(A)+d\). Write
\[
 m_D(y)=p^D\Pr_\rho(Z=y\bmod p^D),
\]
where \(Z\) is the binary sum. In a partition, normalized lower bounds
on every label multiply. After fixing all earlier choices at a match,
the next interval sees the remaining label times a unit. Only the last
jump of the whole interval may be truncated.

Use caps \(U_d=pd\) for \(1\le d\le18\). For \(R=19\cdot 2^i\),
\(R\le d<2R\), use \(U_d=p^{\lfloor R/2\rfloor}\).
The two versions of the earlier hypotheses are as follows.

1. **Binary.** Every label is attainable at the indicated depth
   in that cap at every divisible boundary.
2. **Probability.** At that same precision and in that cap,
   \(m_D(y)\ge p^{-C U_d^\eta}\) for all labels, with
   \(\eta=43/64,\ C=257\).

The probability assertion implies the binary one. Both hold through
eighteen by the [binary base](ERDOS_404_DEPTH18_UNIFORM.md) and its
[width list](ERDOS_404_SLIDING_LEVELS.md#a-binary-test-at-a-first-failed-depth).
A shorter cover extends to its cap by paying through the start of
that cover first. There are only ordinary interior jumps in these caps.
Use the probability of one witness and \(U_d^{1-\eta}\le C\) there.

For the local estimates let \(a\) be large, \(W=p^a\). Work in
an interval \([A,B)\) with \(p^a\mid A,\ B\le A+W\), all jumps
in \((A,B]\) of depth at most \(a\), and \(B\) on the grid
\[
 S=p^c,\qquad c=\lceil\log_p a\rceil+2.
\]
Only the corresponding earlier hypotheses through \(a\) are
required. We use ordinary precision here. The terminal jump of the
main problem will be handled separately.

## Estimating the price of a deep endpoint

For one template set \(C_l=p^l\Pr(Z=Z'\bmod p^l)\) for independent
copies, and \(Z_l=C_l-C_{l-1}\), the sum of squared amplitudes on the
primitive frequencies. Write \(Z_l(n)\) for the test starting at
\(n\), using as many layers as needed to reach precision \(l\).
It depends only on \(n\bmod p^l\).

Use the digit costs \(b_t\) of
[sliding estimate (2)](ERDOS_404_SLIDING_LEVELS.md#counting-expensive-digits-inside-an-actual-interval).
Index the digits from \(1\) to \(D\) and put \(e(n)=J(n)-J(A)\).
Charge one for \(t\le a\). Otherwise take the first layer start
\(n\) with \(e(n)\ge t-a\), and put \(l=t-e(n)\).
Here \(1\le l\le a,\ l>a-v_p(n)\), since jumps are at most \(a\).
Charge the sum over the eight \(Z_l(n)\), clipped at one.
On every subinterval, beyond its first \(a\) digits these costs
bound each template's clipped relative increments \(Z_t/C_{t-1}\)
with the indices shifted to that interval.

We will use the small strict margin
\[
 \sum_t b_t=O_p(a^2 p^{(1-\beta)a}),\qquad
 \beta=21/64+10^{-6}.                                               \tag{1}
\]
Indeed the proof of the sliding estimate works for this \(\beta\).
With \(\theta=1/p+1/(p-1)\) we have
\(3\beta<1-2\theta\) and \(2\beta<1\). On maximum jump
\(j\le\beta a\), including the start, the conditional bound there
has exponent at most \(-(1-2\theta)a+3j+2\), and the class costs
at most \((a+1)p^{1-j}\) in probability. Sum geometrically, allowing
\(a\) test lengths per start. Above that range use the class count
alone. The initial charges fit (1).

The [typical-tail estimate by OpenAI Codex for Cinna Davis](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/),
especially the translation in (2) there, also uses a primitive square
and a derivative constraint on a restricted set of starts. Its
integration over the starting parameter does not give a minimum
probability at one boundary. Here only the interior endpoints of
one prescribed window are counted.

**Lemma (Cost of cells ending at a high jump).**
Partition the interval into cells \([Y-S,Y)\), assigning to a
cell all digits of the jumps in \((Y-S,Y]\). For \(c<j\le a\),
let \(L_j\) be the sum of \(b_t\) in the cells with \(v_p(Y)=j\).
Then
\[
 L_j\ \le\ p^{O_p(\log(2a))}
   p^{a-j}\min\{1,\ p^{-(127/128)a+(255/128)j}\}.                  \tag{2}
\]

**Proof.** Such an endpoint is at least \(p^j\) beyond \(A\).
There are no initial charges in the cell. For every test contributing
to it, \(n=Y-x\) with \(p\le x\le S+pa<p^j\). Hence
\(v_p(n)=v_p(x)=O_p(\log(2a))\) and \(l=a-O_p(\log(2a))\).
Overcount using all these offsets and test lengths for which the
test ends no later than \(Y\). The intervening jump lengths are
fixed by \(x,j\), since \(v_p(Y-d)=v_p(d)\) for \(0<d<p^j\).
Let \(i\) count the digits consumed at \(Y\) itself, setting \(i=0\)
when the test ends earlier. Then \(0\le i\le j\).

First suppose \(j<a\). Average at fixed \(Y\bmod p^{j+1}\) of
exact depth \(j\), with the other digits uniform through \(p^a\).
For a single template remove layers from the left as in the
[ordinary transfer](ERDOS_404_BOUNDARY_AVERAGING.md#removing-a-layer-while-averaging-over-a-boundary-digit).
At remaining precision \(u>j+1\) an ordinary jump gives a factor
at most \(1/p\) in the averaged primitive square sum. Indeed the
top digit of the start varies freely, the reduced suffix depends
only on the lower \(u-1\) digits, and the sum over that digit
and all numerator lifts for a fixed suffix numerator is at most
one. Preselecting the representative of each mixed label and
applying convexity permits the law used here. For \(u\le j+1\)
an ordinary jump costs at most one by the uniform first digit.

At a jump of depth \(g\ge2\) strictly before \(Y\), the cost
is at most \(p^{g-2}\), including for a test ending in that
jump. In fact with a suffix, the lifts for each fixed suffix
numerator form a coset of the \(p^g\) frequencies on the layer.
Summing squared amplitudes on this coset costs at most
\(p^g\Pr(V=V'\bmod p^g)\) by orthogonality, for the local template
value \(V\). Its reduction modulo \(p^2\) is uniform by the mixed
labels. If \(u\le g\) use the full sum through \(u\) instead,
bounded by \(p^{\max(0,u-2)}\). These estimates are pointwise,
so any remaining free start digits still average uniformly in
the reduced suffix. At \(Y\) charge at most \(p^i\).

Let the \(g\)'s below range over the encountered jumps of size
at least two strictly before \(Y\), using full sizes even for
a partial jump. Among the first \(l-j-1\) precision steps at
least \(l-j-1-\sum g\) get the ordinary saving. The last \(i\)
digits at \(Y\) are already outside those steps. Thus
\[
 \mathbb E Z_l(Y-x)
    \le p^{-l+j+1+i+\sum (2g-2)}.
\]
A negative count of guaranteed savings is harmless. There are
at most \(l-i\) layer endpoints encountered before \(Y\).
Among consecutive multiples of \(p\) of this length the excess
valuations sum to at most
\[
             \sum(g-1)\le (l-i)/(p-1)+O_p(\log(2a)).
\]
Indeed for powers \(p^d,\ d\ge2\), count at most
\((l-i)/p^{d-1}+1\) multiples and stop at
\(d\le\log_p(S+pa)\). Since \(2/(p-1)=1/128\), the exponent
in the expected cost is at most
\[
          -(127/128)(l-i)+j+O_p(\log(2a))
           \le -(127/128)a+(255/128)j+O_p(\log(2a)).
\]
For each fixed offset and length the actual endpoints are a
subset of a full period modulo \(p^a\), so use nonnegativity
to count over the period. There are at most \(p^{a-j}\) such
endpoints, polynomially many offsets and lengths, and eight
templates. The trivial clipped bound per cell is polynomial in
\(a\), also for \(j=a\). This proves (2).

## From digit costs to a uniform probability

**Lemma (Starting and continuing a block at low cost).**
Put \(\gamma=59/64\). There is \(H=O_p(a^\gamma\log^2(2a))\),
with \(H\ge1\), such that for every nonempty block of consecutive
cells, through its initial \(a\) digits each template has
\(C_a\le p^H\), and the full law has \(m_a(y)\ge p^{-H}\)
for every label. If the total digit cost in the block is at most
\(\epsilon=p^{-3H}/8\), then at its entire precision \(d\)
one has \(m_d(y)\ge p^{-H}/2\) for every \(y\).

**Proof.** Write \(n\) for its left end. The first \(S/p\) sites
already reach \(a\) digits. All jumps there have depth at most
\(c-1\), and the start is safe for their caps. The
[fractional-moment proof](ERDOS_404_FREQUENCY_TREE.md#a-searchable-spectrum-at-the-actual-boundary)
applied with scale \(c-1\) gives
\(\log_p C_a=O_p(c^2(S/p)^{43/64}+c)\) by monotonicity.
For the lower bound apply the
[small-interval partition](ERDOS_404_MATCHED_FREQUENCY_PATHS.md#a-pool-and-a-single-law-for-every-suffix)
at that same scale to \([n,n+S/p)\). To check its use here,
this is a whole aligned period with both cuts forced and safe
relative to the jumps of this interval. In the chunk proof the
only inputs are the depth bound \(c-1\), the counts of caps
at each depth, the two complete-period averages and the sliding
cost estimate for subintervals. Each holds here. The full-support
template choice obeys the same averaged estimate by convexity.
The resulting total bad length and number of good intervals are
\(O_p(c^2(S/p)^\gamma)\). A good interval has normalized mass
at least \(1/2\) everywhere by the two-template bound. In a bad
interval a witness exists by the safe left cut and the earlier
binary covers. Keep its actual probability, at least \(p^{-L}\)
for length \(L\). Multiplying these lower bounds and projecting
to the first \(a\) digits proves the assertion, since \(S=O_p(a)\).

For the continuation, the relative increments beyond digit \(a\)
are bounded by their digit costs, since no clipping is active.
For each template \(C_d-C_a\le p^H(\exp(\epsilon)-1)\).
By inversion the difference between the normalized full mass
at a label and its mass through \(a\) digits is bounded by the
absolute sum over orders above \(p^a\). Apply Cauchy–Schwarz
to two templates, bounding the other amplitudes by one. This
costs at most \(2p^H\epsilon\le p^{-H}/2\), as claimed.

**Theorem (Uniform lower mass on the interior of a prescribed window).**
Throughout the aligned interval above, at every label,
\[
                 m_D(y)\ge p^{-o_p(W^\xi)},                    \tag{3}
\]
where
\[
 \begin{array}{c|c|c}
 \text{earlier hypothesis}&\text{price exponent }\tau&\xi\\ \hline
 \text{binary}&1&385/512\\
 \text{probability}&43/64&43/64 .
 \end{array}
\]

**Proof.** Mark a cell if its cost exceeds \(\epsilon/2\).
By (1) there are at most \(p^{(1-\beta)a+o_p(a)}\) such cells.
At each marked endpoint \(Y\) of depth \(j\) use the interval
of length \(\max(S,U_j)\) ending there. If \(U_j\le S\), all
labels have witnesses in the cell. The earlier jumps of depth
\(d\) there fit because the cell starts at an \(S\)-multiple,
and the terminal cap fits by assumption. Pay recursively through
the actual start of each last cover. This costs at most \(S\)
in negative log normalized mass.

For \(U_j>S\) the length is a power of \(p\) dividing \(Y\),
since \(j>18\) for large \(a\). It fits because \(Y-A\ge p^j\).
Its cost is at most \(C U_j^\tau\) by the earlier hypothesis,
using the probability of one witness in the binary case.
All selected intervals are aligned powers of \(p\), so keeping
only the maximal ones yields disjoint intervals covering every
mark. In particular a marked cell need not make a separate
payment if it lies inside a larger selected interval.

On the remaining runs take greedy maximal blocks of cost at
most \(\epsilon\). Two consecutive blocks in a run together
cost more than \(\epsilon\). Thus (1) bounds their number by
\(p^{(1-\beta)a+o_p(a)}\), including the run ends. The preceding
lemma bounds the price per block by \(H+1\).

It remains to pay for the large selected intervals. By (2), and
using \(U_j\le p^{j/2}\), their combined price is at most
\[
 p^{o_p(a)} \sum_{c<j\le a}
 p^{a-j+\tau j/2}
 \min\{1,p^{-(127/128)a+(255/128)j}\}
 \ \le\ p^{[1-(127/255)(1-\tau/2)]a+o_p(a)}.                       \tag{4}
\]
The two linear exponents meet at \(j=127a/255\), with the
minimum increasing before that point and decreasing afterwards.
The resulting exponents are
\(383/510<385/512\) and \(257/384<43/64\), respectively.
Also \(1-\beta<43/64\). All overheads, including \(1/\epsilon\),
fit within the strict margins. Multiply the normalized lower
bounds in physical order. This gives (3) uniformly in the target
and endpoints.

## The fine shell at a prescribed failure

Take \(R\le r<2R\), \(R=19\cdot2^i\), \(a=\lfloor R/2\rfloor\),
\(s=R-1,\ W=p^a\). Fix any \(p^r\mid N,\ N>0\). Put
\[
 A=N-W,\quad D=J(N-1)-J(A),\quad F=D+r,\quad Q=p^F,\quad q=p^{D+s}.
\]
Assume the chosen earlier hypothesis through \(s\). In the
**binary** case suppose \(y\bmod Q\) is missed. In the
**probability** case suppose
\[
                       Q\Pr_\rho(Z=y)<p^{-C W^\eta}.               \tag{5}
\]
Here \(\rho\) is always the full law, including on the terminal sites.

Use the [matched frequency tree](ERDOS_404_MATCHED_FREQUENCY_PATHS.md)
with \(P=p^{\lceil a/2\rceil},\ X=N-2P,\ b=r+J(2P-1)\).
Keep its pool of \(\gg_p P\) sites in \([X,N-P)\) and its uniform
pool-free terminal section on \([X,N)\). Use **exactly** \(\rho\)
on \([A,X)\). Denote this product law with the section by
\(\lambda\), write \(U=q\Pr_\lambda(Z=y\bmod q)\), and let
\[
 \Phi_l(v)=U^{-1}
   \sum_{\substack{k\bmod Q\\k\equiv v\bmod p^l}}
                 e(-ky/Q)\widehat\lambda(k),\qquad e(x)=\exp(2\pi i x).
\]
Here \(p^{r-s}\nmid v\) and \(l\ge b\). Each site in the pool
is unused by all masks of \(\lambda\). This law is fixed before
the frequency analysis and requires no deletions in the inherited
cover. All valuation comparisons below use \(v_p(N-d)=v_p(d)\)
for \(0<d\le W\), including when \(v_p(N)>r\).

**Theorem (Many matched fine paths under a binary or probability failure).**
Under the corresponding assumptions, for sufficiently large \(a\)
there are more than \(W^{\xi-1/2}\) fine frequencies \(k\bmod Q\)
distinct modulo \(p^b\), each with
\[
 \sum_{n=A}^{N-1}\sin^2(\pi k(n!/A!)/Q)=O_p(W^\xi),\qquad
                   |\Phi_F(k)|\ge p^{-O_p(W^\xi)} .               \tag{6}
\]
Thus the full-window prefix count exponents are \(129/512\)
in the binary case and \(11/64\) in the probability case.
More generally, for any integer \(0\le K\le W^{\xi-1/2}\)
there are at least \(K+1\) different roots whose extensions
simultaneously satisfy, with \(T=p^j,\ \lceil a/2\rceil<j\le a\)
and \(l=r+J(T-1)\),
\[
 \sum_{n=N-T}^{N-1}\sin^2(\pi k(n!/A!)/Q)
       +\log_p^+(1/|\Phi_l(k\bmod p^l)|)
            =O_p(T^\xi+P(K+1)).                                    \tag{7}
\]
Here \(\log_p^+(u)=\max(0,\log_p u)\).
The same energy bound holds for every integer \(1\le T\le W\).

**Proof.** The interval \([N-T,X)\) starts at a multiple of \(p^j\)
and ends on its short grid since \(p^{\lceil\log_p j\rceil+2}\mid P\)
for large \(a\). Its jumps have depth at most \(j\). It qualifies
for (3) at scale \(j\), also for \(T=W\). The uniform terminal
section makes \(U\) invariant under every pool shift and gives
\[
             U\ge p^{-o_p(W^\xi)}.
\]
Use inversion at \(y-x\) for any pool subset sum \(x\).
In the binary case the left side in the next estimate is zero.
In the probability case the translated law is dominated by
\(p^{2P}\rho\) on masks, since each terminal assignment under
\(\rho\) has probability at least \(p^{-2P}\). Consequently
\[
 \left|1+\sum_{v\ {\rm fine}\bmod p^b}\Phi_b(v)e(vx/Q)\right|
 = Q\Pr_\lambda(Z=y-x)/U
 \le p^{-C W^\eta+2P+o_p(W^\eta)}.                                \tag{8}
\]
The rightmost bound uses (5) only in the probability case.
For \(V=p^{bK}\), this is at most \(1/(4V)\) for large \(a\).
Indeed \(P\le\sqrt{pW}\) and \(b\le r+2P/(p-1)\le\sqrt W\)
eventually, so \(bK\le W^\eta\) in that case.

Delete any \(K\) or fewer roots using the signed filter of the
matched-cut lemma, with total variation at most \(V\). Its mass
is one. By (8) the residual on the surviving roots must have
absolute value at least \(3/4\) after filtering. Hence on **any**
cut outside those deleted roots,
\[
                     \sum|\Phi_l(v)|\ge 3/(4V).                    \tag{9}
\]
This handles an attainable but very unlikely target as well.

At each tested suffix, (1) of the matched tree factors out
the suffix amplitude. Use (3) on \([N-T,X)\) and the uniform
section to pay after the match at \(N-T\). As in (5) there,
\[
        |\Phi_l(v)|\le p^{o_p(T^\xi)}
                         |\widehat\lambda_{\rm suffix}(v)|.
\]
For each template write \(f_i\) for its absolute amplitude just on
\([N-T,X)\). Hölder and the
[frequency-tree bound (1)](ERDOS_404_FREQUENCY_TREE.md#a-searchable-spectrum-at-the-actual-boundary)
give
\[
 \sum_{v\bmod p^l}\prod_{i=1}^{8} f_i(v)^{1/4}
              \le p^{b+O_p(j+j^2p^{(1-\beta)j})}.
\]
Indeed fix the low \(b\) frequency digits and sum each template's
squares over their lifts. In local units these are all frequencies
modulo \(p^{l-b}\) with a common real shift, since the normalizing
unit permutes the lifts. Orthogonality restricts to collisions
modulo \(p^{l-b}\), and dropping the remaining phase bounds the
sum by \(C_{l-b}\). Use (1) above for the cost, then sum over the
\(p^b\) initial choices. The suffix amplitude to the power
\(1/4\) is at most this product inside the sum. The amplitude
itself is bounded by the product times
\(\exp(-\delta^2(E_T(v)-2P))\), where \(E_T\) is the displayed
energy in (7). This follows by the empty and singleton pairs in
the [all-site estimate](ERDOS_404_SLIDING_LEVELS.md#a-binary-test-at-a-first-failed-depth),
charging the terminal sites one each.

In particular for \(B_j=O_p(T^\xi+P)\) sufficiently large,
both \(\sum|\Phi_l|^{1/4}\) and
\(\sum|\Phi_l|\exp(\delta^2(E_T-2P))\) are bounded by \(\exp(B_j)\).
Take \(t=\log(8(a+1)V)\). Prune on the first occurrence of
\[
 E_T>2P+\delta^{-2}(B_j+t)
     \quad\text{or}\quad |\Phi_l|\le\exp(-4(B_j+t)/3).
\]
Each condition costs at most \(e^{-t}\) absolute mass per level.
First removals thus cost at most \(1/(4V)\). If at most \(K\)
roots survived, deleting them would contradict (9) on the cut
of first removals. The remaining paths satisfy (7), since
\(\log V=O_p(PK)\). Round intermediate lengths up to the next
power of \(p\), using nonnegativity and the trivial bound for
\(T\le P\). Taking the largest allowed integer \(K\) gives (6).

## Scope

The strengthened induction asks for a quantitative lower bound
even at attainable labels. It is legitimate to test its **first**
failure under the stronger earlier hypotheses. One cannot infer
those hypotheses from the binary covers at arbitrary depths.
In both versions the earlier probability payment concerns all
digits **before** the new fine shell. There is still no bound
excluding the simultaneous low-energy paths (7) for the actual
factorials. An asymptotic exclusion would also need the intervening
finite bridge from eighteen. No conclusion of infinite divisibility
is drawn.

## Replaying the arithmetic

From the repository root, build and run the
[integer checker](verify_erdos404_interior_mass.cpp) with GCC 13
or compatible C++17 with 128-bit integer support.

    g++ -std=c++17 -O3 research/factorial/verify_erdos404_interior_mass.cpp -o /tmp/interior404
    /tmp/interior404

It checks the rational margins in (1)–(4) at 257. As a separate
small regression it constructs one binary representative per mixed
label on 17 sites at \(p=17\). It uses the actual three factorial
layers before \(Y\), at precision five, consuming one digit at
each of the first two layers and three at the last. Through one
less digit the law is uniform, by the uniformity through two
digits per layer. Difference histograms count the collisions,
including the changing unit between the first and second layers.

| \(Y\) | \(p^3 Z_3\) last layer | \(p^8 Z_4\) last two | \(p^{13}\sum Z_5\) all three |
|---|---:|---:|---:|
| \(p^3+p^4v,\ 0\le v<p\) | 3948 | 27981172 | 2328624946714 |
| \(p^4\) | 3948 | 17381196 | 87369488500 |

In the first row the suffix is fixed and the checker verifies
\(\sum_v Z_5\le Z_4\), giving the averaged saving. In the second
row the test ends partway through the jump and uses \(Z_5\le Z_4\)
without a free digit. These checks test the step used in (2).
They do not estimate the asymptotic cutoff or certify another depth.
