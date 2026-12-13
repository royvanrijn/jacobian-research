# The terminal masks at one prescribed boundary

The [wide carry construction](ERDOS_404_WIDE_CARRY_REPAIR.md) supplies
every projected carry at suitable cuts. Here we examine the other end
of the window. We give one probability law on actual binary terminal
masks with a simultaneous gap at **every** nonprincipal character,
including the last conductor. At a first failed depth the gap in
squared amplitude is of order at least \((\log r/r)^2\).
The estimate also applies after an arbitrary compatible earlier
payment. Conditioning on the remaining coarse label costs a further
factor, which we keep explicitly below.

The main arithmetic fact is a bound on the number of copies of
the terminal mask set needed to cover a group. The copies are an
analytical device. Only one of them is drawn for the binary law.
Reusing their sites to represent a target directly would permit
repeated factorials.

## A short terminal interval

Write \(p=257\), \(J(n)=v_p(n!)\), \(r\ge18\) and fix any positive
\(N\) divisible by \(p^r\). Set
\[
 L=\min\{l\ge1:l!/p^{J(l)}\ge p^r\}.
\]
Take \(L+1\le W\le pr/2\), \(A=N-W\), \(D=J(W-1)\) and
\(Q=p^{D+r}\). In particular \(D<r\).
The integer \(l!/p^{J(l)}\) is nondecreasing. Thus
\((W-1)!\ge Q\). Put
\[
 P_i(X)=\prod_{k=1}^i(X-W+k),\qquad 0\le i<W,
 \qquad S_N=\left\{\sum_{i=0}^{W-1}\epsilon_i P_i(N)
                   \bmod Q:\epsilon_i\in\{0,1\}\right\}.
\]
Here \(P_i(N)=(A+i)!/A!\), and \(J(N-1)-J(A)=D\) since
\(v_p(N-d)=v_p(d)\) for \(0<d<W\). Write \(kS_N\) for the
sum of \(k\) copies of the set. This permits exactly coefficients
from \(0\) to \(k\) at each site, since a coefficient \(c\) can be
split into one bit in each of the first \(c\) copies.

**Lemma (A complete sum of terminal masks from one low payment).**
Suppose the first \(W-1\) weights at zero, with coefficients
in \(\{0,\ldots,B\}\), cover modulo \(p^D\).
Take \(B=0\) if \(D=0\). Then
\[
                   K S_N=\mathbb Z/Q,\qquad K=W-2+WB .
\]
For each target the **same list of \(K\) masks** works for all
\(N\) divisible by \(p^r\). If \(p^{r+D}\mid N\), just \(W-2\)
masks suffice without a low-payment hypothesis.

At zero the weights have alternating signs and magnitudes
\(a_i=(W-1)!/(W-1-i)!\). For \(0\le i<W-1\) put \(d_i=W-1-i\).
Use digits \(0\le c_i<d_i\), and set \(c_{W-1}=0\).
The sums of \(c_i a_i\) run over the integers from zero to
\((W-1)!-1\), by successive division with radices \(d_i\).
The last radix one contributes just zero. Reversing the digits
on negative weights translates this entire interval. Hence for
any target \(t\bmod Q\) there is such a polynomial
\(V=\sum_i c_iP_i\) with \(V(0)\equiv t\bmod Q\).

Choose \(Z=\sum_{i<W-1}z_iP_i\) with \(0\le z_i\le B\)
so that \(Z(0)\equiv-V'(0)\bmod p^D\).
The exact recurrence gives
\[
                  X P_i(X)=d_iP_i(X)+P_{i+1}(X).
\]
Consequently \(V+XZ\) uses only existing sites with nonnegative
coefficients at most \(W-2+WB\). Its constant is the prescribed
one and its linear term vanishes modulo \(p^D\). All higher terms
at \(N\) vanish modulo \(Q\), since \(2r\ge D+r\). This proves
the lemma, including the case \(N/p^r\equiv0\bmod p\). At the
stronger divisibility \(p^{r+D}\mid N\) one may omit \(Z\).

This uses the [factorial correction identity](ERDOS_404_POSITIVE_CARRIES.md)
on the derivative of **one whole mixed-radix expansion**. The cost
of the second step is governed by smaller interior jumps. There is
no second call at the large terminal depth.

## Choosing the width

**Theorem (Linear unconditional diameter and critical-width diameter at a first failure).**
There are \(p\)-aligned widths \(W=W_r\) as above, with
\(W\sim r/\log_p r\), for which the preceding representation
uses at most \(400r\) masks unconditionally. At a first failure
of the [wide-window induction](ERDOS_404_WIDE_CARRY_REPAIR.md#many-different-matched-requests-in-every-projected-class)
one can choose a width of the same asymptotic size with
\(K\le 2W-2\). The latter proof needs the binary hypotheses
only through depth \(\lfloor\log_p(W-1)\rfloor\), well below \(r\).
These claims apply at all divisible boundaries.

Here are the placements for the two assertions. In the unconditional
argument use caps \(V_j=pj\) for smaller depths. In the binary
argument use \(V_j=pj\) through seventeen and
\(V_j=p^2\lfloor p^{j-2}/j^4\rfloor\) thereafter. Both have
\(\sum_{j\ge2}V_j/p^j<0.008\).
Choose the least multiple \(W\) of \(p\) at least \(L+1\)
such that \(A=N-W\) is strictly inside no interval
\([Y-V_j,Y)\) with \(A<Y<N\) of depth \(j=v_p(Y)\ge2\).
For \(W\le pr/2\) all these tests use \(j=v_p(N-Y)\)
independently of \(N\).

Such a width exists below or at \(pr/2\). Indeed
\(n=\lfloor pr/4\rfloor-1\) has
\(\log_p(n!)-J(n)>r\) by using just the last half of its factors,
each exceeding \(p\), and \(J(n)\le n/256\).
On the grid up to \(pr/2\) the number of unsafe starts is at most
\((r/2)\sum_{j\ge2}V_j/p^j\), counting endpoints and at most
\(V_j/p\) forbidden grid points per endpoint. There are more
candidates between \(pr/4\) and \(pr/2\) than this loss.

For the low payment, cover through \(J(N-p)-J(A)=D\)
by induction on the multiples of \(p\) in \([A,N-p]\).
At each higher interior jump, first pay through the start of
its smaller window and use that window. Safety guarantees room.
At a depth-one jump one ordinary layer suffices. Disjointness
holds in each individual composition, since the prefix ends
before the next window begins. No site with index \(N-1\)
is used. The low payment transfers to the weight polynomials at
zero by \(D<r\). In the binary case this gives \(B=1\)
when needed, using the [verified base](ERDOS_404_DEPTH17_UNIFORM.md)
and the stated smaller binary covers.

For clarity, the asymptotics of the width do not require a constant
factor enlargement of \(L\). Integration of \(\log x\) and
\(J(l)\le l/256\) give \(L\sim r/\log_p r\).
In \([L+1,L+H]\), with \(H=o(L)\), there are at most
\[
 \frac Hp\sum_{j\ge2}\frac{V_j}{p^j}
              +3\sum_{2\le j\le \log_p(2L)} V_j/p
\]
unsafe grid points. At each depth count endpoints in an interval
enlarged by \(V_j<p^j\). The second sum is
\(O_p((\log L)^2+L/(\log L)^4)\), by splitting the exponential
sum at half its final index. Thus \(H=\lceil L/(\log L)^2\rceil\)
suffices for large \(r\). In particular
\(W-L=o(L/\log L)\).

### Controlling the recursion without any binary conjecture

In the unconditional argument let \(K_j\) be an available
coefficient bound for the local problem at depth \(j\) in
width at most \(pj\). Take \(K_j=1\) through seventeen,
using the uniform certificates. At \(r\) the low payment just
proved permits \(B=\max_{1\le j\le s} K_j\), where
\(s=\lfloor\log_p(W-1)\rfloor\), with empty maximum zero.
We prove
\[
                    K_r+1\le400\max(1,r-4).
\]
If \(s\le17\), the lemma gives \(K_r+1\le 2W\le pr\),
which suffices for \(r\ge18\). If \(s>17\), we have
\(r>p^{17}\) from \(W\le pr/2\). Put \(z=\log_p r\)
and \(v=z-\log_p z\). Then
\[
              W\le r/(v-2),\qquad s\le v+1 .
\]
For the first inequality put \(n=\lfloor r/(v-1)\rfloor\).
Since \(n\ge r/z\), integration gives
\(\log_p(n!)-J(n)\ge n(v-1/\log p-1/256)>r\).
There is a safe grid position from \(n+1\) to
\(\lfloor r/(v-2)\rfloor\): the interval has length at least
\(r/z^2-2\), while the additive loss in the preceding
grid count with linear caps is at most \(3(z+2)^2\) grid
points. Here \(r/z^2>100p(z+2)^2\) for \(z\ge17\).
The second inequality follows by taking logarithms and using
\(z/(v-2)<p\). Hence \(W(s-4)\le r(v-3)/(v-2)\le r-4\).
The recursion closes since \(K_r+1\le W(B+1)\).

**Corollary (Logarithmic positive multiplicities at 257).**
Every \(x\in\mathbb Z_{257}\) is a convergent factorial series
\(\sum_{n\ge1}c_n n!\) with either prescribed choice \(c_1=0,1\)
and nonnegative integer coefficients \(c_n=O(\log(n+2))\).
For \(x=0\) and \(c_1=1\) the support is infinite.

Indeed \(2!\) is a unit, so a coefficient at \(2!\) fixes
the first digit. Induct up to each positive multiple \(Y\)
of \(p\), covering modulo \(p^{J(Y)}\) from sites before \(Y\).
For \(Y>p\) use the local construction at \(j=v_p(Y)\)
after paying the prefix up to the aligned start of its window.
For \(j=1\) the window starts at \(Y-p\), and for \(j\ge2\)
we have \(Y-pj\ge p\). The prefix may be recomputed.
Each finite representation is a concatenation on disjoint
intervals. A coefficient used at site \(n\) is at most \(400j\)
with \(p^j\le Y\le n+pj\), hence \(O(\log(n+2))\) uniformly.
Take a coordinatewise convergent subsequence of these choices.
The valuations of the factorials tend to infinity and a finite
positive sum cannot equal zero in \(\mathbb Z_p\).
This improves the [positive-multiplicity bound](ERDOS_404_POSITIVE_CARRIES.md)
at this prime. It does not impose distinctness.

## The cost of the short interval is real

**Proposition (Multiplicity obstruction at the critical length).**
Use either of the two least safe widths above. As \(r\) tends
to infinity, any \(k\) with \(kS_N=\mathbb Z/Q\) satisfies
\(k>0.8W\), uniformly in \(N\). At \(p^{D+r}\mid N\) one needs
\(k\ge(1-o(1))W\). Thus the constant-only construction at those
boundaries is asymptotically sharp for this interval.

By minimality of \(L\) the last step of \(l!/p^{J(l)}\) overshoots
\(p^r\) by a factor at most \(L\). Since \(W-L=o(L/\log L)\),
\[
                       \log Q=\log((W-1)!)+o(W)
\]
with natural logarithms. Fix \(0<c<1\), put \(k=\lfloor cW\rfloor\)
and consider the last \(k+2\) sites. In their own normalization
their full precision is \(r+J(k+1)\). Their sums modulo \(p^r\)
are exactly the sums at zero, occupying an integer interval
of length at most \(3k(k+1)!\) before reduction by the sum of
the reciprocal factorials. Each has at most \(p^{J(k+1)}\)
lifts. At \(p^{D+r}\mid N\) the actual sums at full precision
are already the constants, so this extra factor can be omitted.
Counting all possibilities on the preceding sites gives
\[
 |kS_N|\le(k+1)^{W-k-2}(1+3k(k+1)!)p^{J(k+1)}.
\]
Using \(\log(n!)=n\log n-n+O(\log(n+1))\) by integral comparison,
\[
 \frac1W\log(|kS_N|/Q)
 \le \log c+1-c+\frac{c\log p}{p-1}+o(1).
\]
The right hand side is eventually negative at \(c=0.8\).
Without the penultimate term it is eventually negative for
every fixed \(c<1\). Smaller \(k\) cannot increase the support.
This excludes a direct inference of binary coverage on the short
interval. It puts no upper bound on the wider earlier requests.

## One legal draw and the prescribed final digit

**Proposition (Simultaneous contraction on the full terminal spectrum).**
For the same widths one probability law \(\sigma\) on binary masks
of the terminal interval satisfies at **every** \(p^r\)-divisible
boundary and every \(a\ne0\bmod Q\)
\[
     |\widehat\sigma_N(a)|^2\le 1-K^{-2}.
\]
Here \(\sigma_N\) denotes its sum distribution at \(N\) and
\(\widehat\sigma_N(a)=\mathbb E\exp(2\pi i a X/Q)\). In particular
the loss is at least \(1/(400r)^2\) unconditionally, and at least
\(1/(2W-2)^2\) with the smaller binary hypotheses. The ordinary
independent fair bits on the **same sites** also satisfy
\[
 E_N(a)=\sum_{i<W}\sin^2(\pi aP_i(N)/Q)\ge\frac1{2WK^2},
 \qquad
 \prod_{i<W}\cos^2(\pi aP_i(N)/Q)
                 \le\exp(-1/(2WK^2)).
\]

For each uniform \(t\in\mathbb Z/Q\) take the constructed
\(K\)-tuple and draw one uniformly random column. This defines
\(\sigma\). To prove the bound, take two independent tuples
for independent uniform targets, writing \(Z_i,Z_i'\) for the
character values at their columns. The product in each tuple
is the character at its target. Telescoping and Cauchy–Schwarz
give
\[
 2=\mathbb E\left|\prod Z_i-\prod Z_i'\right|^2
   \le K\sum_i\mathbb E|Z_i-Z_i'|^2
   =2K\sum_i(1-|\mathbb E Z_i|^2)
   \le 2K^2(1-|\widehat\sigma_N(a)|^2).
\]
The law need not be a product within a mask. For the fair-bit
statement, compare the character at a uniform target with one.
Each target is a product of site phases raised to powers at most
\(K\). Telescoping gives squared distance at most
\(4WK^2 E_N(a)\) and its mean is two. Apply \(1-y\le e^{-y}\).
These estimates use no average over \(N\), and remain valid on
restricting to any subset of the nonprincipal characters.

### The cost of matching

Take a longer window before \(N\), and first pay a prescribed
label below the valuation of \(A!\) on sites before \(A\).
Let \(\rho\) be any law of compatible earlier values in the
remaining \(A!\) units modulo \(Q\), after subtracting the low
label. It can put all its mass on a selection of witnesses.
The sites are disjoint from the terminal masks. Write
\[
 q=Q/p,\quad \nu=\rho*\sigma_N,\quad
 w_b=\sum_{z\bmod p}\nu(b+qz),\quad
 \mu_b(z)=\nu(b+qz)/w_b
\]
when \(w_b>0\). For any prescribed \(b\bmod q\), put
\[
 M_t=\sum_{a\equiv t\bmod p}{}'|\widehat\rho(a)|,\quad
 \kappa=\sqrt{1-K^{-2}},
\]
where the prime omits \(a=0\). Then
\[
 q w_b\ge1-\kappa M_0,\qquad
 (q w_b)^2\left(p\sum_z\mu_b(z)^2-1\right)
             \le\kappa^2\sum_{t=1}^{p-1} M_t^2 .
\]
Indeed \(q\sum_z\nu(b+qz)e^{2\pi i tz/p}\) equals the sum of
\(\widehat\rho(a)\widehat\sigma_N(a)e^{-2\pi i ab/Q}\) over
\(a\equiv t\bmod p\). Apply the triangle inequality and digit
Parseval. A missing final digit at this label forces
\[
          M_0+\sqrt{(p-1)\sum_{t=1}^{p-1}M_t^2}
                      \ \ge\ 1/\kappa
\]
for every admissible earlier law. This also covers \(w_b=0\)
by the first inequality. Otherwise it follows from
\(\sum_z\mu_b(z)^2\ge1/(p-1)\). The contraction theorem controls
the individual factors in these alias sums. It does not show
that the sum stays small when the required lower digits are fixed.

## The forced pattern on the earlier side

**Proposition (Many absent earlier values per residue at a failed lift).**
Suppose the binary induction holds at smaller depths in the wide
caps and use its least safe short width. Fix the low payment
request through the valuation of \(A!\). Let \(Y\subseteq\mathbb Z/Q\)
consist of **all** earlier outputs consistent with that request,
in the same coordinates as \(\rho\). If one target \(z\) is
missing, then \(Y\) omits \(z-S_N\). For sufficiently large \(r\)
this forces at least \(2^{0.92W}\) absent earlier values in
**each** residue modulo \(p^D\), distinct even modulo \(q\).
If the longer window covers the predecessor precision,
then also \(|Y|\ge q\,2^{-W}=p^{r-o(r)}\).

For the last assertion \(Y+S_N\) projects onto all \(q\)
labels and \(|S_N|\le2^W\). For the first assertion disjointness
forces the omission of every indicated value. To count the
values, protect the interior reservations in the short window
and the nine ordinary anchors of each untouched layer, as in
the [earlier carry construction](ERDOS_404_WIDE_CARRY_REPAIR.md#placement-and-site-accounting).
They supply every low payment through \(D\) on separate sites.
The marked length is at most \(0.008W\) by counting the positive
endpoint distances divisible by \(p^j\). There are at most
\(9W/p\) anchor sites.

Retain the free sites in the first
\(m=\lfloor(r-2)/\log_p W\rfloor\) positions. Here \(m\sim W\),
and \(m<W-2\) for large \(r\), since \((W-1)!\ge p^{D+r}\).
All their binary sums are distinct modulo \(p^r\). At zero
successive magnitudes increase by factors at least two,
and the absolute difference is at most \(2W^m<p^r\).
The actual values agree with these modulo \(p^r\).
Retain a largest class of such masks modulo \(p^D\), with at least
\[
    2^{m-(0.008+9/p)W}p^{-D}>2^{0.92W}
\]
elements for large \(r\), using
\(1-0.008-9/p-(\log_2 p)/256>0.92\).
For each desired residue use one fixed reserved payment to move
this class there. Addition preserves distinctness modulo \(q\)
since \(D\ge1\). The translated missing sets in the different
residues therefore share the same differences.

This is the reverse direction of the
[forced holes on the terminal side](ERDOS_404_WIDE_CARRY_REPAIR.md#what-one-failed-lift-would-force).
Both requirements apply to the same failed full target whenever
both cuts are available. They do not allow treating the earlier
values and the omitted translates as independent random sets.

## Exact test at the first new depth

**Proposition (Seven copies have no final change on the critical 39 sites).**
At \(r=18\) one has \(37!<p^{18}\le38!\).
Use the last \(39\) sites, so \(D=0\), \(Q=p^{18}\),
\(q=p^{17}\). This shorter start inside the terminal layer
does not require a separate anchor payment. Write \(S=S_N\).
For **every** \(p^{18}\)-divisible boundary the following
table describes the actual signed directions
\[
             \{v\bmod p:qv\in kS-kS\}.
\]

| \(k\) | Positive integer multipliers of \(q\) before reduction | Directions including zero |
|---:|---:|---:|
| 7 | 0 | 1 |
| 8 | 1 | 3 |
| 9 | 66 | 109 |
| 10 | 437 | 253 |
| 11 | 2,233 | 257 |

Thus reduction modulo \(q\) is injective on the distinct
values of \(7S\). At eight the sole positive multiplier is
\(78\,736\). At ten the four absent directions are
\(74,118,139,183\). At eleven every direction occurs, giving
one binary mask law with
\[
                 \max_{p\nmid a}|\widehat\sigma_N(a)|^2
                         \le 1-1/22^2 .
\]
For this last estimate choose one signed representation of each
\(qv\) by eleven positive and eleven negative columns.
Apply the two-tuple proof to the uniform \(v\), conjugating the
character on negative columns. The product has mean zero at
each primitive frequency. Each column has unchanged absolute
mean under conjugation. Draw uniformly among the 22 **unsigned**
column masks to obtain the law. This does not implement a negative
factorial or combine 22 overlapping masks in a binary witness.
For all nonprincipal characters including the imprimitive ones
the ordinary expansion above gives \(K=37\).

### Integer replay

Run the [checker](verify_erdos404_terminal_diameter.py) from the
repository root with CPython 3.12.

~~~sh
python3 research/factorial/verify_erdos404_terminal_diameter.py
~~~

At zero the weights are \((-1)^i38!/(38-i)!\), \(0\le i\le38\),
and this specialization is exact modulo \(Q\).
In a signed difference reflect the signs of the coefficients.
All digits from \(-k\) to \(k\) are legal differences of site
counts. Test positive multiples of \(q\) up to \(k\) times the
sum of the absolute weights. At each descending radix \(d>2k\)
there is at most one possible digit modulo \(d\). Reject a
centered remainder outside \([-k,k]\), or subtract it and divide
by \(d\). For the remaining radices the sums form the full
integer interval between the extreme sums. In fact the translates
of \([-k,k]\) by consecutive multiples of a radix \(d\le2k+1\)
overlap or abut. The checker reconstructs each positive witness,
checks its integer value with the original signs and includes
the reverse direction as well as zero.

The same checker tests the expansion separately at depths
18, 210, 211, 256, 1024, 4096 and 10000. At each it uses five
specified targets and nine reproducibly sampled ones. Their
widths are below \(p^2\), so all interior jumps are ordinary.
Horner evaluation checks the constant at full precision and
the linear term modulo \(p^D\), including the transition from
zero to one guard digit at depth 211. These sample checks are
not used for the uniform proof.

### A density obstruction with the full terminal set

There are exactly \(6\cdot2^{36}=412\,316\,860\,416\)
distinct elements of \(S\). Reflecting the alternating signs
translates the set of positive sums. The first 36 decisions are
unique by the radices \(38,\ldots,3\), and the last three
weights in their own units are \(1,2,2\), giving the six integers
from zero through five. There are no collisions among these
distinct integer values modulo \(q\) by the table. The checker
counts first digits by cyclic addition of the first 36 weights,
then the six possible last values and the sign translation.
Each residue modulo 257 occurs between \(1\,604\,344\,609\)
and \(1\,604\,346\,959\) times. Thus even a **single** failed
target forces this many absent earlier values per first residue
at this cut, with distinct lower labels.

To test what a density argument alone can achieve, fix a target
\(z\) and take the comparison set \(Y_*=G\setminus(z-S)\)
in \(G=\mathbb Z/Q\). It has at least 256 of 257 digits over
**every** lower label. For the uniform law on \(Y_*\), each
nonprincipal amplitude is at most \(|S|/(Q-|S|)\). Nevertheless
\[
                         Y_*+S=G\setminus\{z\}.
\]
Indeed a missing \(z'\) would imply \(z'-S\subseteq z-S\), hence
equality by cardinality. A nontrivial translation stabilizer
would contain the order-\(p\) subgroup, impossible by injectivity
of \(S\) modulo \(q\). In particular even the full terminal cube
allows a comparison model with all but one output and a failed
prescribed digit. The earlier set in this test is abstract.
Proving that the **factorial** earlier requests cannot avoid
\(z-S\) is the missing step. The finite binary induction still
ends at seventeen.
