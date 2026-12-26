# Binary factorial sums with a sparse set of unpaid digits

Let \(p=257\), \(J(n)=v_p(n!)\), and take the \(p\)-adic metric
with \(|p|_p=1/p\). There are three conclusions.

* Even with \(1!\) prescribed, the compact support of binary
  factorial sums has Hausdorff dimension **one**. Four disjoint
  sets of tail sites each suffice.
* For every target in \(\mathbb Z_p\) one may prescribe the coefficient
  of \(1!\) and keep all other coefficients binary outside one
  target-independent set with \(O(X^{43/64}\log^3 X)\) sites up to
  \(X\). On that set nonnegative multiplicities \(O(\log(n+2))\)
  suffice.
* At a first failure of a specified binary induction, there must
  be a fine character with sublinear total phase energy on **all**
  sites of the window. In the same window, three independent
  sets of actual shifts can each prescribe every digit outside
  a common sparse set, while a separate cover pays the coarse label.

The first two conclusions are unconditional. They leave open whether
the first support contains zero. The third uses the earlier binary
covers and is uniform in the boundary, including higher valuations.
The binary base is [through eighteen](ERDOS_404_DEPTH18_UNIFORM.md).

## One cut for each Fourier level

The [Davis tail argument, Sections 1–3](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/)
uses primitive Fourier squares, averaging in the starting parameter
at sufficiently large primes. [Wang, version 10, Part XX](https://isitsolved.com/journal/2612.01934/erdos-404-v10-four-family-product-cost-fourier-engine)
bounds a four-family increment by a product of two costs and
leaves an infinite tail condition. We use a related product bound
below. No external computer verification is assumed here.

Our key move at this fixed prime is to allow a **different earlier
cut for each digit**, with the same physical law throughout.
Each short window is tested on its last Fourier level alone.
All the windows may overlap. We count the cost over positions
inside the prescribed interval, then use the estimates on a
single system of actual binary choices.

Write a layer as \([n,n+p)\), \(p\mid n\). Its local weights are
\(P_i(n)=\prod_{1\le j\le i}(n+j)\) for \(0\le i<p\).
Use the eight disjoint templates obtained by listing offsets
\(2,\ldots,p-2\) except the ordinary anchors
\(4,9,43,115,143,165,199,211,234\), and taking the first 29
entries of each of the eight cyclic parts. In particular offsets
\(0,1,p-1\) are reserved.

**Lemma (Eight mixed alphabets with correction sites excluded).**
In each template the binary sums of the polynomials \(P_i\) have
all labels
\[
       (P(0)\bmod p^2,\ P'(0)\bmod p)
              \in\mathbb Z/p^2\times\mathbb F_p .
\]
This follows by the [exact bitset replay](verify_erdos404_sliding_levels.py)
using the [mixed-label routines](verify_erdos404_mixed_taylor_layers.py).
Its updates translate the array of reachable labels by the new
weight and take the union with the old array. In each part the count
is \(16\,974\,593=p^3\). Taylor expansion modulo \(p^2\) permutes
these labels at every \(n\) divisible by \(p\).

In each layer and template choose a uniform label at zero. For
labels of singleton masks or the empty mask choose uniformly among
those particular witnesses. Elsewhere fix any representative.
The resulting law is independent of the start. In particular the
empty mask and each singleton have probability at least
\(\delta=1/(30p^3)\). Choices in different layers and templates
are independent.

For an interval \([A,B)\) of layers use \(A!\) units and let \(X\)
be the random sum from a single template repeated in each layer.
For any integer-valued random variable \(X\) put
\[
 C_t(X)=p^t\Pr(X\equiv X'\bmod p^t),\qquad
 Z_t(X)=C_t(X)-C_{t-1}(X)
       =\sum_{p\nmid h\bmod p^t}|\mathbb E e(hX/p^t)|^2,
 \quad e(v)=\exp(2\pi i v).
\]
Here \(X'\) is an independent copy, \(C_0=1\), and the last sum
is over units. The equality is character orthogonality.
Write \(Z_l(n)\) for the value from the first \(l\) layers
starting at \(n\), normalized by \(n!\). Later layers vanish
modulo \(p^l\).

**Lemma (A moving cut bounds a relative collision increment).**
For any cut \(n\) at a layer start with
\(e_0=J(n)-J(A)<t\le J(B)-J(A)\), set \(l=t-e_0\). Then
\[
            \frac{Z_t(X)}{C_{t-1}(X)}\ \le\ Z_l(n).                \tag{1}
\]
To see this, write \(X=Y+p^{e_0}uV\), with earlier sum \(Y\)
independent of the suffix \(V\) in \(n!\) units, and \(p\nmid u\).
For a fixed unit \(h\bmod p^l\), summing the squared amplitudes
of \(Y\) over the lifts \(h+p^l z\bmod p^t\) gives
\[
 p^{e_0}\mathbb E\big[1_{Y=Y'\bmod p^{e_0}}\,
                         e(h(Y-Y')/p^t)\big]\le C_{e_0}(Y).
\]
This real sum is at most the same expression with the phase
removed. Now \(C_{e_0}(Y)=C_{e_0}(X)\le C_{t-1}(X)\).
The suffix factor is constant across the lifts. Multiplication
by \(u\) permutes its unit frequencies and sites at or after \(B\)
are invisible. This proves (1).

## Counting expensive digits inside an actual interval

**Proposition (Sublinear total cost at a prescribed start).**
Take \(a\) large, \(W=p^a\), and \(p\)-aligned \([A,B)\) of
length at most \(pW\). Assume each jump \(v_p(Y)\) at a multiple
of \(p\) in \((A,B]\) is \(O_p(a)\). The last jump may instead
be truncated at a specified \(O_p(a)\) digits, also when the true
valuation is arbitrarily large. Number the digits from 1 to
\(D=J(B)-J(A)\), with this truncation if applicable.
There are costs \(0\le b_t\le1\) satisfying
\[
                 \sum_{t=1}^D b_t=O_p(a^2 W^{43/64}).            \tag{2}
\]
For **every** aligned subinterval of this interval and each of
the eight laws, the relative increment in (1), clipped at one,
is at most \(b_t\) at every digit of that subinterval beyond its
first \(a\) digits. The index \(t\) in \(b_t\) is the absolute
position relative to \(A\). In particular
\(\log_p C_D(X)=O_p(a^2 W^{43/64})\) for each law.

Here is the local estimate used in the proof. At a start \(n\)
uniform among multiples of \(p\bmod p^l\), write \(H\) for the
largest of the valuations of \(n+ip\), \(0\le i\le l\).
When testing \(H\) against a threshold below \(l\), only these
residues are needed. Put \(\beta=21/64\). We have
\[
             \mathbb E\min(1,Z_l(n))
              \le 4(l+1)p^{3-\beta l}.                          \tag{3}
\]
Use any integer lifts for the starts, since \(Z_l\) is periodic.
The bound is trivial for small \(l\) with \(\beta l\le3\).
For \(H=j\le\lfloor\beta l\rfloor\) condition on
\(n\bmod p^{j+1}\), which fixes all jumps in the window.
The sum \(G\) of the jumps of size at least two at steps
\(1,\ldots,l\) satisfies
\[
 v_p(n)+G\le j+1+\theta l,\qquad
 \theta=1/p+1/(p-1)<1/128.                                      \tag{4}
\]
Indeed among \(0,\ldots,l\) there are at most \(l/p^{k-1}+1\)
multiples of \(p^k\) in the progression \(n+ip\). Count \(k=2\)
twice, and \(3,\ldots,j\) once, allowing one more for the start.
For \(j=1\) the bound holds directly.

At precision \(c\), remove the leftmost layer. At an ordinary
jump the sum of squared amplitudes over the \(p\) lifts of a
fixed unit suffix frequency is at most one by uniformity of
the first digit. If \(c>j+1\), its average over the free top
start digit is at most \(1/p\) by the
[ordinary-layer transfer](ERDOS_404_BOUNDARY_AVERAGING.md#removing-a-layer-while-averaging-over-a-boundary-digit).
Specifically the orthogonality proof there gives
\(\sum_{v,z}|L(v,z)|^2\le1\) for one template, with top start
digit \(v\) and numerator lift \(z\). It uses the uniform
Taylor labels and permits the probabilities within each label
above, by averaging over fixed representatives. The suffix
frequency includes the changing unit multiplier. The reduced
suffix depends only on the start modulo \(p^{c-1}\), so the
averaging can be iterated. At an ordinary last digit the
amplitude vanishes. A larger jump of size \(g\) costs at most
\(p^g\) by counting lifts, also if \(c\le g\) and we stop.
At least \(l-(j+1)-G\) ordinary steps get the saving, hence
\[
       \mathbb E[Z_l(n)\mid n\bmod p^{j+1}]
                  \le p^{-l+j+1+2G}.                            \tag{5}
\]
The bound holds when the exponent count of saving steps is
negative as well. Since \(\Pr(H\ge j)\le(l+1)p^{1-j}\),
sum (5) for \(j\le\lfloor\beta l\rfloor\) and charge one above.
The geometric sum uses \(1-2\theta>3\beta\), giving (3).

For the moving cut, let \(e(n)=J(n)-J(A)\), truncating at \(B\)
as specified. At \(t>a\) choose the first grid point \(n\)
with \(e(n)\ge t-a\). If \(e(n)\ge t\), charge one. These cases
come from jumps greater than \(a\), at most \(O_p(1)\) of them,
and cost \(O_p(a)\) digits altogether. Otherwise
\[
          1\le l=t-e(n)\le a,\qquad l>a-v_p(n).
\]
Take \(b_t\) to be the sum of the eight \(Z_l(n)\), clipped
at one. If a subinterval starts at \(A'\) and \(t>e(A')+a\),
then \(n>A'\). Thus (1) applies within that subinterval as well.
Set \(b_t=1\) at the initial \(a\) digits.

For clarity, the selected \(l\) need not be uniform.
Group the starts \(n\bmod p^a\) using \(H\) for **all** the
steps \(0,\ldots,a\). On \(H=j\le\lfloor\beta a\rfloor\),
the test \(l>a-v_p(n)\) is fixed on the conditioning class,
and \(l>j+1\) for large \(a\). By (4) and (5), using the
longer profile to bound \(G\),
\[
       -l+j+1+2G\le -(1-2\theta)a+3j+2.
\]
We may sum over all \(a\) candidate precisions per start.
The same geometric sum as in (3) bounds the mean total
clipped cost per start by \(O_p(a^2p^{-\beta a})\), including
the larger \(H\). There are at most \(p+1\) periods of starts
in the actual interval. Each pair \((n,l)\) accounts for at
most one \(t\). This proves (2). Finally \(C_t/C_{t-1}\le p\)
by refinement, so the logarithm of each ratio is bounded by
a constant times the clipped relative increment. No boundary
exceptions have been removed.


## Four disjoint supports of full dimension

**Theorem (Prescribing a density-one set of digits with binary factorials).**
There are four disjoint sets of tail sites and a common deterministic
set \(E\) of digit positions with
\[
            |E\cap[0,m)|=O_p(m^{43/64}\log^3(m+2)).
\]
On **each** set of sites, binary sums can attain every prescription
of the digits outside \(E\), even after an arbitrary fixed translation
of the sums in \(\mathbb Z_p\). Each compact support has Hausdorff
and box dimension one. In particular this holds for the full binary
support with the coefficient of \(1!\) fixed to one.

Apply (2) to successive \([p^a,p^{a+1})\) starting at a fixed
large \(a_0\). Layer \([Y-p,Y)\) owns positions
\(J(Y-p),\ldots,J(Y)-1\), in absolute zero-based indexing.
Charge all positions below \(J(p^{a_0})\) to \(E\).
In one interval put \(B_*=\sum b_t\). Charge every digit of
a layer costing more than \(1/8\) to \(E\). Split each remaining
run greedily into maximal consecutive blocks costing at most
\(1/8\). There are \(O(1+B_*)\) blocks and charged layers,
since two adjacent blocks in a run together cost more than \(1/8\).
For each block \([n,n')\) charge its first
\(a'=\min(a,d)\) digits to \(E\), where \(d=J(n')-J(n)\).
Each jump costs at most \(a+1\) positions. Thus in this interval
the number charged is \(O_p(a^3 W^{43/64})\). The same bound holds
for the sum of the **whole** jump lengths meeting these charges,
since rounding up costs at most one jump per block. Summing
geometrically proves the count for \(E\), using \(J(n)\asymp_p n\)
for large \(n\), also for a partial last interval.

For any one template on the block, (1) and (2) give
\[
                C_d/C_{a'}\le\exp(1/8)<2.
\]
Indeed each relevant clipped increment is less than one and hence
unclipped. If \(w_x\) are the probabilities of the labels modulo
\(p^{a'}\) and \(c_x\) the conditional collision probabilities
modulo \(p^d\), then
\[
       \frac{\sum w_x^2 c_x}{\sum w_x^2}
                      = p^{a'-d} C_d/C_{a'} .
\]
Some label therefore has more than half of all upper strings
in its support, by Cauchy–Schwarz. Choose such a label separately
in each template. Pair the templates once and for all. Two sets
of density greater than half in a finite group sum to the group,
by intersection with any reflected translate. Each pair thus
gives a complete upper fibre with fixed low label. This persists
on multiplying by the unit \(n!/p^{J(n)}\).

For each pair choose actual witnesses of that fibre, one per
upper string. Subtract the witness of upper string zero as a
reference **in the calculation**. In the original sums one uses
one unaltered binary witness and accounts for the sum of references
as a fixed translation. The differences vanish below position
\(J(n)+a'\) and range over the entire remaining block modulo
\(p^{J(n')}\). Working from low to high now gives the asserted
prescriptions with all carries included. Blocks with \(d=a'\)
can be left empty. No sites are shared between the four pairs.

Give each block an independent uniform upper string. A ball
modulo \(p^m\) has probability at most \(p^{-m+|E\cap[0,m)|}\),
since every paid digit is uniform given earlier blocks and earlier
digits within its block. This holds also for translated sums.
For each \(\alpha<1\) the mass of any such ball is at most a
constant times its diameter to the power \(\alpha\). Summing over
ball covers gives the Hausdorff lower bound, and the ambient
space gives both upper bounds. The supports are compact by
convergence uniform in all binary choices.

## A sparse relaxation that covers every target

**Corollary (Logarithmic multiplicities needed only on a sublinear set).**
There is one set \(T\subset\{2,3,\ldots\}\) with
\[
        |T\cap[1,X]|=O_p(X^{43/64}\log^3(X+2))
\]
such that every \(p\)-adic integer is a sum \(\sum_{n\ge1}c_n n!\)
with \(c_1=1\), \(c_n\in\{0,1\}\) off \(T\), and
\(0\le c_n=O_p(\log(n+2))\) integral on \(T\).

For each jump at \(Y\) of size \(j=v_p(Y)\) meeting the tail
charges in \(E\), include \([Y-pj,Y)\) in \(T\).
The whole-jump count above gives the assertion on \(T\), since
for large \(X\) a window touching \([1,X]\) has \(Y\le 2X\).
Take \(a_0\) large enough to keep all these windows above 2.
Use site 2, also put in \(T\), with a bounded nonnegative coefficient
to pay the fixed initial segment after \(1!\) and the references
have been accounted for.

At each affected jump use the
[linear unconditional diameter](ERDOS_404_TERMINAL_MASK_DIAMETER.md#choosing-the-width)
for \(j\ge18\), and the [finite binary covers](ERDOS_404_DEPTH18_UNIFORM.md)
for \(j<18\). They give, in this window or a shorter one,
a contribution zero below \(J(Y-1)\) with arbitrary digits in
\([J(Y-1),J(Y))\), at cost at most \(400j\) per site.
Indeed in units of the window's initial factorial, request zero
through the earlier precision and the desired multiple at this
jump, adjusting by the initial unit. The shorter binary windows
fit in \(pj\), as in the schedule below.
Use the menu at the start of the jump to set its unpaid prefix.
A paid suffix, if any, is supplied by the binary block beginning
its free digits there. Thus all variable contributions can be
chosen in order of their first possible effect. The reference
translation is fixed in advance. Overlaps with corrections are
allowed on \(T\) and only there.

For a large site \(n\), the relevant endpoints satisfy
\(n<Y\le n+O_p(\log n)\). For fixed \(j\) at most \(O_p(1)\)
multiples of \(p^j\) lie in \((n,n+pj]\). For \(p^j\) exceeding
the length of the common interval there is at most one endpoint
in total, by nesting. The remaining costs sum to
\(O_p((1+\log\log n)^2)\). This proves the claimed logarithmic
bound. A nonzero correction at even one repeated site could
invalidate a binary witness, so this relaxation alone does
not settle the anchored problem.


## A binary test at a first failed depth

For \(1\le j\le18\) use the all-divisible binary base with caps
\(U_j=pj\). The widths in layers are one through depth eight,
two for nine and ten, then \(3,3,4,5,5,8,12,12\).
A cap is only an upper bound on the width of the actual cover.
For \(R=19\cdot 2^i\), \(i\ge0\), use the same width
\(U_r=W=p^a\), \(a=\lfloor R/2\rfloor\), for \(R\le r<2R\).
Take any positive \(N\) divisible by \(p^r\) and put
\[
 A=N-W,\quad D=J(N-1)-J(A)=J(W-1),\quad s=R-1,\quad
 q=p^{D+s},\quad h=r-s,\quad F=D+r .
\]
The goal at level \(r\) is full binary coverage in \(A!\) units
modulo \(p^F\). The formula for \(D\) uses only \(W<p^r\).
Assume the covers through \(s\) at **every divisible boundary**.
No result within the current block of depths is assumed.

**Theorem (Three independent menus and a disjoint payment at one boundary).**
There is a partition of the \(D+s\) coarse positions with at most
\[
                         O_p(a^2 W^{59/64})                      \tag{6}
\]
bad positions. Three disjoint sets of sites each admit at least
\(p^{D+s-g}\) different coarse values, where \(g\) is the
number of bad positions. In each set the good digits can be
specified arbitrarily, also after any translation. A fourth,
disjoint set covers every coarse label. Thus every joint choice
in the first three sets can be matched at **any** prescribed
coarse target. The assertion includes \(p^{r+1}\mid N\).

Call a grid point safe if it lies strictly inside none of the
windows ending at \(A<Y\le N\) with cap \(U_{v_p(Y)}\) for
\(Y<N\) and cap \(U_s\) at \(N\). Only multiples of \(p\)
are used for \(Y\). Here \(v_p(Y)=v_p(N-Y)<a\) at interior
points. In particular \(A\) is safe since \(Y-A\ge p^{v_p(Y)}\)
and \(U_j\le p^j\), and the terminal window fits. From a safe
left endpoint any interval ending at a grid point has full
binary coverage through the corresponding coarse precision.
Indeed pay by induction through the start of the actual cover
of its last jump and then use that cover, whose initial site
is at or after the safe endpoint. Earlier sites stop just
before that initial site. At \(N\) take just the \(s\) digits
of the predecessor, legitimate even at larger valuations.
This argument needs no safety property of those intermediate
starts.

Use (2) with the terminal jump truncated at \(s\). We construct
many safe cuts \(n\) that also satisfy
\[
                 \sum_{l=1}^a\sum_{\text{templates}}
                        \min(1,Z_l(n))\le 1/8 .                  \tag{7}
\]
We give the counts for large \(a\). For any bounded initial
range one may take the whole interval bad, increasing the
constant in (6). This convention gives no lift for such a range.

Divide into chunks of length \(S=p^c\), \(c=\lfloor a/4\rfloor\).
Seek one cut on the \(p^2\)-grid in the first half of each chunk.
Discard chunks whose first half meets the terminal cap or any
interior cap with \(j\ge2c-1\). Their combined length is at most
\[
 O_p\left(U_s+S+\sum_{j\ge2c-1}(U_j+S)W p^{-j}\right)
                 =O_p(p^{\lceil a/2\rceil}+S+Wp^{-c}).
\]
Here \(U_j\le p^{j/2}\) for \(j>18\), and for the terminal cap
we use the preceding block. For \(c<j<2c-1\) the endpoint is a
chunk boundary and the cap occupies less than half the preceding
chunk. For \(j=1,2\) no \(p^2\)-grid point is strictly inside
a cap. For \(3\le j\le c\), count the \(S/p^j\) possible endpoints
in the chunk, including its right end. As \(U_j<p^j\), later
endpoints cannot reach the chunk. The fraction lost among
**all** its grid points is at most
\[
              \sum_{j=3}^c(U_j/p^j+p^{2-j})<1/100.
\]

For \(n\equiv0\bmod p^2\) the first \(p-1\) jumps are ordinary,
so \(Z_l(n)=0\) through \(l=p\) by the uniform lowest digit
in each layer. For \(l\le c\) the grid of one whole chunk
runs through complete periods. Conditioning on \(p^2\mid n\)
costs at most a factor \(p\) in (3). Thus the average of the
short part of (7) on that grid is at most
\[
           32p^4\sum_{l\ge p}(l+1)p^{-\beta l}<1/10000.
\]
The [checker](verify_erdos404_sliding_levels.py) bounds this
series by replacing \(p^{-\beta}\) by \(1/4\).
Even after restricting to the first half and imposing safety,
at least a quarter of the grid of each remaining chunk has short
cost at most \(1/16\). For \(c<l\le a\) average instead over
the grid of the **whole** window, again made of complete periods.
The long part has mean \(O_p(a p^{-\beta c})\) by (3).
In each surviving chunk without a suitable cut, at least a
quarter of its grid must have long cost greater than \(1/16\).
These additional discarded chunks have total length
\(O_p(Wa p^{-\beta c})\).

Take one successful cut per retained chunk, and include \(A,N\)
as forced endpoints. Ignore duplicate endpoints. Declare the
intervals touching \(A,N\) or crossing discarded chunks bad.
Their total length is bounded by a constant times \(S\) plus
a constant times the discarded length. Other intervals have
length at most \(2S\). Declare those of cost greater than \(1/8\)
bad as well. The total bad length is
\[
 O_p\left(p^{\lceil a/2\rceil}+S+Wp^{-c}
          +Wa p^{-\beta c}+S a^2W^{43/64}\right)
                          =O_p(a^2W^{59/64}).
\]
An interval of length \(L\) consumes \(O_p(L+a)\) digits by
counting multiples of each power, including the truncated end.
Apart from the two end intervals lengths are at least \(S/2\).
Consequently the bad intervals consume at most (6) digits.

On each good interval of precision \(d\), (7) for its initial
digits and (1) with the costs (2) for the rest give
\(C_d\le\exp(1/4)<3/2\) for every template separately.
In (7) the summed absolute increments also bound the relative
ones since \(C_{l-1}\ge1\). The two laws of any pair convolve
to mass at least \(1/(2p^d)\) on **every** residue. Indeed
the nonprincipal absolute Fourier sum is bounded by
\(\sqrt{(C_d^{(1)}-1)(C_d^{(2)}-1)}<1/2\). Use one pair and
all bad intervals to pay any prescribed coarse label in order.
Each of the other three pairs on good intervals can independently
choose its good digits from low to high, leaving all intervening
carries at their actual values. This proves the theorem.


## What a binary failure forces on the actual factorials

**Corollary (A fine character with sublinear energy on all sites).**
Under the preceding hypotheses, suppose even one target modulo
\(p^F\) is missed. Put \(u\) equal to the number of good intervals
and \(L_*\) equal to the total bad length. There is a frequency
\(k\bmod p^F\), \(p^h\nmid k\), with
\[
 \sum_{n=A}^{N-1}\sin^2\!\left(\pi k\frac{n!/A!}{p^F}\right)
   \le L_*+\delta^{-2}\big((g+h)\log p+u\log 3\big)
   =O_p(a^2W^{59/64}).                                          \tag{8}
\]
The bound holds for every allowed boundary. The logarithms in
the explicit bound are natural.

On good intervals use the eight template laws and independent
fair bits on every leftover site. On bad intervals choose a
uniform coarse label and one fixed legal witness per label.
Make intervals independent, and denote the full law by \(\rho\).
Each coarse target has probability at least \(2^{-u}/q\).
Condition on each earlier interval in turn, using the lower
bound from a single pair at each good step, which persists
under further independent additions. For a missed target \(y\),
inversion gives
\[
      \sum_{p^h\nmid k}|\widehat\rho(k)|
         \ \ge\ q\Pr_\rho(X=y\bmod q)
         \ \ge\ 2^{-u} .                                    \tag{9}
\]
Indeed the complementary sum at \(y\) is exactly
\(q\Pr_\rho(X=y\bmod q)\). There are exactly \(q\) such
coarse frequencies, including zero.

Let \(f_i(k)\) be the absolute amplitude of template \(i\) on
all good intervals, in full units and precision. Then
\[
             \sum_k f_i(k)^2\le p^{g+h}(3/2)^u.
\]
At a cut of precision \(e\), attaching an independent interval
of precision \(d\) gives
\(C_{e+d}(Y+p^e vV)\le C_e(Y)C_d(V)\) for unit \(v\).
This follows from the lift sum in (1), now including all
frequencies. Empty intervals and the final \(h\) digits cost
at most \(p\) per digit. By Hölder,
\(\sum_k\prod_{i=1}^8 f_i(k)^{1/4}\le p^{g+h}(3/2)^u\).

The remaining \(3/4\) powers detect the energy \(\mathcal E(k)\)
on **all good sites**, together with the fair bits. In one
template layer the identity
\(1-|\phi|^2=2\mathbb E\sin^2(\pi k(X-X')/p^F)\)
for its amplitude \(\phi\) includes both orders of the
empty and singleton pairs. Thus the loss is at least \(4\delta^2\)
times the sum of those site energies. The fair bits have squared
amplitude one minus their energy. Using \(1-x\le e^{-x}\)
and bounding the bad intervals by one gives
\[
 |\widehat\rho(k)|\le e^{-\delta^2\mathcal E(k)}
                           \prod_{i=1}^8 f_i(k)^{1/4}.
\]
Combining with (9) yields a fine \(k\) with
\(\delta^2\mathcal E(k)\le (g+h)\log p+u\log3\).
Charge each bad site one. Since \(u\le W/S+1\), this proves (8).

For example, failure would force all but
\(O_p(a^2 W^{61/64})\) of the centered phases of one fine
character to have magnitude at most \(W^{-1/64}\), by
\(\sin^2(\pi x)\ge4\|x\|^2\). The character can depend on the
boundary. The bound does not exclude it. To finish by this route
one needs to contradict (8) on the actual factorial recurrence,
or bound the contributions at the missed target more sharply
than (9), with a verified bridge from eighteen. Density one
of freely assignable positions alone cannot force a prescribed
infinite digit string.

## Replay and scope

From the repository root run

    python3 research/factorial/verify_erdos404_sliding_levels.py

The internal replay used Python 3.12.3 with the standard library.
It counts the eight mixed alphabets and checks the rational
profile, cut and exponent bounds. It imports the existing
mixed-label routines. The proof of the moving cuts and of the
asymptotic estimates is mathematical. The depth-eighteen base
and the short-window diameter enter only the sparse multiplicity
and binary induction applications. The checker does not replay
those earlier certificates or verify an all-depth lift.
