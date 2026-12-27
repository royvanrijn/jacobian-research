# An absolute phase test on the entire factorial window

At \(p=257\), suppose the first failure of the polynomial-width
binary induction is sufficiently late. At the **prescribed** boundary
one character that sees the missing digits must satisfy
\[
       \sum_{n=N-W}^{N-1}
         \left\|\frac{b}{Q}\frac{n!}{(N-W)!}\right\|
                   \le W^{63/100+o(1)} .                          \tag{1}
\]
Here and below the bars with double strokes denote distance to the
nearest integer. The conclusion includes payment sites, with no gaps
in the physical interval. The test is on absolute distances, so it
also constrains the sum of all phases in a short interval, with
arbitrary signs. A bound on the sum of squares with the same exponent
would by Cauchy–Schwarz give only \(W^{0.815+o(1)}\) in (1).

Two issues arise in applying the [perimeter argument](ERDOS_404_PERIMETER.md#one-use-of-every-physical-site).
The fine group can have exponentially many elements, and a character
found on free sites might behave quite differently on the sites that
pay lower digits. We use reciprocal fibre sizes to address the first
issue. For the second we fix a short list of possible characters
before choosing which sites to reserve. We will also obtain a law on
the actual intermediate witnesses with spectral mass on that list.

The missing step is an arithmetic contradiction to these necessary
conditions, or another way to exclude failure. We give no improvement
of the [verified base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md).

## A deficit for an arbitrary number of remaining digits

Let \(G=\mathbb Z/(qM)\), \(M\ge2\), with labels modulo \(q\).
Let \(T\) cover the labels and let \(P\) project onto at least
\(\alpha q\) labels, \(0<\alpha\le1\). For weights \(w_i\in G\)
put
\[
         A_U=T+\sum_{i\in U}\{0,w_i\},\qquad U\subseteq [l].
\]
Require all the choices in \(A_{[l]}+P\) to be jointly legal.
For a set \(A\) meeting each label write \(n_y\) for the size
of its fibre over \(y\), and use counting measure on \(G\). Put
\[
 f_A(x)=\frac{1_A(x)}{n_{x\bmod q}},\qquad
 Z(A)=\|f_A-1/M\|_2^2=\sum_y(1/n_y-1/M),\qquad
 g_v(A)=Z(A)-Z(A\cup(A+v)).
\]
When \(Z(A)>0\) let \(\rho_A\) be the spectral probability
of \(f_A-1/M\). With the unnormalized Fourier transform this assigns
mass \(|\widehat f_A(b)|^2/(qM Z(A))\) to \(M\nmid b\) and zero
elsewhere. Indeed \(f_A\) has sum one in every fibre.

**Lemma (Simultaneous costs at an actual set of witnesses).**
If a target is missing in \(A_{[l]}+P\), there is a single \(U\)
with \(Z(A_U)>0\) such that, writing \(\rho=\rho_{A_U}\),
\[
 \sum_{i=1}^l\sup_{m\ge1}
    \frac{\mathbb E_{b\sim\rho}\sin^2(\pi m b w_i/(qM))}{m}
 \ \le\ \frac{\sum_i g_{w_i}(A_U)}{Z(A_U)}
 \ \le\ B=\log\frac{(M-1)^2}{\alpha}.                           \tag{2}
\]
The suprema are over integers. In particular for every \(k\ge0\)
integral,
\[
 \mathbb E_{b\sim\rho}\sum_i\|b w_i/(qM)\|
             \le (k+1)B+l\,2^{-k-2}.                            \tag{3}
\]
The spectral law is common to all these tests. The physical law
\(f_{A_U}/q\) chooses a uniform coarse label, then a uniform
attainable element there. One witness per element suffices.

**Proof.** The function \(-Z\) is increasing and submodular.
Its one-point gains are \(1/(n(n+1))\) at size \(n\ge1\),
and we may extend to empty fibres with first gain one.
We have
\[
             \|f_A-\tau_v f_A\|_2^2\le4g_v(A).                   \tag{4}
\]
Indeed at a label let the fibre sizes in the two sets be
\(a,b\), their intersection size \(c\), and \(u=a+b-c\).
The contribution on the left is \(1/a+1/b-2c/(ab)\).
Subtracting this from \(2(1/a+1/b-2/u)\) and multiplying by
\(abu\) gives \((a-b)^2+c(a+b-2c)\ge0\).
Sum over labels to get (4). Since \(g_{mv}\le m g_v\) by the
[translation inequality (1)](ERDOS_404_PERIMETER.md#one-use-of-every-physical-site),
Parseval at the shift \(mv\) gives the first inequality in (2).

Choose each site independently with probability \(t\), and write
\(h(t)=\mathbb E Z(A_U)\). The same translation inequality gives
\[
          -h'(t)\ge\mathbb E\sum_i g_{w_i}(A_U).
\]
In fact the derivative counts each gain with that site absent,
and including it can only decrease the gain by submodularity.
Now \(h(0)\le q(1-1/M)\). If a target is missed, subtracting
the payments in \(P\) forces at least \(\alpha q\) different
labels each to miss an element. Thus
\(h(1)\ge\alpha q/[M(M-1)]>0\). Every intermediate deficit
is positive. Divide by \(h(t)\) and integrate from zero to one.
The weighted average of the middle ratio in (2), using weights
proportional to \(Z(A_U)\) at each \(t\), is at most
\(\log(h(0)/h(1))\le B\). Take a minimizing set \(U\).
For \(x=\|bw_i/(qM)\|\ge2^{-k-2}\), some \(m=2^j\),
\(0\le j\le k\), has \(1/4\le mx\le1/2\), so
\(\sin^2(\pi mx)/m\ge x\). Sum over the \(k+1\) powers before
taking expectations and bound smaller \(x\) trivially. This gives
(3). \(\square\)

## Changing the templates used for payment

Use \(p=257,\ J(n)=v_p(n!)\), and the [eight disjoint templates
and their laws](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#the-finite-third-coordinate).
In each layer \([n,n+p)\), \(p\mid n\), the 29-site law of a
template chooses its value and derivative label at zero uniformly,
then a uniform mask in the label. Use independent choices in the
different layers. Write \(C_i=p^i\Pr(V=V'\bmod p^i)\) for
independent copies of a sum in its interval's starting units.
A word specifies one template per layer. Partition the layers into
chunks of \(a^2\) layers, with a possible short last chunk.
A word may change at each chunk boundary.

**Lemma (Common digit charges for changing templates).**
In a layer-aligned interval of length at most \(p^a\) whose layer
ends have depths at most \(a\), there are charges \(b_t\in[0,1]\)
on the digits of its ordinary precision with
\[
       \sum_t b_t\le p^{0.63a+O_p(\mathcal L(a))},\qquad
       \mathcal L(a)=(1+a)^{99/100}\log^3(2+a).
                                                                    \tag{5}
\]
For every aligned subinterval and every such word, its
\(\min(1,(C_i-C_{i-1})/C_{i-1})\) beyond the first \(a\)
digits is at most the charge at that digit in the ambient interval.

**Proof.** Use the [three cuts giving (6)](ERDOS_404_KLOOSTERMAN_JUMP.md#three-choices-of-the-sliding-cut)
and the [original profiles](ERDOS_404_POLYNOMIAL_WINDOWS.md#the-cost-of-the-largest-jump-in-a-short-test).
The [relative increment inequality](ERDOS_404_SLIDING_LEVELS.md#one-cut-for-each-fourier-level)
needs only independence across the cut and uses the actual suffix
word. Each test lasts at most \(a\) layers because every layer
end consumes at least one digit. There is at most one change in
such a test. Sum the test over all words with at most one change,
then clip at one, in place of summing over eight constant words.
Take the minimum over the available cuts. In particular this
charge works even for a word selected later.

Here are the details ensuring the estimates apply to the larger
test. On a given profile and cut, freeze the word by its offsets
from the test start, through all translations of the test used in
the proof. There are \(O_p(a+1)\) choices. Spacing bounds still
apply after clipping. For sums over starts and numerators we need
the following two facts.

* On a small-jump block of valuation \(d\) with jumps at most \(j\),
  the [joint collision and two-lift estimates (6) and (8)](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#adding-a-block-to-a-prescribed-suffix)
  cost at most \(p^{O_p(j+\mathcal L(pd))}\) for the frozen word.
  For the joint collision split at its possible change. In the
  dual-number ring let \(B_1,B_2\) be the two factorial multipliers.
  For the sum difference \(Y_1+B_1Y_2\) to lie in the ideal
  \((B_1B_2)\), first \(Y_1\) must lie in \((B_1)\). Conditional
  on the first piece, the second difference then has a prescribed
  class modulo \((B_2)\). Multiplication by \(B_1\) is injective
  since its constant coefficient is nonzero. A shifted collision
  is bounded by the unshifted one by Cauchy–Schwarz. The indices
  multiply, so multiply the two normalized collision bounds for
  constant words. The proof of (8) by orthogonality applies to
  the resulting random polynomial verbatim. It needs the law to
  stay fixed over the translations.
* Through the single large internal jump the [complete sum (2)
  and saving (3)](ERDOS_404_KLOOSTERMAN_JUMP.md#the-cost-of-the-common-divisor)
  use the exact factorial multiplier and a random integral
  polynomial fixed in those translations. In (5) there, the
  ordinary-layer maximum probabilities \(p^{-2}\) and \(13p^{-3}\)
  hold separately for each chosen template. Independence of
  successive layers is preserved. No bound depends on which
  template came before a given layer.

Thus on each profile one can use the same choice among the three
cuts as in the exponent calculation there. The small-jump costs
still sum logarithmically to \(O_p(\mathcal L(a))\) along the
geometrically growing blocks. Multiplying by the polynomial
number of words is absorbed by that error. This proves (5).
\(\square\)

## A legal allocation chosen at the prescribed boundary

Use the [polynomial caps and all-divisible hypothesis](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps).
Specifically \(U_d=pd\) through 18. Starting at \(R=19\)
and repeatedly cubing \(R\), use
\[
 a=\lceil 9\log_p R\rceil,\quad W=p^a,\quad
 U_r=W\quad(R\le r<R^3),\quad s=R-1,\quad L=p^{\lceil a/3\rceil}.
\]
Assume the binary covers only through \(s\). Each such cover
at depth \(d\) must work at **every** positive \(p^d\)-divisible
boundary \(Z\), in the \(U_d\) sites preceding it, covering
through \(J(Z-1)-J(Z-U_d)+d\) digits in \((Z-U_d)!\) units.
For \(p^r\mid N,\ N>0\), put
\[
 A=N-W,\quad X=N-L,\quad D=J(W-1),\quad
 q=p^{D+s},\quad M=p^{r-s},\quad Q=qM,\qquad w_n=n!/A!.
\]
Here \(a\le s,\ U_s\le L,\ r<L\) and \(L\asymp_p W^{1/3}\).
All valuations before the last jump follow from
\(v_p(N-d)=v_p(d)\) for \(0<d\le W\), also when \(p^{r+1}\mid N\).

**Proposition (Payment and independent shifts with a common exception set).**
For all sufficiently large \(R\), partition \([A,X)\) into
chunks as in (5). In each chunk choose three distinct templates
among \(0,\ldots,6\), designating two for \(T\) and one for \(P\).
For every such choice, there are disjoint payments \(T,P\) as in
(2) with
\[
        \log(1/\alpha)\le W^{0.63+o(1)}.                          \tag{6}
\]
Outside a common set of \(W^{0.63+o(1)}\) or fewer sites, all
positions other than the three designated templates are free for
the independent binary choices. The common set, including
\([X,N)\), can be fixed before the choice of templates.

**Proof.** The last \(L\) sites go to \(T\), paying through
the requested depth \(s\) by the earlier cover. The cap fits,
and padding from \(X\) uses the smaller covers at intervening jumps.
In detail, if padding is needed the last interior endpoint
\(N-U_s\) has depth \(v_p(U_s)\) since \(U_s<p^r\).
Earlier endpoints up to it have their caps available measured
from \(X\), since their depths \(j\) are at most \(\log_p L\)
and the distances from \(X\) are positive multiples of \(p^j\).
Choose intervals backwards, then pay forwards. Only depths up to
\(s\) are needed.

On \([A,X)\) the jumps are at most \(a\), \(W\mid A\), and
\(X\) is on the grid of cell size \(S=p^{\lceil\log_p a\rceil+2}\)
for large \(a\). Use (5) with this prescribed interval. On a
block of whole cells let the first \(S/p=O_p(a)\) sites be the
startup. They reach at least \(a\) digits by the endpoint
valuations. By the [startup estimate](ERDOS_404_INTERIOR_MASS.md#from-digit-costs-to-a-uniform-probability)
with the [polynomial cap justification](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps),
the full law has minimum normalized mass through \(a\) digits
at least \(p^{-H}\), where
\(1\le H=O_p(a^{59/64}\log^2(2a))=o(a)\).
Each designated word has \(C_a\le p^H\), increasing the constant
if needed. Indeed if the startup crosses a chunk boundary, apply
the [single-template collision estimate](ERDOS_404_FREQUENCY_TREE.md#a-searchable-spectrum-at-the-actual-boundary)
to each of the two runs inside this aligned startup of size
\(p^{c-1}\), \(c=\log_p S\), all jumps at most \(c-1\).
Each costs \(O_p(c^2(S/p)^{43/64}+c)\) in logarithm base \(p\).
Multiply normalized collisions through their own precisions,
then project to \(a\) digits. For this multiplication, a match
first requires a prefix collision, then a prescribed shift in
the suffix difference in suffix units. Its probability is bounded
by the diagonal collision by Cauchy–Schwarz.

Take \(\epsilon=p^{-5H}/100\). On a block of precision \(d\)
and total charge at most \(\epsilon\), use all startup sites
and just the two \(T\) words thereafter. The two words run
throughout, as independent factors of the startup law there.
Each satisfies
\(C_d-C_a\le p^H(\exp(\epsilon)-1)\) by (5), since clipping
cannot occur. Fourier inversion bounds the change in normalized
mass from precision \(a\) to \(d\) at any label by the absolute
Fourier sum over orders above \(p^a\). Cauchy–Schwarz on the
two words bounds this by \(2p^H\epsilon<p^{-H}\).
So \(T\) covers every label of the block. The third word on the
part after startup has normalized collision at its own precision
at most \(p^{a+1}\), by the same charges after its first \(a\)
digits, allowing the trivial bound up to that point.

For clarity, use the [marked cell partition](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
with the common charges. Mark cells of cost greater than
\(\epsilon/2\), extending each backwards to length
\(\max(S,U_j)\) at its endpoint of depth \(j\).
These lengths are \(O_p(a^9)\), and a length exceeding \(S\)
is an aligned power of \(p\) dividing the endpoint. Keep maximal
intervals, which are disjoint and can be paid by earlier covers
as in the cited partition. They go entirely to \(T\).
In each remaining run take greedy maximal blocks of cost at most
\(\epsilon\). Two consecutive blocks in a run together cost more
than \(\epsilon\). Hence marks and blocks number
\(O(1+\epsilon^{-1}\sum b_t)\). Include the marks with their
extensions, all startups and the terminal \(L\) sites in the
common set. Their total length is at most \(W^{0.63+o(1)}\).

Concatenating the payments in physical order gives all \(q\)
labels, using the actual unit multipliers. Concatenate the third
words, putting zero on the common set. Multiply their normalized
collision bounds as above. Each omitted digit costs a factor
\(p\), with at most \(a\) digits per omitted layer before the
terminal interval and \(J(L-1)+s=O_p(L)\) in it. Thus the
normalized collision through \(q\) is at most
\(p^{W^{0.63+o(1)}}\). The support bound (6) follows by
Cauchy–Schwarz. This uses exactly one earlier terminal cover.
\(\square\)

## Moving from free sites to all sites

**Theorem (Absolute distances on one full window at failure).**
Under the preceding hypotheses, suppose a target modulo \(Q\)
is missing from the binary sums in \([A,N)\). Then (1) holds
for some \(b\bmod Q\) with \(M\nmid b\). In fact one legal
allocation has an intermediate set as in (2) for which at least
half the spectral probability is on characters satisfying (1).
One such character has
\[
 \left|\mathbb E_{x\sim f_{A_U}/q}\exp(2\pi i b x/Q)\right|
                       \ge \exp(-W^{0.63+o(1)}).                 \tag{7}
\]
The exponents are uniform in the boundary, target and \(r\)
within the block.

**Proof.** Put \(d_n(b)=\|b w_n/Q\|\), \(S_b=\sum_{A\le n<N}d_n(b)\).
For each choice of the three words use as binary sites all
positions outside the common set and those words. From (3)
with \(k=\lceil\log_2 W\rceil\), (6), and
\(\log M=O_p(L)\), there is a uniform bound
\(E=W^{0.63+o(1)}\) on the expected sum over these binary sites
in the spectral law supplied by (2). Enlarge \(E\) to bound
also the size of the common set and to be at least one.
We may use the same \(E\) for every choice. On at least half the
spectral probability the sum on binary sites is at most \(2E\).

First make a list \(\mathcal B\) of **all** frequencies \(b\bmod Q\)
for which the sum on template 7 throughout \([A,X)\) is at most
\(3E\), allowing all layers including the common set. This list
contains the indicated half for every choice. We claim
\[
                   \log(1+|\mathcal B|)\le W^{0.63+o(1)}.        \tag{8}
\]
Use the single fixed template 7 law throughout \([A,X)\).
Its normalized collision through \(d=J(X)-J(A)\) is at most
\(p^{a+\sum b_t}\) by (5), charging each initial digit by a
factor \(p\). Hence its Fourier square sum modulo \(Q\) is at most
\(p^{a+\sum b_t+J(L-1)+r}\), by projecting collisions down to \(d\).
For any choice of \(j\) layers removed from that law this bound
increases by at most \(2^{29j}\). Indeed two independent masks
on the removed sites agree with probability at least \(2^{-29j}\),
independently of the retained masks.

For a listed frequency remove the at most \(24E\) layers where
its sum on template 7 exceeds \(1/8\). In a remaining layer with
sum \(v\le1/8\), every mask has a phase within \(v\) turns of zero.
The modulus of that layer's transform is at least
\(\cos(2\pi v)\ge\exp(-C v)\) for an absolute \(C\).
The remaining product thus has modulus at least \(\exp(-3CE)\).
Apply the square sum bound to each fixed removal pattern.
There are at most \(\exp(O(E\log W))\) patterns, proving (8).

Independently in each chunk choose three of templates \(0,\ldots,6\)
uniformly and assign their roles in increasing order. For fixed
\(b\), let \(Y_j\) be the sum of its distances in chunk \(j\)
outside the three templates, **before** removing common sites.
The variables are independent, lie between zero and \(D_*=pa^2\),
and their expectations sum to at least
\(4(S_b-L/2)/7\). For \(S_b\ge 4L\) this is at least \(S_b/2\).
Using the chord bound
\(e^{-y/D_*}\le 1-(1-e^{-1})y/D_*\) for \(0\le y\le D_*\),
\[
 \Pr\{\textstyle\sum_jY_j\le S_b/4\}
   \le \exp\big(-c_0 S_b/D_*\big),\qquad
                  c_0=(1-e^{-1})/2-1/4>0 .
\]
Choose
\[
 T_* =4L+16E+2D_*\,\log(2+|\mathcal B|)/c_0
                      \le W^{0.63+o(1)} .
\]
By a union bound there is a single choice retaining more than
\(S_b/4\) for every listed \(b\) with \(S_b\ge T_*\).
Deducting the common sites costs at most \(E/2\), leaving more
than \(2E\) for each of those frequencies. Use **this** choice
in (2). Its half of the spectral probability with binary-site
sum at most \(2E\) therefore consists of listed frequencies
with \(S_b<T_*\), proving (1).

Finally \(Z(A_U)\ge\alpha q/[M(M-1)]\) by the reflected payments.
The sum of squared amplitudes of the physical probability
\(f_{A_U}/q\) over that half is at least \(Q Z(A_U)/(2q^2)
\ge\alpha/(2(M-1))\). Divide by the list size and use (6) and
(8) to obtain (7). \(\square\)

## The arithmetic test has to link different intervals

Here is one way of posing a remaining problem entirely with the
exact recurrence. Fix positive \(\beta,\eta\) with
\(\beta+\eta<0.37\). Partition the first half of the sites into
consecutive intervals of length \(\lfloor W^\beta\rfloor\),
dropping a possible remainder. For a fine character write \(x_n\)
for the centered representative of \(b w_n/Q\). The sequence obeys
\[
  x_{n+1}\equiv(n+1)x_n\pmod1,\qquad
  \operatorname{den}(x_n)=p^{t+J(N-1-n)},\quad
          t=r-v_p(b)\in(s,r].
\]
The following test on an interval \(I\) uses only rational arithmetic.
Require every choice of integers \(|c_n|\le\lfloor W^\eta\rfloor\)
to give
\[
         \left\|\sum_{n\in I}c_n x_n\right\|\le1/8.             \tag{9}
\]
These integers are probes of a character. None are extra physical
copies of a factorial.

**Corollary (A common character on almost all intervals, and a local obstruction).**
At failure a single fine \(b\) passes (9) on all but at most
\(W^{0.63+\eta+o(1)}\) intervals. On the other hand, at any
\(Q\)-divisible boundary, **each** interval of the first half of
length at most \(c_p W/\log W\) passes (9) with some primitive
character, for a constant \(c_p>0\) and sufficiently large \(W\).

**Proof.** With \(H=\lfloor W^\eta\rfloor\), (9) is equivalent to
\(H\sum_{n\in I}|x_n|\le1/8\). For necessity add each signed term
in steps of size \(|x_n|\), repeating it \(H\) times. Each step
is at most \(1/8\) by the singleton test. The first crossing
of \(1/8\) would still be at most \(1/4\), contradicting (9).
Sufficiency is the triangle inequality. Apply (1) on disjoint
intervals. The exceptional fraction is at most
\(W^{\beta+\eta-0.37+o(1)}\).

For the second assertion, at the first site \(m\) of the interval
write \(w_m=p^e u\) with \(u\) a unit. Choose \(b\) inverse to
\(u\) modulo \(p^{D+r-e}\). Then \(x_m=1/p^{D+r-e}\), where
\(D+r-e=r+J(N-1-m)\ge W/(3p)\) for large \(W\).
Since \(Q\mid N\), all subsequent multipliers reduce to signed
integers of magnitude at most \(W\). Thus the sum tested above
is bounded in absolute value by
\[
           H W\exp(c_p W)\,p^{-W/(3p)}<1/8
\]
for \(c_p=(\log p)/(6p)\) and large \(W\). This choice of
numerator depends on \(m\). \(\square\)

For example with \(\beta=1/4,\ \eta=1/16\), it would suffice
to force more than \(W^{0.70}\) failing tests for **each common**
fine numerator, at every divisible boundary for large \(R\).
The necessary bound above is \(W^{0.6925+o(1)}\). One may
restrict this exclusion to characters meeting the additional
spectral condition in the theorem if the corresponding allocation
and witness law are retained.

A proof with a cutoff still needs the intervening finite covers.
With those in hand, a first failure in a later block would have
the earlier covers through \(s\) used here, giving a contradiction.
To pass to global sums, end at \(p^j\), \(j\ge2\), and place
the caps backwards, each at the exact depth of its right endpoint,
stopping at \(p\). This works because \(U_d<p^d\) for \(d>1\),
and a depth-one endpoint greater than \(p\) has at least \(p\)
sites available. The [first mixed template](ERDOS_404_SLIDING_LEVELS.md#one-cut-for-each-fourier-level)
below \(p\) pays modulo \(p\) with \(1!\) selected separately.
Then pay forwards to reach zero through \(J(p^j)\) digits.
[Compactness](ERDOS_404_FACTORIAL_SUMS.md#uniform-lifting-obligation)
would give \(f(1,257)=\infty\). Neither the required linked
estimate nor such a finite bridge is established here.
