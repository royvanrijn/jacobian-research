# A restriction on progression directions at a missing factorial target

At 257, a failed lift excludes very long progressions from the
actual earlier carries in nearly every direction. There is one
exceptional list of directions for **all** divisible boundaries
and all lower requests. The argument averages over unit dilations
of the high group. It discards no boundary parameters.

This also gives a limitation of the
[local invariance test](ERDOS_404_BLOCK_EXPANSION.md#a-test-below-the-loss-in-the-global-estimate).
There are input sets with exactly one point per predecessor label
where the test gives zero on every block for every choice of lift
length. Adding the matched factorial section nevertheless gives
every digit, with near-uniform conditional probabilities. These
are model inputs. The earlier factorial sites have not been
shown to realize them.

## The terminal sections

Use the [block expansion hypotheses](ERDOS_404_BLOCK_EXPANSION.md#statement-at-one-boundary)
and its **shorter** aligned width \(W\). In particular \(p=257\),
\(R_0=19,\ R_{j+1}=R_j^3,\ R_j\le r<R_{j+1}\) and we assume
all-label binary coverage in the polynomial caps through \(R_j-1\)
at every divisible boundary. Take \(r\) large,
\(p^r\mid N>0\), \(0\le s\le r^{0.07}\) integral. Put
\[
  D=v_p((W-1)!),\qquad q=p^{D+s},\qquad M=p^{r-s},\qquad Q=qM .
\]
Let \(S_b\subseteq\mathbb Z/M\) consist of all \(z\) for which
\(b+qz\bmod Q\) is a binary factorial sum on \([N-W,N)\) in
\((N-W)!\) units. Here \(0\le b<q\). Put \(L_*=(W-1)!\).
The [choice of cut](ERDOS_404_BLOCK_EXPANSION.md#returning-to-the-prescribed-boundary)
gives
\[
       W\sim r/\log_p r,\qquad
       D=W/256+o(W),\qquad
       \log_p L_*=r+D+o(W).
\]
Indeed the last factor at the first crossing of the unit
factorial threshold costs at most \(\log_p W\) digits and
realigning the cut moves it by \(O_p((\log r)^9)\) sites.

**Lemma (Many distinct high parts in every section).**
Uniformly in these choices,
\[
           |S_b|\ge p^{((2/3)\log_p 2-1/256-o(1))W}
                      \ge p^{0.079 W}.                           \tag{1}
\]
On each unmarked block, at the incoming label, take the
[four-group startup split](ERDOS_404_MATCHED_HIGH_MOMENTS.md#four-groups-at-a-local-request).
Among the three groups able to pay every lift above their
respective startup labels, choose one with the fewest active
sites. It has at most one third of all active sites. Keep startup
witnesses on the other groups, and vary their active sites
arbitrarily. The chosen group pays the remaining lift. Every
branch continues by the ordinary block payments, including at the
marks and the terminal interval. At least
\(2^{(2/3-o(1))W}\) different masks result since the total
omitted length is \(o(W)\).

A common output fixes the sum modulo \(p^r\). At every allowed
\(N\) this is the integer sum of the signed weights
\((-1)^i L_* /(W-1-i)!\), reduced modulo \(p^r\).
There are at most \(1+6L_*/p^r\) such integer sums in a given
residue. Each has at most two binary representations. Indeed,
read from the smallest absolute weight, reducing successively
modulo the next radix and dividing after subtraction. The
radices \(W-1,\ldots,2\) force the first \(W-2\) bits, and
the last two have opposite equal weights. This proves (1).

## Directions that pay every target

For a cyclic interval \(I\) of consecutive residues and a unit
\(a\bmod M\), write \(X_{a,I}=\{x: ax\in I\}\). Its step is
\(a^{-1}\). Write \(\nu_b\) for uniform measure on \(S_b\).

**Theorem (One short list of directions for all divisible boundaries).**
At each \(r,s\), for all but at most a fraction
\(p^{-W/60}\) of units \(a\bmod M\), the estimate
\[
 \left|\nu_b\{z:az\in I\}-|I|/M\right|\le p^{-W/40}               \tag{2}
\]
holds simultaneously for every allowed \(N,b\) and cyclic interval
\(I\). If the alignment varies, one can take the same list, with
the maximum allowed \(W\) in the exceptional fraction.
Consequently, a prescribed target failure forbids a translate of
\(X_{a,I}\) of length at least \(M p^{-W/50}\) for any such
direction in **any** compatible earlier high row. The row is
taken after subtracting its low representative and dividing by
\(q\). Compatibility here requires every earlier choice in the
row to permit every mask in the section at the residual lower
request.

**Proof.** Write \(\widehat\nu(h)=\sum_z\nu(z)\exp(2\pi i hz/M)\).
For a fixed section and uniform unit \(a\), nonzero \(h\bmod M\)
gives
\[
 \mathbb E_a|\widehat\nu_b(ah)|^2
       \le \frac{M/|S_b|}{\varphi(M/p^{v_p(h)})}
       \le 2p^{v_p(h)}/|S_b|.
\]
This is Parseval and transitivity of multiplication on frequencies
of that order. An interval's normalized Fourier coefficient has
absolute value at most \(1/|h|\) for centered nonzero \(h\),
by a geometric sum. Thus the supremum of the left side in (2)
over all intervals has \(L^2\) norm over the units at most
\[
 \frac{C}{\sqrt{|S_b|}}\sum_{1\le h\le M/2}
                      \frac{p^{v_p(h)/2}}{h}
            \le \frac{C_p\log M}{\sqrt{|S_b|}},
\]
by grouping by \(v_p(h)\). Apply the second moment bound at
the threshold in (2).

The actual site values modulo \(Q\) depend on \(N\bmod Q\).
There are only \(p^D\) possible multiples of \(p^r\) there,
including zero. Summing the exception bounds over these,
all \(q\) requests and even all the \(O_p(r)\) candidate
widths costs at most
\[
    p^{(2/256+2/40-0.079+o(1))W}\le p^{-W/60}.
\]
All candidate short widths in the alignment have ratio
\(1+o(1)\) to each other. In this count we only use (1) on
instances actually arising under the hypotheses.

For the consequence, put \(\eta\) uniform on \(X_{a,I}\).
After the fixed label carry is absorbed by translation,
\[
          M(\eta*\nu_b)(y)=\frac{M}{|I|}
                   \nu_b\{z:az\in ay-I\}.                        \tag{3}
\]
For \(|I|\ge M p^{-W/50}\) this is within
\(\epsilon=p^{-W/200}\) of one at every \(y\). Any one
realizing earlier mask for each selected point suffices for
the support conclusion. In particular a failed lift at the
boundary cannot use an exceptional parameter to evade (2).

For these same uniform inputs, conditional on **any** requested
predecessor residue modulo \(M/p\), each final digit has
probability at most \((1+\epsilon)/(p(1-\epsilon))\). Its
conditional collision is therefore strictly below \(1/(p-1)\)
for large \(r\). This use of (3) needs the stated probability
law or freedom to choose it.

## What the local quotient can miss

Take now \(|I|=M/p\). Then \(X=X_{a,I}\) has exactly one point
above each residue modulo \(M/p\), since \(a\) is a unit.

**Proposition (Zero lower bounds even with one lift per label).**
For all but \(o(1)\) of the units \(a\), simultaneously at
all the boundaries and requests above, for every such interval
and every tested block, the right sides of
[the local estimates (10) and (11)](ERDOS_404_BLOCK_EXPANSION.md#a-test-below-the-loss-in-the-global-estimate)
are zero for every positive multiple \(T\) of \(Q\),
when the earlier input is uniform on \(X\). The conclusion
of (3) also holds for these units.

**Proof.** Let \((V,V')\) describe the global factorial
multiplier at the **end** of the block, \(e=v_p(V)\),
\(U=|V|/p^e\). If its endpoint is \(N-l\), then
\[
   l\ge H\ge r^{0.63},\qquad
   |V|=L_* /(l-1)!,\qquad D-e=v_p((l-1)!),
\]
where \(H\) is the retained terminal length. The quotient used
for this block is
\[
 (\mathbb Z\oplus\mathbb Z/p^D)/H(V,V'),\qquad
 H(V,V')=\{(Vc,V'c+Vt):c,t\in\mathbb Z\}.
\]
For each fixed derivative coordinate \(t\), the class of
\((qu,t)\) depends only on \(u\bmod U\). Indeed \(qU/V\)
is an integer of valuation \(D+s-e\), and
\(v_p(V')\ge e-\log_p W\) by the product rule. Thus
\(V'qU/V\) vanishes modulo \(p^e\) for large \(r\),
as \(D-e\ge\log_p W\). Uniform independent \(t\bmod p^D\)
and \(u\bmod U\) give uniform measure on the image of
\(q\mathbb Z\oplus\mathbb Z/p^D\). This image contains
the tested subgroup \(K\). In fact the first coordinate of
that subgroup is divisible by \(p^e\) by the zero block label,
and \(\gcd(q,V)=p^e\). The resulting measure is \(K\)-invariant.

We bound the discrepancy of an ordinary rational progression.
For any fixed unit \(U\), outside a fraction
\(O_p((\log M)^2p^{-\sqrt r})\) of the units \(a\), the count
of visits to any cyclic interval \(I\) by
\[
                   y+j aU\bmod M,\qquad 0\le j<m
\]
differs from \(m|I|/M\) by at most \(p^{\sqrt r}\),
simultaneously for all \(y,m,I\).
Indeed the interval Fourier bound above and a geometric sum
bound every discrepancy by a constant times
\[
         \sum_{1\le h\le M/2}\frac1{h\|haU/M\|},
\]
with distance to the nearest integer. For each \(h\) the
mean reciprocal distance is \(O_p(\log M)\) by summing on
the units modulo \(M/p^{v_p(h)}\). Use Markov's inequality.
Only polynomially many \(U\)'s occur as \(l,W\) vary.
They use constants at zero and are independent of \(N\).
Remove these exceptions together with those in (2).

In the lift defining the local statistic put \(T=nQ\).
Each derivative coordinate \(t\) is uniform. Given \(t\), the
integer coordinate is \(qu\) with \(0\le u<nM\) uniform under
the restriction
\[
                        a(u+(N/q)t)\in I\bmod M .
\]
Indeed \(q\mid N\) for large \(r\). There are exactly \(nM/p\)
such \(u\). In each residue modulo \(U\), the count is
\(nM/(pU)+O(1+p^{\sqrt r})\), by the progression estimate.
Consequently the projected law is within
\(O_p(p^{\sqrt r} U q/T)\) in total variation of the
\(K\)-invariant law just described. Averaging over \(K\)
can at most double this bound on the local statistic \(B_i\).
But
\[
            \frac{Uq}{L_*}
          = \frac{p^{s+v_p((l-1)!)}}{(l-1)!}
          \le p^{-\Omega_p(r^{0.63}\log r)}
\]
by the lower bound on \(l\) and \(s\le r^{0.07}\).
Thus \(B_i=o(L_*/T)\), uniformly even for arbitrarily large
\(n\). This puts both tests below their subtraction term.
The normalized squared input law is again uniform on \(X\).

This example separates the performance of a terminal section
from the ability of a particular local estimate to detect it.
It gives no counterexample to the factorial lifting problem.
Even full projection of the earlier carries onto a shorter
quotient would not establish the long progression hypothesis
in the high group. The [binary base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md)
and the remaining induction gap are unchanged.
