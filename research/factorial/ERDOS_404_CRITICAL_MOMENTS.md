# How many large Fourier coefficients are forced by a short factorial window?

At a prescribed boundary the number of frequencies of squared
amplitude at least \(1-B^{-\beta}\) can be pinned down, to first
order in the exponent, on a window of \(B\) sites with
\(B\log_p B\sim r\). For \(0<\beta<1\) even the best binary
law at a fixed lower label has
\[
                        p^{((1-\beta)/2+o(1))r}
\]
such frequencies, in the sense of a matching lower bound for
every law and upper bound for one law. The upper bound assumes
the earlier covers. The transition at \(\beta=1\) is important
when interpreting high moments. At this scale an exponential
list can reappear with an arbitrarily small change in the power
of \(B\) in the threshold.

We also give an obstruction for the **two** short intervals in
the [matched high moments proof](ERDOS_404_MATCHED_HIGH_MOMENTS.md).
Even with both present, most of the required absolute spectral
mass can be forced into intermediate amplitudes. We explain how
to keep the earlier prefix random in that proof.

## The critical width

Take \(p=257\). Use the hypotheses of the
[matched theorem](ERDOS_404_MATCHED_HIGH_MOMENTS.md#statement).
Thus \(R\) runs through the schedule beginning at 19 and
iterating by cubing, \(R\le r<R^3\), and we assume the
[all-divisible polynomial caps](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
through \(R-1\). Take \(r\) large, \(p^r\mid N>0\),
\(0\le s\le\exp(\sqrt{\log r})\) integral. Put
\[
 n=\max\{m:(m-1)!\le p^r\},\qquad M=p^{r-s}.
\]
In this section choose a length \(B\le n\) as below. At
\([N-B,N)\) use \((N-B)!\) units and put \(D_B=v_p((B-1)!)\),
\(q_B=p^{D_B+s}\). For a prescribed residue \(b\bmod q_B\)
write a mask value as \(b+q_B Z\) with \(Z\bmod M\). Denote
the law of \(Z\) by \(\nu\), and set
\[
 S_\nu(k)=\sum_{a\bmod M}|\widehat\nu(a)|^{2k},\qquad
 \widehat\nu(a)=\mathbb E\exp(2\pi i aZ/M).
\]

**Theorem (Two-sided moment bounds at a prescribed label).**
There is an aligned cut with \(n-B=O_p((\log r)^9)\) such
that for every \(b\) there is one law on legal binary masks with
that label satisfying, simultaneously for integers \(1\le k\le B^2\),
\[
        M(c/\sqrt k)^B \ \le\ S_\nu(k)\
                   \le\ M(C/\sqrt k)^B.                           \tag{1}
\]
The constants are positive and depend at most on \(p\). The lower
bound holds at any width for **every** binary mask law on one
label and every \(k\ge1\), without an earlier-cover hypothesis.

For comparison, [Kovač, Corollary 2](https://arxiv.org/pdf/2206.01591v5#page=1)
bounds the number of coordinatewise equal \(k\)-fold sums in
a subset of the Boolean cube, sharply on the full cube. For
independent fair bits the coordinatewise collision is exactly
\((4^{-k}\binom{2k}{k})^B\). Here different coordinate sums
can give the same factorial value, and the mask law adapts
to preceding payments. The upper bound in (1) controls this
additional source of collisions up to \(C^B\).

**Lower bound.** Take \(k\) independent copies of the mask
and let \(Y\) be their sum in \(\mathbb Z^B\). Its expected
squared distance from its mean is at most \(kB/4\), by summing
the coordinate variances. With probability at least \(1/2\)
it lies in the ball of squared radius \(kB/2\) there. That
ball contains at most
\[
  e^{B/2}\prod_{i=1}^B\sum_{z\in\mathbb Z}
          \exp(-(z-\mathbb E Y_i)^2/k)
       \le (C_0\sqrt k)^B
\]
integer points by comparison with the Gaussian integral on
each side of the nearest integers. Cauchy–Schwarz gives
collision at least \(1/(4(C_0\sqrt k)^B)\).
Equality of \(Y\) implies equality of the high sums, since the
same \(kb\) is subtracted. By character orthogonality the
latter collision is \(S_\nu(k)/M\).

## A block estimate without cutting off the energy

Use the [four groups](ERDOS_404_MATCHED_HIGH_MOMENTS.md#four-groups-at-a-local-request)
on each unmarked block, including all sites beyond the startup.
We give a variant of the sampling procedure. Retain the split
into heavy startup labels, and condition the four raw group laws
on those labels. Then condition directly on the total block
request. The intermediate reweighting to exact uniform lifts
is used only to compare laws in the proof.

Write \(g\) for the block precision, \(a\) for the startup
precision, \(c_i\) for the individual weights in block units
modulo \(p^g\), and \(I\) for the active sites. The Fourier
amplitude \(f(\theta)\) of the resulting bits at any real
vector of phases satisfies
\[
 |f(\theta)|\le \exp(-c_1 E),\qquad
 E=\min_{\ell\bmod p^g}
         \sum_{i\in I}\|\theta_i+\ell c_i/p^g\|^2,                \tag{2}
\]
where \(\|\cdot\|\) denotes distance to the nearest integer.
The constant is uniform in the request.

Indeed the lift distributions for each of the first three raw
groups have densities between \(1/2\) and \(3/2\) relative to
uniform on their respective \(p^{g-a}\) lifts, by the
four-group proof. The total lift also satisfies these bounds,
by convolution. Relative to the law with three uniformized
groups, the raw conditional law on the requested total thus
has density at least \((1/2)^3/(3/2)=1/12\). The
[common shift estimate (4)](ERDOS_404_MATCHED_HIGH_MOMENTS.md#four-groups-at-a-local-request)
and the triangle inequality give
\[
           |f(\theta)|\le 1-(1-\exp(-c_*\min(1,E)))/12 .
\]

For large \(E\) return to the raw groups. Write \(f_j(\ell)\)
for the absolute amplitude on group \(j\) after shifting all
phases by the indicated character \(\ell\). In the conditional
Fourier sum use \(0\le\ell<p^{g-a}\). Its normalizing denominator
is the total lift density, at least \(1/2\). For \(j\le3\),
Parseval on the lifts gives \(\sum_\ell f_j(\ell)^2\le3/2\)
by their maximum density. The startup conditioning leaves the
active sites independent across templates and fair bits. As
in the common shift proof, each \(f_j(\ell)\) is bounded by the
exponential of minus a fixed positive multiple of its own
active energy. Therefore
\[
  |f(\theta)|\le
  2\max_\ell\big[f_4(\ell)(f_1 f_2 f_3)(\ell)^{1/3}\big]
                 \prod_{j=1}^3(\sum_\ell f_j(\ell)^2)^{1/3}
          \le 3\exp(-c_2 E).
\]
Above \(2\log(3)/c_2\) absorb the constant into the exponent.
On the bounded remaining range use the first estimate,
decreasing \(c_1>0\). This proves (2).

## Integer carries at every moment order

**Upper bound in (1).** Use consecutive power shells
\([N-pL,N-L)\) with \(L\) a power of \(p\), from the shell
containing the cut \(N-n\) down to the
[terminal payment interval](ERDOS_404_MATCHED_HIGH_MOMENTS.md#reading-the-two-constraints-from-left-to-right)
of length \(H_0=p^{\lceil10\log_p u\rceil}\),
\(u=\lceil\exp(\sqrt{\log r})\rceil\). Partition each whole
shell first, with the marked pieces and cost threshold of the
four-group proof. Move the cut to the next cell boundary
towards \(N\), continuing to the end of a marked piece if it
would split that piece. Alternatively keep a cut already at
a piece boundary. This works also at a shell endpoint.
Cells have length \(O_p(\log n)\) and marked pieces length
\(O_p((\log n)^9)\) by the polynomial caps. An unmarked block
can be split at a cell boundary because its cost bound holds
on subintervals and the startup estimate holds on any nonempty
run of whole cells. This gives the claimed \(B\), with
\[
         r=B\log_p B+O_p(B),\qquad (B-1)!\le p^r.
\]
Use the preceding raw conditional construction on each unmarked
block. Use the marked and final payments unchanged. Subtract
the actual contributions and divide by the actual multipliers
in order, using fresh randomness at each request. The number
of blocks and total length lost to startup, marks and the final
interval are at most \(B^{0.63+o(1)}\). Any earlier sites up to
this cut can still pay their own precision, by keeping the
preceding pieces of the same partition and the aligned prefix
payment. The cap for the terminal payment fits since \(s+u<R\).

Take \(k\) independent positive and \(k\) independent negative
samples. If their high sums agree, the signed difference of
their whole values vanishes modulo \(q_B M\), hence modulo
\(p^r\). At every allowed \(N\) this implies that the signed
integer constant \(C_*\) at zero vanishes modulo \(p^r\).
Since the sum of absolute site constants is less than
\(3(B-1)!\), at most \(1+6k\) integers \(C_*\) need be tested.

Fix one. On an unmarked block with \(m\) sites write \(v_0=1\),
\(v_{i+1}=-d_{i+1}v_i\) for the constants in block units,
where \(d_{i+1}\) is the distance from \(N\) at that step.
Include the step to the next piece, so \(L_*=v_m\) and
\(g=v_p(L_*)\). Given the histories in all samples, the signed
constant on this block must be in one specified residue modulo
\(|L_*|\). Indeed subtract the known prefix constant from
\(C_*\), divide by its signed multiplier to this block, and
reject a noninteger quotient. Every later site contributes a
multiple of \(L_*\) in these units.

In Fourier inversion on this integer residue, (2) applies with
\(\theta_i=h v_i/L_*\), for every incoming request. Since
\(g\le D_B<r\), \(c_i\equiv v_i\bmod p^g\). The common
minimizer in (2) can be used across all \(2k\) draws.
Summing out the shift, which permutes \(h\) modulo \(|L_*|\),
bounds the conditional probability by
\[
  \frac{p^g}{|L_*|}\sum_{h\bmod |L_*|}
       \exp\left(-2c_1 k\sum_{i\in I}\|h v_i/L_*\|^2\right).
\]
Move backwards from \(i=m\). Passing from \(h\) modulo
\(|L_*/v_{i+1}|\) to \(h\) modulo \(|L_*/v_i|\) gives
\(d_{i+1}\) equally spaced points in phase \(i\). At an active
site their Gaussian sum is at most \(1+C_3d_{i+1}/\sqrt k\)
by retaining the nearest point and comparing the rest with
a Gaussian integral. A startup site costs the unrestricted
grid size. Thus the bound is at most
\[
                   p^g\prod_{i\in I}
                     (1/d_{i+1}+C_3/\sqrt k).
\]

These necessary events are observable at successive block
ends. Multiply the bounds by conditional expectation, allowing
arbitrary histories. The sum of \(g\)'s is at most \(D_B=O_p(B)\).
All tested distances are distinct in \([1,B-1]\).
Factor \(C_4/\sqrt k\), \(C_4\ge\max(1,C_3)\), from each
tested site. The remaining product is at most
\[
               \prod_{d=1}^{B-1}(1+B/d)
                    =\binom{2B-1}{B-1}<4^B .
\]
The cost of restoring the lost factors is at most
\(B^{B^{0.63+o(1)}}=\exp(o(B))\). Absorb this, \(p^{D_B}\)
and \(1+6k\) into the constant to the power \(B\).
This gives the upper bound in (1). Discarding derivative
constraints here costs little because of the choice of \(B\).
At greater widths the number of constants in this argument
can itself be exponential in \(r\).

## The transition in the number of large coefficients

**Corollary (A sharp exponent for the exceptional list).**
For \(0\le\beta\le1\) count the frequencies
\[
      L_\beta(\nu)=\#\{a\bmod M:
           |\widehat\nu(a)|^2\ge\exp(-B^{-\beta})\}.
\]
Then every law on one matched label satisfies
\[
   \log_p L_\beta(\nu)\ge (1-\beta)r/2-O_p(B\log\log B).
\]
The law from (1) satisfies
\[
   \log_p L_\beta(\nu)\le (1-\beta)r/2+O_p(B).
\]
For \(0<\beta\le1\) the same estimates hold with threshold
\(1-B^{-\beta}\). The count includes the principal character.
At \(\beta=1\) the lower bound is vacuous.

For the lower bound take \(k=\lceil 3B^{1+\beta}\log B\rceil\).
Outside the list the moment contributes at most \(M B^{-3B}\),
less than half the universal lower bound in (1) for large \(B\).
Each frequency contributes at most one. For the upper bound
take \(k=\lfloor B^{1+\beta}\rfloor\). Each listed frequency
then contributes at least \(\exp(-B)\). Apply the upper
bound in (1). Use \(r=B\log_p B+O_p(B)\) and \(s=o(B)\).
The threshold substitution follows from
\(e^{-2x}\le1-x\le e^{-x}\) for small positive \(x\), changing
the upper price to \(\exp(2B)\).

For the constructed law even the **location** of much of each
moment is determined. There exist constants \(A>1\) integral
and \(0<d<D_1\) so that, for \(2\le k\le B^2/A\), at least
half the \(2k\)-th moment comes from
\[
       d B/k\ \le -\log|\widehat\nu(a)|^2\le D_1 B/k .            \tag{3}
\]
Use \(+\infty\) at a zero. The contribution from smaller
losses divided by \(S_\nu(k)\) is at most
\[
 e^{(A-1)d B} S_\nu(Ak)/S_\nu(k)
             \le (e^{(A-1)d} C/(c\sqrt A))^B .
\]
Choose \(A\) large and then \(d\) small. Larger losses cost
at most \(e^{-D_1 B/2}S_\nu(\lfloor k/2\rfloor)/S_\nu(k)\),
which is at most \((e^{-D_1/2}\sqrt 3 C/c)^B\).
Choose \(D_1\) large. This proves (3) and, for example, gives
\(p^{r/2+O_p(B)}\) frequencies in a fixed band strictly between
zero and one at \(k=B\), using (1) for both count bounds.

## What must come from the earlier prefix

Return to the wider short interval of the
[earlier carry estimate (11)](ERDOS_404_MATCHED_HIGH_MOMENTS.md#a-separate-earlier-interval-and-the-weighted-overlap).
Use its \(W=pL(r)\), \(D=J(W-1)\) with \(J(i)=v_p(i!)\),
\(q=p^{D+s}\), \(Q=qM\). Take the earlier law \(\rho\)
on \([N-pW,N-W)\) with the prefix before it fixed. Take
\(\tau\) on the last \(W\) sites by choosing a label uniformly
and then using the matched law in that proof. Use the actual
common \((N-W)!\) units modulo \(Q\), with the prescribed
subtraction for the earlier carry. Set \(m=pW=o(r)\).

**Proposition (Large intermediate overlap with the prefix fixed).**
There are \(p^{r-o(r)}\) nonconstant frequencies \(a\bmod Q\)
such that, simultaneously,
\[
 \begin{split}
     2^{-m-1}&\le|\widehat\rho(a)|^2 < 1-1/K_0,\\
     2^{-m-1}&\le|\widehat\tau(a)|^2 < 1-1/K(t),\\
     t&=\log_p\operatorname{ord}(a\bmod M)> r-s-m ,
 \end{split}                                                       \tag{4}
\]
where \(K_0,K(t)\) are the moments in (11) and (1) respectively
of the cited proof. In particular removing all the nearly
maximal terms leaves an exponentially large **absolute** sum.

Indeed the convolution is supported on at most \(2^m\) points.
Parseval gives
\[
             \sum_{a\bmod Q}|\widehat\rho(a)\widehat\tau(a)|^2
                            \ge Q2^{-m}.
\]
Terms with either squared amplitude below \(2^{-m-1}\)
cost at most half this lower bound. There are at most \(Qp^{-m}\)
terms below or at the stated order cutoff. The entire earlier
near-unit list has size at most \(p^{o(r)}\) by (11) with
\(j=0\). For the terminal list use
\[
   \sum_{a\equiv v\bmod M}|\widehat\tau(a)|^2
       =q^{-1}\sum_{b\bmod q}|\widehat\nu_b(v)|^2.
\]
At each of the remaining orders (1) of the cited proof and
convexity bound the number of such packets with right side
at least \(1-1/K(t)\) by \(p^{t^{0.63+o(1)}}\).
There are at most \(r\) orders and \(q=p^{o(r)}\) lifts per
packet. The three exceptional counts together cost \(o(Q2^{-m})\).
This leaves squared product mass at least \(Q2^{-m}/3\)
in (4). Each term is at most one, proving the assertion.

Conditioning on the actual requested low label cannot by itself
repair this problem. With the earlier high laws \(\eta_y\)
and terminal laws \(\nu_{b_*-y}\) at any matching labels, write
\(A(v),B_*(v)\) for their respective mean squared amplitudes
under any one common distribution of \(y\). By Cauchy–Schwarz
and the fact that absolute amplitudes are bounded by one,
\[
 \begin{split}
 \sum_{v\ne0}\sqrt{A(v)B_*(v)}
   &\ge\mathbb E_y\sum_{v\ne0}
               |\widehat\eta_y(v)\widehat\nu_{b_*-y}(v)|^2\\
   &\ge M2^{-m}-1 .                                               \tag{5}
 \end{split}
\]
The last step is Parseval on the high group and the same mask
count for each pair of labels. It also holds with any other
joint budget of \(m\) binary sites. Even using the reserved
sites in these intervals cannot make the absolute sum less
than one for large \(r\). A particular target could still be
hit by cancellation in Fourier inversion.

There is no need to fix the prefix in (11). Take **any** random
choice on the preceding sites of the scheduled cap satisfying
the prescribed payment through \((N-pW)!\). In those factorial
units the resulting carry selects the next request through
\(d_0=J(pW-1)-D\) digits. For each realized prefix, use fresh
randomness for the law of (11) at exactly that request. In
\((N-W)!\) units the full earlier carry conditional on the prefix
is a translate of that law. Indeed the prefix carry plus the
chosen representative minus the required sum is divisible by
\(p^{d_0}\). Divide by the factorial multiplier of valuation
\(d_0\), retaining its unit. Thus for the **whole** earlier law
\(\widetilde\rho\), convexity gives, on every packet \(\mathcal P\),
\[
 \sum_{a\in\mathcal P}|\widehat{\widetilde\rho}(a)|^{2K_0}
 \le \mathbb E_{\rm prefix}
             \sum_{a\in\mathcal P}|\widehat\rho_{\rm request}(a)|^{2K_0}.
\]
The right side has exactly the bound (11) for a congruence
class of lifts. All physical choices in the two intervals and
the prefix use disjoint sites. The short count \(2^m\) in
(4) and (5) no longer bounds the number of masks once this
additional freedom is used.

The open issue is to exploit variation of the prefix **after**
each new request is paid, or retain signed cancellation at the
specified target. Counting only the largest individual terms
cannot bound the remaining absolute sum for two short intervals.
The earlier-cover hypothesis and the bridge from
[depth eighteen](ERDOS_404_DEPTH18_UNIFORM.md) remain necessary
for the proposed induction. These bounds do not prove an
infinite factorial sequence.
