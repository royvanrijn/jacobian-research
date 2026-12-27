# Why uniform lower labels alone cannot control a pair of factorial runs

The [overlapping runs estimate](ERDOS_404_OVERLAPPING_RUNS.md#consequence-for-one-legal-law-at-a-missed-target)
leaves an issue of **spectral weight**. We test two possible
simplifications of that issue. In both tests the payments are
arbitrary independent binary sums, with no constraint that their
weights be factorials. Both payments cover every lower label.
All intermediate sets in the reciprocal deficit argument have
more than \(70\%\) of their relevant spectral mass on two
frequencies.

* At \(Q\mid N\), for **any requested pair** we can keep all the
  actual factorial additions throughout a surrounding interval
  of length of order \(W/\log W\). The two frequencies pass
  throughout that interval. Both payments may depend on the pair.
* We can also use one pair of payments for a whole window in
  a modified sequence. Only \(O_p(\log^2 W)\) recurrence steps
  need change. The new additions preserve the valuations, the
  residue of each weight through all but \(o(W)\) of the \(F\)
  digits and at least half the unit digits. The two frequencies
  pass throughout this **modified** window.

Thus an estimate for the actual law cannot follow just from
uniformity of the paid labels and the exact recurrence in the
neighborhood of the tested pair. Even extensive but incomplete
recurrence data need care. Neither example is a failure of the
factorial cover.

## Concentration with all labels paid

Use \(Q=qM,\ M\ge257\) odd, \(Q\) odd and \(q\ge2\).
Use the [reciprocal deficit notation](ERDOS_404_RECIPROCAL_DEFICIT.md#a-deficit-for-an-arbitrary-number-of-remaining-digits).
For \(A\subseteq\mathbb Z/Q\) meeting each residue \(y\bmod q\)
write \(n_y\) for the corresponding number of elements. Put
\[
 f_A(x)=1_A(x)/n_{x\bmod q},\quad
 Z(A)=\|f_A-1/M\|_2^2=\sum_y(1/n_y-1/M).
\]
With counting measure and unnormalized Fourier transform, the
spectral probability on \(M\nmid b\) is
\(\rho_A(b)=|\widehat f_A(b)|^2/(QZ(A))\) if \(Z(A)>0\).
Indeed the transform on the multiples of \(M\) is zero except
for the constant term \(q\).

**Lemma (Two large atoms through every intermediate addition).**
Let \(b\) be a unit modulo \(Q\). Suppose the available independent
binary shifts \(w_i\) satisfy
\[
                        \sum_i\|b w_i/Q\|\le 1/1000 .             \tag{1}
\]
There are independent payments \(T,P\), each covering every
label modulo \(q\), such that
\[
 A_U=T+\sum_{i\in U}\{0,w_i\},\qquad
 A_U+P\ne\mathbb Z/Q,\qquad
               \rho_{A_U}(b)+\rho_{A_U}(-b)>7/10                 \tag{2}
\]
for every subset \(U\) of sites. The same target is missed
throughout. Each payment needs at most \(1+\log_2 Q\) additional
binary positions with arbitrary weights.

**Proof.** Multiply the group by \(b\), a permutation also on
the labels. In these coordinates use the integer intervals
\[
                bT=[0,(Q-1)/2],\qquad bP=[0,q-1].
\]
An interval \([0,J]\) is a binary sumset. Use powers of two up
through \(2^{l-1}\) with \(l=\lfloor\log_2(J+1)\rfloor\), then
adjoin \(J-(2^l-1)\) if positive. The two intervals overlap
or touch, since the extra shift is at most \(2^l\).
Use separate positions and multiply back by the inverse of \(b\).

Take centered representatives of the transformed shifts.
The union defining \(bA_U\) is an interval of consecutive
integers reduced modulo \(Q\), since all translates of \(bT\)
overlap. Its cardinality \(L_U\) is between \((Q+1)/2\) and
\((Q+1)/2+Q/1000\) by (1). Even with \(bP\) added the range
lies between \(-Q/1000\) and \(0.501Q+q\), so for example
\(\lfloor3Q/4\rfloor\) in these coordinates is always missed.

On each label, \(n_y\) differs from \(L_U/q\) by less than
one, hence \(0.49\le n_y/M\le0.51\). In the unwrapped
interval, the points of each label are equally spaced by
\(q\). Their midpoint is within \(q/2\) of the midpoint
of the interval, by considering the two end gaps. In the
direction of that common midpoint the projection of their
average unit phase is therefore at least
\[
 \cos(\pi/M)\,\frac{\sin(\pi n_y/M)}{n_y\sin(\pi/M)}
 \ \ge\ \frac{0.99^2}{0.51\pi}>0.61 .
\]
Thus \(|\widehat f_{A_U}(b)|>0.61q\), whereas
\(0<QZ(A_U)\le (51/49)q^2\). The conjugate coefficients have
joint probability exceeding \(2(0.61)^2(49/51)>7/10\).
\(\square\)

## Exact local weights at a prescribed pair

Use the [same window and grid](ERDOS_404_OVERLAPPING_RUNS.md#two-runs-and-one-choice-of-digits)
with \(p=257,\ R\le r<R^3,\ W=p^{\lceil9\log_p R\rceil},\
A=N-W,\ D=J(W-1),\ F=D+r,\ Q=p^F,\ q=p^{D+R-1}\).
Write \(w_i=i!/A!\). In what follows \(Q\mid N>0\), an allowed
family of boundaries for the all-divisible claim, and \(W\) is
sufficiently large.

**Proposition (A prescribed pair carrying large spectral mass).**
For any grid pair in the overlapping runs theorem there is an
interval of length \(\lfloor(\log p) W/(6p\log W)\rfloor\) in
the first half containing both runs on which (2) holds
with the actual \(w_i\) as all the binary shifts. Both atoms
satisfy the joint test with zero failures and the joint absolute
distance requirement. For pairs outside the discarded cluster
the same two atoms thus put mass above \(7/10\) into an incoming
event satisfying (9) of that theorem.

**Proof.** The span of a pair is \(O_p(\sqrt W)\), so choose
such an interval starting at \(i_0\). As in the
[local obstruction](ERDOS_404_RECIPROCAL_DEFICIT.md#the-arithmetic-test-has-to-link-different-intervals),
take \(b\) inverse to the unit part of \(w_{i_0}\) modulo
\(Q\). Then \(bw_{i_0}/Q\) equals \(p^{-u(i_0)}\) modulo one
with \(u(i_0)=r+J(N-1-i_0)\ge W/(3p)\).
Each subsequent multiplier is congruent modulo \(Q\) to a
signed integer of magnitude at most \(W\). Thus the total
in (1) on this interval is bounded by
\(W p^{-W/(6p)}\). This gives both pass requirements for
\(b,-b\), of order parameter \(t=r\). Apply the lemma.
\(\square\)

## What happens if a few recurrence steps are left unchecked

**Proposition (Large atoms for an entire modified window).**
At the same boundaries one can replace all \(w_i\) by residues
\(w'_i\bmod Q\), \(A\le i<N\), satisfying (2) with \(b=1\).
Both atoms have total phase distance \(o(W^{-C})\) for every
fixed \(C>0\). The replacements have the following properties.

* With \(e_i=v_p(w_i)\) and \(u_i=F-e_i\),
  \[
    w'_i\equiv w_i\pmod {p^{\max(F-H,e_i+\lceil u_i/2\rceil)}},
           \qquad H=\lceil 2W/\log W\rceil .
  \]
* The recurrence \(w'_{i+1}=(i+1)w'_i\bmod Q\) holds except
  at \(O_p(\log^2 W)\) edges. The starting weight is one.
* For every allowed separation and all but a vanishing fraction
  of grid pairs, the modified pair events still obey the
  counting upper bounds in (8) of the overlapping runs theorem
  above every prefix. These events for the modified phases carry
  mass above \(7/10\) simultaneously.

**Proof.** Start a block at \(n=A\). At each block start put
\[
 h_n=\min(H,\lfloor u_n/2\rfloor),\qquad
 \ell_n=\min\left(N-n,\left\lfloor h_n/(2\log_p W)\right\rfloor\right).
\]
All lengths are positive since \(u_n\ge r\gg_p W^{1/9}\).
Choose \(w'_n\) to be the centered representative of \(w_n\)
modulo \(p^{F-h_n}\). Follow the recurrence for the remaining
\(\ell_n-1\) positions of the block. Start the next block at
\(n+\ell_n\) if this is below \(N\).

The valuations are unchanged. At site \(i\) in this block
the difference is divisible by \(p^{F-h_n+e_i-e_n}\), giving
both congruences since \(u_i\le u_n\). The first representative
is one. By \(Q\mid N\) the multipliers can again be represented
by signed integers of magnitude at most \(W\). Thus
\[
                    \|w'_i/Q\|\le p^{-h_n} W^{\ell_n}
                                      \le p^{-h_n/2}.
\]
Here \(h_n\gg_p W^{1/9}\), so even the sum over the full
window decays faster than any power of \(W\). Apply (2).

To count blocks put \(d=N-n\). Then \(u_n=r+J(d-1)\gg_p d\).
Except possibly for the final block, the length is at least
a constant times \(\min(W/\log W,d)/\log W\).
While \(d\ge W/\log W\) there are \(O_p(\log^2 W)\) blocks.
Below this threshold each dyadic range of \(d\) has at most
\(O_p(\log W)\) starts, giving \(O_p(\log^2 W)\) overall.

For any allowed separation, omit the pairs whose hull crosses
a block boundary. Each boundary costs \(O(1+\sqrt{\log W})\)
grid pairs, a negligible loss in total. Also omit the discarded
cluster from the original proof. Within each remaining hull
the initial unit alone may have changed in (1) of that proof.
It still permutes the lift parameter. The joint polynomials,
relation test and uniform upper bounds therefore hold
unchanged. The spectral assertion uses the same two atoms for
all these modified events. \(\square\)

This last construction is local to the specified modulus.
The payments in both propositions are external to the interval.
In particular the law from the factorial allocation could have
additional restrictions from the positions used in its payments.
The modified events can also be translated relative to the genuine
events at a prefix. A proof must retain some further information
about the physical witnesses or the links across the entire window.
