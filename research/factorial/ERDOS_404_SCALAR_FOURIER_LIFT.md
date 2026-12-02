# Scalar Fourier lifting for Erdős #404

This is the derivative-free route to the unbounded-jump obligation in
[Erdős #404](ERDOS_404_FACTORIAL_SUMS.md). It uses the aligned windows of
the [constant–derivative construction](ERDOS_404_CONSTANT_DERIVATIVE_LIFT.md)
and evaluates every weight at the actual boundary. The Fourier criteria
apply to fixed lower residues in the scalar group.

## Complement at the same frequency

**Theorem (Scalar complementary Fourier criteria).**
Let \(N=p^r u\), write \(D=J_p(W-1)\), and normalize the window by
\((N-W)!\). Use \(Q=LM\) with \(L=p^{D+s}\), \(M=p^{r-s}\), and assume
that the reserved anchor covers modulo \(L\). For each disjoint free
family \(R=A,B\), let \(\mu_R\) be the unconditioned scalar subset-sum
law with fair independent choices and actual weights \(F_j(N)\).
Put \(\Phi_R(h)=|\widehat\mu_R(h)|^2\), and define
\[
 S_R(t)=\sum_{h\equiv t\ (\mathrm{mod}\ M)}\Phi_R(h),\qquad
 E_R(t)=\frac{S_R(t)}{S_R(0)}.
\]
The two families and anchors give full scalar coverage if
\(\sum_{t\ne0}\sqrt{E_A(t)E_B(t)}<1\).
For cancellation alone, take any probability \(\sigma\) on an upper
fibre of the compatible incoming carry support. It suffices that
\[
               \sum_{t\ne0}|\widehat\sigma(t)|\sqrt{E_A(t)E_B(t)}<1.       \tag{1}
\]
There is a second criterion that fixes one *combined* lower residue.
With \(U(t)=\sum_{h\equiv t\ (\mathrm{mod}\ M)}\Phi_A(h)\Phi_B(h)\),
full scalar coverage follows from
\(\sum_{t\ne0}\sqrt{U(t)/U(0)}<1\).

For each low residue \(b\) of family \(R\), let \(w_{R,b}\) be its
probability and \(\nu_{R,b}\) its conditional upper law. Low-coset
Parseval, as in the [two-family argument in the current proof](ERDOS_404_FACTORIAL_SUMS.md#a-two-family-fourier-criterion),
expresses \(E_R(t)\) as the average of \(|\widehat\nu_{R,b}(t)|^2\)
with weights proportional to \(w_{R,b}^2\). Sample the two low residues
independently with these weights. The anchors correct the remaining low
digit block to reach the lower class of \(\sigma\). Their upper residue
and the carry from adding low residues contribute a translation.
For any such translation, Fourier inversion bounds the probability of
an upper match below by \(1/M\) times one minus the sum of the absolute
nonprincipal Fourier products, including \(|\widehat\sigma(t)|\).
Cauchy–Schwarz bounds the expected error by (1). Thus some pair of low
residues gives a positive match probability. A point mass in place of
\(\sigma\), for each target, gives the full-coverage version. Applying
the same Parseval identity to \(\mu_A*\mu_B\) gives the combined test,
by averaging \(|\widehat\nu_b(t)|\) over its lower classes.

Direct scalar evaluation works with wider windows as well. If \(D\le r\),
the Taylor identity expresses each scalar Fourier character as the joint
constant–derivative character \((h,hu\bmod p^D)\). When \(D+s\le r\),
every \(h\) in the alias sum for \(t\) has \(hu=tu\bmod p^D\), and the
denominator uses the derivative character zero. When \(D+s>r\) the
derivative character varies across the aliases. This is a restriction
of the joint Fourier transform to an evaluated line, with no derivative
class fixed in either family.

### A wider scalar induction envelope

**Proposition (Exponential scalar window envelope).**
For \(r\ge10\) one can use the prescribed width \(W_r=p^{\lceil r/2\rceil}\)
at \(p=41\). Assume every size \(10\le j<r\) has an all-boundary cover
in its prescribed window. The reserved terms then cover modulo
\(p^{D+9}\), and a balanced split retains more than \(16W_r/p-O(1)\)
free terms per family. The scalar criteria apply to these windows
even when \(D>r\).

Set \(A=N-W_r\). Every interior boundary \(B\) of size \(j\) has
\(j<\lceil r/2\rceil\) and \(B-A\ge p^j\). Reserve its known width
\(K_j=p\) for \(2\le j\le6\), \(K_7=2p\), \(K_8=K_9=3p\), and
\(K_j=W_j\) thereafter, all at most \(p^j\). These intervals fit.
They are nested or disjoint. In fact, if their endpoints have
sizes \(i\le j\), their distance is at least \(p^i\). When the
smaller-size endpoint comes later its interval is disjoint from
the other one. When it comes earlier, its endpoint and the
start of the later interval are both multiples of \(p^i\),
so its interval is disjoint or contained. Equal sizes give
disjoint intervals. It therefore suffices to use the maximal
protected intervals for the lower cover.

Reserve the final \(3p\) terms for the nine-digit terminal cover,
whose width starts after the last interior jump of size at least
two. Reserve the usual six anchors in each untouched layer.
Cover lower digits by proceeding through the disjoint reserved
covers and ordinary layers. The terminal cover supplies the last
\(9\) digits beyond \(D\). The fraction of protected terms from
interior jumps is at most
\(\sum_{j\ge2}K_j/p^j<1/35\), using
\(\sum_{j\ge10}p^{-\lfloor j/2\rfloor}=2p^{-5}/(1-1/p)\).
Outside those intervals and the terminal reserve there are 35
free sites per layer. Balancing the split gives the claimed
lower bound. To use this envelope one needs a scalar Fourier
estimate uniform over the actual weights at every boundary,
plus compatible covers for any sizes before that estimate starts.

## Conductor shells and a scalar terminal bound

Let \(\Delta_A,\Delta_B\) be independent differences of two independent
subset selections from their respective families. Put
\(C_{R,0}=\Pr(\Delta_R\equiv0\bmod L)\) and
\(C_{R,k}=\Pr(\Delta_R\equiv0\bmod Lp^k)\).
The characteristic function of \(\Delta_R/L\) conditioned on
\(\Delta_R\equiv0\bmod L\) is \(E_R\), by summing the full Fourier
transform over its low aliases. In particular,
\[
 \sum_{p^k t=0}E_R(t)=p^k\,C_{R,k}/C_{R,0}.
\]
The cross mass has the exact analogue
\[
 \sum_{p^k t=0} E_A(t)E_B(t)=p^k\,
 \frac{\Pr(\Delta_A,\Delta_B\equiv0\bmod L,
                 \ \Delta_A+\Delta_B\equiv0\bmod Lp^k)}{C_{A,0}C_{B,0}}.   \tag{2}
\]
Subtracting adjacent cumulative masses gives the cross mass at exact
order \(p^k\). Its square root times \(\sqrt{p^k-p^{k-1}}\) bounds that
shell's contribution to (1) with \(|\widehat\sigma(t)|\le1\).
This bound tests matching frequencies. Replacing the cross mass by
the product of the two separate masses can lose the complementarity.

**Proposition (Scalar and mixed terminal collision bounds).**
In the aligned prime-41 construction assume the smaller-window
envelope from the constant–derivative proof. At any scale
\(1\le k\le r-s\), take a terminal width \(V\) divisible by \(p\) with
\(V\le W\) and \(3(V-1)!<p^{s+k}\). Let \(m_A,m_B\) count the free
terms of the two families in this piece. Then
\[
 \frac{C_{R,k}}{C_{R,0}}\le p^{J_p(V-1)+s}2^{-m_R},\qquad
 \sum_{p^k t=0} E_A(t)E_B(t)\le
             p^{k+2J_p(V-1)+2s}2^{-(m_A+m_B)}.                     \tag{3}
\]
The first bound also holds for the combined family with
\(m_R=m_A+m_B\). These estimates are uniform in the boundary parameter.

Write \(i=W-V\), \(d=v_p(F_i(N))\). The late weights are multiples of
\(p^d\) and \(D-d=J_p(V-1)\). Distinct late masks of the union have
distinct scalar sums modulo \(Lp^k\). To see this, divide their
difference by \(F_i(N)\). A collision implies divisibility by at
least \(p^{s+k}\). At the negative-factorial specialization the
normalized signed sum is congruent modulo \(p^{s+k}\) and has magnitude
less than \(3(V-1)!\). Its only possible integer zero is the last
equal-sign pair, excluded by the terminal reserve. This is the
[short-window collision argument](ERDOS_404_FACTORIAL_SUMS.md#growing-families-with-a-common-low-residue).

For one family let \(\rho_R\) be the probability that its earlier
difference lies in \(p^d\mathbb Z_p\). Its total difference lies there
with the same probability. Thus \(C_{R,0}\ge\rho_R/p^{D+s-d}\) by
Cauchy–Schwarz in the coarse cosets. A full collision requires the
earlier difference to lie there, and the maximum late difference
probability is \(2^{-m_R}\) by injectivity and Cauchy–Schwarz. This
proves the first inequality and works for the combined family. The
event in (2) forces both earlier differences into \(p^d\mathbb Z_p\).
Given their values the probability of the sum of the late differences
at any prescribed residue is at most \(2^{-(m_A+m_B)}\), using
injectivity for the union. Cancel \(\rho_A\rho_B\) to get the second
inequality.

For large \(k\), an aligned \(V\) of order \(k/\log k\) satisfies
the height inequality. Protected intervals with ends in this piece
cost at most \(j\) layers each, with at most \(V/p^j\) such ends at
size \(j\). A window straddling the cut is included in that count.
The terminal piece therefore retains a linear fraction of its sites
in each family. Relative collision decays as \(2^{-\Omega(k/\log k)}\).
The scalar estimate pays for just \(J_p(V-1)\) digits per family in
the index argument. It still leaves exponential-scale control open.
For \(r\ge10\) one can also reserve the last \(3p\) terms and use the
[nine-digit terminal cover](ERDOS_404_FACTORIAL_SUMS.md#prime-41-and-equal-low-residues)
with \(s=9\). This removes two additional layers from the reservoirs
while reducing the upper modulus to \(p^{r-9}\).

## Convolution through nested lattices

**Proposition (Exact multiscale Fourier transfer).**
Let \(G\) be a finite abelian group and \(H_i\) descending subgroups.
Suppose the next independent block law \(\eta_i\) is supported on
\(H_i\), and \(\mu_i\) is the accumulated prefix law. For a character
\(\chi\) of \(H_i\), define the normalized energy
\[
 E_i(\chi)=\frac{\sum_{\xi|_{H_i}=\chi}|\widehat\mu_i(\xi)|^2}
                 {\sum_{\xi|_{H_i}=1}|\widehat\mu_i(\xi)|^2}.
\]
Convolve with \(\eta_i\) and cut to \(H_{i+1}\). For a character \(\chi'\)
of \(H_{i+1}\), the exact transfer is
\[
 E_{i+1}(\chi')=\frac{\sum_{\chi|_{H_{i+1}}=\chi'}
                             E_i(\chi)|\widehat\eta_i(\chi)|^2}
                          {\sum_{\chi|_{H_{i+1}}=1}
                             E_i(\chi)|\widehat\eta_i(\chi)|^2}.
\]
Indeed convolution multiplies each fine Fourier energy by the squared
coefficient of the new block at its restricted character. Regrouping
the fine characters by their old and new restrictions gives the
formula. For the combined prefix use the product of the two block
energies at the same \(\chi\). At \(H_i=L\mathbb Z/Q\mathbb Z\) this
normalization is exactly the one in (1). Empty reserved layers can be
represented by the unit point mass, which leaves multiplication
trivial and still restricts the character at the cut.

The same transfer is a conditional convolution on the difference
side. Write \(\rho_i\) for the law of the prefix difference given
membership in \(H_i\). If \(\widetilde\eta_i(x)=\eta_i(-x)\), form
\(\tau_i=\rho_i*\eta_i*\widetilde\eta_i\) in \(H_i\), then restrict
\(\tau_i\) to \(H_{i+1}\) and divide by \(\tau_i(H_{i+1})\). This is
\(\rho_{i+1}\) because the event of reaching \(H_{i+1}\) after adding
a difference supported in \(H_i\) requires the prefix difference to
already lie in \(H_i\). Its Fourier transform gives the normalized
transfer above. For a block in \(H_i=p^{d_i}\mathbb Z/Q\mathbb Z\),
its scalar multiplier at character \(a\) is
\[
 \prod_{j\,\text{in block}}
   \cos^2\!\left(\frac{\pi a (F_j(N)/p^{d_i})}{Q/p^{d_i}}\right),
 \qquad F_{j+1}(N)=(N-W+j+1)F_j(N).
\]
The carry law therefore needs the recurrence at precision \(Q/p^{d_i}\)
before the cut, even when the next quotient has order only \(p\).

For factorials with \(D\le r\), evaluation \(\epsilon\mapsto N\) in
\(\mathbb Z/p^{D+r}\mathbb Z\) is a ring map because \(N^2=0\) there.
The dual-number lattices \(F_j(\epsilon)\mathcal O\) push forward to
the scalar ideals \(p^{v_p(F_j(N))}\). Across an interior size-\(v\)
jump the known dual cyclic quotient of order \(p^{2v}\) projects by
reduction to the scalar quotient of order \(p^v\). One can equivalently
adjoin the evaluation kernel to each dual lattice before taking
quotients. After the last factorial layer one still needs to cut from
the scalar ideal at valuation \(D\) to the lower cutoff \(D+s\).
This last cut has no fresh free weights. The transfer formula keeps
the correlations between the character lifts surviving earlier cuts.

Ordinary quotient coverage by itself does not control this transfer.
For example, the last free layer is \([N-2p,N-p)\) in the six-digit
layout. Its normalized weights for either 17- or 18-offset family
have distinct subset sums modulo \(41^7\), by the exact replay below.
This check is uniform when \(v_p(N)\ge7\), since the weights are then
the reductions at \(N=0\). The valuation of the layer is \(D-1\),
so this is precisely the lower congruence in units of its first term.
Each of its own lower fibres is a singleton, despite the ordinary
quotient cover. On this layer alone every squared conditional upper
Fourier coefficient is one. Mixing must involve the earlier choices.

There is also a shared-frequency obstruction for any two reservoirs
confined to the same short terminal piece. Normalize by its first
factorial, write \(D'=J_p(V-1)\), and take
\(V\le(\log p)r/(2\log r)\). For large \(r\), all subset constants in
that piece lie in a real interval of length at most
\(3(V-1)!\le3p^{r/2}\). The fine characters \(h=np^{D'}\), with
\(1\le n\le p^{r/4}\), depend only on the subset constants modulo
\(p^r\). On any lower fibre their phases lie on an arc of length at
most \(6\pi p^{-r/4}\), up to a common translation. They give distinct
nonzero upper characters for large \(r\). Hence both reservoirs have
associated upper Fourier moduli at least \(\cos(3\pi p^{-r/4})\) on
those same characters in every nonempty lower fibre. These common
modes alone force the complementary sum to grow without bound.
The short terminal piece in (3) therefore cannot supply the needed
frequency complement by itself.

## Wider finite calibration

The [exact replay](verify_erdos404_scalar_spectrum.py) uses the wide
allocator at every size 10–19. The widths range from 369 to 738 and
the internal valuation spans from 8 to 17. Replaying the previous
joint diagonal calibration on these same windows is inconclusive
throughout this range.

For the derivative-free test use the actual weights at an arbitrary
size-\(r\) boundary, projected to \(Q=41^3\), with \(L=41\).
The projection is independent of the boundary since \(N\) vanishes
modulo \(41^3\). With the entire wide allocation the exact shell-wise
upper bound on the complementary sum is below \(4\cdot10^{-11}\)
at each of the ten tested sizes.

A second test projects to \(Q=41^4\), still with \(L=41\), and
thins the two disjoint families. Give each a distinct free unit in
layer zero, giving two lower labels. For the other terms, take 14
free sites of the first family in layer one and the second family's
free sites in layers two and three. The two upper laws in either
lower class of a family differ only by a translation. The first
upper support has at most \(16\,384\) elements and the second at
most \(1\,681\), out of \(68\,921\). In each wide window the exact
shell-wise overlap bound is below \(0.034\), while Cauchy–Schwarz
using the separate spectral masses gives a bound greater than 12.
This locates genuine frequency complementarity in the projected,
lower-conditioned factorial problem.

The replay also isolates the terminal free layer in both families
at the actual scalar lower cutoff \(L=41^D\), with \(s=0\). On
dividing all its weights by their common \(41^{D-1}\), the first
two upper shells are exactly those for \(L=41\) modulo \(41^3\),
up to multiplication by a unit. The bound for those two shells
together is below \(0.352\) at every tested size. These two digits
already lie within the established terminal cover.

To compute (2) exactly, the replay tabulates the subset counts,
forms within-lower-fibre cyclic autocorrelations by integer
convolution, and sums the products of the two autocorrelations at
each conductor cutoff. The square roots in the shell bounds are
rounded up using integer comparisons. These calibrations concern
the indicated projections. The lifting condition uses
\(L=41^{D+s}\) and \(Q=41^{D+r}\).

From the repository root, using Python 3.12, replay with

~~~sh
python3 research/factorial/verify_erdos404_collision_window.py --wide --calibrate {10..19}
python3 research/factorial/verify_erdos404_scalar_spectrum.py {10..19}
python3 research/factorial/verify_erdos404_scalar_spectrum.py --thin {10..19}
~~~

The open estimate is the complementary high-frequency mass for
the actual lower and upper moduli, uniformly over larger jumps.
The transfer formula isolates the contributions of the same
characters across lattice cuts. Inequality (1) also permits a bound
weighted by the actual incoming carry spectrum at one compatible
lower residue.
