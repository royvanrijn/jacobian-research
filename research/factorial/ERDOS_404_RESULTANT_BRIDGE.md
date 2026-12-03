# A longer binary carry buffer from resultants

A common polynomial factor controls all collisions of short
factorial masks at a large congruence precision. At one complex
root, the magnitudes of a long consecutive run of factorial
weights increase geometrically. The masks on that run are
therefore distinct at the actual \(p\)-adic boundary. This gives
many compatible binary carries even when the boundary parameter
has arbitrary higher digits.

**Lemma (A dissociated factorial interval from a resultant bound).**
For an integer \(x\ge2\), write \(P_i(X)=\prod_{j=1}^i(X+j)\)
and consider the weights \(P_i(x)\) for \(0\le i<m\).
Let \(p\) be a prime and \(g\) a positive integer with
\[
 \frac{g}{m}>
   \max\left\{\max_{1\le i<m}v_p(x+i),\
              m\log_p(2m+3)+\log_p 2\right\}.
\]
There is a consecutive interval of at least \((m-6)/2\)
of these weights on which all subset sums are distinct
modulo \(p^g\).

A collision gives a nonzero polynomial
\(P(X)=\sum_{i<m}\epsilon_i P_i(X)\) with
\(\epsilon_i\in\{-1,0,1\}\) and \(P(x)\equiv0\bmod p^g\).
If there is no such polynomial, the whole interval works.
Every collision polynomial is monic up to sign and has degree
at most \(m-1\). Its complex roots lie within distance two
of some \(-j\), \(1\le j<m\). Indeed, when all the factors
have magnitude at least two, the last nonzero product
strictly dominates the sum of all earlier products.

Factor one collision polynomial \(P\) over the integers and
choose a monic irreducible factor \(f\) with
\(v_p(f(x))/\deg f\ge g/m\), by the degree-weighted average
over factors counted with multiplicity. For any other
collision polynomial \(Q\), the integer Bezout identity
for the resultant shows that \(\operatorname{Res}(f,Q)\) is
divisible by \(p^{\lceil(\deg f)g/m\rceil}\), since
both \(f(x)\) and \(Q(x)\) are divisible by this power.
Each complex root \(z\) of \(f\) has \(|z|\le m+2\), so
\(|Q(z)|\le 2(2m+3)^m\). The product formula for the
resultant and the strict bound on \(g/m\) force
\(\operatorname{Res}(f,Q)=0\), hence \(f\mid Q\).

No root \(z\) of \(f\) equals any \(-j\) with \(1\le j<m\).
Such a root would force \(f=X+j\), contrary to the valuation
bound. Fix a complex root \(z\) of \(f\). The factors of
magnitude below two have indices in an interval of at most
four consecutive integers. On a consecutive run of at
least \((m-6)/2\) sites, between-site factors are all of
magnitude at least two and the products are nonzero.
Geometric dominance rules out any ternary relation
at \(z\) on this run. Since every collision modulo \(p^g\)
would have vanished at \(z\), the run has the stated property.

**Theorem (Uniform square-root-scale carry supply at 257).**
Take \(p=257\). Use \(U_j=pj\) for \(j\le15\) and either
width envelope
\[
 U_j=\max(pj,p\lceil p^{0.9j-1}\rceil),\qquad\text{or}\qquad
 U_j=\max(pj,p\lceil p^{j-1}/j^4\rceil)
            \quad(j\ge16).
\]
Assume the earlier all-divisible binary covers in these
widths through depth \(r-1\). For all sufficiently large \(r\)
and every \(p^r\)-divisible boundary \(N\), there is an aligned
window \([A,N)\) of width \(W\in[U_r/4,U_r]\) with an
interior cut \(E\). For any target in units of \(A!\),
the masks before \(E\) that settle the digits through \(J(E)-J(A)\)
give at least \(2^{0.9m}\) distinct compatible carries
modulo \(p^{J(N-1)-J(E)+r-1}\), where
\[
                     m=\left\lfloor
                            \sqrt{\frac{U_r}{64pr}}
                        \right\rfloor.
\]
The suffix after \(E\) still has a disjoint coarse cover
through that modulus, using one previous depth-\((r-1)\)
terminal cover. In particular it suffices to have fewer
than \(2^{0.9m}\) coarse labels with an omitted fine digit
on this suffix. This is a uniform
\(\exp(\Omega_p(\sqrt{U_r/r}))\) defect allowance.

### Placing the longer buffer

Put \(a=\lfloor\log_p U_r\rfloor\) and use the grid
of widths divisible by \(p^s\), where
\[
           s=\lceil\log_p(mr)\rceil,\qquad
           s_0=s+\lceil\log_p r\rceil .
\]
We have \(s_0<a\) for large \(r\), \(p^s\ge mr\), and
\(\sum_{j\le s_0}U_j=o(m)\) in either envelope.
For the first envelope \(s_0=\tfrac12a+O_p(\log r)\)
and the exponential part of that sum is
\(O_p(p^{0.9s_0})\). For the second,
it is \(O_p(p^{s_0}/s_0^4)=O_p(m/r^2)\).
The polynomial terms in \(s_0\) are also \(o(m)\).

As in the [unrounded width construction](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#a-one-digit-lift-without-a-separate-fine-palette),
reserve \([Y-U_j,Y)\) for each interior exact depth-\(j\)
boundary \(Y\), \(j\ge2\). Both envelopes have
\(\sum_{j\ge2}U_j/p^j<1/100\).
For \(A=N-W\), a window ending at depth \(j<s\)
cannot cross \(A\), because \(A\) is a multiple of \(p^j\)
and \(U_j<p^j\). For \(s\le j\le s_0\), any endpoint strictly
after \(A\) is at least \(p^s\) away, and its width is
\(o(m)\), so its reservation misses \([A,A+m]\).

For \(s_0<j\le a\), the fraction of grid starts with
a reservation intersecting \([A,A+m]\) is
at most \(2(m+U_j+2p^s)/p^j\). Indeed the endpoint
is a multiple of \(p^j\), and the \(p^s\)-grid of starts
runs through at least one full period modulo \(p^j\).
Summing this fraction gives \(o(1)\). No larger interior
depth can occur because \(N\) is divisible by \(p^r\)
and \(N-Y<W<p^{a+1}\) for \(A<Y<N\).
Discarding \(W<U_r/4\) leaves more than half of the grid
starts, so two consecutive grid widths remain.
The previous terminal cover is
away from \([A,A+m]\), since \(U_{r-1}/U_r\) tends to
\(p^{-0.9}\) or \(p^{-1}\).

A cut is safe when it lies in the interior of no reservation.
The preceding argument gives a safe \(A\). In any interval
of length \(M\asymp m\) in \([A,A+m]\), the number of
unsafe \(p\)-grid positions is at most
\[
 \frac{2M}{p}\sum_{j\ge2}U_j/p^j
          +O_p\!\left(\sum_{j\le s_0} U_j/p+s_0\right).
\]
At depth \(j\), there are at most \((M+U_j)/p^j+2\)
possible endpoints, and each covers at most \(U_j/p+1\)
grid positions. This gives the bound using \(U_j<p^j\).
In particular there is a safe position in each such
interval. Counting reserved sites by the same endpoint
bound gives at most \(M\sum_j U_j/p^j+o(m)\) of them.

### Completing the masks without collisions

Let \(W_0,W_1\) be the two safe widths with
\(W_1-W_0=p^s\), and put \(g=\min_i[J(W_i-1)+r-1]\).
We have \(g\ge U_r/(4p)-1\) by counting multiples of
\(p\) in \([1,W_i-1]\). For each width the first \(m\)
weights are polynomials in the common boundary variable
\(X\), namely \(\prod_{j=1}^k(X-W_i+j)\), \(0\le k<m\).
If both widths admit a collision modulo \(p^g\) at \(X=N\),
choose their nonzero signed difference polynomials
\(Q_0,Q_1\), monic up to sign. By geometric dominance,
each root of \(Q_i\) lies within distance two of one of
the centres \(W_i-j\), \(1\le j<m\).
Because \(p^s\gg m\), the two root sets are disjoint.
Their resultant is a nonzero integer divisible by \(p^g\).
At a root of \(Q_0\) each factor of each term of \(Q_1\)
has magnitude at most \(p^s+2m+3\), so the resultant
has magnitude at most
\[
                  \bigl(2(p^s+2m+3)^m\bigr)^m < p^g .
\]
The last inequality follows from \(p^s\le p m r\)
and \(\log_p(p^s+2m+3)<r\) for large \(r\).
This contradiction makes the entire first \(m\) sites
distinct in subset sums for at least one width.

Use that width and choose a safe \(p\)-grid cut \(E\)
in the last \(m/20\) positions. On \([A,E)\), the
reservations and nine anchors in each unreserved ordinary
layer cover its low digits and leave at least \(0.9m\)
free sites. This follows from the site-count bound
and \(0.95(1-9/p-1/100)>0.9\).
Use strong induction within the two safe cuts.
For a higher carry use its reserved
window after covering up to its starting point. For an
ordinary carry use the layer's anchors, or sites already
in the reservations. Since every window has aligned
start and end, a reserved layer lies entirely in the
reserved union.

For each subset of the free sites, choose an anchor mask
that matches the remaining low digits through \(J(E)-J(A)\).
All changing sites are in the first \(m\) positions,
including the anchor choices. The resulting sums are
distinct modulo \(p^g\), hence modulo \(p^{J(W-1)+r-1}\).
Dividing the target residuals by \(E!/A!\) gives distinct
coarse carries at \(E\). Finally, the safe cut permits
the usual binary induction on the suffix up to its
terminal depth-\((r-1)\) window. That window covers the
last coarse digits because \(p^{r-1}\mid N\). A carry
outside the incomplete coarse labels then gives the full
local representation. A uniform estimate on those
labels and a finite starting bridge remain necessary
for infinite cancellation.

**Corollary (A linear-over-depth bridge for small boundary representatives).**
Under the same width hypotheses, fix \(C\ge1\).
If \(N\equiv N_0\bmod p^{g_0}\) with
\[
        |N_0|\le p^{Cr},\qquad
        g_0=\lfloor U_r/(8p)\rfloor ,
\]
the carry allowance can be increased to
\(\exp(\Omega_{p,C}(U_r/r))\). This includes \(N=p^r\)
and every sufficiently overdivisible \(N\).

Use \(m=\lfloor U_r/[100p(C+1)r]\rfloor\).
On the width grid with
\(s=\lceil\log_p(m\sqrt r)\rceil\), we have \(s<a\)
and \(p^s\gg m\). Also
\(\sum_{j\le a}U_j=o(m)\) in both envelopes.
For \(j<s\) the reservations start after \(A\)
by the same alignment argument. For \(j\ge s\)
the first possible endpoint strictly after \(A\)
is at least \(p^s\) away, so none of these
reservations reaches the first \(m\) sites.
Choose any grid width in \([U_r/4,U_r]\).
All cofactor magnitudes at \(N_0\) in these
first sites are at least two: \(p^r\mid N_0\)
for large \(r\), and \(m=o(W)\), \(W=o(p^r)\).
Nonempty ternary differences therefore have
nonzero specialized value, of absolute value
less than \(2(2p^{Cr})^m<p^{g_0}\).
The weights agree with their specialized values
modulo \(p^{g_0}\), so all masks are distinct at
that modulus, and hence at the full coarse
modulus in units of \(A!\). Choose the safe cut
and complete the masks as above. The same count
of at least \(0.9m\) independent free sites applies.

## High Fourier moments on frequency-prefix classes

**Proposition (Uniform high moments of the binary bridge law).**
Assume the hypotheses of the uniform square-root-scale bridge at
prime 257. Work on its two safe adjacent width-grid placements
\(W_0,W_1\). Their spacing is \(p^s\), with
\(s=\lceil\log_p(mr)\rceil\), so \(p^s\gg m\). Let
\[
  F_i=J(W_i-1)+r,\qquad
  b_*=\left\lfloor\tfrac12\min(F_0,F_1)\right\rfloor,\qquad
  g=\min(F_0,F_1)-b_* .
\]
Use the same \(m=\lfloor\sqrt{U_r/(64pr)}\rfloor\).
Take any integer \(1\le h\le p^s/16\). There is one of these
widths \(W\) for which the prefix of \(m\) factorial sites is
\(h\)-dissociated modulo \(p^g\): every signed vector with
coefficients of magnitude at most \(h\) that gives zero modulo
\(p^g\) is the all-zero vector.

Indeed, if both widths had a nontrivial relation, use a polynomial
\(Q_i(X)=\sum_{j<m}c_{ij}P_j(X-W_i)\) for each width, where
\(P_j(X)=\prod_{\ell=1}^{j}(X+\ell)\) and \(|c_{ij}|\le h\).
A nonconstant such polynomial has all its complex roots within
distance \(h+1\) of some \(W_i-\ell\), \(1\le\ell<m\):
when every factor has magnitude at least \(h+1\), the last
nonzero term dominates the sum of all earlier terms. This follows
by dividing by the largest product term and using the finite
geometric series with ratio at most \(1/(h+1)\).
A nonzero constant polynomial cannot be a relation since \(g\gg\log_p h\).

The two root regions are disjoint because
\(m+2(h+1)<p^s\). The leading coefficients are nonzero integers
of magnitude at most \(h\). For a root \(z\) of \(Q_0\), each
factor in \(Q_1(z)\) has magnitude at most \(p^s+m+h+3\), giving
\(|Q_1(z)|\le 2h(p^s+m+h+3)^m\).
The product formula therefore bounds the logarithm of their
nonzero resultant by
\[
    m^2\log_p(p^s+m+h+3)+m\log_p(2h^2)
      \le m^2r+O(mr)<g
\]
for large \(r\). The integer Bézout identity still makes the
resultant divisible by \(p^g\), contradiction.

Use a safe cut \(E\) in the last \(m/20\) of this entire good
prefix and put \(A=N-W\), \(D=J(E)-J(A)\), \(Q=p^{F-D}\)
where \(F=J(W-1)+r\). Here \(p^s\mid A\) and \(E-A<m<p^s\), so
\(D=J(E-A)\le m/(p-1)\) and \(F-D\ge b_*\) for large \(r\).
The bridge has \(n\ge0.9m\) free sites.
Choose a fair independent binary mask on these free sites,
then deterministically choose a disjoint anchor witness in the
prefix to match the low target through \(D\). Let \(S\) be the
resulting normalized total in units of \(A!\). For the given
target \(X_0\), let \(\eta\) be its residual carry law in the
cyclic group of order \(Q\), after division by \(E!/A!\).

Fix \(1\le k\le h\), any \(0\le b\le b_*\), and any frequency
prefix \(t\bmod p^b\). Then
\[
 \frac{p^b}{Q}\sum_{a\equiv t\bmod p^b}|\widehat\eta(a)|^{2k}
           \ \le\ \left(\frac{\binom{2k}{k}}{4^k}\right)^n .
\]
To see this, expand the \(2k\)-th power with two groups of \(k\)
independent bridge draws. Summing over the lifts puts the
difference of the two residual sums to zero modulo \(Q/p^b\).
In the original normalization that is \(p^{F-b}\mid
\sum_i S_i-\sum_i S'_i\). The coefficient vector of this last
difference lies in \([-k,k]\), so \(h\)-dissociation forces
all the site counts to be equal, including the free site counts.
The moment is exactly the probability of full site-count
agreement, independently of the specified frequency prefix.
This is at most the probability of agreement on the independent
fair free sites. At one site the probability that two independent
\(\operatorname{Bin}(k,1/2)\) variables agree is
\(\binom{2k}{k}/4^k\).

The anchor choices can vary with the free mask. The coincidence
test retains their coefficients before bounding the agreement
probability using the free sites alone.

Writing \(u_k=\binom{2k}{k}/4^k\), the recurrence
\(u_{k+1}/u_k=(2k+1)/(2k+2)\) gives
\(u_k\le(k+1)^{-1/2}\) by induction. The bound is uniformly
exponentially small in \(m\log(k+1)\), up to \(k\) exponential
in \(r\). For any actual probability law \(\varpi\) on the lifts
of \(t\), with \(H=Q/p^b\) and \(k>1\), Hölder now bounds its
carry-square expectation by
\[
 \sum_a\varpi(a)|\widehat\eta(a)|^2
   \ \le\
   (k+1)^{-n/(2k)}
   \left(\frac1H\sum_a(H\varpi(a))^{k/(k-1)}
                  \right)^{(k-1)/k}.
\]
The resulting test for an actual terminal difference law is given in
the [missing-target argument](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#testing-the-actual-bridge-carries).

## Irreducible factors in boundary-dependent signed switches

**Proposition (A factor-degree requirement for a boundary-dependent valuation).**
Fix \(0<D<p^r\) and a signed difference of two binary masks
whose earliest nonzero site is \(N-D\).
After division by \((N-D)!\), write its normalized difference as
\[
  Q(N-D),\qquad Q(t)=\sum_{j=0}^{D-1}c_j\prod_{\ell=1}^{j}(t+\ell),
  \qquad c_j\in\{-1,0,1\},\quad c_0=\pm1 .
\]
Except for the terminal pair \(D=2,\ Q(t)=\pm(t+2)\),
the following holds. If the normalized difference has different
valuations at two positive \(p^r\)-divisible boundaries, then
\(Q\) has an irreducible factor over \(\mathbb Z\) of degree at least
\[
                         \left\lceil\frac{r}{\log_p(D+2)}\right\rceil .
\]
More quantitatively, if every irreducible factor has degree \(l\)
with \(l\log_p(D+2)\le r-h\) for an integer \(h\ge1\), then
\[
                    Q(N-D)/Q(-D)\in 1+p^h\mathbb Z_p
\]
for every positive \(p^r\)-divisible \(N\).

The highest nonzero coefficient in the rising factorial basis
is \(\pm1\), so the nonconstant polynomial is monic up to sign.
As in the resultant argument, its complex roots are within
distance two of some \(-j\), \(1\le j<D\). Every monic irreducible
factor \(F\) of degree \(l\) therefore has
\(\lvert F(-D)\rvert\le(D+2)^l\).
In addition \(Q(-1)=c_0=\pm1\). If \(-D\) is a root, its
linear factor evaluated at \(-1\) divides \(\pm1\), forcing
\(D=2\). The formula for \(Q\) at \(D=2\) then gives precisely
the terminal pair. This pair's normalized difference is
\(\pm N\) and vanishes through the full depth-\(r\) window
precision after restoring its leading factorial.

For every other switch, all \(F(-D)\) are nonzero.
A factor with \(l\log_p(D+2)<r\) has
\(v_p(F(-D))<r\). Integer polynomial evaluation gives
\(F(N-D)\equiv F(-D)\bmod p^r\), so this factor's valuation
is constant and the ratio of evaluations belongs to
\(1+p^{r-v_p(F(-D))}\mathbb Z_p\).
Apply this to every factor, including multiplicities.
The valuation of the leading factorial also has the same
offset in any aligned normalization with width less than
\(p^r\), by the fixed valuations of all interior factors.

In particular, at widths \(D=O_p(r)\), variation requires
a factor of degree \(\Omega_p(r/\log r)\). The assertion
leaves room for factors of those degrees and for highly
divisible constant specializations.

## Geometric depth blocks and an older terminal cover below the buffer scale

**Theorem (A geometric width schedule for the all-divisible resultant bridge).**
At \(p=257\) use the verified depth-fifteen base with
\(U_j=pj\) for \(j\le15\). Start blocks at
\(R_i=16\cdot4^{i-1}\), \(i\ge1\). For \(R_i\le r<R_{i+1}\) set
\[
 U_r=p\left\lfloor p^{R_i-1}/R_i^4\right\rfloor,\qquad
 s_i=R_i-1,\qquad
 m=\left\lfloor\sqrt{U_r/(64pr)}\right\rfloor .
\]
At every positive \(p^r\)-divisible boundary, assume the earlier
all-divisible covers in these widths. Then the square-root
resultant bridge and its high moments apply with the
same-endpoint earlier cover at depth \(s_i\), allowing
\(h=r-s_i\) fine digits. The compatible carries are distinct
at the resulting coarse precision. The previous terminal
width satisfies \(rU_{s_i}=o(m)\). Every interior jump in the
chosen window belongs to a previous block. The width and cut
inequalities below hold from \(r=16\).

The reservation fraction obeys
\[
 \sum_{j\ge2}\frac{U_j}{p^j}
 \le \frac{2p-1}{(p-1)^2}
       +\frac{p}{p-1}\sum_{i\ge1} R_i^{-4}<\frac1{100}.
\]
Write \(U=U_r\), \(R=R_i\), \(U_{\rm old}=U_{s_i}\) and
\(\sigma=\lceil\log_p(mr)\rceil\).
We have \(U\ge p^R/(2R^4)\) and
\(m\ge p^{R/2}/(64\sqrt p R^{5/2})\), using \(r<4R\).
For \(R=16\), \(U_{\rm old}=15p\); for \(R\ge64\) it is
at most \(p^{R/4}\). In particular
\(rU_{\rm old}<10^{-4}m\) throughout.
For the first block use \(p>2^8\), \(\sqrt p<2^5\)
in the lower bound on \(m\). For later blocks the ratio
is bounded by \(256\sqrt p R^{7/2}p^{-R/4}\), which is
below \(10^{-4}\) at \(64\) and decreases.
Also \(p^\sigma\le p m r<U/4\) by the displayed bounds.
There are at least two adjacent grid widths in
\([U/4,U]\) and \(\sigma<r\).

For a grid width set \(A=N-W\). The interior depths
are at most \(a=\lfloor\log_p U\rfloor<R\).
If \(j<\sigma\), the endpoint \(A\) is aligned modulo
\(p^j\), so a reservation of width \(U_j<p^j\)
cannot cross it. If \(j\ge\sigma\), the first possible
endpoint strictly after \(A\) is at least \(p^\sigma\)
away. Its reservation of width at most \(U_{\rm old}\)
misses the first \(m\) sites. In an interval of length \(L\)
in those sites, the covered part of the depth-\(j\)
reservations has length at most \(LU_j/p^j+3U_j\):
there are at most \((L+U_j)/p^j+2\) possible endpoints.
Summing gives at most \(L/100+3rU_{\rm old}\), and
counting cut positions on the \(p\)-grid divides this bound
by \(p\), up to \(O(r)\) rounding. There is a safe aligned
cut in the last \(m/20\) sites. The entire previous
terminal window is far after the cut.

The signed-coefficient resultant proof applies to the two
grid widths with \(g=\lceil\min_i F_i/2\rceil\).
For \(h_{\rm dis}\le p^\sigma/16\), its integer resultant
has logarithmic height at most \(m^2r+3mr\le 2m^2r\)
since \(p^\sigma+m+h_{\rm dis}+3<p^r\) and \(m>3\).
This is below \(g\ge U/(8p)-1\).
Thus the same signed-box dissociation and low guard
completion give \(\exp(\Omega_p(m))\) distinct coarse
carries and the exact prefix moments. The comparison
also works at the coarser cutoff \(F-h\), since \(h\le r\)
and \(F-h\ge g\). Ordinary layers with budgeted deletions
supply \(\Omega_p(m)\) free bits as in the
[block-aged argument](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#shared-budgets-for-blocks-of-depths).
All valuation comparisons use \(v_p(N-d)=v_p(d)\) for
\(0<d<W<p^r\), including at higher valuations.

The schedule isolates the old same-endpoint terminal
cover at a scale below the carry supply in logarithmic
size. It leaves \(h=O(r)\) fine digits. A weighted
terminal estimate at this cutoff would still be needed
to run the induction beyond its verified base.
