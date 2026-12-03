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
