# Cancelling a growing list of factorial frequencies on a short interval

A missing target at a **prescribed** boundary forces Fourier mass outside
every short list of frequency classes. The estimate below has two scales.
At \(p=257\) the list can have order \(\sqrt r/\log r\), and the classes
fix just \(r+O(r/\log r)\) low frequency digits. The mass forced outside
the list is \(p^{-o(r)}\). This is a lower bound **under failure**.
A conflicting upper bound for the actual matched weights is open.

The key is a second-order recurrence for the phases on a sparse sequence
of actual sites. It removes the boundary term even when \(v_p(N)=r\).
Earlier [short-interval cancellation](ERDOS_404_FRACTAL_UNCERTAINTY_TRIAL.md#removing-exceptional-aliases-with-compatible-factorials)
paid for that term at each cancellation. Its separate exponential-list
estimate used a much longer interval, finer classes and much larger
variation. Here the loss per cancellation depends on the maximum **gap**
in the sequence, even if its nearest site is far from the terminal point.

There is a useful analogy with signal reconstruction.
[Vetterli, Marziliano and Blu, Theorem 1 and its proof](https://www.ee.cuhk.edu.hk/~tblu/monsite/pdfs/vetterli0201.pdf)
recover periodic point sources from uniform samples after sinc filtering,
using a polynomial with prescribed roots once the frequencies are known.
Our steps are unequal and each physical step can be used only once.
We use normalization at frequency zero and a separate factorial estimate
on the size of the normalizing denominators. No sampling theorem is assumed.

## A recurrence with no unknown boundary parameter

Use reverse distances \(d=N-1-j\) and a start \(A\le j\).
Write \(J(m)=v_p(m!)\), \(E=J(N-1)-J(A)\),
\(w_d=(N-1-d)!/A!\), \(Q=p^{E+r}\).
Take a positive multiple \(N\) of \(p^r\) and \(0\le d<N-A<p^r\).
Then \(v_p(w_d)=E-J(d)\) at every such boundary.
Write \(e(x)=\exp(2\pi i x)\) and \(\|x\|\) for circular distance to zero.

**Lemma (Escape across sparse factorial sites).**
Take \(d_0>\cdots>d_m\), \(m\ge2\), with \(D=J(d_0)\le r\).
Set
\[
 P_i(X)=\prod_{\ell=d_{i+1}+1}^{d_i}(X-\ell),\quad
 b_i=P_i(0),\quad c_i=P_i'(0),\quad
 B=\max_{i<m}\{1,|b_i|,|c_i|\}.
\]
Suppose \(d_0!/d_m!\ge p^{r+D}\).
Then simultaneously for every character of order \(p^{E+t}\),
\(1\le t\le r\), with unit numerator \(a\),
\[
 \max_i\left\|\frac{a w_{d_i}}{p^{E+t}}\right\|
             \ \ge\ \frac{1}{8B^3}.                                      \tag{1}
\]
In particular a maximum gap \(g\) gives \(B\le(1+d_0)^g\).

**Proof.**
Let \(x_i\) be the centered real representative of the phase in (1)
and put \(u_i=x_{i+1}-b_i x_i\) in the reals. Each \(c_i\ne0\)
since its summands all have the same sign. The sum of absolute coefficients of
\(P_i\) is at most \(\prod_\ell(1+\ell)\), proving the bound on \(B\).
The exact recurrence \(w_{d_{i+1}}=P_i(N)w_{d_i}\) gives
\[
 u_i\equiv c_i N x_i,\qquad
 N x_{i+1}\equiv b_i N x_i\pmod1 .
\]
Indeed \(x_i\) has exact denominator \(p^{t+J(d_i)}\) and
\(N^2 x_i\) is integral. Thus
\[
                  c_i u_{i+1}\equiv b_i c_{i+1}u_i\pmod1
                  \qquad (0\le i<m-1).                              \tag{2}
\]
If all the phases were smaller in magnitude than \(1/(8B^3)\),
then \(|u_i|<1/(4B^2)\). The difference in (2) has magnitude less
than one, so equality holds in the reals.

If \(u_0\ne0\), its denominator divides \(p^D\), by the first
congruence and \(t\le r\). Telescoping now gives
\[
 |u_{m-1}|=
 \left|\frac{c_{m-1}}{c_0}\prod_{i=0}^{m-2} b_i\right| |u_0|
 \ \ge\ \frac{d_0!/d_m!}{B^2 p^D}\ \ge\ p^r/B^2 ,
\]
which is impossible. Otherwise all \(u_i=0\) and
\(|x_m|=(d_0!/d_m!)|x_0|\ge1\), also impossible.
This includes the case where the entire linear term vanishes.
The small real quantity tested in (2) has just three successive
phase inputs. There is no division by a possibly nonunit modulo \(p\).

## From phases to a list of frequency classes

Put \(q=p^{E+s}\) with \(0\le s<r\), and \(M=Q/q=p^{r-s}\).
Call \(h\bmod Q\) fine if \(M\nmid h\). This is exactly the range
of orders above with \(t>s\). For a measure on masks we use
\(\widehat\sigma(h)=\sum_x\sigma(x)e(hx/Q)\) at their actual values.

**Proposition (A signed filter and the residual at a missing target).**
Suppose \(2k\) disjoint site sequences satisfy the lemma, with bounds
\(B_i\) and all their distances at most \(L\). Put \(b=r+J(L)\)
where \(L<N-A\). Given any list \(\mathcal L\) of at most \(k\) fine
residue classes modulo \(p^b\), there is a real signed measure
\(\sigma\) on binary masks of the sequences with
\[
 \widehat\sigma(0)=1,\qquad
 \widehat\sigma(h)=0\quad(h\bmod p^b\in\pm\mathcal L),\qquad
 \|\sigma\|_1\le V=\prod_{i=1}^{2k} 4 B_i^3.                                \tag{3}
\]
Let \(\lambda\) be **any** probability law on masks of sites disjoint
from all the sequences, uniform modulo \(q\). Fix the target \(y\bmod Q\)
and form the signed sums within each frequency class,
\[
 L_y(c)=\sum_{h\equiv c\bmod p^b} e(-hy/Q)\widehat\lambda(h).
\]
If \(y\) is unattainable using the two sets of sites together, then
for every such list
\[
 \boxed{\quad
 \sum_{\substack{c\bmod p^b,\ M\nmid c\\c\notin\pm\mathcal L}}
                  |L_y(c)|\ \ge\ V^{-1}.
 \quad}                                                               \tag{4}
\]
In particular \(\lambda\) can be the convolution of a uniform coarse
section and any further disjoint independent laws. The quantities
in (4) are then products at the **same** frequencies.

Assign a separate sequence to each class in \(\pm\mathcal L\). At a representative
\(h_i\) use (1) to choose one site \(w\) with
\(\|h_iw/Q\|\ge1/(8B_i^3)\). Throughout that class
\(z=e(h_iw/Q)\) is unchanged because \(Q/\gcd(w,Q)\mid p^b\).
Use the factor
\[
                 \frac{\delta_w-z\delta_0}{1-z}.
\]
Its mass is one, its transform is zero on this class, and its
variation is at most \(4B_i^3\) since
\(|1-e(x)|\ge4\|x\|\). Convolve the factors and take the real part
**after** convolution. Both signs were included
before this last step, so conjugation preserves the required zeros.
Each mask uses each physical site at most once.

If \(y\) is missing, the coefficient of \(\lambda*\sigma\) at \(y\)
is zero by support. Inversion gives
\[
  0=1+\sum_{\substack{c\bmod p^b,\ M\nmid c\\c\notin\pm\mathcal L}}
                  L_y(c)\widehat\sigma(c).
\]
Here the coarse law kills nonzero multiples of \(M\).
The whole filter is constant on each class. The triangle inequality
proves (4). In particular one may select the largest \(|L_y(c)|\) **after**
choosing \(\lambda\), since the entire site pool was set aside.
A separate list in each summand would not justify (4).
Signed measures serve only to detect support. No negative selection
or repeated factorial enters a representation.

There is a direct interpretation at the requested lower digits.
Set \(H=Q/p^b\), a divisor of \(q\). If \(Z\) has law \(\lambda\),
orthogonality gives
\[
 L_y(c)=\mathbb E\left[e\left(\frac{c(Z-y)/H}{p^b}\right)
                    \,\middle|\, Z\equiv y\pmod H\right].
\]
Indeed the indicator of the match appears multiplied by \(H\), and
the match has probability \(1/H\). The sequence masks preserve it
automatically. Thus (4) retains all the phase cancellation from
matching the low part at this one target, even when \(Q\) is enormous.
When \(r=R\) below, there is just one unresolved digit and the sum
in (4) uses only unit frequencies.

## Placement from the verified base

**Theorem (Growing lists on compatible short intervals at 257).**
At \(p=257\) start blocks at \(R=19\cdot4^i\), \(i\ge0\), and take
\(R\le r<4R,\ s=R-1\). Use width caps
\[
 U_j=pj\ (j\le18),\qquad U_r=p^{\lceil R/2\rceil+1}.
\]
Work at the full cap \(A=N-U_r\).
For each block we specify one pool using at most one site per layer.
Different blocks use disjoint reverse layers. At every \(p^r\)-divisible
boundary there are sequences for (3) in that pool with
\[
 k=\Theta_p(\sqrt r/\log r),\qquad
 b=r+O_p(r/\log r),\qquad
 \log_p V=O_p(r/\sqrt{\log r})=o(r).                                  \tag{5}
\]
They work at all fine conductors, and their placement is independent
of the requested frequencies. The estimates on the sequences require
no binary lifting hypothesis.

For the application of (4), assume the earlier all-divisible covers
with the inherited exclusions defined below. Then a disjoint uniform
coarse section exists at the prescribed boundary. This implication
starts with [depth eighteen](ERDOS_404_DEPTH18_UNIFORM.md) and
the smaller all-divisible covers. In the first block it uses no
unproved intermediate depth at the same endpoint. The claim (5)
is about the parameters of (3), with no assertion that the
left side of (4) is small enough.

### Sparse sequences and their cost

An ordinary layer consists of \(p\) consecutive indices beginning at
a multiple of \(p\). In reverse coordinates use the following bands
of complete layers, with \(n\) the number of layers in the band.
For \(i=0\) take \(12p\le d<19p\), \(n=7\). Thereafter put
\[
 \ell=\lceil\log_p R\rceil,\quad n=\lceil R/(4\ell)\rceil,\quad
 X=pn,\qquad X\le d<2X.
\]
Use \(L\) equal to the last distance in the band.
The next \(n\) is at least twice the current one for \(i\ge1\).
Indeed \(\ell\) increases by at most one. For \(\ell=1\)
the transition is from 19 to 38 layers, and for \(\ell\ge2\)
use \(R(\ell-1)/(2\ell(\ell+1))\ge2\) before rounding.
Hence the bands are disjoint and avoid the twelve-layer base.
We have \(J(L)\le r\), since \(J(L)\le L/256\) and for \(i\ge1\)
we have \(2pn/256\le R\). For \(i=0\) use \(J(19p-1)=18\).

Exclude every window \([Y-U_j,Y)\) with \(A<Y<N\) and
\(j=v_p(Y)\ge2\). All endpoints have depth below \(R\) since
\(U_r<p^R\). In reverse distances the excluded windows start at
\(N-Y\), a positive multiple of \(p^j\), and extend to larger
distances. The excluded layers through distance \(2X-1\)
number at most
\[
  2n\sum_{j\ge2}U_j/p^j<0.02n .
\]
Indeed the portion through eighteen is at most
\((2p-1)/(p-1)^2\) and the tail is bounded by
\(\sum_{j\ge19}p^{3/2-j/2}\).
The first band has no exclusions.

Take one site per remaining layer. In descending distance order
deal these sites cyclically among \(2k\) sequences with
\[
 k=\max\{1,\lfloor\tfrac12\sqrt{n/\ell}\rfloor\},
\]
using \(\ell=1\) for the first band. There \(k=1\), and the
shorter sequence spans more than \(3p\) steps with all factors
at least \(p\). In the other bands \(n\ge19\) and
\(2k\le\sqrt n\). Each sequence spans at least
\(p(0.98n-4k)>pn/2\) steps, after allowing for the end layers.
In detail, for \(m'\) available layers the difference between
the ranks of the extreme sites of one sequence is at least
\(m'-4k+1\), and one layer of distance suffices for the offsets.
All sequences have at least three sites. Since
\(\log_p X\ge\ell/2\) (use \(X>p^\ell/(4\ell)\) for \(\ell\ge2\)),
the base-\(p\) log of the product along a sequence is at least
\(pn\ell/4\ge pR/16>r+J(L)\). The first band also satisfies
the required product bound since \(3p>75+18\).

To estimate the gaps locally, an interval of length \(H\) in
the band meets at most
\[
 H/100+3\sum_{2\le j\le\log_p(2X)}U_j
              \ =\ H/100+O_p(\sqrt X)
\]
excluded sites. For each depth count endpoints within \(U_j\)
of the interval, using \(U_j<p^j\). Sum \(U_j\le p^{j/2+3/2}\)
for the growing depths. Between successive sites of a sequence
there are at most \(2k\) complete available layers. It follows
that the largest gap is \(O_p(k+\sqrt X)=O_p(\sqrt X)\).
By (1) and (3),
\[
 \log_p V=O_p(k\sqrt X\log X)=O_p(r/\sqrt{\log r}).
\]
This proves (5). More generally any positive \(k=o(\sqrt{r/\log r})\)
gives subexponential cost for sufficiently large blocks.

### Why the coarse witnesses are compatible

Use the [shared budget for blocks](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#inherited-deletions-with-one-earlier-terminal-cover)
in the following form. In a block require the full lift to survive
any inherited deletion confined to bands of **later** blocks,
using at most one site per layer and avoiding the protected windows
at this endpoint.
This is the induction statement still to be proved. The present
band is untouched by those deletions. The union of inherited deletions
and the entire current pool costs at most one site per layer.

At the same endpoint call the earlier cover at \(s=R-1\).
In the first block use the twelve-layer depth-eighteen certificate,
disjoint from the pool and all later bands. Otherwise use the full
previous cap. The deletions and pool within it are precisely of the
allowed type for that preceding block, since every protected interior
endpoint there is also protected now. This yields the terminal
payment through \(E+s\) in the current units once the earlier
positions have been paid.

Here are the details of the earlier payment. The start of the full
cap is safe because \(p^j\mid U_r\) for each interior depth \(j\),
so \(Y-A\ge p^j>U_j\) when \(j\ge2\). Starting at the left endpoint
of the terminal payment, partition backwards. At an endpoint of
depth one take the preceding layer, which still pays the outgoing
digit by [ordinary deletion resilience](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#auxiliary-masks-sharing-an-anchor-pool).
At a deeper endpoint use its earlier cover with no deletions, entirely
within the excluded window, and continue at its actual start. For
depths through eighteen the established widths are at most \(pj\),
using the [covers through fifteen](ERDOS_404_DEPTH15_UNIFORM.md),
[eight layers at sixteen](ERDOS_404_DEPTH16_UNIFORM.md),
[twelve at seventeen](ERDOS_404_DEPTH17_UNIFORM.md) and twelve at
eighteen. These smaller covers can all use at most twelve layers,
so they also avoid the bands if used at the same endpoint.
All starts are \(p\)-aligned. In forward order a block ending at
\(Y\) with start \(Z\) pays \(J(Y)-J(Z)\) digits from valuation
\(J(Z)-J(A)\), with a unit conversion. Thus the complement covers
modulo \(q\). Choosing one witness per label uniformly gives the
section. Its actual high digits are retained in (4).

One may also take a uniform prefix section up to a cut in this
partition and an independent uniform section for the rest. The first
pays the digits before the cut and the second the remaining coarse
positions. Uniformity follows by the unique choice of the two
labels for each combined label. This version retains the product
of the two transforms for estimating overlap. No second complete
cover is needed.

## What the real recurrence rules out

**Proposition (Limits of the interval and a test against replacement weights).**
The order \(r/\log_p r\) of the physical interval in (5) has a
length obstruction. Fix \(\epsilon>0\). Suppose a band of distances
at most \(r^{1+o(1)}\) spans at most
\((1-\epsilon)r/\log_p r\) steps and lies in the window. At
boundaries with \(v_p(N)\ge r+J(d_0)\), where \(d_0\) is the
largest distance, cancelling even one particular primitive
frequency on this band requires variation at least
\(p^{(\epsilon-o(1))r}\).

Indeed choose the primitive frequency so that the initial phase
is \(1/p^{r+J(d_0)}\), by inverting the initial unit. All succeeding
ratios specialize at zero. Thus every binary mask phase has a real
representative of magnitude at most
\[
  \frac{(d_0+1)\max(1,d_0)^{(1-\epsilon)r/\log_p r}}
       {p^{r+J(d_0)}} \le p^{-(\epsilon-o(1))r}.
\]
Subtract the transform at the chosen frequency from the mass one
and use \(|1-e(x)|\le2\pi |x|\). This also works for complex weights.
A common translate of the band values has no effect on a zero.

The [fixed binary predecessor example](ERDOS_404_BINARY_PREDECESSOR.md#physical-realization-and-low-payment)
also fails the short-interval estimate, even **above** this length.
In that example use its own \(O_p(r)\) window for \(r>19\).
Place the selector pairs as early as possible, using up to 30 pairs
per layer as allowed there. The selector uses at most \(9(r-1)+1\)
pairs, so it ends by layer \(0.3r+O(1)\) from the left. The other
paired increases end by layer \(257u/2560+O(1)\), where \(u=W/p-20\)
is the number of prefix layers and \(u\ge r+80\). The bands of (5)
eventually lie strictly in the prefix, in its last \(o(r)\) layers
and before the final twenty layers. Thus all their weights in that
example are pure \(p^{e_t}\), with \(e_t\le E\).
At frequency one every mask phase there is
\(O_p(r p^{-r})\). Cancellation costs at least \(p^r/O_p(r)\)
in variation. In the **same window** with genuine factorials, (1)
and (3) apply on those very sequences with the costs (5).
This comparison uses only the local sequences. It makes no claim
of inherited coverage for the replacement system.

## Outstanding estimate

For an actual section and compatible additional masks, compute
the matched \(|L_y(c)|\) on the fine classes modulo \(p^b\).
Delete the \(k\) largest conjugate pairs. An upper bound strictly
below \(1/V\) for the remaining sum would contradict (4).
For example, exponential decay \(p^{-c r}\) for fixed \(c>0\)
would suffice beyond a cutoff. The size of an exceptional set
alone gives no such estimate, and the sum can involve many more
classes than the number removed. The finite bridge from the
verified base to such a cutoff would also have to satisfy the
same exclusions. Neither this bound nor an all-depth lift is
established here.

## Integer checks

Run from the repository root under Python 3.12.3 with assertions enabled.

~~~sh
python3 research/factorial/verify_erdos404_sparse_phase.py
~~~

The [checker](verify_erdos404_sparse_phase.py) alternates extreme
offsets in successive layers. It checks disjointness and sufficient
span for the first nine blocks. The last of these has \(R=1245184\),
\(k=92\) and 1617 excluded layers in the band.
For the first three blocks it also tests both endpoint depths,
each sequence, the extreme fine conductors, three unit numerators and
\(N/p^r=1,3p,p^{D+1}\) in units local to each sequence, for a total of
270 phase tests. Direct products verify the affine specialization,
the three-site congruence and (1) with integers. These checks do not
enumerate all boundaries or verify the residual sum in (4).

The coefficient bound in (1) can be weaker than the reciprocal
denominator on a short finite example. A second check therefore
isolates precisely the cases where the first site does **not** by
itself certify (1). For \((p,r,d_0)=(3,6,12),(5,7,12),(7,7,14)\)
and \((11,6,14)\) it uses distances from \(d_0\) down to zero, both
in full and omitting \(2,4,6\). It enumerates \(N/p^r\bmod p^D\)
including zero, \(1\le t\le r\), and all positive unit numerators
\(a<p^{t+D}/(8B^3)\) in first-site units. These exhaust possible
violations up to sign. In all 110019 such tests a later site
supplied the bound by direct integer multiplication.
