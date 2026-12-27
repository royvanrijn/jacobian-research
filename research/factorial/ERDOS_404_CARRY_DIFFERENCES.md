# Tests on the carries of a factorial phase path

For the genuine factorials there is a restriction on the **values**
of the intervening carries. It holds at every prescribed boundary,
including higher valuations. Even when the phase matrix has full
row rank the carries cannot be polynomial on each class modulo a
small period over the interval below. We prove this with a
finite-difference argument.

We then test how much is lost if the arithmetic of a few intervening
steps is left out. A modified system with the same disjoint payment
positions as in the [broken link construction](ERDOS_404_BROKEN_LINKS.md)
can have all the following properties simultaneously.

* Every fine character has the linear rank property of the
  [prescribed products theorem](ERDOS_404_PRESCRIBED_PRODUCTS.md#deterministic-rank-and-phase-bounds)
  on the indicated first-half runs, and passes the nonvanishing
  test on the carries.
* Even the phase escape threshold can be increased to \(c_0/W\)
  on runs of asymptotically the same length, for all fine
  characters at once.
* One primitive character has total absolute distance
  \(O_p(\log^2 W/W)\). The binary sums miss a target.

Only \(O_p(\log^2 W)\) recurrence edges are changed. This shows
why using the new rank and escape conclusions in place of the
exact links still loses essential information. In particular
the nonzero carries of the modified path can have denominators
that would be impossible for the genuine system.

## A difference test at the actual boundary

Use the [cubing schedule and fine characters](ERDOS_404_PRESCRIBED_PRODUCTS.md).
In brief \(p=257\), \(R=19,19^3,\ldots\), \(R\le r<R^3\),
\(W=p^{\lceil9\log_p R\rceil}\), \(p^r\mid N>0\), \(A=N-W\),
\(J(j)=v_p(j!)\), \(D=J(W-1)\), \(Q=p^{D+r}\).
All unmarked logs are natural. At \(m=N-c-1\), write
\[
 y_j=\left\langle \frac{z(m+j)!}{p^{D+t}A!}\right\rangle,\qquad
 q=p^u,\quad u=t+J(c),\quad a=N-c,
 \quad R\le t\le r,\quad p\nmid z,
\]
with centered representatives in turns. The exact denominator of
\(y_0\) is \(q\). Let \(E\) denote forward shift and put
\[
                 K_j=(c-j)y_j+y_{j+1}.
\]
Thus \(K_j\equiv N y_j\bmod 1\). These are integer carries when
\(q\mid N\). For general boundaries we retain them as real numbers.

**Theorem (Excluding short difference equations).** Suppose
\(t\log W\le c<W\). Put \(H=\lfloor 2c/5\rfloor\) and use sites
\(0,\ldots,H\). Let \(f\) be any monic integer polynomial of degree
\(1\le s\le10\) with
\[
             \|f\|_1\le 2^s,\qquad \|X f'(X)\|_1\le 2s,
       \qquad b=\lfloor c/(2000s)\rfloor ,
\]
where the norms sum absolute monomial coefficients. For all
sufficiently large \(R\),
\[
            (f(E)^b K)_j\ne0 \quad\text{for some }0\le j<H-sb . \tag{1}
\]
In particular take \(f=X^s-1\). The carries cannot agree on these
\(H\) edges with polynomials of degree below \(b\) on the classes
modulo \(s\), even allowing different polynomials on different
classes. When \(q\mid N\), a nonzero output has magnitude at
least one. The assertion holds separately on disjoint intervals
at a growing number of scales, for instance \(c\) successively
halved from \(W-1\) down to \(t\log W\).

**Proof.** Write \(n=\lfloor 13c/(100s)\rfloor\), \(d=sn\) and
\[
             Y^{(i)}_j=(f(E)^i y)_j \qquad(0\le j\le H-si).
\]
Assume all the outputs in (1) vanish. Then \(f(E)^i K=0\) wherever
defined for \(b\le i\le n\). Commuting the shift through the
factor \(c-j\) gives
\[
       (c-j)Y^{(i)}_j+Y^{(i)}_{j+1}
                   =i\,(E f'(E)Y^{(i-1)})_j .                 \tag{2}
\]
The right hand side uses shifts up to \(s\). To keep distance
from the right boundary, set
\[
       B_i=\max_{0\le j\le H-si}
          4^{-\max(0,j-2d+si)}|Y^{(i)}_j| .
\]
For \(i>b\), at the last site the weighted bound is
\(4^{-(H-2d)}2^{si}\). At an earlier site the weight costs at
most a factor four on the next entry and at most one on the
terms from level \(i-1\). Apply (2) at a maximizer to obtain
\[
       B_i\le \max\left(4^{-(H-2d)}2^{si},
                      \frac{2si}{c-H-4}B_{i-1}\right).
\]
All multipliers on \(B_{i-1}\) are below one. Since
\(B_b\le 2^{sb}\), this yields
\[
       B_n\le \max\left(4^{-(H-2d)}2^d,\quad
          2^{sb}\frac{n!}{b!}
                    \left(\frac{2s}{c-H-4}\right)^{n-b}\right)
                 < \exp(-0.022c).                             \tag{3}
\]
Indeed the first log divided by \(c\) tends to \(-0.15\log 2\).
With \(g(x)=x(\log(2x/0.6)-1)\), the second tends to
\[
       0.0005\log 2+(g(0.13)-g(0.0005))/s<-0.023
\]
even at \(s=10\) by Stirling's formula. Since
\(\log q\le c\log(257)/256+o(c)<0.022c\), every
\(Y^{(n)}_j\) for \(0\le j\le d\) vanishes. The weight there
is one, and their denominators divide \(q\).

Here the exact products prohibit these consecutive zeros.
Write \(f(X)^n=\sum_{i=0}^d h_i X^i\) and
\(R_i(X)=\prod_{l=0}^{i-1}(X+l)\), including \(R_0=1\).
Then \(U(X)=\sum_i h_i R_i(X)\) is a monic integer polynomial
of degree \(d\), and
\[
         0=Y^{(n)}_j\equiv y_0 R_j(a)U(a+j)\pmod1 .
\]
For \(0\le j\le d\), the valuation of \(R_j(a)\) is
\(J(c)-J(c-j)\le d/256+O_p(\log W)\), by counting multiples
of prime powers. Consequently the values \(U(a+j)\) are all
divisible by \(p^{u-\max_{j\le d}v_p(R_j(a))}\).
Their \(d\)-th forward difference is \(d!\), which has valuation
at most \(d/256\). This contradicts
\(u\ge c/256-O_p(\log W)\) and \(2d\le0.26c\).
\(\square\)

## How much information the tests retain

We now specialize to the last depth \(r=R^3-1\) of each block
and \(Q\mid N\). Write \(F=D+r,\ w_i=i!/A!,\ e_i=v_p(w_i)\),
\(u_i=F-e_i=r+J(N-1-i)\). Call a frequency \(l\bmod Q\) fine
if \(v_p(l)<r-(R-1)\). For modified weights \(w'_i\) let
\(y_j=\langle l w'_{m+j}/Q\rangle\) with the same \(K_j\)
as above. Use
\[
 \delta=(\log W)^{-1/8},\qquad
 H_m=\left\lceil(1+\delta)\frac{u_m\log p}{\log W}\right\rceil .
\]
For starts \(A\le m<A+W/2\) this length is asymptotic,
uniformly, to the scale (1) of the prescribed products theorem
at these valuations. Replacing \(r\) by the fine order \(t\)
changes the numerator by only \(O(r)=o(\delta W)\).

**Theorem (High rank and simultaneous escape with a missing target).**
There are absolute \(c_0>0,\lambda>0\) such that, for all
sufficiently large \(R\), one can modify the weights so that

1. \(w'_A=1\), and the valuations are unchanged. Each site
   agrees with the original through at least
   \(\max(F-\lceil2W/\log W\rceil,e_i+\lceil u_i/2\rceil)\)
   digits. Only \(O_p(\log^2 W)\) edges can fail the factorial
   recurrence.
2. On **every** run of \(H_m\) sites at the first-half starts,
   for every fine frequency, the matrix (2) of the
   [prescribed products proof](ERDOS_404_PRESCRIBED_PRODUCTS.md#the-product-of-integer-evaluations)
   has full row rank for every order \(1\le d\le\lambda H_m\).
   The same path satisfies (1) at all these starts.
3. For every such start and fine frequency,
   \(\max_{j<H_m}|y_j|\ge c_0/W\).
4. Yet \(\sum_{A\le i<N}\|w'_i/Q\|=O_p(\log^2 W/W)\).
   In particular the binary sums miss \(\lfloor Q/2\rfloor\).
   Assuming the earlier all-divisible covers through \(R-1\),
   the modified system can also keep the disjoint payment
   positions and support bounds of part 2 of the
   [broken link theorem](ERDOS_404_BROKEN_LINKS.md#the-modified-window)
   for both the original and modified weights.

Parts 1 through 4 concern a surrogate. In particular part 2
asserts the nonvanishing in (1), without the integrality of
the output at a genuine \(Q\)-divisible boundary.

### Choosing the modified starts

Use the [cut placement](ERDOS_404_BROKEN_LINKS.md#placement-of-the-cuts)
with its nominal parameter \(\lceil 2W/\log W\rceil\).
If no earlier covers are assumed, simply take nominal cuts.
Keep the first block and all blocks starting at or beyond
\(A+3W/4\) as in the [original modification](ERDOS_404_BROKEN_LINKS.md#modifying-the-weights).
These contribute \(o(1/W)\) total distance since the truncations
there have \(\gg_p r\) digits of freedom. On the intervening
part the consecutive block lengths are uniformly
\[
     (1+o(1))B,\qquad B=\frac{W\log p}{4\log^2 W}.
\]
Indeed \(u_i\gg_p W\) there and each moved cut shifts by at most
a fixed power of \(\log W\). We call this part the active region.
For large \(W\) it includes all sites needed for the rank and
carry arguments away from the first short block.

Put \(h=\lfloor W/\log W\rfloor\), \(S=p^h\),
\(J_*=\lfloor(\log W)^{1/4}\rfloor\). Number active starts from
one. Each \(J_*\)-th start is marked, with the mark of index
\(kJ_*\) assigned height \(h+1+v_2(k)\). At an ordinary active
start the height is \(h\). Write \(h_n\) for this assigned height,
so \(0\le\max h_n-h=O(\log\log W)\).
At start \(n\), choose \(w'_n\) congruent to \(w_n\) modulo
\(p^{F-h_n}\). At a marked start require also
\[
             (w'_n-w_n)/p^{F-h_n}\equiv1\bmod p.              \tag{4}
\]
Inside a block always follow the exact recurrence.

For a block \([n,n+L)\) put
\(P_n=\prod_{j=1}^{L-1}(N-n-j)\) and
\(a_n=(WP_n)^{-1}\). Fix a small absolute \(\alpha>0\),
specified below. Choose the active starts independently
subject to the conditions above and
\[
                  \alpha a_n \le w'_n/Q\le 2\alpha a_n,        \tag{5}
\]
using integer representatives. Choose uniformly on the
available points. This is feasible because
\[
   \log(1/a_n)=(1+o(1))\,\frac{h\log p}{4},
   \qquad S a_n^2\longrightarrow\infty .
\]
The positive distances in each block grow by the factors
\(N-n-j\gg W\), since \(Q\mid N\). They end between
\(\alpha/W\) and \(2\alpha/W\). Thus the total distance is
\(O_p(\log^2 W/W)\), proving the first assertion of part 4.
All congruences in part 1 follow by multiplication from each
block start, since \(h_n\le\min(\lceil 2W/\log W\rceil,
\lfloor u_n/2\rfloor)\) in the active region.

The [payment verification](ERDOS_404_BROKEN_LINKS.md#checking-the-physical-payments)
only uses a common unit per piece before the terminal interval
and the unchanged precision \(D+R-1\) in the terminal interval.
Indeed the new start has the same valuation, giving that common
unit on each piece. The terminal interval is unchanged from the
earlier construction. This proves the payment assertion. No site
has to serve in two different masks used together.

### Reading a recurrence error by its denominator

Use the following elementary spacing fact. In an interval of
length \(T\gg_p W/\log W\) with its middle half inside the
active region, there is a marked start in the middle half whose
height strictly exceeds all other heights within \(T/40\)
of it. Indeed take a level \(a_*\) with
\(2^{a_*}J_* B\in[T/16,T/8]\).
Such a nonnegative integer exists since \(J_*B=o(T)\).
Marks with \(2^{a_*}\mid k\) have spacings
\((1+o(1))2^{a_*}J_*B\). Pick one nearest the center. The same
distance bounds apply near the first block since the center
is at distance \(\gg T\) from the start of the active region
or farther. The intervals used below have the whole central
neighborhood inside that region.

At a marked start \(n=m+j+1\), the quantity
\[
             K_j\equiv l(w'_n-nw'_{n-1})/Q\pmod1
\]
has exact denominator \(p^{h_n-v_p(l)}\). This follows from
(4) since the preceding block is ordinary. On intact steps
\(K_j\) is integral. At other cuts the denominator divides
the power corresponding to the larger of the two neighboring
heights, less \(v_p(l)\) in the exponent. The edge *leaving*
a marked block needs attention. Its inherited error might
otherwise retain the same denominator. In fact the product
through that block contains at least \(B/(2p)-1\) multiples of
\(p\), more than the entire excess \(h_n-h\). Thus by its
last site every inherited change is divisible by \(p^{F-h}\).
At any ordinary cut between active blocks the denominator
therefore divides \(p^{h-v_p(l)}\).

Take the marked edge \(j_*\) from the spacing fact in the
\(H_m\)-site run. With \(\lambda=1/200\), within \(2\lambda H_m\)
edges it has uniquely largest denominator, say \(p^e\).
After multiplying the \(K_j\) there by \(p^e\) and reducing
modulo \(p\), just this entry survives. Let \(\ell(R_j)=y_j\).
Then \(\ell((X+c)R_j)=K_j\). For \(0\le i,l'\le d\),
\(d\le\lambda H_m\), consider
\[
                p^e\ell((X+c)X^i R_{j_*-l'}).
\]
Since \(X R_j=R_{j+1}-jR_j\), this matrix is triangular
modulo \(p\) with nonzero diagonal. A row dependence of the
phase matrix would annihilate these columns too, by expanding
\((X+c)R_j=R_{j+1}+(c-j)R_j\). All columns used are available
by the central placement of \(j_*\). This proves the rank claim.
Likewise apply the spacing fact with \(T=H=\lfloor 2c/5\rfloor\)
in (1). Evaluate \(f(E)^b K\) starting \(sb\) edges before
the selected edge. Its coefficient there at the selected edge
is one, and all other terms have smaller denominators. This
proves the asserted nonvanishing.

### Testing all characters at once

It remains to show that some choice in (5) gives part 3.
We give details because a small probability for a random
character would leave precisely the exceptional case at issue.

For an ordinary active block let
\[
        D(l)=\min_{(x,y)\ne(0,0),\,y\equiv lx\bmod S}
                     \max(|x|,|y|).
\]
This only uses \(l\bmod S\). The number of residues with
\(D(l)\le U<S\) is \(O(U^3)\). Indeed \(x\ne0\) in the
minimizing pair, each pair has at most \(\gcd(x,S)\le U\)
solutions, and there are \(O(U^2)\) pairs.

Take a fixed \(c_0\le\alpha\), with \(\alpha<1/10\).
If all phases for \(l\) in this block are smaller than \(c_0/W\),
the recurrence proceeds without wrapping, since every multiplier
has magnitude at most \(W\). In particular
\[
                    \|l w'_n/Q\|\le c_0 a_n .
\]
Under (5) the probability of this event on the block is at most
\[
                      C\big(a_n+D(l)^{-1}\big) .              \tag{6}
\]
The constant \(C\ge1\) can be taken absolute independently of
the fixed choices \(c_0\le\alpha\), for large enough \(W\).
To see this write \(w'_n/Q\) as a fixed translate of \(x/S\)
with \(x\) in an interval of length \(L=\alpha S a_n\).
The numerator condition selects points of the displayed lattice
in at most two rectangles with sides at most \(2L\), allowing
translations. A shortest vector of sup norm \(D(l)\) lies
along a line containing \(O(1+L/D(l))\) points of the lattice
in such a rectangle. Distinct parallel lattice lines have
spacing at least \(S/(\sqrt2 D(l))\) by the determinant.
Also \(D(l)^2=O(S)\), by placing the first
\(\lceil\sqrt S\rceil+1\) multiples of \(l\bmod S\) into
\(\lceil\sqrt S\rceil\) intervals. Dividing the resulting
bound by at least \(L/2\) choices gives (6), since
\(L^{-1}\le a_n\) for large \(W\).

Choose an integer \(D_0>8C\), then fix
\(\alpha=1/(100D_0)\), \(c_0=\alpha/(100D_0)\).
Fine \(l\) with \(D(l)\le D_0\) cannot pass two consecutive
ordinary blocks. At their common cut \(n\), let
\[
     \xi=\langle w'_n/Q\rangle
                +(N-n)\langle w'_{n-1}/Q\rangle .
\]
The denominator divides \(S\), and \(\alpha/6\le|\xi|\le3\alpha\)
for large \(W\) by (5) and the last phase of the preceding block.
If both blocks pass, then \(\|l\xi\|\le 2c_0\). For a shortest
pair \(x,y\), we have \(y\ne0\) since
\(p^{h-v_p(l)}>D_0\). But
\[
             \alpha/6\le\|y\xi\|=\|xl\xi\|\le2D_0c_0 ,
\]
which is impossible.

It suffices to check a list of \(O_p(\log^2 W)\) intervals.
For each first-half start \(m\), round it up to an active start
\(n\), moving at most \(O_p(B)\). Use complete blocks there
up to length
\[
                 (1+\delta/2)L_n,\qquad
                  L_n=u_n\log p/\log W ,
\]
rounding the end down. This interval fits in the original run
since \(u_n\le u_m\) and \(B=o(\delta L_n)\). Include only
rounded starts arising this way. Every test for this interval
depends just on \(l\bmod p^{u_n}\) because all its weights
have valuation at least \(e_n\).

Put \(a_*=\min a_i\) over ordinary active block starts.
For \(D(l)\ge1/a_*\), multiply (6) over the complete
ordinary blocks in the interval. The marked fraction
\(O(1/J_*)\) and the rounding loss \(O_p(B/L_n)\) are
\(o(\delta)\). As \(\log(1/a_i)\) on a block of length
\(L\) is \(L\log W+O(L)\), the probability for a fixed \(l\)
is at most
\[
                     \exp(-(1+\delta/3)u_n\log p)
\]
for large \(W\). This covers the union over \(p^{u_n}\)
characters and all listed intervals with probability \(o(1)\).

For \(D_0<D(l)<1/a_*\) first reveal the blocks up to
length \((1+\delta/4)L_n\), rounding down. Write
\(h^*=\max h_i=h+O(\log\log W)\) over active starts.
**Within each residue modulo \(p^{h^*}\) there is at most one
surviving \(l\bmod p^{u_n}\)** on this initial portion.
Indeed for the difference of two survivors all changes to
the weights disappear modulo \(Q\) after multiplication by
the difference. The resulting genuine phases have magnitude
at most \(2c_0/W\), so they follow the uninterrupted real
recurrence. A nonzero initial phase has magnitude at least
\(p^{-u_n}\). The product of the intervening factors exceeds
\(p^{u_n}\), since each is at least \(W/5\), and
\(\delta\log W\to\infty\). This is impossible. A zero initial
phase means equality modulo \(p^{u_n}\).

This argument leaves at most \(O(U^3 p^{h^*-h})\) candidates
with \(U<D(l)\le2U\). Conditional on the initial portion,
there remain \(k\gg_p\delta\log W\) independent ordinary
blocks. Put \(a^*=\max a_i\) over the ordinary
active starts. For \(D(l)\le 1/a^*\) sum over
\(U=2^jD_0\) using (6). The conditional probability of any
such survivor is bounded by
\[
 O\left(p^{h^*-h}\sum_{j\ge0} U^3(2C/U)^k\right)
          =(\log W)^{O(1)}\exp(-\Omega(k)).
\]
For \(1/a^*<D(l)<1/a_*\) the total number left to check
is at most \(O(p^{h^*-h}/a_*^3)=\exp(O(h))\).
Each costs at most \((2C a^*)^k=\exp(-\Omega(hk))\).
Both bounds tend to zero even summed over the rounded starts.
Thus a simultaneous choice exists, completing the proof.
\(\square\)

## The arithmetic still needed

For a genuine path at \(Q\mid N\) the quantities \(K_j\)
are integers on **every** edge. In the example the large rank
and nonvanishing come from a few fractional carries. Enforcing
the bounds on rank and on the maximum phase at all the indicated
windows loses that distinction, even if the estimates are required
simultaneously for all fine frequencies.

The difference proof rules out some structured ways of keeping
the true carries small. It does not bound the number or total
size of unstructured carries. In particular it leaves open the
existence of a genuine fine path of total distance
\(W^{0.63+o(1)}\) under the
[necessary conditions at a missed target](ERDOS_404_RECIPROCAL_DEFICIT.md#moving-from-free-sites-to-all-sites).
At lower valuations one must retain the exact fractional part
\(N y_j\bmod 1\) too. There is no all-depth lift here.

## Local arithmetic checks

Run the [checker](verify_erdos404_carry_differences.py) from the root.

    python3 research/factorial/verify_erdos404_carry_differences.py

It brackets the logarithms in (3) by rational series, checks (2)
and the monic differences in 540 cases, tests 25 triangular
matrices at several orders, and exhausts 78,125 frequencies in
a small example of uniqueness after fixing a prefix. It does
not certify the asymptotic construction or any new binary depth.
