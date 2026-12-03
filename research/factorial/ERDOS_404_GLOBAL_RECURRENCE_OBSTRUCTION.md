# Sparse recurrence errors can obstruct every factorial start

For the genuine factorials, a successful local cover at almost
every boundary of each fixed depth does not by itself give an
anchored cancelling sequence. The following construction shows
why a proof that uses such density information needs the exact
recurrence in the exceptional windows. It extends the
[local surrogate obstruction](ERDOS_404_BOUNDARY_AVERAGING.md#an-obstruction-to-extending-the-boundary-average-pointwise)
to one fixed sequence at all precisions.

**Theorem (A global factorial surrogate with sparse recurrence errors).**
Fix a prime \(p\) and a finite initial segment. There is a
positive integer sequence \(w_n=\lambda_n n!\), \(n\ge1\),
agreeing with that segment, with the following properties.

* The multipliers satisfy
  \(\lambda_n\equiv1\bmod p^{1+\lfloor\log_p n\rfloor}\).
* The exact recurrence \(w_{n+1}=(n+1)w_n\) fails at most
  \(O_p((1+\log_p X)^2)\) times for \(n\le X\).
* Every nonempty binary subsum is nonzero in \(\mathbb Z_p\).
  In particular, for each fixed smallest index, all finite
  subsums from that index have bounded valuation.

For a fixed local width and relative precision, the surrogate
has exactly the genuine normalized subset residues at every
sufficiently late boundary. Indeed the relative normalization
by the first weight replaces \(\lambda_n\) by a ratio of two
multipliers, which tends to one to growing precision. At depth
\(r\), the first \(r\) unit digits also agree throughout any
width \(O_p(r)\) when \(r\) is sufficiently large, since
\(N\ge p^r\) and all the sites are at least \(p^{r-1}\).
These assertions allow valuation offsets to remain in the
normalized weights.

## Representatives at a blocking boundary

Assign weights in successive finite intervals ending at
\(N-1\) for \(N=p^r\). Choose \(r\) sufficiently large at
each step, with at least twice the previous exponent.
Write \(T=v_p((N-1)!)\) and \(M=p^{T+r}\).
All already assigned weights, called old, are fixed
before choosing this endpoint.

Put \(n_0=N-2p\), so \(v_p(n_0!)=T-1\), and define
\[
 R(X)=\prod_{k=1}^{p}(X-2p+k),\qquad
 C=R(0)/p,\qquad B=R'(0),\qquad G=R(N)/p.
\]
At zero the only nonunit factor is \(-p\), so \(C\)
and \(B\) are units and \(B/C\equiv-1\bmod p\).
Taylor expansion gives \(G\equiv C+p^{r-1}B\bmod p^r\).
Choose a positive unit \(\alpha\le p^r\) such that
\(\alpha (n_0!/p^{T-1})G\equiv C\bmod p^r\).

For the last layer, take signed representatives
\[
 z_{N-p+j}=p^T C\prod_{k=1}^j(-p+k),\qquad 0\le j<p.
\]
They agree with \(\alpha (N-p+j)!\bmod M\).
Their combined absolute height is \(Kp^T\) for a
constant \(K\) depending only on \(p\).

For \(n_0+j\) in the penultimate layer, put
\(A_j=\prod_{k=1}^j(-2p+k)\) and let \(t_j\) be the least
positive residue of \(j!\bmod p\). Since \(B/C\equiv-1\bmod p\)
and \(A_j\equiv j!\bmod p\), we have
\[
 \alpha(n_0+j)!/p^{T-1}
 \equiv (1-p^{r-1}B/C)A_j
 \equiv A_j+t_j p^{r-1}\pmod{p^r}.
\]
Thus we can use \(z_{n_0+j}=p^{T-1}(A_j+t_jp^{r-1})\).
For large \(r\) each exceeds \(Kp^T\). The sum of this
layer's representatives is at most \(\rho M+O_p(p^T)\),
where
\[
 \rho=\frac{p(p-1)-2(p-2)}{p^2}.
\]
Indeed \(t_0=t_1=1\), and every other \(t_j\le p-1\).
In particular \(\rho+1/(p-1)<1\) for every odd \(p\).

## Earlier sites and sparse exact recurrence errors

Write \(e=v_p(n!)\) at a new site before \(n_0\).
For an individually assigned site with \(e\le T-r-3\),
take the least positive representative of \(\alpha n!\)
modulo \(p^{e+r}\). The sum of all such representatives
is smaller than \(p^{T-1}/(p-1)\) since there are at most \(p\)
sites at each valuation. For \(T-r-3<e\le T-2\), add
a nonnegative multiple of \(p^{e+r}\) to the least positive
representative until it first exceeds \(Kp^T\).
The resulting height is at most \(Kp^T+p^{e+r}\) per site.
There are \(O_p(r)\) such sites and their combined height
is at most \(M/(p-1)+O_p(rp^T)\).

At \(p=2\) the penultimate layer has \(\rho=1/2\).
The valuations \(T-2\) and \(T-5\) are absent.
Indeed the jumps at \(N-4\) and \(N-8\) end at
\(T-1\) and \(T-4\) and have sizes two and three
respectively once \(r\ge4\). Removing just these
two levels improves the medium height bound to
\((7/16)M+O(rp^T)\). Thus the combined coefficient
of \(M\) is at most \(15/16\) in the dyadic case.

To retain the exact recurrence on most edges, use blocks
at the beginning of each new interval. When the current
first unassigned site \(n\) has \(D=N-n\ge8pr\), take
\(L=\lfloor D/(2pr)\rfloor\) consecutive sites.
If \(y\) is the least positive representative of
\(\alpha n!\bmod p^{e+r}\), use the representatives
\[
       y\prod_{k=1}^j(n+k),\qquad 0\le j<L .
\]
They can be realized by a common multiplier on the whole
block. The scaled representative at the first site pins
it modulo \(p^{T+r-e}\) and forces it to be one modulo
\(p^r\). Multiplication by the exact cofactors gives all
the other congruences in the block. Each representative
is below \(p^{e+rL}\). Counting multiples of \(p\) from
\(n+1\) to \(N-1\) gives \(e\le T-D/p+1\), so this
height is at most \(p^{T-2r}\) for large \(r\). The
total grouped height is smaller than \(p^{T-r}\).
The grouped sites all have valuations at most \(T-r-3\)
by the same multiple count at their final site.
Once \(D<8pr\), use the individual assignments above.

Within each dyadic range of \(D\), the block lengths
are at least \(D/(4pr)\). There are \(O_p(r)\) block
ends per dyadic range, \(O_p(r)\) such ranges, and
\(O_p(r)\) individual sites at the end. Thus at most
\(O_p(r^2)\) edges break in the new interval. If a
prefix ends at \(X\le\sqrt N\) within this interval,
it meets at most one block end for all large \(r\),
since the initial block lengths are \(\gg_p N/r\)
through that range. If \(X>\sqrt N\), the full count
\(O_p(r^2)\) is \(O_p((\log_p X)^2)\).
The earlier exponents decrease geometrically backwards
from the most recent earlier endpoint, so their squared
sum is \(O_p((1+\log_p X)^2)\) in either case.

## Excluding all anchored zeros

For an individual new site, solve
\(\alpha\lambda_n n!\equiv z_n\bmod M\) after dividing
by \(p^{v_p(n!)}\). Its remaining coefficient is a
unit, and agreement with the genuine representative
through \(r\) unit digits gives
\(\lambda_n\equiv1\bmod p^r\). Take a positive integer
solution, also for the common multipliers of the groups.
For old sites use the literal scaled values \(\alpha w_n\).
Their total is below \(p^T/8\) once \(r\) is large enough.

The sum of absolute scaled representatives is smaller
than \(M\), since the combined coefficient of \(M\)
for the penultimate and medium sites is strictly less
than one and the other terms are \(O_p((1+r)p^T)\). If a mask includes a
nonterminal representative greater than \(Kp^T\),
its sum is positive, as the total terminal negative
height is at most \(Kp^T\). Otherwise, if it includes
any nonterminal site its nonterminal part lies in
\((0,p^T)\). The terminal part is a multiple of \(p^T\),
so the sum is nonzero in this case as well. This excludes
a zero residue modulo \(M\) for every mask using an
index before \(N-p\). All sites from \(N\) onwards
have valuations at least \(T+r\), even after assigning
their multipliers. Each fixed smallest index is before
the terminal layer of some later epoch. That epoch bounds
the valuation of every subsum with that smallest index.
Finally \(n<N=p^r\) whenever a new multiplier is chosen,
so the claimed precision \(1+\lfloor\log_p n\rfloor\)
holds globally.
## Simultaneous obstruction at every prime

**Corollary (One global surrogate obstructs every prime).**
The same prescribed initial segment extends to one
integer sequence with no nonempty binary subsum equal
to zero at any prime. For each fixed prime \(q\), every
\(\lambda_n\) with \(n\ge q\) is one modulo
\(q^{1+\lfloor\log_q n\rfloor}\).
The exact recurrence has at most \(O((1+\log X)^3)\)
exceptions up to \(X\).

Schedule a sequence of active primes in which each prime
appears infinitely often. In an interval with active prime
\(p\) and endpoint \(N=p^r\), retain every active-prime
congruence from the proof. For each other prime \(q<N\),
impose \(\lambda_n\equiv1\bmod q^{\lceil\log_q N\rceil}\)
on every multiplier, including the common one for a block.
The moduli for different primes are coprime. The Chinese
remainder theorem therefore gives positive multipliers
satisfying all these finitely many requirements. Their
possibly large values are fixed before the next endpoint
is chosen. Future terms have \(q\)-adic valuation at least
\(v_q(n!)\), so an obstruction at an active \(q\)-interval
still applies to every later tail.

Choose the endpoints with \(\log N\ge p\) and with
\(\log N\) at least twice the previous logarithm.
The dyadic block count per interval is
\(O(pr\log N)=O((\log N)^3)\) with an absolute constant.
For a prefix \(X\le\sqrt N\) into the current interval,
the initial block lengths are at least \(N/(8pr)\)
for large \(N\), so there are \(O(1)\) new exceptions.
For \(X>\sqrt N\), use the full interval count.
The previous log cubes have geometrically bounded sum.
At every active prime the argument excludes all fixed
earliest indices along its infinitely many intervals.
