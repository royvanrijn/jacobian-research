# Positive factorial carry corrections

The factorial recurrence gives a direct construction when
multiplicities may grow with the index. The same construction
isolates a small set of possible repeats when shallow binary
covers are available. Here \(J(n)=v_p(n!)\), and every physical
index is positive.

**Theorem (Positive factorial series with near-logarithmic multiplicities).**
For every odd prime \(p\), every \(x\in\mathbb Z_p\), and either
prescribed coefficient \(\epsilon\in\{0,1\}\) at \(1!\), there are
nonnegative integers \(c_n\) with
\[
 c_1=\epsilon,\qquad
 x=\sum_{n\ge1}c_n n!,\qquad
 c_n=O_p\!\left((1+\log(n+2))(1+\log\log(n+3))^2\right).
\]
Every finite precision is attained by a finite sum under the same
coefficient bound. In particular \(x=0,\epsilon=1\) gives infinitely
many selected indices when positive multiplicities are permitted.

At an exact depth-\(g\) boundary \(Y\), \(g\ge2\), write \(T_Y=J(Y-1)\).
For the digit at \(T_Y+j\), \(0\le j<g\), take the least \(d\) with
\(J(d)\ge g-j\). Then \(d\) is a positive multiple of \(p\),
\(d\le p(g-j)<p^g\), and \(a=J(d)-(g-j)\) satisfies
\(0\le a<v_p(d)\). The positive correction
\[
       p^a\bigl(d(Y-d-1)!+(Y-d)!\bigr)=p^aY(Y-d-1)!
\]
has valuation exactly \(T_Y+j\) because
\(J(Y-1)-J(Y-d-1)=J(d)\). Multiplying by a digit in
\(\{0,\ldots,p-1\}\) settles that digit. For a fixed \(d\), the
different scales \(a\) are distinct, so the sum of their
digit-weighted scales is at most \(p^{v_p(d)}-1\le d\).
The total coefficient on either site of the pair is
at most \(d^2\). Pairs for different \(d\)'s are disjoint.

To improve the coefficient bound, at an exact depth-\(r\)
boundary \(N\) with \(r\ge2\) work first with \(V_n=Nn!\).
Put \(T=J(N-1)\) and \(n_0=N-pr-1\). Since \(pr<p^r\),
\(J(n_0)=T-J(pr)\le T-r\).
For the required valuations \(T+j\), \(0\le j<r\), consider
the corresponding levels \(s=T+j-r\) among the \(J(n)\)
for \(n_0\le n\le N-2\). The right endpoint has valuation
\(T\). If a level is attained, take \(V_n\) at the last
index of its plateau. This index is \(-1\bmod p\) and lies
before \(N-1\) because \(s<T\).

Otherwise there is some \(n_0<Y<N\) with
\(J(Y-1)<s<J(Y)\). Its depth is
\(2\le g=v_p(Y)=v_p(N-Y)\le G_r=\lfloor\log_p(pr)\rfloor\).
Apply the first correction at \(Y\) to reach \(s\) and
multiply the identity by \(N\). The resulting virtual
correction \(p^a(dV_{Y-d-1}+V_{Y-d})\) has valuation
\(T+j\). Greedy choice of one digit for each \(j\) realizes
any extension of the previously settled residue modulo \(p^T\).

At a virtual site \(n\), the total from an attained level
is at most \(p-1\). An interior correction that uses this
site at depth \(g\) has endpoint \(Y\in(n,n+pg+1]\), so
there is at most one such \(Y\) at each depth. All the
endpoints lie in \((n,n+pG_r+1]\). For
\(b=\lfloor\log_p(pG_r+1)\rfloor\), at most one endpoint
can have depth greater than \(b\), since distinct multiples
of \(p^{b+1}\) are farther apart. That endpoint contributes
at most \(p^2G_r^2\), and the smaller depths contribute
at most \(p^2\sum_{g\le b}g^2=O_p(1+G_r^2)\).
Thus the total coefficient on \(V_n\) is \(O_p(1+G_r^2)\).

Expand
\[
                 V_n=(N-n-1)n!+(n+1)! .
\]
All terms precede \(N\). The earliest virtual index is at
least \(N-pr-pG_r-1\). For \(r=2\), \(G_r=1\)
and there is no interior correction, so the earliest
index is at least \(N-2p-1\ge2\). For \(r\ge3\),
the lower bound \(p^r-2pr-1\ge2\) suffices.
Each physical site receives from at most two neighbouring
virtual sites, with factors \(O_p(r)\). The contribution
per site at the boundary is \(O_p(r(1+\log(r+1))^2)\),
within \(2pr+1\) sites before \(N\). Moreover the
virtual pairs have indices \(-1,0\bmod p\), and the
expansion uses only the three physical classes \(-1,0,1\bmod p\).

Start with \(\epsilon\,1!\) and process positive multiples of \(p\)
in increasing order. An ordinary boundary \(v_p(N)=1\) uses a
digit multiple of \((N-1)!\). At a larger jump the preceding
batch gives the extension through \(J(N)\). Each batch preserves
every settled digit, because each weight used for a digit has the
valuation required at that stage.

For a fixed physical index \(n\), any contributing higher boundary
satisfies \(N-n\le 2pr+1\) and \(p^r\le N\). For large \(n\)
this implies \(N\le2n\), since \(N/2>2p\log_p N+1\) for
large \(N\). Thus every contributing boundary is within
\(O_p(1+\log(n+2))\) of \(n\). There are \(O_p(1)\) boundaries
at each depth in their individual intervals of length \(2pr+1\).
In the common interval there is at most one boundary whose
depth exceeds the base-\(p\) logarithm of its length. Its contribution is
\(O_p(\log(n+2)(1+\log\log(n+3))^2)\). The total for the
other depths is
\(O_p((1+\log\log(n+3))^2(1+\log\log\log(n+10))^2)\).
This proves the coefficient bound and coordinatewise stability.
Only finitely many coordinates matter at each \(p\)-adic
precision, so the limit series attains \(x\).
For \(x=0,\epsilon=1\) a finite series of nonnegative terms
would be a positive integer and could not vanish.

## What binary covers leave at higher jumps

**Proposition (Sparse repeats and a binary support with a thin complement).**
Suppose uniform local binary covers are available at all depths
\(1\le j\le R\) in widths at most \(p^j\), including at all
\(p^j\)-divisible boundaries. Then the preceding representation of
every \(x\), with the coefficient at \(1!\) pinned, can be chosen
so that the upper density of \(\{n:c_n\ge2\}\) is at most
\[
  3(1-1/p)\sum_{r\ge R+1}(r-R)p^{-r}
        =\frac{3}{p-1}\,p^{-R}.
\]
There are also compact sets \(A_R,E_R\) of sums on a fixed
tail, with \(A_R\) consisting of binary factorial sums,
whose sum gives the whole ideal determined by the starting
precision. Each element of that ideal has a unique decomposition
into one element of each set. Their Hausdorff and box
dimensions in the \(p\)-adic metric are \(1-p^{-R}\) and
\(p^{-R}\), respectively. The set \(E_R\) uses positive
corrections.

Divide the tail into fresh blocks \([B,N)\) of length
\(p^{R+1}\), with \(B\) divisible by \(p^{R+1}\).
Every internal boundary has depth at most \(R\).
An exact depth-\(j\) boundary is at least \(p^j\) from
the left endpoint, so its local window fits. At \(N\)
apply the depth-\(R\) cover, whose window also fits.
The [binary local-cover induction](ERDOS_404_FACTORIAL_SUMS.md#a-local-covering-criterion-at-every-carry-boundary)
within this fresh block supplies one mask per residue in
the interval of precisions \([J(B),J(N-1)+R)\).
For a window starting at \(A\), the prefix precision \(J(A)\)
is already supplied by the preceding multiple of \(p\),
including when that multiple is \(A\) itself.
Choose a single such mask. The positive correction
batch above then settles the remaining \(b=r-R\) digits,
where \(r=v_p(N)\ge R+1\). The sought levels start at
\(T-b\), so use \(n_0=N-pb-1\) and \(G_b=\lfloor\log_p(pb)\rfloor\)
in the construction. Expanding one attained level uses
two physical sites. Expanding one interior pair uses
three, because two consecutive virtual terms share a
physical site. The batch therefore uses at most \(3b\)
sites, all within \(2pb+1\) positions of \(N\). It may
reuse older sites and uses no sites at or after \(N\).
Start after a finite initial segment, whose representation
is provided by the theorem. Every later repeated site
occurs in one of the correction batches. For \(n\le X\)
their endpoints are \(\le X+O_p(\log X)\).
Counting exact depth \(r\) by the difference of the
multiples of \(p^r\) and \(p^{r+1}\) gives the density
bound, with total error \(O_p((\log X)^2)\) in the count.

For the compact sets, take a fixed first complete block
at \(B_0>0\). Predetermine one binary witness for each
label in the binary interval of each block, and one
correction for each label in \([J(N-1)+R,J(N))\), by
starting the greedy correction there. Form \(A_R\) by
choosing only binary witnesses and \(E_R\) by choosing
only corrections. The valuation intervals partition
the digits starting at \(J(B_0)\), and a witness is
divisible by the modulus at the start of its interval.
The first differing choice determines the valuation
of a difference, and the same remains true if precision
cuts through a single interval and only its projected
label is compared. Thus every target in
\(p^{J(B_0)}\mathbb Z_p\) uniquely selects a sequence
of block labels by greedy subtraction. This proves the
decomposition and its uniqueness. Compactness follows
by uniform convergence of the series on the product
of the finite menus.

The number of correction digits by index \(n\),
up to \(O_p(\log n)\) at the ends, is
\[
 \sum_{j\ge R+1}\left\lfloor n/p^j\right\rfloor
       =\frac{n\,p^{-R}}{p-1}+O_p(\log n).
\]
Indeed a boundary of depth \(r\) contributes one digit
for every \(R<j\le r\). Since \(J(n)=n/(p-1)+O_p(\log n)\),
a fraction \(p^{-R}\) of the valuation digits belongs to
the positive menus. At precision \(m\), each set has
exactly \(p\) to the power of its number of available
digits below \(m\) occupied residue classes. The independent
uniform choices give equal mass to all occupied residue
classes even when the precision splits a block. Counting
balls gives the box dimension, and the mass bound on a
ball gives the same lower bound for Hausdorff dimension.

**Corollary (A large compact binary support at 257).**
At \(p=257\) the [uniform depth-fifteen cover](ERDOS_404_DEPTH15_UNIFORM.md)
together with the shallower covers gives \(R=15\).
The repeated-site density bound is at most \(3\cdot257^{-15}/256\).
Adding a fixed \(1!\) to \(A_{15}\) shows that the
compact set of binary factorial sums with \(1!\) retained
contains a compact subset of dimension \(1-257^{-15}\).
Membership of zero in this anchored binary set remains open.

**Proposition (A linear multiplicity cost for exact-zero specializations).**
At an exact depth-\(r\) boundary \(N\), take a signed
integer combination of factorials before \(N\) with
coefficients of magnitude at most \(B\). Assume its
normalized polynomial specializes to zero at \(N=0\),
where the normalization is by the factorial at the
start of a window containing its sites. If the combination
supplies the first missing valuation \(J(N-1)\), then
\(J(B)\ge r\) when \(B<p^r\), and in all cases
\(B\ge(p-1)r\).

In reverse offsets \(d\), the normalized constants are
proportional to \((-1)^d/d!\). If the last nonzero
offset is \(d_*\ge1\), multiply the relation by \(d_*!\).
Every earlier term is divisible by \(d_*\), so
\(d_*\) divides its coefficient and \(d_*\le B\).
The remaining signed sum can be normalized by
\((N-1-d_*)!\). Its polynomial still has zero constant,
as removing the common factorial product removed a
factor with nonzero constant. The remaining polynomial
has a factor \(N\). Thus the valuation is at least
\[
       J(N-1-d_*)+r=J(N-1)-J(d_*)+r
\]
when \(d_*\le B<p^r\).
This gives \(J(B)\ge r\), and \(J(B)\le B/(p-1)\).
For \(B\ge p^r\) the coefficient lower bound is automatic.
The bound concerns the exact-zero specialization class
and explains why the positive recurrence construction
uses coefficients growing with the carry depth.

## Independent binary templates with reserved correction classes

**Proposition (Three disjoint depth-five templates and a depth-seven upgrade at 257).**
In the \(p\)-site layer immediately before \(N\), \(p=257\),
remove offsets \(0,1,256\) and the nine ordinary anchors
\(4,9,43,115,143,165,199,211,234\).
Assign the remaining offsets in increasing order to
three pools by rank modulo three, starting at rank zero.
Each pool alone covers depth five at every \(p^5\)-divisible
boundary. Alternatively pools zero and two give one
depth-seven cover at every \(p^7\)-divisible boundary,
with pool one still available as an independent
depth-five cover.

At depth \(j\) the normalized weights modulo \(p^j\)
are the products \(\prod_{i=1}^{k}(i-p)\) for
\(0\le k<p\), since \(p^j\mid N\). For each pool
the first 37 sites jointly attain all \(p^4\)
residues. On the other 45, 45, and 44 sites
respectively, an exact meet-in-the-middle join
gives \(8{,}180,\ 8{,}148,\ 3{,}954\) matches
with sum divisible by \(p^4\). In each pool their
upper shifts cover all \(p\) possibilities.
The independent bases and palettes give the three
claimed depth-five covers.

Use the entire 81-site pool two for the upgrade.
Split it into consecutive lists of 20, 20, 20,
and 21 sites. At precision \(p^7\) keep the first
half sums in low \(p^3\)-classes \(0,\ldots,15\)
and the second half sums in the opposite classes.
The two lists have \(1{,}035{,}748\) and
\(2{,}072{,}885\) masks. Joining at zero modulo
\(p^5\) gives \(2{,}031{,}761\) matches and all
\(66{,}049\) upper values. Combine this palette
with the depth-five pool zero base. This leaves pool
one unused.

The [exact replay](verify_erdos404_reserved_scalar_templates.cpp)
uses packed cyclic bitsets for the bases and sorted
joins for the guarded palettes. It enumerates masks
on disjoint physical sites at every join. The two
bitsets together use about 1.02 GiB of RAM.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_reserved_scalar_templates.cpp \
  -o /tmp/erdos404-reserved-templates
/tmp/erdos404-reserved-templates
~~~

**Corollary (A shared disjoint positive complement for three binary supports).**
There are three compact binary tail sum supports at \(257\),
each of Hausdorff and box dimension \(1-257^{-5}\), using
mutually disjoint factorial sites. Each uniquely decomposes
the same starting ideal when added to a common compact
positive correction set of dimension \(257^{-5}\). This
correction set uses sites disjoint from all three supports.

Repeat one pool's template in every \(p\)-term layer.
At each endpoint of exact depth \(r\), reduce the template
to cover the first \(\min(r,5)\) digits. Those residues
remain valid because the endpoint is divisible by that
power of \(p\). Use one witness per low label. The higher
digit intervals \(r-5\) use the positive construction
independently of the chosen pool. Its physical support
lies in the three excluded classes \(0,1,-1\bmod p\).
The independent digit counting and unique decomposition
from the macroblock construction apply to these layers
without changing the dimension computation. In the
upgraded layout the two disjoint binary supports have
dimensions \(1-257^{-7}\) and \(1-257^{-5}\), and both
avoid every positive correction site.
