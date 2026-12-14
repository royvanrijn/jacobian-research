# Short intervals at inert multiples of sums of two squares

Write \(b(n)\) for the indicator of positive sums of two integral squares,
extended by zero at nonpositive integers. Put \(L=\log X\),
\(\rho=K/\sqrt L\) and \(s=1/\rho\), with \(K\) the Landau–Ramanujan
constant. A prime is split if it is \(1\bmod4\) and inert if it is
\(3\bmod4\). All expectations below are over the integers \(1\le t\le X\)
unless a different sample is specified.

The [two-prime comparison](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md)
uses a pointwise binary asymptotic under the weighted-dilation input G.
Here a short-interval argument gives an unconditional comparison with
the **actual** window law. It works even when the allowed prime products
have arbitrarily slowly diverging reciprocal mass. A correction linear
in the neighbour count then removes the unknown second factorial moment
from the third-moment test. One can use a single varying prime on each
side.

## The short-interval theorem

Use disjoint prime bands
\[
 P=(\exp(L^a),\exp(L^{b_0})],\quad
 Q=(\exp(L^c),\exp(L^e)],\qquad 0<a<b_0<c<e<1/8 .
\]
Choose an arbitrary subset \(\mathcal D=\mathcal D_X\) of **one** of
the following three families, with all displayed primes inert,
\[
 \{pq:p\in P,\ q\in Q\},\qquad \{p:p\in P\},\qquad \{3p:p\in P\}.
\]
Define
\[
 A=\sum_{d\in\mathcal D}1/d,\qquad \delta=\rho A,\qquad
 C(n)=\sum_{\substack{d\in\mathcal D\\ d\mid n}}b(n/d)
 \quad(n>0),
\]
and put \(C(n)=0\) otherwise. This is an indicator. The odd inert
valuations of a counted integer occur precisely at the primes of its
unique label \(d\). In particular \(Cb=0\) and
\(C(rn)=C(n)\) for every split prime \(r\).

**Theorem (concentration at inert multiples).**

For integer \(1\le h\le C_0 s\) with \(M=h\delta\to\infty\),
and every fixed \(1\le r<\infty\),
\[
 \mathbb E\left|\frac{1}{M}\sum_{j=1}^h C(t+j)-1\right|^r=o(1).
 \tag{1}
\]
There is no regularity assumption on the subset. For instance, for
all inert products in the two bands, \(A\asymp(\log L)^2\) by Mertens
in progressions. One can take \(h=\lfloor s/\log L\rfloor\), when
the unmultiplied set itself has vanishing expected count.

[Matomäki and Radziwiłł, Theorem 1.9](sources/matomaki-radziwill-2007.04290v1.pdf)
gives concentration for suitable multiplicative functions on lengths
large compared with their parameter \(\mathcal H\). For \(b\) that
parameter has order \(s\). The indicator \(C\) here is generally
nonmultiplicative. We adapt their factorization and successive
large-value tests (§§6, 8 and 9), using the extra density \(A\) in
the diagonal estimate. Only split primes are extracted. In the last
range a smooth prime sum in a fixed progression suffices. We give
the proof since neither a theorem for unrestricted multiplicative
weights nor separate estimates for each label imply (1).

## Sieve estimates with arbitrary label restrictions

For fixed \(0<c_1<c_2\), uniformly for \(c_1X\le v\le c_2X\) and
\(1\le u\le\exp(3L^{9/10})\) supported on split primes, we have
\[
 \sum_{\substack{n\le v\\u\mid n}} C(n)
  =\frac{\delta v}{u}\{1+O(L^{-1/10})\}.                         \tag{2}
\]
For \(u=1\) the error is \(O(L^{-1/4})\). Indeed, sum the
[Bernays remainder at discriminant \(-4\)](HEIMRATH_POISSON_QUADRATIC_FORMS.md#bernays-counting-and-the-classgenus-comparison)
at \(v/(ud)\), using split invariance and \(\log d\le 2L^e\).
We have \(A\ll(\log L)^2\) and eventually \(A\gg1\).

Write \(T=\log L\). We need an upper bound on a slightly wider size
range. For \(X\exp(-T^{20})\le N\le X\exp(T^{20})\), distinct shifts
\(0=h_1,h_2,\ldots,h_k\) of absolute value at most \(\exp(T^{20})\)
and a split-prime product \(u\le \exp(T^{20})\), including \(u=1\),
\[
 \sum_{\substack{1\le n\le N\\u\mid n}}\prod_{i=1}^k C(n+h_i)
 \ll_k \frac Nu\,\delta^k
     J_k\left(\prod_{i<j}|h_i-h_j|\right),\qquad
 J_k(m)=\prod_{\ell\mid m,\ \ell\ {\rm prime}}(1+2k/\ell).
 \tag{3}
\]
The same estimate holds with \(u\mid n+h_i\) at any one site.
Choose a label at each site. A large label prime cannot occur at two
sites since it exceeds all differences. Drop the divisibilities by
the fixed prime 3 in the third family, costing at most \(3^k\) in
the main bound. The remaining label conditions and the split condition
pick out one progression by CRT. Away from the labels and 3, each
inert prime \(\ell>2k\) missing the differences excludes
\(k(\ell-1)\) classes modulo \(\ell^2\) by valuation one. The slope
of the progression is a unit at every such prime. The
[fixed-order upper sieve](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)
therefore gives the progression length times \(O_k(L^{-k/2}J_k)\)
plus \(O_k(X^{1/10})\). Omitting the bounded number of label primes
costs a bounded factor. There are \(X^{o(1)}\) label lists, and the
sum of the main terms gives (3). The remainders are absorbed even
at the smallest allowed \(N/u\).

By the divisor-product mean in the same proof,
\(\sum_{1\le j\le H}J_2(j)\ll H\), and the distinct \(k\)-tuple
average of \(J_k\) on a box of side \(h\) is bounded. Consequently
\[
 \mathbb E\left(\sum_{j=1}^h C(t+j)\right)^k\ll_k
                  \sum_{i=1}^k M^i .                            \tag{4}
\]
Translate the first site to zero and group equal sites before
using (3). Thus convergence in probability suffices in (1).

## Extracting split primes

In the rest of the proof \(M\to\infty\). Put
\[
 l_1=\sqrt{\log M},\qquad l_{j+1}=l_j^4,
 \quad J=\min\{j:l_j\ge T^2\}.
\]
The ordinary pools \(\mathcal P_j\), \(1\le j\le J\), consist of
the split primes with \(l_j<\log p\le l_j^2\).
They are disjoint, \(l_J^2\le T^{16}\) for large \(X\), and the
first pool ends at \(M\). Add a last pool \(\mathcal P_*\) of split
primes with \(L^{4/5}<\log p<L^{9/10}\).
For ordinary pools let \(w_j(p)=1\) inside the pool and zero outside.
On the last pool use the restriction to split primes of a smooth cutoff \(0\le w_*\le1\) equal to one
except within one unit of the two log endpoints, with all fixed
derivatives in \(\log p\) bounded independently of \(X\).

Let \(\omega_j(n)\) count the distinct prime divisors of \(n\) in
pool \(j\), including the analogous convention for \(*\). Use
\[
 W_j(n)=\sum_{\substack{p\mid n\\p\in\mathcal P_j}}
              \frac{w_j(p)}{1+\omega_j(n/p)},\qquad
 B(n)=C(n)\prod_{j=1,\ldots,J,*}W_j(n).
\]
Each \(W_j\le1\), including at squares. It is one if the pool is
hit, none of its primes occurs twice and no prime in a transition
strip divides \(n\). For \(n/X\) in any fixed compact subinterval of positive length in \((0,\infty)\),
\[
                     \sum_n(C(n)-B(n))=o(X\delta).               \tag{5}
\]
Indeed, under the uniform law on \(C=1\) in that range, write
\(D_j=\sum_{\mathcal P_j}1/p\). By (2) the mean square of
\(\omega_j-D_j\) is \(O(D_j+L^{-1/10}(D_j+D_j^2))\).
Here \(D_j\asymp\log l_j\) and \(D_*\asymp T\) by Mertens.
Thus the sum of the missing-pool probabilities is
\(O(1/\log l_1+1/T+(J+1)L^{-1/10})=o(1)\).
The sum of the repeated-prime probabilities is bounded by
\(O(\sum_{n>\exp(l_1)}1/n^2)\), and the last transition strips have
reciprocal mass \(O(L^{-4/5})\) by the prime number theorem.

Fix a smooth compactly supported weight \(\Phi\) on \((0,\infty)\).
The polynomial to estimate is
\[
 F(t)=\sum_n \frac{B(n)}{n^{1+it}}\Phi(n/X).
\]
For every fixed \(D>0\) we claim
\[
 \int_{L^{1/20}\le |t|\le DX/h}|F(t)|^2\,dt=o(\delta^2).          \tag{6}
\]
Constants may depend on the weight and \(D\).
For a chosen pool \(j\) expand just its own \(W_j\). Write \(n=pm\).
Split invariance and disjointness give the exact cofactor
\[
 b_j(m)=\frac{C(m)}{1+\omega_j(m)}\prod_{i\ne j}W_i(m)
             \ \le C(m).
\]
Partition primes smoothly into dyads \(S\le p\le4S\), \(S\) running
over powers of two, with a fixed smooth partition weight \(\psi(p/S)\).
Write
\[
 P_{j,S}(t)=\sum_p\frac{w_j(p)\psi(p/S)}{p^{1+it}},\qquad
 B_{j,S}(t)=\sum_{m\asymp X/S}\frac{b_j(m)}{m^{1+it}} .
\]
The cofactor interval is chosen wide enough to contain the support of
\(\Phi(pm/X)\) for the entire dyad. Fourier inversion of
\(\Phi(e^v)\) represents \(F\) as the sum over \(S\) of integrals of
\(P_{j,S}(t+\nu) B_{j,S}(t+\nu)\) against a fixed rapidly decreasing
weight times a phase of modulus one. In particular the *same* \(F\)
has such a representation at every pool.

## Mean squares and successive prime tests

Here and below norms without qualification are over \(|t|\le DX/h\)
or the indicated subset. The estimates for polynomials in (7) and (8) hold
for arbitrary translations of the component frequencies, since the
argument there uses absolute values of coefficients.

By [Matomäki and Radziwiłł, Lemma 3.1](sources/matomaki-radziwill-2007.04290v1.pdf),
the integral of \(|\sum a_n n^{-it}|^2\) up to height \(Z\ge1\)
in both directions is at most a constant times \(Z\) times
\[
 \sum_n |a_n|^2+
 \sum_n\sum_{0<|k|\le n/Z}|a_na_{n+k}|.
\]
For \(N\asymp X/S\) with \(S\) from an ordinary pool, and coefficients
bounded by \(C(n)/n\) on \(n\asymp N\), (3) and the bounded mean of
\(J_2\) thus give
\[
 \|B_{j,S}\|_2^2\ll \delta^2+(X/h)\delta/N
                  \ll\delta^2(1+S/M).                          \tag{7}
\]
The same argument for \(F\) gives
\(\int_{-Z}^Z|F|^2\ll\delta^2+Z\delta/X\) for every \(Z\ge X/h\).

We also need the following estimate when \(R,S\) are dyads of two
successive ordinary pools \(j-1,j\). Put \(l=l_{j-1}\),
\(\ell=\lceil\log S/\log R\rceil\). For any real \(u,v\),
\[
 \|P_{j-1,R}(t+u)^\ell B_{j,S}(t+v)\|_2
       \ll \delta S^{O(\log l/l)} .                              \tag{8}
\]
Indeed the product has coefficients bounded by
\(C(n)\omega_R(n)^\ell/n\), with \(\omega_R\) counting distinct
split primes in the earlier dyad. This counts ordered choices,
allowing repeats, since multiplication by their product preserves
\(C\). Here we use partition weights in \([0,1]\).
The support lies between a constant times \(X\) and a constant
times \(X4^\ell R\), since \(S\le R^\ell<RS\).
Divide into dyads \(n\asymp N\). In the diagonal and near-pair sums
bound the product of the two divisor weights by the sum of their
\(2\ell\)-th powers. Expand a power by partitioning its positions
according to equal primes. There are at most \((2\ell)^{2\ell}\)
partitions. For each, the product of the distinct primes divides
one site, and the sum of the reciprocal products is at most
\((1+\sum_{R\le p\le4R}1/p)^{2\ell}\). Thus (3) and the preceding
mean-value lemma bound the squared norm on each dyad by
\[
 \exp(O(\ell\log(2\ell)))\big(\delta^2+X\delta/(hN)\big).
\]
All additional divisors, length ratios and possible shifts
\(O(Nh/X)\) are below \(\exp(T^{20})\), since
\(\log S\le T^{16}\) and \(\log R\ll l^2\).
Now \(N\gg X\), \(\log R\gg l\), \(\log S\gg l^4\) and
\(\log\ell\ll\log l\). The displayed exponential and the number
of dyads are \(S^{O(\log l/l)}\). This proves (8).

Let \(\alpha_j=(1-2^{-j})/100\). At frequency \(t\), call an
ordinary pool good if for every dyad in it
\[
           |P_{j,S}(t+\nu)|\le S^{-\alpha_j}
                   \quad\text{for all }|\nu|\le S .
\]
Use the representation from the first good pool. The tail
\(|\nu|>S\) in each integral has norm \(O_B(\delta S^{-B})\)
for arbitrary fixed \(B>0\) by (7), the trivial prime bound and
rapid decrease. In pool 1, (7) and \(S\le M\) give a norm
\(O(\delta S^{-\alpha_1})\) on the good set for the rest of the
integral, summable to \(o(\delta)\) over its dyads.

For a first good pool \(j\ge2\) there is a dyad \(R\) in pool
\(j-1\) and a shift \(u\) on a fixed grid of \(O(R^3)\) points
in \([-R,R]\) with
\(|P_{j-1,R}(t+u)|\ge R^{-\alpha_{j-1}}/2\).
A mesh \(R^{-2}\) suffices by the derivative bound \(O(\log R)\).
On this set insert \(2^\ell R^{\alpha_{j-1}\ell}|P_{j-1,R}|^\ell\)
at the chosen translate as a majorant of one. By Minkowski and
(8) the norm for a current dyad \(S\), summed over the preceding
dyads and grids, is
\[
 \ll\delta S^{-\alpha_j+\alpha_{j-1}+O(\log l/l)} .
\]
Here \(R^\ell<RS\) and the total grid cost is \(\exp(O(l^2))\).
The loss in the exponent is \(o(2^{-j})\) uniformly because
\(l=l_1^{4^{j-2}}\). The \(O(l_j^2)\) current dyads consequently
cost \(O(\delta\, l_j^2\exp(-c\,2^{-j}l_j))\) for an absolute
\(c>0\). Their sum over \(j\ge2\) is \(o(\delta)\), since
\(2^{-j}l_j\ge\sqrt{l_j}\) for large \(l_1\) and \(l_{j+1}=l_j^4\).
The same summation disposes of the tails.

## The exceptional frequencies

It remains to consider the set \(\mathcal E\) in (6) on which even
the last ordinary pool \(J\) fails. Its measure is at most
\(X^{1/40}\) for large \(X\). To see this, fix a dyad \(R\) in
that pool and put \(k=\lceil\log(4DX/h)/\log(4R)\rceil\).
The \(k\)-th power of its prime sum has squared coefficient sum
at most \(k!(C_1/R)^k\) by unique factorization. The ordinary
mean value theorem [(29) in Matomäki and Radziwiłł](sources/matomaki-radziwill-2007.04290v1.pdf)
at length \((4R)^k\ge4DX/h\), and the previous shift grid, give
the measure bound
\[
 O(R^3)\, (2R^{\alpha_J})^{2k} k! O(1)^k
                    \le X^{2/100+o(1)} .
\]
Indeed \(\log R\gg T^2\), so \(k\log(2k)=o(L)\).
There are at most \(O(T^{16})\) dyads.

Use the representation at \(*\). For \(L^{1/20}/2\le |t'|\le 2DX/h\),
every last-pool dyad satisfies
\[
                      |P_{*,S}(t')|\ll_B L^{-B}                  \tag{9}
\]
for each fixed \(B>0\). We detail the low end of the height range.
As in the [second-pool argument, §3](QUADRATIC_PAIR_SECOND_PRIME_POOL.md#3-full-height-energy-for-the-restricted-endpoints),
use the two characters modulo 4 and insert \(\Lambda(n)\) with
smooth weight \(w_*(n)\psi(n/S)/\log n\), writing \(w_*\) here for the
underlying smooth cutoff. Prime powers other
than primes cost \(O(S^{-1/2}\log^2 S)\) after normalization.
The Mellin transform of the rescaled weight at \(v=n/S\) decreases
faster than any inverse power of the imaginary part on fixed strips,
uniformly in \(S\). On the initial line with real part \(1/L\)
for the Mellin variable \(z\), the logarithmic derivative is taken
at \(1+it'+z\) and is \(O(L^2)\) by absolute convergence.
Truncate at \(|\Im z|\le |t'|/2\), and shift to
\(\Re z=-c_2 L^{-7/10}\) with a small absolute \(c_2>0\).
[Khale, Theorem 1.1 (1.2)](sources/khale-dirichlet-zero-free-2210.06457v1.pdf)
gives a zero-free margin of at least a constant times \(L^{-7/10}\)
throughout, as the heights are between 10 and \(O(X)\).
There is no principal pole in the rectangle. For example, on disks
of radius \(5c_2L^{-7/10}\) centered at real part
\(1+2c_2L^{-7/10}\) and the corresponding height, \(\log|L(s,\chi)|\)
is \(O(L)\) from above by polynomial growth, and the logarithm at
the center is \(O(\log L)\) by the Euler product. Taking \(c_2\)
small, Borel–Carathéodory and Cauchy's estimate give a fixed power
of \(L\) for the logarithmic derivative on the required segments.
The new line gains \(\exp(-c_3 L^{1/10})\) from \(S^{\Re z}\).
The horizontal integrals and initial tails cost \(O_B(L^{-B})\)
by choosing enough derivatives, since \(|t'|\gg L^{1/20}\).
This proves (9).

On \(\mathcal E\) the translated cofactor has squared integral \(O(L)\)
uniformly in \(\nu\). Enlarge \(\mathcal E\) to the union of integer unit
intervals meeting it, of total length at most \(X^{1/40}\) by
the same grid proof with \([-R-2,R+2]\). Select a point of maximum
modulus in each closed interval, and separate even and odd intervals.
Each sample is one-spaced. With \(N\asymp X/S=X^{1-o(1)}\),
[Matomäki and Radziwiłł, Lemma 4.1](sources/matomaki-radziwill-2007.04290v1.pdf)
bounds the sampled square sum by
\[
 \ll (N+X^{1/40}\sqrt{DX/h})L/N\ll L ,
\]
since the squared coefficients sum to \(O(1/N)\) and the translation
is absorbed in them. Now (9) applies for \(|\nu|\le L^{1/20}/2\).
For larger translations use rapid decrease and the trivial prime
bound. The \(O(L^{9/10})\) dyads together have norm \(o(\delta)\)
on \(\mathcal E\), proving (6).

## Returning to the interval

Take a fixed compact sampling interval \(x/X\in[c_4,c_5]\subset
(0,\infty)\), with \(x\) now continuous, and take \(\Phi=1\)
on a fixed enlargement. For a fixed \(\lambda>0\) compare
\[
 \frac1\eta\sum_{x<n\le xe^\eta}\frac{B(n)}n\Phi(n/X),
 \qquad \eta=\lambda h/X,
\]
with the same expression at \(\eta_0=L^{-1/8}\).
By Plancherel in \(\log x\), the integral of the squared difference
over all \(\log x\) equals
\[
 \frac1{2\pi}\int_{\mathbb R}|F(t)|^2
  \left|\frac{e^{it\eta}-1}{it\eta}-
        \frac{e^{it\eta_0}-1}{it\eta_0}\right|^2\,dt .
\]
Below \(L^{1/20}\) use \(|F|\ll\delta\) from (2) and the multiplier
bound \(O(|t|\eta_0)\), giving \(o(\delta^2)\).
The middle range is covered by (6). Above \(DX/h\), \(D\ge1\),
use the bound \(O_\lambda(X/(h|t|))\) and sum the dyadic mean
squares after (7). This costs \(O_\lambda(\delta^2(D^{-2}+1/(DM)))\).
Let \(D\to\infty\).

At either length the mean absolute error of restoring \(C\)
is \(o(\delta)\) by (5), integrating over \(\log x\).
The longer average for \(C\) is uniformly \(\delta(1+o(1))\)
by (2) with \(u=1\) and partial summation, since \(L^{-1/4}=o(\eta_0)\).
Hence the short logarithmic average for \(C\) is
\(\delta+o(\delta)\) in probability relative to \(dx/X\) on
the sampling interval. Multiplying back by \(x\eta\) gives the
count there up to a relative factor \(1+O(\eta)\) by positivity.

On any fixed subinterval \(a'X\le x\le b'X\), bracket \(x+h\)
by \(xe^\eta\) for \(\lambda=(1-\epsilon)/b'\) and
\((1+\epsilon)/a'\). The two limiting count bounds, divided by
\(M\), are \((1-\epsilon)a'/b'\) and
\((1+\epsilon)b'/a'\) in probability. Use a finite partition
of \([\epsilon X,X]\) with \(b'/a'\le1+\epsilon\), and then
let \(\epsilon\downarrow0\). For integer \(h\) the count on
\((x,x+h]\) is constant for \(t\le x<t+1\) at each integer \(t\).
This gives (1) in probability, and (4) proves the stated moment limits.

## Unconditional tests for the third moment

Let \(U\) be a fixed finite union of bounded half-open intervals of
total length \(\tau>0\), \(I=sU\cap\mathbb Z\),
\(Y(t)=\sum_{j\in I}b(t+j)\), \(M_k=\mathbb E(Y)_k\).
Use the [omitted-site convention (1)–(2)](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#two-families-of-multipliers)
for a fixed real function \(g\) of at most polynomial growth,
\[
 F_g(n)=\sum_{j\in I}g\left(\sum_{i\in I,\ i\ne j}b(n+i-j)\right),
 \qquad T_d(g)=\frac dX\sum_{m\le X/d} b(m)F_g(dm).
\]
On each full inert family in the theorem, for every fixed
\(\epsilon>0\),
\[
 \sum_{d:\ |T_d(g)-\tau\mathbb E g(Y)|>\epsilon}\frac1d
                    \ll_{\epsilon,g,U}1.                        \tag{10}
\]
Indeed, if one sign of the discrepancy had unbounded reciprocal
mass, take those labels along a subsequence on which \(A\to\infty\).
By \(Cb=0\) and endpoint translation,
\[
 \frac1A\sum_{d\in\mathcal D}\frac{T_d(g)}d
      =\mathbb E\left[g(Y)\frac1A\sum_{j\in I}C(t+j)\right]+o(1)
      =\tau\mathbb E g(Y)+o(1).
\]
The endpoint cost is at most a fixed power of \(L\) divided by
\(XA\). Apply (1) on each component, translating by \(O_U(s)\),
and Cauchy–Schwarz with the
[unconditional window moment bounds](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order).
This contradicts the choice of sign.

For a concrete example let \(U=(0,\tau]\), \(g(z)=(z)_2\).
A related result at the **left endpoint** of a forward interval is
\[
 P_d=\frac{d}{\rho X}\sum_{m\le X/d} b(m)
                 \left(\sum_{1\le j\le\lfloor\tau s\rfloor}b(dm+j)\right)_2,
 \qquad
 \sum_{d:\ |P_d-M_2|>\epsilon}1/d\ll_{\epsilon,\tau}1 .          \tag{11}
\]
To see this take a divergent family of one sign as before,
\(H=\lfloor\tau s\rfloor,\ r_0=\lfloor\gamma s\rfloor\) with
\(0<\gamma<\tau\). For \(1\le j\le r_0\) the interval from \(t+j\)
of length \(H\) contains \((t+r_0,t+H]\) and lies in
\((t,t+H+r_0]\). Average its second factorial with weight \(C(t+j)\)
over \(j,t\), dividing the sum over \(j\) by \(A\).
The middle term is
\[
 \frac{r_0\rho}{A}\sum_{d\in\mathcal D}P_d/d+o(1).
\]
The bounds are \(\gamma\) times the expected second factorials
on the two bracketing intervals, up to \(o(1)\), by (1) and the
fourth moment bound. Each expected factorial differs from \(M_2\)
by \(O_\tau(\gamma)+o(1)\). Indeed the symmetric difference adds
or removes \(O(\gamma s+1)\) sites, and the pair upper sieve summed
from each such site over \(O_\tau(s)\) others is \(O_\tau(1/s)\).
Divide by \(r_0\rho\to\gamma\), first keeping \(\gamma\) fixed
and then sending it to zero. This proves (11) without identifying
the limit of \(M_2\).

Now take the two full product laws of
[the prime comparison (3)](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#two-families-of-multipliers),
denoting their reciprocal probability averages by \(\mathbb E_+\)
and \(\mathbb E_-\). The unconditional split bound there and (10)
give convergence in mean square to their respective moving centers
\(T_1(g)\) and \(\tau\mathbb E g(Y)\). Indeed the \(T_d(g)\)
are uniformly bounded by the anchored sieve (6) there, also for
\(p\) or \(3p\) by omitting the primes of the multiplier.
Thus
\[
 \mathbb E_+T_d(g)-\mathbb E_-T_d(g)
  =\mathbb E[Yg(Y-1)]-\tau\mathbb E g(Y)+o(1).                   \tag{12}
\]
The first term assigns zero at \(Y=0\).

**Corollary (a corrected third-moment test).**

For the third factorial moment put
\[
                   g_\tau(z)=(z)_2+\tau z .
\]
Then the right side of (12) is
\[
 M_3+\tau M_2-\tau(M_2+\tau M_1)+o(1)=M_3-\tau^3+o(1),             \tag{13}
\]
since \(M_1\to\tau\). For example \(g_\tau(1)=\tau\), so windows
with just one neighbour now contribute. Omitting that term would
leave \(M_3-\tau M_2\). The correction avoids any appeal to a
pair asymptotic. For \(g(z)=\mathbf1_{\{z=0\}}\), (12) instead
gives the singleton minus \(\tau\) times the void probability,
so the [small-union criterion (15)](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#a-bounded-test-for-poisson-statistics-and-gaps)
also has an unconditional prime formulation for the Gaussian set.

## Comparing just one varying prime on each side

One may replace the product laws in (12)–(13) by the following laws,
again with probabilities proportional to \(1/d\),
\[
  d_+=q,\quad q\text{ split in }3P,\qquad
  d_-=3p,\quad p\text{ inert in }P .
\]
Here \(3P\) denotes the interval with both endpoints multiplied by
three. For split primes \(q\) in this interval one has the stronger
bound
\[
                 \sum_q |T_q(g)-T_1(g)|^2/q\ll_{g,U}1.          \tag{14}
\]
Indeed set \(v_q=T_q-T_1\), \(D_v=\sum_q v_q^2/q\). The exact
weighted discrepancy is
\[
 D_v=X^{-1}\sum_{n\le X}b(n)F_g(n)
               \sum_q v_q(\mathbf1_{q\mid n}-1/q).
\]
In the mean square of the inner sum against \(b\), distinct primes
have zero main covariance by split invariance and (2) with the
ordinary \(b\) in place of \(C\), that is, Bernays at \(X/q\)
and \(X/(qq')\). The diagonal is bounded by \(\rho D_v\), and
the accumulated error is \(O(\rho L^{-1/4}(1+\log L)^2)=o(\rho)\).
The [anchored bound (6)](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#uniform-size-and-the-split-estimate)
at \(d=1\) now gives \(D_v^2\ll D_v+o(1)\).
Both new laws have mass before normalization of order \(\log L\).
Thus the same mean-square conclusion holds by (10) and (14).

To give a common-cofactor test fix \(D>3\) and any integer
\(R\le L^D\), \(R\ge1\), with \(3\nmid R\).
There is a coupling of these laws with
\[
  q\equiv3p\bmod R,\qquad |\log(q/(3p))|\le L^{-D}               \tag{15}
\]
except with probability \(O_D(L^{-a})\).
Partition \(P\) in log coordinates into cells of width at most \(L^{-D}\)
and match them with the triples of the cells. Modulo \([4,R]\),
multiplication by 3 bijects reduced inert classes to reduced split
classes. By [Green, Proposition 4.2 (4.4)](sources/green-roth-primes-2005.pdf)
and partial summation, the prime masses with weights \(1/p\)
and \(1/q\) in these paired classes and intervals are the respective
integrals of \(dx/(x\log x)\) divided by \(\varphi([4,R])\), with
errors \(O_{B,D}(L^{-B})\) for any fixed \(B\). Indeed
\([4,R]\le(\log x)^{O_{a,D}(1)}\) and each cell has endpoint ratio
at most two. The errors remain negligible after summing over the
polynomial number of cells and residues. Tripling changes the
integrand after substitution by a relative \(O(L^{-a})\).
After separate normalization (the factor \(1/3\) in the inert law
cancels), match the common probability in paired cells and distribute
the remaining mass arbitrarily. This proves (15).

For \(U=(0,\tau]\), put
\[
 J_X(q,p)=\frac{\min(q,3p)}{X}
     \sum_{m\le X/\max(q,3p)}
            b(m)\big(F_{g_\tau}(qm)-F_{g_\tau}(3pm)\big).
\]
Using the minimum makes this bounded even on unmatched pairs,
by positivity and the uniform bounds for \(T_q,T_{3p}\).
On matched pairs the difference from \(T_q-T_{3p}\) is
\(O_\tau(s^3(L^{-D}+\max(q,3p)/X))=o(1)\), by the trivial
supremum of \(F_{g_\tau}\) and the lengths of the unmatched tails.
Thus (10), (13) and (14) imply
\[
 \mathbb E_{\rm coupling}\big|J_X(q,p)-(M_3-\tau^3)\big|^2=o(1).
 \tag{16}
\]
In particular \(M_3\to\tau^3\) is equivalent to
\(J_X(q,p)\to0\) in probability. The same correction \(g_\tau\)
also gives (16) with the two varying factors on each side and the
[original coupling (13)–(14)](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#comparing-congruent-multipliers-on-the-same-cofactor),
using the unconditional split estimate and (10) above.

The remaining estimate is cancellation on the common cofactor. For
example, congruence in (15) makes the two arguments agree modulo \(R\)
for every \(m\), but their separation is at least \(m\).
Neither (1) nor the matching proves this cancellation. The tests
average the neighbouring shifts and leave the
[prescribed-offset requirement for Erdős #675](HEIMRATH_GAUSSIAN_FIXED_TRIPLES.md#the-fixed-correlation-route-to-erdos-675)
open.
