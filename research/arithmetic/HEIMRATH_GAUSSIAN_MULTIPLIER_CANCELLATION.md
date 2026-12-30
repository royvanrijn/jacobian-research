# What cancels in the Gaussian prime multiplier comparison?

Use the [prime bands, reciprocal laws and \(T_d\) of (1)](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#two-families-of-multipliers).
Here \(b\) indicates positive sums of two integral squares, \(L=\log X\),
\(s=\sqrt L/K\), \(K\) is the Landau–Ramanujan constant,
\(H=\lfloor\tau s\rfloor\) and \(Y(t)=\sum_{j=1}^H b(t+j)\).
We keep \(\tau>0\) fixed. The desired conclusion
\(M_3=X^{-1}\sum_{1\le t\le X}(Y(t))_3\to\tau^3\) remains open.

Two actual represented neighbours can be retained in a comparison that
tests the cofactor at every inert prime up to \(\exp(L^\beta)\).
For \(1-a<\beta<1\) even the **unscaled** difference tends to zero,
by (R7) below. This isolates an error involving only cofactors with
at least two odd inert valuations above the cutoff. A different
expansion (D1) keeps the actual neighbours and puts the entire
comparison into one signed divisor sum. Expanding those neighbours
too leaves only the large joint moduli in (D2)–(D3). Combining
the two arguments, [(D5)](#removing-all-smooth-anchor-divisors-in-the-large-modulus-error)
also removes every smooth anchor divisor from that error.
The [balanced modulus estimate (B1)–(B3)](HEIMRATH_GAUSSIAN_BALANCED_MODULI.md#range-removed-from-the-signed-error)
removes a further range using Pouly’s free numerator estimate and
a large sieve. The signed sum over the complement remains open.

[Heimrath, v1, (4.5) and Theorem 8.1](https://arxiv.org/pdf/2611.32160v1)
assumes uniform correlation at the relevant order. In
[Chen, v1, Lemmas 5–7](https://hexagonmath.org/pdf/2612.01536v1#page=4)
a pair of rational frequencies determines the primes active in either
frequency. Separation of rationals in Lemma 6 allows recovery before
summing over the other slots. The differencing step (13) in Lemma 7
uses periodic functions, and §§6–7 impose the two positive endpoints
by sieving afterwards. Inserting \(b(n)b(n+h)\) into the complete
mean argument at (11) would require a new estimate.

Our version of recovery uses two endpoint frequencies on a finite
product of residue groups. We keep the actual indicators as vectors
on integers. An active external prime must occur in the denominator
of at least one endpoint frequency. At that endpoint a hit determines
the common dilation uniquely. This gives a saving in a squared norm
without charging the sum of absolute Fourier coefficients. Repeated
matrix products in (R5) transfer the estimate back to the integers.
The length of these products limits the admissible cutoff.

## Two actual neighbours and a truncated cofactor

Here is a range in which the signed comparison does hold with both
neighbours represented. We truncate only the cofactor. For \(z>2\)
put
\[
 b_z(m)=\mathbf1_{\operatorname{oddpart}(m)\equiv1\bmod4}
 \prod_{\ell\le z,\ \ell\equiv3\bmod4}\mathbf1_{2\mid v_\ell(m)}
 \qquad(m>0),
\]
and set \(b_z(m)=0\) otherwise. Use the bands \(P,Q\) and laws of (1)
and take \(z=\exp(L^\beta)\) for any fixed \(e\le\beta<1\). Write
\(V_z=\prod_{\ell\le z,\ \ell\equiv3\bmod4}\ell/(\ell+1)
\asymp(\log z)^{-1/2}\).

**Proposition (two represented neighbours).** Fix \(A>0\). For \(0,h,v\) distinct integers of
absolute value at most \(L^A\), put \(\Delta=|hv(h-v)|\) and
\(J_3(\Delta)=\prod_{\ell\mid\Delta}(1+6/\ell)\), over primes.
Uniformly on intervals \(I\subset [X/2,2X]\), the difference between
the two reciprocal averages of
\[
 d\sum_{\substack{n\in I\\d\mid n+v}}
             b(n)b(n+h)b_z((n+v)/d)
\]
is
\[
                  O\big(X L^{-1-\eta} V_z J_3(\Delta)\big)        \tag{R1}
\]
for some \(\eta=\eta(a,\beta)>0\). The bound holds also for
\(I\subset[1,X]\) with the same outer parameters. No binary
asymptotic, G or ZF is needed.

Indeed, summing over the \(O(H^3)\) choices of the distinguished
site and its two ordered neighbours in (1), the comparison with
\(b(m)\) replaced by \(b_z(m)\) has size
\(O_\tau(L^{-\eta}\sqrt L\,V_z)\). The mean of \(J_3\) over the
shifts is bounded by the
[divisor expansion and Hölder estimate](AVERAGED_GAUSSIAN_NORM_TRIPLES.md#a-uniform-upper-sieve-for-the-window).
Thus multiplying the truncated cofactor by
\(1/(\sqrt L\,V_z)\) gives \(o(1)\). For \(\beta>1-a\), (R7) below removes this factor.
The proposition does not justify replacing the remaining large-prime
conditions by an average on the two-neighbour event.

### A centered local test

We prove a more general statement on a set with sufficiently many
split prime divisors. Only the identity \(b(pn)=b(n)\) for split
primes is used there. The proof uses the dilation and high trace
moment idea of [weighted dilation graphs, §3](sources/weighted-dilation-graphs-sep24-2026.pdf).
The operator here only has edges corresponding to common divisors.
An orthogonal decomposition in external residues supplies cancellation
directly. We include the argument since the binary estimate alone does
not allow a further test at an intermediate position.

Choose \(0<\delta<\min(a,1-\beta)\). Use the pool \(\mathcal P\)
of split primes in \((\exp(L^{\delta/2}),\exp(L^\delta)]\).
Its reciprocal mass is \(u=(\delta/4+o(1))\log L\) by Mertens in
progressions. Write \(r(n)=\#\{p\in\mathcal P:p\mid n\}\). The
external set \(\mathcal E\) may contain **any** primes in
\([\exp(L^a),z]\). Take variables recording \(1_{p\mid m}\)
at these primes. More generally the variable may read \(m\bmod p^{k_p}\)
when \(p\mid m\), with one common default value otherwise,
where \(p^{k_p}\le z^2\). Allow auxiliary variables of the same kind
at any other primes up to \(z\) outside \(\mathcal P\), and allow the
entire residue at 2 modulo a power at most \(z^2\).
Use the product Haar probability on the finite residue groups.

Let \(F\) be any function of these variables of modulus at most one,
independent of pool residues and of mean zero in the external variables for each fixed auxiliary input.
Regard \(F\) also as an arithmetic function. Suppose that
\(F(dm)=F(m)\) for products \(d\) of pool primes.
For any fixed \(C,D>0\) and
\[
                  u/2\le r,s\le C\log L
\]
we claim
\[
 \left|\sum_{\substack{n\in I\\r(n)=r,\ r(n+h)=s}}
                  b(n)b(n+h)F(n+v)\right|\ll_{C,D} XL^{-D}.     \tag{R2}
\]
The assertion is uniform over these functions. This includes
tests depending on the entire pattern of simultaneous hits.

Take \(J=\lceil K\log L\rceil\) with \(K\) a sufficiently large
fixed constant (here \(K\) is a free parameter, unrelated to the
counting constant), and let \(d\) run over squarefree products of \(J\)
pool primes. Put
\[
 U_i=\binom{J+i}{J},\qquad A_i(n)=\mathbf1_{r(n)=J+i},
 \qquad P_j=e^{-u}u^j/j!\,.
\]
Write \(d_{\max}\) for the largest product. For any coefficients
\(|c_d|\le1\) form the matrix on integers with entries
\[
 T(n,n+hd)=
 \frac{A_r(n)A_s(n+hd)}{\sqrt{U_rU_s}}\,
        \mathbf1_{d\mid n}\,c_d F(n+vd),                         \tag{R3}
\]
and zero elsewhere. The hit in reverse coordinates is at
\(n'+(v-h)d\). This explains why both offsets must be nonzero.
The positive matrix obtained with \(c_d=F=1\) has row and column
sums at most \(\sqrt{U_r/U_s}\) and \(\sqrt{U_s/U_r}\),
respectively. These two factors cancel in Cauchy–Schwarz.

### A norm bound on residue variables

Use the identical matrix rule on the product of the pool residues
modulo \(p\) and the external and auxiliary residue groups, with
translations by \(hd\), summing contributions if destinations coincide.
Denote the operator by \(T_0\). For each \(p\in\mathcal E\) decompose
the \(p\)-coordinate orthogonally into constants and functions of
mean zero. Let \(\Pi_B\) project to the components using at most \(B\)
mean-zero coordinates. The other coordinates are unrestricted.
With \(P_*=\exp(L^a)\) we have
\[
 \|\Pi_B T_0\Pi_B\|\ll
 \left(\frac{B\log L}{U_r}\right)^{1/2}
 +\left(\frac{B\log L}{U_s}\right)^{1/2}
 +\frac B{\sqrt{U_r U_s}}+
 \left(\frac{B\log L}{P_*}\right)^{1/2}+\frac B{P_*}.             \tag{R4}
\]

To prove it, take unit test vectors \(f,g\) in the projected space
on source and target. For each \(p\) write
\(f=f_{0,p}+f_{1,p}\) for the \(p\)-average and the remainder,
and likewise for \(g\). Then
\(\sum_p\|f_{1,p}\|_2^2\le B\), by counting the active coordinates
in each orthogonal component. Telescope the conditional means of
\(F\), revealing the external coordinates in any order after fixing
the auxiliary coordinates. Each difference \(G_p\) has mean zero
in \(p\) and satisfies
\[
                  |G_p(m)|\le 2\mathbf1_{p\mid m}+2/p.
\]
Indeed off the hit it takes a single value whose distance from
the preceding mean is at most \(2/p\). In the edge pairing for
\(G_p\), the part \(f_{0,p}g_{0,p}\) vanishes by averaging in \(p\).

This is the two-frequency recovery step. In the Fourier basis an
external character has frequency \(\sum_p t_p/p^{k_p}\), with
\(0\le t_p<p^{k_p}\). A prime divides its reduced denominator exactly
when \(t_p\ne0\), by coprimality of the prime powers. The least common
multiple of the two endpoint denominators therefore recovers their
union of active primes. The vanishing just proved forces the tested
prime into this union. Orthogonality lets us count its occurrences
without summing Fourier coefficients in absolute value.

For fixed source residues satisfying \(A_r\), the \(U_r\) possible
products are obtained by omitting \(r\) primes from the complete
list. Their omitted products are distinct, at most
\(\exp(C L^\delta\log L)<P_*\). Since the full product is
invertible modulo \(p\), all the \(d\)'s are distinct modulo \(p\).
Thus at most one gives \(p\mid n+vd\). There is the same bound at
the target with \(s,v-h\). For the hit contribution of
\(f_{1,p}g_{0,p}\) use Cauchy–Schwarz over residues, edges and \(p\)
against the positive matrix with the hit restriction.
The source squared factor is at most
\(\sqrt{U_r/U_s}\,B/U_r\). In the target squared factor
\(g_{0,p}\) ignores the tested coordinate, so averaging gives
at most \(\sqrt{U_s/U_r}\sum_p1/p\).
For \(f_{1,p}g_{1,p}\) use the omission bound on both sides.
For the \(1/p\) term instead use \(B/P_*\) on each oscillatory
side, after removing the row or column factor. This proves (R4).

Fix \(\delta<\lambda<1-\beta\), \(N=2\lceil L^\lambda\rceil\),
\(B=\lceil N(\log L)^3\rceil\). Given any fixed \(E\), (R4) is at
most \(L^{-2E}\) for sufficiently large \(K\), since
\(\binom{J+i}i\ge(J/i)^i\) and \(i\ge u/2\). The choice of \(K\)
precedes the limit in \(X\).

### Transferring the trace to integers

For \(X^{1/2}\le Y\le X^2\) we claim
\[
  \frac1Y\sum_{Y<n\le2Y}((TT^*)^{N/2})(n,n)
                 \ll L^{-EN}.                                  \tag{R5}
\]
On expansion, the displacements alternate between \(hd_j\) and
\(-hd_j\). Write \(x_i\) for the displacement before step \(i\).
The return condition \(\sum_i(-1)^{i+1}hd_i=0\) will be imposed by
an integral of a unit phase. For each fixed path the forced
conditions \(d_i\mid n+x_i\) are inconsistent or give one residue
modulo \(R=[d_1,\ldots,d_N]\). Conditional on this residue, the pool
coordinates at primes dividing \(R\) are fixed.

We give details of the error on replacing all remaining residues
of the root by independent uniform residues. At each remaining
prime, at most \(N+1\) classes modulo that prime can give any hit
along this path. All other classes have the same default effect.
If no such class exists, extend the bounded path function arbitrarily
with modulus at most one to a formal default value.
The factor at 2, if used, may be fixed first and summed over its
at most \(z^2\) values with their probabilities. At the other
primes, let \(k\) be the number of coordinates with a hit. For any
path function of modulus at most one with this dependence, expand
by inclusion and exclusion over the hit coordinates around the
all-default input. A subset of size \(j\) has coefficient at most
\(2^j\), a function of its \(j\) residue values, multiplied by the
indicator of hits at all of them. Truncating before degree \(B\)
is exact for \(k<B\). Otherwise the pointwise error is at most
\[
 1+\sum_{j<B}2^j\binom{k}{j}\le 2\cdot 3^B\binom{k}{B}.
\]
This follows by counting \(j\)-subsets inside the \(B\)-subsets.

Under Haar measure the sum of the hit probabilities is
\(W\ll N\log L\), so the expected binomial on the right is at
most \(W^B/B!\). Each retained term and the degree-\(B\) tail
majorant can be counted directly by CRT, including the forced
residue modulo \(R\). Each residue assignment costs \(O(1/Y)\)
in the normalized error. Even summing trivially over all prime
subsets and their residue values, coefficients, the coordinate
at 2 and all choices of the path, the cost is at most
\[
 Y^{-1}\exp\big(O_K(B L^\beta+ NJ L^\delta)\big)=X^{-1/2+o(1)}.
\]
Thus the remaining absolute error for a compatible path is at
most \(O(R^{-1}3^B W^B/B!)\). Moreover
\[
 \sum_{d_1,\ldots,d_N}\frac1{[d_1,\ldots,d_N]}
                 \le (NJ)^{NJ}(1+u)^{NJ}
                 =\exp(O_K(N(\log L)^2)).
\]
Indeed partition the \(NJ\) prime slots by equality and sum \(1/p\)
for each block. This cost is absorbed by the factorial bound
since \(B/W\gg(\log L)^2\). We have used only the bound one on
the product of the normalized edge coefficients. The errors in
this replacement are smaller than \(L^{-C' N}\) for any fixed \(C'\).

After imposing return by Fourier inversion, the residue expression
is the integral over \(0\le\theta\le1\) of
\[
       \langle 1,(T_\theta T_\theta^*)^{N/2}1\rangle,
 \qquad T_\theta=T_0\ \text{with }c_d\text{ replaced by }
                         c_d\exp(2\pi i\theta hd).
\]
In this expression we can insert \(\Pi_B\) between all operations.
To see this, each unprojected partial product applied to 1 is a
sum of path terms. Conditional on the pool and auxiliary coordinates,
a path term is a scalar times a bounded function of the external
residues of the kind just considered. Its approximation by the
degree-\(< B\) expansion lies in the projected subspace. The
\(L^2\) error of the bounded part is at most
\[
  2\cdot 3^B\big(\mathbb E[4^k\mathbf1_{k\ge B}]\big)^{1/2}
  \le 2\cdot 3^B\big(100^{-B}\exp(399W)\big)^{1/2}
  \ll e^{-cB},
\]
using independence and \(\binom{k}{B}\le 2^k\).
The sum of absolute scalars is at most
\(\max(U_r/U_s,U_s/U_r)^{N/2}=L^{O_K(N)}\) by the row bounds
in both directions. The unrestricted operators have norm at most
one by the row and column estimates. Telescoping the projections,
starting at the left of the product, therefore costs
\(O(N L^{O_K(N)}e^{-cB})\). The projected expression is bounded by
\(L^{-2EN}\) by (R4), uniformly in \(\theta\). This proves (R5).

### Stripping the common divisor

For bounded functions \(f,g\) of modulus at most one, the pairing
of \(T\) on sources \(Y<n\le 2Y\) satisfies
\[
 \left|\sum_{Y<n\le2Y} f(n)(Tg)(n)\right|
        \ll Y\sqrt{P_{J+r}P_{J+s}}\,L^{-E/2}.                    \tag{R6}
\]
First, \(A_i\) has total mass \(O(YP_{J+i})\) on any comparable
dyad. The same expansion just used, for one point, replaces its
law by the independent residue law with error smaller than any
fixed inverse power of \(L\). The independent mass is at most
\(\prod_{p\in\mathcal P}(1-1/p)(\sum_{p\in\mathcal P}1/(p-1))^{J+i}/(J+i)!
\ll P_{J+i}\), and \(P_{J+i}\ge L^{-O_K(1)}\).

Partition the source dyad into blocks of length
\(W_0=\lceil |h|d_{\max}\rceil\). For the restriction \(f_j\)
of \(\overline f A_r\) to one block, spectral Hölder and the
positive trace bound give
\[
 \|T^*f_j\|_2^2
 \le \|f_j\|_2^2\left(\sum_{n\text{ in block }j}
                   ((TT^*)^{N/2})(n,n)\right)^{2/N}.
\]
Here the trace is of the compression of the power to that block.
Summing by Hölder, with \(\|f_j\|_2^2\le W_0\), gives at most
\[
 O(YP_{J+r})^{1-2/N}\left(O(W_0Y L^{-EN})\right)^{2/N}.
\]
The images of the blocks have bounded overlap. The target squared
norm using \(gA_s\) on the containing dyads is \(O(YP_{J+s})\).
Since \(\log W_0=O_K(L^\delta\log L)=o(N)\), these estimates
give (R6), even with room in the exponent.

Take a smooth approximation \(\Phi(t)\) of the indicator of \(I/X\)
on a fixed compact subinterval of \((0,\infty)\), with transitions
of width \(L^{-D-2}\), and put \(\Psi(t)=t\Phi(t)\). Apply (R6)
on dyads with \(n\asymp Xd\) in the sense that their union covers
the possible support, using Mellin inversion for
\(\Psi(n/(Xd))\). Each Mellin phase separates into a source phase
and \(c_d=d^{-it}\). There are \(O(L)\) dyads, the weight \(1/n\)
costs \(O(1/Y)\) on each, and the Mellin transform has absolute
integral \(O_D(L^{2D+5})\) by two integrations by parts.
Consequently
\[
 \left|\sum_{n,d:\ d\mid n}
 \frac{\Psi(n/(Xd))}{n\sqrt{U_rU_s}}\,
 A_r(n)A_s(n+hd)b(n)b(n+hd)F(n+vd)\right|
 \ll \sqrt{P_{J+r}P_{J+s}}\,L^{-E/2+2D+6}.
\]

Put \(n=dw\). Both actual neighbours and the local test are
unchanged after removing \(d\). Except when a prime of \(d\)
already divides \(w(w+h)\), the two count restrictions become
\(r(w)=r,r(w+h)=s\). The harmonic mass of all products is
\[
 Z_J=\sum_d1/d=(1+o(1))u^J/J!
\]
by excluding collisions among \(J\) independent reciprocal draws.
The exceptional contribution after dividing by \(Z_J/\sqrt{U_r U_s}\)
is smaller than every inverse power of \(L\), since for each \(d\)
the proportion of such \(w\) in the containing interval is at most
\(O(J/\min\mathcal P + J/X)\).
The normalization after division is precisely
\[
 \frac{\sqrt{P_{J+r}P_{J+s}U_rU_s}}{Z_J}
             =(1+o(1))\sqrt{P_r P_s}\le 1+o(1).
\]
The remaining weight is \(\Phi(w/X)/X\). Taking \(E\) large in
terms of \(D\) and then \(K\) large, and paying the transition
strips by boundedness, proves (R2).

### Label comparison and the cost of excluded counts

Use \(\mathcal E=P\cup Q\), writing only prime labels, and take as
auxiliary variables the remaining inert primes through \(z\) and
the residue at 2. At the third position \(m=n+v\) the exact
signed weight in (R1) is \(F_+(m)-F_-(m)\), where
\[
 F_\pm(m)=\frac{1}{A_\pm}\sum_{d\in\mathcal D_\pm}
                 \mathbf1_{d\mid m} b_z(m/d).
\]
In each term the test at 2 is unchanged by division, since both
products are \(1\bmod4\). The auxiliary inert tests are identical
as well. Given the auxiliary variables, the external contribution
to the mean of a single term before weighting is
\[
       \frac1d \prod_{\ell\in\mathcal E,\ \ell\equiv3\bmod4}
                                      \frac{\ell}{\ell+1}.
\]
Indeed at an inert label the required valuation of \(m\) is odd,
of mass \(1/(\ell+1)\), in place of the ordinary even mass
\(\ell/(\ell+1)\). A split label requires just divisibility.
This computation includes all higher valuations.
Thus the two means coincide with exactly the specified reciprocal
normalizations.

For the finite-variable formulation use the first prime power
\(p^{k_p}\ge z\) at each tested prime, including 2, and set both
weights to zero if any tested odd valuation reaches \(k_p\), or if
\(v_2(m)\ge k_2-1\). These conventions allow the test of the odd
part modulo 4. Bound the number of hits in the two label bands
together by \(L^2\), again setting both weights to zero beyond this
limit. On the integers in question the latter bound holds
automatically. Under the external Haar law the total number \(K_0\)
of label hits satisfies \(\mathbb E e^{K_0}\le L^{O(1)}\).
The original weights are at most \(O(1+K_0^2)\).
The union probability of any valuation cutoff is
\(O(z^{-1/2})\), since the primes up to \(\sqrt z\) cost
\(O(z^{-1})\) each and the larger primes below \(z\) cost at most
\(p^{-2}\) each. If \(z\) itself is a prime add \(1/z\).
Consequently the finite difference has conditional external mean
smaller than any inverse power of \(L\), uniformly in auxiliary
variables, by Cauchy–Schwarz. This includes auxiliary inputs set
to zero. Subtract this mean and rescale by \(O(L^4)\) to use (R2).
All these tests are invariant under multiplication by pool primes,
including the condition at 2. On the integers the discarded
valuation events cost \(O(X z^{-1/2}+z)\) positions by counting
multiples, before fixed logarithmic factors.

It remains to bound the omitted pool counts. We detail the uniform
sieve estimate since absolute sparsity of the auxiliary mask must
be retained. Throughout take \(I\) in a dyad of size
\(Y\ge X/L^{10}\) contained in \([1,2X]\), retaining \(X\) in all
outer parameters. The preceding argument for (R2) applies with
\(Y\) in the cutoff and \(Y L^{-D}\) on the right, because all
physical trace dyads still lie between \(X^{1/2}\) and \(X^2\).

Fix a label product \(d\), write \(m=(n+v)/d\), and test either
endpoint \(n\) or \(n+h\) for the exceptional count. Primes of the
pool are coprime to \(d\), so any \(j\) prescribed pool divisors
of this endpoint give a progression of \(m\) modulo their
product \(R\). For \(j=\lceil C\log L\rceil\) the union bound
\[
                  O(Y/d)\frac{u^j}{j!}+X^{o(1)}
\]
for the upper tail is \(O((Y/d)L^{-5})\) for \(C\) sufficiently
large. The rounding errors have at most
\(\exp(O(jL^\delta))=X^{o(1)}\) choices.

For \(j<u/2\), impose the selected \(j\) divisors and exclude the
one root at each unselected pool prime for this endpoint. At inert
primes \(\ell>6\) not dividing \(d\Delta\), exclude valuation one
in both \(dm-v,dm+h-v\) up to \(X^\epsilon\), and also in \(m\)
through \(z\). Here \(\epsilon>0\) is a sufficiently small fixed
constant, so that \(z<X^\epsilon\) eventually. The roots are distinct,
with excluded fraction \(3(\ell-1)/\ell^2\) through \(z\) and
\(2(\ell-1)/\ell^2\) thereafter. The slope \(R\) of the restricted
variable is invertible at these primes. The
[upper sieve with prime-square atoms](AVERAGED_GAUSSIAN_NORM_TRIPLES.md#a-uniform-upper-sieve-for-the-window)
therefore bounds the count for the selected subset by
\[
 \ll \frac{Y}{dR}\frac{V_z}{L}J_3(\Delta)
             \prod_{p\in\mathcal P,\ p\nmid R}(1-1/p)
       +X^{1/40}.
\]
In detail each retained prime has excluded fraction at most
\(3/\ell\), bounded away from 1. At level \(X^{1/100}\) a
squarefree atom \(t\) has at most \(3^{\omega(t)}t\) excluded
residue choices, giving the same \(X^{1/40}\) remainder with the
sieve weights. Each inert factor equals the corresponding power
of \(1-1/\ell\) times \(1+O(\ell^{-2})\). Mertens in progressions
gives \(1/L\) for the two endpoints and the additional factor
\(\asymp V_z\) for the third test. Dropping \(\ell\mid d\) costs
a bounded factor and dropping \(\ell\mid\Delta,\ \ell>6\)
costs at most the displayed divisor product.

Summing the pool factors including \(1/R\) gives the probability
that independent Bernoulli variables of means \(1/p\) sum to less
than \(u/2\), at most \(e^{-u/8}\) by Chernoff. The summed rounding
and sieve remainders cost \(X^{1/40+o(1)}\). Multiplying by \(d\)
and averaging over the two probability laws therefore gives the
bound (R1) on this dyad, for example with \(\eta=\delta/64\),
including the \(O((\log L)^2)\) retained cells from (R2).
The dyads sum geometrically, and the initial segment up to
\(X/L^{10}\) contributes \(O(X/L^{10}+X^{o(1)})\) by counting
multiples of \(d\).

The trace proof relies on the budget \(B\log z=o(L)\).
For a cutoff of fixed positive power of \(X\) this condition
fails. In particular it does not reach the
[near-square-root cutoff](GAUSSIAN_TRIPLE_NEAR_SQUARE_ROOT_SIEVE.md#large-inert-primes).
The large-prime conditions on the cofactor remain to be controlled.

## Cancellation at the original normalization

Let \(T_d^{(z)}(g)\) denote (1) with just the factor \(b(m)\) replaced
by \(b_z(m)\). For fixed \(1-a<\beta<1\), and for either \(g(x)=x\)
or \(g(x)=(x)_2\), we have
\[
       \mathbb E_+T_d^{(z)}(g)-\mathbb E_-T_d^{(z)}(g)=o(1).       \tag{R7}
\]
The bound from summing (R1) loses \(L^{(1-\beta)/2}\) before its
saving. We avoid that loss by using a fourth moment of the signed
weight and a bound on the probability of seeing an exceptional
represented neighbour.

Write \(c_*=1-\beta\). In (R2) use the pool with lower and upper
exponents \(c_*/40,9c_*/10\), respectively. Its reciprocal mass is
\(u=(7c_*/16+o(1))\log L\). Keep endpoint counts from \(u/100\) to
\(C\log L\) for large fixed \(C\). The proof is unchanged. The least
prime exceeds every power of \(L\), the upper exponent is below
both \(a\) and \(1-\beta\), and \(r,s\gg c_*\log L\) still give
arbitrary savings in (R4) by choosing \(K\) sufficiently large there.
The second \(b\) in (R2) may also be replaced by 1, since only
invariance and boundedness were used.

### A fourth moment of the signed weight

Use \(F=F_+-F_-\) from the proof of (R1) and set
\(Z_F(t)=\sum_{j=1}^H F(t+j)\). For \(t\) uniform on \([1,X]\) we claim
\[
                    \mathbb E |Z_F|^4\ll_\tau L^{c_*}.           \tag{R8}
\]
For a product at up to four sites pass to the finite residue version
in (R1), with the hit cap but before centering. This costs \(O_D(L^{-D})\)
in the average for every fixed \(D\). The same precision holds on
replacing the start by a uniform residue independently at each prime.
Indeed the inclusion and exclusion argument in (R5) uses at most
four hit classes per odd prime here. With \(B=\lceil(\log L)^2\rceil\)
the cost is at most \(L^{O(1)}3^B\) times the factorial tail
\((O(\log L))^B/B!\), plus \(X^{-1}\exp(O(BL^\beta))\) for rounding.

At **distinct** sites we can now take independent external residues,
keeping the common start at the auxiliary primes. At each external
prime \(p>H\) the hit classes are disjoint. With independent residues,
multiple hits have probability \(O(p^{-2})\), each single-hit or
no-hit probability changes by \(O(p^{-2})\) and the higher digits
at a single hit are still uniform. Thus even after paying for the
caps and \(H^4\) choices the cost is at most
\(L^{O(1)}\sum_{p\in\mathcal E}p^{-2}\), smaller than any inverse
power of \(L\).

Conditional on the auxiliary variables, any site occurring just once
therefore gives a negligible term by the conditional centering
estimate in (R1). For multiplicities \(j=2,3,4\), the conditional
absolute moment at one site is bounded by a constant times
\[
 \mathbf1_{\text{auxiliary tests pass}}\ V_{\rm ext},\qquad
 V_{\rm ext}=\prod_{\ell\in\mathcal E,\ \ell\equiv3\bmod4}
                           \ell/(\ell+1).
\]
For this upper bound drop the caps by passing to the full valuations.
On the split side the counts in the two bands are independent of
each other and of the inert tests. Each has \(j\)-th moment
\(O_j((\log L)^j)\) by the factorial moments of independent hits.
Divide their product by \(A_+^j\asymp(\log L)^{2j}\). On the inert
side at most one label product succeeds, so use the first moment
computed above and \(A_-\gg1\).

The probability of passing the auxiliary tests at one site is at
most \(V_z/V_{\rm ext}\), and at distinct sites \(i,j\) at most
\[
          J_3(|i-j|)(V_z/V_{\rm ext})^2 .
\]
Ignore the condition at 2. At each remaining inert prime the two
odd-valuation events are disjoint unless the prime divides \(i-j\),
when bounding by the one-site probability loses at most \(1+1/p\).
Summing the surviving multiplicities \(4\) and \(2+2\) now gives
\(O_\tau(HV_z+H^2V_z^2)+o(1)\), proving (R8).

### Discarding exceptional endpoints after averaging

Let \(\mathcal A\) be the event that the window contains a represented
integer outside the retained pool counts. We have
\(\Pr(\mathcal A)\ll_\tau L^{-2c_*/5}\). In fact apply the
selected-subset sieve of (R1) at one site only, excluding inert
valuation one there. This costs \(O(XL^{-1/2})\) times the independent
lower tail, plus \(X^{1/40+o(1)}\). At \(u/100\), exponential Markov
with parameter \(-\log100\) bounds that tail by
\[
          \exp(-(1-1/100-(\log100)/100)u).
\]
The coefficient times \(7/16\) exceeds \(2/5\). Use the previous
upper-tail bound and sum over \(H\) sites.

Translate each anchor \(t+j\) in (1) to a common start \(1\le t\le X\).
This costs only \(L^{O(1)}/X\) since the integer weights are bounded
by a fixed power of \(L\). For the quadratic test, sum (R2) for the
retained pairs of neighbours over the ordered triples of distinct
sites and the count cells. Discard \(t<X/L^{10}\) at cost
\(O(H^3 L^{4-10})\) and use the dyadic version above, taking \(D\) sufficiently large. This
contribution is \(o(1)\). For each discarded pair sum over the
possible anchors first, deleting just the two neighbours. Thus the
absolute contribution is at most
\[
  \mathbb E\big[\mathbf1_{\mathcal A}Y^2
       (|Z_F|+2\max_{1\le j\le H}|F(t+j)|)\big]+o(1).
\]
The maximum has bounded fourth moment. Indeed outside a set of
probability \(O_D(L^{-D})\) every site has at most \(C_D\log L\)
hits in the bands by the same upper-tail count, so its normalized
weights are bounded. On the exceptional set use \(|F|\ll L^4\).
By (R8), the [fixed window moment bounds](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)
and Hölder with exponents \(16/11,16,4\), the last display is
\[
          \ll_\tau L^{-11c_*/40+c_*/4}+o(1)=o(1).
\]

For the linear test with represented neighbour \(n=t+i\), take a
second site \(n+2H\) with function 1 in (R2), outside all anchor
sites. Include in the exceptional event any represented \(n\) whose
second site has an excluded count. The same probability estimate
applies because the selected split divisors at \(n+2H\) and the
inert exclusions at \(n\) involve disjoint primes. Use \(Y\) and
just one deleted site in the Hölder bound. This proves (R7).

### The remaining large primes

Let \(T_d^{\rm fail}\) use \(\mathbf1_{b_z(m)=1,\ b(m)=0}\) in place
of \(b(m)\). Since \(b\le b_z\), (R7) gives
\[
 \mathbb E_+T_d(g)-\mathbb E_-T_d(g)
  =\mathbb E_-T_d^{\rm fail}(g)-\mathbb E_+T_d^{\rm fail}(g)+o(1). \tag{R9}
\]
Each failing cofactor has at least two distinct inert primes above
\(z\) with odd valuations, by the condition modulo four. With
\(g(x)=(x)_2+\tau x\), the left side equals \(M_3-\tau^3+o(1)\)
by the [corrected test (12)–(13)](HEIMRATH_INERT_SHORT_INTERVALS.md#unconditional-tests-for-the-third-moment).
The difference on the right remains open. Even taking \(\beta\)
arbitrarily close to one after the limit in \(X\) leaves the cutoff
below every fixed positive power of \(X\).

## A signed divisor test with the two represented neighbours

Use the prime bands and reciprocal laws of
[the multiplier comparison](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#two-families-of-multipliers).
Put \(\rho=K/\sqrt L\), \(H=\lfloor\tau/\rho\rfloor\) and for \(k=2,3\) set
\[
 g_k(z)=(z)_{k-1},\qquad
 D_k=\mathbb E_+T_d(g_k)-\mathbb E_-T_d(g_k).
\]
In all sums below take ordered distinct \(j_0,\ldots,j_{k-1}\in[1,H]\)
and put \(h_i=j_i-j_0\). The distinguished site has \(h_0=0\).
Use the interior \(I=(H,X-H]\), so all sites \(n+h_i\) lie in
\([1,X]\). Write \(\epsilon(n)=1\) if the odd part of \(n\) is
\(1\bmod4\), and zero otherwise.

Let \(\mathcal I\) consist of integers supported on inert primes,
including 1. Put \(f(a)=(-1)^{\Omega(a)}\) on \(\mathcal I\), zero elsewhere.
Write \(\omega_P(a),\omega_Q(a)\) for the numbers of distinct **inert**
prime divisors in the respective bands. Set
\[
 \beta(a)=1-\frac{\omega_P(a)\omega_Q(a)}{A_-}.
\]
Fix \(0<\delta<10^{-3}\). Multiply \(1-t\) by a smooth cutoff equal
to one for \(t\le1-2\delta\) and zero for \(t\ge1-\delta\), using
a fixed smooth transition rescaled to this interval. Write \(w(t)\)
for the result and \(W(a)=w(\log a/L)\).

**Proposition (signed divisor comparison).** Unconditionally,
\[
 D_k=
 \frac1X\sum_{\mathbf j}\sum_{n\in I}\epsilon(n)
    \sum_{a\mid n}\beta(a)f(a)W(a)
      \prod_{i=1}^{k-1}b(n+h_i)
    +O_\tau(\delta)+o_{X\to\infty}(1).                         \tag{D1}
\]
The error constant is independent of \(\delta\), with \(X\) tending
to infinity first. Thus only one progression sum is needed. The
coefficient counts the inert prime pairs dividing the **divisor**
rather than the integer. The sign can also be read on the cofactor. Indeed,
for \(\epsilon(n)=1,\ a\in\mathcal I,\ a\mid n\),
\(f(a)=2\epsilon(n/a)-1\).

There is a second version involving only CRT errors. For
\(\mathbf a\in\mathcal I^k\) put \(U=[a_0,\ldots,a_{k-1}]\)
and let \(c(\mathbf a,\mathbf h)\) indicate compatibility of
\(n\equiv-h_i\bmod a_i\) for all \(i\). Let \(d_2(\mathbf h)\)
be the joint Haar probability on \(\mathbb Z_2\) of
\(\epsilon(n+h_i)=1\) at all sites. Define
\[
 R_X(\mathbf a,\mathbf h)=
 \sum_{n\in I}\prod_{i=0}^{k-1}
       \epsilon(n+h_i)\mathbf1_{a_i\mid n+h_i}
   - |I|\frac{c(\mathbf a,\mathbf h)}U d_2(\mathbf h),
 \qquad
 E_k(\delta)=\frac1X\sum_{\mathbf j}
  \sum_{\substack{\mathbf a\in\mathcal I^k\\U>X/L^{20}}}
  \beta(a_0)R_X(\mathbf a,\mathbf h)\prod_i f(a_i)W(a_i).
\]
Then
\[
          D_k=E_k(\delta)+O_\tau(\delta)+o_{X\to\infty}(1).    \tag{D2}
\]
In particular each \(a_i\le X^{1-\delta}\), yet only joint moduli
above \(X/L^{20}\) remain. By the
[unconditional corrected test (12)–(13)](HEIMRATH_INERT_SHORT_INTERVALS.md#unconditional-tests-for-the-third-moment),
\[
 \lim_{\delta\downarrow0}\limsup_{X\to\infty}
     |E_3(\delta)+\tau E_2(\delta)|
       =\limsup_{X\to\infty}|M_3-\tau^3|.                      \tag{D3}
\]
The vanishing of this signed error is open.

### Simultaneous divisor replacement

We prove the estimate for \(d=1\) and for each inert product \(d\).
Set \(Y=X/d\), \(n=dm\in I\), \(N_0=m\), \(N_i=dm+h_i\) for \(i>0\),
\(d_0=d,\ d_i=1\) for \(i>0\). In any subset of the slots replace
\(b(N_i)\) by
\[
             B_i=\epsilon(N_i)\sum_{a\mid N_i} f(a)W(d_i a).
\]
Write \(\Delta=\prod_{i<j}|h_i-h_j|\) and
\(J(t)=\prod_{p\mid t}(1+C/p)\) with a sufficiently large absolute
constant \(C\). The sum over these \(m\) of the absolute change in
the product is
\[
          \ll \delta Y\rho^k J(\Delta)+o(Y\rho^k)              \tag{D4}
\]
uniformly in \(d,\mathbf j\). The mixed bound matters because each
replacing expression can have either sign.

Let \(C_i\) be the full inert part of \(N_i\). When \(\epsilon(N_i)=1\),
\(\Omega(C_i)\) is even. Pairing \(a\) with \(C_i/a\) and using
\(\sum_{a\mid C_i}f(a)=b(N_i)\) gives the uncut affine expression
\[
 \epsilon(N_i)\sum_{a\mid C_i}f(a)
    \left(1-\frac{\log(d_i a)}L\right)
  =b(N_i)\left(1-\frac{\log d_i}L-\frac{\log C_i}{2L}\right).
\]
On \(b(N_i)=1\) the part \(C_i\) is a square. The case \(C_i>X^\delta\)
therefore occurs for at most \(O(X^{1-\delta/2})\) choices per slot,
by summing over square divisors \(q^2\) with \(q>X^{\delta/2}\).
Even multiplied by fixed powers of divisor functions this costs
\(o(Y\rho^k)\), since \(d=X^{o(1)}\). Elsewhere the affine error is
\(O(\delta)b(N_i)\) for large \(X\).

For the cutoff error put \(V=w-(1-t)\). On \([0,1]\) its supremum,
first and second derivative bounds are \(O(\delta),O(1),O(1/\delta)\).
At a slot with this error mark the first two inert primes \(p\le Z=X^\delta\)
with \(v_p(N_i)=1\), or all such primes if fewer. Denote the marked
set by \(P_i\). Group the divisors of \(C_i\) by their part outside
\(P_i\). In each group the alternating sum is a difference of order
\(|P_i|\) with steps \(\log p/L\). It vanishes unless the largest
divisor \(a\) in the group satisfies \(d_i a>X^{1-2\delta}\), and
its absolute value is at most
\[
                O\left(\delta\prod_{p\in P_i}
                         \frac{\log p}{\delta L}\right).
\]
Each surviving group thus supplies a distinct complementary factor
\(u_i=N_i/a\le X^{2\delta}\) coprime to every marked prime.

It remains to bound products with cutoff errors on a set \(S\) of
slots, retaining \(b\) on the other slots. For \(i\in S\) put
\(y_i=\max P_i\) if there are two marks, \(y_i=Z\) otherwise. Then
\[
 M_i=u_i\prod_{p\in P_i}p
       \prod_{\substack{q\le y_i\ {\rm inert}\\ q\notin P_i,\ q\parallel u_i}}q
       \ \mid\ N_i,\qquad M_i\le X^{6\delta}.
\]
Indeed each indicated unmarked prime must occur at least twice in
\(N_i\). Set \(M_i=1\) outside \(S\).

Fix the marks and \(u_i\). The divisibilities give at most one progression
modulo \(M=[M_0,\ldots,M_{k-1}]\), since any prime of \(d\) exceeds
\(H\) and cannot divide \(N_i\) for \(i>0\). At primes outside
\(dM\Delta\) and larger than 10 all roots are distinct and the slopes
in the progression are units. For \(i\in S\), \(N_i/M_i\) is inert-supported,
so exclude split divisors up to \(X^{1/1000}\) and inert valuation one
through \(y_i\). All marked primes are in \(M\), so any inert
prime still tested through \(y_i\) is unmarked and cannot occur
exactly once. At other slots exclude inert valuation one through
\(X^{1/1000}\). The [prime-square upper sieve](AVERAGED_GAUSSIAN_NORM_TRIPLES.md#a-uniform-upper-sieve-for-the-window)
gives the bound
\[
 \ll \frac{Y}{M}\rho^k J(M)J(\Delta)
                   \prod_{i\in S}(\log y_i)^{-1/2}+X^{1/40}.
\]
Indeed each prime excludes at most \(k p\) classes modulo \(p^2\),
with fractions \(1/p\) or \((p-1)/p^2\) per active slot. Mertens in the
two classes gives the displayed powers, and omitting primes of \(d\)
costs a bounded factor. At divisor level \(X^{1/100}\) the same
[Richert Theorem 11.7](sources/richert-sieve-methods-1976.pdf)
remainder is bounded by \(\sum_{r\le X^{1/100}}(3k)^{\omega(r)}r\).
There are at most \(O(X^{12\delta})\) choices of marks and complements.
This includes the ordinary all-\(b\) bound when \(S\) is empty.

For fixed marks, summing over the \(u_i\) on compatible progressions gives
\[
 \sum_{\mathbf u}\frac{J(M)}{M}
 \ll J(\Delta)\prod_{p\in\bigcup_i P_i}\frac1p
                    \prod_{i\in S}\frac{\delta L}{\sqrt{\log y_i}} .
\]
To see this, allow unrestricted exponents at primes through \(X^{2\delta}\).
Outside the marks and \(\Delta\), at most one \(M_i\) is divisible by a
given prime. The local factor is \(1+O(p^{-2})\) plus \(1/p\) for
each \(i\in S\) except when \(p\) is inert and \(p\le y_i\), since then
exponent one in \(u_i\) forces exponent two in \(M_i\).
Their product is bounded by the displayed slot factors by Mertens.
At a prime of \(\Delta\) the factor is \(1+O(1/p)\), and at a marked
prime it is \(O(1/p)\), counting that prime just once. Both follow
by summing \(O((1+j)^k)p^{-j}\) over positive maximal exponents \(j\).

After taking out \(\delta^{|S|}\), the two factors from \(y_i\) and the
difference weights combine to give one for empty \(P_i\) and
\(\log(\min P_i)/\log Z\) otherwise. Sum over the finitely many
equality patterns among marks. A distinct mark that is never a
minimum has a smaller partner \(r\) that is a minimum, so summing
its reciprocal costs \(O(1+\log(\log Z/\log r))\).
At most three such costs occur. The sum over each distinct minimum
is bounded since
\[
 \sum_{r\le Z\ {\rm prime}}\frac{\log r}{r\log Z}
       (1+\log(\log Z/\log r))^3\ll1
\]
by grouping \(\log r\) dyadically. This proves the mixed bound
\(O(\delta^{|S|}Y\rho^k J(\Delta)^2)+o(Y\rho^k)\). Enlarging \(C\)
absorbs the square of \(J\). Expanding the differences proves (D4).

### Combining the two prime laws

On the split side replace the average by \(T_1(g_k)+o(1)\) using
[the split mean square (3)](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#two-families-of-multipliers).
Removing \(dm\notin I\) costs \(o(1)\) even by the trivial bound.
Apply (D4) at the anchor only, or at all slots. After division by \(Y\)
and summing over \(\mathbf j\), the error is \(O_\tau(\delta)+o(1)\)
by the [bounded mean of the collision factors](AVERAGED_GAUSSIAN_NORM_TRIPLES.md#a-uniform-upper-sieve-for-the-window),
whose divisor expansion works for any fixed \(C\).

On the inert side set \(n=dm\) and \(a_0=d a\) in the anchor expansion.
Then \(f(a_0)=f(a)\), \(\epsilon(n)=\epsilon(m)\), and the cutoff is
\(W(a_0)\). Conversely every \(d\in\mathcal D_-\) dividing \(a_0\mid n\)
gives exactly one such pair. The factor \(d\) in \(T_d\) cancels the
reciprocal sampling weight. There are exactly
\(\omega_P(a_0)\omega_Q(a_0)\) choices, even with repeated prime
factors in \(a_0\). This proves (D1). Replacing all slots gives the
same formula with the full divisor expansion of the neighbours.

### Cancellation of the CRT main term

For \(r\ge1\) set \(S(r)=\sum_{a\ge1} f(a)W(ra)/a\).
We need only
\[
              |S(r)|\ll\rho,\qquad
              |S(dr)-S(r)|\ll \log d/L .
\]
Indeed \(\sum_{a\le u}f(a)/a=O(1/\sqrt{\log(2u)})\) by summing
\(\sum_{a\mid n}f(a)=b(n)\), using Landau's estimate and the
floor error \(u^{-1}\#(\mathcal I\cap[1,u])\). The latter has the
same bound by the upper sieve excluding split divisors.
Partial summation gives the first assertion by \(\|w'\|_\infty\ll1\)
and the second by \(\int_0^\infty|w''|\ll1\), applied to the
difference of two translates.

For fixed \(\mathbf h\) consider the odd CRT main sum with
\(\beta\) replaced by 1. Its local series at an inert prime \(p\) is
\[
 D_p(\mathbf z)=\sum_{\mathbf e\ge0}
       c(p^{\mathbf e},\mathbf h)
       \frac{(-1)^{\sum e_i}\mathbf z^{\mathbf e}}{p^{\max e_i}},
 \qquad
 B_p(\mathbf z)=D_p(\mathbf z)\prod_i(1+z_i/p).
\]
The nonconstant coefficients of \(B_p\) have absolute sum
\(O(p^{-2}+\mathbf1_{p\mid\Delta}/p)\). The degree-one terms cancel.
For maximal exponent at least two sum \(O((1+j)^k)p^{-j}\);
simultaneous positive exponents require a collision. Thus the product
of the \(B_p\) has coefficients \(b_{\mathbf r}^*\) of total absolute
sum \(O(J(\Delta))\), indexed by tuples of integers via prime exponents.
Expanding the removed geometric series gives the main sum exactly as
\(\sum_{\mathbf r}b_{\mathbf r}^*\prod_i S(r_i)\).

For the part subtracted by \(\beta\), fix \(d\in\mathcal D_-\)
and restrict \(d\mid a_0\). Write \(a_0=d a\), extracting \(1/d\)
from the CRT density since primes of \(d\) exceed \(H\) and force
the other divisors to be units there. The two signs cancel. The same
formula now uses \(S(dr_0)\) in place of \(S(r_0)\) and replaces
\(D_p\) at \(p\mid d\) by \((1+z_0/p)^{-1}\). The change in the
coefficient array has absolute sum
\(O(J(\Delta)\sum_{p\mid d}1/p)\) by the same local estimates.
Hence averaging with weights \(1/(dA_-)\) and subtracting leaves
\[
 \ll J(\Delta)\rho^k
     \max_{d\in\mathcal D_-}
       \left(\frac{\log d}{L\rho}+\sum_{p\mid d}\frac1p\right)
       =o(J(\Delta)\rho^k).
\]
The dyadic factor is common and bounded by one. Summing the shifts
therefore gives \(o(1)\) after normalization.

Finally \(R_X\ll L^k\) by fixing the dyadic valuations through
\(\lceil\log_2(2X)\rceil\). Each tuple prescribes at most one CRT
class and the omitted Haar tail costs \(O(1)\) after multiplying by
\(|I|\). For \(U\le X/L^{20}\) use \(|\beta|\ll L^2\) and
\[
 \sum_{U\le T}\tau_2(U)^3\le\sum_{U\le T}\tau_8(U)
             \ll T(1+\log T)^7 ,
\]
where \(\tau_j\) counts ordered factorizations into \(j\) factors.
The inequality follows prime by prime, and the bound by summing
seven harmonic factors. This bounds all tuples of divisors with
the specified least common multiple. Their normalized contribution
is \(O(H^k L^{k+2+7-20})=o(1)\), proving (D2).

### Removing all smooth anchor divisors in the large modulus error

The two arguments combine. Fix \(1-a<\beta<1\), put
\(z=\exp(L^\beta)\), and now take \(\delta=L^{-1/2}\).
Let \(E_k^*\) be \(E_k(\delta)\) with the further restriction
that **some prime dividing \(a_0\) exceeds \(z\)**. Then
\[
 D_k=E_k^*+o(1),\qquad M_3-\tau^3=E_3^*+\tau E_2^*+o(1).          \tag{D5}
\]
The same restriction can be made in (D1) with error \(o(1)\).
In particular the remaining signed test has \(a_i\le X e^{-\sqrt L}\)
at every site, a large prime at the anchor, and joint modulus
\(>X/L^{20}\) after expansion of the neighbours.

First, (D4) is uniform for this choice of \(\delta\). All the
sieve and mark sums above have absolute constants, with
\(\log Z=\sqrt L\) and \(\log d=o(\sqrt L)\). For the large-square
exception use Cauchy–Schwarz in place of a pointwise divisor bound.
For each fixed positive integer \(j\) and any slot,
\[
                 \sum_m \tau_2(N_i)^j\ll_j Y L^{O_j(1)}
\]
on the summation interval. Indeed \(\tau_2^j\le\tau_{2^j}\)
prime by prime, since the increments of \(j\) exponents from 0
to the prime exponent can be grouped by which subset increments at
each step. For \(r=2^j\), leave out a largest factor in a factorization
into \(r\) parts. The product \(q\) of the others is at most
\(X^{1-1/r}<Y\) eventually. Divisibility by \(q\) imposes one
progression or is impossible, so costs \(O(Y/q)\). Summing over
the other factors gives the bound. The exceptional proportion
\(O(d e^{-\sqrt L/2})\) therefore suffices even with all divisor
weights. The other errors in (D4) apart from the displayed
\(O(\delta)\) factor save more than any logarithmic power.

Second, (R7) holds also with \(T_1^{(z)}\) in place of the split
average. In the proof just take \(F_+(m)=b_z(m)\). Its conditional
mean is unchanged and the same bounds hold for each moment in (R8).
It follows that the difference between the \(d=1\) and inert laws
on the truncated cofactor is \(o(1)\).

We can expand this latter difference exactly as in (D1) and (D2)
up to \(o(1)\), restricting the anchor divisor before folding to
have only primes \(\le z\). Here are the details of the replacement.
Write \(C_z\) for the part of \(m\) supported on inert primes at most
\(z\), and set \(c_*=1-\beta\). Outside a set of relative size
\(O(\exp(-L^{c_*/4}))\) we have
\[
                  \log C_z\le L^{\beta+c_*/4}.
\]
Indeed the average of \(C_z^{1/\log z}\) is bounded by the Euler
product with local factors
\(1+\sum_{j\ge1}(p^{j/\log z}-p^{(j-1)/\log z})/p^j\),
by expanding in divisors of \(m\). Its logarithm is
\(O(\sum_{p\le z}(\log p)/(p\log z))=O(1)\).
The exceptional set costs less than any logarithmic power by
the divisor moments above.

On the remaining set the cutoff is affine at every \(da,\ a\mid C_z\).
The difference between
\(\epsilon(m)\sum_{a\mid C_z} f(a)W(da)\) and \(b_z(m)\)
vanishes if two or more valuations in \(C_z\) are odd. Each such
valuation kills the constant factor in the divisor sum, and each
summand of \(\log a\) depends on only one valuation. With no odd
valuation the affine identity used for (D4) applies. With a single
odd valuation \(v_p(m)=2j+1\), the absolute alternating sum of
the logarithms is \((j+1)\log p\), by pairing consecutive powers.
Thus the error is at most
\[
 O(L^{-3c_*/4})\mathbf1_{\text{at most one odd valuation in }C_z}.
\]

In the mixed estimate (D4), replacing the actual anchor condition by
this last indicator in a product of absolute neighbour bounds costs
at most \(O((1+\log L)V_z/\rho)\) as a factor in the upper bound.
To check this, at the anchor sieve only through \(z\), changing its
density from order \(\rho\) to order \(V_z\). Allow one exceptional
inert prime \(\ell\le z\) by requiring \(\ell\mid m\) and omitting
the test at \(\ell\). For \(\ell\nmid\Delta\), no neighbour modulus
\(M_i\) can be divisible by \(\ell\) on this progression, as
\(N_i\equiv h_i\bmod\ell\). We gain \(1/\ell\) in the progression
density, with bounded local loss. For \(\ell\mid\Delta\) omit the
test without requiring divisibility. There are \(O(1+\log L)\)
such divisors that are prime. The sum of the other reciprocals is
\(O(1+\log L)\), and \(z=X^{o(1)}\) extra remainders are harmless.
The estimates for the marks and complements of the neighbours
are unchanged. For the anchor condition \(b_z(m)=1\) alone there is
no exceptional prime, so only \(O(V_z/\rho)\) is needed.

Consequently, after normalization and summation over the shifts,
replacing neighbours while retaining \(b_z\) costs
\(O_\tau(\delta V_z/\rho)+o(1)\), and then replacing the anchor costs
\(O_\tau(L^{-3c_*/4}(1+\log L)V_z/\rho)+o(1)\).
Both tend to zero since \(V_z/\rho\asymp L^{c_*/2}\).
All primes of \(d\) are below \(z\), so folding restricts exactly
\(a_0\) to be \(z\)-smooth. This proves that the smooth part of
(D1) and of its fully expanded version contributes \(o(1)\).

Finally the CRT main sum for that smooth part still cancels. In
\(D_p\) force \(e_0=0\) at \(p>z\) and omit the corresponding
factor \(1+z_0/p\) in \(B_p\). At the anchor replace \(S\) by its
smooth restriction \(S_z\). The partial sums of \(f(a)/a\) over
smooth \(a\) are \(O(1)\) since the corresponding divisor sum is
between zero and one and the normalized floor error is at most one.
Hence \(|S_z(r)|\ll1\) and
\(|S_z(dr)-S_z(r)|\ll\log d/L\) by the same partial summation.
The resulting bound is
\[
 \ll J(\Delta)\rho^{k-1}\max_d
          \left(\frac{\log d}{L}+\sum_{p\mid d}\frac1p\right)
       =o(J(\Delta)\rho^k).
\]
The small joint moduli have the same absolute error bound as before.
Subtracting the smooth part proves (D5). No estimate here forces the
remaining signed errors to vanish.
