# Changing the origin of the second Selmer pairing

For the 431 graph there is a way to randomise the entire table of
second pairings by arithmetic. Mark a uniformly chosen prime factor
of a typical squarefree product. Look at **all subproducts containing
that factor**, using the other factors in random order. Even if the
marked prime is revealed, the table is asymptotically a uniform
quadratic polynomial with its constant term prescribed. No hypothesis
on short character sums is needed.

At the original origin there is a different unconditional result.
Allow products of primes as a basis of squareclasses. The full
quadratic form in a uniform basis has the uniform law up to vanishing
total variation. This gives the limiting fluctuations of the largest
dimension surviving to 8-Selmer, including the last one-dimensional
ambiguity beyond the rank of the polar matrix.

The [extension to both first colours](#removing-the-first-bit-restriction)
uses a shared pivot. It also gives the law of the number of rank-zero
twists with exact two-primary group of type \((4,4)\) in one cube.

Neither operation is a permutation alone at the original origin.
The [odd prime averages](HECKE_SHUFFLED_GRAPH.md#what-information-is-missing)
in that problem remain unevaluated. The
[original-coordinate test](#what-remains-at-the-original-origin)
separates the marginal from the row correlations. The
[small-divisor reduction](#a-reduction-to-signed-sums-over-all-ideals)
isolates the cancellation needed for each.

## One quadratic polynomial

Use \(A=[1,-1,1,-9,-8]^{(-17447)}\) and the
[opposite plane](HECKE_PRIME_PAIRING.md#the-graph-of-two-prime-twists).
The eligible set \(\mathcal P\) consists of primes \(1\bmod8\) which
are nonzero squares at \(431,73,79,239,743\), with \(x^3-x-8\)
irreducible modulo the prime and first pairing zero on that plane.
Its prime density is \(1/384\). The empty product and every subproduct
have the same two-Selmer plane surviving to four-Selmer. For such a
product \(m\), write \(B_2(m)\) for its second alternating bit.
A zero means survival to eight-Selmer. A one gives rank zero and exact
two-primary Tate–Shafarevich group \((\mathbb Z/4)^2\).

Let \(n\le X\) be uniform among squarefree products of \(k\) eligible
primes, put \(L=\log\log X\), and take \(k\to\infty\), \(k\le C_0 L\)
for any fixed \(C_0>0\). Logarithms are natural. This includes the
typical conductor range by the [product count](HECKE_GROWING_PAIRINGS.md#typical-conductors-and-the-meaning-of-a-cube).
Uniformly permute the factors \(p_i\). For any eligible prime \(p\)
and distinct pair \(p,q\) write
\[
 t_p=B_2(p),\qquad e_{pq}=B_2(pq),\qquad M_{pq}=e_{pq}+t_p+t_q.
\]
Extend \(M\) by zero on the diagonal. By the
[quadratic identity (Q)](HECKE_PRIME_PAIRING.md#reciprocity-on-all-subproducts)
the function on the cube is
\[
 Q(x)=B_2\Big(\prod_{x_i=1}p_i\Big)
      =\sum_i t_{p_i}x_i+\sum_{i<j} M_{p_i p_j}x_i x_j .
 \tag{1}
\]
Its polar matrix is \(M\). If a further eligible prime \(a\nmid n\)
is required in every subproduct, the function becomes
\[
 Q_a(x)=B_2\Big(a\prod_{x_i=1}p_i\Big)
       = t_a + \sum_i (e_{ap_i}+t_a)x_i
                    +\sum_{i<j}M_{p_i p_j}x_i x_j.             \tag{2}
\]
These are products in the original prime population. There is no
extra restriction \((p_i/a)=1\). The identity at a three-cycle prime
uses vanishing of local first cohomology and allows either symbol.
In particular we do not claim a sampling theorem for primes subject
to that extra restriction.

Let \(U_k\) denote a polynomial with independent fair bits on the
\(k+\binom{k}{2}\) nonconstant squarefree monomials of degree at most
two and with zero constant. All comparisons below are in total
variation. For joint laws with auxiliary data the reference uses
their actual law and a fresh independent polynomial or matrix.

**Theorem (One marked prime in conductor order).**
Sample \(k+1\) eligible factors with product at most \(X\) instead,
mark a uniformly chosen factor \(a\), and permute the remaining \(k\).
Then
\[
 d_{\rm TV}\big(\mathcal L(a,Q_a+t_a),\mathcal L(a,U_k)\big)=o(1).
 \tag{3}
\]
One may also reveal the unordered set of the remaining factors up
to \(Y=\exp(D_*(\log k)^2)\) for sufficiently large fixed \(D_*\),
without their positions in the permutation. In particular the
single and double evaluations \(B_2(ap_i),B_2(ap_i p_j)\) are
jointly within \(o(1)\) of independent fair bits, even given
\(a\) in averaged total variation. The other evaluations follow
by interpolation. The conclusion
holds also without fixing the number of factors, at the observed
size. All the subproducts used have twist conductor at most
\(N(A)X^2\).

**Theorem (The original polar matrix).**
In the \(k\)-factor sample the randomly permuted \(M\) is within
\(o(1)\) of a uniform alternating matrix. This still holds jointly
with the unordered set of primes up to \(Y\) as in (3).
In particular the polar graph itself has the uniform limit
without switching coins. Its entries are the sums of three actual
second pairings. The original edges \(e_{pq}\) alone have a
different testing problem.

We prove the two assertions together. Later we quantify the number
of exceptional choices from a much smaller list of marked primes,
and return to \(Q\) at its original origin.

## Revealing the mark without revealing its incident edges

Write \(\lambda=\log k\) and call the factors up to \(Y\) the core
\(C\), of size \(m\). We may restrict to
\(m\le h=\lceil(4C_0+3)\log\lambda\rceil\) at cost \(o(1)\),
by the [distinguished-prime model](HECKE_SHUFFLED_GRAPH.md#a-distinguished-prime).
This is a restriction on the sample. No core vertex is deleted.
In the marked sample the chance the mark belongs to the core is
\(o(1)\), and \(a>\sqrt X\) has probability at most \(1/(k+1)\).

In the original sample we can replace every polar entry between
two outside primes by a fresh fair bit, independently of the
other polar entries and core identities, with error \(o(1)\).
This is the [cutoff row replacement](HECKE_SHUFFLED_GRAPH.md#random-edges-away-from-the-core)
with the individual bits retained, followed by (1).

In the marked sample we can simultaneously replace

* all \(M_{pq}\) with \(p,q>Y\) different from \(a\), and
* all \(e_{aq}\) for \(q>Y\) different from \(a\),

keeping \(a\), the core identities, the polar entries touching
the core and the marks on the core. Keeping the **value** of \(a\)
requires a separate argument. The replacement does not keep the
numerical values of the other outside primes.

Order the \(k+1\) factors by size and fix the position of the
mark. Use the [row expansion and box estimate (5)](HECKE_GROWING_PAIRINGS.md#the-saving-in-a-box)
on the remaining rows in decreasing order of their larger endpoint
\(q\). Put the bit \(e_{aq}\) in row \(q\), even if \(a>q\).
Also expand on the retained polar entries from the core to \(q\).
Terms using only retained bits cancel. For a test bounded by one,
each Walsh coefficient is bounded by one.

If a term uses an outside polar entry, choose the largest smaller
endpoint \(p\) used in that row. Freeze the other primes including
\(a\). The coefficient comes from earlier rows and can depend on
\(p\), but no longer on \(q\). The other factors in this row are
weights in \(q\), including a possible \(e_{aq}\). The extra
\(t_p,t_q\) are separate weights. Thus (5) there applies. There
are at most \(2^{i+1}\) terms for \(p\) in position \(i\) of the
full tuple. As in that proof we may impose
\(\log p_i\ge D_0(i+2\log(k+2))^2\) at \(i>\lambda\) with
error \(o(1)\) by (4) there. For earlier outside positions use
\(p_i>Y\), increasing \(D_*\).

Otherwise the term uses \(e_{aq}\) and possibly core entries
only. Freeze all primes except **\(a,q\)**. The entire dependence
of the coefficient on the revealed mark and on earlier rows is
a bounded weight in \(a\). The core factors are a bounded weight
in \(q\). There are at most \(2^h\) such terms. Apply the same
estimate with smaller endpoint at least \(Y\). In both cases the
core cut, order, size bounds and product cut give interval tests
on the free primes. One can first split by the core size, costing
at most \(h+1\). The two-position trivial mass is \(O_{C_0}(k^2)\)
in units of the tuple count. Summing rows and positions costs
a further polynomial in \(k\), absorbed by the exponential saving
in \(i+\lambda\) in the first case and in \(\lambda\) in the second.
The constants \(D_0,D_*\) can be taken sufficiently large in that
order. Averaging over the mark position gives the replacement
with the mark value still observed. We now forget its position.

## Why the core does not select a polar graph

The crucial column at an outside prime \(q\) consists of
\[
                  M_{pq}=D_p(q)+t_p,\quad p\in C,\qquad
                  D_p(q)=B_2(pq)+B_2(q).
\]
Every nonconstant character of this column is Frobenian, including
an **odd** product. We give the estimates needed both here and
for the short list of marks below.

Put \(W=\exp(\exp(\lambda^2))\). For a nonempty set \(J\) of
at most \(2h+2\) eligible primes \(\le Y\), the signed product
\[
                 \chi_J(q)=(-1)^{\sum_{p\in J} D_p(q)}
\]
has mean \(O(\exp(-\tfrac12\exp(\lambda^2/4)))\) on eligible
harmonic primes in \((W,X]\), and also on eligible primes
\(\le R\) with weights \(\log q\) for any \(R\ge W^2\).
In the latter statement assign arbitrary bounded signs at
coincidences. Indeed each [comparison with 1](HECKE_PRIME_PAIRING.md#what-the-difference-law-implies-for-one-moving-prime)
uses a bounded-degree extension with log discriminant
\(O(1+\log p)\). The double commutator from inertia at any one
endpoint flips just its character and fixes the other fields
and eligibility. The compositum has degree and log discriminant
bounded by a fixed power of \(\lambda\). Apply the
[paired class estimate](HECKE_GROWING_PAIRINGS.md#removing-the-individual-bits)
above \(W\). The same central commutator cancels the exceptional
zero, with no parity requirement on the number of comparisons
with 1. Partial summation gives the two estimates, since the
range below \(W\) in the log-weighted sum costs \(O(W/R)\)
after normalisation.

In particular, at one independent harmonic draw in \((Y,X']\)
for \(\sqrt X\le X'\le X\), every nonconstant column mean is
\(O((1+\lambda^2)/L)\), by discarding the initial harmonic mass
up to \(W\). The same holds with upper limit
\(Z=(X')^{1/k^4}\), as \(\log\log Z=\log\log X'-4\lambda\).
By Walsh orthogonality the chi-square distance to uniform is at
most \(2^h O((1+\lambda^2)^2/L^2)\). Even the product of \(k\)
independent such columns has distance \(o(1)\) in total variation,
since its chi-square distance is bounded by
\(\exp(O(k2^h(1+\lambda^2)^2/L^2))-1=o(1)\).


### The product cutoff

For the unmarked sample take \(X'=X\). After the marked replacement
we can condition on the revealed \(Y<a\le\sqrt X\). The other
primes have exactly the \(k\)-factor law with \(X'=X/a\), omitting
\(a\). This is a statement about the retained data, after integrating
out the replacement coins. For \(a\le\sqrt{X'}\), dropping this omission costs
\(O_{C_0}(1/a)\) by (3) of the product count. For \(a>\sqrt{X'}\)
instead use at most \(X'/a\) products and (2) there, giving
\(o(1)\) uniformly. In either range we can give arbitrary
column values at coincidences.

We detail the passage to independent columns. In particular it would
be unsafe to ignore an arbitrary final column if it could enforce a
parity condition on the histogram of all the others. Apply the
[distinguished-prime model](HECKE_SHUFFLED_GRAPH.md#a-distinguished-prime)
at \(X'\). Draw \(k-1\) independent harmonic primes conditioned
on distinctness and \(v=\sum\log p/\log X'<1\). Complete their
product \(d\) by a log-weighted prime up to \(R=X'/d\).
The model costs \(o(1)\), and \(R\ge W^2\) except with probability
\(o(1)\) by the boundary estimate for \(v\). The last column can
therefore be replaced by an independent uniform column, using the
log-weighted estimate above, even given **all** the draws. Excluding
the draws and primes up to \(Y\) from this last distribution costs
\(o(1)\) by their total log weight.

In the first \(k-1\) draws distinguish leaders \(>Z\), core primes
and middle primes in \((Y,Z]\). Ignore collisions outside the core
and test \(v<1\) using only the leaders. These changes cost \(o(1)\)
by the same model, uniformly for the cutoffs here. The conditioning
probability stays bounded below. Given the identities of the core
and leaders and the category counts, the middle draws are independent.
The column estimate makes their columns independent fair bits up
to \(o(1)\). There are \(O_{C_0}(\lambda)\) leaders with high
probability.

After permuting the outside positions, even arbitrary fixed columns
at these leaders disappear in total variation. Indeed in \(N=k-m\)
iid uniform columns on \(b=2^m\) letters, prescribe \(l=O(\lambda)\)
letters at a uniform injection of positions. Two independent
injections meeting in \(s\) positions have joint likelihood moment
at most \(b^s\), and the chance of at least \(s\) meetings is at
most \((2l^2/N)^s\). The second moment is at most
\(1+\sum_{s\ge1}(2bl^2/N)^s=1+o(1)\).
This works for any mixture of prescribed letters independent of the
fresh uniform columns. The preceding completion step ensures this
independence. Thus **all** the cross entries are fair up to \(o(1)\)
even keeping the identities of the core and its injection. This
conclusion includes any additional independent fair linear marks
already supplied by row replacement.

Only a prescribed internal graph and possibly linear marks on a
uniform injection of \(m\) vertices remain. The same overlap
calculation now costs \(2^{s+\binom s2}\) at \(s\) meetings,
against probability at most \((2h^2/k)^s\). Its sum for \(s\ge1\)
is \(o(1)\). Forgetting the injection proves both theorems.
In (3) the evaluations at singletons and pairs are invertible
affine coordinates for the nonconstant coefficients given \(a\).
Averaging at the observed size gives the variable-size assertion.

## How small can the list of marks be?

**Theorem (Exceptional arithmetic translations).**
Take the original \(k\)-factor sample up to \(X\). For each
\(a\in\mathcal P\) up to \(Y\) use the sample conditional on
\(a\nmid n\). Let \(d_a\) be the total variation distance of
\(Q_a+t_a\) in random prime order from \(U_k\). For each fixed
\(\epsilon>0\),
\[
 \#\{a\in\mathcal P:a\le Y,\ d_a>\epsilon\}=O_{\epsilon,C_0,D_*}(k).
 \tag{4}
\]
If we ask only about the graph with edges \(B_2(ap_i p_j)\),
and \(k\le L/20\), the bound improves to
\(O_{\epsilon,D_*}(k/\log k)\).

Thus any lists of marks with size divided by \(k\)
tending to infinity give (3) when sampled uniformly, with \(X\)
now the cutoff on the unmarked part. For just the graph one can
use **any** list of size \(\gg k\) in the sharper range. For example
eligible primes up to \(k\log k\) suffice for the graph by the
fixed-field prime theorem. This does not select a fixed prime
that works for all \(X\).

**Proof.** Write \(\tau(q)=(-1)^{t_q}\). For a set \(B\) of
at most \(h+1\) eligible primes up to \(Y\) put
\[
           u_B=\mathbb E_q\,\tau(q)\chi_B(q).
\]
Here \(q\) is harmonic on \((W,X]\), harmonic on \((W,Z]\)
with \(X'=X\), or log-weighted up to any \(R\ge W^2\).
Use the same measure for every \(B\). For the last measure give
the \(D_p\) arbitrary values at coincidences. The estimates for
\(\chi_{B\triangle B'}\) show that the Gram matrix of
\(\tau\chi_B\) has norm \(1+o(1)\) uniformly. Indeed there are
at most \(\exp(O_{D_*}(\lambda^2\log\lambda))\) entries per row
and the off-diagonal bound beats this number. By taking inner
products with the constant function,
\[
                         \sum_B |u_B|^2\le 1+o(1).             \tag{5}
\]
There is no assertion of cancellation for any one \(u_B\).

The product count and distinguished-prime model still hold
uniformly on excluding one \(a\le Y\). The exclusion has probability
bounded below by the lower product construction, omitting that
prime from the draws. In the core model the independent inclusion
probabilities are \(\rho/(p+\rho)\) with
\(\rho=(k-1)/\sum_{p\le X,\,p\in\mathcal P}1/p\),
conditioned on omitting \(a\), up to \(o(1)\) in total variation.
These are bounded by some \(\alpha<1\) depending only on \(C_0\).
For a core avoiding \(a\), form the energy
\[
                     H_a(C)=\sum_{J\subseteq C}|u_{J\cup\{a\}}|^2 .
\]
Use zero for cores larger than \(h\). For the independent core
laws \(\pi_a\) the key bound is
\[
 \sum_a \mathbb E_{\pi_a} H_a(C)
 \le\sum_{B\ne\varnothing}|B|\alpha^{|B|-1}|u_B|^2=O_{C_0}(1).
 \tag{6}
\]
The weight counts each possible distinguished member of \(B\).
The other members must all have been sampled.

Consider the full polynomial. Average over **any** nonempty list of
\(M_0\) distinct such marks. The original outside polar replacement
still holds after exclusion, keeping the individual labels \(e_{aq}\)
by the finite-alphabet version of the row estimate. A column at \(q\)
now has the polar entries from the core and the one extra bit \(e_{aq}\).
Its characters involving this bit are precisely, up to fixed signs,
\(\tau(q)\chi_{J\cup\{a\}}(q)\). For the middle draws the chi-square
distance per column is at most
\[
         2H_a(C)+O\big(2^h(1+\lambda^2)^2/L^2\big)
\]
using \((W,Z]\) in (5) and paying for the omitted initial segment.
The product total variation cost is at most a constant times the
square root of the product of \(k\) and the one-column chi-square distance,
using the trivial bound one if the product exponent exceeds one.
We may compute this bounded cost in the independent core model.
By (6) and Cauchy–Schwarz its average is \(O(\sqrt{k/M_0})+o(1)\).

For the completion prime the upper cutoff \(R\) depends on the earlier draws.
Use the **same unconditioned list of draws for every mark**
before imposing distinctness, the product bound and exclusion of
\(a\). Their normalising probabilities are uniformly bounded below.
For each realised list with \(R\ge W^2\) and fixed core \(C\)
the sets \(J\cup\{a\}\), for \(a\notin C,\ J\subseteq C\), are
all different. Thus (5) bounds the sum of the completion energies
over those marks by \(1+o(1)\), regardless of the value of \(R\).
The invariant polar characters already have negligible means.
The completion cost averaged over marks is \(O(M_0^{-1/2})+o(1)\).
This order of averaging avoids a supremum over cutoffs inside (5).
The two overlap arguments apply with alphabet size \(2^{m+1}\)
and with the linear marks on the core prescribed.
Consequently
\[
                  M_0^{-1}\sum_{a\ {\rm on\ list}} d_a
                         \ll \sqrt{k/M_0}+o(1).
\]
Taking the list of exceptions proves (4).

For the graph alone (2) switches the original edges by \(D_a(p_i)\)
and adds the same constant \(t_a\) everywhere. Use the
[optimal hidden-row test](HECKE_SHUFFLED_GRAPH.md#the-population-and-a-test-using-only-the-graph).
Its proof applies uniformly to these switches. The switch factors
are separate prime weights in the row estimate, even column
characters are unchanged up to sign, and deleting the prime
\(a\le Y\) conditions only the core model as above. Odd shifts
for \(J\subseteq C\) are now \(\pm u_{J\cup\{a\}}\) using
\((W,X]\), up to \(O((1+\lambda^2)/L)\). Here take the smaller
core cap \(h_0=\lceil(\log\lambda)/8\rceil\) of that test.
If \(kH_a(C)\le\lambda/2\), the entire deterministic shift score
is at most \(\lambda/4+o(1)\). The variance of each Gaussian
term is at most \(\lambda/2+o(1)\). A union bound over
\(2^{h_0}\) tests gives crossing probability \(o(1)\).
Thus an exceptional mark has
\(\mathbb E_{\pi_a}H_a(C)\gg\epsilon\lambda/k\), uniformly for
large \(X\). Equation (6) proves the graph bound.


## At the original origin a sparse change of basis suffices

The preceding arithmetic translation has a counterpart that takes
place entirely inside the original \(k\)-dimensional cube. The cost
is that the new coordinates need not be primes. Start with the
uniformly permuted sample. Split its coordinates into
\(\lfloor k/l\rfloor\) consecutive blocks as equal as possible and
apply independent uniform invertible binary changes of basis within
the blocks. For \(l\asymp\log k\) the sizes are \(l,l+1\) for large
\(k\). Do not publish the change-of-basis matrices as part of the
observation. Every prime still occurs in the resulting basis, and
each direction uses at most \(l+1\) primes. Directions may overlap.

**Theorem (Uniform quadratic table in sparse coordinates).**
With \(l=\lceil(1+\eta)\log_2 k\rceil\) for any fixed \(\eta>0\),
the resulting polynomial is within \(o(1)\) of \(U_k\). The conclusion
also holds in a uniform basis of the whole space. In the typical
range \(k\le L/20\), it suffices to take any \(l\asymp\log k\)
such that
\[
                               2^l/(kl)\longrightarrow\infty .
 \tag{7}
\]
The same upper bounds hold if the individual \(t_p\)'s in (1)
are first replaced by arbitrary deterministic prime labels, leaving
the polar matrix unchanged. For this robust statement the scale
in (7) is sharp in order. With all singleton values set to zero,
if \(2^l/(kl)\to0\) for \(l\asymp\log k\), the distance tends to
one. This last assertion is a control using the actual polar matrix,
not a lower bound for the original singleton readings.

### How to erase prescribed linear coefficients

First consider \(d\) coordinates with specified singleton values,
all internal polar entries independent and fair, and a fixed
\(m\times d\) matrix \(B\) of pairings with external coordinates.
We may change basis by a uniform element of
\(H_B=\{g\in{\rm GL}_d(\mathbb F_2):Bg=B\}\).
Let \(r=\operatorname{rank} B\). The chi-square distance of the
resulting polynomial from \(U_d\) is at most
\[
 \sum_{s=1}^d \ \sum_{\substack{|S|=|T|=s}}
       \Pr_{g\in H_B}(gP_Sg^t=P_T),                         \tag{8}
\]
where \(P_S\) is the diagonal indicator matrix of \(S\).
Indeed the original density against the uniform quadratic law is
\(\prod_i(1+(-1)^{Q(e_i)+t_i})\). Expand the product, average
the density over bases and take its squared norm. Uniform forms
are invariant under invertible changes. Evaluation at \(v\) as
a linear functional of their coefficients has vector the upper
triangle of \(vv^t\), including the diagonal since \(v_i^2=v_i\).
Thus character orthogonality leaves just the displayed coincidences
with their signs. Rank forces equal sizes. The empty term accounts
for the mean, and omitting the other signs gives (8).

For a prescribed ordered independent \(s\)-tuple of columns the
probability of those images under \(H_B\) is at most
\(c^{-1}2^{-(d-r)s}\), where
\(c=\prod_{j\ge1}(1-2^{-j})>0\). In fact a uniform linear map
satisfying \(Bg=B\) has independent column increments in \(\ker B\).
It induces the identity on the quotient and is invertible with
probability at least \(c\) by restriction to the kernel.
In (8) the image columns span exactly the coordinate space of
\(T\), by taking images of the rank \(s\) matrices. In that space
the ordered columns form an orthonormal basis. There are at most
\(2^{s(s+1)/2}\) such choices by successive orthogonality.
Hence the contribution of rank \(s\) is at most
\[
         c^{-1} d^{2s}2^{-(d-r)s+s(s+1)/2}.
\]
For \(r=O(\log d)\) the sum at \(s\ge2\) is
\(O(d^5 2^{-2(d-r)})\). Indeed the exponent including \(2s\log_2 d\)
is convex, so its maximum is at \(2\) for large \(d\).
At rank one we have the sharper bound
\[
 c^{-1} 2^{r-d}\#\{(i,j):B_i=B_j\},                         \tag{9}
\]
where \(B_i\) are the columns. This uses the necessary equality
\(ge_i=e_j\).

### Applying the estimate without conditioning on unknown spin

Use the outside replacement for (1) **retaining the entire list of
singleton values**, the core, its positions and all polar entries
touching it. Only the core prime identities are kept. Replacement
is valid with arbitrary prime labels by the row proof. In a block
leave the core coordinates still and use (8) on its \(d\) outside
coordinates, with \(B\) the polar entries from the entire core.
This preliminary operation is absorbed by the final independent
uniform changes in the blocks, even when its subgroup depends on
the retained data. It preserves all the chosen cross entries.
The matrices between different outside blocks are independent
uniform rectangular matrices and remain so after conditioning
on these preliminary changes. Thus we can multiply the internal
chi-square factors \(1+\chi^2\) over the blocks.

Here \(m=O(\log\log k)\) and \(d\ge l-m\).
For \(l=\lceil(1+\eta)\log_2 k\rceil\), (8) and the trivial
pair count \(d^2\) in (9) give total chi-square bounds summed
over blocks of \(k^{-\eta+o(1)}\). Thus every outside singleton
value can be replaced by an independent fair bit, jointly with
the polar entries. This refers to the law **after** the preliminary
changes, before the final uniform ones.

For (7) use \(m\le h_0\) with high probability. The higher ranks
still contribute \(o(1)\) in total. The at most \(m\) blocks
meeting the core contribute at most \(O(m l^2 2^{2m-l})=o(1)\)
at rank one. On the other blocks we need only show that the
sum of (9) tends to zero **in probability**. It is a function
of the cross entries and positions alone. For this check we
can forget the old singleton values. The cross-entry calculation
above then permits a uniform \(m\)-row array at cost \(o(1)\)
in total variation. In that model the expected pair count per
block is \(d+d(d-1)2^{-m}\). As \(2^m=O((\log k)^{0.087})\),
the expected sum is \(O(kl/2^l)=o(1)\). Markov's inequality
transfers the probability estimate. Using total variation bounded
by one on the exceptional event proves the replacement. No
estimate on cross entries conditional on all singleton bits
has been assumed.

After replacing the outside linear coefficients, the only
prescriptions are those on the core and its cross entries.
Integrate out the old singleton labels. The cross-entry and
hidden-injection arguments following (3) now give \(U_k\)
up to \(o(1)\), even with prescribed individual bits on the
core. Final independent basis changes preserve the comparison.
A further uniform change on the entire space proves the
unrestricted basis assertion.

### Necessity for the zero-singleton control

Use the polar theorem to replace \(M\) by a uniform alternating
matrix. In each block of size \(d\), use the basis-invariant
sum \(\sum_{v\ne0}(-1)^{Q(v)}\) within that block. In the zero
control its mean is \(d\) and its variance at most \(2^d\).
Indeed supports of size at least two give different nonempty
sets of pairs and hence orthogonal characters. Under \(U_k\)
the mean is zero and the variance again at most \(2^d\).
The block sums are independent in each uniform matrix model.
Their total has means \(k\) and zero respectively and variance
\(O(k2^l/l)\). Testing at \(k/2\) proves the lower assertion.

## The exact size of a largest surviving subspace

Let \(D\) be the largest dimension of a linear subspace of
squareclasses all of whose elements survive to 8-Selmer on the
given plane. This is a question about **all** subproducts in
the subspace, without the disjoint-support requirement. Write
\(R=\dim\ker M\) and \(b=(k-R)/2\).

**Corollary (Fluctuations of the maximum).**
The joint law of \((R,D)\) differs in total variation by \(o(1)\)
from the following experiment. On \(r\ge0\) of parity \(k\) use
\[
 \Pr(R=r)=
 \frac{\prod_{i\ge1}(1-2^{1-2i})}
      {2^{r(r-1)/2}\prod_{i=1}^{r}(1-2^{-i})}.
 \tag{10}
\]
Given \(r\), take
\[
 \boxed{\quad D=(k+r)/2-1+\operatorname{Bernoulli}(2^{-r-1}).\quad}
 \tag{11}
\]
In particular \(D-k/2\) is tight with explicit parity-dependent
limits. For even \(k\) the probability of falling strictly below
\(k/2\) tends to half the infinite product in (10), approximately
\(0.20971\). For odd \(k\) the probability of attaining only
\(\lfloor k/2\rfloor\) tends to three halves of that product,
approximately \(0.62913\). In the sample with size unspecified
use the law at the observed size.

**Proof.** Both statistics are invariant under the basis change.
For \(U_k\), first choose the radical and then a nondegenerate
alternating form on the quotient. Counting ordered bases and
symplectic bases gives the exact mass in (10) with numerator
replaced by
\[
 \prod_{j=k-r+1}^k(1-2^{-j})\prod_{i=1}^{(k-r)/2}(1-2^{1-2i})
\]
for \(r\le k\), zero otherwise. Indeed the number of \(r\)-spaces
is \(\prod_{i=0}^{r-1}(2^k-2^i)/(2^r-2^i)\), and a symplectic
basis has \((2^{2b}-1)2^{2b-1}\) choices for the first pair before
passing to its orthogonal complement. Divide the number of ordinary
bases by this recursive symplectic count to count forms, then
divide the total by \(2^{\binom{k}{2}}\).
The summable bound \(c^{-1}2^{-r(r-1)/2}\) gives (10) in total
variation. This is the classical zero-diagonal matrix law of
[Fulman and Goldstein, §5, (24) and (27)](https://arxiv.org/pdf/1211.0504#page=18)
at two, expressed in terms of the full nullity.

Conditional on the polar form the refinement is uniform. On
the radical its linear restriction vanishes with probability
\(2^{-r}\). If nonzero, a zero subspace has dimension at most
\(r-1+b\) by projecting onto the symplectic quotient. This is
attained by lifting a Lagrangian and taking the kernel of the
linear restriction to its preimage.

If the restriction is zero, pass to the quotient. In symplectic
coordinates the form is \(\sum_{i=1}^b (x_i y_i+u_i x_i+v_i y_i)\)
with independent fair \(u_i,v_i\). Its sign sum is
\(2^b(-1)^{\sum u_i v_i}\). A positive sign gives maximal zero
dimension \(b\), a negative one \(b-1\). Indeed a nonzero zero
vector splits off a hyperbolic plane by choosing a partner pairing
to one and adding the zero vector to that partner if necessary.
The sign sum shows there is such a vector until dimension two,
where the negative case has none. Splitting along the first vector
of any putative maximal zero space also gives the upper bound in
the negative case. The positive sign has probability
\((1+2^{-b})/2\), including \(b=0\). Hence for finite \(k\)
the Bernoulli parameter is \(2^{-r-1}(1+2^{-b})\).
The correction vanishes in the limit, proving (11).


## Removing the first-bit restriction

Now take all admissible primes \(\mathcal U_0\) in the definition
above, omitting the first-pairing test. Put \(b_i=B_1(p_i)\).
The first bit is linear, so its zero space is
\(K=\{x:\sum b_i x_i=0\}\). By
[overlap reciprocity](HECKE_OVERLAPPING_CUBES.md#reciprocity-on-every-subspace),
\(B_2\) is quadratic on \(K\). We make no extension of \(B_2\)
to failed twists.

**Theorem (All first colours).**
For the uniform \(k\)-factor sample on \(\mathcal U_0\) with the
same growth assumptions, with probability \(1-o(1)\) there is a
prime of first bit one. Take the smallest such prime \(p\) as
pivot. In random order on the other positions, use the basis
\[
                        w_i=e_i+b_i e_p\qquad (p_i\ne p),     \tag{12}
\]
where \(e_i,e_p\) here denote coordinate vectors. Then the polar
matrix on \(K\) approaches uniform alternating in dimension \(k-1\).
The change of basis in blocks of size about
\((1+\eta)\log_2 k\) gives the full uniform quadratic law there,
and each new direction uses at most \(l+2\) primes including the
pivot. The joint law (10)–(11) holds with \(k\) replaced by \(k-1\).

There is also a marked version. In a sample of \(k+1\) factors
choose a uniform mark \(a\), choose the pivot among the remaining
factors, and require **both** inclusion of \(a\) and vanishing
of the first bit. In the coordinates
\(w_a+\sum_{p_i\ne a,p}x_iw_i\) the second bit differs from its
constant by a polynomial approaching \(U_{k-1}\), jointly with
the marked prime, pivot and constant as in (3). These statements
allow arbitrary conventions on the negligible missing-pivot event.
The typical number of factors now has leading term \(L/192\).

**Proof.** We need a small pivot, fair polar readings with a
shared pivot, and independent outside entries. The fixed degree
of the comparison fields in the column proof is important here.

1. Choose a slightly larger core cutoff \(Y_1\) by setting
\[
          \log\log Y_1=\Lambda=4(1+L/k)\log\lambda .
\]
This is \(o(L)\) on the double logarithmic scale, and
\(\log Y_1\ge\lambda^4\) for large \(k\). The prime sets of
either first colour have half the density within \(\mathcal U_0\).
The distinguished-prime model works with harmonic mass
\(H=L/192+O(1)\). In the \(k-1\) draws the expected number
below \(Y_1\) is \(4(1+k/L+o(1))\log\lambda+O_{C_0}(1)\),
and asymptotically half this number have first bit one.
The binomial bounds for size and absence of that colour give
\(m=O_{C_0}(\log\lambda)\) and a pivot in the core with high
probability, even after conditioning since the denominator is
bounded below. This applies also at \(k+1\) and after excluding
the uniform mark, which lies outside the core with high probability.
The pivot selection then sees only the core.

2. In (12), quadratic evaluations on two different outside
coordinates use the three twists \(w_i,w_j,w_i+w_j\).
Only the last one sees both primes. For a requested entry split
by \(b_i,b_j\). The last twist is the product of those two primes
with at most the inactive pivot. Apply the
[uniform face bound (8)](HECKE_GROWING_PAIRINGS.md#uniform-estimate-on-a-face)
at height two with these two active indices and one block,
using the two separate colour indicators as weights.
On that colour stratum the last twist passes the first test.
Everything else in the row expansion omits at least one of the
two active primes, exactly as in the
[tail polar argument](HECKE_OVERLAPPING_CUBES.md#heights-one-and-two).
For the marked linear term use \(w_a+w_j\) with active indices
\(a,j\) and allow a weight in \(a\). The pivot stays fixed in
both applications. The cut defining the core and its colours
involves only inactive identities and single-position tests.
The estimates sum as in the proof of (3), since the minimum
outside log size dominates \(D_*\lambda^2\). This replaces
the same entries as before. In the unmarked argument the
single-coordinate values \(B_2(w_i)\) may be retained, being
functions of one outside prime once the core is fixed.

3. For each nonpivot core prime \(u\) put \(d=u p^{b_u}\).
This is a nonempty first-zero direction with its own prime
\(u\). On the restriction of scalars from \(\mathbb Q(\sqrt d)\)
choose two fixed Selmer lifts of the plane basis by coordinate
sum. They exist by [full survival at height two](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height)
at \(1,d\). Write \(C_d(v)\) for their **first** pairing on
twisting the restriction by \(v\). The lifts are available for
every admissible twist by local vanishing and splitting at the
original places. For \(v\in K\) the same comparison gives
\(C_d(v)=B_2(v)+B_2(dv)\), with products taken in squareclasses.
Consequently the polar entry against \(w_q=q p^{b_q}\) is
\[
 C_d(qp^{b_q})+C_d(1)
      = C_d(q)+C_d(1)+ b_q\big(C_d(p)+C_d(1)\big).            \tag{13}
\]
The right hand side uses first forms, defined even at first
colour one. It follows by first-form additivity. At a shared
ramified prime this is exactly the
[local coboundary calculation for overlapping supports](HECKE_OVERLAPPING_CUBES.md#reciprocity-on-every-subspace).
In particular no coprimality of \(p,d\) is assumed.

The term \(C_d(q)\) uses bounded-degree fields ramified at most
at the original places and \(u,p\). Indeed the two binary lift
cocycles, torsion action, cup primitive and local quadratic
characters have bounded targets, with odd extraneous ramification
removed as in the first-form calculation. The extra term with
\(b_q\) uses only the fixed first-colour field. To reverse a
nonempty character of the column choose one of its private
primes \(u\). Inertia there swaps just the coordinates in the
restriction for \(d\), acting trivially on the other fields.
The [double commutator with residual evaluations](HECKE_PRIME_DEPTH.md#the-limits-of-prime-labels)
fixes all cocycles and quadratic labels and translates the
primitive by the pulled-back wedge on this restriction only.
Indeed inertia minus identity acts as diagonal after coordinate
sum. On the two lifted inputs the coordinate sums are the
independent plane classes. Take two residual evaluations on the
plane with values \((v,0),(0,w)\), \(e(v,w)=1\), fixing the
quadratic fields, as in the proof for one marked prime. The
commutator reverses (13) and preserves the first colour.
Sharing \(p\) does not identify any private inertia with another.

The compositum for a column now has degree \(\lambda^{O_{C_0}(1)}\)
and log discriminant at most
\(\lambda^{O_{C_0}(1)}\exp(\Lambda)\). Use \(W_1\) with
\(\log\log W_1=\lambda^2(1+\Lambda)\) instead of \(W\).
Above this cutoff the same paired class estimate applies since
\(\log W_1\) dominates every fixed power of both bounds and
the exceptional contribution cancels as before. The discarded
harmonic mass fraction is
\(O_{C_0}(\lambda^2\log\lambda/k)\), which still gives
\(o(1)\) product chi-square error for \(k\) draws on
\(2^m=\lambda^{O_{C_0}(1)}\) letters. The leader, completion
and hidden-injection proofs are unchanged, with the pivot
removed from the coordinates but retained in (13). This
proves the two matrix and marked assertions. The sparse basis
proof only needs the core size, the outside replacement with
singleton values retained, and the cross-entry estimate after
forgetting those values. These were just proved, giving the
remaining conclusions.

### Counting exact primary groups in the whole cube

**Corollary (Imbalance across the whole cube).**
In either original population let \(d=\dim K\), taking \(K\)
to be the full space in the first-zero population. Count the
elements of \(K\) giving rank zero and exact two-primary group
\((\mathbb Z/4)^2\), and call the count \(Z_4\). These are
precisely the ones with \(B_2=1\) by the lifting filtration.
The sign sum in the proof of (11) also gives the fluctuations
of this count. With \(r\) drawn from (10) for parity \(d\),
the limiting rule in joint total variation is
\[
 \frac{2^d-2Z_4}{2^{d/2}} =
 \begin{cases}
 0 &\text{with probability }1-2^{-r},\\
 +2^{r/2} &\text{with probability }2^{-r-1},\\
 -2^{r/2} &\text{with probability }2^{-r-1}.
 \end{cases}
\]
Here the probabilities are conditional on \(r\). A nonzero
restriction to the radical pairs off opposite signs. Otherwise
each quotient sign contributes \(2^r\) copies, and the two
signs have asymptotically equal probability. The positive case
is precisely the larger maximum in (11). The \(2^d\) twists
in this experiment belong to a single sampled cube. This
is not a count of individual prime twists. The [exact eight count](HECKE_EIGHT_COUNT.md)
retains this imbalance and adds a Gaussian fluctuation at the next step.

## Finite checks and scope

Run [check_selmer_origin.py](hecke-slice-profiles/replay/check_selmer_origin.py)
with Python 3.10 or later and assertions enabled. It searches all
subspaces for every binary quadratic form through dimension five,
including the zero-dimensional case. It compares with the finite
counts before passing to (10)–(11). In dimension two the split
and nonsplit nondegenerate counts are three and one, and the zero
polar matrix gives three nonzero linear forms and the zero function.
In dimension five there are 374 subspaces and 32,768 forms.

The same checker recovers all 2,048 tables on the translated
four-dimensional face, each with 16 preimages in five variables.
It compares direct averaging over bases with the signed identity
behind (8) for all 16 constraint row spaces and eight labels in
dimension three. The count test also checks the zero sign sums
and the sign of the imbalance against the maximum. All 80 choices
of nonzero first colour vector and compatible pivot in dimension
five give the stated kernel and marked faces. The polar identity
is checked on every monomial of degree one or two, using an ambient
polynomial extension. This checks the algebra in (13), leaving
the Selmer interpretation to the proof.
These are exact checks of finite algebra, with
no assertion of numerical prime equidistribution. None of the
arguments here evaluates a fixed odd row mean or establishes the
prime distribution of \(t_p\).

## What remains at the original origin

Keep the prime coordinates and the original empty product. There is
a real difference between observing the two-prime graph and observing
the entire table. For the latter one must control the mean of the
singleton signs on a finer scale than any of the row tests below.

**Proposition (Distance at the original origin).**
Take \(k\to\infty,\ k\le L/20\) and put
\[
 \lambda=\log k,\qquad h=\lceil(\log\lambda)/8\rceil,\qquad
 Y=\exp(D\lambda^2),\qquad W=\exp(\exp(\lambda^2))
\]
for sufficiently large fixed \(D\). Put \(\tau(q)=(-1)^{t_q}\),
\(m(p,q)=(-1)^{M_{pq}}\). Use the shifts
\[
 b_J=\frac{\sum_{W<q\le X}\tau(q)\prod_{p\in J}m(p,q)/q}
              {\sum_{W<q\le X}1/q},\qquad \theta=\sqrt k\, b_\varnothing
\]
with sums over eligible primes. Retain all sets \(J\) of at most
\(h\) eligible primes of product at most \(k\), including the empty
set. Set the other shifts to zero.

Form \(C\) by including eligible \(p\le k\) independently with
probability \(\rho/(p+\rho)\), where
\(\rho=(k-1)/\sum_{q\le X,\ q\in\mathcal P}1/q\). For independent
standard normals \(G_J\), one per nonempty subset of \(C\), put
\[
 p_*=\Pr\left\{|C|\le h,\quad
  \exists\,\varnothing\ne I\subseteq C:\quad
  \sum_{\varnothing\ne J\subseteq I}
  (k b_J^2/2+\sqrt{k}\, b_J G_J)>|I|\lambda\right\}.
\]
The distance in total variation of the full permuted table from a
uniform quadratic polynomial with zero constant term is
\[
 1-\int_{\mathbb R}\min\{\phi(u),(1-p_*)\phi(u-\theta)\}\,du+o(1),
\]
where \(\phi\) is the standard normal density. In particular convergence
holds exactly when \(\theta\to0\) and \(p_*\to0\).
For the graph of \(e_{pq}\) alone the distance is the crossing
probability restricted to odd \(J\), up to \(o(1)\).

**Proof.** Start with all eligible core primes up to \(Y\) and harmonic
averages above \(Y\). Apply the
[completion estimate and likelihood calculation](HECKE_FIXED_MARKS.md#why-the-product-constraint-does-not-introduce-another-test)
with the single-prime label \(z(q)=\tau(q)\) and **no excluded prime**.
Here is why this substitution is legitimate. In replacing edges between
outside primes, the two extra vertex signs may be exposed as arbitrary
individual labels in the bilinear estimate. The core probabilities are
those before conditioning on exclusion. The completion estimate permits
arbitrary single-prime letters. The nonconstant column characters
omitting the label have negligible means by the
[polar calculation](#why-the-core-does-not-select-a-polar-graph).
Those containing the label have exactly the displayed means. These
are all the arithmetic inputs to the likelihood calculation. Large
shifts are detected before invoking its lower bound on cell masses.
Neither an artificial prime representing 1 nor a splitting condition
at such a prime is needed.

The [product truncation](HECKE_FIXED_MARKS.md#how-far-to-search)
still applies since the labels cancel in every inner product of two
labelled characters. Moving the cutoff to \(W\) costs
\(O(2^{h/2}\sqrt{k}(1+\lambda^2)/L)\) in shift norm, including
the empty coordinate. Omitted vertices only raise the scan barrier,
and the original core has size at most \(h\) with probability
\(1-o(1)\). The integral criterion follows by bounding the distance
below by each of \(p_*\) and the distance between the two normal
translates, and above by their sum. Finally for odd \(J\) the labelled
character equals \(\prod_{p\in J}(-1)^{e_{pq}+t_p}\).
The fixed signs do not affect the joint Gaussian scores. Apply the
[graph criterion](HECKE_SHUFFLED_GRAPH.md#the-arithmetic-parameter).

## A reduction to signed sums over all ideals

One can now remove primality from the unknown estimates. Only small
divisors enter the sieve weight. The resulting cancellation problem
is still open. In particular the following reduction does not use or
prove the short character sum hypothesis.

Use the finitely many fields \(F=M^{\langle g\rangle}\) and ideal
sequences \(s\) in
[the construction of (6)](HECKE_PRIME_SPIN.md#the-relation-on-embeddings)
with no extra Frobenius refinement. The index of a sequence includes
the stratum and the ordinary ideal class. For each such sequence let
\(\xi_J\) be the product of the
[quadratic ray characters](HECKE_SHUFFLED_GRAPH.md#the-variable-characters)
for \(D_p(q)\), \(p\in J\), extended by zero off the modulus, and
\(\xi_\varnothing=1\). On eligible degree-one primes the identity
\(M_{pq}=D_p(q)+t_p\) gives the coefficient
\[
 c_{s,J}=\frac{|\langle g\rangle|}{|C_{\mathrm{Gal}(M/\mathbb Q)}(g)|}
              \prod_{p\in J}(-1)^{t_p}c_{p,g}.
\]
Here \(c_{p,g}\) is the constant in the ray character calculation.
The prefactor divides out the number of degree-one primes **before**
partitioning by ideal class. On summing over the classes the ray
weights in \(s\) count just the required stratum. The conductor norm
of \(\xi_J\) is \(O_F(k^{[F:\mathbb Q]})\). No compositum depending
on \(J\) is needed.

For \(R=W,2W,4W,\ldots<X\) put \(I_R=(R,\min(2R,X)]\).
On ideals of each fixed field write \(*\) for convolution,
\(1\) for the constant function and \(\Lambda=\mu*\log N\).
Truncate at \(U=(\log R)^A\), denoting restrictions to norms
at most \(U\) by a subscript \(s\) and the remainder by \(l\).
These subscripts refer only to the cutoff. The function \(s\) in
the outer sum still runs over the fixed spin sequences.
Define
\[
 v_R=\mu_s*\log N-\mu_s*1*\Lambda_s,\qquad
 T_J(R,t)=\sum_s c_{s,J}
 \sum_{R<N\mathfrak a\le t}s(\mathfrak a)\xi_J(\mathfrak a)v_R(\mathfrak a).
\]
In computing \(v_R\), besides the norm itself only divisors of
norm at most \(U^2\) are used.

**Proposition (Small divisors suffice at the original origin).**
For any fixed \(B>0\) choose a sufficiently large fixed \(A\). Uniformly
for all retained \(J\), including the empty set,
\[
 b_J\sum_{\substack{W<q\le X\\q\in\mathcal P}}\frac1q
  =\sum_R\int_{I_R}\frac{dT_J(R,t)}{t\log t}
          +O_B((\log W)^{-B}).
 \tag{14}
\]
The right hand sums can replace the numerators in both distance tests.
In particular the following estimates would suffice, uniformly in the
indicated indices and \(R<t\le2R\), for the original table to be uniform
in the limit.
\[
 \begin{split}
 T_\varnothing(R,t)&=o(R/\sqrt{\log\log R}),\\
 |T_J(R,t)|&\ll R/\sqrt{\log\log R}\qquad(J\ne\varnothing).
 \end{split}                                                     \tag{15}
\]
The graph alone needs just the second estimate for odd \(J\).
For (15) one can sum the signed contributions of all strata before
taking absolute values.

**Proof.** The point is to reach a polylogarithmic lower endpoint for
the bilinear estimate. The power saving in
[(8)](HECKE_PRIME_SPIN.md#bilinear-sums-and-prime-isolation) was stated
with a power-sized endpoint. We give the loss here explicitly up to a
fixed power of the logarithm. In a dyadic rectangle of ideal norms
\(M_1\le M_2,\ M_1 M_2\asymp R\), split \(\xi_J\) multiplicatively
between the coefficients. Its absolute value is at most one. All
partitions by ideal class, generators and local residues in the proof
of (8) are therefore fixed. Take \(n=[F:\mathbb Q]\), an integer
\(r>4n\), and \(H=M_2^{r/n}\). For coefficients bounded by fixed powers
of divisor functions and logarithms the rectangular bilinear sum \(S\)
satisfies
\[
 |S|^{2r}\ll (\log R)^C M_1^{2r-2} M_2^r H^n
                       (M_1^{3/2}+M_1^4/H).                    \tag{16}
\]

Here are the changes needed to avoid a factor \(R^{o(1)}\).
After separating the kernel \(K_{\mathfrak a}(\beta)\) as in (8),
apply Hölder in \(\mathfrak a\) with exponents \(r/(r-1),r\).
The \(r/(r-1)\) moment of the outer coefficients is
\(O(M_1(\log R)^C)\). Expand the inner \(r\)-th power, absorbing
its phase in a scalar of absolute value one for each \(\mathfrak a\).
Combine the products \(z=\beta_1\cdots\beta_r\) of balanced
generators. Their coefficients have sum of squares
\(O(M_2^r(\log R)^C)\). Indeed the number of ordered ideal
factorisations is bounded by a fixed divisor function of
\(|N_{F/\mathbb Q}z|\), allowing the fixed inverse representatives.
Each ideal has just one chosen generator in the partition. All
archimedean absolute values of \(z\) are comparable to \(H\), so
each principal ideal gives boundedly many such \(z\) by discreteness
of the units in this bounded ratio box. The two moment bounds follow
from the Euler factor bound by the \(n\)-fold divisor function for
ideal counts and the elementary integer estimate
\(\sum_{j\le Z}\tau_d(j)^a\ll_{d,a} Z(1+\log Z)^{d^a-1}\)
for positive integers \(a,d\). For the latter, at a prime power
encode \(a\) ordered decompositions of its exponent by a common
refinement with \(d^a\) cells, then sum by convolution.

Cauchy–Schwarz in \(z\) leaves the unweighted box moment of the
kernels. For \(N(\mathfrak a\mathfrak a')\) squarefull there are
\(O(M_1^{3/2})\) pairs, since there are \(O(M_1)\) squarefull norms
and a divisor bound of exponent \(1/4\) suffices. Otherwise the
asymmetric embedding relation gives a nontrivial local character at a
prime of exponent one. The complete average is zero and completion
costs \(O(H^n M_1^2/H)\) per pair by (8). This proves (16).

Since \(H^n=M_2^r\), after division by \((M_1 M_2)^{2r}\) the bound
is \(O((\log R)^C(M_1^{-1/2}+M_1^2/H))\).
The second term inside the parentheses is \(O(M_1^{-2})\).
The product interval via half-integer Perron cutoffs in (8) and the
dyadic partition cost only fixed powers of \(\log R\). Hence taking
\(A\) large **after** these exponents gives \(O_B(R(\log R)^{-B})\)
in total whenever both variables exceed \(U\), uniformly in the
endpoint.

Now use
\[
 \Lambda=\Lambda_s+v_R+(\mu_l*1)*\Lambda_l .
\]
The first term vanishes here. The last has the two long variables
just treated and its coefficients meet the divisor bounds. Prime
powers and primes of higher residue degree cost
\(O_F(\sqrt R\log^2 R)\). Partial summation costs
\(O(1/(R\log R))\), so the total errors sum as in (14).
The normalising mass is \(L/384+O(1+\lambda^2)\).
The change to the vector of normal shifts is consequently
\(O_B(2^{h/2}\sqrt{k}(\log W)^{-B}/L)\) in norm, negligible by
the same boundary estimate as in the product truncation.

Finally \(\sum_R1/(\log R\sqrt{\log\log R})=O(\sqrt L)\).
Thus (15) gives \(\theta=o(1)\) and uniformly bounded nonempty
shifts \(\sqrt k\, b_J\). The expected sum of the positive parts
of all the nonempty score terms conditional on a core of size at
most \(h\) is \(O(2^h)=o(\lambda)\). Every barrier is at least
\(\lambda\), so the crossing probability tends to zero.

For a concrete next estimate, (15) would follow for any fixed
\(\eta>0\) from
\[
 \sum_{N\mathfrak d\le U^2}
 \sup_{R<t\le 2R}
 \left|\sum_{\substack{\mathfrak d\mid\mathfrak a\\R<N\mathfrak a\le t}}
                   s(\mathfrak a)\xi_J(\mathfrak a)\right|
 \ll \frac{R}{\log R\,(\log\log R)^{1/2+\eta}}
\]
for the fixed sequences and indicated characters. This follows by
partial summation in the first convolution and
\(|(\mu_s*\Lambda_s)(\mathfrak d)|\le\log N\mathfrak d\) in the
second. This stronger sufficient estimate sacrifices the signs in
the sieve. Even (15) is open. Formula (14) also permits cancellation
between scales. A failure of uniformity would force either a sequence
of empty-row sums of size at least a constant times
\(R/\sqrt{\log\log R}\), or unbounded ratios to that scale among
nonempty rows. No individual prime density follows from this reduction.
