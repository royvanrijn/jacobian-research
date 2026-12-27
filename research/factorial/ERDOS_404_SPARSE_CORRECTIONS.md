# Sparse corrections and the final digit at one factorial boundary

At 257 the error left after matching different low requests can be
confined to \(O(W/\log W)\) physical positions at the critical
width \(W\). This gives a test of the **original earlier law** by
one fixed convolution. For every low request a single binary mask
law contracts the part of its input that survives this convolution,
at rate \(\gg 1/W^2\). The estimate holds separately on the final
conductor. The convolution is an analytical test and uses no sites
in the actual payment.

The [common correction set](ERDOS_404_COMMON_CORRECTIONS.md)
already has small cardinality. Its last unreceived complement can,
however, occupy a positive fraction of the interval. We move that
complement to sparse sites by introducing pairs of masks that agree
until a designated block. The number of pairs over **all** blocks is
\(o(W)\). Their contributions on later blocks must be paid for too.

## Setting

Use the [hypotheses and shorter cut](ERDOS_404_COMMON_CORRECTIONS.md#boundary-and-hypotheses)
at \(p=257\). Thus \(R_0=19,\ R_{j+1}=R_j^3,\ R=R_j\le r<R^3\)
and we assume all-label binary payments through \(R-1\) in the
[polynomial caps](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
at every divisible boundary. Let \(r\) be sufficiently large,
\(p^r\mid N>0\), \(W\sim r/\log_p r\) the aligned width and
\(0\le s\le r^{0.07}\) integral. Put
\[
 D=v_p((W-1)!),\quad q=p^{D+s},\quad M=p^{r-s},\quad Q=qM,\qquad
 P_i(X)=\prod_{d=W-i}^{W-1}(X-d),\quad 0\le i<W .
\]
For an integer coefficient vector \(v\) write \(F_v=\sum_i v_iP_i\).
In \(\mathbb Z/M\oplus\mathbb Z/p^D\) let \(B_b\) contain all
\(((F_v(0)-b)/q,F_v'(0))\) for binary masks with
\(F_v(0)\equiv b\bmod q,\ 0\le b<q\). Under
\(\varphi_N(x,y)=x+(N/q)y\bmod M\) this gives the actual section
\(S_b\) of high parts at label \(b\), since \(Q\mid N^2\).
Here \(P_i(N)=(N-W+i)!/(N-W)!\).

Use the same partition into unmarked blocks, marked pieces and a
terminal interval as in the
[block expansion proof](ERDOS_404_BLOCK_EXPANSION.md#returning-to-the-prescribed-boundary).
There are at most \(r^{0.63+o(1)}\) unmarked blocks. The nonactive
sites comprise their startups and all sites in the other pieces.
Their total number is at most \(r^{0.63+o(1)}\). Use all sites.
In block units the label of an unmarked block is taken through
its valuation increase \(g\), including the multiplier into the
next block. All local tests use constants at zero since \(D+s<r\).
Write
\[
       a=\log_p W,\qquad l=\lfloor 0.36 a\rfloor,\qquad L=p^l .
\]
Only the estimate \(0.36+0.63<1\) is needed for the supply of pairs.

## Paying a block label on sparse sites

**Lemma (Sparse representatives of active labels).**
There is a set \(I\) of \(n\) sites containing every nonactive
site, and bounds \(H_i\) for \(i\in I\), independent of \(N\),
with
\[
 n\le (1+o(1))D/l,\qquad n\gg W/\log W,\qquad
                \sum_{i\in I}\log_p H_i\le D+o(W).               \tag{1}
\]
Every active binary vector \(w\) in any unmarked block has a
deterministic replacement \(F(w)\) on that block's active sites
in \(I\) with the same block label and coefficients in \([0,L]\).
The bounds \(H_i\) dominate these coefficients and are at least
\(8W\) at the nonactive sites. Moreover every residue modulo \(q\)
has a representative \(F_v(0)\) supported on \(I\), with
\(0\le v_i\le H_i\).

**Proof.** In each unmarked block keep the first active sites up
to the next physical index divisible by
\(p^{\lceil10\log_p a\rceil+2}\), allowing the current index and
stopping at the block end if needed. Copy \(w\) on this short
portion. This costs \(O_p(a^{10})\) sites per block. In the rest
we will pay an arbitrary label in units of its new start.

Work in whole \(p\)-site layers. An endpoint \(Y\) has depth
\(j=v_p(N-Y)\le a\). Scan backwards. For depth
\(j>\lfloor\sqrt a\rfloor\) take the earlier binary cover of
width \(U_j\) ending there and resume at its start. The cover
fits. Indeed the distance from the newly aligned left end is at
least \(\min(p^j,p^{\lceil10\log_p a\rceil+2})\), and
\(U_j\le\min(p^j,pj^9)\). Here \(j<R\), and the earlier
hypothesis gives a payment throughout the cap.
Include these entire pieces in \(I\). Over the window the cost
is \(O_p(W a^9 p^{-\lfloor\sqrt a\rfloor})\), by counting multiples
of the first large power. No sites are charged twice in the scan.

Within each remaining run of small jumps take greedy consecutive
chunks of total valuation at most \(l\), from right to left.
Equivalently, while scanning take as many consecutive small jumps
as fit before the next large jump or cutoff. Except at the left
end of each such run the total is greater than
\(l-\lfloor\sqrt a\rfloor\). For each chunk include its first
site. It alone, with coefficient less than \(p^d\), pays the
\(d\le l\) digits of the chunk in its own units. Pay forwards
through these pieces by subtracting each actual payment and
dividing by the next multiplier with its unit. Use fixed choices
for the earlier binary payments. This constructs \(F\), since
after copying the short portion we can use the label of the
remaining part of \(w\) in its own units. In particular equal
vectors on that short portion with equal original block labels
produce identical replacements.

Assign \(H_i=L\) on the single sites of chunks and \(8W\)
elsewhere in \(I\). The sites other than the single sites cost
\(o(W/a^j)\) for every fixed \(j\). There are at most
\(D/(l-\lfloor\sqrt a\rfloor)\) single sites plus one per run.
This gives the upper bounds in (1). For the lower bound note
that the exceptional sites account for at most \(a\) digits
each before the endpoint \(N\), so the chunks pay
\(D-o(W)\) digits. For the last assertion use the sparse rule
at the actual incoming request in each unmarked block. Choose a binary
witness at that block request, keep its startup, and replace
its active part by \(F\). Continue at the **new** request,
using the earlier covers at the marks and the terminal payment
through \(s\) extra digits. This gives every residue modulo \(q\).
\(\square\)

## Moving the unreceived complement

**Theorem (A common correction on sparse factorial positions).**
Let \(m\) denote the number of unmarked blocks, and put
\[
     P=m(4L+3)=o(W),\qquad k=4(W+P),\qquad K=k+2P=(4+o(1))W .
\]
For arbitrary prescribed labels \(b_1,\ldots,b_k,b\) one has
\[
 \sum_{j=1}^k B_{b_j}+P(B_b-B_b)+T_*=\mathbb Z/M\oplus\mathbb Z/p^D.       \tag{2}
\]
One common set \(T_*\) of size at most \(p^{r^{0.63+o(1)}}\)
suffices. Each element has the form
\((F_v(0)/q,F_v'(0))\) with support in \(I\),
\(|v_i|\le H_i\), and \(q\mid F_v(0)\).

**Proof.** The
[mixed radix construction](ERDOS_404_COMMON_CORRECTIONS.md#decoding-the-corrections)
gives an integer polynomial \(U\) realizing the desired pair,
including \(\sum_j b_j\) in its constant, with all counts between
\(W+2P\) and \(3W+2P\). Indeed subtract the contribution of
\(W+2P\) at all sites before using digits between zero and \(2W\).
Reserve \(4L+3\) signed pairs at label \(b\) for each unmarked
block. All as yet unused pairs follow **one identical prefix** at
that label, so their differences have been zero and they share
the same current request. Once used, the two sides continue
individually at whatever requests arise.

At a new unmarked block pay the pairs used previously first,
by any legal choices. Their signed counts lie in \([-P,P]\)
at every site. Subtract these from the active counts requested
by \(U\). The result lies in \([W+P,3(W+P)]\). The
[complementary transfer](ERDOS_404_COMMON_CORRECTIONS.md#transferring-a-label-to-the-next-mask)
with \(4(W+P)\) positive columns realizes these counts up to
one unreceived active complement \(w\). That lemma only uses the
number of columns and the count interval, so the change from
\(W\) to \(W+P\) in the deal does not change the physical window.

Now \(w-F(w)\) is supported on active sites, has zero block label
and has coefficients of absolute value at most \(L\). The
[signed transfer, equation (4)](ERDOS_404_BLOCK_EXPANSION.md#a-signed-sum-at-a-fixed-request)
realizes its value by \(4L+3\) differences at the common current
request of the fresh pairs. Apply it in the **free integer group
on the sites**, with the label homomorphism given by the factorial
weights. Thus the coefficient vector itself is realized. These
pairs are now used. At marked and terminal pieces all that is
needed is legal payment and identical choices on unused pairs.
No equality of requests after activation is needed.

The remaining error is \(F(w)\) on each active portion and has
absolute value at most \(8W\) on nonactive sites for large \(r\),
by the bounds on \(U,k,P\). Its global constant vanishes modulo
\(q\). To form \(T_*\) take all errors satisfying these constraints
with \(w\) an active complement of a canonical last-group mask in
each block. The
[common decoder](ERDOS_404_COMMON_CORRECTIONS.md#decoding-the-corrections)
still applies. Record the nonactive coefficients and the canonical
startup bits. In order, the global congruence determines the label
of \(F(w)\) after subtracting the previous pieces and the current
startup. This is exactly the label of \(w\), so the recorded bits
recover the whole canonical mask, then \(w\) and \(F(w)\).
There are at most \((16W+1)^h 2^h\) records for \(h\) nonactive
sites, giving the asserted size. \(\square\)

The copies in (2) do not represent a legal sum of distinct factorials.
The signed pairs will enter a variance estimate, in which every
individual sample uses only one binary mask.

## A fixed test on the earlier law

Use \(\widehat\mu(j)=\mathbb E\exp(2\pi i jZ/M)\) for the
transform of a law on the actual high group. Put
\(T_N=\varphi_N(T_*)\) and \(t=|T_*|\).
All choices of physical sites and all laws on coefficient vectors
below can be made before \(N\) is known.

**Lemma (One binary law and the phases of the corrections).**
For each prescribed \(b\) there is one law on its binary masks
whose actual high law \(\nu_b\) satisfies for every \(j\ne0\bmod M\)
\[
 \begin{split}
  1-|\widehat\nu_b(j)|^2&\ge 1/(1000 K^2 t^2),\\
  1-|\widehat\nu_b(j)|^2&\ge 1/(4K^2)
      \quad\text{if }\ \max_{z\in T_N}|1-\exp(2\pi i jz/M)|\le 1/2 .
 \end{split}                                                       \tag{3}
\]

**Proof.** Set all labels in (2) to \(b\). Draw a uniform joint
target, use a fixed representation, and select one of the \(K\)
columns uniformly, always taking its **unsigned** binary mask.
Call the high law \(\nu_0\). For the given character let \(Z_i\)
be its value on column \(i\), with conjugation for the negative
columns. Write \(z_i\) for the mean \(\widehat\nu_0(j)\), conjugated
according to that same sign. The identity
\(\sum_i\mathbb E|Z_i-z_i|^2=K(1-|\widehat\nu_0(j)|^2)\)
uses the average over the columns. By telescoping the products and
Cauchy–Schwarz,
\[
 \mathbb E|\prod_i Z_i-\prod_i z_i|^2
             \le K^2(1-|\widehat\nu_0(j)|^2).
\]
The product of random phases is a uniform character value times
the inverse phase of the chosen correction. These factors may
depend on one another. Under the second condition in (3) the
mean of the product has modulus at most \(1/2\), since the
uniform phase has mean zero. Thus the left side is at least \(3/4\).

For a character of order \(d\ge 8t\), a disk of radius \(1/(10t)\)
contains at most a fraction \(1/(10t)+1/d\) of the \(d\)-th roots
of unity. In fact, from any one root inside the disk all other such
roots have chordal distance at most \(2/(10t)\), and a circular
distance \(x\le1/2\) in turns gives chord at least \(4x\).
Take the union of the disks about \(\prod_i z_i\) rotated by all
possible correction phases. With probability at least \(1/2\) the
uniform phase lies outside this union. This bounds the left side
below by \(1/(200t^2)\).

Finally mix the column law in equal proportions with the uniform
choice of two masks at \(b\) whose high parts differ by a unit.
Such masks exist by the terminal payment through \(s+1\) digits
in the [cut construction](ERDOS_404_BLOCK_EXPANSION.md#returning-to-the-prescribed-boundary).
One keeps the preceding payments and asks for two different next
digits. Both low labels and this digit use constants since
\(D+s+1<r\). For \(1<d<8t\) the two-point law has squared loss
at least \(\sin^2(\pi/d)\ge4/d^2\). Convexity of squared modulus
now gives both bounds in (3). \(\square\)

We next construct a single smoothing law independent of the earlier
input and of \(b\). It uses the lattice
\[
 \Lambda=\{v\in\mathbb Z^I:q\mid F_v(0)\},\qquad
                  \|v\|_H^2=\sum_{i\in I} v_i^2/H_i^2 .
\]
The sparse set and bounds of (1) are used throughout. On \(\Lambda\)
evaluation \(v\mapsto F_v(N)/q\bmod M\) is a homomorphism, denoted
by \(J_N\). Here and below a coefficient vector on \(I\) is extended
by zero elsewhere.

**Lemma (A small smoothing law on the sparse positions).**
Put \(\lambda=\sqrt{n r^{0.64}}\).
Give the vectors in \(\Lambda\) of norm at most
\(2\lambda\sqrt n\) probabilities proportional to
\(\exp(-\pi\|v\|_H^2/\lambda^2)\). The resulting law has support
of size at most \(p^{0.009 W}\). Its image \(\sigma_N\) under \(J_N\)
satisfies
\[
 |\widehat\sigma_N(j)|\le \exp(-c r^{0.64})
 \quad\text{if some }z\in T_N\text{ has }|1-\exp(2\pi i jz/M)|>1/2       \tag{4}
\]
for a fixed \(c>0\).

**Proof.** Translate the support by one representative of each of the
\(q\) labels from (1). These translates are disjoint in \(\mathbb Z^I\)
and lie within norm \((2\lambda+1)\sqrt n\). Weighting all lattice
points of the ambient integer grid there by a Gaussian of width
\(2\lambda+1\) bounds the count by
\[
           e^{\pi n}\prod_{i\in I}(1+(2\lambda+1)H_i).
\]
Indeed each included point has weight at least \(e^{-\pi n}\)
and the total weight factors, using the integral bound on each
half of a decreasing Gaussian. Divide by \(q\). By (1),
\(\log_p\lambda=(0.82+o(1))a\) and \(D=W/256+o(W)\), so the
logarithm to base \(p\) of the support size is at most
\[
                (0.82/(0.36\cdot256)+o(1))W<0.009 W.
\]

For the Fourier estimate begin with the untruncated Gaussian.
We use just
[one-dimensional Poisson summation, DLMF (1.8.14)](https://dlmf.nist.gov/1.8.E14).
For \(s_0>0\) the function
\(\exp(-\pi x^2/s_0^2)\exp(2\pi i \theta x)\) and its second
derivative are integrable. Its Fourier transform is
\(s_0\exp(-\pi s_0^2(t-\theta)^2)\), by the Gaussian integral
and integration by parts. Thus on a translate of the integer line
the sum has modulus at most
\(s_0\sum_{m\in\mathbb Z}\exp(-\pi s_0^2(m-\theta)^2)\).

For (4) take the nonzero vector \(v\) representing the offending
correction in (2). It belongs to \(\Lambda\), with
\(\|v\|_H\le\sqrt n\). Sum on each coset of \(\mathbb Z v\) in
\(\Lambda\). Completing the square along the line leaves a common
factor and a translated one-dimensional Gaussian with
\(s_0=\lambda/\|v\|_H\ge r^{0.32}\). Its character increment
\(\theta=jJ_N(v)/M\) has distance at least \(1/(4\pi)\) from
an integer. The numerator is at most
\(O(s_0\exp(-c_1 s_0^2))\) times the common factor by the preceding
formula. For the unmodulated denominator the zero Fourier term
dominates the sum of all others, giving at least \(s_0/2\) times
the same factor. Sum the resulting bounds on the cosets.

To check the truncation, denote the full Gaussian mass on
\(\Lambda\) at width \(u\) by \(Z(u)\). Then
\(Z(\sqrt2 u)\le 2^{n/2} Z(u)\). Indeed insert the average
of the \(q\) characters of \(F_v(0)\bmod q\) to impose the
congruence in the sum over \(\mathbb Z^I\). Each coordinate sum
by the same formula at translate zero is \(uH_i\) times a sum of
nonnegative exponentials decreasing with \(u\). Consequently the
discarded probability is at most \(2^{n/2}e^{-2\pi n}\) by
factoring half the Gaussian exponent. Since \(n/r^{0.64}\to\infty\),
renormalization preserves (4) with a smaller constant. \(\square\)

## What survives one physical payment

For a law \(\eta\) on the high group and any set \(\mathcal F\)
of nonzero frequencies write
\[
          V_{\mathcal F}(\eta)=\frac1M\sum_{j\in\mathcal F}
                                                |\widehat\eta(j)|^2 .
\]
For all nonzero frequencies this is \(C(\eta)-1/M\), with
\(C(\eta)=\sum_x\eta(x)^2\). For just the primitive frequencies
\(p\nmid j\), it is \(C(\eta)-C(\bar\eta)/p\) where \(\bar\eta\)
is reduction modulo \(M/p\). The latter quantity counts variation
**within** final-digit fibres.

**Theorem (One independent binary payment at every matched row).**
For every \(N,b\), the laws above satisfy simultaneously for every
earlier high law \(\eta\) and every \(\mathcal F\)
\[
 V_{\mathcal F}(\eta*\nu_b)
 \ \le\ V_{\mathcal F}(\eta)
          -\frac{1}{4K^2}V_{\mathcal F}(\eta*\sigma_N).           \tag{5}
\]
The terminal law is independent of the actual high value once
the low request is fixed. The same test law \(\sigma_N\) works
at every request. In particular if a fraction \(\delta\) of the
final-digit variation survives the test, at least
\(\delta/(4K^2)\) of the original variation is removed in one
legal payment.

**Proof.** In the second case of (3) use
\(|\widehat\sigma_N|\le1\). Otherwise (4) and
\(\log t\le r^{0.63+o(1)}\) imply
\(|\widehat\sigma_N(j)|^2\le 1/(250t^2)\) for large \(r\).
Thus the loss in (3) is at least
\(|\widehat\sigma_N(j)|^2/(4K^2)\) in both cases. Multiply by
\(|\widehat\eta(j)|^2/M\) and sum. \(\square\)

For actual earlier masks let \(y\) be their low part of probability
\(w_y\), and \(\eta_y\) their conditional high law in terminal units.
At a prescribed low target \(b_*\) take \(b=b_*-y\bmod q\) on each
occupied row. Assume these choices use disjoint sites and every
earlier witness on the row admits the terminal law at that label.
The earlier probabilities are unchanged. The output law is a mixture
of translates of \(\eta_y*\nu_b\), including the low carry. By
convexity of squared modulus it satisfies
\[
 V_{\mathcal F}(\mathrm{output})
 \le\sum_y w_y\left(V_{\mathcal F}(\eta_y)
                    -\frac{V_{\mathcal F}(\eta_y*\sigma_N)}{4K^2}\right).
\]
The earlier [transport bound](ERDOS_404_COMMON_CORRECTIONS.md#a-single-legal-payment)
uses optimal redistribution of squared input masses through a
correction set. Here one can test the actual inputs by independent
convolution, retaining only the conductor of interest.

## Matching the actual earlier choices

**Proposition (Small gain forces sparse matches between earlier witnesses).**
Fix a prescribed earlier row as in (5), and take \(\mathcal F\)
to be the primitive frequencies. Let
\[
  \Delta=V_{\mathcal F}(\eta)-V_{\mathcal F}(\eta*\nu_b),\quad
  \zeta=\eta*\sigma_N,\quad
  Z=\{J_N(v):v\in\Lambda,\ \|v\|_H\le 2\lambda\sqrt n\}.
\]
Sample one actual earlier witness with high value \(x\) and an
independent test shift \(z\sim\sigma_N\). Then, except with
probability at most \(2K\sqrt{(p-1)M\Delta}\), for **every**
\(j\in\mathbb Z/p\) there is an actual earlier witness in this
same row with high value \(x_j\) and a \(z_j\in Z\) with
\[
                         x_j+z_j=x+z+jM/p \pmod M.               \tag{6}
\]
For each fixed \(j\) there is also a coupling of **two copies of
the prescribed earlier witness law**, with both marginals unchanged,
in which (6) holds for some \(z,z_j\in Z\) with probability at
least \(1-2K\sqrt{M\Delta}\). In either assertion the difference
of shifts is represented on \(I\) with norm at most
\(4\lambda\sqrt n\) and zero label modulo \(q\).

**Proof.** On a fibre of reduction modulo \(M/p\) with \(\zeta\)-mass
\(m_y\), a missing entry costs at least
\(m_y^2/(p-1)-m_y^2/p\) in primitive variation by Cauchy–Schwarz.
With at most \(M/p\) fibres, their total incomplete mass is at
most \(\sqrt{(p-1)M V_{\mathcal F}(\zeta)}\). On a complete
fibre every positive entry has a realizing earlier witness and
shift. Now use (5).

For the coupling, the \(\ell^2\) distance between \(\zeta\) and
its translate by \(jM/p\) is at most \(2\sqrt{V_{\mathcal F}(\zeta)}\),
since subtracting the fibre averages commutes with the translation
and the averages stay fixed. Total variation is at most
\(\sqrt{M V_{\mathcal F}(\zeta)}\). Couple the common mass identically
and the remaining mass arbitrarily, and lift each sampled output to
its conditional law on witness and shift. Undo the translation on
one side. This gives the two original marginals and the claimed
probability by (5). Subtraction gives the norm and label assertions.
\(\square\)

In particular, if even one fixed digit shift has no such sparse
match on a subset of earlier witnesses of probability \(\epsilon\),
then \(M\Delta\ge\epsilon^2/(4K^2)\). These matches refer to a
single actual boundary and row, with the original prescribed
earlier probabilities. The shifts in (6) are still auxiliary.

## A test at the very last conductor

**Corollary (A sparse relation or many simultaneous primitive losses).**
At each permitted boundary at least one of the following holds.

* There is a signed integer vector \(v\) on \(I\) with
  \(\|v\|_H\le4 r\sqrt n\) and \(v_p(F_v(N))=D+r-1\).
* At least \(\tfrac12 M p^{-0.011 W}\) primitive frequencies
  satisfy \(1-|\widehat\nu_b(j)|^2\ge 1/(4K^2)\)
  **simultaneously for all labels** \(b\).

**Proof.** For this count use a second smoothing law, with
\(\lambda'=\sqrt{nr}\) and cutoff \(2\lambda'\sqrt r\).
The same count now uses width \(2r+1\) for the translated ball,
so its logarithm to base \(p\) after division by \(q\) is at most
\[
             (1/(0.36\cdot256)+o(1))W<0.011 W.
\]
Write \(\sigma'_N\) for the image. On an offending line the
one-dimensional width is at least \(\sqrt r\), and the truncation
costs at most \(2^{n/2} e^{-2\pi r}\). Thus the bound in (4)
becomes \(\exp(-c' r)\). The change of scale matters since
\(\exp(-c r^{0.64})\) alone need not beat \(p^{-0.009 W}\).

In the absence of the first alternative, no two support points
of \(\sigma'_N\) can be distinct lifts of the same residue modulo
\(M/p\), by subtracting their coefficient vectors. Consequently
its primitive squared Fourier mass is
\(M(1-1/p)C(\sigma'_N)\ge M(1-1/p)p^{-0.011 W}\).
Frequencies violating the phase condition in (3) contribute at
most \(M\exp(-2c'r)=o(Mp^{-0.011W})\) since \(W=o(r)\).
Each remaining summand is at most one. Apply (3) on those
remaining frequencies. \(\square\)

The first alternative gives a true valuation identity. Its
coefficients can exceed one in absolute value, and the sites can
overlap a paid mask. The second alternative controls a common set
of frequencies whose relative size is allowed to tend to zero.
Neither alternative bounds the fraction of the **actual earlier**
primitive energy on that set. In (5) the surviving fraction can
be small and the aggregate estimate alone need not supply a
particular digit at a particular label. The outstanding tasks are
to control the actual matched earlier laws or turn the sparse
relations into compatible binary choices, and to bridge the
[verified base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md)
to a uniform induction.
