# Graph colourings from Fourier coefficients modulo eight

One fixed family of squarefree indices works for every finite simple
graph. Each edge comparison uses just four primes and one coefficient
modulo eight. The same varying prime supplies every comparison at
once, even when many edges share vertices.

Let \(g=\sum c(n)q^n\) be the [weight-\(3/2\) form at level 1724](CODE_THETA.md#the-form-and-the-uniform-identity).
Write \(\mathcal P_i\) for the primes \(p\equiv i\bmod4\) with
\((p/431)=-1\), where \(i=1,3\). All densities and averages below
are natural limits over \(q\in\mathcal P_3\) in increasing order.
The answers persist in any compatible fixed reduced progression.

## One comparison per edge

**Theorem (Uniform cuts modulo eight).**
There are a fixed prime \(r=17\) and a countable array of distinct
primes \(p_{v,j}\ne r\) in \(\mathcal P_1\), for \(v,j\ge1\), with
the following property. For \(u\ne v\) define
\[
  Y_{uv,j}(q)=
  \mathbf1_{\{c(rp_{u,j}p_{v,j}q)\equiv4\bmod8\}}.
\]
Every coefficient tested here is \(0\) or \(4\bmod8\).
For any finite simple graph on positive integer labels, the edge
vectors \(Y_{\cdot,j}\) for any finite list of distinct \(j\)'s are
independent uniform elements of the binary cut space in natural
density. This is the space of edge vectors of the form
\((x_u+x_v)_{uv\in E}\) with \(x_v\in\mathbb F_2\).

**Proof.** In the [431 graph](THETA_GRAPH.md#reading-the-full-graph)
with adjacency matrix \(A\), choose the \(p_{v,j}\) successively in
any enumeration of the array. Require adjacency to 17 and
nonadjacency to every earlier array entry. This is possible in
\(\mathcal P_1\) by extension in progressions. With
\(a=p_{u,j}\), \(b=p_{v,j}\), the four-prime matching rule gives
\[
 \frac{c(rabq)}4
 \equiv A_{ra} A_{bq}+A_{rb} A_{aq}+A_{ab} A_{rq}
 = A_{bq}+A_{aq}\pmod 2 .                                      \tag{1}
\]
Indeed \(rabq\equiv3\bmod4\). The bits \(X_{v,j}=A_{p_{v,j},q}\)
are independent and fair for any finite list of distinct entries
by the same graph theorem. The linear map taking vertex bits to
edge differences has a kernel of size two per connected component.
It therefore gives uniform cuts in each layer independently.

For any edge subset \(F\), (1) gives a correlation test. The average
of \((-1)^{\sum_{uv\in F} Y_{uv,1}}\) is one if every vertex has
even degree in \(F\) and zero otherwise. The exponent is the sum of
the bits at the odd-degree vertices. In particular any forest has
independent edge bits and every cycle has even parity.

This last relation distinguishes a single edge reading here from
the raw bits \(c(pq)/2\bmod2\), with fixed \(p\in\mathcal P_1\).
Three such raw bits cannot have the triangle law. Repeating a prime
forces equality of two bits and three distinct primes give full
independence. If one allows two raw readings and their sum, (1)
itself gives that implementation.

## The Potts partition function

**Corollary (Tutte and chromatic polynomials from prime densities).**
Let \(G=(V,E)\), \(n=|V|\), \(k\ge1\), \(Q=2^k\), and put
\[
 D_e(q)=\prod_{j=1}^k(1-Y_{e,j}(q)).
\]
For arbitrary edge variables \(z_e\), taking the mean coefficientwise,
\[
 Q^n\operatorname{Avg}_{q}\prod_{e\in E}(1+z_eD_e(q))
       =\sum_{F\subseteq E}Q^{\kappa(V,F)}\prod_{e\in F}z_e
       = Z_G(Q,\mathbf z),                                      \tag{2}
\]
where \(\kappa\) counts components, including isolated vertices.
In particular, writing \(P_G\) for the chromatic polynomial,
\[
  \operatorname{dens}_{q}
   \{\text{every edge has at least one reading }4\bmod8\}
       =\frac{P_G(2^k)}{2^{kn}} .                               \tag{3}
\]

**Proof.** The \(k\) vertex bits give each vertex a uniform colour
in \(\mathbb F_2^k\) independently. Then \(D_e=1\) precisely for
equal endpoint colours. The condition \(D_e=1\) for all \(e\in F\)
leaves exactly one free colour per component. Expand the product
and use this count. This is the Fortuin–Kasteleyn expansion in
[Sokal, §2.2, Theorem 2.3](https://arxiv.org/pdf/math/0503607#page=3).
At \(z_e=-1\) for every edge the product indicates a proper colouring.
This is also the [Selmer cut count](SELMER_CUTS.md) in probability
form. The \(Q^{\kappa(V,E)}\) lifts per tuple of cuts cancel in
the probability.

Even one layer determines the entire multivariate polynomial.
For each \(F\) the density \(\rho_F\) of simultaneous zero readings
modulo eight on \(F\) is \(2^{\kappa(V,F)-n}\). Thus the exponent of
\(Q\) in its term is \(n+\log_2\rho_F\). Alternatively \(n+1\)
dyadic values in (2) suffice by interpolation. The ordinary Tutte
polynomial follows by summing
\((x-1)^{\kappa(V,F)-\kappa(V,E)}(y-1)^{|F|-n+\kappa(V,F)}\)
over \(F\).

For a direct test at any integer \(2\le L\le 2^k\), reserve an
extra vertex label \(o\). The words \((Y_{ov,j})_{j=1}^k\) are
independent uniform colours since the star is a forest. Keep only
primes for which all these words, read as binary integers, are
below \(L\). This has density \((L/2^k)^n\). Pairwise differences
are unchanged by the common translation by the colour of \(o\).
The conditional probability in (3) is now \(P_G(L)/L^n\).
For example three-colourability is equivalent to positive density
of the joint event with \(k=2,L=3\).

## A triangle

Take \(r=17\) and first-layer labels \(37,73,101\). In edge order
\(12,13,23\), the actual coefficients \(c(rp_up_v q)\) are

| \(q\) | \(12\) | \(13\) | \(23\) | Cut |
|---:|---:|---:|---:|:---:|
| 7 | 28 | 20 | 0 | 110 |
| 43 | 8 | 8 | 0 | 000 |
| 67 | 4 | 8 | −4 | 101 |
| 71 | −24 | 20 | −12 | 011 |

Each cut has density \(1/4\). Two layers cover all edges exactly
when their cuts are different and both nonzero. This gives
\(6/16=3/8\), or \(4^3\cdot3/8=24\) proper four-colourings.
The full polynomial in (2) for the triangle is
\(Q^3+Q^2(z_1+z_2+z_3)+Q(z_1z_2+z_2z_3+z_3z_1+z_1z_2z_3)\).

Run `sage -python research/combinatorics/replay/check_theta_cuts.py`
from the root. The [checker](replay/check_theta_cuts.py) uses the
cubic field to verify the star, counts the twelve coefficients in
the ternary lattices and compares the two-layer polynomial on all
edge subsets to direct colour counts. The two-layer check enumerates
the mathematical cut law. The displayed primes witness a single
layer. The internal run used Sage 10.9, PARI/GP 2.15.4 and g++ 13.3.0.

These identities give exact limiting frequencies. They provide no
uniform finite cutoff or speedup for counting colourings. The
arithmetic input is the full graph theorem, including the internal
ordinary comparison at 431.
