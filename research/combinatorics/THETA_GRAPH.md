# The Rado graph and uniformly distributed codewords in one Fourier expansion

Fix the [integral theta eigenform](CODE_THETA.md#the-form-and-the-uniform-identity)
\(g=\sum c(n)q^n\) of weight \(3/2\) and level \(1724\) attached to
\(E=[1,-1,1,-9,-8]\). The same coefficient test that detects an edge
of the [431 graph](../arithmetic/HECKE_RADO_VALUES.md) counts perfect
matchings modulo two on larger sets. When one prime varies, this gives
an exact classification of the joint distributions of these bits.
They are the uniform distributions on binary linear codes.

For instance, take primes \(q\equiv3\bmod4\) with \((q/431)=-1\).
Divide
\[
  \big(c(13\cdot73\cdot89q),\
       c(13\cdot73\cdot37q),\
       c(13\cdot73\cdot17q)\big)
\]
by four and reduce modulo two. The third bit is always the sum of
the first two. Each of \(000,101,011,110\) occurs with relative
natural density \(1/4\), even in every compatible fixed progression.

## Reading the full graph

Let \(\mathcal P\) consist of all odd primes \(p\) with \((p/431)=-1\).
Write \(\mathcal P_1,\mathcal P_3\) for the two classes modulo four.
For an even finite subset \(S\subset\mathcal P\) put \(s=|S|/2\),
\(Q_S=\prod_{p\in S}p\) and
\[
 n(S)=
 \begin{cases}
 Q_S & Q_S\equiv3\bmod4,\\
 23Q_S & Q_S\equiv1\bmod4.
 \end{cases}
\]
The graph \(A\) below is the original zero-Selmer graph on the
signed pair twists. A different graph can be prescribed by
[Cassels–Tate pairings](../arithmetic/HECKE_GRAPH_REALISATION.md)
on a marked kernel. We only use \(A\).

**Theorem (The full graph and its matching congruences).**
The coefficient \(c(n(S))\) is divisible by \(2^s\), and
\[
 B(S):=\frac{c(n(S))}{2^s}\bmod 2
     =\det_{\mathbb F_2} A[S]
     =\#\{\text{perfect matchings of }A[S]\}\bmod 2.              \tag{1}
\]
In particular \(B(\{p,r\})=A_{pr}\). This recovers the Rado graph
on all of \(\mathcal P\). On the single progression \(13\bmod1724\),
the test \(c(23pr)\equiv2\bmod4\) alone gives a Rado graph.
For any fixed \(k\) distinct old vertices, each new adjacency
pattern has relative natural density \(2^{-k}\) in \(\mathcal P\)
and in every compatible fixed reduced progression therein.
For every even \(S\) one has the integer congruence
\[
 c(n(S))\equiv
 \sum_{\pi}\prod_{e\in\pi}c(n(e))\pmod{2^{s+1}},                \tag{2}
\]
where \(\pi\) ranges over all partitions of \(S\) into pairs.

**Proof.** Write \(p^*=(-1/p)p\), \(D_S=\prod_{p\in S}p^*\).
Then \(-n(S)=D_S\) when \(D_S<0\), and \(-n(S)=-23D_S\) otherwise.
The prime 23 acts by a three-cycle on \(E[2]\), since \(a_{23}=1\).
In particular \(23\notin\mathcal P\) and \((23/431)=1\).
Thus \(n(S)\) is squarefree and \(3\bmod4\), with
\((-n(S)/431)=-1\) because \(|S|\) is even.

The mod-two Galois modules are canonically the same for every twist.
For \(D_S>0\), inserting \(-23\) preserves the local conditions
defining the two-Selmer group. At 23 there are no local invariants,
so local duality and the Euler characteristic give \(H^1=0\).
At each prime in \(S\) both twists use the unique ramified singular
line transverse to the unramified one, by the
[local plane calculation](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
At two, \(-23\) is a square. At 431 both twists of the original
curve are unramified and its multiplicative discriminant valuation
is one. At infinity the discriminant is negative. At the other good
places both twists are unramified. These comparisons use
[Mazur–Rubin, Lemma 2.10](https://arxiv.org/pdf/0904.3709#page=7).
Hence for \(T=E^{(-n(S))}\) the [Selmer graph theorem](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
gives \(\operatorname{Sel}_2(T)=\ker A[S]\) in the marked coordinates.

The [ordinary comparison (6)](../arithmetic/HECKE_431_ORDINARY.md)
applies to this odd fundamental discriminant prime to 431. Each
transposition prime has Tamagawa factor two and 23, when present,
has factor one. All other factors are one. By the
[uniform theta identity (1)](CODE_THETA.md#the-form-and-the-uniform-identity),
\[
  2v_2(c(n(S)))-2s
      =\operatorname{length}_{\mathbb Z_2}
                   \operatorname{Sel}_{2^\infty}(T/\mathbb Q)
      \ \ge\ \operatorname{nullity} A[S].                       \tag{3}
\]
Use \(v_2(0)=+\infty\). The length is zero exactly when the
two-Selmer group vanishes, by Kummer and \(T(\mathbb Q)[2]=0\).
This gives divisibility and the determinant test. Only the
vanishing of the two-Selmer group must be preserved by \(-23\).
The full lengths on the two twists need not have been compared.

The [matching expansion](../arithmetic/HECKE_RADO_VALUES.md#what-all-the-pair-values-determine)
cancels inverse permutations in the binary determinant. It gives
(1) and, after multiplying by \(2^s\), (2). The empty set works
since \(c(23)=-1\). On pairs the determinant equals the edge bit.
The [density and extension theorem](../arithmetic/HECKE_RADO_VALUES.md)
now gives every assertion about the graph, including on the indicated
progression since \((13/431)=-1\). As in
[Cameron, §§1.1–1.2](https://arxiv.org/pdf/1301.7544), the extension
property embeds every countable simple graph as an induced subgraph.
Here the next prime can even have prescribed invertible residues
modulo all earlier vertices.

## One varying prime

**Theorem (Classification of joint distributions).**
For any fixed odd-cardinality subsets \(S_1,\ldots,S_m\) of a finite
\(F\subset\mathcal P\), as \(q\) ranges over \(\mathcal P\setminus F\)
the vector \((B(S_j\cup\{q\}))_{j=1}^m\) lies in a binary linear code.
Every word of that code occurs with the same relative natural density.

Conversely, fix \(h\ge2\). There is a set of at most \(6h\) primes in
\(\mathcal P_1\) chosen before the code or its length. For every
labelled binary linear code \(C\le\mathbb F_2^m\) of dimension
\(b\le h\), one can take products \(M_1,\ldots,M_m\), each of
\(2h-1\) distinct primes from this set, such that
\[
 W(q)=\left(\frac{c(M_jq)}{2^h}\bmod2\right)_{j=1}^m
       \in C \qquad(q\in\mathcal P_3),                            \tag{4}
\]
and every \(w\in C\) has relative natural density \(2^{-b}\).
The products may repeat. The indices are squarefree, and (4) reads
one bit per coefficient modulo \(2^{h+1}\). Both density statements
persist in any fixed reduced progression compatible with the
respective set of varying primes.

**Proof.** Expand a matching at the partner of \(q\). In binary
arithmetic the \(j\)-th bit is
\[
       \sum_{p\in S_j} B(S_j\setminus\{p\})\,A_{pq}.
\]
Thus the code is the image of the displayed linear map on
\(\mathbb F_2^F\). By the graph theorem its input column is uniform
in natural density. Each fibre above the image has the same size.

For the converse, choose \(h\) pairwise nonadjacent vertices
\(p_1,\ldots,p_h\in\mathcal P_1\) by the extension property. Write
\(P=\prod_i p_i\) and \(x(r)=(A_{p_i r})_{i=1}^h\) for fresh vertices.
For any distinct \(r_1,\ldots,r_h\) outside these \(h\) vertices,
every perfect matching of the \(2h\) vertices has to match each
\(p_i\) to a different \(r_j\). Hence
\[
 B(\{p_1,\ldots,p_h,r_1,\ldots,r_h\})
          =\det[\,x(r_1)\ \cdots\ x(r_h)\,].                     \tag{5}
\]
There are no conditions on edges among the \(r_j\).

Choose a list of \(5h-1\) binary \(h\)-vectors meeting every
hyperplane in a spanning set. After removing zeros and repetitions
this is a strong blocking set, as in [Alon–Bishnoi–Das–Neri,
Definition 2.6 and Theorems 2.8 and 2.11](https://arxiv.org/pdf/2305.15297#page=5).
For a direct proof use independent uniform vectors. Failure on a
hyperplane \(H\) means that for some codimension-one subspace
\(K\) of \(H\), every vector avoids \(H\setminus K\).
That difference has a quarter of all vectors. The failure probability
is at most
\[
 (2^h-1)(2^{h-1}-1)(3/4)^{5h-1}
       <\tfrac23(243/256)^h<1 .
\]
Realise the list, and one additional zero vector, as columns \(x(r)\)
of distinct new primes in \(\mathcal P_1\) by the graph theorem.
Including the original \(h\) primes costs \(6h\).

For each nonzero \(v\in\mathbb F_2^h\) select \(h-1\) of the list
columns forming a basis of \(v^\perp\). Let \(M_v\) be \(P\) times
the product of the selected primes. Put \(r_h=q\in\mathcal P_3\).
The determinant in (5) is a nonzero functional of \(x(q)\) with
kernel \(v^\perp\), so over the binary field it is \(v^{\mathsf T}x(q)\).
The product \(M_v q\) is \(3\bmod4\), so no factor 23 is needed.
For \(v=0\) select the additional zero column and any \(h-2\)
other list columns. The determinant vanishes identically.
All \(2^h\) products can thus be fixed in advance.

Use a generator matrix \(G\) of \(C\) padded with zero rows to
height \(h\). For each column \(v_j\) take \(M_j=M_{v_j}\). Then
\(W(q)=G^{\mathsf T}x(q)\), proving the claim by uniformity of
\(x(q)\). This includes zero columns, the zero code and length zero.

The density of weight \(t\) is consequently
\(\#\{w\in C:\operatorname{wt}(w)=t\}/2^b\). More generally, the
density of simultaneous zeros on a coordinate set \(J\) equals
\(2^{-\operatorname{rank}G_J}\). These prime densities determine
the weight enumerator and every rank of the represented matroid.

## All bases with one prime per label

**Corollary (Binary matroid bases).**
For each \(b\ge1\) one fixed product \(P\) of \(b\) distinct primes
works for every finite labelled binary matroid of rank \(b\).
There are distinct primes \(r_j\) outside \(P\), one per label,
such that for every \(b\)-element set \(J\),
\[
  J\text{ is a basis}
       \quad\Longleftrightarrow\quad
  c\left(P\prod_{j\in J}r_j\right)\equiv2^b\pmod{2^{b+1}}.
\]
Indeed, choose the \(b\) independent graph vertices in (5) with
one in \(\mathcal P_3\) and the rest in \(\mathcal P_1\).
Realise the columns of a binary representation by fresh \(r_j\)
in \(\mathcal P_1\). This allows loops and parallel elements.
Every tested product is \(3\bmod4\) and (5) is its basis test.
For rank zero the sole basis is empty and \(c(23)\) is odd.

## Nonzero coefficients and the higher pair valuations

**Corollary (Uniform codewords without vanishing).**
Use the single sequence \(b_i=p_i m_i\) for the multiplier \(-3\) in
[the countably coloured graph at 431](../arithmetic/HECKE_RADO_COLOURS.md#one-sequence-with-all-weights).
For a finite even index set \(S\) of size \(2s\) put
\[
        n_b(S)=3\prod_{i\in S} b_i .
\]
Every coefficient \(c(n_b(S))\) is nonzero. Its quotient by \(2^s\)
is an integer of parity \(\det A[\{p_i:i\in S\}]\). On this same
sequence every binary linear code has the law in (4), with \(M_j\)
now a product of \(2h-1\) fixed blocks and the argument \(3M_j b_t\)
as \(t\) varies outside the fixed blocks. The density is relative
to the sequence, including in compatible progressions of \(p_t\).

Indeed 3 and all the factors of the \(m_i\) act by three-cycles.
The same local argument as in (3) identifies the marked two-Selmer
space with the graph kernel. At two all the twists in this comparison
are unramified. The only Tamagawa factors different from one are
the \(2s\) twos at the \(p_i\). The [even-subproduct theorem](../arithmetic/HECKE_RADO_COLOURS.md#one-fourier-expansion)
gives nonvanishing. The primes \(p_i\) run over the whole progression
\(13\bmod3448\), so the construction and distribution in (5) apply
unchanged, with the factor 3 ensuring a negative discriminant.

There is an exact refinement. For fixed data indices \(i_1,\ldots,i_h\)
in that construction let
\[
 k_a(t)=v_2(c(3 b_{i_a} b_t))-1\qquad (1\le a\le h).
\]
The word is \(G^{\mathsf T}(\mathbf1_{\{k_a(t)=0\}})_a\).
For a prescribed \(k\in\mathbb Z_{\ge0}^h\) and word \(w\), the joint
relative density is therefore
\[
 \mathbf1_{\{G^{\mathsf T}(\mathbf1_{\{k_a=0\}})_a=w\}}\,
                  2^{-\sum_a(k_a+1)}
\]
by the exact extension law (2) of the coloured graph. This law
uses the constructed blocks. It gives no distribution of higher
valuations on unmodified prime pairs.

## Example and limits

The vertices \(13,73\) are nonadjacent. The columns of \(89,37,17,137\)
against them are \(01,10,11,00\). For \(r\) in this order the four
entries below are \(c(13\cdot73\cdot r q)\). The last column reads
them after division by four and reduction modulo two.

| \(q\) | \(89\) | \(37\) | \(17\) | \(137\) | Word |
|---:|---:|---:|---:|---:|:---:|
| 7 | −32 | 0 | −24 | −24 | 0000 |
| 43 | 60 | 24 | −20 | 40 | 1010 |
| 79 | −56 | −4 | 12 | 24 | 0110 |
| 31 | −28 | 4 | −8 | 80 | 1100 |

Run `sage -python research/combinatorics/replay/check_theta_graph.py` at
the root. With Sage 10.9, PARI/GP 2.15.4 and g++ 13.3.0 the
[checker](replay/check_theta_graph.py) compared direct ternary
lattice counts against independent cubic-field determinants at 78
indices. They cover all pairs of the ten vertices, all even subsets
of \(7,13,17,31,37,43\) and the table above. This is a finite
internal check. The density statements fix the old vertices before
the limit. There is no bound here on the sizes of the primes or
a uniform error estimate as the dimension grows.

The proof depends on the internal ordinary comparison at 431.
The [syndrome-weight construction](CODE_THETA.md#one-hecke-factor-per-check)
has a separate proof with a common square in the indices. Neither
uses a general BSD hypothesis. The matching rule gives the first
possible bit. It leaves the higher valuations on singular supports
undetermined.
