# Stabilizer entanglement and erasure recovery from order-four factors

A single family of twists of the conductor-431 curve records the entropy
of **every cut** of a pure qubit stabilizer state. For the Choi state of
a code, three multiplicities give the number of independent logical Pauli
classes supported on an erased set. This determines both exact
correctability and the best entanglement fidelity after that erasure.

## The family and the two normalizations

Use the [binary matroid construction, Theorems 1–2](SELMER_MATROIDS.md#the-rational-twists).
For a nonempty labelled ground set \(L=I\sqcup J\) and a binary
representation \([1_I\mid B]\), take one edgeless pool of primes
\((p_i)_{i\in L}\) with zero offsets on **all** supports. Fix one
eligible prime \(q\) realizing the fundamental adjacency
\(H=\left(\begin{smallmatrix}0&B\\B^t&0\end{smallmatrix}\right)\).
Write \(P_U=\prod_{i\in U}p_i\), \(E=[1,-1,1,-9,-8]\) and
\[
  K=\mathbb Q(\sqrt{P_L}),\qquad A_U=E^{(-qP_U)},\qquad
  \mu(Y)=\operatorname{mult}_{C_4}
    \left(\mathrm{Sha}(A_{I\triangle Y}/K)[2^\infty]/\mathrm{div}\right).
\]
Here \(\mathrm{div}\) is the maximal divisible subgroup. Count cyclic
summands of **exact** order four. A summand of order eight contributes
zero. By [the signed trace theorem, (5)–(6)](SELMER_MATROIDS.md#complementary-twists-over-a-single-field),
\[
  \mu(Y)=\operatorname{rank}\Omega_Y=2\lambda_M(Y),\qquad
  \lambda_M(Y)=r(Y)+r(L\setminus Y)-r(L).                         \tag{1}
\]
The curve can vary with the cut. The pool, \(q\) and real quadratic
field stay fixed throughout a realization. No rank-zero or Sha finiteness
assumption is needed. All ranks are binary and entropies are in bits.

**Theorem 1 (Entropy of all cuts).**
For the graph state of the bipartite fundamental graph \(H\) on \(L\),
\[
                         S(\rho_X)=\mu(X)/2.                       \tag{2}
\]
For any pure stabilizer state on \(N>0\) qubits, take the ordinary
binary column matroid of its \(N\times 2N\) stabilizer generator
matrix, putting it in systematic form with the column labels retained.
For a set \(X\) of qubits let \(X'\) consist of the two Pauli coordinates
of each qubit in \(X\). Then
\[
                  m(X):=\mu(X')=4S(\rho_X).                       \tag{3}
\]
In particular a graph with adjacency \(\Gamma\) uses \([1\mid\Gamma]\)
and \(X'\) consists of the basis and nonbasis copies of \(X\).

**Proof.** Write \(D\) for the space of Pauli labels \((x,z)\) of the
stabilizer, with phases suppressed. Write \(D_X\) for the labels
supported in \(X\). The state projector is \(2^{-N}\) times the sum
of its signed stabilizers, by expanding the product of the commuting
generator projectors. Tracing out \(X^c\) leaves only the terms from
\(D_X\), now with coefficient \(2^{-|X|}\). Their group average is a
projector of trace \(2^{|X|-\dim D_X}\), since only the identity has
nonzero trace. Thus the spectrum is flat on its support and
\[
                   S(\rho_X)=|X|-\dim D_X.                        \tag{4}
\]
For a graph state the generators are \(X_i\prod_{j\sim i}Z_j\),
so \(D=\{(x,\Gamma x)\}\) in column notation. A label supported
in \(X\) has \(x_{X^c}=0\) and \(\Gamma[X^c,X]x_X=0\). This gives
\(S(\rho_X)=\operatorname{rank}\Gamma[X,X^c]\).

For \(\Gamma=H\), the cut matrix has two disjoint rectangular blocks
up to row and column permutations. Their ranks sum to
\[
 \operatorname{rank} B[I\cap X,J\setminus X]
 +\operatorname{rank} B[I\setminus X,J\cap X]=\lambda_M(X).
\]
Indeed the second rank is \(r(X)-|I\cap X|\) after eliminating the
identity columns of \(X\), and the first follows by complementation.
Equation (1) gives (2).

In the paired representation the column rank at \(X'\) is the dimension
of the projection of \(D\) to \(X\), hence
\[
 r(X')=N-\dim D_{X^c}=|X|+S(\rho_X)
\]
by (4) and purity. For a graph this is also immediate by eliminating
the identity columns of \(X'\). Adding the complementary rank and
subtracting \(N\) gives \(2S(\rho_X)\), proving (3). Doubling changes
the matroid. It does not change the quantum state.

## Known erasures of a stabilizer code

Let \(P\) be the \(n\ge1\) physical qubits of an \([[n,k]]\) stabilizer
code, \(R\) a disjoint reference of \(k\) qubits, and \(T\subseteq P\)
the known erased set. Use the normalized Choi state of a stabilizer
encoding, obtained by encoding half of \(k\) Bell pairs. Use (3) on
\(R\sqcup P\), with one pool of \(2(n+k)\) primes. Put
\[
       \Delta(T)=m(R)+m(T)-m(R\cup T)=4k+m(T)-m(P\setminus T).
\]
The second expression uses purity and the maximally mixed reference.

**Theorem 2 (Logical operators and optimal recovery).**
Let \(S_0\) be the physical stabilizer label space and \(V_T\) the
Pauli labels supported in \(T\). With symplectic orthogonality put
\[
 \mathcal L_T=(S_0^\perp\cap V_T)/(S_0\cap V_T).
\]
For the maximally mixed logical input let \(F_{\rm e}^{\rm opt}(T)\)
be the greatest overlap with the original Bell state after any recovery
channel from the surviving qubits to the logical system. Then
\[
 \boxed{\quad \dim\mathcal L_T=I(R:T)=\Delta(T)/4,\qquad
               F_{\rm e}^{\rm opt}(T)=2^{-\Delta(T)/4}.\quad}      \tag{5}
\]
Thus erasure of \(T\) is exactly correctable iff \(\Delta(T)=0\).
For \(k>0\) the distance is \(\min\{|T|:\Delta(T)>0\}\).
The dimension counts independent Pauli classes modulo phases and
stabilizers. It can be odd.

**Proof.** The binary symplectic form is
\((x,z)\cdot_s(y,w)=x\cdot w+z\cdot y\), which detects anticommutation.
Since \(S_0\) is isotropic of dimension \(n-k\), the induced form on
\(S_0^\perp/S_0\) is nondegenerate of dimension \(2k\). Choose a
symplectic basis by splitting off pairs of pairing one and continuing
on their orthogonal complement. Lift the pairs to logical \(X_i,Z_i\).
The commuting logical \(Z_i\) together with the code checks fix one
state, and products of the logical \(X_i\) generate an orthonormal code
basis by their distinct \(Z_i\) signs. In this encoding the Choi
stabilizers consist of the physical checks and each logical generator
paired with its matching reference Pauli. They commute, are independent
and number \(n+k\). This proves existence for every qubit stabilizer
code, including degenerate codes. Changing the encoding basis only
acts by a unitary on the full reference, preserving the entropies
used in (5).

Projection to \(P\) identifies the Choi label space \(D\) with
\(S_0^\perp\), and \(D_P\) with \(S_0\). Therefore
\[
       D_{R\cup T}/D_T\simeq\mathcal L_T .
\]
By (4) its dimension is \(k+S(\rho_T)-S(\rho_{R\cup T})\).
This is \(I(R:T)\), giving the first identity by (3). The distance
claim follows by minimizing the support of a nonzero logical class.

For the fidelity, replacing the lost qubits by maximally mixed ones is
equivalent to averaging over all Paulis in \(V_T\), since that average
kills every nonidentity Pauli on \(T\). The replacement can be appended
or discarded locally. Each attainable syndrome gives a uniform coset
of \(S_0^\perp\cap V_T\). Undoing one representative leaves the uniform
mixture of the \(h=|\mathcal L_T|\) distinct logical Paulis \(U_g\).
Decoding now achieves overlap \(1/h\), since only the identity has
nonzero trace.

The syndrome sectors are orthogonal and the mixture has no cross terms.
For each sector, the encoding followed by the chosen Pauli representative
is an isometry. Composing it with any recovery gives a logical channel
with Kraus operators \(Q_j\). With \(b=2^k\), its overlap after the
uniform mixture is
\[
 \frac{1}{hb^2}\sum_{j,g}|\operatorname{tr}(Q_j U_g)|^2
 \le \frac{1}{hb}\sum_j\operatorname{tr}(Q_j^\dagger Q_j)=\frac1h .
\]
This is Bessel's inequality for the orthonormal matrices
\(U_g^\dagger/\sqrt b\). The bound survives averaging over syndromes.
For \(h=1\) the correction works on every input, and exact correction
would require unit overlap. This proves (5).

## What the marked Selmer images recover

The multiplicities in (5) need only the isomorphism types of the
labelled groups. With their residual Selmer spaces identified as in
the trace theorem one can also locate the supported logical classes.

**Corollary 3 (Logical subspaces and eight-Selmer images).**
Use the notation \(C_Y,W_I,W,D_3(Y)\) of the
[matroid construction](SELMER_MATROIDS.md#the-rational-twists),
with complements of primed sets taken in \(L\). There is a fixed
identification
\[
  W_I/C_{R'}\simeq S_0^\perp/S_0
  \quad\text{taking}\quad
  (C_{\overline{(R\cup T)'}}+C_{R'})/C_{R'}\ \text{to}\ \mathcal L_T
                                                                    \tag{6}
\]
for every \(T\). Also set \(B_X=4D_3(X')\subseteq W\), the image
of eight-Selmer in two-Selmer over \(K\). Then
\[
    \operatorname{codim}_W(B_R+B_T)=\Delta(T)/2,\qquad
    F_{\rm e}^{\rm opt}(T)=[W:B_R+B_T]^{-1/2}.                    \tag{7}
\]
In particular erasure is correctable exactly when the two images span
\(W\).

**Proof.** The fixed cocycle completion in (2) of the matroid construction
maps \(W_I\) isomorphically to \(D\) and \(C_{\overline{X'}}\) to \(D_X\).
Now project to \(P\) as in Theorem 2. In particular \(C_{R'}\)
corresponds to \(D_P\), and \(D_{R\cup T}\cap D_P=D_T\), giving (6).

The cycle completion on the other summand \(W_J\) gives the ordinary
dot-product orthogonal of \(D\). Swapping the two Pauli coordinates
at each site takes this orthogonal onto \(D\), by symplectic
self-duality, preserving paired supports. Thus \(W\simeq D\oplus D\)
by one fixed map. The trace theorem identifies \(B_X\) with the sum
of the rational radicals at \(X'\) and its complement. Their cocycle
parts complete to \(D_{X^c}\) and \(D_X\), and their cycle parts
complete after the swap to \(D_X\) and \(D_{X^c}\). Consequently
\(B_X\) corresponds to two copies of \(D_X\oplus D_{X^c}\).

Put \(U=P\setminus T\). Since \(D_R=0\) and \(D_T\subseteq D_P\),
each copy for \(B_R+B_T\) is \(D_P+D_{R\cup U}\) with intersection
of the two summands \(D_U\). Its codimension in \(D\) is
\[
 n+k-\dim D_P-\dim D_{R\cup U}+\dim D_U
    = k+S(\rho_T)-S(\rho_U)=I(R:T)
\]
by (4). Counting both copies proves (7).

## Examples

* **One lost bit of correlation.** In the [three-prime example,
  Proposition 4](SELMER_MATROIDS.md#a-triangle-and-a-check-on-the-odd-supports)
  the fundamental graph is a star with centre \(73\) and leaves
  \(13,137\). Hadamards on the leaves turn its state into
  \((|000\rangle+|111\rangle)/\sqrt2\), the Choi state of the
  repetition encoding \(|j\rangle\mapsto |jj\rangle\) with reference
  \(73\). Every proper
  nonempty cut has rank one. At \(q=647\) over
  \(\mathbb Q(\sqrt{130013})\) the **undoubled** multiplicities for
  \(R,T,R\cup T\) are \(2,2,2\) for either single leaf \(T\).
  By (2) the mutual information is \((2+2-2)/2=1\) bit.
  Logical \(Z\) generates the supported classes on that leaf, and
  optimal fidelity is \(1/2\). The numerical specialization uses the additional
  coefficient comparison of Proposition 4.
* **A five-qubit code.** Use the wheel with five rim vertices and
  reference hub. Its maximally mixed hub gives one encoded qubit.
  The physical checks are \((x,\Gamma_{\rm rim}x)\) with \(x\) of
  even weight. They contain no nonidentity pure \(Z\) or pure \(X\)
  check, since the kernel of the five-cycle adjacency consists of
  constants. Every three-versus-three cut has rank three. On the
  side containing the hub, the hub row is all ones. Adjacent rim
  vertices give two distinct unit rows, and nonadjacent ones give
  two distinct weight-two rows. Smaller cuts have full row rank by
  extending to three and retaining the independent rows. Hence the
  doubled construction has \(m(X)=4\min(|X|,6-|X|)\). The difference
  \(\Delta(T)\) is zero for up to two losses and eight for three or
  more, giving distance three and fidelities \(1\) and \(1/4\).
  This uses twelve pool primes, independently of any five-prime
  realization of the rim.

## Sources and checks

The quantum formulas are established results. The arithmetic deductions
use the internal signed trace and completion theorems.

* [Hein, Eisert and Briegel, Proposition 3, (41)–(43)](https://arxiv.org/pdf/quant-ph/0307130#page=7)
  give the graph cut-rank formula and flat spectrum. For the stabilizer
  entropy formula see [Gross and Walter, Theorem 1, (9)](https://arxiv.org/pdf/1302.6990#page=3).
* [Song and Cao, proof of Corollary 1](https://arxiv.org/pdf/2610.18905#page=23)
  give precisely the doubled-coordinate connectivity calculation.
  [Ganguly, Lemma 8](https://arxiv.org/pdf/2611.27300#page=6)
  gives the graph pair rank, with the single-dealer access criterion
  in Theorem 9 and Corollary 5. One can alternatively use the
  [local Clifford reduction of Van den Nest, Dehaene and De Moor, Theorem 1](https://arxiv.org/pdf/quant-ph/0308151#page=3),
  which preserves all cut entropies.
* [Li and Fisher, Theorem 1 and Appendix A.2](https://arxiv.org/pdf/2007.03822#page=5)
  identify the supported logical dimension with mutual information for
  any purification of the maximally mixed code state, converting nats
  to bits. The recovery proof specializes
  [Mao and Fang, (40), Lemmas 2.1–2.2 and Theorem 2.1](https://arxiv.org/pdf/2611.24054#page=10)
  to qubits and a fixed revealed pattern. Their (54) gives infidelity.

Run the [binary checker](replay/check_stabilizer_erasures.py) from the root.

~~~sh
python3 research/combinatorics/replay/check_stabilizer_erasures.py
~~~

Python 3.12.3 checked all 1,099 labelled simple graphs on one through
five vertices, with 166,870 disjoint reference and erasure pairs having
maximally mixed reference, and all 656 such pairs on the wheel.
It compares the two principal blocks of the prescribed pairing with
stabilizer support counts, direct Pauli centralizers and the codimension
in (7). This finite check does not compute Selmer or Sha groups,
optimize channels numerically or supply independent review.
