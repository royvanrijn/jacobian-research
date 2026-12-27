# Ordered codewords on prime progressions

Fix a labelled binary linear code \(C\leq\mathbb F_2^m\) of dimension
\(b\). One fixed list of squarefree multipliers works for every finite
ordered list of words in \(C\), with repetitions allowed. The variable
primes can form an increasing arithmetic progression entirely in
\(7\bmod1724\). Among such progressions of fixed length \(t\), each
list has limiting proportion \(|C|^{-t}\).

The same product law holds on finite-complexity systems of affine
forms. The local conditions involve the forms and the permitted prime
residues alone. We prove this by identifying **one conjugacy class per
word**, all with the same abelian restriction, in a field independent
of the pattern. This is an application of the unconditional Artin
symbol theorem of [Frei and Tinková, Theorem 1.4 and Remark 1.5](../arithmetic/sources/frei-tinkova-prime-constellations-2408.17441v3.pdf#page=4).

## The fixed reading and its field

Use the [integral form](CODE_THETA.md#the-form-and-the-uniform-identity)
\(g=\sum c(n)q^n\) of weight \(3/2\) and level \(D=1724=4\cdot431\).
Write
\[
 R=\{a\in(\mathbb Z/D)^\times:a\equiv3\bmod4,\ (a/431)=-1\},
 \qquad \mathcal P_3=\{q\text{ prime}:q\bmod D\in R\}.
\]
In particular \(7\in R\). Take any fixed \(h\ge\max(2,b)\) and the
multipliers \(M_j\) of the [one-prime construction](THETA_GRAPH.md#one-varying-prime).
Each is a product of \(2h-1\) distinct transposition primes congruent
to \(1\bmod4\). For \(q\in\mathcal P_3\) set
\[
 W(q)=\left(2^{-h}c(M_jq)\bmod2\right)_{j=1}^m.                 \tag{1}
\]
The entries before reduction are integers. For a full row rank
generator \(G\) of \(C\), padded *below* with zero rows in that
construction, the matching determinant gives
\[
 W(q)=G^{\mathsf T}x(q),\qquad x(q)=(A_{p_iq})_{i=1}^{b},
\]
where \(A\) is the Selmer graph and the \(p_i\) are the first \(b\)
data primes. Only these \(b\) coordinates are needed. For \(b=0\)
the resulting word is always zero.

**Lemma (Equal classes above a single abelian restriction).**
There is a fixed Galois field \(K/\mathbb Q\) of degree \(12\cdot4^b\)
whose maximal abelian subfield is
\(\mathbb Q(\sqrt{-431},i)\) of conductor \(D\). Each \(w\in C\)
corresponds to one conjugacy class \(\mathcal C_w\) of size \(3\cdot2^b\).
For unramified primes, membership in this class is equivalent to
\(q\in\mathcal P_3\) and \(W(q)=w\). For any multiple \(L\) of \(D\),
in the notation of Frei and Tinková (1.10),
\[
 \eta_{K,\mathcal C_w}(a,L)=
 \frac{\mathbf1_{\{(a,L)=1,\ a\bmod D\in R\}}}
      {2^b\varphi(L)} .                                         \tag{2}
\]

**Proof.** Put \(V=E[2]\) for \(E=[1,-1,1,-9,-8]\). The
[joint cocycle calculation](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
on the first \(b\) data primes gives a field \(H\) of group
\(V^b\rtimes S_3\), with \(S_3=\mathrm{GL}_2(\mathbb F_2)\) acting
diagonally. It reads the local bits by projecting the corresponding
Frobenius coordinates to \(V/(\sigma-1)V\) at a transposition
\(\sigma\). Ramification is confined to \(2,431,p_1,\ldots,p_b\)
by the unramified local conditions on the singleton classes.

The commutator subgroup contains \(V^b\), since a three-cycle
\(\tau\) has \(\tau-1\) invertible on \(V\). The abelianization is
therefore the sign quotient with field \(\mathbb Q(\sqrt{-431})\).
Adjoining \(i\) gives \(K=H(i)\) with group
\((V^b\rtimes S_3)\times C_2\). The two quadratic characters on
odd primes are \((q/431)\) and \((-1/q)\), of conductors 431 and
4 respectively. This proves the conductor claim and gives
\(K\cap\mathbb Q(\zeta_L)=K^{\rm ab}\) for \(D\mid L\).

For prescribed \(w\) there is exactly one \(x\in\mathbb F_2^b\)
with \(G^{\mathsf T}x=w\). Require a transposition, complex conjugation
on \(i\), and this vector in the binary coinvariants. Above a fixed
transposition, conjugation by translations adds exactly
\((1-\sigma)V^b\), of size \(2^b\). Conjugation by \(S_3\) connects
the three transpositions and preserves the bits since each binary
line has a unique nonzero element. This proves the single-class
assertion. All classes restrict to the same pair of negative signs.
Finally \([K(\zeta_L):\mathbb Q]=3\cdot4^b\varphi(L)\), so (1.10)
gives (2). In particular all primes in \(\mathcal P_3\) are unramified
in \(K\). The field need not be enlarged as congruences change.

## The local criterion and the count

Let \(\Psi=(\psi_1,\ldots,\psi_t)\) be integral affine-linear forms
in \(s\) variables with nonzero, pairwise nonproportional linear
parts over \(\mathbb Q\). This is finite complexity. Fix \(s,t\ge1\)
and the linear parts. The intercepts may be fixed or \(O(N)\) with a
fixed bound. For convex \(X_N\subset[-N,N]^s\) set
\[
 V_N=\operatorname{vol}\{\mathbf x\in X_N:\psi_i(\mathbf x)>0\
                                     \text{for all }i\}.
\]
Fix a multiple \(L\) of \(D\) and any set of allowed parameter
residues \(B\subseteq(\mathbb Z/L)^s\). Define
\[
 \begin{aligned}
 T_L&=\{\mathbf a\in B:(\psi_i(\mathbf a),L)=1,\
             \psi_i(\mathbf a)\bmod D\in R\text{ for every }i\},\\
 \beta_\ell&=(1-1/\ell)^{-t}\ell^{-s}
       \#\{\mathbf a\bmod\ell:\ell\nmid\textstyle\prod_i\psi_i(\mathbf a)\},\\
 \mathfrak S&=\frac{|T_L|}{L^s}
     \left(\frac L{\varphi(L)}\right)^t\prod_{\ell\nmid L}\beta_\ell .
 \end{aligned}                                                    \tag{3}
\]
Here and below \(\ell\) runs over primes. For the unrestricted
parameter problem use \(L=D\) and all parameter residues.

**Theorem (Independent words on prime constellations).**
For any prescribed \((w_1,\ldots,w_t)\in C^t\) the number of
\(\mathbf n\in X_N\cap\mathbb Z^s\), reducing into \(B\), with
\(q_i=\psi_i(\mathbf n)\) distinct primes in \(\mathcal P_3\)
coprime to \(L\) and \(W(q_i)=w_i\) for all \(i\), equals
\[
 \boxed{\quad
   \frac{V_N}{(\log N)^t}\,|C|^{-t}\mathfrak S
                   +o\!\left(\frac{N^s}{(\log N)^t}\right).
       \quad}                                                     \tag{4}
\]
The count is of parameter points. The constant \(\mathfrak S\) is
positive exactly when \(T_L\ne\varnothing\) and no prime outside
\(L\) divides \(\prod_i\psi_i\) at every integer point. If these
conditions hold and \(V_N\gg N^s\), the proportion of each ordered
list among the eligible prime patterns tends to \(|C|^{-t}\).
This also holds along admissible sequences of moving intercepts
with the preceding bounds.

**Proof.** Split the parameters as \(\mathbf n=\mathbf a+L\mathbf u\)
for \(\mathbf a\in T_L\). For each residue use
[Frei–Tinková, Theorem 1.4, (1.15)](https://arxiv.org/pdf/2408.17441v3#page=5)
on the transformed forms, with the **same** \(K\) at every position
and classes \(\mathcal C_{w_i}\). The theorem permits repeated
fields and repeated classes. The linear parts are scaled by \(L\),
preserving finite complexity. The rescaled convex set is inside
a box of size \(O(N)\), the size norm is bounded and the positive
volume is \(V_N/L^s\). The finite conductor in (1.14) is \(D\).

All transformed forms have constant eligible residues modulo \(D\).
By (2) at \(D\) the finite average in (1.15) is
\((D/(2^b\varphi(D)))^t\). At \(\ell\mid L,\ \ell\nmid D\) the
transformed unit factor is \((1-1/\ell)^{-t}\). At \(\ell\nmid L\)
the affine change is bijective modulo \(\ell\), giving exactly
\(\beta_\ell\) in (3). Multiplying and summing the finitely many
residues proves the weighted main term \(V_N |C|^{-t}\mathfrak S\)
with error \(o(N^s)\). This uses the unconditional Artin theorem.
The primitive-root hypothesis in Theorem 1.2 plays no role.

For all sufficiently large \(\ell\), the linear parts remain nonzero
and every pair remains independent modulo \(\ell\). Each forbidden
hyperplane then occupies fraction \(1/\ell\) and each pair intersection
fraction \(1/\ell^2\). Thus \(\beta_\ell=1+O_t(\ell^{-2})\)
uniformly in the intercepts. This proves absolute convergence and
bounds the positive tails away from zero. The remaining factors range
over finite sets, proving the positivity criterion and a uniform
lower bound whenever positive. A finite test for obstructions needs
only primes \(\ell\le t\) and prime divisors of the contents of the
linear parts, besides \(L\). At any other prime at most \(t\) proper
hyperplanes cannot cover the space.

To remove the weights, a fixed value of any form occurs at
\(O(N^{s-1})\) points by fixing all but one coordinate. Proper prime
powers up to \(O(N)\) account for \(O(N^{1/2}\log N)\) values.
Coincidences lie in finitely many proper hyperplanes. Even with
weights \(O((\log N)^t)\) these contributions are \(o(N^s)\).
Discard also points with some positive form below
\(N/(\log N)^{t+2}\). They number \(o(N^s/(\log N)^t)\) by the
same fibre bound and contribute \(o(N^s)\) with weights.
On the remaining prime tuples every logarithm is
\(\log N+O_t(\log\log N)\), proving (4). Summing over \(C^t\)
gives the denominator. The estimates impose no independence
assumption on Frobenius values at related primes.

For fixed forms a common positive direction of the linear parts in
an open cone suffices for the volume condition, by taking a small
box around such a direction and dilating it. All prime values can
then grow proportionally to \(N\). Failure of a unit test outside
\(L\) forces at least one prime to equal that fixed divisor. It
does not by itself rule out exceptional solutions with a bounded
coordinate.

Ordinary prime admissibility alone is insufficient. The system
\(x,y,x+y-1\) has no fixed prime divisor by taking \(x=y=1\),
but \(3+3-1\equiv1\bmod4\). Also \(431x+1\) always has the wrong
sign at 431. If a common affine change of the outputs is allowed,
any fixed system with a positive direction and finite complexity
can be made compatible. Choose \(M\) divisible by \(D\), every
prime at most \(t\) and all linear contents. Choose \(a\equiv7\bmod D\)
coprime to \(M\) by CRT, and use \(M\psi_i+a\). The finite tests
above all pass. This last assertion concerns the changed system.

## Progressions and sums

**Corollary (Every finite ordered list on increasing prime progressions).**
For \(t\ge2\) and any \(r\in R\), count \(a,d\ge1\) with
\(a+(t-1)d\le N\), all \(q_i=a+(i-1)d\) prime and congruent to
\(r\bmod D\), and the ordered words prescribed. The count is
asymptotic to
\[
 \frac{N^2}{2(t-1)(\log N)^t |C|^t}
 \frac{D^{t-2}}{\varphi(D)^t}
 \prod_{\ell\nmid D}
 \frac{(\ell-1)(1+\ell-\min(t,\ell))}
      {\ell^2(1-1/\ell)^t}.                                      \tag{5}
\]
Indeed the linear parts \((1,i-1)\) are pairwise independent.
There is just one allowed parameter residue \((r,0)\bmod D\).
For \(d=0\bmod\ell\) there are \(\ell-1\) choices for \(a\).
For each nonzero \(d\) there are \(\ell-\min(t,\ell)\).
The volume is \(N^2/(2(t-1))\) up to boundary terms. Every
factor is positive. For \(t=1\) the corresponding count is
asymptotic to \(N/(|C|\varphi(D)\log N)\). The empty list has
no conditions. A fixed positive difference would give proportional
linear parts in a single variable and is outside this argument.

**Corollary (Three prescribed words at every large admissible sum).**
Every sufficiently large \(N\equiv1\bmod4\) is a sum of three
distinct primes in \(\mathcal P_3\) carrying any three given words
of \(C\) in order. Among ordered eligible triples the proportion
for each list tends to \(|C|^{-3}\).

Apply (4) to \(x,y,N-x-y\) in \([0,N]^2\), with volume \(N^2/2\).
At four the condition is precisely \(N\equiv1\bmod4\).
At 431, with quadratic character \(\chi\), the number of ordered
pairs of nonresidues summing to \(a\ne0\) is
\((430+2\chi(a))/4\). Indeed, expand
\((1-\chi(x))(1-\chi(a-x))/4\) away from \(0,a\). The product
character sum is one since \(\chi(-1)=-1\) and
\(\sum_x\chi(x(x-a))=-1\). For the latter, counting
\(y^2=x(x-a)\) gives 430 solutions by factoring
\((2x-a)^2-(2y)^2=a^2\). Choose any third nonresidue different
from \(N\bmod431\) and apply the pair count. At every other odd
prime take \(x=1\) and \(y\) outside \(0,N-1\). This proves all
local tests uniformly. There are finitely many lists for the
fixed code, so one threshold suffices.

## Two exact examples

Use the same [even-parity reading](THETA_GRAPH.md#example-and-limits)
at every prime. The coefficient columns below have arguments
\(13\cdot73\cdot r q\), with \(r=89,37,17\) in that order.
Divide each by four and reduce modulo two.

| \(q\) | \(89\) | \(37\) | \(17\) | Word |
|---:|---:|---:|---:|:---:|
| 77587 | 116 | 20 | −16 | 110 |
| 82759 | −88 | −20 | −204 | 011 |
| 87931 | −112 | 176 | 312 | 000 |
| 93103 | 428 | −16 | 4 | 101 |

The common difference is \(5172=3D\) and all four primes are
\(7\bmod D\). A second example is the parallelogram \(7+67=31+43\).
In order \(7,31,43,67\) the words are \(000,110,101,110\).
Their binary sum is \(101\), so the additive relation among the
primes does not impose that relation on the words.

Run `sage -python research/combinatorics/replay/check_theta_patterns.py`
at the root. With Sage 10.9, PARI/GP 2.15.4 and g++ 13.3.0 the
[checker](replay/check_theta_patterns.py) compared all 24 direct
ternary lattice counts with cubic-field readings. It also checked the
abstract translation orbits through dimension four, progression
factors for primes from 3 to 13 and lengths 2 through 15, and all
ternary residues at 431.

These are finite internal checks. The proof uses the internal
ordinary comparison at 431 through the theta graph. The estimates
hold for each fixed field, complexity, number of positions and
modulus. No quantitative onset, growing-length estimate, or
assertion about consecutive primes is made.
