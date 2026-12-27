# The first pairing on a moving transposition at 431

Write \(E_D=[1,-1,1,-9,-8]^{(D)}\), \(W=E_1[2]\), and use
[the normalization](HECKE_RADO_COLOURS.md)
\(V(D)=v_2(L(E_D,1)/(\Omega_D\prod_\ell c_\ell))\), including
\(V(D)=\infty\) at a zero. All vertex primes are \(13\bmod3448\).
An edge means \(V(pq)=0\). For a nonedge the next question is
whether \(V(pq)=2\). The moving prime contributes a new Selmer
class, but we need only lift the **old** class. Its obstruction
can be read at the moving prime itself.

The residue formula below is unconditional. The distribution
uses [the short real character sum conjecture (C)](HECKE_PRIME_SPIN.md#a-conditional-distribution-theorem).
The [finite rows](#nine-rows-on-two-fixed-primes) use neither (C)
nor any rank converse.

## The local test

Fix distinct \(p_1,\ldots,p_m\), and take a fresh prime \(q\).
Write \(x_i=a_{p_i}\), \(y=a_q\) for the singleton classes in the
[prime graph](HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
Fix the binary row and let \(I\) be its set of nonedges. For
\(i\in I\) the two-Selmer group of \(E_{p_iq}\) is
\(\langle x_i,y\rangle\) with \(\operatorname{loc}_q x_i=0\).
Denote the first Cassels–Tate bit on this basis by \(b_i(q)\).
The [lifting rule](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
and [ordinary comparison (6)](HECKE_431_ORDINARY.md) give
\[
 b_i(q)=1\ \Longleftrightarrow\ V(p_iq)=2,\qquad
 b_i(q)=0\ \Longleftrightarrow\ V(p_iq)\ge4.                 \tag{1}
\]
The second alternative includes infinity. More generally, for
\(k\ge1\), exact valuation \(2k\) is equivalent to \(x_i\) lifting
to \(2^k\)-Selmer but not to \(2^{k+1}\)-Selmer. Indeed the images
in the plane stay full until the first nonzero alternating form
kills both dimensions.

[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
requires zero residual fixed space at the new ramified primes.
Here that space is a line. We instead use
[Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
with one local condition enlarged.

**Lemma (A lift away from one prime).**
Replace \(q\) by any vertex \(r\) on this row. Represent \(x_i\)
by a cocycle identically zero at a marked place over \(r\).
There is a global cocycle \(z_{i,r}\) in \(E_{p_i r}[4]\)
doubling to this representative, locally four-Kummer away from
\(r\), and at \(r\) an unramified \(W\)-valued cocycle. If
\(\sigma\) is residual Frobenius, let \(\lambda_\sigma\) be the
nonzero binary functional on \(W/(\sigma-1)W\). Then
\[
             b_i(r)=\lambda_\sigma(z_{i,r}(\mathrm{Fr}_r)).    \tag{2}
\]

**Proof.**
In \(0\to W\to E_{p_i r}[4]\to W\to0\) keep the quotient
conditions Kummer. At \(r\) enlarge the middle condition to the
entire preimage of the quotient condition. The quotient map
is still onto the specified local condition by point Kummer lifts.
The kernel condition becomes all \(H^1(\mathbb Q_r,W)\), so its
dual is strict at \(r\). The dual Selmer group is exactly
\(\langle x_i\rangle\), since \(a_r\) ramifies there. Naturality
for the identity from the usual sequence to the enlarged one
restricts the ordinary pairing to this right argument.
Alternation gives zero against \(x_i\) for the left input \(x_i\).
The left-kernel assertion therefore gives a global lift. Adjust
by a coboundary to double to the required cocycle.

At \(r\) the lift now takes values in \(W\). Its local class is
in the direct sum of the unramified line and the line generated
by \(\operatorname{loc}_r a_r\). Adding the global class \(a_r\)
in the kernel if necessary removes the second component and
preserves the other local Kummer conditions. Since inertia acts
trivially on \(W\), the resulting cocycle vanishes on inertia.
For [Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
use this global lift, zero primitive, the same lifts away from
\(r\) and local lift zero at \(r\). Only the pairing of the
unramified discrepancy with the ramified generator remains.
The two lines pair perfectly, proving (2).

## One quartic field for each sum of bits

Mark a place over \(q\) and fix a Frobenius representative in
the finite extension cut out by the residual action and old cocycles.
The prescribed nonedges allow us to normalize the \(x_i\),
\(i\in I\), to vanish there by adding global coboundaries.
This uses finitely many choices. Use the same normalizations
for every marked prime with that representative. Put
\(\Sigma=\{2,431,\infty,p_1,\ldots,p_m\}\).

For \(\varnothing\ne T\subseteq I\) put \(x_T=\sum_{i\in T}x_i\).
Let \(L_T\) be the field of the point \(0\) in the affine action
on \(W\)
\[
                     v\longmapsto gv+x_T(g).
\]
Its Galois closure has group \(W\rtimes S_3=S_4\), by the
[simultaneous evaluation proof](HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
and independence by ramification. The field \(L_T\) has degree
four. At the marked \(q\) its primes have degrees \(1,1,2\).
Write \(\mathfrak q_T\) for the prime at zero and
\(\mathfrak Q_T\) for the quadratic prime. The latter orbit
consists precisely of the two \(v\) with \(\lambda_\sigma(v)=1\).

Refine the finite labels by the narrow ray classes of all
\(\mathfrak q_T\), using modulus 8 above two and exponent one
at each old odd prime in \(\Sigma\). These are marked Frobenius
data by [ray class reciprocity, Milne V.3.5–3.6](sources/milne-cft403.pdf#page=167),
using normal closures. For each
occurring set of labels choose one marked reference \(r\) on
the same row with these labels. For \(q\ne r\) take
\[
 (\alpha_T)=\mathfrak q_T/\mathfrak r_T,\qquad
 \alpha_T\gg0,\qquad \alpha_T\equiv1\pmod{\text{finite modulus}} .
\]
Thus \(N\alpha_T=q/r\) and \(q/r\) is locally square on \(\Sigma\).

**Proposition (Quartic residue formula).**
For the reference lifts of (2) and the marked Frobenius \(g_q\),
\[
 (-1)^{\sum_{i\in T} b_i(q)}
  =(-1)^{\sum_{i\in T}\lambda_\sigma(z_{i,r}(g_q))}
       \left(\frac{\alpha_T}{\mathfrak Q_T}\right)_{L_T}.       \tag{3}
\]
The first factor uses fixed finite data. The second symbol
tests a generator at a different prime above the **same**
rational prime \(q\). In particular (3) does not assume that
this test is a Frobenius condition in a fixed field.

**Proof.**
Write \(\chi\) for the binary character of \(q/r\).
On \(\mathbb F_2\oplus W\) use the action
\(g(a,v)=(a,gv+a x_T(g))\). Take the Kummer cocycle of
\(\alpha_T\) in the permutation module of its four embeddings
and send the basis vector at \(v\) to \((1,v)\).
As in the [octic construction](HECKE_PRIME_SPIN.md#a-spin-in-degree-eight),
the resulting cocycle has the form \((\chi,U_T)\), with
\(dU_T=x_T\smile\chi\) by the action. The first coordinate
comes from the product of the square roots. At \(\Sigma\) the
permutation cocycle is a local coboundary by the ray conditions,
so \(U_T\) there is a coboundary plus a multiple of \(x_T\).
Away from \(\Sigma,q,r\) it is unramified. At \(q,r\) the
inertia value on a tame generator is \((1,0)\), since only the
prime at zero has odd valuation. Thus the correction
\(U_T\) is unramified at both places, where \(x_T\) vanishes.

First use \(T=\{i\}\), writing \(U_i\) for its correction.
Identify the underlying four-torsion groups of \(E_{p_i r}\)
and \(E_{p_i q}\) with actions differing by \((-1)^\chi\).
In the new action a lift is
\[
               z_{i,q}=z_{i,r}+U_i+\chi x_i ,
\]
where the last two summands lie in \(W\) and \(\chi x_i\) is
pointwise multiplication. Indeed the differential of the old
lift in the new action is \(\chi\smile x_i\), and
\(d(\chi x_i)=\chi\smile x_i+x_i\smile\chi\) in binary cochains.
At \(\Sigma\) the correction is locally Kummer because \(x_i\)
is, and the twist ratio is square. At \(r\) the lift is now
unramified on a good curve. At \(q\) it is unramified with
values in \(W\), since the old lift is unramified there by
good reduction and \(x_i=0\) locally. All other good odd places
have unramified lifts. Thus (2) applies.

To sum these identities observe that
\(U_T+\sum_{i\in T}U_i\) is a global \(W\)-cocycle. It satisfies
the base conditions away from the old \(p_i\), including at
\(2,431,\infty\) by the unchanged local conditions for singleton
classes. It therefore lies in the span of the old singleton
classes by the relaxed-space calculation. In fact one need
relax only at \(p_i\) for \(i\in T\), since the local corrections
at the other old primes are multiples of classes unramified
there, modulo coboundaries. Hence its localization at \(q\)
is zero. This permits replacing the sum of corrections by
\(U_T\) in the coinvariants. Finally applying \(\lambda_\sigma\)
to the permutation cocycle on \(g_q\) sums the two square-root
signs in the quadratic orbit. Their product telescopes to the
action of \(g_q^2\) on one root, exactly the residue symbol
in (3). This proves the formula for any of the allowed choices.

## The distribution under short character sums

**Theorem (First bits on bare rows under (C)).**
Assume that for each fixed integer \(k\ge3\) the sum of any
nonprincipal real Dirichlet character of modulus at most \(B^k\)
on any interval of length at most \(B\) is
\(O_k(B^{1-\delta_k})\) for some \(\delta_k>0\). This is
[(C), Koymans–Milovic §2.5](https://arxiv.org/pdf/1809.09597#page=7).
On any prescribed binary row the \(b_i(q)\) for \(i\in I\) are
jointly uniform, even after any further fixed positive-density
Frobenius restriction within the row. Hence among primes
\(q\equiv13\bmod3448\), a prescription of one of
\[
           V(p_iq)=0,\qquad V(p_iq)=2,\qquad V(p_iq)\ge4
\]
at each old vertex has relative density \(2^{-m-|I|}\), with
\(I\) the last two types together. This last density persists in
any further compatible reduced progression.

In particular every finite or countable simple graph has an
increasing realization on bare primes with \(V=0\) on edges and
\(V=2\) on every nonedge, under (C).

**Proof.**
We verify the asymmetry needed in the
[directed relation estimate, (6)–(8)](HECKE_PRIME_SPIN.md#the-relation-on-embeddings).
The Galois hypothesis and inverse exclusions of Koymans–Milovic's Theorem 1
would preclude invoking that theorem directly. Fix a nonempty
\(T\subseteq I\). Enlarge a fixed finite Galois field \(M\)
to contain the label fields, reference cocycles with their
actions, and any extra Frobenius tests. Omit finitely many
ramified and reference primes. Fix a Frobenius representative
\(g\) in \(G=\operatorname{Gal}(M/\mathbb Q)\) on the row, with
the normalization used in (3). Choose the representative above
the one fixed before adjoining the reference lifts. Then \(J=M^{\langle g\rangle}\)
contains \(L_T\). Count the degree-one primes of \(J\) with
Artin symbol \(g\) in \(M/J\). Each rational prime of this class
occurs \(|C_G(g)|/|\langle g\rangle|\) times by counting cosets.

On the embeddings \(G/\langle g\rangle\) give the identity
coset the outgoing neighbours
\[
        h\langle g\rangle\quad\text{with}\quad
                       \lambda_\sigma(x_T(h))=1.
\]
Right multiplication by \(g\) fixes \(x_T(h)\) and left
multiplication acts on it by \(\sigma\), preserving its projection.
Thus translation defines a \(G\)-invariant relation without loops.
Let \(t\) generate \((\sigma-1)W=W^\sigma\).
Choose \(h\) with \(x_T(h)=t\) and residual action \(s\) moving
\(t\). This is possible even in the enlarged field by surjectivity
onto the affine group. The forward test is zero and the reverse
test is one since \(x_T(h^{-1})=s^{-1}t\notin\langle t\rangle\).
This gives an asymmetric edge.

For clarity, let \(\mathfrak p\) be one of the counted primes,
\((\pi)=\mathfrak c\mathfrak p\) with a fixed inverse ideal
representative in each class. The ideal
\(N_{J/L_T}(\mathfrak c)\mathfrak r_T\) is principal, say
\((d)\). Thus \(\alpha_T=uN_{J/L_T}(\pi)/d\) with \(u\) a unit
chosen from finitely many possibilities by residues and signs.
Representatives can avoid the old modulus. The norm to
\(\mathbb F_q\) at \(\mathfrak Q_T\) multiplies the conjugates
in the two indicated fibres, giving exactly the numerator
\(\prod_{1\to j}\pi_j\) in (6) of the cited estimate. The
contribution of \(u/d\) is a fixed quadratic ray character
for each choice, since the product on that orbit is fixed by
\(g\). The Artin condition is also a ray condition since \(M/J\)
is cyclic. Together with the fixed first factor in (3) these are
the permitted finite weights. The corrected value is independent
of the generator by (3), as required for averaging over units.

The linear estimate (7) uses (C), and the bilinear estimate (8)
and prime isolation now give mean zero for (3) on this piece.
Summing the pieces and applying binary Fourier inversion proves
the first assertion. Multiply by the [binary row density](HECKE_RADO_VALUES.md)
\(2^{-m}\) for the stated progressions. For \(I=\varnothing\)
only this binary result is needed. A positive density for each
fixed request lets us choose the next prime beyond any finite
cutoff, proving the graph assertion by induction. No uniformity
as the prefix grows is required.

## Nine rows on two fixed primes

**Proposition (A bounded exact row and all three-vertex graphs).**
For the fixed pair \(13,3461\), every vector of normalized
valuations in \(\{0,2,4\}^2\) occurs. Here are the weights
\(k=V/2\) and the actual normalized central values.

| \(k_{13}\) | \(k_{3461}\) | \(q\) | \(B(13q)\) | \(B(3461q)\) |
|---:|---:|---:|---:|---:|
| 0 | 0 | 189653 | 441 | 2809 |
| 0 | 1 | 41389 | 361 | 324 |
| 0 | 2 | 72421 | 441 | 784 |
| 1 | 0 | 75869 | 4 | 25 |
| 1 | 1 | 630997 | 3844 | 7396 |
| 1 | 2 | 10357 | 100 | 144 |
| 2 | 0 | 158621 | 144 | 625 |
| 2 | 1 | 455149 | 16 | 484 |
| 2 | 2 | 1182677 | 16 | 400 |

The old pair has \(B=9\), so this realizes every three-vertex
weight array in \(\{0,1,2\}\) containing a zero, up to relabelling.
For the edgeless three-vertex graph take \(13,10357,75869\).
The remaining pair has \(B(10357\cdot75869)=1764\), giving
weight one on all three pairs. This proves the valuation-two
graph assertion through three vertices without (C). As a control,
\(B(13\cdot96557)=0\), which has infinite valuation.

**Proof and replay.** For \(D=pq\) use the
[calibrated formula (5)](HECKE_RADO_VALUES.md#exact-examples-without-the-general-bsd-assumption)
with \(Y=2X_+/R(1)\). Both \(Y\) and \(\chi_D\) are even, and
the two Tamagawa factors are two each, so
\[
        B(D)=\tfrac14\sum_{1\le a\le D/2}\chi_D(a)Y\{\infty,a/D\}.
\]
The [driver](hecke-slice-profiles/replay/check_rado_prime_rows.py)
replays the [reference symbols](hecke-slice-profiles/replay/check_rado_values.py),
checks primality, progression, distinctness in each twist, all
nine requests and every [cubic unit bit](hecke-slice-profiles/replay/check_selmer_line.py).
It compares the sums for \(13\) against \(3461,10357,96557\)
with direct GP evaluations on the full residue interval.

The [integer summation](hecke-slice-profiles/replay/rado_prime_rows.cpp)
starts with the path from infinity to zero, then uses consecutive
continued fraction convergents as matrix columns. Negate the
second column when necessary to obtain determinant one. The bottom
row modulo 431 up to scaling selects the Manin value since the
left cosets of \(\Gamma_0(431)\) are indexed by that row.
The denominators are at most \(D<4.1\cdot10^9\) and at least double
every two steps after the initial unit, so fewer than 70 path
values of absolute value at most 100 are added per summand.
Even the sum of absolute values fits signed 64-bit arithmetic.
The Legendre tables use the nonzero squares at the two primes.

From the repository root with Python 3.12.3, PARI/GP 2.15.4 and
g++ 13.3.0 with OpenMP, the internal replay returned
“21 exact bare pairs passed, all 9 rows and the valuation-two triangle”.

~~~sh
OMP_NUM_THREADS=6 python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_prime_rows.py
~~~

## Further exact rows

For arbitrary old primes the next exact request \(V=4\)
requires the **second** bit to be one after \(b_i(q)=0\).
At that stage the four-Selmer lift on the new curve varies with
\(q\). Formula (3) only supplies the first test. Neither survival
of that test nor the nine examples imply an exact higher law.
The [three target statements](HECKE_RADO_COLOURS.md#what-remains-on-prime-vertices)
distinguish finite rows, graph realizations and the auxiliary budget.
