# Every binary linear code in one Fourier expansion

One integral cusp form of weight \(3/2\) on \(\Gamma_0(1724)\)
suffices. There are two ways to read a labelled binary code.

* At products of two distinct primes, one bit per coefficient
  suffices. Read whether the coefficient is \(2\bmod4\). A length
  \(m\) code uses just \(m+1\) primes including one fixed marker.
* On a multiplicative cube of indices, the minimum 2-adic valuation
  occurs exactly on the code. The valuation counts failed parity
  checks up to an additive constant. The coordinate primes can be
  fixed before choosing the code.

The first construction uses the [ordinary comparison at 431](../arithmetic/HECKE_431_ORDINARY.md).
The second uses a common square in the indices and has a separate
proof by Hecke operators and a unit theorem of Zhai. Neither requires
a general BSD hypothesis. The [original Gram nullities](#the-original-gram-nullities-at-squarefree-indices)
also have a squarefree realization on the same form.

## The form and the uniform identity

Let \(E=[1,-1,1,-9,-8]\) of conductor \(431\), and write
\(a_p=p+1-\#E(\mathbb F_p)\) at good primes. Use the
[Brandt line and sign in (9)](../arithmetic/HECKE_PRIME_SPIN.md#an-independent-coefficient-test).
In the definite quaternion algebra ramified at \(431,\infty\), take
the left orders \(O_i\) of representatives of the right ideal classes
of a maximal order. Put \(w_i=|O_i^\times|/2\). The primitive integral
Hecke eigenfunction \(f_i\) of \(E\) has value 3 at the class with
\(w_i=3\). Fix once and for all
\[
 g(z)=\frac12\sum_i\frac{f_i}{w_i}
       \sum_{v\in(\mathbb Z+2O_i)\cap B^0} q^{\operatorname{nrd}(v)}
     =\sum_{n\ge1} c(n)q^n,\qquad q=e^{2\pi iz},
\]
where \(B^0\) denotes the trace-zero space. Thus \(c(n)=C(n)\)
in (9).

**Proposition (One theta eigenform).**
The form \(g\) belongs to
\(S_{3/2}(\Gamma_0(1724))\) with trivial character, has integral
coefficients and \(c(3)=1,\ c(23)=-1\). For every positive odd
squarefree \(d\equiv3\bmod4\) with \((-d/431)=-1\), and every
positive squarefree \(P\) prime to \(2\cdot431d\), one has
\[
 \begin{aligned}
 c(dP^2)&=c(d)\prod_{p\mid P}\left(a_p-\left(\frac{-d}{p}\right)\right),\\
 c(dP^2)^2&=\frac{L(E^{(-d)},1)}{\Omega_{E^{(-d)}}}
           \prod_{p\mid P}\left(a_p-\left(\frac{-d}{p}\right)\right)^2 .
 \end{aligned} \tag{1}
\]
The real period integrates the absolute minimal differential over
the whole real curve. All finite Euler factors are included.

**Proof.** Apply [Pacetti–Tornaría, §§1.4–1.5, Propositions 1.7,
1.10 and 1.11](https://arxiv.org/pdf/math/0606578#page=6) to
the degree-zero vector \(\sum_i(f_i/w_i)[I_i]\). Conjugating ideals
exchanges the left and right conventions and preserves subideal
indices. The class pairing has diagonal \(w_i\), hence these are
exactly the coordinates dual to evaluation by \(f_i\). The map
\(x\mapsto 2x-\operatorname{tr}x\) identifies \(O_i/\mathbb Z\)
with the displayed lattice, with norm minus the discriminant of \(x\).
In their notation \(\Omega(O_i)=1\) and \(L(O_i)=431\). Indeed at
split places the matrix order has an element of discriminant one
and is self-dual for trace. At 431 the integers of the unramified
quadratic subfield contain an element of unit discriminant. Writing
the maximal order there as \(R+R\pi\) for those integers \(R\)
and a quaternion uniformizer \(\pi\) with \(\pi^2=431\) acting by
conjugation on \(R\), its trace dual is \(R+R\pi^{-1}\), of norm
ideal \(431^{-1}\mathbb Z_{431}\). This gives level \(4\cdot431\).
The [finite Brandt calculation](../arithmetic/HECKE_PRIME_SPIN.md#replaying-the-table)
gives \(w_i\mid f_i\) and \(\sum_i f_i/w_i=0\). Opposite vectors
pair off at positive norm. The cited theta map therefore gives an
integral cusp form with \(T(p^2)\)-eigenvalue \(a_p\) for
\(p\nmid 2\cdot431\). For \(p\nmid n\), Proposition 1.7 gives
\(c(np^2)=(a_p-(-n/p))c(n)\). Previously introduced squares do
not affect the symbol at a fresh prime. This proves the first line.

For the second use the [absolute calibration (11)](../arithmetic/HECKE_PRIME_SPIN.md#absolute-central-values-and-full-group-orders),
including its two small norm counts. In [Cai–Shu–Tian, Theorem 1.2](../arithmetic/sources/cai-shu-tian-explicit-waldspurger.pdf#page=6)
the discriminant is always \(-d\), the class character is trivial
of conductor one, the nonsplit set is \(431,\infty\), the local
level exponent at 431 is one and no prime divides both level and
discriminant. The two orientations give equal class sums. The
factor \(1/2\) in \(g\) removes this duplication and the quadratic
unit index in the class sum cancels the unit factor in their formula,
including at \(-3\). The same constant is fixed by the twist at
\(-3\) for every \(d\). There is no restriction on the number of
factors of \(d\). In particular we never apply the fundamental
discriminant formula to \(-dP^2\) when \(P>1\).

## One bit at products of two primes

**Theorem (Squarefree pair readings modulo four).**
Fix \(p_*=17\). For every labelled binary linear code
\(C\le\mathbb F_2^m\) of dimension \(b\) there exist distinct primes
\(p_1,\ldots,p_m\), different from 17, such that the bits
\[
           \mathbf1_{\{c(p_u p_v)\equiv2\bmod4\}},
           \qquad u\ne v\text{ in }\{*,1,\ldots,m\},
\]
recover \(C\) in two rounds of \(m+b(m-b)\) calls. The decoder knows
only \(m\) and the indexed bits. More generally the bit on products
of primes from opposite classes modulo four realizes every finite
bipartite graph.

**Proof.** Restrict to odd primes with \((p/431)=-1\), including
17. On primes from opposite classes modulo four, \(D=-pq\) is
fundamental, \((D/431)=-1\), and \(D=p^*q^*\) with
\(p^*=(-1/p)p\). By (1) and the
[central-value graph at 431](../arithmetic/HECKE_RADO_VALUES.md),
\[
 c(pq)\equiv2\bmod4
 \ \Longleftrightarrow\ v_2(c(pq))=1
 \ \Longleftrightarrow\ v_2(L(E^{(D)},1)/\Omega_{E^{(D)}})=2
 \ \Longleftrightarrow\ A_{pq}=1 .
\]
Here \(A\) is the Selmer adjacency matrix and \(v_2(0)=+\infty\).
Indeed the two Tamagawa factors are both two, and the
[ordinary comparison (6)](../arithmetic/HECKE_431_ORDINARY.md)
makes the normalized quotient a unit exactly at zero two-Selmer.
At a pair this is exactly invertibility of its adjacency matrix.
For same-class pairs \(pq\equiv1\bmod4\), so \(c(pq)=0\) since
the norms in \(g\) are negatives of discriminants modulo four.
No positive twist formula is required.

The [extension property in progressions](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
allows each successive prime to have either prescribed residue
\(1,3\bmod4\) and any adjacency pattern on earlier vertices.
The modulus four is coprime to 431. Thus either side of a bipartite
graph may be chosen first, including any fixed vertices on that
side. Across the two sides the coefficient bits give the prescribed
edges and within a side they vanish.

Apply this to the [marked graph of a systematic generator](CODE_L_VALUES.md#a-marked-graph-on-the-coordinates).
Choose an information set \(B\) for \(C\). Give its labels primes
\(3\bmod4\), and the other labels and the marker primes \(1\bmod4\).
Join the marker to all of \(B\). For each \(i\in B\) join \(i\) to
the outside labels in the support of the unique codeword restricting
to the \(i\)-th unit vector on \(B\). The first \(m\) bits at the
marker recover \(B\). The \(b(m-b)\) cross bits then give the rest
of those basis words with their labels. This also covers zero and
full codes and length zero. There is no need to make the nonedges
nonvanishing or to adjust their pairings.

**Example.** Use the marker 17 and coordinates \(7,37,89,101\).
The only possibly nonzero coefficients are
\[
 (c(7\cdot17),c(7\cdot37),c(7\cdot89),c(7\cdot101))
                    =(-2,-2,-6,8).
\]
The marker gives the first coordinate as the basis. The three
remaining bits are \(1,1,0\), recovering \(\langle1110\rangle\).

## The squarefree parts are units

Choose distinct primes \(r_j\nmid 2\cdot23\cdot431\) congruent to
one modulo four acting by three-cycles on \(E[2]\). An odd trace at
a good odd prime is equivalent to this condition. The residual image
is \(S_3\) with quadratic subfield \(\mathbb Q(\sqrt{-431})\)
by the [base descent](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
The quadratic field differs from \(\mathbb Q(i)\), so the three-cycle
and the congruence can be imposed together by
[Chebotarev, Theorem 3.1](../arithmetic/sources/lenstra-chebotarev-density-notes.pdf#page=3).
Write \(x\in\mathbb F_2^m\) as a column of bits and put
\[
             d_x=23\prod_{j:x_j=1} r_j .
\]
We have \(a_{23}=1\) by counting points, so 23 is also a three-cycle.
Every such prime \(r\) satisfies \((r/431)=(-431/r)=1\).
Consequently \(d_x\equiv3\bmod4\) and \((-d_x/431)=-1\).

**Lemma (Odd coefficients on the entire cube).**
For all these choices \(v_2(c(d_x))=0\) for every \(x\).

**Proof.** Put \(T=E^{(-23)}\). Its quotient \(L(T,1)/\Omega_T\)
equals one by (1). We apply [Zhai, Theorem 1.1](https://arxiv.org/pdf/1409.0231#page=2)
to the optimal curve \(A\) in the isogeny class of \(T\). Here are
the checks needed to pass between the two curves.

A least-degree rational isogeny from \(T\) to \(A\) has odd degree.
Otherwise its kernel intersects \(T[2]\) nontrivially, hence contains
all of \(T[2]\) by irreducibility, so the isogeny factors through
multiplication by two. Thus \(A[2]\simeq E[2]\), with no rational
fixed vector and with complex conjugation a transposition. In
particular \(A\) has negative discriminant. The same odd-degree
isogeny comparison applies after every common twist. The pullbacks
of minimal differentials under the isogeny and its dual have integral
multipliers by extension to Néron models. Their product is the odd
degree. On the connected real groups each map is a covering of odd
degree, since the real kernel is a subgroup of the geometric kernel.
Integrating shows that the ratio of periods is a 2-adic unit.
The full periods equal the least positive real periods here.

The conductor of \(A\) is \(431\cdot23^2\), odd. Its Manin constant
is a unit at two by [Česnavičius, Theorem 1.2](../arithmetic/sources/cesnavicius-manin-semistable.pdf#page=2),
which at two requires only \(4\nmid N\). Isogeny invariance of the
\(L\)-function and the preceding comparison give the required unit
at \(A\). For a nonempty support the positive product
\(M=d_x/23\) is prime to this conductor, is one modulo four and
has every prime inert in the cubic field of a nonzero two-torsion
point of \(A\). Thus Zhai gives a unit at \(A^{(M)}\), hence at
\(T^{(M)}=E^{(-d_x)}\). Equation (1) gives the assertion. The
empty support was the calibration at 23. This uses only the
nonvanishing and valuation theorem, with no BSD assumption.

## One Hecke factor per check

**Theorem (Binary syndromes in one Fourier expansion).**
Fix any \(m\ge0\) and **any** coordinate primes as above, before
the choice of code. For every \(h\ge0\), binary \(h\times m\)
matrix \(H\) and \(\epsilon\in\mathbb F_2^h\), there is a product
\(P\) of \(h\) distinct odd primes outside \(431\prod_j r_j\cdot23\)
such that simultaneously
\[
             \boxed{v_2(c(P^2 d_x))=h+\operatorname{wt}(Hx+\epsilon)}
             \qquad(x\in\mathbb F_2^m).                         \tag{2}
\]
All these coefficients are nonzero. The weight counts nonzero
coordinates. In particular every labelled code \(C\le\mathbb F_2^m\)
is the exact minimum set on such a cube, using at most \(2m+1\)
primes in all. One can always take the minimum to be \(m\).

**Proof.** At 3 one has \(a_3=3\). In \(\mathbb Q(E[8])\) prescribe
the Frobenius conjugacy class at 3 for each new prime \(p_i\).
This forces \(a_{p_i}\equiv3\bmod8\) by the good-prime Frobenius
polynomial. Simultaneously prescribe
\[
       (-23/p_i)=(-1)^{\epsilon_i},\qquad
       (r_j/p_i)=(-1)^{H_{ij}}\quad(1\le j\le m).              \tag{3}
\]
Indeed the field generated by the square roots of \(-23,r_1,\ldots,r_m\)
has independent signs by the distinct prime valuations. Every
nontrivial quadratic subfield ramifies at one of these odd primes.
The 8-division field is unramified there since the curve has good
reduction and its 8-torsion extends as a finite étale group.
A nontrivial intersection would contain a quadratic subfield.
Thus the Galois group of the compositum is a direct product and
Chebotarev supplies infinitely many choices for each row, even with
repeated rows. Use distinct primes and set \(P=\prod_i p_i\).

In (1) the symbol at \(p_i\) is now \((-1)^{(Hx+\epsilon)_i}\).
For a trace congruent to 3 modulo eight, subtracting \(+1\) gives
valuation one and subtracting \(-1\) gives valuation two. Neither
factor can vanish. The lemma gives (2). Take \(\epsilon=0\) and
let the rows of \(H\) be a basis of \(C^\perp\). Then \(Hx=0\)
exactly for \(x\in C\). Pad with zero rows to \(h=m\) if desired.
For \(h=0\) use \(P=1\), also covering the length-zero code.

**Decoding without the primes.** In the padded construction a word
belongs to \(C\) precisely when \(c(P^2d_x)\equiv 2^m\bmod 2^{m+1}\).
For efficient recovery take the check basis in reduced row echelon
form before padding. Given only \(m\) and the indexed valuations,
subtract \(m\) to obtain the syndrome weights \(w(x)\). The
singleton and distinct pair readings suffice, at most
\(m+\binom m2\) nonadaptive calls. For every \(i\) with \(w(e_i)=1\),
recover a check row by setting entry \(i\) to one and entry \(j\ne i\)
to one exactly if
\[
                    w(e_i+e_j)=w(e_j)-1 .
\]
Indeed column \(i\) toggles just one syndrome bit. Every nonzero
check row has such a pivot column. Discard duplicate rows and take
the kernel on the original labels. Zero columns and repeated columns
cause no ambiguity. With no recovered rows the kernel is the full
space. This bounds queries, with no bound on prime sizes or on the
cost of evaluating a coefficient.

**Corollary (Integer tables up to shift and scale).**
For \(m\ge1\) keep the same \(d_x\). Given any integer function
\(F\) on the cube, one can choose \(P\) with
\[
 v_2(c(P^2d_x))-v_2(c(P^2d_0))
                 =2^{m-1}(F(x)-F(0)).                          \tag{4}
\]
In particular this applies to the Gram nullities below, without
a BSD input but potentially using many squared primes.

**Proof.** Put \(s_u=\sum_x F(x)(-1)^{u\cdot x}\). Orthogonality
of the binary characters gives the right side of (4) as
\(-\sum_{u\ne0}s_u [u\cdot x=1]\). For each nonzero \(u\) take
\(|s_u|\) copies of the row \(u\), with offset one if \(s_u>0\)
and zero otherwise. Subtract the empty reading in (2). An offset
one reverses the sign of that row's contribution, proving (4).

## The original Gram nullities at squarefree indices

Write \(V\) for a generator with \(b\) independent rows and
\(d(J)=\operatorname{nullity}_{\mathbb F_2}(V_JV_J^{\mathsf T})\)
for \(J\subseteq[m]\). The following argument explains how to
use the [central-value construction](CODE_L_VALUES.md#the-reading-and-the-code)
on the same form. Arbitrarily changing signs of previously chosen
twists could change their pairings. We set the sign before choosing
the primes that adjust the pairings.

**Proposition (A negative family for the whole cube).**
There are pairwise coprime odd positive squarefree blocks
\(n_0,\ldots,n_m\), with \(n_j>1\) for \(j>0\), for which every
\(n_J=n_0\prod_{j\in J}n_j\) satisfies the hypotheses on \(d\) in
(1). The twists \(T_J=E^{(-n_J)}\) simultaneously have rank zero and
elementary two-primary Tate–Shafarevich group of dimension \(2d(J)\).
One can arrange that the number \(2t_J\) of transposition primes
dividing \(n_J\) is a multiple of \(2(m+1)\). Then
\[
    \prod_p c_p(T_J)=2^{2t_J},\qquad
    T_J(\mathbb Q)_{\rm tors}=0,\qquad
    L(T_J,1)/\Omega_{T_J}=c(n_J)^2 .                             \tag{5}
\]

**Proof.** Use the [enlarged graph](CYCLE_COVERS.md#one-prime-for-all-the-rank-zero-specialisations)
with its \(2b\) base vertices, one pair per coordinate and additional
pairs for the subset indicators. Each block contains an even number
of vertices. In each block add at most \(m\) disjoint isolated edges
to make the number of pairs divisible by \(m+1\). Both endpoints
are present or absent together. Their adjacency matrix is invertible,
so these new coordinates are always zero in the kernel.
Realise the graph by the [progression version of the Selmer graph](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
using transposition primes \(1\bmod8\), avoiding 23. This is compatible
by the Chinese remainder theorem at 431. Each resulting positive
product \(Q_J\) of graph primes has \((Q_J/431)=1\).

Now use \(-23Q_J\) as the initial discriminant for **every** subset.
The additional twist by \(-23\) preserves the marked Selmer spaces.
At 23 the three-cycle gives zero local \(H^1\) by local duality and
the local Euler characteristic. At graph primes the ramified line
is independent of the unit part. At two the extra factor is a square,
at 431 use unramified twisting with multiplicative discriminant
valuation one, and at infinity use negative curve discriminant.
At the other good primes the twist is unramified. These are precisely
the [unchanged local conditions](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
The vertex coordinates and hence the direct sum of exterior squares
in the enlarged-graph proof are unchanged. Apply the
[joint first pairing theorem](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
to this new finite list. One fresh positive three-cycle prime \(\ell\)
locally square at all bad places and two makes all pairings perfect.
Put \(23\ell\) in the base, so \(n_J=23\ell Q_J\). The radical and
Kummer argument gives exactly the stated groups and ranks, including
the zero-dimensional cases.

Now \(n_J\equiv3\bmod4\) and \((-n_J/431)=-1\) since the graph
primes occur in even number and both other primes are three-cycles.
For the [minimal equation and local indices](../arithmetic/HECKE_RADO_VALUES.md#passing-to-central-values)
the discriminant is \(-431n_J^6\). The good cubic at each prime of
\(n_J\) has one rational root for a transposition and none for a
three-cycle. The simple-root step of [Tate's algorithm](../arithmetic/sources/cremona-modular-elliptic-curves-chapter3.pdf#page=6)
gives \(c_p=2,1\) respectively. At 431 type \(I_1\) gives one.
There is no rational two-torsion, and odd torsion injects into a
group of order two or four at two. Apply (1) with \(P=1\) to get (5).

**Theorem (Squarefree readings of all Gram nullities).**
On the preceding negative family one has
\[
       v_2(c(n_J))=t_J+d(J),\qquad
       v_2(c(n_J))\bmod (m+1)=d(J).                              \tag{6}
\]

**Proof.** Each \(-n_J\) is an odd fundamental discriminant prime to
431. By Kummer the full two-power Selmer group of \(T_J\) is its
two-primary Tate–Shafarevich group since the rank is zero.
Its length is \(2d(J)\) by elementarity. Apply the
[ordinary two-part comparison](../arithmetic/HECKE_431_ORDINARY.md)
to (5). This gives \(2v_2(c(n_J))-2t_J=2d(J)\), including
nonvanishing by finiteness of the right side. The padding makes
\(t_J\) divisible by \(m+1\), and \(0\le d(J)\le b\le m\).
Only the indexed coefficients and length are needed. Twice the
least nonnegative residues feed the [greedy basis and exchange
decoder](CODE_L_VALUES.md#the-reading-and-the-code), using at most
\(1+m+b(m-b)\) calls. The two-part comparison is the additional
arithmetic input beyond (1). Alternatively the two rank-zero BSD
inputs described with that decoder each suffice conditionally.

## Direct counts and scope

For a small example take \(r=(29,97,53)\) and \(P=3\cdot5\).
The two rows are \(101,011\). The traces \(a_3=3,\ a_5=-3\) and
symbols \((-23/3)=1,\ (-23/5)=-1\) give the same one-bit valuation
rule at both primes, with the two signs reversed at 5. In order of
subset mask with the first label in the low bit, direct counts give

| Mask | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| \(c(d_x)\) | −1 | −3 | 9 | 5 | 1 | −3 | −11 | 7 |
| \(c(225d_x)\) | 4 | 24 | −72 | −80 | −16 | 24 | 88 | −28 |
| \(v_2(c(225d_x))\) | 2 | 3 | 3 | 4 | 4 | 3 | 3 | 2 |

The minimum selects \(000,111\). Run
`sage -python research/combinatorics/replay/check_code_theta.py`
from the repository root. With Sage 10.9 and g++ 13.3.0 the internal
run rebuilt the Brandt line and used the [integer lattice enumerator](../arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp)
at all ten pair products in the first example and all 32 indices \(k^2d_x,\ k=1,3,5,15\). It compared the latter counts
with the signed Hecke products and checked the decoder on all 3,290
reduced check spaces of lengths zero through six. The latter test
uses binary weights only. These finite controls do not prove universality
or verify the general ordinary comparison used in (6). The squarefree proof
uses the larger graph with independent pairings and requires no
polynomial bound on its size. No priority or independent review
claim is made.
