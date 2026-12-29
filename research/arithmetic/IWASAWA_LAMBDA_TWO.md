# Detecting cyclotomic λ equal to two at the first layer

Let \(n>0\) be squarefree with \(n\equiv7\bmod12\). Take
\(t=-n,\ K=\mathbf Q(\sqrt t),\ U=\mathbf Q(\zeta_9)^+\) and \(K_1=KU\).
Write \(\lambda=\lambda_3(K)\) for the cyclotomic invariant. All field
means and probabilities are uniform over these \(n\le X\), unless
a weight is specified.

**Positive lower density for \(\lambda=2\) remains open here.**
There are two contributions, from base three-ranks one and two.
Equation (2) gives an exact formula for the first. For both together
there is a single nonnegative count on the existing pencils. Keep pairs
of lines with zero determinant pairing. On these pairs it suffices to
show that the sum of Jacobi symbols \(\psi_n(b)=\left(\frac b n\right)\)
\[
                    S(n)=\sum_{b<n/9,\ b\ge1}\psi_n(b)
\]
is nonzero modulo three a positive fraction of the time. This test
needs no rank cutoff. We prove an asymptotic for degree-nine fields
attached to \(V_2\) and a distribution theorem for nearby cutoffs.
The latter leaves the value at the specified endpoint undecided.

The [divided theta coefficient](#the-quadratic-coefficient-and-the-conductor-27-theta-series)
gives \(-S(n)\bmod3\) on the marked pairs. A single Hecke operator
then gives [a test using thirteen separate support counts](#hecke-action-and-the-density-test).
Even without removing square multiples, a lower mean above \(1/80\)
in (21) would suffice.

[Ellenberg–Jain–Venkatesh, Conjecture 1.3](https://www.math.ias.edu/~akshay/research/ejv.pdf)
predicts \(3^{-2}\prod_{i>2}(1-3^{-i})\) in the full nonsplit family.
It does not specify this progression. Here three is inert.
[Jha–Kundu–Laxmi–Washington, Theorem 5.1 and Corollary 5.2](https://arxiv.org/pdf/2610.10452v1)
give the relevant rank test. Their Heuristic 6.2 assigns conditional
mass \(2/9\) at base rank one in their family. We use no such distribution.

## Two contributions to the density

Write \(A_i=\mathrm{Cl}(K_i)[3^\infty]\) with \(K_0=K\),
\(H=|\mathrm{Cl}(K)[3]|=3^r\) and \(\Delta=\mathrm{Gal}(K_1/\mathbf Q)\).
Let \(\gamma\) fix \(K\) and act on \(U\) via \(\zeta_9\mapsto\zeta_9^4\).
Put \(T=\gamma-1\). For \(j=1,2,3\) set
\[
 V_j=\mathbf F_3[T]/T^j,\quad
 Y_j=\#\mathrm{Surj}_{\Delta}(A_1,V_j),\qquad
 P=(H-1)(H-3).
\]
On every target \(\gamma\) acts by \(1+T\) and the involution over
\(U\) acts by \(-1\). Let \(Z\) count pairs of lines in the two
base spaces of [the mixed pencil](HECKE_THREE_PRIMARY_PENCILS.md#cancellation-for-the-difference)
on which \(R=C-D\) vanishes. This tests one entry, without requiring
either line to be in the radical.

**Theorem (First-layer identities).**
Put
\[
   B=Y_2\mathbf1_{H\ge9}+\tfrac13Y_3\mathbf1_{H=3},
   \qquad m=(H-1)/2.
\]
Then
\[
\begin{aligned}
  6\mathbf1_{H=3,\lambda=2}&=Y_2-B,\\
  \mathbf1_{\lambda=2}
    &=\tfrac16(Y_2-B)+\mathbf1_{H=9,Y_2=0},\\
  Z&=Y_2/6+P/12,\\
  Z>0&\ \Longleftrightarrow\ \lambda\ge2,\qquad
  Z=m\quad(\lambda=2).                                      \tag{1}
\end{aligned}
\]
In particular
\[
 \liminf_X\Pr_X(H=3,\lambda=2)
      =\tfrac16(1-\limsup_X\mathbf E_X B),\qquad
 \lim_X\mathbf E_X Z=\tfrac14,\qquad
 \limsup_X\Pr_X(\lambda=2)\le\tfrac3{16}.                       \tag{2}
\]

*Proof.* We recall the block argument of Jha et al. to include both
directions of the rank test. By the
[minus control and characteristic ideal calculation](HECKE_THETA_HIGHER_RANK.md#the-signed-scalar-by-cyclotomic-specialization)
and [the real class number calculation](HECKE_THREE_PRIMARY_TWISTS.md#the-linear-iwasawa-coefficient-and-the-two-cubic-actions),
the minus norm limit is free of rank \(\lambda\) over \(\mathbf Z_3\),
and at levels zero and one it gives the full \(A_i\) by coinvariants.
In particular its reduction modulo three is a sum of nilpotent blocks
of lengths \(a_1,\ldots,a_r\) adding to \(\lambda\). Indeed the action
factors through a finite three-group there, and quotienting by \(T\)
gives \(A_0/3A_0\). Passing to \(A_1/3A_1\) truncates each length at
three since \((1+T)^3-1=T^3\) in characteristic three. Thus
\(\lambda=2\) exactly when the first-layer rank is two, including
the case of two blocks of length one.

Let \(s=\#\{i:a_i\ge2\}\) and \(d=\#\{i:a_i\ge3\}\). Maps from a
block of length \(a\) to \(V_j\) have \(3^{\min(a,j)}\) choices.
Nonsurjections land in \(TV_j\). Hence
\[
 Y_1=H-1,\qquad Y_2=H(3^s-1),\qquad
 Y_3=H3^s(3^d-1),\qquad |A_1/3A_1|=H+Y_2+Y_3.                 \tag{3}
\]
For \(H=3\) the pairs \((Y_2,Y_3)\) are \((0,0),(6,0),(6,18)\)
at \(\lambda=1,2,\ge3\) respectively. For \(H=9\) the rank stays
two exactly when \(s=0\). Higher base ranks cannot contribute.

By [the proof of (24a)](HECKE_THREE_PRIMARY_PENCILS.md#an-exact-first-layer-mean)
the right radical has \(3^s\) elements. A line in it gives \(m\)
partners. Any other line gives \((H/3-1)/2\) when \(r>0\). This gives
\(Z=(2Y_2+P)/12\), also true at \(r=0\). It is positive exactly for
\(r\ge2\) or \(s>0\). At \(\lambda=2\) it is one or four as asserted.

The [pencil mean (24a)](HECKE_THREE_PRIMARY_PENCILS.md#an-exact-first-layer-mean)
gives \(\mathbf E_X Y_2\to1\), and the
[quadratic moments](HECKE_THREE_SELMER_AVERAGES.md#the-progression-and-the-two-discriminants)
give \(\mathbf E_X P\to6-4\cdot2+3=1\). Use (1) and
\(\mathbf1_{H=9}\le P/48\). No limit for \(B\) or separate
interchange of upper limits is needed. \(\square\)

### A test with unrestricted surjections

Let \(Y_{21}\) and \(Y_{111}\) count equivariant surjections onto
\(V_2\oplus V_1\) and \(V_1^3\). Then
\[
 \begin{aligned}
  6\mathbf1_{H=3,\lambda=2}
     &\ge Y_2-\tfrac13Y_3-\tfrac16Y_{21},\\
 48\mathbf1_{H=9,\lambda=2}
     &\ge P-\tfrac49Y_{21}-\tfrac1{18}Y_{111}.                 \tag{4}
 \end{aligned}
\]
Indeed \(Y_{21}=(H-3)Y_2\), since after the first surjection the
additional functional must be independent of its reduction modulo
\(T\). Surjectivity modulo \(T\) suffices by nilpotence. Similarly
\(Y_{111}=(H-9)P\). For \(H\ge9\), \(Y_{21}\ge6Y_2\), and for
\(H=9,\ s>0\) it is at least 108. For \(H\ge27\),
\(Y_{111}\ge18P\). This proves both inequalities. Each penalty
coefficient is necessary with the displayed leading terms, by testing
the length lists \((3),(2,1),(1,1,1)\).

In particular \(\limsup_X\mathbf E_X(2Y_3+Y_{21})<6\) suffices
for \(\limsup_X\mathbf E_X B<1\). If the upper limits of all three
new means are at most one, the lower densities are at least \(1/12\) and
\(1/96\), hence \(3/32\) in total. These are conditional deductions.
The three counts can grow cubically in \(H\), beyond the second
moment used in (2).

### Sharpness for the given moments

Keep the [size table in units of 1/432](HECKE_THREE_PRIMARY_TWISTS.md#density-and-a-signed-cubic-count),
writing \(G=|\mathrm{Cl}(\mathbf Q(\sqrt{-3t}))[3]|\) for the mirror size. The \(H=3\) rows
\(G=1,3\) have masses 120 and 60. The \(H=9\) rows \(G=3,9\)
have masses 8 and 1. Keep all other size labels unchanged.
Use the following three formal assignments. A triple in the last
two columns gives mass, block lengths, and the number \(k_0\) of
radical lines nontrivial at three. The second column gives the total
rank-one mass with the indicated longer block, split in ratio \(2:1\)
between the two mirror rows. All remaining rank-one blocks have length one.

| Example | Longer rank-one blocks | \(H=9,G=3\) | \(H=9,G=9\) |
|---|---|---|---|
| A | \(45\) of length 3 | \(6,(2,1),1\) and \(2,(2,1),0\) | \(1,(2,1),0\) |
| B | none | \(5,(2,2),3\) and \(1,(2,1),1\) and \(2,(2,1),0\) | \(1,(2,1),0\) |
| C | \(72\) of length 2 | \(8,(1,1),0\) | \(1,(1,1),0\) |

Indeed for \(H=9,G=3\) just one of the four lines is trivial at
three. The indicated radicals are realized by linear maps with those
kernels. For \(H=3\) the unique line is nontrivial locally exactly
when \(G=1\). In each example the totals of \(H k_0\) and of \(H\)
times the number of remaining radical lines are 144 and 72, giving
all three rows of (24). Both A and B have zero mass at \(\lambda=2\).
A attains \((\mathbf E Y_3,\mathbf E Y_{21})=(15/8,9/4)\), while
B has \((0,6)\). Thus even eliminating \(Y_3\) would not suffice
from these moments. C attains the upper bound \(3/16\). These are
tests of implication from size and determinant moments only. No
realization by number fields is claimed.

## A single sum on zero entries

For \(e=1,2,4\) put \(S_e(n)=\sum_{1\le b<en/9}\psi_n(b)\),
so \(S_1=S\). For any weight \(W\ge0\) of positive limiting mean
write \(\Pr_X^W(E)=\mathbf E_X[W\mathbf1_E]/\mathbf E_XW\)
for large \(X\).

**Theorem (Endpoint criterion).**
One has the exact tests
\[
 \begin{aligned}
 \lambda\ge2&\ \Longleftrightarrow\
                         S_1\equiv S_2\equiv S_4\pmod3,\\
 \lambda=2&\ \Longleftrightarrow\
                         S_1\equiv S_2\equiv S_4\not\equiv0\pmod3,\\
 B&=Y_2\mathbf1_{3\mid S},\qquad
 Z\mathbf1_{3\nmid S}=m\mathbf1_{\lambda=2}.                    \tag{5}
 \end{aligned}
\]
Thus with \(\beta_W=\limsup_X\Pr_X^W(3\mid S)\) and
\(p_2=\liminf_X\Pr_X(\lambda=2)\),
\[
 \liminf_X\Pr_X(H=3,\lambda=2)=(1-\beta_{Y_2})/6,\qquad
 \frac{1-\beta_Z}{16}\le p_2\le\frac{1-\beta_Z}{4}.              \tag{6}
\]
A second lower bound, stronger for \(\beta_Z<2/3\), is
\(p_2\ge (1-\beta_Z)/4-1/16\). In particular \(\beta_Z<2/3\)
implies a positive contribution even from base rank one.

*Proof.* Write \(h\) for the full class number of \(K\). Use
[the group-ring formula (17)](HECKE_THREE_PRIMARY_TWISTS.md#the-linear-iwasawa-coefficient-and-the-two-cubic-actions)
for \(\Theta=F_t(\gamma-1)\) with \(F_t(4^s-1)=L_3(s,\chi_{3n})\).
The three coefficients in the group basis are a permutation of
\[
                       2(h-S_e),\qquad e=1,2,4.                 \tag{7}
\]
To see this, choose \(1\le u\le8\) with \(u\equiv-en\bmod9\).
As \(e\) varies these give the three unit pairs \(\{\pm u\}\).
In the residue \(u\) write \(k=9j+u,\ 0\le j<n\), and
\(c=(en+u)/9\). Then \(\chi_t(k)=\psi_n(j+c)\) by reciprocity.
The constant \(u\) drops out since the complete character sum is
zero. Translating the index past the endpoint adds \(n\) to the
weight on residues \(0,\ldots,c-1\). Consequently
\[
 -\frac1{9n}\sum_{k\equiv u\bmod9,\ 1\le k\le9n} k\chi_t(k)
 =-\frac1n\sum_{b=1}^{n} b\psi_n(b)-S_e=h-S_e.
\]
The opposite residue gives the same answer by oddness and the zero
sum on each residue. This proves (7), with
\(S_1+S_2+S_4=2h\) by augmentation.

Modulo three the group algebra is \(\mathbf F_3[T]/T^3\).
Its \(T^2\)-line is generated by \(1+\gamma+\gamma^2\).
The order of \(\overline F_t\) is \(\lambda\) by the characteristic
ideal calculation, in all ranks. Hence \(\lambda\ge2\) means exactly
that the coefficients agree, in which case \(3\mid h\). Order
exactly two means their common residue is nonzero. Apply (1), since
on the support of \(Y_2\) one has \(\lambda\ge2\), and there
\(\lambda=2\) forces \(H=3\). On \(\lambda=2\), \(m\) is one or
four. Thus
\(\mathbf E_X[Z\mathbf1_{3\nmid S}]=\Pr_X(\lambda=2)+3\Pr_X(H=9,\lambda=2)\).
Use (2) and the upper mass \(1/48\) for \(H=9\).
For the cyclic contribution alone subtract at most \(4/48\)
from the weighted mean of successes. \(\square\)

For an exact formula with both contributions put
\(W_*=Y_2/6+P/48\). This is the number of stable elementary
quotients of dimension two counted by kernel. The two isomorphism
types have automorphism groups of orders six and 48 respectively,
and \(P\) counts the surjections to \(V_1^2\) by choosing two
independent functionals. On its support \(\lambda\ge2\), and at
\(\lambda=2\) the only kernel is \(3A_1\). Hence
\[
 \mathbf1_{\lambda=2}=W_*\mathbf1_{3\nmid S},\qquad
 p_2=\tfrac3{16}-\limsup_X\mathbf E_X[W_*\mathbf1_{3\mid S}].
\]
This form keeps both contributions in one limit even if their
separate frequencies oscillate.

With \(Z\) one can work directly with the marked integrals of
[the determinant average](HECKE_THREE_PRIMARY_PENCILS.md#cancellation-for-the-difference).
Impose \(R=0\) and retain a factor \(\mathbf1_{3\nmid S}\).
Every surviving pair of lines has four orientations. The factor
is independent of the primitive mark, so the absolute errors in
removing that mark are bounded by the unsigned errors there.
The determinant average gives the denominator \(1/4\)
in line units. The new numerator depends on the discriminant through
an interval of length growing with \(n\).

## A degree-nine family with a known main term

For \(j=2,3\) let \(N_j(n)\) count degree-nine fields \(E/\mathbf Q\)
up to \(\mathbf Q\)-isomorphism containing \(U\), of signed discriminant
\(-3^{12}n^3\), whose normal closure has degree \(6\cdot3^j\).
There is no choice of embedding of \(U\) in this count.
[Cohen–Morra, §§1.1 and 6, Corollary 6.2](sources/cohen-morra-2010-fixed-quadratic-resolvent-v1.pdf)
vary the relative conductor with quadratic resolvent fixed. Here
the relative conductor is one and the resolvent varies.

**Theorem (Nonic counts).**
For the stated squarefree progression,
\[
 N_j(n)=Y_j/6,\qquad
 \sum_{3^{12}n^3\le D} N_2(n)\ \sim\ \frac{D^{1/3}}{648\pi^2}.
                                                                    \tag{8}
\]
The sum ranges over the progression. A discriminant occurs just once
in the union of the two families exactly for \(H=3,\lambda=2\).
Equivalently the unique field then belongs to the degree-54 closure
family and has \(3\nmid S(n)\). In particular the proposed bound
is equivalent to a positive lower fraction of the fields counted by
the asymptotic having no other field of either type at their discriminant.

*Proof.* A line in \((A_1/3A_1)^\vee\) cuts out an unramified cyclic
cubic extension \(L/K_1\) by
[Artin reciprocity at modulus one](sources/milne-cft403.pdf#page=167)
(V.3.5–7, Example 3.9). The involution over \(U\) acts by inversion
on the class group at three, so \(L/U\) is Galois of group \(S_3\).
Its three cubic subfields over \(U\) are conjugate. Write \(E\) for
one of them. At primes above \(n\), inertia in \(L/U\) is of order
two acting by a transposition, and tame since \((n,6)=1\).
Elsewhere it is trivial. Thus the relative discriminant ideal of
\(E/U\) is \(n\mathcal O_U\). Complex conjugation at each real
place is a transposition, giving signature \((3,3)\). The discriminant
tower formula with \(\mathrm{disc}(U)=81\) gives the claimed sign and size.

Conversely suppose \(E\) has the prescribed discriminant and closure
degree. The normal closure \(\Omega/\mathbf Q\) contains \(K\) by
the square root of the discriminant, and \(K_1\) by the inclusion of
\(U\). Since \([\Omega:K_1]\) is odd, \(K_1/U\) is the only
quadratic subextension of \(\Omega/U\), as two would generate a
biquadratic extension. The cubic \(E/U\) cannot be cyclic since
its relative discriminant has norm \(n^3\), which is nonsquare
(a cyclic cubic has square discriminant ideal by the two inverse
characters). Its closure \(L/U\) therefore has group \(S_3\) and
quadratic resolvent \(K_1\). At every prime above \(n\) inertia must
act nontrivially on that resolvent and hence on the cubic letters.
This already accounts for the full norm \(n^3\), because \(U\)
is unramified at those primes. Every such exponent is one, so
inertia is a transposition. Elsewhere the closure is unramified,
since the cubic is. This proves \(L/K_1\) unramified. The square
discriminant assertion also follows from
[Milne, V.3.27](sources/milne-cft403.pdf#page=174).

The \(\mathbf Q\)-closure of \(E\) is the compositum of the three
conjugates of \(L\) over the three embeddings of \(U\). Its degree
over \(K_1\) is \(3^j\) exactly when the orbit of a defining character
spans dimension \(j\), equivalently when that character has exact
\(T\)-length \(j\). There are \(Y_j\) such characters, since a block
of length \(a\) has \(3^{\min(a,j)}\) elements killed by \(T^j\)
in its dual as well. Opposite characters give one line and every
orbit of lines of length \(j>1\) has size three. Indeed a stable line
would have trivial action of the element of order three. Two fields
are \(\mathbf Q\)-isomorphic precisely for the same orbit, since
any isomorphism preserves the normal subfield \(U\), and the
relative closure determines the cubic up to \(U\)-isomorphism.
This gives the factor six, also for \(j=3\).

Finally the [progression count](HECKE_THREE_SELMER_AVERAGES.md#the-progression-and-the-two-discriminants)
is asymptotic to \(3X/(4\pi^2)\). Use \(X=D^{1/3}/81\) and (24a).
For \(H\ge9\) every positive \(Y_j/6\) for \(j=2,3\) is a multiple
of three by (3). For \(H=3\) the combined count is zero, one or
four in the three cases of (3). Apply (5). \(\square\)

## Nearby cutoffs

One can prove a distribution statement arbitrarily close to the
cutoff in (5) if the number of shifts tends to infinity. Compare
[Lamzouri–Zaharescu, Theorems 1 and 3](https://arxiv.org/pdf/1104.4957).
They average over the full range of endpoints for a fixed prime,
or vary the prime and sum at a short initial list of primes.
Here the modulus is squarefree, all three endpoints move together,
and the weights can select a first-layer population.

For \(k\ge0\) put
\[
  \mathbf S_k(n)=
  \left(\sum_{1\le b\le\lfloor en/9\rfloor-k}\psi_n(b)\right)_{e=1,2,4}
       \bmod3\ \in\mathbf F_3^3 .
\]
An empty sum is zero.

**Theorem (Common shifts).**
For any integers \(L=L(X)\to\infty\) with \(\log L=o(\log X)\),
any \(v\in\mathbf F_3^3\) and any complex weights
\(|w_X(n)|\le H^2\),
\[
 \frac1L\sum_{k=0}^{L-1}\left|
 \mathbf E_X w_X(n)\big(\mathbf1_{\mathbf S_k(n)=v}-1/27\big)
 \right|=o(1),                                                   \tag{9}
\]
uniformly in the weights. In particular for \(W=Y_2\) or \(Z\)
the average over \(k<L\) of
\(\left|\Pr_X^W((\mathbf S_k)_1=0)-1/3\right|\) tends to zero.
Here the subscript 1 denotes the first coordinate. By (1) and (3),
\(Y_2,Z,W_*\le H^2\), so the assertion applies to \(W_*\) too.
This also holds for \(W=Y_2\mathbf1_{3\mid S}\) in unnormalized
form, regardless of the size of the loss.

*Proof.* Write \(\xi=\exp(2\pi i/3)\). Fix a nonzero frequency
\(u\in\mathbf F_3^3\) and put \(f_k=\xi^{u\cdot\mathbf S_k}\).
It suffices to show
\[
 \sup_{|c_k|\le1}\mathbf E_X H^2
       \left|L^{-1}\sum_{k<L}c_k f_k\right|^2=o(1).             \tag{10}
\]
Indeed choose the phases to align the individual weighted means,
apply Cauchy–Schwarz with \(\mathbf E_X H^2\to6\), and use Fourier
inversion on the 27 vectors.

For a fixed positive integer \(h\) consider the mean correlation
\[
    C_h(X)=L^{-1}\sum_{k<L-h}
       \left|\mathbf E_X H^2 f_{k+h}\overline f_k\right|.
\]
We show \(\lim_{h\to\infty}\limsup_X C_h(X)=0\).
The terms with \(n\le9(L+h)\) cost \(O((L+h)/X)\) by the
second moment. Split the mean according to the three possible residues of \(n\)
modulo 36, using the triangle inequality. In each class let
\(r_e\in\{1,\ldots,8\}\) represent \(en\bmod9\). The three residues
are distinct. Since \((-1/n)=-1\) and \((9/n)=1\), the difference
of the endpoint vectors has coordinates
\[
 (\mathbf S_{k+h}-\mathbf S_k)_e
   =\sum_{i=0}^{h-1}\psi_n(m_{e,i})\pmod3,\qquad
                   m_{e,i}=9(k+i)+r_e .                        \tag{11}
\]
In fact the deleted terms have \(9b=en-m_{e,i}\).

For fixed \(h,k\) the phase in (11) is a function of \(n\) modulo
\(N=72\prod_{e,i}m_{e,i}\) by quadratic reciprocity. For fixed
\(h\) this is \(X^{o(1)}\) uniformly in \(k<L\). Thus
[Bhargava, Theorem 32 (70) and §17.6](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=59)
replace the \(H^2\)-weighted mean of the phase by six times the
squarefree local mean, with \(o(1)\) error. Indeed there are only
three phase values, each specifying a set of discriminant residues.
The errors before normalization are \(O(N^A X^{1-\delta}+N\sqrt X)\)
for absolute \(A,\delta>0\). One may restore the small \(n\) in
the local test at the same negligible cost as before.
In the local law, after fixing the residue at two and three,
the odd primes \(p>3\) are independent. At \(p\) the probability
of \(p\mid n\) is \(1/(p+1)\), and otherwise the unit residue
modulo \(p\) is uniform, by counting modulo \(p^2\).

Choose one \(e\) with \(u_e\ne0\). Fix \(y\ge5\) and let
\(c_y=\prod_{5\le p\le y}(1-1/p)\), over primes.
For all \(h\) sufficiently large in terms of \(y\), at least
\(c_y h/2\) of the \(m_{e,i}\) in this row avoid those primes,
uniformly in \(k\), by complete periods. Among these keep only
the terms coprime to \(n\). The expected number deleted in this
second step, averaged also over \(k<L-h\) with divisor \(L\), is
at most
\[
  h\sum_{y<p\le 9(L+h)}
      \frac{1/p+1/L}{p+1} \ \ll\ h/y+o_h(1).
\]
Here \(p\mid 9(k+i)+r_e\) selects one residue of \(k\).
By Markov's inequality at least \(c_yh/4\) terms survive outside
mass \(O(1/(yc_y))+o_{h,y}(1)\).

For fixed \(h\), outside \(o_h(L)\) choices of \(k\), every
\(m_{e,i}\) in this row has a prime \(p_i>9h\) of odd valuation.
Indeed otherwise one of the \(h\) integers is a square times a
squarefree divisor of \(\prod_{p\le9h}p\). There are
\(O_h(\sqrt L)\) such choices. The chosen primes divide no other
entry of (11), since all entries are distinct in an interval of
length less than \(9h\). Condition first on divisibility by every
prime in the product and on all unit data except at the chosen
primes of the surviving terms. This determines survival. Each
survivor has a separate fair sign by reciprocity and odd valuation,
so each contributes a factor of absolute value \(1/2\) to the
conditional phase mean. The bound for \(\limsup_X C_h(X)\) is
therefore
\[
                     O(1/(yc_y))+6\cdot2^{-c_y h/4}.
\]
Take \(h\to\infty\), then \(y\to\infty\). Here \(yc_y\to\infty\)
already by comparison with the product over odd integers, whose
logarithm is \(-\tfrac12\log y+O(1)\).

Finally average the sums in (10) over translates by \(0,\ldots,J-1\)
with zero extension, for fixed \(J\). The endpoint loss is \(O(J/L)\).
Cauchy–Schwarz in the starting index and expansion of the square
bound the upper limit in (10) by
\[
       6/J+2J^{-2}\sum_{h=1}^{J-1}(J-h)\limsup_X C_h(X).
\]
The bound tends to zero as \(J\to\infty\). This proves (9).
\(\square\)

There is an intrinsic limit to this argument. Replacing
\(\mathbf S_k\) by \(\mathbf S_k-\mathbf S_0\) preserves every
correlation used in (10) and makes the unshifted vector identically
zero. Even for the true sums, (9) cannot hold with \(k=0\) alone
for the full vector under \(Y_2\), since (5) forces the diagonal.
The needed statement only excludes concentration at the origin
**within** that diagonal.

## The quadratic coefficient and the conductor-27 theta series

Write \(F_t(T)=\sum a_j T^j\) in the arithmetic variable of (7).
Use the [signed theta series](HECKE_THETA_TATE.md) \(g=\sum c(-n)q^n\)
with \(c(-7)=-1\). There are two useful normalizations. The first
recovers \(a_2\) everywhere. The second keeps the Hecke action at
one weight, changing \(a_2\) only by lower coefficients.

**Theorem (Divided theta coefficient).**
For every squarefree \(n\)
in the progression,
\[
 C_n=c(-n)+n^7\big(7L(-5,\chi_{3n})-16h\big)\in9\mathbf Z_{(3)},
 \qquad
 \boxed{C_n/9\equiv 2a_2\pmod3}.                                 \tag{12}
\]
On \(Z>0\) this residue is \(-S(n)\). It is represented on the
whole squarefree progression by a holomorphic form of weight \(59/2\)
on \(\Gamma_1(1296)\), integral at three at infinity. On the marked
population one may use twice the form \(B_2\) below at level 432
with trivial theta character.

*Proof.* With \(\omega=\chi_{-3}\) and \(\chi=\chi_{3n}\), the
[interpolation formula](https://math.ucla.edu/~sharifi/notes/iwasawa-ch05.html)
(Sharifi, Propositions 5.3.15, 5.4.3 and Remark 5.4.4) reads
\[
 F_t(4^{1-k}-1)=(1-\chi_k(3)3^{k-1})L(1-k,\chi_k),
 \qquad \chi_k=(\chi\omega^{-k})_{\rm prim}.
\]
Here \(\chi\) is even primitive of conductor \(3n\), and nontrivial
quadratic, so one can take \(\chi(c)-1=-2\) in the integrality
argument. At \(k=1\) the primitive character is \(\chi_t\), with
\(\chi_t(3)=-1\) and \(L(0,\chi_t)=h\). At \(k=6,10,14\) it is
\(\chi\), ramified at three. Put \(\tau_k=4^{1-k}-1\). Then
\[
 (\tau_{14},\tau_6,\tau_{10})\equiv(-3,12,0)\pmod{27}.
\]
For **any** \(D\in\mathbf Z_3[[T]]\),
\[
 D(\tau_{14})+7D(\tau_6)-8D(\tau_{10})
             \equiv18[T^2]D\pmod{27}.                            \tag{13}
\]
Indeed the linear multiplier is \(-3+7\cdot12=81\) modulo 27, the quadratic
one is \(9+7\cdot144\equiv18\), and higher powers vanish. Apply
(13) to \(F_t\), multiply by \(n^7\equiv1\bmod3\), and use
[the theta congruence (1)](HECKE_THETA_TATE.md) modulo 27. This
gives (12), since \(F_t(\tau_{10})\equiv F_t(0)=2h\bmod27\).
On \(Z>0\), (1) and (7) give
\(\overline F_t\equiv2(h-S)(1+\gamma+\gamma^2)=S T^2\bmod T^3\)
in characteristic three.

### Aligning the weights

Use \(J\), \(A\), \(\partial\) and \(\pi U_3\) as in
[the modular comparison](HECKE_THETA_TATE.md#a-modular-comparison-at-level-324).
Write \(o\) for projection to indices \(3\bmod4\). Take
\[
 W=A(36z),\qquad G_k=(\pi U_3\mathcal H_k)_o,\qquad
 r_k=(28-k)/2,\qquad k=6,10,14.
\]
By [Su, Theorem 9.1, pp. 26–27](sources/su-kohnen-plus-1403.7662v2.pdf#page=26)
over \(\mathbf Q\) with trivial class character, \(\mathcal H_k\)
has factor \(J^{2k+1}\) at level 4. For \(m=df^2\equiv7\bmod12\),
\(d\) squarefree, \(d\equiv7\bmod12\) and \(3d\) fundamental,
\[
 [q^m]G_k=L(1-k,\chi_{3d})
 \sum_{a\mid f}\mu(a)\chi_{3d}(a)a^{k-1}
                     \sum_{b\mid f/a} b^{2k-1}.                 \tag{14}
\]
All other coefficients vanish. Interpolation gives integrality at
three even for \(k=6\). The level-108 calculation for \(\pi U_3\)
uses only that \(2k+1\) is odd, giving character \(\chi_{12}\).

Projection \(o\) preserves the character at level 432. Indeed for
translations by \(s/4\) conjugate a matrix in \(\Gamma_0(432)\)
as in [the proof of (5)](HECKE_THETA_TATE.md#relation-to-the-classical-congruence).
The translates are fixed since the diagonal entries agree modulo four.
The new lower row is \((c,d'-cs/4)\) if the old one was \((c,d')\).
Here \(c/4\) is a multiple of 12 and every odd prime of \(c\), and
also of 8 if \(v_2(c)\) is odd. This preserves the theta symbol,
\(\epsilon_{d'}\) and the character. The same projection applies to \(g_o\).
Translations and \(-I\) allow \(c>0\), and the rational translates
preserve cusp holomorphy as in that proof.

The form \(W\) has weight one and character \(\chi_{-3}\) at 108.
Its nonconstant coefficients are multiples of six at exponents
divisible by 36. Thus \(W\equiv1\bmod3,\ W^{27}\equiv1\bmod81\)
and \(\partial^j W\equiv0\bmod27\) for \(j>0\). Put
\[
 J_{14}=W^{28}g_o,\qquad
 J_k=\sum_{j=0}^{r_k}(-1)^j {r_k\choose j}{k+r_k-1/2\choose j}
             (\partial^j W)(\partial^{r_k-j}G_k)\quad(k=6,10).
\]
The [Rankin–Cohen calculation](HECKE_THETA_TATE.md#seven-derivatives-and-the-correction-polynomial)
applies with order \(r_k\). The derivative terms below total
order \(r_k\) cancel by the alternating binomial sum, and the same
bracket on cusp expansions preserves holomorphy. The character product
\(\chi_{-3}\chi_{12}=\chi_{-4}\) cancels the odd power of
\(\chi_{-4}\) in converting \((cz+d')^{1+2r_k}\) to a power of \(J\).
Hence all three forms have factor \(J^{59}\) on \(\Gamma_0(432)\).
The binomials are 3-integral by continuity. Including \(k=14\) by
[the full series congruence (2)](HECKE_THETA_TATE.md), we have
\[
 J_k\equiv W\partial^{r_k}G_k\pmod{27}.                         \tag{15}
\]

### Division including square multiples

For a 3-adic unit \(x\) put \(4^{\ell(x)}=x/\omega(x)\) with
\(\ell(x)\in\mathbf Z_3\) and \(L_x=(1+T)^{\ell(x)}\). This is
well defined since \(v_3(4^{3^j}-1)=j+1\) by cubing. For each
\(m=df^2\) above form the integral series
\[
 D_m(T)=(1+T)^{\ell(m)/2}F_{-d}(T)
 \sum_{a\mid f}\mu(a)\chi_{-d}(a)L_a^{-1}
                  \sum_{b\mid f/a}b L_b^{-2}.
\]
Take \(D_m=0\) off the progression. Then
\[
 [q^m]\partial^{r_k}G_k\equiv D_m(\tau_k)\pmod{27}.               \tag{16}
\]
Indeed \(k-1\) is odd, so \(\chi_{3d}(a)a^{k-1}\) absorbs the
Teichmüller sign to give \(\chi_{-d}(a)L_a^{-1}\) at \(\tau_k\).
Also \(b^{2k-1}=b L_b^{-2}\) there. Finally
\(r_k=(1-k)/2+27/2\) and \(m^{27/2}\equiv1\bmod27\) using
the square root in \(1+3\mathbf Z_3\). This explains the different
derivative orders \(11,9,7\).

Define holomorphic forms and their reductions by
\[
 (\mathcal B_0,\mathcal B_1,\mathcal B_2)
 =\left(J_{10},\,\frac{J_{10}-J_{14}}3,\,
               \frac{J_{14}+7J_6-8J_{10}}{18}\right),
 \qquad B_i=\overline{\mathcal B_i}.
\]
Equations (13), (15), (16) and \(\tau_{10}-\tau_{14}\equiv3\bmod9\)
prove integrality at infinity and give
\[
 b_i(m)=[q^m]B_i=[T^i]\overline D_m\quad(0\le i\le2),
 \qquad B_0=\overline{g_o}.                                     \tag{17}
\]
The common \(W\) disappears **after** division. For squarefree \(n\)
put \(u=\ell(n)/2\bmod3\). Undoing the factor in \(D_n\) gives
\[
 C_n/9\equiv2\left(b_2(n)-u b_1(n)+\binom{-u}{2} b_0(n)\right)\pmod3.
                                                                    \tag{18}
\]
In particular \(Z>0\) exactly when \(b_0(n)=b_1(n)=0\), and then
\(b_2(n)=S(n)\bmod3\).

For an explicit representative of (18), take twice the sum over
\(r=1,4,7\) of the projections to \(m\equiv r\bmod9\) of
\(\mathcal B_2-u_r\mathcal B_1+\binom{-u_r}{2}\mathcal B_0\),
where \(u_r\) is any integral lift of \((r-1)/6\bmod3\)
(divide by three first). Indeed \(4^j\equiv1+3j\bmod9\).
Average translates by \(s/9\) with phases \(e^{-2\pi irs/9}\).
On \(\Gamma_1(1296)\) the above conjugation works since \(81\mid c\)
and \(a\equiv d'\bmod9\). Now \(c/9\) contains all odd primes
of \(c\) and is divisible by 8. The projection at infinity just
selects coefficients, so its averaging denominator causes no loss.
This proves the modular assertions. \(\square\)

## Hecke action and the density test

**Theorem (Three-dimensional Hecke module).**
In
\(\mathbf F_3[T]/T^3\) write \(\mathcal D=B_0+TB_1+T^2B_2\).
For primes \(p>3\) the action is
\[
 \begin{aligned}
 T_{p^2}\mathcal D&=(L_p+pL_p^{-1})\mathcal D,\\
 N=T_{25}\colon\qquad NB_2&=-B_1-B_0,\quad N^2B_2=B_0,\quad
 N^3B_2=0.
 \end{aligned}                                                   \tag{19}
\]
In particular \(B_2\) generates the three-dimensional span, with
one Jordan block at 5.

*Proof.* By [Purkait, Theorem 4 (Shimura)](sources/purkait-hecke-1208.4326v1.pdf)
the reduction at weight \(59/2\) and trivial character sends coefficients
\(b(m)\) to
\(b(p^2m)+(\frac{-m}p)b(m)+p b(m/p^2)\), with zero at nonintegral indices,
since \(p^{28}\equiv1,\ p^{57}\equiv p\bmod3\).
Write \(D_m=D_d\prod_{p^e\Vert f}R_e(p)\). The local factor is
\[
 R_e=U_e-\chi_{-d}(p)U_{e-1},\qquad
 U_e=\sum_{i=0}^e p^i L_p^{e-2i},\qquad U_{-1}=0 .
\]
This follows from \(\ell(m)/2=\ell(d)/2+\ell(f)\) and the two
Möbius terms. Thus \(R_0=1,\ R_1=L_p+pL_p^{-1}-\chi_{-d}(p)\)
and \(R_{e+1}=(L_p+pL_p^{-1})R_e-pR_{e-1}\) for \(e\ge1\).
At \(e=0\) the middle symbol is \(\chi_{-d}(p)\), including zero
for \(p\mid d\). At \(e>0\) the symbol vanishes and the backward
term gives \(pR_{e-1}\).
Off the progression all three terms vanish. At 5, \(-5\equiv4\bmod9\),
so \(L_5=1+T\) in this ring and the eigenvalue is \(-T-T^2\).
Now \(b_0(7)=-1\), proving independence by applying \(N^2,N,1\)
successively to a relation. \(\square\)

For a series \(V\) over \(\mathbf F_3\) let \([V]_m\) be the **integer**
indicator that its coefficient at \(m\) is nonzero. Put \(V=B_2\) and
\[
 Q(m)=\frac19\left(
  \sum_{i,j\in\mathbf F_3}[V+iNV+jN^2V]_m
  -2\sum_{i\in\mathbf F_3}[NV+iN^2V]_m-2[N^2V]_m\right).          \tag{20}
\]
This uses only separate support counts for thirteen forms generated
by \(T_{25}\). By (19), \(([q^m]N^2V,[q^m]NV)=(b_0,-b_1-b_0)\).
If this pair is nonzero, the top nine linear combinations have three
zeros by surjectivity of the linear part, and exactly one of the
four projective directions in the lower pair vanishes.
Otherwise \(Q(m)=[V]_m\). Consequently
\[
 Q(m)=\mathbf1_{\operatorname{ord}_T\overline D_m=2},\qquad
 Q(n)=\mathbf1_{\lambda=2}\quad(n\text{ squarefree in the progression}).
\]
The order of zero here is infinite. In particular (20) removes the
pencil weights and converts a simultaneous test into a linear
combination of counts. A positive proportion on the marks is still
needed, equivalently a strictly positive lower mean of (20) on
squarefree indices by (6).

### A threshold without a squarefree restriction

For real \(y\ge3\) set
\[
 M_y(X)=\frac{12}{X}\!
  \sum_{\substack{m\le X,\ m\equiv7\bmod12\\
                  p^2\nmid m\ \text{for all primes }3<p\le y}} Q(m).
\]
Also put
\[
 E_y=\frac9{16}\left(
   \sum_{\substack{p>y\\p\equiv2,5\bmod9}}\frac1{p^2(p+1)}
   +\sum_{\substack{p>y\\p\equiv4,7\bmod9}}
        \left(\frac1{2p(p+1)}+\frac1{p^4(p+1)}\right)\right).
\]
Both sums in \(E_y\) run over primes. The normalization is always by the full
progression, even when excluding small squares.

**Proposition (Support threshold).**
Put \(\delta=9/\pi^2\).
Then
\[
 \begin{gathered}
 p_2>0\quad\Longleftrightarrow\quad
 \liminf_X M_y(X)>E_y\ \text{for some fixed }y\ge3,\\
 \liminf_X M_3(X)\ge\delta/224,\qquad
 \liminf_X M_3(X)>1/80\quad\Longrightarrow\quad p_2>0 .
 \end{gathered}                                                  \tag{21}
\]
The unconditional lower bound comes entirely from square multiples.

*Proof.* Write \(m=df^2\) as before. In the truncated ring the orders
add up to the cutoff. Count first the indices detected in (20) for
which \(\lambda_3(\mathbf Q(\sqrt{-d}))\ne2\). At least one local
factor \(R_e\) must have zero constant term. If \(p\equiv\pm1\bmod9\),
then \(L_p=1\), so such a factor vanishes altogether and cannot
contribute. Otherwise the constant terms for \(e\ge1\), with
\(\epsilon=\chi_{-d}(p)\), are
\[
 \begin{array}{c|c}
 p\bmod3 & R_e(0)\bmod3\\ \hline
 2 & 1\ (e\text{ even}),\quad-\epsilon\ (e\text{ odd})\\
 1 & 1+e(1-\epsilon).
 \end{array}
\]
Hence at an inert prime \(p\equiv2\bmod3\) we need \(p\mid f,\ p\mid d\).
At a split prime \(p\equiv1\bmod3\) we need \(p\mid f,\epsilon=-1\)
or \(p^2\mid f,\epsilon=0\). Splitting here refers to \(\mathbf Q(\sqrt{-3})\).

Fix \(f\) and the symbols at all its primes. The order of the product
of the \(R_e\) is fixed. For order one we need \(\lambda=1\) at \(d\),
hence \(H>1\), and for order two we need \(\lambda=0\), hence \(H=1\).
On each such nonempty local family the means of \(H,H^2\) are
\(2,6\) by [Bhargava, Corollary 29(i) and proof, pp. 55–56](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=55).
These are fixed congruence conditions on negative fundamental discriminants.
Thus the upper frequency of \(H>1\) is at most \(1/2\) by the first
moment, and the upper frequency of \(H=1\) is at most \(9/16\) by
\(\mathbf1_{H=1}\le(H-3)(H-9)/16\) on powers of three.

For fixed \(f\) the mass before symbol restrictions is \(\delta/f^2\)
by the progression count in (8). At \(p\), divisibility of \(d\)
has probability \(1/(p+1)\), and a specified nonzero sign has
probability \(p/(2(p+1))\) by the squarefree sieve. Sum the preceding
upper bound \(9/16\) over the possible offending primes, using
\(\delta\sum_{(f,6)=1,\ p^j\mid f}f^{-2}=p^{-2j}\).
This gives at most \(E_y\) in upper limit. The exchanges require
only fixed local means since \(f>F\) costs at most
\(12\sum_{f>F} f^{-2}\) uniformly in \(X\).

If \(p_2=0\), along a sequence realizing this lower limit the
contribution with \(\lambda(d)=2\) goes to zero for each fixed \(f\)
by inclusion in the count through \(X\). The same tail bound applies.
Conversely \(\liminf_X M_y(X)\ge\delta p_2\) for every \(y\),
and \(E_y\to0\). Finally \(E_3<1/80\). Sum through 100 and bound
the remaining summands inside the parentheses by \(1/(2p^2)\).
The two progressions \(101+6j,103+6j\) give the tail bound
\((1/95+1/97)/12\) by integration. This rational comparison is also
checked below.

For the lower bound take \(f=7,\ \chi_{-d}(7)=-1\).
Then \(\ell(7)\equiv2\bmod3\) and \(R_1=T^2\) in the truncated ring.
Every \(H=1\) in this family contributes, with lower mass at least
\(\delta\cdot7/(49\cdot16\cdot2)=\delta/224\).
For example \(d=43\) gives \(Q(43)=0,\ Q(2107)=1\). \(\square\)

For comparison, [Byeon, Theorem 1.1 and Corollary 1.2](https://www.math.snu.ac.kr/~dhbyeon/08_modular.pdf)
treat \(\lambda_\ell=0\) for \(\ell>3\) using modular congruences.
[Bellaïche–Green–Soundararajan, Theorem 1](https://arxiv.org/pdf/1704.07440v1)
gives an all-index bound of order \(\sqrt X/\log\log X\) for a
nonzero reduction modulo an odd prime under its integrality hypotheses.
Even a linear lower bound for one support leaves the subtraction
in (20) to control.

The Hecke relations alone admit a precise obstruction. Replace the
coefficient of \(T^2\) at **every** squarefree \(d\) with \(b_0(d)=b_1(d)=0\)
by zero, then extend by the same \(R_e\). This preserves both lower
series and all recurrences (19), including the Jordan block, but
eliminates every squarefree success. This is a formal coefficient
system. No modularity of this replacement is asserted. An estimate
using more than those recurrences is needed to cross (21).

## Exact controls and open estimates

With PARI/GP 2.15.4 run the [finite checks](hecke-slice-profiles/replay/iwasawa_lambda_two.gp)
from the repository root.

~~~sh
gp -q -f -s 256M research/arithmetic/hecke-slice-profiles/replay/iwasawa_lambda_two.gp </dev/null
~~~

The internal run certified both class groups on each row with
\(\mathrm{bnfcertify}\). The action comes from the substitution
\(\sqrt{-n}\mapsto-\sqrt{-n},\ z\mapsto z^2-2\) for
\(z=\zeta_9+\zeta_9^{-1}\). Its square is \(\gamma\).
The checker enumerates all exponent-three characters, compares
their lengths with cokernel sizes and compares (7) with the full
weighted sum over all \(9n\) indices in [the group-ring formula (17)](HECKE_THREE_PRIMARY_TWISTS.md#the-linear-iwasawa-coefficient-and-the-two-cubic-actions). It checks the three
formal distributions separately and rejects the false length-two
classification at \(907\). Here are the counts and the ordinary integer sums.

| \(n\) | \(H\) | \(Y_2\) | \(Y_3\) | \(Z\) | \((S_1,S_2,S_4)\) |
|---:|---:|---:|---:|---:|---|
| 7 | 1 | 0 | 0 | 0 | \(0,1,1\) |
| 31 | 3 | 0 | 0 | 0 | \(1,2,3\) |
| 211 | 3 | 6 | 0 | 1 | \(1,-2,7\) |
| 379 | 3 | 6 | 0 | 1 | \(2,-4,8\) |
| 907 | 3 | 6 | 18 | 1 | \(0,-9,15\) |
| 1399 | 3 | 6 | 0 | 1 | \(11,20,23\) |
| 4027 | 9 | 0 | 0 | 4 | \(-5,-14,37\) |
| 6583 | 9 | 18 | 0 | 7 | \(3,30,39\) |
| 19651 | 9 | 18 | 54 | 7 | \(3,-36,69\) |

For example \(211\) and \(907\) have identical \(H,Y_2,Z\).
The latter has three additional nonic fields of closure degree 162.
At \(4027\) there is no \(V_2\) quotient and yet \(\lambda=2\).
The examples do not test a limiting frequency.

The same run tested the modular formulas through \(4375=7\cdot5^4\),
so the \(T_{25}\) check includes a backward term at index 7.
It computed the ternary counts by `qfrep`, the three Cohen inputs by
`mfEH`, and the fundamental triples by (7) in the group basis
before converting to powers of \(T\). The checks passed for all
335 squarefree and 30 imprimitive indices in the progression,
including 30 pairs \((m,p)\) with \(p>3,\ p^2m\le4375\) in (19).
The direct divisor sum checks the resulting triple (17) at square multiples. The
checker tests (20) on all 27 triples and the rational tail comparison
in (21). These checks concern coefficients after (15). The bracket
transformation and the asymptotic bounds use the proofs above.

| \(n\) | \((a_0,a_1,a_2)\bmod3\) | \((b_0,b_1,b_2)\) | \(C_n/9\bmod3\) |
|---:|---:|---:|---:|
| 7 | \(2,2,0\) | \(2,1,2\) | 0 |
| 31 | \(0,2,1\) | \(0,2,2\) | 2 |
| 211 | \(0,0,1\) | \(0,0,1\) | 2 |
| 379 | \(0,0,2\) | \(0,0,2\) | 1 |
| 907 | \(0,0,0\) | \(0,0,0\) | 0 |
| 4027 | \(0,0,1\) | \(0,0,1\) | 2 |

In particular \(31\) rules out using nonvanishing in (12) alone.
At \(211\), all entries in (7) give \(2(3-1)\equiv1\bmod3\), so the
quadratic coefficient is one and (12) gives two.

**Open question (Positive lower density).**
Is \(p_2>0\)? Equivalently, on the zero entries of the mixed pencil
prove \(\beta_Z<1\) at the unshifted endpoint in (5), or
establish the strict lower bound in (21) for one fixed sieve cutoff.

**Open question (Cyclic base).**
Is \(\limsup_X\mathbf E_X B<1\)? Equivalently show \(\beta_{Y_2}<1\),
or bound the proportion of the degree-54 closure fields in (8)
sharing their discriminant with another field in the union strictly
below one in upper limit. The unrestricted estimate after (4)
would suffice.
