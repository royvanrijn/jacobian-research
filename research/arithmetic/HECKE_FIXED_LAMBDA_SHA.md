# Two-primary Tate–Shafarevich groups at fixed cyclotomic λ

Let \(E=[1,-1,1,-9,-8]\) have conductor 431. Write \(E_D=E^{(D)}\)
and use the classical \(2^\infty\)-Selmer dual over the real cyclotomic
\(\mathbb Z_2\)-extension of \(\mathbb Q\) for \(\mu,\lambda\).
Use odd fundamental discriminants prime to 431, including 1.
We count **positive** \(D\le X\), so the ordering variable is the
twist parameter. Put \(C_h=\mathbb Z/2^h\mathbb Z\).

Already at \(\lambda=4\), every \(C_h^2\), \(h\ge1\), occurs as the
entire two-primary group at rank zero. There are two ways to count.

* [Fix one split prime](#two-explicit-planes). The primes 61 and 11833
  give \(\lambda=4,6\) respectively. The same auxiliary product can
  prescribe the two heights independently. Each fixed prescription
  gives order \(X/(\log X)^{2/3}\).
* [Count the whole family](#the-law-at-fixed-lambda). At
  \(\lambda=2+2k\) the leading term has an extra
  \((\log\log X)^k\). The limiting fractions giving rank zero and
  \(C_h^2\) are \(2^{-h}/8\) at 4 and \(323\cdot2^{-h}/1024\) at 6.
  More generally a doubled finite abelian two-group occurs with
  positive limiting fraction precisely when its binary dimension
  is at most \(2k\).

[Hatley and Ray, v2, Theorem D and §4, Theorem 4.1](https://arxiv.org/pdf/2412.07308#page=16)
give a lower bound for prescribed \(\lambda\) on positive squarefree
twists of a curve of squarefree conductor, good ordinary at two,
without rational two-torsion and with \(\mu=0\). Their proof fixes the
primes increasing \(\lambda\). The \(S_3\) exponent there is \(2/3\).
Here we impose the odd discriminant and coprimality conditions above,
and determine a joint distribution at this curve. In particular the
fixed-prime construction alone would miss almost all the twists in
each of the two indicated families.

## The local contributions

The [base descent](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
gives \(\operatorname{Sel}_2(E)=0\), \(\Delta_E=-431\) and
\(V=E[2]\) of image \(S_3\) with sign field \(\mathbb Q(\sqrt{-431})\).
The [integral cyclotomic theorem, (2)](HECKE_CYCLOTOMIC_MAIN_CONJECTURE.md#the-integral-equality)
gives \(\mu=0\) throughout and
\[
 k=\frac{\lambda-2}{2}=\sum_{p\mid D,\ p\notin\mathcal U}g_p,\qquad
 g_p=2^{v_2((p^2-1)/8)}.                                          \tag{1}
\]
Here \(\mathcal U\) consists of odd good primes acting by three-cycles
on \(V\). They alone have odd trace, by the characteristic polynomial
modulo two. Write \(|D|=am\) with \(m\) supported on \(\mathcal U\)
and \(a\) containing just the primes in (1). Set
\(b_p=\dim V^{\mathrm{Frob}_p}\), one for transpositions, two for
split primes. Then
\[
 \dim\Sha(E_D)[2]\le\dim\operatorname{Sel}_2(E_D)
 \le n=\sum_{p\mid a}b_p\le2k.                                   \tag{2}
\]
Indeed the Kummer conditions away from \(a\) agree with the base
ones by [Mazur–Rubin, Lemma 2.10(ii)–(v)](https://arxiv.org/pdf/0904.3709#page=7).
The twist is unramified at two, the multiplicative valuation at 431
is odd, the real locus is connected and local \(H^1\) vanishes at
the three-cycles. At \(p\mid a\) the ramified condition is transverse
to the unramified one of dimension \(b_p\) by Lemma 2.11 there.
Projection modulo the unramified conditions is injective by base
vanishing. Kummer gives the first inequality. Thus \(\lambda=2\)
forces rank zero and trivial two-primary group, even allowing both
signs in this discriminant domain.

## Two explicit planes

**Theorem (Independent heights at four and six).**
Let \(m\) run over positive squarefree products of primes in \(\mathcal U\)
with \(m\equiv1\bmod8\) and \(m\) square modulo 61 and 11833.
For \(p=61,11833\), respectively, \(D=pm\) has \(\mu=0\),
\(\lambda=4,6\) and binary Selmer dimension two. For any fixed
\(h_4,h_6\ge1\) the relative frequency, ordered by \(m\), of
\[
 \operatorname{rank}E_{pm}(\mathbb Q)=0,\qquad
 \Sha(E_{pm})[2^\infty]\simeq C_{h_{\lambda}}^2
 \quad\text{for both primes}
                                                                    \tag{3}
\]
tends to \(2^{-h_4-h_6}\). The marginal frequencies are \(2^{-h}\).
Writing \(C=C(\mathcal U,1)>0\) as in
[Bellaïche–Soundararajan, Theorem 6](https://arxiv.org/pdf/1508.02095#page=6),
the denominator through \(m\le Y\) is asymptotic to
\(CY/(16(\log Y)^{2/3})\). For simultaneous \(D\le X\) use \(Y=X/11833\).
For a single prime one may drop the other square condition and use
\(Y=X/p\) with denominator factor 8 in place of 16.

**Proof.** The finite inputs use the cubic \(y^3-y-8=0\) of field
discriminant \(-431\) and the division root \(\alpha=(3y^2+7y)/8\).
The [norm-square model and dyadic test](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
apply here by the unramified comparison at two, including \(61\equiv5\bmod8\).
Take \(u=13-6y\) and \(z_i=pw_i u^{e_i}\) for \(i=1,2\).
Order the three roots \(R\) modulo \(p\) as follows.

| \(p\) | \(a_p\) | \(g_p\) | \(R\) | \((w_1,w_2)\) | \((e_1,e_2)\) |
|---:|---:|---:|---|---|---|
|61|2|1|\(30,19,12\)|\(2y+1,-y^2+3y-1\)|\(1,0\)|
|11833|−22|2|\(2867,10792,10007\)|\(8y^2+16y-71,8y^2-4y-23\)|\(0,0\)|

Each \(w_i\) is integral of norm \(p\) and vanishes at \(R_i\).
Thus \(z_i\) has norm \(p^4\) and valuation vector with a 2 in
position \(i\) and 1 elsewhere above \(p\). These parity vectors
are independent. Each \(z_i\) is a dyadic unit with second entry
\(1\bmod4\) in the ordering \(24,13,27\bmod32\). At 431 even
valuations give the unramified condition by local Shapiro. This is
the base Kummer condition since the base calculation gives inclusion
and both spaces have dimension one (one invariant line and odd
residue characteristic). Elsewhere away from \(2,p,431\) use good
reduction, and real \(H^1\) is zero.

At \(p\) write \(\alpha_j=\alpha(R_j)\) in the residue field.
Compare with the local two-torsion point at the \(i\)-th root of
the twisted cubic. Its Kummer entries away from \(i\) are \(p\)
times the corresponding differences of lifted roots. Thus the
required tests for \(j\ne i\) are
\[
            \frac{(z_i/p)(R_j)}{\alpha_i-\alpha_j}
                           \in\mathbb F_p^{\times2}.
\]
The remaining entry follows from the norm. All four tests pass in
each row. For example at 61 the first test with \(i=1,j=2\)
uses \(39(13-6\cdot19)/(13-30)\equiv20\equiv9^2\pmod{61}\). This proves the two plane
claims by (2). The planes intersect trivially since their allowed
ramification at good odd primes is disjoint and the base group is zero.

Every prime in \(\mathcal U\) is square modulo 431 by reciprocity.
The displayed product conditions therefore impose exactly the local
squares at the places required by
[Theorems G and H](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order).
All 16 labels occur equally at primes of \(\mathcal U\), since the
sign field is the only abelian intersection possible and is ramified
at 431. Theorem 6 cited above gives the product count.

For these twists every auxiliary prime contributes zero in (1), and
local squareness preserves each marked plane. The two exterior squares
are independent in the exterior square of the sum. The [first forms](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
are independent uniform bits. At each subsequent fixed step the
surviving bits are again independent and uniform conditional on the
earlier forms. On one plane the first \(h-1\) bits must vanish and
the \(h\)-th must be one. Indeed
\[
 F_j=2^{j-1}\operatorname{Sel}_{2^j}(E_D),\qquad
 F_1=\operatorname{Sel}_2(E_D),\qquad F_{j+1}=\operatorname{rad}B_j
                                                                    \tag{4}
\]
by the [lifting rule](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex).
There is no rational two-torsion, so the finite groups are the
corresponding torsion of the full Selmer group. The dimensions count
cyclic factors of length at least \(j\), with divisible factors counted
at every step. Termination excludes a divisible part, hence forces
rank zero and identifies the full group with the two-primary part of
Sha by Kummer. Conversely (3) gives exactly this sequence of dimensions.
Multiplying the bit probabilities proves the assertion.

## The law at fixed lambda

For \(d,e\ge0\), let \(T(d,e)\) be the probability that a uniformly
chosen alternating binary \(d\times d\) matrix has nullity \(e\),
including \(T(0,0)=1\). For \(d-e=2b\ge0\) this is
\[
 T(d,e)={d\brack e}_2\,2^{\binom{2b}2-\binom d2}
                     \prod_{i=1}^b(1-2^{1-2i}),                    \tag{5}
\]
and otherwise it is zero. Choose the radical using the binary Gaussian
binomial and a perfect form on the quotient. The perfect proportion
follows by pairing the first basis vector nontrivially (probability
\(1-2^{1-2b}\)) and using the uniform form on the remaining orthogonal
complement after splitting off that pair.

**Theorem (Distribution at fixed cyclotomic degree).**
Fix \(k\ge0\). Among positive odd fundamental discriminants \(D\le X\)
prime to 431, those with \(\lambda=2+2k\) number
\[
  \sim \frac{C}{2\cdot 3^k k!}
          \frac{X(\log\log X)^k}{(\log X)^{2/3}}.                 \tag{6}
\]
All have \(\mu=0\). Within this population the limiting distribution
of any fixed initial segment of the dimensions in (4) is as follows.

1. Draw \(s\) with law \(\operatorname{Binomial}(k,1/4)\) and put
   \(d_0=k+s\).
2. Starting at \(d_0\), draw \(d_j\) with transition \(T(d_{j-1},d_j)\)
   for \(j\ge1\). Read \(d_j=\dim F_j\) for **\(j\ge1\)**.

In particular let \(B=\bigoplus_{j=1}^h C_j^{a_j}\) and put
\(r_j=2\sum_{i\ge j}a_i\), including \(r_{h+1}=0\).
The limiting proportion with rank zero and
\(\Sha[2^\infty]\simeq B\oplus B\) is
\[
 \left(\sum_{s=0}^k {k\choose s}(1/4)^s(3/4)^{k-s} T(k+s,r_1)\right)
                   \prod_{j=1}^h T(r_j,r_{j+1}).                 \tag{7}
\]
Use \(h=0\) for the trivial group. It is positive exactly for
\(\dim B[2]\le k\), by taking \(s=k\) in (7) and using (2).
For \(B=C_h\), the last product is \(2^{-h}\). At \(k=1\) the
first factor is \((1/4)(1/2)\). At \(k=2\) it is
\((9/16)(1/2)+(1/16)(35/64)\), since a three-dimensional alternating
matrix cannot have nullity two. This gives the two fractions above.

The proof below supplies the moving-prime estimates. A limit for
each fixed \(a\) in Theorem H would not justify averaging that theorem
over all \(a\) in (6).

### How many primes increase the degree?

Write \(L=\log\log X\) and let \(M(Y)\) count all squarefree
\(\mathcal U\)-products through \(Y\), so
\(M(Y)\sim CY/(\log Y)^{2/3}\). The primes contributing one to (1)
have residue 3 or 5 modulo eight. Among all primes these split and
transposition sets have densities \(1/12\) and \(1/4\), since
\(\mathbb Q(V)\) and \(\mathbb Q(\zeta_8)\) are disjoint.
There are at most \(k\) primes in \(a\). First ignore \(am\bmod4\).
By [Bellaïche–Soundararajan, Definition 2 and Theorem 7](https://arxiv.org/pdf/1508.02095#page=7)
the count with \(\omega(a)=k\) is asymptotic to
\(M(X)L^k/(3^k k!)\). Use trivial labels, square-full part 1 and
the symmetric product of the density \(1/3\) set just described.
For each \(j<k\), allowing all even-trace primes for \(j\) factors
bounds that count by \(O_k(M(X)L^j)\). For \(k=0\) the mod-four
condition halves \(M(X)\) by Theorem 6 and (2) settles everything.

For \(k\ge1\) order \(p_1<\cdots<p_k\) in \(a\). We may restrict to
\[
  (\log X)^{12}<p_1,\qquad p_k\le Z=X^{1/L},\qquad
  \log\log p_{i+1}-\log\log p_i>\sqrt L.                           \tag{8}
\]
Indeed the reciprocal prime sums in the indicated range are
\((\delta+o(1))L\) at density \(\delta\) by partial summation.
Each forbidden close pair costs \(O(L^{3/2})\) in place of \(L^2\)
by the ordinary prime harmonic bound on such intervals.
Thus the retained sum of \(1/a\) is asymptotic to \(L^k/(3^k k!)\).
Uniformly here \(M(X/a)\sim M(X)/a\), recovering the entire leading
term just counted. Theorem 6 for the *fixed* mod-four label on \(m\)
now gives (6), since \(am\equiv1\bmod4\) selects one of its two
values. In particular (8) may also be used after that restriction.

### Local labels on the auxiliary product

Fix \(a\) as in (8) and write
\[
    \ell_a(m)=\big(m\bmod8,\,((m/p))_{p\mid a}\big)
       \in(\mathbb Z/8)^\times\times\{\pm1\}^k.
\]
Use the Legendre symbol at each \(p\). This label also determines
the square class at 431 since every \(\mathcal U\)-prime is a square
there. We need two facts, uniformly outside a set of \(a\)'s with
\(\sum 1/a=o(L^k)\).

* Each label occurs \((1/(4\cdot2^k)+o(1))M(Y)\) times for \(Y=X/a\).
* Each label occurs on a **single** prime of \(\mathcal U\) in
  \((R/2,R]\), \(R=X^{1/\sqrt L}\).

Here is an elementary mean-square proof. Put \(Q=Z^k\).
For squarefree odd \(1<b\le Q\) take the characters
\(\chi(t)=\chi_8(t)(t/b)\) with any character modulo eight.
On the integers through \(T\) their Gram matrix has diagonal at most
\(T\), and off-diagonal entries \(O(Q^2)\) by summing complete
periods of a nonprincipal character. Its operator norm is at most
\(T+O(Q^3)\) by row sums. Hence for any \(|c_t|\le1\)
\[
 \sum_\chi\left|\sum_{t\le T}c_t\chi(t)\right|^2
                      \le (T+O(Q^3))T .
\]
Use the indicator of \(\mathcal U\)-products at a geometric mesh
of ratio \(1+(\log X)^{-3}\) from \(X/Q\) to \(X\) including the
endpoints, and the indicator of \(\mathcal U\)-primes at \(R/2,R\).
Here \(Q^3=o(T)\). At each of \(O((\log X)^4)\) tests at most
\(O((\log X)^4)\) characters exceed \(T/(\log X)^2\).
Interpolation costs \(O(T/(\log X)^3+1)\). Discard every \(a\)
divisible by any exceptional \(b\). Such a divisor must exceed
\((\log X)^{12}\) by (8), so the removed reciprocal mass is
\(O_k((\log X)^{-4}(1+L)^k)\). For \(b=1\) use the fixed mod-eight
distribution from Theorem 6 and Chebotarev. Fourier inversion proves
both facts. In particular the mod-four constraint does not bias the
\(k\) unit bits. Call the remaining \(a\)'s regular.

### The first random matrix

Relax the base Selmer conditions at the primes of \(a\). At each \(p\)
use dual bases of the unramified space and a fixed ramified Kummer
complement, taking the local twist by \(p\) as reference.
By [Mazur–Rubin, Lemma 3.2](https://arxiv.org/pdf/0904.3709#page=8)
and base vanishing, projection of the relaxed classes to the ramified
coordinates is an isomorphism onto \(\mathbb F_2^n\). Thus their
unramified coordinates are \(Ax\) in terms of the ramified ones \(x\).
Each basis class is already obtained by relaxing its own prime alone.
By the [common quadratic refinements, Lemmas 5.2 and 5.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=14)
of Klagsbrun, Mazur and Rubin, the local planes in this decomposition
are totally singular. Global reciprocity gives \(x^tAx=0\) for every
\(x\), hence \(A\) is alternating.

At a transposition there is only one transverse singular line. At a
split prime the other ramified twist gives the graph of the nonzero
binary alternating two-by-two matrix \(J\), by
[Proposition 5.8 there](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=16).
The actual Selmer space for \(am\equiv1\bmod4\) is therefore the
kernel of \(A\) with the internal block at each split \(p\) changed
by \(J\) exactly when \(\left(\frac{(a/p)m}{p}\right)=-1\), where the numerator
uses the integer quotient \(a/p\). By the preceding label count
these internal bits are asymptotically independent fair bits even
given the support. No assumption on their original values is needed.

For the off-block entries expose the primes in increasing order with
weight \(1/a\). At a new prime \(q\) the entries come from evaluations
of the previous basis classes in \(V/(\mathrm{Frob}_q-1)V\).
For \(l\) such classes the Galois field with the cocycles and
\(\zeta_8\) has kernel \(V^l\) over
\(F=\mathbb Q(V,\zeta_8)\), by the
[full evaluation argument](HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
Indeed the classes are independent by ramification.
Restriction to the residual kernel detects independence since
\(H^1(S_3,V)=0\), and a proper submodule would give a scalar
linear relation. There is no trivial quotient to be lost on adjoining
the cyclotomic field. This gives independent uniform evaluation
coordinates for the uniform lifts of each allowed residual and
cyclotomic element. At a split \(q\) choose a uniformly random basis
of the unramified plane, using its dual in the complement. This makes
the statistics conjugacy invariant and does not change the nullity.
The resulting row block is uniform, also after any fixed choices of
frames at earlier primes.

We justify uniformity as the prefix varies. The field \(H\) just used
has bounded degree for fixed \(k\), is unramified outside \(2,431\)
and the prefix, and has
\(\log|\operatorname{disc} H|\ll_k 1+\sum_{p<q,\ p\mid a}\log p\)
by tameness at large primes and bounded local discriminants in bounded
degree at the others. On the allowed range in (8) this is \(o(\log q)\)
uniformly. Apply [Thorner–Zaman, Theorems 1.1 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=4).
A zero close enough to one to affect the main term would be simple.
In the abelian factorisation over \(F\) the unique vanishing character
of \(V^l\) would be conjugation invariant, thus trivial. This would
give a zero approaching one of the fixed \(\zeta_F\), impossible.
Hence the class counts through \(t\) are the uniform main terms
up to \(o(t/\log t)\) for every allowed endpoint \(t\).

Partial summation on the allowed interval for the last prime gives
each type and block with its predicted weight up to \(o(L)\)
in reciprocal mass, uniformly in the prefix. One may partition
\(\log\log p\) into intervals of length \(\sqrt L\) first, dropping
pairs in equal or adjacent intervals at the same negligible cost
as above. On the remaining boxes the ranges are independent, and
partial summation gives error \(o(\sqrt L)\) per interval, so one
can sum out the primes from last to first. This yields independent
types, split with probability \((1/12)/(1/3)=1/4\), and independent
uniform off-block entries given the types. Removing the exceptional
\(a\)'s afterwards costs \(o(1)\). Together with the internal bits
this proves the \(T(k+s,\cdot)\) law for \(\dim F_1\).

### Higher pairings with the support varying

Here we adapt the proof of [Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
We will take correlations at **fixed** small primes. These need not
be local squares at the moving \(p_i\). Restricting the sum to a
single product label makes unequal labels contribute zero to a
correlation. For the first pairing, a small reference prime of the
same label allows a uniform estimate on arbitrary products.

**Lemma (Uniform higher forms on regular supports).**
Fix \(k,j\ge1\). For regular \(a\), fix any label of \(m\), any
history of the forms before \(B_j\) on \(E_{am}\), and any nonzero
wedge in \(\bigwedge^2 F_j\) determined on this history. Sum the
sign of \(B_j\) on that wedge over \(\mathcal U\)-products \(m\le X/a\),
extending by zero off the label and history. The sum is
\(o(M(X/a))\) uniformly in these choices.

**Proof.** We give the induction statement to specify the uniformity.
Allow the cutoff \(Y=cX/a\) for any fixed \(c>0\), and exclude a
fixed finite set \(D_0\subset\mathcal U\) from \(m\).
Fix \(d\) disjoint pairs from \(D_0\). For \(J\subseteq[d]\)
form \(K_J\) by adjoining the square roots of the products of the
pairs indexed by \(J\). Allow a fixed finite list of varieties
\[
  \operatorname{Res}_{K_J/\mathbb Q}(E_{au}|_{K_J}),
       \qquad u\text{ a product of primes in }D_0 ,
\]
all twisted by \(m\). The binary modules are
\(W_J=V[\operatorname{Gal}(K_J/\mathbb Q)]\) with sum maps
\(\pi_J:W_J\to V\), also used on cohomology. For the tuple of forms
and any prescribed earlier history use test wedges \(t_i\) and require
\[
             t=\sum_{i:J_i=[d]}(\wedge^2\pi_{J_i})t_i\ne0
                  \quad\text{in }\bigwedge^2 H^1(\mathbb Q,V).     \tag{9}
\]
We claim \(o(M(Y))\) for the corresponding sign sum with the single
label condition, for all such fixed data. The desired case has
\(d=0\) and one curve.

Within a label the binary Selmer spaces of the list are constant.
At \(2,431,p\mid a,\infty\) the local square classes are fixed.
At every prime of \(\mathcal U\), even in \(D_0\), local \(H^1\)
vanishes by filtering \(W_J\) by copies of \(V\) (use the augmentation
ideal of the binary group algebra). Elsewhere the conditions are
unramified. The filtration also excludes rational two-torsion.
All dimensions are bounded in terms of \(k\) and the fixed data.
Indeed for \(V\), allowing ramification at a new odd good prime
adds at most two dimensions by restriction to inertia, since the
maximal elementary abelian two-quotient of inertia is cyclic.
Start with finite cohomology unramified outside \(2,431,\infty\)
and use the filtration for \(W_J\). Ramification at primes of \(m\)
need not be allowed by local vanishing. Hence the number of earlier
histories and Fourier characters stays bounded. The product
polarisation has a rational symmetric divisor given by summing
the origins on the factors, so the alternating lifting rule applies.

#### The first form

For each label choose the reference prime \(r\in(R/2,R]\) obtained
above. Eventually it avoids \(D_0\). The contribution of \(r\mid m\)
is \(O(Y/r)=o(M(Y))\). Compare the twist at \(r\) with the one at
\(m\) by the character of \(rm\). It is trivial at \(2,431,\infty\)
and at all primes of \(a\). As in
[P14, One large prime](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex),
the first sign on the label is a fixed sign times a product of
prime signs \(\psi(\ell)\), \(\ell\mid m\). We detail why the
fields remain small and the sign balanced.

For each pair of input cocycles \(x,y\) on the same variety choose
a primitive \(\gamma\) of their cup product via the polarisation.
Local isotropy and Brauer reciprocity give existence. Remove unwanted
odd inertia outside \(2,431,a,D_0,r\) by quadratic characters as in
[Theorem G](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex).
At \(\ell\mid m\) the contribution is the bit
\(\gamma(g)+e((g-1)^{-1}x(g),y(g))\) for Frobenius \(g\), with \(e\)
the binary Weil pairing. Here \(g-1\) is invertible on every graded
piece. At \(v\in D_0\cup\{r\}\) the character can be nontrivial.
Use [Morgan, Proposition 3.3, proof (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=10)
at the cochain level. Since \(x=dP_v\) locally, the coboundary
of \(1\otimes P_v\) is an allowed local lift with zero class.
Subtracting it from \(1\otimes x\) gives the diagonal image of
\(\chi_{rm}\cup P_v\). The extra invariant is therefore
\(\operatorname{inv}_v(\chi_{rm}\cup(P_v\cup y+\gamma))\).
The second factor is a character. This contributes a constant and
a quadratic label on the factors of \(m\), including at \(r\).
This use of the local formula does not assume the character trivial
at those comparison places.

Consequently \(\psi\) on \(\mathcal U\) is a class function in a
Galois field \(H\) with the actions, cocycles, primitives, local
quadratic labels and \(\ell_a\). The degree is bounded. The actions
and cocycles take boundedly many values, and on their common kernel
each primitive is a conjugation-invariant binary character by its
coboundary formula. Only boundedly many quadratic labels are used.
The ramification bound gives
\(\log|\operatorname{disc} H|\ll 1+\log a+\log r=o(\log Y)\).

There is a central commutator \(z\) in this field preserving all
labels and reversing the sign over every three-cycle. To see it,
use the [inertia differences of Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Choose \(b_0,h'\) fixing \(V\) and the pair fields, with independent
choices of evaluations on a basis of the span of all projected
classes. These choices are unrestricted by the same evaluation
argument, since the pair fields are abelian. Recursively commute
\(b_{i-1}\) with inertia swapping only pair \(i\), obtaining \(b_i\).
For a cocycle its value is changed by the action of that swap minus
one, since \(b_{i-1}\) fixes all modules. At \(b_d\) it vanishes on
proper subsets and equals the constant vector of the coordinate sum
evaluated at \(b_0\) on full sets. Now \(z=[b_d,h']\) fixes all
cocycles, actions and quadratic labels, and is central by the
invariance of the primitive characters. The change in the primitive
is the sum of the two cross pairings of the evaluations at \(b_d,h'\).
Thus we can realise the pairing of \(t\) with any decomposable dual
wedge by using two vectors of Weil pairing one. Some such wedge
reads one by (9).

For every fixed \(\epsilon>0\), uniformly for \(Y^\epsilon\le x\le Y\)
and any fixed value of the prime label,
\[
 \sum_{\substack{\ell\le x,\ \ell\in\mathcal U\setminus(D_0\cup\{r\})\\
                  \ell_a(\ell)=\text{given label}}}
                  \psi(\ell)\log\ell=o(x).                         \tag{10}
\]
Indeed pair \(g,zg\) using the same abelian subgroup
\(\langle g,z\rangle\) in
[Thorner–Zaman, Theorems 1.4 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6).
The logarithm of the discriminant-conductor parameter is
\(O(1+\log|\operatorname{disc} H|)\) by conductor-discriminant
and bounded degree. The errors are \(o(x/\log x)\) before weighting.
The classes have equal size. A zero with
\(1-\beta\gg 1/(1+\log|\operatorname{disc} H|)\) is negligible.
For a closer zero in the simple-zero region, factor \(\zeta_H\)
over the fixed field of \(\langle b_d,z\rangle\). Conjugation by
\(h'\) preserves the unique vanishing character and sends \(b_d\)
to \(b_d\) times \(z^{\pm1}\), so this character kills \(z\).
The zero is thus already present in the zeta function of the fixed
field of \(z\). Refactoring over the fixed field of \(\langle g,z\rangle\)
shows that the exceptional coefficients for \(g,zg\) coincide.
This is the [exceptional term argument in P14](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex).
Partial summation, using the estimate down to \(Y^{\epsilon/2}\),
gives (10).

To pass to unrestricted products, weight the sum by \(\log m\),
open it as \(\sum_{\ell\mid m}\log\ell\) and write \(m=\ell n\).
For \(0<\epsilon<1/2\), primes up to \(Y^\epsilon\) cost
\[
 \sum_{\ell\le Y^\epsilon}(\log\ell) M(Y/\ell)
                         \ll \epsilon M(Y)\log Y
\]
by the ordinary prime harmonic estimate. For larger primes fix \(n\).
The required prime label is determined. Dropping \(\ell\nmid n\)
costs \(O(Y\log Y\sum_{\ell>Y^\epsilon}\ell^{-2})\).
By (10) the remaining absolute cost after summing primes first is
\[
 o(1)Y\sum_{\substack{n\le Y\\n\text{ a }\mathcal U\text{-product}}}1/n
       =o(M(Y)\log Y)
\]
by partial summation of \(M\). Replacing \(\log m\) by \(\log Y\)
costs at most \(\int_1^Y M(t)\,dt/t=O(M(Y))\). Send \(\epsilon\)
to zero. This proves the first step with the required uniformity.

#### Reducing higher forms

Let \(f(m)\) be the sign with both indicators, extended by zero.
For fixed distinct \(p,q\in\mathcal U\setminus D_0\) consider the
sum of \(f(pn)f(qn)\) on squarefree \(\mathcal U\)-products \(n\)
avoiding \(D_0,p,q\), through \(Y/\max(p,q)\). If the two prime
labels differ the product vanishes. Otherwise \(n\) has a single
prescribed label and \(pq\) is square at the original places,
including the moving support. We show the sum is \(o(M(Y))\).

Add \(p,q\) as one new pair. For each old variety \(B\) take both
twists \(B_p,B_q\) and \(A=\operatorname{Res}_{\mathbb Q(\sqrt{pq})/\mathbb Q}
(B_p)_{\mathbb Q(\sqrt{pq})}\), suppressing the common \(n\)-twist.
These are of the allowed types since the pair fields are independent.
On the common \(j\)-th space the sum of the two forms is the
\((j-1)\)-st form of \(A\) evaluated on lifts orthogonal to the
kernel of the coordinate sum \(\pi\) on \(F_{A,j-1}\).
Indeed the sum-and-difference isogeny \(\phi\) satisfies
\(\phi^\dagger\phi=2\) and \(\phi^\dagger=(\pi,\pi)\) on two-torsion.
Matched lifts \(v\) to \(2^j\)-Selmer give \(2^{j-2}\phi v\)
as such a lift, by naturality. Two orthogonal choices differ by
a kernel element pairing trivially with the other lift. See
[Theorem H, comparison (*)](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
and [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).

Partition the enlarged list by histories through \(j-2\). On each
part the product is a function of the \((j-1)\)-st forms. Extend
by zero if an old indicator fails or an orthogonal lift is missing.
Adding a form pulled back by the full coordinate sum to all factors
using every pair preserves both indicators (the separate twists
omit the new pair) and the tests against \(\ker\pi\).
It adds the value of the translating form on \(t\) to the exponent,
by composition of coordinate sums. Hence the Fourier expansion uses
only characters nontrivial under these translations, all satisfying
(9) for the enlarged list. Induction at \(j-1\) gives the asserted
bound, since the partition and expansion have bounded size. No
lower bound on the frequency of a history is required.

Finally choose any fixed finite \(P\subset\mathcal U\setminus D_0\)
and put \(W=\sum_{p\in P}1/(p+1)\). On **all** squarefree
\(\mathcal U\)-products avoiding \(D_0\), divisibility by these
primes is asymptotically independent with those means by Theorem 6
with fixed exclusions. The count \(\omega_P\) of such divisors has
limiting variance at most \(W\). Replacing \(W\) by \(\omega_P(m)\)
in \(W\sum f(m)\) costs at most \((\sqrt W+o(1))M(Y)\).
Opening \(\omega_P\) and applying Cauchy–Schwarz in \(n=m/p\)
bounds the square of the weighted sum by
\[
 M(Y)\sum_n\left|\sum_{\substack{p\in P,\ p\nmid n\\pn\le Y}}
                         f(pn)\right|^2.
\]
The diagonal inside the outer factor is at most \((W+o(1))M(Y)\)
and the finitely many cross terms have just been treated.
The normalised limsup is at most \(2/\sqrt W\). Let \(P\) grow
after taking the limit. The reciprocal sum diverges by Chebotarev.
This proves the lemma.

### Completing the count

For each regular support and label with \(am\equiv1\bmod4\), the
first Selmer space is fixed. Fourier inversion of the lemma makes
every next alternating form uniform on its current space up to
\(o(M(X/a))\) in counts on each prescribed history. The number of
spaces and histories for fixed \(k\) and height is bounded, so the
sum of these errors is \(o(M(X)L^k)\). This proves the successive
transitions in (5)–(7) by (4). In particular all the assertions about
finite groups require only finitely many steps. The estimates give
no uniformity for \(k\) or the height growing with \(X\).

## Exact checks and scope

From the repository root with PARI/GP 2.15.4 and Python 3.12.3 run

~~~sh
gp -fq < research/arithmetic/hecke-slice-profiles/replay/fixed_lambda_sha.gp
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py --lifting
~~~

The [seed checker](hecke-slice-profiles/replay/fixed_lambda_sha.gp)
prints \(p,a_p,g_p,2+2g_p\) and the number of successful residue
comparisons. The exact rows are \((61,2,1,4,4)\),
\((11833,-22,2,6,4)\), and \((109,-14,1,4,0)\). The last is a split
control where the proposed classes miss the ramified condition.
In internal negative tests, changing the expected trace at 61,
removing its unit adjustment and interchanging the last two roots at
109 each triggered the corresponding check.
The other replays check the six finite cyclotomic inputs and finite
linear algebra, respectively. These are internal checks. The density
claims depend on the written proofs, especially the uniform label
and higher-form estimates. No independent review or priority claim
is implied.
