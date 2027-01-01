# An infinite rank dichotomy at 431

One list of primes gives two fixed curves and a single tower. The
characters of each level pick out the even subproducts on one curve
and the odd subproducts on the other. We arrange that on **every**
finite support the first Cassels–Tate matrix is the adjacency matrix
of a complete graph. Its radical has dimension zero or one according
to the parity of the support.

## Statements

Let \(E=[1,-1,1,-9,-8]\) over \(\mathbb Q\), \(G_d=E^{(d)}\), and set
\[
 \mathcal D_0=\{d\in\mathbb Z\setminus\{0\}:\ d\text{ squarefree},
      \ 431\nmid d,\ \operatorname{Sel}_2(G_d/\mathbb Q)=0\}.
\]
Fix a nonsquare \(c\bmod431\). A list for \(d\) consists of increasing
primes \(p_1,p_2,\ldots\) satisfying
\[
 p_j\equiv c\bmod431,\qquad
 p_j\equiv1\bmod\operatorname{lcm}(840,|d|,p_1,\ldots,p_{j-1}).
                                                               \tag{1}
\]
For \(T\) finite put \(P_T=\prod_{i\in T}p_i\), including \(P_\varnothing=1\).
With one prime per label define
\[
 A=G_d,\qquad B=A^{(p_1)},\qquad
 K_m=\mathbb Q(\sqrt{p_1p_i}:2\le i\le m),\qquad N_m=2^{m-1}.
                                                               \tag{2}
\]
Write \(X(C/L)=\mathrm{Sha}(C/L)[2^\infty]\) and
\(S(C/L)=\operatorname{Sel}_{2^\infty}(C/L)\) with the full Kummer
conditions. Write \(C_2=\mathbb Z/2\) and \(D=\mathbb Q_2/\mathbb Z_2\).

**Theorem 1 (One tower, without a rank converse).**
For each \(c\), all but at most **one** \(d\in\mathcal D_0\) admit
a list (1) with the following simultaneous properties. On every
\(A_T=A^{(P_T)}\) the marked two-Selmer group has basis
\((a_i)_{i\in T}\) and its first pairing has matrix \(I+J\) over
\(\mathbb F_2\), with \(J\) all ones. For \(t=|T|\),
\[
 \begin{array}{c|c|c}
 &2\operatorname{Sel}_4(A_T/\mathbb Q)& S(A_T/\mathbb Q)\\ \hline
 t\text{ even}&0&C_2^{\,t}\\
 t\text{ odd}&\langle\sum_{i\in T}a_i\rangle&D\oplus C_2^{\,t-1}.
 \end{array}                                                    \tag{3}
\]
In the even case the rank is zero and \(X(A_T/\mathbb Q)=S(A_T/\mathbb Q)\).
In the odd case the rank is at most one. For **every** \(m\ge2\),
\(K_m\) is totally real of degree \(N_m\), and
\[
 \boxed{\quad \operatorname{rank} A(K_m)=0,\qquad
       |X(A/K_m)|=2^{mN_m},\qquad
       \operatorname{corank}_{\mathbb Z_2} S(B/K_m)=N_m .\quad}     \tag{4}
\]
The rank of \(B(K_m)\) is at most \(N_m\).
At \(m=1\) the two ranks have the same bounds and the corank is one,
but \(K_1=\mathbb Q\) and \(X(A/\mathbb Q)=0\), of order one.

**Corollary 2 (Rank dichotomy with the low-corank converse).**
Using the [all-prime Selmer converse, Theorem 1.1 at two](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3),
on the **same list**, every \(A_T\) of odd support has rank one over
\(\mathbb Q\) and
\(X(A_T/\mathbb Q)\simeq C_2^{\,t-1}\). Thus
\[
 \operatorname{rank} B(K_m)=[K_m:\mathbb Q]=2^{m-1}
 \qquad(m\ge1).
\]
In fact \(B(K_m)\otimes\mathbb Q\) is the regular rational representation
of \(\operatorname{Gal}(K_m/\mathbb Q)\).

The exception bound is across the entire family for fixed \(c\).
This covers [the positive family \(Z\)](HECKE_TWO_FIXED.md#common-vertices-across-different-bases)
and all \(d=-q\) in the [negative three-cycle family](../combinatorics/THETA_THREE_CYCLES.md#signed-three-cycle-twists),
where \(q\equiv3\bmod4\) is prime, \(q\nmid862\), and \(x^3-x-8\)
is irreducible modulo \(q\). Both residues \(3,7\bmod8\) work.
Indeed for these \(q\) the signed twist
preserves the zero two-Selmer group of \(E\). In particular one
can start with the two candidates \(-3,-11\) and \(c=13\). The cubic
\(x^3-x-8\) has no root modulo 3 or 11 (modulo 11 the values of
\(x^3-x\) are \(0,\pm1,\pm2,\pm5\)), and \((13/431)=-1\).
Thus at least one of \(E^{(-3)},E^{(-11)}\) works. For any
candidate pair the construction selects a base and then \(p_1\) by
infinite Ramsey.
The argument gives no effective bound for the thinned primes or
advance identification of the successful candidate.

For comparison, [Costa and Lozano-Robledo, Theorem 1.2(3), v2](https://arxiv.org/pdf/2610.31925v2#page=2)
construct multiquadratic fields for a curve of negative root number
with all generator twists of negative sign. Their equality in (3a)
uses analytic rank one on every nontrivial product. Their alternative
(3b) gives lower bounds under further hypotheses. Here the prime
choice must control the full Selmer corank on **all** odd products
and the integral order on the even side at once.

## A joint prime choice

**Lemma 3 (Opposite rows with zero offsets).**
For any two distinct \(d_0,d_1\in\mathcal D_0\) there is one infinite
list satisfying (1) for both, with a common marked basis on every
support. Write \(b_s(i,l)\) for the first pairing of \(a_i,a_l\)
on \(G_{d_s}^{(p_i p_l)}\), reading \(1/2\) as one. Then
\[
 b_0(i,l)+b_1(i,l)=1\quad(i\ne l),\qquad
 B_s(T)_{il}=b_s(i,l)\quad(i,l\in T,\ i\ne l),                  \tag{5}
\]
where \(B_s(T)\) is the actual first pairing on \(G_{d_s}^{(P_T)}\).
The second equality holds on odd as well as even supports.

We combine the [difference row](HECKE_TWO_HEIGHT.md#2-simultaneous-comparison)
with [insertion in all three orders](HECKE_PFAFFIANS_HEIGHT.md#choosing-the-fixed-primes).
The height hypotheses in those results are unnecessary here. We give
the local argument for the two specified twists and make the two
prescriptions in a common finite quotient.

### Common classes

Write \(V=E[2]\), \(F=\mathbb Q(V)\). The
[base descent](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
and [graph calculation](HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
give residual image \(S_3\) with sign field \(\mathbb Q(\sqrt{-431})\).
All twists have this marking. At 431 both bases have multiplicative
reduction with discriminant valuation one. At any vertex of (1)
Frobenius is a transposition. Its unramified Kummer line \(L\) and
the ramified twist line \(M\) are transverse. The latter is independent
of the unit part since there are just two singular lines in the common
quadratic plane. Here we use [Mazur–Rubin, Lemmas 2.10–2.11](https://arxiv.org/pdf/0904.3709#page=7)
and [Klagsbrun–Mazur–Rubin, Lemmas 5.2 and 5.4](sources/klagsbrun-mazur-rubin-disparity-1111.2321v4.pdf#page=12).
Twisting by any product in the list preserves the other conditions.
The product is square at two, infinity and all prime divisors of
\(d_0d_1\), is a unit at 431 where the multiplicative valuation is
odd, and is unramified at the remaining good odd places.

Put \(S_0=\{\infty,2,431\}\cup\{\ell:\ell\mid d_0d_1\}\) and
\(\mathcal H=H^1_{S_0}(\mathbb Q,V)\), the
classes unramified outside \(S_0\). As in the
[common vertex construction](HECKE_TWO_FIXED.md#common-vertices-across-different-bases),
require at each new vertex \(p\) that
\[
                 \operatorname{loc}_p h=0\qquad(h\in\mathcal H). \tag{6}
\]
For either base switching just \(p\) injects the resulting Selmer
space into \(M_p\) by base vanishing. Its dimension changes parity by
[Klagsbrun–Mazur–Rubin, Theorem 3.9](sources/klagsbrun-mazur-rubin-disparity-1111.2321v4.pdf#page=7).
Hence there is a unique nonzero class. It vanishes on \(S_0\).
Indeed the image of \(\mathcal H\) on \(S_0\) is Lagrangian by the
proof of that theorem, and complementary to either product of base
Kummer spaces there by base vanishing. Localization on \(\mathcal H\)
is injective for the same reason, so \(\mathcal H\) is finite.
Reciprocity and (6) make the switched class on \(S_0\) orthogonal to
that image, hence zero. It now satisfies both switched structures,
so the classes agree. Denote the class at \(p_i\) by \(a_i\).

Require each new prime to give zero localizations of every earlier
\(a_i\). Reciprocity gives the reverse zeros, since \(L\) and \(M\)
pair perfectly. Thus the original Selmer graph is edgeless.
On any support the indicated classes belong to both Selmer groups,
are independent by their distinct ramification, and span by subtracting
ramified coordinates and using base vanishing.

To see availability, take a basis of \(\mathcal H\) and append the
earlier \(a_i\). The latter are independent modulo \(\mathcal H\) by
inertia. On \(G_F\) their joint evaluation, including the basis, is
onto the corresponding power of \(V\), even after fixing abelian
data. Indeed \(H^1(S_3,V)=0\) by the normal subgroup of order three,
\(V\) is simple with endomorphism ring \(\mathbb F_2\), and a proper
submodule of a sum of copies would be killed by a nonzero combination
of projections. Further abelian restrictions preserve the image since
it has no nonzero trivial quotient. This is the
[simultaneous evaluation argument](HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
The combined progression (1) is compatible by the sign field and
the Chinese remainder theorem. At each step we can therefore start
with Frobenius giving (6) and the zero row, by projecting evaluations
to \(V/(\sigma-1)V\) for the residual transposition \(\sigma\).

### One local test for two kinds of change

Use the quadratic characters of \(\delta=d_0d_1\) and of the old
vertices \(p_k\). They all split at every other vertex, by (1)
and reciprocity, including for negative or even \(\delta\).
For \(u=\delta\) or \(u=p_k\) and \(i\ne k\) in the latter case,
compare \(C=G_{d_0}^{(p_i)}\) and \(C^{(u)}\). Their common Selmer
space is the line on \(a_i\). For \(u=\delta\) this follows from
the common classes, and for \(u=p_k\) it follows by intersecting
the singleton with the plane.

The sum of the first pairings on the common space is the pairing
for the diagonal and sum sequence
\[
  0\longrightarrow V\xrightarrow{\Delta}
    \operatorname{Ind}_{\ker\chi_u}^{G_{\mathbb Q}} V
       \xrightarrow{+} V\longrightarrow0
\]
with sum, induced Kummer and intersection conditions, respectively.
It vanishes on the line by alternation. By
[Morgan–Smith, (8.2)–(8.4) and Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=35)
choose an induced Selmer lift of \(a_i\). Adjust by a coboundary
to project to our chosen representative. In geometric coordinates
the character interchanges the copies, so the lift is
\[
        X_{u,i}=(a_i,0)+\Delta z_{u,i},\qquad
                  dz_{u,i}=\chi_u\cup a_i .                     \tag{7}
\]
Choose all such lifts for earlier indices **before** choosing the
new prime. Let \(\lambda_\sigma\) be the quotient to the binary
coinvariant line at a transposition.

For any support \(T\) containing \(i,l\), \(l\ne i\), and omitting
\(k\) if \(u=p_k\), compare \(G_{d_0}^{(P_T)}\) with its \(u\)-twist.
The change on \(a_i,a_l\) is
\[
                    \lambda_{\sigma_l} z_{u,i}(\mathrm{Fr}_{p_l}).
                                                               \tag{8}
\]
Here \(\sigma_l\) acts on \(V\). We detail why no other term enters.
Keep (7) as global cocycle lift. At \(S_0\) outside 431 and at
\(p_i\) and the possible \(p_k\), the additional product is locally
square. At 431, if \(\chi_u\) splits, the two Kummer conditions are
unchanged on the copies by odd multiplicative valuation. Otherwise
the unramified quadratic extension makes the additional unit square.
At other unchanged good odd places use unramified conditions over
the quadratic algebra. This verifies the induced conditions by
[Shapiro for Kummer images, Example 4.6](https://arxiv.org/pdf/2206.13403#page=13).

At each additional vertex \(p_h\), the character splits and \(a_i\)
is locally zero. The two coordinates of the original lift thus
have equal unramified classes, given by the reduction of \(z_{u,i}\)
in the coinvariants. One may use a local coboundary lifting \(a_i\)
for the new condition. By [Morgan–Smith, Definition 3.2](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=11)
the global cocycle permits zero correction cochain. The diagonal
discrepancy pairs with \(a_l\), which is locally zero unless \(h=l\).
At \(p_l\) it generates the transverse line, giving (8). This
description by local classes also proves invariance under the choice
of Frobenius. In particular (8) is independent of every extra vertex.
For \(u=\delta\) the change is the difference of the two bases on
that pair, on **any** support. Thus a zero insertion on the first
base is automatically a zero insertion on the second.

### Inserting the latest prime

On the first base take the full earlier support \(U\).
For a candidate \(b\) satisfying the progression, (6) and the zero
row, let \(R_{il}(b)\) be the change on \(a_i,a_l\) on adjoining
\(b\) to \(U\). To prescribe these changes compare with a fixed
candidate \(b_0\). For each \(i<l\) take a binary cochain
\(d\gamma_{il}=a_i\cup_e a_l\), with \(e\) the Weil pairing.
It exists by Kummer isotropy and the local-global theorem for the
Brauer group. Outside \(S_0\) and the old vertices remove any
extra inertia by adding signed prime characters. Indeed the
restriction there to inertia is a character, the only nonzero
possibility is the tame quadratic character, and only finitely many
occur. Choose \(b_0\) and new candidates away from extra ramification
of all the data.

For \(\tau\) at either candidate, put
\[
 \psi_{il}(\tau)=\gamma_{il}(\tau)+e(P,a_l(\tau)),\qquad
                         (\tau-1)P=a_i(\tau).
\]
The zero row ensures a solution \(P\) and puts \(a_l(\tau)\)
in \((\tau-1)V\). Thus \(\psi_{il}\) is independent of the choice
of \(P\), since the fixed line is orthogonal to that image. Then
\[
 R_{il}(b)+R_{il}(b_0)
    =\psi_{il}(\mathrm{Fr}_b)+\psi_{il}(\mathrm{Fr}_{b_0}).         \tag{9}
\]
Indeed \(\chi=\chi_{bb_0}\) splits at all old places, including
431 by the common residue. In the same induced sequence the global
cochain lift \((a_i,0)\) has differential \(\Delta(\chi\cup a_i)\),
with correction \(\chi\cup\gamma_{il}\). Use that lift at split
places and unramified local lifts elsewhere away from \(b,b_0\),
giving zero invariants. At each of these two primes take the local
coboundary \(d(P,0)\). The invariant pairs the ramified character
with the unramified character \(\gamma_{il}+e(P,a_l)\), giving (9).
See the [local comparison (5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison)
for the conjugation calculation as well. The no-fixed-vector
hypothesis of [Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
fails here. The zero row supplies the local coboundaries directly.

### Simultaneous translations

Take one finite Galois quotient recording the action on \(V\), the
old cocycles, (7), the \(\gamma_{il}\), the basis in (6) and all
the prescribed abelian data. In (9) only \(\psi_{il}\) at the moving
prime is needed, so this quotient is fixed before choosing \(b\). Such a
quotient exists by continuity and compactness. For \(g,h\in G_F\),
put \(w=[g,h]\). All abelian data are fixed by \(w\), and every
ordinary \(V\)-cocycle vanishes on it. The two differential equations
give, by comparing \(gh\) with \(hg\),
\[
 \begin{aligned}
 \gamma_{il}(w)&=e(a_i(g),a_l(h))+e(a_i(h),a_l(g)),\\
 z_{u,i}(w)&=\chi_u(g)a_i(h)+\chi_u(h)a_i(g).
 \end{aligned}                                                  \tag{10}
\]
Left multiplying the candidate Frobenius by \(w\) adds precisely
these values before the projections in (9) and (8), since the cross
terms vanish. This keeps (6), the zero row and the progression.

The characters \(\chi_\delta,\chi_{p_k}\) are independent on \(G_F\).
The old primes separate their own coordinates by valuation. The
remaining \(\delta\) is nonsquare and prime to 431, so cannot
represent the residual sign field. With any assigned values of these
characters the old cocycle evaluations are free by the evaluation
argument above.

* Take \(g,h\) with all these characters zero, supported in old
  evaluations at just \(i\) and \(l\) respectively, with values
  pairing to one. This toggles only \(R_{il}\). Set every \(R_{il}=0\).
* For each \(u\) take \(g\) with character vector the unit at \(u\)
  and all old evaluations zero. Take \(h\) with characters zero and
  arbitrary old evaluations. This leaves every \(R_{il}\) fixed and
  changes only the \(u\)-row of (8) with \(p_l=b\), freely in every
  applicable coordinate \(i\). Set that row to all **ones** for
  \(u=\delta\) and all **zeros** for each \(u=p_k\).

All resulting tests are conjugacy invariant by their local descriptions.
[Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
therefore gives an arbitrarily large prime realizing them together.
For a triple with latest vertex \(b\), (9) controls insertion of
\(b\) on the older pair, and the two ordered choices \(k,i\)
control insertion of either older vertex on the other pair.
Formula (8), also applied to \(u=b\) after selection, makes each
change independent of the surrounding support. Deleting extra
vertices one by one gives (5) on the first base and hence on both.
The empty and singleton initial stages require no triple tests.
Iterating with finitely many conditions at each step proves Lemma 3.

## From the common list to the tower

Colour every pair of indices by \(b_0(i,l)\). By infinite Ramsey
there is an infinite monochromatic subsequence. Indeed choose a
vertex, keep an infinite tail of one colour from it, and repeat
inside the retained tail. Infinitely many chosen vertices have the
same forward colour. On these vertices take \(d_0\) if that colour
is one, and \(d_1\) otherwise. By (5) all pairings on the selected
base now have every off-diagonal entry one, on every finite support.
Condition (1) survives thinning. Relabel **after** thinning and fix
\(p_1\) once. We have succeeded for at least one of any two given
parameters, so two failures for the same \(c\) are impossible.
This argument neither chooses the absolute bit on a prescribed
base nor interchanges the finite and infinite prime choices.

### The odd radical and the full Selmer group

For \(x\in\mathbb F_2^t\) the matrix sends \(x\) to
\(x+(\sum_i x_i)\mathbf1\). Its kernel is zero in even size
(including zero) and exactly the constant line in odd size.
By [Morgan–Smith, Theorem 1.3 and Example 1.4](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5)
this kernel is \(2\operatorname{Sel}_4\). To see why a line
forces **corank** one, write
\[
 F_j=2^{j-1}\operatorname{Sel}_{2^j}(A_T/\mathbb Q)
                   \subseteq \operatorname{Sel}_2(A_T/\mathbb Q).
\]
The [lifting rule (2)](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group)
makes \(F_{j+1}\) the radical of an alternating form on \(F_j\).
It applies since the origin gives the polarization and \(V\)
has no rational invariants. In particular a line stays a line
forever. Writing \(S_T=S(A_T/\mathbb Q)\), one has
\(F_j=(2^{j-1}S_T)[2]\), since no rational two-torsion intervenes
in identifying finite Selmer groups with \(S_T[2^j]\).
By finite descent \(S_T\) is a sum of finitely many copies of \(D\)
and finite cyclic two-groups (dualize and use finite generation over
\(\mathbb Z_2\)). Thus the stable dimension counts the copies of
\(D\), and \(\dim F_1-\dim F_2\) counts the factors of order two.
This proves (3). Kummer gives the even rank and group and the odd
upper bound. At this point the odd divisible line could still
come from \(\mathrm{Sha}\).

### The two sets of characters

Each squareclass \(p_1p_i\) is independent of the others by the
valuation at \(p_i\) for \(i>1\). They span exactly the even
supports on \([m]\), so the real fields (2) form a tower of degree
\(N_m\) with successive degrees two. No \(\sqrt{p_i}\) belongs to
the tower. Adjoining \(\sqrt{p_1}\) itself would identify \(A\)
and \(B\). For \(A\) the rational character twists are the even
\(A_T\). For \(B\) the same characters give
\[
                   B^{(P_T)}\simeq A_{T\triangle\{1\}},
\]
running through **every odd support exactly once**.

Rationalized points decompose into the character spaces, each
identified by the twist isomorphism with the rationalized points
of the corresponding rational twist. The full primary Selmer
coranks also add. Indeed for any subfield \(L\subseteq K_m\)
and \(C=A,B\), take the sum of signed restrictions from all the
character twists for \(L\), and the tuple of signed traces back.
These maps preserve Kummer conditions by restriction and norm of
points. Their composites in either order are multiplication by
\(n=[L:\mathbb Q]\), by character orthogonality and the sum of the
signed group-ring traces. Explicitly, restriction after the matching
trace acts upstairs by \(\sum_g\chi(g)g\). Summing over \(\chi\)
gives \(n\). In the other order each matching composite gives \(n\)
and a mixed composite restricts to zero by orthogonality. Restriction
on torsion cohomology is injective by inflation–restriction, since
\(L\) is disjoint from \(F\) (the unique quadratic subfield
of \(F\) is imaginary) and there are no two-power torsion points.
Thus after Pontryagin duality and tensoring
with \(\mathbb Q_2\) they are isomorphisms up to the factor \(n\).
The same identities descend by Kummer to primary \(\mathrm{Sha}\).
This gives rank zero for \(A\), corank \(n\) and the rank bound
\(n\) for \(B\) over \(L\). The integral order needs an extra term.

### The local contribution to the order

In fact for every finite subfield \(L\) of \(\bigcup_m K_m\),
write \(W\) for its space of even supports in some \([m]\), and
\(r\) for the size of their union. We show
\[
              \log_2|X(A/L)|=n r,\qquad n=|W|=[L:\mathbb Q].     \tag{11}
\]
This adapts [the field formula (15)](../combinatorics/ARITHMETIC_INTERLACE.md#passing-to-the-field-of-even-products),
whose stated base is \(E^{(-q)}\). Here every old bad prime and two
split completely, including 431 since all products are even.
At \(p_i\) every other label is a local square by reciprocity and
(1). The local extension is therefore trivial or the ramified
quadratic extension by \(\sqrt{p_i}\), the latter exactly when
\(i\) occurs in \(W\). Thus \(r\) counts the ramified rational
primes. No other prime ramifies.

All intermediate groups needed for quadratic descent are finite
and the point groups have odd order. Indeed at each intermediate
field the relevant twists have character supports in an affine
subset of \(W\), all even. Their ranks vanish. The signed trace
identities and (3) bound the exponent of their primary groups by
twice the field degree, giving finiteness by finite descent.
As above there are no two-torsion points.

Here are the details of the [signed descent](HECKE_SHA_EXPONENT.md#the-extra-invariant-classes-and-the-order-in-every-degree).
At a quadratic step \(L'/L_0\) with involution \(g\), let \(Y\)
denote the upstairs group for the current curve \(C\), and \(Y_+,Y_-\)
the two downstairs groups for \(C\) and its quadratic twist.
Both restrictions are injective by inflation–restriction and odd
point order. Their adjoint traces are onto by the perfect alternating
pairings on these finite primary groups
([Morgan–Smith, Corollary 4.9](https://arxiv.org/pdf/2206.13403#page=14)).
Thus \((1-g)Y\) is the restricted copy of \(Y_-\).
The quotient \(Y^g/Y_+\) is the direct sum of the local
Weil–Châtelet restriction kernels. Indeed odd point order gives
descent on global primary cohomology. Every tuple in the local
kernels, killed by two, lifts to local classes on \(C[2]\).
Include these into \(C[2^j]\) for large \(j\). By
[finite Poitou–Tate duality (3.7)](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=13)
the obstruction modulo Kummer images pairs against the image of
the dual Selmer group under \(2^{j-1}\) in two-Selmer. This is
zero by rank zero and primary finiteness downstairs, so the tuple
lifts globally.

Away from the labels the only nonsplit local steps are unramified
at good odd places. There the unramified Kummer condition on
two-torsion is detected on unchanged inertia. At a ramifying label
the field below is locally \(\mathbb Q_{p_i}\) and the upstairs
curve identifies with the good one, with action on points either
ordinary or negated according to the downstairs twist. In first
cohomology the formal subgroup contributes nothing by unique
two-divisibility. The finite reduction group contributes its
two-torsion or its quotient by doubles, respectively, both of
order two by transposition Frobenius. There is no further local
step above this ramification. Consequently
\[
 \log_2|Y|=\log_2|Y_+|+\log_2|Y_-|
               +\#\{\text{places ramifying in this step}\}.
\]

In a quadratic flag to \(L\), a label ramifying at step \(j\)
has \(2^{j-1}\) places below it and occurs at \(n/2^j\) nodes
of the recursion. It contributes \(n/2\) in all. The leaves
contribute \(\sum_{T\in W}|T|=rn/2\), since each active coordinate
is a nonzero functional on \(W\). This proves (11). At \(K_m\)
all \(m\) coordinates are active exactly when \(m\ge2\), giving
(4). For example \(K_2\) has rational lengths \(0,2\) and two
ramified places, hence order \(16\). At \(K_3\) the even supports
are \(\varnothing,12,13,23\), giving length six plus six locally.
The odd supports are \(1,2,3,123\), each of corank one.

### Where the rank converse enters

Apply [OpenAI, The Selmer converse for elliptic curves at every prime, 7 October 2026, Theorem 1.1](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
only to the rational curves \(A_T\) for odd \(T\), at \(p=2\).
The hypothesis is the full primary corank one established in (3).
The theorem gives Mordell–Weil rank one and finite \(\mathrm{Sha}\).
Kummer then removes exactly the divisible summand in (3).
Each character of \(B\) contributes one dimension, proving
Corollary 2, also with rank \([L:\mathbb Q]\) on every finite
subfield \(L\) above. No converse over a growing field or BSD
leading-term formula is used.

The proof is internal. The converse is an accepted external input
with a [separate, incomplete proof audit](MORDELL_RAY_CASSELS_TATE_PAIRING.md).
Independent review should check the common classes across different
local conditions, the two translations in (10), and both signs in
the order recursion. The small levels illustrate the count and
supply no evidence of an infinite homogeneous list by themselves.
