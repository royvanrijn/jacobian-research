# The individual second pairing as a spin

Let \(E=[1,-1,1,-9,-8]\), \(A=E^{(-17447)}\) and \(A_r=A^{(r)}\).
Use the [first opposite plane](HECKE_PRIME_PAIRING.md). The admissible
primes are \(r\equiv1\bmod8\), nonzero squares at \(431,73,79,239,743\),
with \(t^3-t-8\) irreducible modulo \(r\). Write \(\mathcal P\) for those
of first bit zero. This last set has prime density \(1/384\).
All pairings below are on the marked plane of dimension two.

There are two ways to get rid of a field varying with \(r\).

* **Algebraic.** Use two quadratic residues of **one moving element
  of a fixed octic field**. The numerator and both denominators
  depend on the same prime. This gives a spin, with a fixed Frobenius
  correction. Its incidence relation has a directed edge without the
  reverse edge. Under the short real character sum conjecture below,
  the bit is fair even after any fixed Frobenius test. This would
  rule out every finite governing field.
* **Analytic.** A fixed ternary theta combination gives the exact
  central value after division by the real period. Its valuation reads
  every lifting stage by the [ordinary comparison and (T6)](HECKE_PRIME_TRANSFER.md#an-optimal-modification).
  The full Sha order in (12) uses the separate elliptic quotient input.

The [prime-transfer argument](HECKE_PRIME_TRANSFER.md) gives a modified
ternary series selecting the first-zero primes among three-cycles.
Any such single-character minimum must also select at least three
eighths of split primes in the same prescription. The [second bit](HECKE_PRIME_TRANSFER.md#the-second-bit-as-a-parity-of-square-shifts)
requires an additional parity of square shifts in (T8). Its
distribution on individual primes remains open.

The [fixed-divisor test](#a-fixed-divisor-test-for-prime-spins)
isolates a weaker sufficient condition for the first of these laws.
It leaves one qualitative cancellation problem on multiples of each
fixed squarefree ideal. The power saving in (7) would be more than
is needed for that purpose. The [conductor and shift counts](#how-many-large-character-sums-would-a-prime-bias-require)
below give a power saving on lines with primitive conductor up to
\(R^{2(n-1)/(3n-4)-\eta}\) for every fixed \(\eta>0\). Any surviving prime bias must involve at
least \(B^{n/2+\rho-o(1)}\) distinct larger conductors on some scales,
by [counting bases of rows](#a-stronger-count-of-distinct-conductors).

[Averaging directions](#averaging-generator-directions) gives a separate
test with two generator inputs. At direction size \(B^{1/2-o(1)}\)
a bias requires \(R^{3/2-o(1)}\) large conductor–shift pairs. A
[discrepancy estimate](#a-sufficient-condition-using-only-the-incidence-counts)
for the directions would suffice instead of short sums.
On the [theta side](#isolating-primes-in-the-ternary-coefficient-problem),
the contribution with two large prime factors has a power saving
in the smaller prime cutoff. This leaves a signed squarefree sum
at prime scale. Both routes still lack the final cancellation.

The spin identity, the bilinear estimate, and the central-value ratio
require neither (C) nor a general leading-term formula. In particular the conditional
density argument does not use BSD. The [distribution of differences](HECKE_PRIME_PAIRING.md#the-remaining-moving-evaluation)
by itself leaves an arbitrary function on individual primes.

## A four-coordinate lift

Write \(V=A[2]\), with additive Weil pairing \(e\).
Use inhomogeneous cochains throughout. Products of two vector
cochains include the pairing, in the order written. Identify
\(\mu_2\) with \(\mathbb F_2\), and use additive notation also
for \(\mu_4\), distinguishing its Galois action from the trivial
action on \(\mathbb Z/4\). Binary local invariants take values in
\(\mathbb F_2\) by doubling the numerator of the invariant in
\(\tfrac12\mathbb Z/\mathbb Z\).

Let \(\Sigma\) consist of infinity, 2, 431 and the four vertices.
The base has all lifting bits zero by the
[point at the origin of the cube](HECKE_PRIME_PAIRING.md#reciprocity-on-all-subproducts).
Choose four-Selmer cocycles \(x_4,y_4\) lifting a basis \(x,y\)
of two-Selmer on \(A\). Choose
\[
 d\gamma_4=y_4\smile x_4,\qquad \gamma=\gamma_4\bmod2 .
\]
This is possible since the local Kummer subgroups are self-annihilating
and the Brauer group injects into the sum of its local groups.
One may keep \(\gamma_4\) unramified outside \(\Sigma\).
At an extra odd prime its inertia restriction is a homomorphism
into \(\mu_4\) since the right side is unramified. It factors
through tame inertia and is a multiple of the Kummer cocycle of
that rational prime there. Subtract these multiples. The lifts,
the primitive and the torsion action factor as functions through
one fixed finite Galois group.

For a fixed Frobenius representative at \(r\) choose \(x_4,y_4\)
zero locally. Indeed \(g-1\) is invertible on four-torsion for that
three-cycle lift \(g\). Change by coboundaries and change the
primitive by the corresponding cup products with zero-cochains.
There are only finitely many such normalisations, all through the
fixed group. On the local group \(\gamma_4\) is then an unramified
character since \(r\equiv1\bmod4\). By the
[first-pairing formula](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
its reduction on Frobenius is zero exactly on \(\mathcal P\).
In fact the two normalised residual cocycles vanish locally, so the
local correction to the primitive is zero. In what follows take
\(r\in\mathcal P\), and let \(\chi\) be the character of \(r\).

Use the four-dimensional binary module \(D\) with action
\[
 g(a,v,c)=(a,gv+a x(g),c+e(y(g),gv)+a\gamma(g)).
 \tag{1}
\]
The primitive identity gives the group law. A cocycle
\((\chi,U,S)\) in this module means
\[
 dU=x\smile\chi,\qquad dS=y\smile U+\gamma\smile\chi .
 \tag{2}
\]
We require it unramified away from \(\Sigma,r\), with \(U\) locally
Kummer on \(\Sigma\), and \(S\) unramified at \(r\) in the normalisation
above. The character is zero at \(\Sigma\).

**Lemma (One central evaluation).**
These data exist, and for every such choice
\[
           B_2(r)=\gamma_4(g)/2+S(g)\quad\text{in }\mathbb F_2 .
 \tag{3}
\]
In this formula \(g\) denotes a local arithmetic Frobenius also on
the varying cocycle. Only the first term uses the fixed group.

**Proof.** Put \(R=\operatorname{Res}_{\mathbb Q(\sqrt r)/\mathbb Q}A\)
with the product polarisation after splitting. Record a point of
\(R[2^i]\) by the sum of its two coordinates and the second coordinate.
The action on \((a,b)\) is
\((ga,\chi(g)ga+(-1)^{\chi(g)}gb)\), using the integer lift
\(0,1\) of \(\chi\). By [the sum and diagonal sequence (R)](HECKE_PRIME_PAIRING.md#reciprocity-on-all-subproducts)
there are two-Selmer lifts \(X=(x,u),Y=(y,v)\) on \(R\).
The first pairing on \(X,Y\) is \(B_2(r)+B_2(1)=B_2(r)\).
The proof there applies with the additional product empty, and
any lifts work because the diagonal lies in the radical.
Arrange the first coordinates exactly as written by coboundaries.

Pointwise multiplication gives \(U=u+\chi x\), so that
\(dU=x\smile\chi\). Conversely any such \(U\) with the indicated
conditions gives a permissible \(X\). At \(r\) local first cohomology
of \(V\) and of \(R[2]\) vanishes. At the old places the restriction
splits. Everywhere else the condition is unramified. The right side
for \(dS\) is a cocycle. Locally it is exact by the Kummer pairing
at the old places, by the normalisation at \(r\), and by
unramifiedness elsewhere. Apply Brauer injectivity again and remove
extra odd inertia by quadratic characters. Adding \(\chi\) if needed
makes \(S\) unramified at \(r\).

Here are the cochain signs in (3). Lift \(X\) as a cochain to
\(f=(x_4,\widetilde U+\chi x_4)\) on \(R[4]\). Its differential
is \((0,2b)\) with
\[
 2b=d\widetilde U-x_4\smile\chi
       +2(\chi x)\smile\chi+2\chi\smile U .
\]
This follows by expanding \(\chi(gh)=\chi(g)+\chi(h)-2\chi(g)\chi(h)\).
Take an arbitrary \(\mu_4\)-lift \(\widetilde S\) of \(S\). A primitive
for \(y\smile b\) is
\[
 \epsilon=
 \frac{-y_4\smile\widetilde U-\gamma_4\smile\chi+d\widetilde S}{2}
    + S\smile\chi+y\smile(\chi U+U).
 \tag{4}
\]
The numerator reduces to zero by (2). For the differential use
\(d\chi=2\chi\smile\chi\) integrally and, in binary cochains,
\[
 d(\chi U+U)=\chi\smile U+U\smile\chi+(\chi x)\smile\chi.
\]
These two identities give \(d\epsilon=y\smile b\).

Use [Morgan–Smith, Definition 3.2 and Theorem 1.3](https://arxiv.org/pdf/2103.08530v3)
with the other argument on the left of the cup. To see the order
change directly, the homotopy for a two-cocycle \(b\) is
\(K(g,h)=e(b(g,h),y(gh))\). Its differential interchanges the two
products by addition. When \(b=dl\) locally, \(K\) differs from
\(l\smile y+y\smile l\) by the differential of \(e(l(g),y(g))\).
The diagonal pairs against the sum coordinate, which explains the
appearance of \(y\) alone.

At every place take a local four-Kummer lift of \(X\) with sum
\(x_4\). At the split places this uses the ordinary point Kummer
lifts on each factor. At \(r\) take the coboundary of a diagonal
lift since \(U\) is a coboundary there. Elsewhere unramified lifts
with the prescribed sum exist by choosing the value on Frobenius.
Indeed the projection of \(R[4]\) to its sum and its reduction to
\(R[2]\) jointly surject onto the fibre product over \(V\).
The local terms subtract the cup of \(y\) with the diagonal
difference. Thus in (4) one may replace the second coordinate
of \(f\) by that of the local lift when computing the invariant.

At \(\Sigma\), the numerator with this substitution represents
zero in \(H^2(\mu_4)\) by Kummer isotropy, so its half represents
zero in \(H^2(\mu_2)\) by the Brauer injections. The remaining
term \(y\smile U\) also vanishes in cohomology. At all good
places away from \(r\) use unramified cochains. At \(r\), \(y_4=0\),
\(\gamma_4\) is even and \(\widetilde S\) may be taken unramified.
Only \((\gamma_4/2+S)\smile\chi\) contributes. The invariant of an
unramified character against a uniformiser is its Frobenius bit.
This proves (3).

## A spin in degree eight

Act by (1) on the eight points \(\Omega=\{(1,v,c)\}\).
The action is transitive. Over the residual field the two independent
cocycles surject jointly onto \(V^2\), by the evaluation argument in
[Theorem G](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings).
Indeed the normal subgroup of order three in \(S_3\) has no fixed
vector, so \(H^1(S_3,V)=0\), and \(\operatorname{End}_{S_3}(V)=\mathbb F_2\).
Commuting two evaluations produces the independent central flip.
Let \(L\) be the degree-eight field of \(o=(1,0,0)\).
At a normalised prime the cycles have lengths \(1,1,3,3\),
with the two fixed points \(o\) and \((1,0,1)\). Mark a place in
the normal closure realising the chosen Frobenius. Write
\(\mathfrak r\) for the prime at \(o\) and
\(\mathfrak r_1,\mathfrak r_3\) for the linear and cubic primes
corresponding to \(c=1\).

**Theorem (Octic residue formula).**
Within each normalisation and each occurring narrow ray class of
\(\mathfrak r\) modulo the places over \(\Sigma\) (use 8 at two and
exponent one at the odd primes), choose one marked reference
\(\mathfrak b\mid b\) in that class. For \(r\ne b\) take
\[
       (\alpha)=\mathfrak r/\mathfrak b,\qquad
       \alpha\equiv1\text{ on the finite modulus},\qquad \alpha\gg0 .
\]
There is a fixed finite Frobenius correction \(\eta_b\) on the
marked primes such that
\[
 (-1)^{B_2(r)}
  =\eta_b(r)
     \left(\frac{\alpha}{\mathfrak r_1}\right)_L
     \left(\frac{\alpha}{\mathfrak r_3}\right)_L .             \tag{5}
\]
The product is independent of the allowed generator. The choices of
marked prime and reference do not change the corrected expression.

**Proof.** Fix a solution \(T_b=(\chi_b,U_b,S_b)\) of (2) at the
reference as in the lemma. Take the Kummer cocycle of \(\alpha\)
in the permutation module on \(\Omega\), with one square root per
embedding. Push it by the equivariant map sending each basis
element to its point in \(D\). Add the result to \(T_b\).
The first coordinate is \(\chi_r\) since \(N\alpha=r/b\).
At the old places the added cocycle is a coboundary by the ray
conditions. Its middle component there is a coboundary plus a
multiple of \(x\), hence Kummer. At \(b\) the inertia value of the
added cocycle on a tame generator is \(o\), exactly the inertia of
\(T_b\) in these coordinates. At \(r\) it too is \(o\), and
elsewhere outside \(\Sigma\) there is no ramification.
Here the middle component of \(T_b\) at \(b\) is locally a
\(V\)-coboundary, with trivial inertia, by the three-cycle action.

At \(r\) the last coordinate of the sum is unramified. Its added
value on Frobenius sums the Kummer signs over the two orbits
with \(c=1\). On each orbit this telescopes to the symbol in its
residue field, including the orbit of length three. Apply (3)
with \(\eta_b(r)=(-1)^{\gamma_4(g)/2+S_b(g)}\). These functions
factor through fixed finite groups. Formula (3) proves all the
choice assertions. In particular this spin uses other primes above
the **same** rational prime, even though its construction involves
a reference.

## A conditional distribution theorem

Use the following short-sum assumption, denoted here by (C). For every
fixed \(k\ge3\), every interval of length at most \(B\), and every
nonprincipal real Dirichlet character of modulus at most \(B^k\),
the sum on the interval is \(O_k(B^{1-\delta_k})\) for some
\(\delta_k>0\), uniformly in the initial point. This is
[Conjecture \(C_k\) in Koymans–Milovic, §2.5](https://arxiv.org/pdf/1809.09597#page=7)
with \(Q=B^k\), decreasing the saving to absorb epsilon.
We use it only in the linear sums below. A fixed finite list of
fields requires just one sufficiently large \(k\).

**Theorem (Individual second bits under short character sums).**
Assume (C). On \(\mathcal P\) both second bits have relative
natural density \(1/2\), also on every nonempty Frobenius refinement
of positive density in any fixed finite Galois extension. Thus
each occurs infinitely often. Among all rational primes the set
of admissible primes giving rank zero and exact primary group
\((\mathbb Z/4)^2\) has density \(1/768\). No fixed finite
extension governs the individual bit even up to a set of relative
density zero. The other half survives to eight-Selmer.
No assertion of exact exponent eight follows from survival.

We give the analytic argument because
[Koymans–Milovic, Theorem 1](https://arxiv.org/pdf/1809.09597#page=2)
assumes a Galois field and excludes inverse pairs in the set of
automorphisms. Here we have a relation on embeddings of a possibly
nonnormal field. Some edges occur in both directions. The proof
uses the linear and bilinear sums of
[Friedlander–Iwaniec–Mazur–Rubin](https://www.math.uci.edu/~krubin/preprints/spin.pdf).
A square sieve on the product of the differences will separate the
asymmetric edges from all reciprocal pairs.

### The relation on embeddings

**Proof.** Take a finite Galois extension \(M/\mathbb Q\) containing
all the fixed data in (5), including normal closures of the ray fields,
the normalisations, all reference solutions and any prescribed extra
Frobenius test. Discard its ramified primes and the finitely many
references. Fix a conjugacy class in the required stratum and choose
a representative \(g\). Use the normalisation for this element.
Put \(J=M^{\langle g\rangle}\), of degree \(n\), with distinguished
embedding \(i_0\). Then \(L\subset J\). Count degree-one primes
\(\mathfrak p\) of \(J\) with Artin symbol \(g\) for \(M/J\).
Each rational prime in the conjugacy class has exactly
\(|C_{\operatorname{Gal}(M/\mathbb Q)}(g)|/|\langle g\rangle|\)
such primes, by counting cosets. This symbol is a ray condition
since \(M/J\) is cyclic. The prime below in \(L\) is \(\mathfrak r\)
and its ray class is fixed by \(g\).

On the \(n\) embeddings introduce the invariant directed relation
\(\mathcal I\) whose row at \(i_0\) consists of all embeddings
restricting to points of \(\Omega\) with last coordinate one.
The row is invariant under \(\langle g\rangle\), so translation
defines all rows. There are no loops. Crucially
\(\mathcal I\ne\mathcal I^t\). Over the residual field choose an
element \(h\) with \(e(y(h),x(h))=1\) and \(\gamma(h)=1\) using
the central flip. Then \(\gamma(h^{-1})=0\). The edge from \(i_0\)
to \(hi_0\) has no reverse. This argument survives every enlargement
of \(M\).

For \(z\in J\) put \(P(z)=\prod_{i_0\to j} z_j\in J\), where \(z_j\)
is its \(j\)-th conjugate. Partition \(\mathfrak p\) by ordinary
ideal class and choose a fixed integral inverse representative
\(\mathfrak c\), prime to the fixed moduli. Write
\((\pi)=\mathfrak c\mathfrak p\).
Now \(N_{J/L}\mathfrak c\cdot\mathfrak b\) is principal, with
generator \(d_0\). We may take
\(\alpha=u N_{J/L}(\pi)/d_0\) for a unit \(u\) of \(L\).
The unit needed to impose the ray conditions can be chosen from
a finite list by the residues and real signs of \(\pi\).
Taking norms of the residues in (5) to \(\mathbb F_r\) gives
\[
           w(\pi)\left(\frac{P(\pi)}{\mathfrak p}\right)_J .
 \tag{6}
\]
Indeed the conjugates restricting to each chosen point multiply
to the corresponding conjugate of \(N_{J/L}\pi\).
The constant product from \(u/d_0\) is in \(J\) since the row is
stable, so its symbol is a fixed quadratic ray character of
\(\mathfrak p\). This and the other restrictions give a bounded
weight \(w\) depending on finite residues and signs of \(\pi\).
All fixed local characters on \(\mathfrak p=(\pi)/\mathfrak c\)
can be read this way, allowing fixed valuations at the modulus.
Off the required ray classes take weight zero.

It remains to show cancellation in (6). We prove the estimate for
any such invariant loopless relation with one asymmetric edge.
Use a fixed finite set \(S\) of rational primes containing 2,
the ramified primes and all fixed supports and moduli. Count ideals
prime to \(S\). Whenever \(\mathfrak c\mathfrak a\) is principal,
extend (6) to \(\mathfrak a\) by averaging over its generators
\(\pi\) modulo squares of units, using zero off that class.
The weights may be taken invariant under squares of units by
averaging over their finite image in the residue and sign data.
This leaves the required prime values unchanged by (5), since
\(P\) carries squares to squares. Use the symbol zero at common
factors. Write \(s(\mathfrak a)\) for this bounded sequence.

### Linear sums

On a dyadic norm interval \([X,2X]\) write \(B=X^{1/n}\).
We prove, uniformly over subintervals and integral ideals \(\mathfrak d\)
of norm \(\le B^\kappa\), for sufficiently small fixed \(\kappa>0\),
\[
   \sum_{\mathfrak d\mid\mathfrak a}s(\mathfrak a)
            \ll X B^{-\epsilon_0},\qquad \epsilon_0>2\kappa .
 \tag{7}
\]
Constants and positive exponents below may depend on the fixed data.
Generators can be counted once per unit-square orbit in a box of
side \(O(B)\) in a fixed integral basis beginning with 1. Along lines
parallel to 1 the domain consists of boundedly many intervals.
Here is one justification. Choose the representative of least Euclidean
length in the Minkowski embedding, breaking ties lexicographically.
The logarithmic unit lattice for squared units balances all absolute
values to within constant factors of \(B\). Hence for a minimal
representative each is \(O(B)\) and, by the norm, also \(\gg B\).
Inside these bounds only finitely many unit multipliers can compete.
The comparisons, sign restrictions and norm cut are polynomial
inequalities of bounded degree on each line.

Write \(\pi=a+\beta\) with the first coordinate removed from
\(\beta\). Discard \(\beta\)'s with coincident conjugates at cost
\(O(B^{n-2})\) such lines. Modulo \(\mathfrak a\) replace \(P(\pi)\)
by
\[
 c(\beta)=\prod_{i_0\to j}(\beta_j-\beta_{i_0}),\qquad
 D(\beta)=N_{J/\mathbb Q}c(\beta)=\prod_{i\to j}(\beta_j-\beta_i).
\]
The congruence follows from the polynomial expansion in \(\pi\)
with integral coefficients in \(J\). By quadratic reciprocity the
symbol becomes \((\pi/(c(\beta))_{S^c})_J\) up to a factor fixed
on each line and each of finitely many residue and sign classes.
In fact \((\pi)_{S^c}=\mathfrak a\) and the missing local Hilbert
symbols are fixed once the local square classes of \(\pi\) at \(S\)
are fixed. Common factors give zero on both sides.

Call a prime \(\ell\notin S\) bad for this line if, at a chosen
place of \(M\) over it, two distinct unordered pairs of conjugates
collide modulo the place. This is independent of the chosen place.
Increase \(S\) by fixed primes as necessary. For a good prime
dividing \(D(\beta)\) just one unordered pair collides. Frobenius
preserves the pair. If it exchanges the two indices, the common
residue still lies in \(\mathbb F_\ell\). Thus the local factor
away from the forbidden residue \(a=-\beta_i\bmod\ell\) is the
Legendre symbol of \(a+\beta_i\) to the power \(v_\ell(D(\beta))\).
This follows by taking residue norms, including degree two in
the exchanged case. At the forbidden residue it is zero.
An even exponent therefore gives only an exclusion.

Here are two exceptional-set estimates. Write \(m=n-1\).
In the estimates \(\tau>0\) is small and fixed later.

1. Outside \(O(B^{m-\tau/2})\) lines the product of the distinct
   bad primes is at most \(B^\tau\). Indeed the index form
   \(F=\prod_{i<j}(\beta_i-\beta_j)/\sqrt{\operatorname{disc}J}\)
   is an integral polynomial up to sign by the change-of-basis
   determinant. Its linear factors over \(M\) are pairwise
   nonproportional on the complement of 1. Choose a primitive
   integral direction nonzero on each and use it as last coordinate.
   Bad primes divide both \(F\) and its last derivative. The
   resultant in the other variables is nonzero and the leading
   coefficient is a nonzero constant. Thus there are
   \(O(\ell^{m-2})\) bad residues modulo \(\ell\). For
   \(B^\tau<\ell\le B\) sum this bound by boxes. For \(\ell>B\)
   each nonzero resultant value has \(O(1)\) such prime factors
   and each allows \(O(1)\) last coordinates. Zero resultant
   values cost \(O(B^{m-1})\) lines by the polynomial zero bound.
   If all bad primes are small but their product is too large,
   select a squarefree divisor in \((B^\tau,B^{2\tau}]\).
   Summing \(O(B^m C^{\omega(d)}/d^2)\) for these divisors proves
   the estimate for \(2\tau<1\).

2. Outside \(O(B^{m-\epsilon_1})\) lines there is a good prime
   of **odd** exponent in \(D(\beta)\) not dividing \(N\mathfrak d\).
   Otherwise, after the first exclusion, \(D(\beta)=d z^2\)
   for a signed squarefree integer \(|d|\ll B^{\tau+\kappa}\).
   For fixed \(d\) apply the square sieve using completely split
   primes in \(M\) in \([B^{1/4},2B^{1/4}]\), omitting divisors
   of \(d\). There are \(\gg B^{1/4}/\log B\) by Chebotarev.
   For a nonzero square \(dD(\beta)\) all but \(O(1)\) of the
   corresponding symbols equal one. Bound the count by summing
   the square of their sum over the full box and dividing by a
   constant times the squared number of primes. The diagonal
   costs \(O(B^{m-1/4}\log B)\). At a split prime the complete
   character average is \(O(\ell^{-1/2})\). To see this, restore
   the translation coordinate, making the \(n\) conjugates
   independent variables over \(\mathbb F_\ell\). Hold all but
   the endpoints of one asymmetric edge fixed. The remaining
   sum has kernel \((\frac{x-y}{\ell})\) between two bounded
   weights. Its operator norm is \(\sqrt\ell\) by quadratic
   character orthogonality. For two distinct primes the complete
   averages multiply. Partitioning the box modulo their product
   costs another \(O(B^{m-1/2})\) per normalised average.
   This proves the claimed saving for \(\tau+\kappa<1/8\).

On the remaining lines, restrict \(a\) to progressions modulo
a fixed integer times the product of bad primes and \(N\mathfrak d\),
using the least common multiple. This fixes the ideal divisibility
test \(\pi\in\mathfrak c\mathfrak d\) and the bad local factors,
which depend only on residues. Absorb the fixed support of
\(\mathfrak c\) into the fixed integer. By the Chinese remainder
the good odd-exponent factors away from this modulus form one
shifted nonprincipal real character with modulus
\(\le |D(\beta)|\ll B^{n(n-1)}\). Expand the good even-exponent
exclusions by inclusion-exclusion, at cost \(B^{o(1)}\) terms.
Each resulting progression still has step coprime to this character
modulus. Its affine argument becomes a shift after factoring out
the step. Apply (C) with \(k>n(n-1)+1\) and a constant multiple
of \(B\). The bound per line is
\(O(B^{1-\delta_k+\tau+\kappa+o(1)})\).
Choose \(\tau<\min(1/32,\delta_k/4)\), then \(\kappa\) sufficiently
small compared with \(\tau\). The exceptional lines have trivial
bound \(O(B)\) each, proving (7).

### Bilinear sums and prime isolation

For dyadic factors with norms \(M_1\le M_2\), \(M_1M_2\asymp X\)
and \(M_1\ge B^{\kappa/2}\), we claim unconditionally that
\[
 \sum_{\mathfrak a,\mathfrak b}
   a_{\mathfrak a} b_{\mathfrak b}\,s(\mathfrak a\mathfrak b)
              \ll X^{1-\epsilon_2}                                      \tag{8}
\]
for weights bounded by fixed powers of divisor functions and logarithms.
The extension field denoted by \(M\) remains fixed.

Partition by ordinary ideal classes. Choose generators \(\alpha,\beta\)
of the two ideals times fixed inverse representatives. Include the
supports of all these representatives in \(S\) from the start, excluding
only finitely many target primes. Choose generators of size
\(O(M_i^{1/n})\) in all coordinates as above. The generators for
the product in the sum defining \(s\) are
\(\xi\alpha\beta\) modulo unit squares for finitely many fixed
\(\xi\), all units away from \(S\). Partition by fixed local data of
the generators at \(S\), including signs. Multiplicativity separates
all factors except
\[
       (P(\beta)/\mathfrak a)_J\ (P(\alpha)/\mathfrak b)_J .
\]
By reciprocity the second factor can be replaced by
\((P^t(\beta)/\mathfrak a)_J\) up to fixed local signs, where \(P^t\)
uses the transposed relation. For each orbit of directed pairs,
work over the fixed field of the stabiliser of a representative
pair. The two projections give embeddings of \(J\). The norm of
the second copy of \(\beta\) to the first copy is the product for
that orbit. The norm identity for residue symbols upstairs,
quadratic reciprocity there and projection to the other copy give
the assertion, including simultaneous zeros at common divisors.
This argument needs no automorphism of \(J\) realising that orbit.

The cross term is therefore a multiplicative function
\(K_{\mathfrak a}(\beta)\), periodic modulo \(N\mathfrak a\)
in all coordinates, including its zeros. If a rational prime
divides \(N\mathfrak a\) exactly once, the corresponding character
on units is nontrivial. Indeed the unique distinguished index over
this prime is fixed by Frobenius. The factors in its row and column
are norms from the other Frobenius orbits, with an odd multiplicity
on at least one orbit by asymmetry and transitivity. The residue
algebra is a product of finite fields and the norms are surjective.
The period assertion can also be seen from these residue algebras
at arbitrary primes of the ideal, since only reduction modulo each
rational prime is used.

For detail on the bilinear saving, raise the inner sum over \(\beta\)
to a fixed power \(k_0>4n\), using Hölder in \(\mathfrak a\).
The products \(z=\beta_1\cdots\beta_{k_0}\) lie in a box of side
\(O(H)\) where \(H=M_2^{k_0/n}\), with coefficients \(O(X^{o(1)})\).
Indeed the factorizations of \((z)\) give this bound by the divisor
estimate and there is one chosen generator per ideal.
Cauchy–Schwarz in \(z\), enlarging the unweighted second moment
to the whole integral box, gives for the original sum \(S'\)
\[
 |S'|^{2k_0}\ll X^{o(1)} M_1^{2k_0-2} M_2^{k_0}
 \sum_{\mathfrak a,\mathfrak a'}
 \left|\sum_{z\ {\rm in\ box}}
   K_{\mathfrak a}(z)K_{\mathfrak a'}(z)\right| .
\]
If \(N(\mathfrak a\mathfrak a')\) has a prime dividing exactly
once, the complete average vanishes by the preceding observation.
Box completion costs \(O(H^n M_1^2/H)\) per pair. Otherwise
that norm is squarefull. There are \(O(M_1^{1+o(1)})\) such pairs
by writing squarefull integers as \(u^2v^3\) and bounding ideal
divisors. Their trivial bound \(O(H^n)\) proves (8).
A product interval cutoff costs only a logarithm. For instance
insert the truncated Perron integral for each half-integer
endpoint at real part \(1/\log X\) and height \(X^4\).
The norm products are integers at distance at least \(1/2\) from
the endpoint, so the truncation error per term is \(O(X^{-3})\)
on this dyadic range. The imaginary powers separate.

Finally on ideals let \(1\) be the constant function, \(\mu\)
the Möbius function and \(\Lambda=\mu*\log N\).
Split \(\mu,\Lambda\) at \(U=B^{\kappa/2}\), with subscripts
\(s,l\) for the two pieces. The convolution identity
\[
 \Lambda=\Lambda_s+\mu_s*\log N-\mu_s*1*\Lambda_s
                         +(\mu_l*1)*\Lambda_l
\]
follows from \(1*\Lambda=\log N\).
Use (7) and partial summation for the middle terms since the small
product has norm at most \(B^\kappa\), and (8) on dyadic blocks
of the last term. Dyadic endpoints can shorten these intervals or
halve the lower bound for \(M_1\), without changing the savings.
Prime powers and prime ideals of higher residue degree contribute
\(O(X^{1/2}\log^2 X)\). Removing the logarithm and summing dyadically
proves cancellation with a power saving for (6). Returning through
the constant fibre count and summing the finitely many Frobenius
strata proves the theorem. A proposed finite governing field can
itself be included in \(M\), contradicting balance on each of its
occurring classes.

For the bare half-density result the construction has a fixed
finite maximum degree \(n\), so only one fixed instance of (C)
is needed. Ruling out **all** proposed governing fields by this
argument uses (C) for arbitrarily large fixed exponents. The
square sieve and bilinear estimate do not remove the need for
short sums in (7).

## A fixed-divisor test for prime spins

The prime law needs much less than the power saving in (7).
For each **fixed** divisor it suffices to improve a bound
\(O(R/\log R)\) to little-oh. The implied rate may depend on the
divisor. For the [whole Selmer table](HECKE_SELMER_ORIGIN.md#what-remains-at-the-original-origin)
the same argument gives a quantitative cutoff.

Fix one field and one sequence \(s\) from
[the construction of (6)](#the-relation-on-embeddings), including the
class and residue restrictions. Denote the field by \(F\), its degree
by \(n\), and ideal norm by \(N\). Put \(a=s\xi\) for **any**
completely multiplicative ideal weight \(|\xi|\le1\). Write
\[
 S_{\mathfrak d}(R,t)=
 \sum_{\substack{R<N\mathfrak n\le t\\\mathfrak d\mid\mathfrak n}}
        a(\mathfrak n)\log N\mathfrak n,\qquad
 P(R,t)=\sum_{R<N\mathfrak p\le t}a(\mathfrak p)\log N\mathfrak p ,
\]
where \(\mathfrak p\) runs over prime ideals.

**Theorem (Prime isolation with a summable divisor tail).**
There are constants \(C,\eta,\epsilon>0\) depending only on the fixed
data such that for \(R\) sufficiently large, \(R<t\le2R\) and
\(1\le U,D\le R^\eta\),
\[
 \begin{split}
 \sum_{D\le N\mathfrak d<2D}|S_{\mathfrak d}(R,t)|
    &\ll R\,(\log(2D))^C/\sqrt D,\\
 P(R,t)&=\sum_{N\mathfrak d\le U}\mu(\mathfrak d) S_{\mathfrak d}(R,t)
     +O\left(R\,\frac{(\log(2U))^C}{\sqrt U}+R^{1-\epsilon}\right).
 \end{split}                                                     \tag{8a}
\]
The first bound uses a common endpoint \(t\). Both are uniform in
\(\xi\). The theorem uses neither (7) nor (C).

To compare, [Friedlander–Iwaniec–Mazur–Rubin, Proposition 5.2](https://arxiv.org/pdf/1110.6331#page=24)
takes power estimates on congruence sums and bilinear sums and gives
a power estimate on primes. Here the aim is to leave just the small
divisors in the main term. When the short factor has norm \(M\),
a loss of \(\log R\) instead of \(\log(2M)\) would prevent us from
taking \(U\) fixed. We pay for the prime weight by an upper-bound
sieve on the **long** generators after squaring.

### The short factor

Take \(V_0=R^{1/(200n)}\). For dyadic norms
\(N\mathfrak a\asymp M,\ N\mathfrak b\asymp B\), with
\(1\le M\le 4V_0^2\), \(MB\asymp R\), consider
\[
 \sum_{R<N(\mathfrak a\mathfrak b)\le t}
     u_{\mathfrak a} v_{\mathfrak b}\, a(\mathfrak a\mathfrak b).
\]
Here the dyadic ranges are contained in \([M,2M)\) and
\([B,2B)\) respectively and may be shortened.
Allow \(u_{\mathfrak a}\) bounded by a fixed power of the ideal
divisor function times a fixed power of \(\log(2M)\), and either
\(|v_{\mathfrak b}|\le1\) or \(|v_{\mathfrak b}|\le\Lambda(\mathfrak b)\).
We claim a bound
\[
                  \ll R\,(\log(2M))^C/\sqrt M .                 \tag{8b}
\]
In this estimate \(C\) can also depend on the fixed coefficient powers.

Use the class and local partitions and reciprocity of
[the bilinear calculation](#bilinear-sums-and-prime-isolation).
All factors except \(K_{\mathfrak a}(\beta)\) enter one or the other
coefficient, including the two factors of \(\xi\).
Here \((\beta)=\mathfrak c\mathfrak b\) with a fixed inverse class
representative supported over the fixed set of primes. The chosen
generators for different \(\mathfrak b\) are distinct lattice points
in an integral coordinate box of side \(O(B^{1/n})\).
Two properties are essential. The kernel is bounded by one and
periodic modulo \(N\mathfrak a\) in each coordinate. The product
\(K_{\mathfrak a}\overline{K_{\mathfrak a'}}\) has complete mean
zero modulo \(H=N(\mathfrak a\mathfrak a')\) unless \(H\) is
squarefull. In fact at a rational prime of exponent one the asymmetric
edge gives a nontrivial quadratic character in one residue-field
coordinate, and the other kernel is constant at that prime.

The number of squarefull pairs, counted with
\(|u_{\mathfrak a}u_{\mathfrak a'}|\), is
\(O(M(\log(2M))^C)\). For fixed norm product \(j\) the weight is
at most \((\log(2M))^C\tau_c(j)\) for some fixed \(c\), by ideal
factorisation above each rational prime. Write \(j=u^2v^3\)
and use \(\tau_c(u^2v^3)\le\tau_{c'}(u)\tau_{c'}(v)\)
with a larger fixed index. Indeed one can divide an ordered
decomposition of twice an exponent into two ordered decompositions
of that exponent, and likewise for three. Fixed powers of divisor
functions are also bounded by a higher divisor function, by common
refinement. Now use \(\sum_{u\le Y}\tau_{c'}(u)\ll Y(1+\log Y)^{c'-1}\)
and \(\sum_v\tau_{c'}(v)v^{-3/2}<\infty\).

### Keeping the logarithm on prime ideals

For the unweighted case use the entire box with weight one.
For the prime case discard powers of exponent at least two at a
cost \(O(M(\log(2M))^C\sqrt B(\log B)^2)\), within (8b).
We need a nonnegative weight \(w(\beta)\) on the box, at least
one on the selected prime generators, with
\[
 \sum_\beta w(\beta)\ll B\,\frac{(\log(2M))^C}{\log R},\qquad
 \left|\sum_\beta w(\beta) K_{\mathfrak a}(\beta)
                   \overline{K_{\mathfrak a'}(\beta)}\right|
       \ll B^{1-1/n} M^2 Z^6                                    \tag{8c}
\]
for nonsquarefull \(H\), where \(Z=R^{1/(25n)}\).
For weight one the corresponding bounds are \(O(B)\) and
\(O(B^{1-1/n} M^2)\), by tiling with complete periods.

Take the divisor-closed set \(\mathcal D\) of squarefree ideals of
norm at most \(Z\), supported outside the fixed primes and above
rational primes greater than the upper endpoint of the short range.
Write \(\phi(\mathfrak l)=|(\mathcal O_F/\mathfrak l)^\times|\)
with value one at the unit ideal. Put
\[
 G=\sum_{\mathfrak l\in\mathcal D}1/\phi(\mathfrak l),\qquad
 \sum_{\substack{\mathfrak d\in\mathcal D\\\mathfrak l\mid\mathfrak d}}
       \frac{\lambda_{\mathfrak d}}{N\mathfrak d}
        =\frac{\mu(\mathfrak l)}{\phi(\mathfrak l)G}
       \quad(\mathfrak l\in\mathcal D).
\]
Möbius inversion gives \(\lambda_1=1\) and
\(|\lambda_{\mathfrak d}|\le N\mathfrak d\). The Selberg square
\[
          w(\beta)=\left(\sum_{\mathfrak d\in\mathcal D,\ \beta\in\mathfrak d}
                                \lambda_{\mathfrak d}\right)^2
\]
equals one on the required generators since \(N\mathfrak b>Z\)
and we excluded the support of \(\mathfrak c\).

For completeness \(G\gg\log Z/(\log(2M))^C\).
The reciprocal norm sum up to \(Z\) is \(\gg\log Z\).
Already principal ideals give this by counting generators in dilates
of a fixed archimedean box away from the coordinate hyperplanes.
Choose geometrically separated scales so the norm ranges are disjoint.
The unit ratios in each box belong to a fixed finite set. Removing
all prime ideals above the excluded primes costs at most their Euler
product, \(O((\log(2M))^C)\) by the rational Mertens bound and the
fixed degree. Group the remaining ideals by their radical and sum
all powers of its primes. The weight of one radical \(\mathfrak l\)
is then at most \(1/\phi(\mathfrak l)\).

On expanding the square, membership in
\(\mathfrak j=[\mathfrak d,\mathfrak e]\) has density \(1/N\mathfrak j\)
and period \(N\mathfrak j\le Z^2\) in each integral coordinate.
The main coefficient for the first sum of (8c) is
\[
 \sum_{\mathfrak d,\mathfrak e}
    \frac{\lambda_{\mathfrak d}\lambda_{\mathfrak e}}
         {N[\mathfrak d,\mathfrak e]}
 =\sum_{\mathfrak l\in\mathcal D}\phi(\mathfrak l)
      \left(\sum_{\mathfrak l\mid\mathfrak d}
                \frac{\lambda_{\mathfrak d}}{N\mathfrak d}\right)^2
 =1/G
\]
by expanding the norm of the gcd. In the second sum the main
coefficient is zero term by term since \(N\mathfrak j\) is coprime
to \(H\). Tile the box with periods of side at most \(O(M^2 Z^2)\).
The boundary costs \(O(B^{1-1/n}M^2 Z^2)\) per pair of divisors.
There are \(O_F(Z)\) ideals up to norm \(Z\), by the same balanced
generator boxes in finitely many classes. Summing the absolute
weights costs at most \(O_F(Z^4)\). This proves (8c).

To impose the product interval without a loss in \(R\), order the
short ideals by norm, breaking ties arbitrarily. Each long generator
selects an interval in this list. Pad the list to a power of two and
write any interval as at most two binary blocks at each depth. Its
squared sum is bounded by \(O(\log(2M))\) times the sum of squared
sums over **all** blocks of this tree. At each depth every ordered
pair of short ideals occurs together at most once. Apply (8c)
after expanding these block squares. With the prime weight,
\[
 \sum_\beta w(\beta)
     \max_{\mathcal I}
     \left|\sum_{\mathfrak a\in\mathcal I}
                  u_{\mathfrak a} K_{\mathfrak a}(\beta)\right|^2
       \ll \frac{BM(\log(2M))^C}{\log R}.
\]
Indeed the squarefull pairs use the first bound of (8c). All other
pairs cost at most \(O(B^{1-1/n}M^4 Z^6(\log(2M))^C)\), absorbed
since \(M\le4R^{1/(100n)}\) and \(B\asymp R/M\). With weight one
the bound is \(BM(\log(2M))^C\). Cauchy–Schwarz over the long ideals
now gives (8b). In the prime case use
\(\sum_{N\mathfrak b\asymp B}\Lambda(\mathfrak b)\ll_F B\)
by the rational Chebyshev bound and pay at most \(\log(2R)\)
in the second moment. This is precisely the factor saved in (8c).

### Two uses of the short-factor estimate

**Proof of (8a).** In the first sum choose phases on the divisors
of norm in \([D,2D)\) to turn the sum of absolute values into
one sum. Call these coefficients \(u\), zero elsewhere. The weight
on \(\mathfrak n\) is
\[
           (u*1)\log N=(u\log N)*1+u*1*\Lambda .
\]
Here \(*\) denotes ideal convolution and plain products are pointwise.
Apply (8b) to the first term. In the second, for
\(N\mathfrak l\le V_0\) in the \(\Lambda\)-variable combine
\(\mathfrak d\mathfrak l\) as the short factor. Its coefficient
is bounded by the logarithm of its norm since \(1*\Lambda=\log N\).
Its norm lies between \(D\) and \(2DV_0\). For \(N\mathfrak l>V_0\),
use \(u*1\) as the short coefficient when its argument has norm at
most \(V_0\). It is divisor bounded and the long weight is now
\(\Lambda\). In both uses of (8b) sum the geometric tail
\[
 \sum_{j\ge0}\frac{(\log(2^{j+1}D))^C}{\sqrt{2^jD}}
                    \ll \frac{(\log(2D))^C}{\sqrt D}.
\]
When both variables exceed \(V_0\), (8) saves a fixed power after
dyadic partition and the product cutoff. Its proof works for a
lower endpoint \(R^{1/(200n)}\) since the exponent of the inner
moment can be any fixed integer greater than \(4n\). This last cost
is \(O(R^{1-\epsilon})\) for some fixed \(\epsilon>0\). Take
\(0<\eta<\min(1/(200n),\epsilon)\) to absorb it in the first
bound of (8a).

For the second assertion put \(\mu_U=\mu\,\mathbf1_{N\le U}\) and
\(\Lambda_V=\Lambda\,\mathbf1_{N\le V_0}\). On norms above \(R\)
there is an exact identity
\[
 \Lambda-(\mu_U*1)\log N
   = ((\mu-\mu_U)*1)*(\Lambda-\Lambda_V)
                       - (\mu_U*\Lambda_V)_{>U}*1 .            \tag{8d}
\]
Indeed distribute \(\log N\) over convolution as before and use
\(\mu*\Lambda=-\mu\log N\), obtained by differentiating
\(\mu*1=\mathbf1_{\mathfrak n=1}\) in this sense. The term
\(\Lambda_V\) alone vanishes here. Below or at \(U\) the two
truncated factors of \(\mu_U*\Lambda_V\) give the full convolution,
so these terms cancel.

In the first convolution on the right, the first factor vanishes
up to \(U\) and is divisor bounded. The second vanishes up to
\(V_0\). Apply (8b) up to \(V_0\) in the first variable, then (8).
In the last convolution the first variable lies in \((U,UV_0]\)
and its coefficient is at most its log norm in absolute value.
Apply (8b) again. The same geometric sum starting at \(U\)
gives the second bound of (8a) after removing higher prime powers.

### The remaining boundary for individual primes

For the unweighted sum on multiples of each fixed \(\mathfrak d\)
partial summation in (8a) gives, uniformly in \(t\),
\[
 \sum_{\substack{R<N\mathfrak n\le t\\\mathfrak d\mid\mathfrak n}}
                  s(\mathfrak n)\xi(\mathfrak n)
                     = O_{\mathfrak d}(R/\log R).                \tag{8e}
\]
Suppose for \(\xi=1\) this is little-oh for every **fixed squarefree**
\(\mathfrak d\) in the finitely many sequences for the desired
Frobenius strata. Then the two bits have equal relative natural
density on those strata. Indeed take \(U\) fixed first. By partial
summation each term on the right of (8a) before the error is \(o(R)\).
Take the limsup after division by \(R\), then let \(U\) tend to
infinity. This proves \(P(R,t)=o(R)\). Discard the higher residue
degrees, undo the constant fibre count of (6), and sum dyadically
before removing the log weight. Chebotarev gives the positive
denominator on each occurring stratum. To exclude every finite
governing field by this test one needs the improvement separately
after each fixed refinement. For the unrefined density one only
needs the original fields. Failure of balance forces a nonvanishing
normalised limsup in (8e) for a single fixed squarefree divisor in at
least one of those sequences.

It matters that \(\xi\) is specified. The order of (8e) is sharp
in the larger class of completely multiplicative signs, even for
\(\mathfrak d=1\) and a single fixed sign function. For a sequence
supporting a positive-density stratum of degree-one primes with
\(|s(\mathfrak p)|=1\), assign the signs on prime ideals in
\((2^j,2^{j+1}]\) successively in \(j\). The composite contribution
on that interval is already determined, because every proper factor
has norm at most \(2^j\). Choose each prime sign to make its term
agree in sign with that contribution. Such a sequence exists by
(5)–(6) and Chebotarev, fixing an occurring ray and ideal class.
The absolute sum is then at least a constant times \(2^j/j\) for
all large \(j\). The construction need not be a ray character.
In particular it gives no lower bound for the actual Selmer bias.

### Finite checks of the sieve identities

Run [check_spin_sieve.py](hecke-slice-profiles/replay/check_spin_sieve.py)
with Python 3.10 or later and assertions enabled. It checks (8d)
coefficient by coefficient on 15,263 triples of an ideal and two
cutoffs in a free monoid with prime norms \(2,3,3,5,49\).
In particular it distinguishes the two primes of norm three and
uses \(\log N\mathfrak p\) at every power of \(\mathfrak p\).
It also checks the Selberg weights and main coefficient exactly at
nine cutoffs. The analytic estimates use the proofs above.

## How many large character sums would a prime bias require?

A long character sum on one generator line is harmless. The shift in
[the linear sums](#linear-sums) records the value of **two** conjugates
at every prime of the primitive conductor. We use both congruences to
bound repetitions of a shift, and their difference to bound repetitions
of a conductor. This gives an unconditional range and a necessary
condition for failure of the prime law.

Use one field \(J\) and one sequence (6), with \(n=[J:\mathbb Q]\ge8\),
\(R=B^n\), \(\xi=1\), and a fixed squarefree ideal \(\mathfrak d\).
Remove the fixed rational primes in \(S\) and those under \(\mathfrak d\).
For a line \(\pi=a+\beta\) with distinct conjugates of \(\beta\), let
\(q=q_\beta\) be the product of the remaining good primes of odd exponent
in \(D(\beta)\). At each \(\ell\mid q\) let \(z_\beta\bmod\ell\) be the
common value of the colliding conjugates. Put
\[
 \chi_q(x)=\prod_{\ell\mid q}\left(\frac{x}{\ell}\right),\qquad
 \rho=\frac{n}{3n-4},\qquad
 \theta=\frac{n(1+\rho)}2=\frac{2(n+\rho)}3,\qquad
 H=\lfloor B^{1-\rho}\rfloor .
\]
Thus the character on the line is \(\chi_q(a+z_\beta)\), before
the remaining residue tests. All conductors are \(\le C_J B^k\),
where \(k\) can be taken to be the number of unordered pairs with
just one directed edge. Indeed a good odd collision uses such a
pair. The product of its conjugate differences over **all** such
pairs, oriented by their edges, is a nonzero rational integer
divisible by \(q\). In particular \(k\le n(n-1)/2\).

**Theorem (Conductor range without short sums).**
For any sufficiently small fixed \(\varepsilon>0\), the part of (8e)
on lines with \(q_\beta\le B^{\theta-\varepsilon}\) is
\(O(R^{1-\delta})\) for some \(\delta>0\), uniformly in \(t\).
One can sum absolute values across lines in the balanced generator box of (7).
Lines with coincident conjugates can be included at trivial cost.
The cutoff in terms of the ideal norm scale is
\(R^{2(n-1)/(3n-4)-\varepsilon/n}\). It exceeds \(B^4\) for small
\(\varepsilon\), even at \(n=8\). The same saving holds at larger conductors
with at most one prime factor above \(B^{1-\varepsilon}\) and
none above \(B^{2(1-\varepsilon)}\).

**Theorem (Necessary large values for a prime bias).**
If the relative half-density fails on the original stratum or on a
specified fixed positive-density Frobenius refinement, there is a
single sequence and fixed divisor as above and a constant \(c>0\)
with the following property. For every sufficiently small fixed
\(\varepsilon>0\) there are arbitrarily large \(B\) and one dyadic
range \(Q\le q<2Q\) in
\[
                 B^{\theta-\varepsilon}\le q\le C_J B^k
\]
(allow truncated end ranges) for which
\[
 \left|\sum_{h=1}^H\chi_q(z+h)\right|> c\,H/\log H                 \tag{8f}
\]
holds for at least \(B^{n+\rho-\varepsilon}\) distinct pairs
\((q,z\bmod q)\), involving at least \(B^{n/2-\varepsilon}\)
distinct odd squarefree \(q\). All these moduli occur on the actual
lines and each has a prime factor exceeding \(B^{2(1-\varepsilon)}\)
or two exceeding \(B^{1-\varepsilon}\). Each counted shift has the form
\((a+z_\beta)/(m u)\bmod q\) with \(|a|\ll B\),
\(m\le(\log B)^{O(1)}\), \(1\le u\le B^\rho\), and \(m u\) a unit
modulo \(q\).

Consequently, for the desired fixed fields, it would suffice to
bound **either** exceptional count by a power less than its indicated
limiting exponent, for every fixed \(c>0\) and a sufficiently small
cutoff loss. This test permits exceptional conductors and asks for
one interval length. It remains open. The count of shifts is an
absolute count in a very sparse family, so a small exceptional
*proportion* among all shifts would not by itself suffice.

### Passing to progressions without losing a logarithm

We prove both assertions. Write \(T\) for the upper cutoff on products
of bad primes. It will be a small power of \(B\) for the first
assertion and \((\log B)^{10}\) for the second. The first
[exceptional-set estimate](#linear-sums) with \(B^\tau=T\) costs
\(O(B^n T^{-1/2})\) in the sum. This holds also for the logarithmic
choice, by summing \(C^{\omega(d)}/d^2\) above \(T\) and using the
same resultant bound for primes bigger than \(B\). The second
exceptional-set estimate discards \(q=1\) at power cost, using any
small fixed power cutoff majorising \(T\).

For each remaining line write \(E_\beta\) for the squarefree product
of good primes of positive even exponent outside the fixed support.
In inclusion-exclusion keep \(e\mid E_\beta\) up to \(T\).
For a given \(e\) only one residue modulo \(e\) is excluded at all
its prime factors simultaneously. Its term therefore costs
\(O(B/e+1)\) before cancellation. For squarefree \(e\le B\),
\[
 \#\{\beta:e\mid E_\beta\}
   \ll B^{n-1} C^{\omega(e)}/e .
\]
Indeed the nonzero index form has bounded degree and at most
\(C\ell^{n-2}\) zeros modulo \(\ell\) outside fixed primes. Use
the Chinese remainder theorem and count full or partial boxes.
The terms \(e>B\) and all the \(+1\)'s cost \(B^{n-1+o(1)}\)
by the divisor bound on \(D(\beta)\). Thus truncation costs
\(O(B^n T^{-1/2}+B^{n-1+o(1)})\), and importantly
\[
             \sum_\beta\sum_{e\mid E_\beta,\ e\le T}1/e
                         \ll B^{n-1}.                          \tag{8g}
\]

Let \(L_\beta\ll_{\mathfrak d} T\) be the product of the bad
primes outside the fixed support times a fixed modulus for the
remaining local conditions. For each retained \(e\) the sum splits
into \(O(L_\beta)\) boundedly weighted progressions of step
\(m=eL_\beta\), prime to \(q\), over intervals inside \([-CB,CB]\).
This includes the bounded number of intervals from the archimedean
conditions. If all the progression sums on a line are at most
\(\Delta B/m\) in absolute value, the retained contribution is
\(\ll\Delta B\sum_{e\mid E_\beta,e\le T}1/e\). On any exceptional
line we may bound the original sum by \(O(B)\). Hence the total
over any set of lines is bounded in absolute value, even with
independent phases on the lines, by
\[
 \ll B^n(T^{-1/2}+\Delta)+B^{n-1+o(1)}
       +B\,\#\{\beta:\text{some progression exceeds }\Delta B/m\}.
                                                                  \tag{8h}
\]
The mean in (8g) lets us take \(\Delta\) a small constant times
\(1/\log B\) when testing a persistent bias.

### Repetitions of a conductor

Fix an odd squarefree \(q\) in the range and specify the colliding
pair at a chosen place over each \(\ell\mid q\). There are
\(B^{o(1)}\) specifications. In the integral basis, consider the
lattice of \(x\in\mathcal O_J\) satisfying the prescribed equalities
between the two conjugates at each of those places. Let the lattice
points in a box of radius \(CB\) span a space of dimension \(r\).
Intersect the lattice with that space and write \(V\) for its
covolume in the space. We have
\[
                V\gg q^{\max(0,2r/n-1)}.                       \tag{8i}
\]

Indeed form the \(n\)-by-\(r\) matrix of conjugates of a basis of
this intersection. Every maximal minor is \(O_J(V)\) by the fixed
linear map on exterior powers. The nonzero minors form a
Galois-stable collection up to signs, so the square of their product
is a nonzero rational integer. By transitivity each row occurs
in a proportion \(r/n\) of the nonzero minors. At least a proportion
\(2r/n-1\) of them contain **both** colliding rows,
so vanish at the chosen place. The primes are unramified. Comparing
divisibility of the squared product at every \(\ell\mid q\) with
its size proves (8i).

The number of lattice points in the box is \(O(B^r/V)\). To see
this, take \(r\) independent points in it and pack translates of
their fundamental parallelepiped in an enlarged box, one coset at
a time. The number of cosets is its volume divided by \(V\).
For \(q\ge B^{n/2}\), (8i) gives \(O(B^{n/2})\) points, including
the case \(r\le n/2\). Each line gives \(\gg B\) such points by
varying the first coordinate in a sufficiently large box. Thus
\[
       \#\{\beta:q_\beta=q\}\le B^{n/2-1+o(1)}
                       \qquad(q\ge B^{n/2}).                   \tag{8j}
\]

### Repetitions of a shift

Take \(Q\le q<2Q\), with \(Q\ge B^{1/2}\). Fix \(m\) and select one
offending progression of that step on each offending line. Choose
an amplification bound \(U\ge1\) with \(mUH=o(\Delta B)\).
Use \(u=1\) for bounded \(U\), or \(1\le u\le U\) coprime to \(q\)
when \(U\) grows. There are at least \(U B^{-o(1)}\) such integers
uniformly, by inclusion-exclusion with error \(O(2^{\omega(q)})\)
and the choice 1 if that error dominates.

Translating the summation variable by \(muh\) changes the sum
by at most \(2uh\) endpoint terms. Average over \(1\le h\le H\)
and factor out \(\chi_q(mu)\). For each \(u\) at least
\(\gg\Delta B/m\) of the integers \(a\) on the progression give
\[
 z=(a+z_\beta)/(mu)\pmod q,\qquad
           \left|\sum_{h=1}^H\chi_q(z+h)\right|> c_0\Delta H       \tag{8k}
\]
for a fixed small \(c_0>0\). This follows by the triangle inequality
since the progression has at most \(C'B/m\) terms.

For a fixed \(q,z,m\) and a specification of pairs, two contributing
fractions \(x=(a+\beta)/u\), \(x'=(a'+\beta')/u'\) have
\[
       q^2\mid N_{J/\mathbb Q}\big(u'(a+\beta)-u(a'+\beta')\big).
\]
In fact both conjugates defining the pair reduce to \(mz\) for each
fraction, giving two vanishing factors in the norm at a single
unramified place. Thus distinct fractions are separated by
\(\gg Q^{2/n}/U^2\) in the largest archimedean coordinate.
On \(u\asymp U'\le U\) use \(U'\) in place of \(U\). Packing in a
box of radius \(O(B/U')\) gives \(O((1+BU'/Q^{2/n})^n)\) fractions.

Require additionally that \(u\) be coprime to one chosen nonzero
integral coordinate of \(\beta\) after the first. The same count of
\(u\)'s holds with \(q\) multiplied by this coordinate in the coprimality
test, since the product remains polynomially bounded. Now \(u\) is
the reduced denominator of the fraction in the integral basis, so
each fraction accounts for at most one triple \((\beta,a,u)\).
In particular, when \(Q\ge B^{n/2}\) and \(U\le Q^{2/n}/B\), the
multiplicity of (8k) at a fixed pair \((q,z)\) is \(B^{o(1)}\)
after summing the dyadic denominator ranges and specifications.
When \(Q<B^{n/2}\) use just \(u=1\), giving multiplicity at most
\(B^{o(1)} B^n/Q^2\).

### The unconditional range

For fixed \(l\ge2\) the complete moment bound of
[Hasanalizade, Lin, Luna Martínez, Martin and Treviño, Theorem 1.3](https://campus.lakeforest.edu/trevino/Explicit_Burgess_for_composite_moduli.pdf#page=3)
gives
\[
 \sum_{z\bmod q}\left|\sum_{h=1}^H\chi_q(z+h)\right|^{2l}
 \ll_l B^{o(1)}(qH^l+\sqrt q\,H^{2l}).
\]
Here \(q>1\) is odd squarefree, so the character is primitive and
the modulus cubefree. Their factor involving divisor functions is
\(B^{o(1)}\) for fixed \(l\). Take \(l\) large enough that
\(H^l\ge\sqrt q\) throughout. The number of pairs satisfying (8k)
in the dyadic range is at most
\(B^{o(1)}\Delta^{-2l} Q^{3/2}\).

Take \(T=B^\nu\), \(\Delta=B^{-\nu}\), with \(\nu>0\) sufficiently
small in terms of \(n,l,\varepsilon\). For \(1<q<B^{1/2}\) the
sum on a progression is at most \(q\) by periodicity, below the
threshold. For the other ranges use
\[
 U=\max(1,Q^{2/n}/B).
\]
Since \(Q\le B^{\theta-\varepsilon}\) and \(m\ll B^{2\nu}\),
the endpoint requirement holds if \(3\nu<2\varepsilon/n\)
and \(3\nu<\rho\). Divide the number of large pairs times their
multiplicity by the contribution \(\gg U B^{-o(1)}\Delta B/m\)
per offending line. Summing over the possible \(m\), the fraction
of offending lines relative to \(B^{n-1}\) is at most
\[
 B^{(2l+5)\nu+o(1)}
 \begin{cases}
 Q^{-1/2}, & B^{1/2}\le Q\le B^{n/2},\\
 Q^{3/2-2/n}/B^{n-1}, & B^{n/2}<Q\le B^{\theta-\varepsilon}.
 \end{cases}
\]
Split the dyadic ranges at the boundaries. The identity
\(\theta(3/2-2/n)=n-1\) gives a power saving in both cases on
decreasing \(\nu\). Summing the ranges and using (8h) proves the
first conductor range.

We can also discard a class of conductors of **arbitrary** size up
to \(C_J B^k\). Write \(P_1(q)\ge P_2(q)\) for the largest two
prime factors, padding with 1. Consider the remaining \(q\) with
\[
       P_2(q)\le B^{1-\varepsilon},\qquad
       P_1(q)\le B^{2(1-\varepsilon)} .
\]
We use [Cochrane, Granville and Zheng, Corollary 2](https://arxiv.org/pdf/2601.10927#page=3)
with their definition of \(\mathcal N(y)\) in §1.1. Here are the
uniformity details. For each of finitely many fixed exponents
\(\delta'>0\) the corollary has a fixed exceptional integer
\(M(\delta')\). Remove those prime divisors from \(q\) and call the
remainder \(q'\). More precisely choose a finite mesh of exponents
such that for every
\(v=\log q/\log B\in[\theta-\varepsilon,k+1]\) some mesh point has
\[
          1-3\varepsilon/4 < v\delta' < 1-\varepsilon/2 .
\]
This is possible by compactness. Use that point's exceptional
integer. Since \(q\) is squarefree, \(q/q'=O(1)\). For large \(B\)
we have
\[
       B^{1-\varepsilon}\le y=(q')^{\delta'}
                                \le B^{1-\varepsilon/2}.
\]
Thus \(q'\in\mathcal N(y)\), with at most one prime above \(y\),
of size at most \(y^2\). Split the progression variable modulo
\(q/q'\). Each resulting sum is, up to a constant of modulus at
most one, a shifted interval sum of the primitive character modulo
\(q'\), since the new step is coprime to \(q'\). Lengths below
\(B^{1-\varepsilon/4}\) save a power trivially. All other lengths
are at most \(CB<q'\) and at least \(y^{1+\varepsilon/8}\), so
Corollary 2 saves a fixed power. On decreasing \(\nu\) once more,
every sum is below \(\Delta B/m\). This proves the additional
range with the same truncation argument.

### What a persistent bias forces

By [the fixed-divisor test](#the-remaining-boundary-for-individual-primes),
failure of half-density gives a fixed divisor and a sequence of
scales on which (8e) has magnitude at least \(c_1B^n/\log B\)
for some \(c_1>0\). By the first assertion the same holds, with half
the constant, on the remaining conductors above \(B^{\theta-\varepsilon}\)
outside the smooth range. In (8h) choose
\(T=(\log B)^{10}\) and \(\Delta=c_2/\log B\) with \(c_2>0\)
sufficiently small independently of \(\varepsilon\). There must be
\(\gg B^{n-1}/\log B\) offending lines. One dyadic conductor range
and one step \(m\) retain \(B^{n-1-o(1)}\) such lines. By (8j) they
use at least \(B^{n/2-o(1)}\) different conductors.

Now take \(U=B^{\rho-2\varepsilon/n}\). We have \(mUH=o(\Delta B)\)
and \(U\le Q^{2/n}/B\). The shift count gives at least
\(B^{n+\rho-2\varepsilon/n-o(1)}\) different pairs satisfying (8k),
and every selected conductor contributes. As \(\log H\sim
(1-\rho)\log B\), this proves (8f) with a fixed positive \(c\).
The gain in this argument comes from the two congruences, which
permit amplification up to \(Q^{2/n}/B\). It does not bound the
number of large shifts above the cutoff. Neither infinitude of both
individual outcomes nor exclusion of a finite governing field is
deduced unconditionally here.

## Averaging generator directions

In [Hao, Proposition 5 and §§6.1–6.3](https://hexagonmath.org/pdf/2612.07041v1#page=12)
the linear estimate uses a scalar shift. The nearly tangent directions
enter the **bilinear** estimate. For fixed short factors the ideal
modulus stays fixed, and Lemma 7 counts coincidences from all sectors
together. Here (8) already handles bilinear sums. In the linear problem
we can pool directions, but the modulus moves. The invariant of a line
with direction \(u\) through \(x\) is the family of determinants
\[
             W_{ij}(x,u)=x_j u_i-x_i u_j .
\]
They lead to a common counting argument even for unrelated directions.

### Which directions preserve the differences?

In (6) the degree is that of \(J\), even without an extra Frobenius
test. The row at the distinguished point of the octic set does **not**
descend to an invariant relation on those eight points. Indeed a
stabiliser element with \(x(g)=0,\gamma(g)=0,y(g)\ne0\) changes that
row, by (1) and the joint evaluation and central flip. More precisely,
an embedding of \(J\) labelled by \(h\) projects to
\((X,Y,C)=(x(h),y(h),\gamma(h))\). These labels are well defined on
cosets of the normalised cyclic subgroup. Each of the 32 triples
occurs \(n/32\) times by (1), joint surjectivity over the residual
field and the central flip. From a triple to a primed triple the
edge indicator is
\[
             C+C'+e(Y,X+X').
\]
Thus the row size is \(n/2\), and the underlying asymmetric pairs
are exactly those with \(e(Y+Y',X+X')=1\). There are six possible
differences of the two vector labels and both choices of the last
bit. In particular \(k=3n^2/16\) in the conductor bound.

The resulting undirected graph is connected. For each nonzero \(v\),
adding the two allowed differences \((v,w)\) with \(e(v,w)=1\)
gives \((0,v)\), and interchanging coordinates gives \((v,0)\).
Adjacent fibres are joined completely. Hence a translation preserving
every asymmetric difference has all conjugates equal and is rational.
Even preserving the polynomial product of those differences for all
translations along a line through a point with distinct conjugates
forces this, since a product of nonzero linear polynomials has degree
the number of nonconstant factors. Also
\(dN_x(u)=N(x)\operatorname{Tr}(u/x)\), so a nonzero such direction
is tangent only on \(\operatorname{Tr}(1/x)=0\), a proper hypersurface.
For example, the trace at \(x=1\) is \(n\).
This obstructs a common **difference polynomial**. It does not assert
that two numerical conductors cannot coincide.

### A bound with a moving modulus

Use the generator summand \(f(x)\) of (8e) with \(\xi=1\), including
all its cutoffs and local weights, extended by zero to \(\mathcal O_J\).
The fixed divisor, class and endpoint are understood. Fix \(0<a<1\)
and put
\[
 H=\lfloor B^{1-a}\rfloor,\quad L=H\lceil(\log B)^{40}\rceil,\quad
 U=B/L,\quad A=(BU)^n=R^{1+a+o(1)} .
\]
For each principal prime ideal of rational prime norm in
\([U^n,2U^n]\) take one balanced generator \(u\), so
\(|u_i|\asymp U\) at every embedding. Denote the set by \(\mathcal U\).
It has size \(\gg U^n/\log B\) by Chebotarev, already using rational
primes splitting completely in a normal closure of the Hilbert class
field of \(J\). The norm prime \(p_u\) is outside the fixed support for
large \(B\). For any coefficients of modulus at most one,
\[
 \sum_y f(y)\frac1{|\mathcal U|}\sum_u b(y,u)
 =\frac1{L|\mathcal U|}\sum_{x,u}\sum_{h=1}^L
                       b(x+hu,u)f(x+hu).                         \tag{8l}
\]
Here and below sum over \(\mathcal U\) and a sufficiently large
integral box \(|x|\ll B\) containing all inverse translates. This
identity keeps the signs across directions. The original norm
interval is imposed inside \(f\), including when it is very short.

Write \(D_u(x)=\prod_{i\to j}W_{ij}(x,u)\). Ignore the fixed primes,
including those under the divisor. Call a record \((x,u)\) regular if
all determinants are nonzero and none vanishes modulo a chosen place
over \(p_u\). Away from this prime use the previous good and bad
definitions for collisions of \(x_i/u_i\), and let \(q\) be the product
of good primes of odd valuation in \(D_u(x)\). Write \(z\bmod q\)
for the common ratios at these collisions. All these conditions
except the value of \(z\) are invariant under \(x\mapsto x+hu\).
A good collision of odd valuation has a unique orientation and hence
both indices fixed by Frobenius. The oriented product over asymmetric
pairs is an integer as before,
so \(q\ll(BU)^k\).

**Theorem (Averaging directions in the fixed-divisor sum).**
Fix sufficiently small \(\epsilon>0\). Call a regular record eligible if
\[
 q\le A^{2/3}B^{-\epsilon}
 \quad\text{or}\quad
 P_2(q)\le H^{1-\epsilon},\quad P_1(q)\le H^{2(1-\epsilon)}          \tag{8m}
\]
where the two prime-factor conditions go together. Take **any** bounded
weights \(|b|\le1\) supported on eligible records and constant along
each direction line. Then (8l) is \(O(R B^{-\delta})\) for some
\(\delta>0\), uniformly in \(t\). Even the sum on the right with
absolute values around each inner sum has this bound after normalisation.

Failure of half-density on a specified stratum forces, for one sequence
and fixed divisor as in (8f), on arbitrarily large scales in one dyadic
range **outside** (8m), at least
\[
 B^{n(1+a)-\epsilon}\quad\text{distinct pairs }(q,z')
 \quad\text{with}\quad
 \left|\sum_{h=1}^H\chi_q(z'+h)\right|>c H/\log H.               \tag{8n}
\]
Here \(c>0\) can depend on \(a\) and the bias, and \(z'=(z+b_0)/m\)
modulo \(q\), with \(1\le b_0\le L,\ m\ll(\log B)^{20}\) prime
to \(q\). At \(a=1/2\) the range begins at \(R^{1-o(1)}B^{-\epsilon}\)
and at least \(B^{n/2+n/(n+2)-\epsilon}\) distinct conductors are
necessary. The enlarged cutoff concerns determinants with **two**
inputs. It does not enlarge the cutoff for the original \(q_\beta\).

### Reduction along the moving lines

**Proof.** Fix \(u\). For \(y=x+hu\) the identity
\(u_i y_j-y_i u_j=W_{ij}\) gives
\[
             u^{n/2}P(y)\equiv\prod_{i_0\to j}W_{i_0j}
                           \pmod{(y)} .
\]
The right hand side is integral in \(J\) by row invariance. Regularity
implies \((u,y)=1\), since a common prime would kill a whole row of
determinants. The exponent \(n/2\) is even. Reciprocity therefore
works just as in (7). At a good prime the common ratio is in the
prime field. The unit factors from \(u\) are independent of \(h\),
and the variable part is a quadratic symbol of \(h+z\) or just an
exclusion. The bad factors depend on \(h\) modulo the bad primes.
At the fixed support all required local square classes of contributing
\(y\)'s are fixed by a bounded modulus and signs, since their valuations
are fixed there. The archimedean tests give boundedly many intervals
in \(h\) by the same polynomial comparisons as in (7).

Here are uniform details for the exceptional sets. Repeated ratios
over the field cost \(O(B^{n-1})\) choices of \(x\). Modulo \(p_u\)
exactly one \(u_i\) vanishes, by its prime norm and unramifiedness.
Every determinant is still a nonzero linear form in the independent
conjugate coordinates over the residue field extension. A nonzero
coefficient in the integral basis gives \(O(B^n/p_u+B^{n-1})\)
exceptions by fixing all other coordinates.

For \(T=B^\nu\) with \(\nu\) small, or \(T=(\log B)^{10}\), the
bad-prime product exceeds \(T\) on \(O(B^n T^{-1/2}+B^{n-1})\)
remaining records per direction. Indeed at primes other than \(p_u\)
outside the fixed set, division by the \(u_i\) is an invertible linear
change over the splitting residue field. Two distinct pair equations
have rank two, giving at most \(O(\ell^{n-2})\) residues. The small
prime and divisor argument of (7) applies up to \(B\). For larger
primes use the index polynomial
\(\prod_{i<j}W_{ij}/\sqrt{\operatorname{disc}J}\), integral up to
sign by taking the determinant of the columns
\(x^j u^{n-1-j}\), \(0\le j<n\), in the integral basis.
Choose from a **fixed finite** list of primitive last directions so
that its leading coefficient is a unit at the prime in question.
Indeed the polynomial is nonzero modulo the prime and has fixed
degree, so a grid of side one more than its degree suffices by
interpolation, followed by division by the coordinate gcd. Complete
each direction once to a unimodular basis. For every usable direction
the resultant with the last derivative is nonzero over \(\mathbb Q\)
by distinctness of the linear factors. Its nonzero specialised values
are polynomially bounded in \(B\), hence have boundedly many prime
divisors above \(B\). The zero values and last coordinates cost
\(O(B^{n-1})\) in all, as in (7).

On the retained records \(q=1\) costs a power saving by the square
sieve of (7) in the full \(x\)-box. The squarefree part is \(O(T)\)
in absolute value and at split sieve primes other than \(p_u\) the
change \(x_i\mapsto x_i/u_i\) gives the same complete mean bound.
We may majorise logarithmic \(T\) by a small fixed power here.

For the product of good even exclusions use (8g) with \(x\) in place
of \(\beta\) and \(B^n\) in place of \(B^{n-1}\). The same count
modulo \(e\le B\) works because \(e\) avoids \(p_u\). Truncating at
\(e\le T\) costs, per direction,
\[
                  O(B^n L T^{-1/2}+B^{n+o(1)}).
\]
Indeed each cost is \(O(L/e+1)\), and for \(e>B\) use the divisor
bound. This bound also proves that the total retained weight
\(\sum_x\sum_{e\le T}1/e\), restricted to these divisors, is
\(O(B^n)\). The steps \(m\ll T^2\) are the products of \(e\), the
bad-prime product and a fixed modulus, coprime to \(q\). As in (8h),
apart from the preceding costs and \(O(\Delta B^n L)\) per direction,
it suffices to count records having some progression sum greater
than \(\Delta L/m\) in modulus. Use the original trivial bound \(O(L)\)
on each such record.

### Coincidences across directions

For fixed \(q,z\), specify the colliding pair at each prime, at
\(B^{o(1)}\) cost. Two records with this data satisfy
\[
                  q^2\mid N(xu'-x'u).
\]
Both conjugates at each specified pair vanish there. Fractions \(x/u\)
are distinct, since their reduced denominator ideals are precisely
\((u)\) and we chose one generator per ideal. In the archimedean
box of radius \(O(B/U)\) their spacing is \(\gg q^{2/n}/U^2\).
Consequently the multiplicity across **all** directions is
\[
                   \ll B^{o(1)}(1+A/q^2).                       \tag{8o}
\]
In particular, for \(q\) above a sufficiently large multiple of
\(\sqrt A\), a coincidence with fixed pair data is an equality
of fractions. This is the analogue of Hao's norm comparison.

First take \(T=B^\nu,\ \Delta=B^{-\nu}\). Write \(L_0=\lfloor
B^{(1-a)/2}\rfloor\) and choose \(\nu\) small enough that
\(T^2 L_0=o(\Delta L)\). Translating an offending progression
by \(m h\) for \(1\le h\le L_0\) loses at most \(2L_0\) terms
per translate. After factoring out \(\chi_q(m)\), at least
\(\gg\Delta L/m\) starting positions \(b_0\) give the bound in
(8n) with length \(L_0\) and threshold \(c_0\Delta L_0\).
For a given \(m,b_0\) the resulting shift determines \(z\).
The [complete moment](#the-unconditional-range), with fixed order
\(2l\) large enough for \(L_0^l\ge\sqrt q\), thus bounds the
fraction of offending records for \(q\asymp Q\) by
\[
 B^{(2l+5)\nu+o(1)}
                \left(Q^{3/2}/A+Q^{-1/2}\right).               \tag{8p}
\]
Indeed sum over at most \(L\) positions and \(O(T^2)\) steps,
apply (8o) and divide by \(\gg\Delta L/T^2\) and by
\(B^n|\mathcal U|\gg A/\log B\).
For \(1<q<B^{(1-a)/2}\) use periodicity directly. Above that
point up to the first cutoff in (8m), take \(\nu\) sufficiently
small in terms of \(l,a,\epsilon\). This gives a power saving.
For the remaining eligible moduli apply the smooth-modulus
argument following (8k) with scale \(H\) and loss \(\epsilon\).
Here \(\log q/\log H\) lies in a fixed compact subinterval of
\((1,\infty)\), so the same finite mesh works. The bounded removed
factor costs only a constant. Lengths below \(H^{1-\epsilon/4}\)
are trivial, and above it the saving absorbs \(T^2/\Delta\)
after decreasing \(\nu\). This proves the estimate for (8l).

For a persistent bias take \(T=(\log B)^{10}\), \(\Delta=c_1/\log B\).
By (8e) and (8l) with \(b=1\), after removing (8m) and the irregular
records, at least \(\gg B^n|\mathcal U|/\log B\) records offend for
small fixed \(c_1>0\). Now \(T^2H=o(\Delta L)\). The same translation
gives \(\gg\Delta L/m\) positions with the actual length \(H\) and
the threshold in (8n). In one dyadic range the number of records
is \(A B^{-o(1)}\). Since \(q>\sqrt A\), divide by \(L\) possible
positions, the polylogarithmic number of steps and (8o) to get
(8n). The polylogarithmic loss in choosing \(U\) is immaterial here.

### A stronger count of distinct conductors

There is a useful improvement to (8i) for both the original and the
moving lines. Fix \(u\) (use \(u=1\) on the original lines), \(q\)
and a pair specification. Use the lattice given by \(W_{ij}(x,u)=0\)
modulo the specified places. Its box span contains \(u\) and, for
a contributing record, an \(x\) with all ratios distinct. Thus **any
two rows are independent** in the matrix of conjugates in (8i).
Among bases of rows containing \(i\) but missing \(j\), one can
insert \(j\) in place of some row other than \(i\). Otherwise \(j\)
would be proportional to \(i\). A resulting basis has at most \(n-r\)
preimages. Since the fraction containing \(i\) is \(r/n\), the
fraction containing both is at least \(r/[n(n-r+1)]\).
Modulo the specified place those two rows are proportional, as
both \(u_i,u_j\) are units. The same product of minors proves
\[
           V\gg q^{\max(2r/n-1,\ r/[n(n-r+1)])}.              \tag{8q}
\]
For \(q\ge B^{v}\), \(v>n/2\), the number of \(x\)'s for fixed \(u,q\)
is consequently at most
\[
 B^{n/2-\min(1,\ v/(n+2),\ 2v/n-1)+o(1)} .
\]
Indeed use the dimension alone below \(n/2\), the new exponent at
equality, and the old one above. At \(a=1/2\), take
\(v=n-\epsilon-o(1)\) from (8m) and sum over \(u\). This gives the
asserted conductor count in (8n). On the original lines take
\(v=\theta-\epsilon\) and divide by the \(\gg B\) points per line
as in (8j). Thus in (8f) one may strengthen the number of distinct
conductors to **\(B^{n/2+\rho-\epsilon}\)**, since
\(2\theta/n-1=\rho<\theta/(n+2)\). \(\square\)

### Tangent restrictions and mixed sums

The restriction to weights constant on lines can be relaxed.
On each line allow a bounded number of intervals with separate
constant weights of modulus at most one, still supported on (8m).
This only subdivides the archimedean intervals above. On the first
range \(q\le A^{2/3}B^{-\epsilon}\) one can also multiply each
interval weight by
\[
           \exp(2\pi i F(h)),\qquad \deg F\le n ,
\]
uniformly in real coefficients, even separately for each inner
sum in (8l). This includes any real frequency times \(N(x+hu)\).
For a phase depending on the record the estimate concerns the right
side of (8l). The identity with the left side still requires a
weight defined at \((y,u)\).

Indeed remove \(q\le B^\zeta\) for a sufficiently small fixed
\(\zeta>0\), say \(1/32\), by the same square sieve as for \(q=1\).
The squarefree part of \(D_u\) now has size \(O(T B^\zeta)\),
so summing the fixed squareclass estimates still saves a power.
For the rest replace \(L_0\) in the proof of (8p) by
\(\lfloor B^\sigma\rfloor\) with \(0<\sigma<(1-a)/2\).
After translation by \(mh\) the phase becomes a real polynomial
in \(h\) of degree at most \(n\), depending on the starting position.
Drop the constant term inside absolute values. Round its \(i\)-th
coefficient modulo one to a grid of spacing at most
\(c_n\Delta/L_0^i\), small enough to preserve half the threshold
by the triangle inequality. This costs
\(O_n(\Delta^{-n}L_0^{n(n+1)/2})\) grid points.

For each grid point the complete moment bound used in (8p) still
holds. In the proof of [Hasanalizade et al., Theorem 1.3, p. 6](https://campus.lakeforest.edu/trevino/Explicit_Burgess_for_composite_moduli.pdf#page=3)
the sum over \(z\) for each tuple is bounded in absolute value
before the estimates for good and bad tuples are combined. The added
weights have modulus one and do not depend on \(z\). Thus the new
bound in (8p) has just the extra grid factor. Choose \(\sigma\)
so that \(\sigma n(n+1)/2<\min(\zeta/4,\epsilon/2)\), then fix
\(l\) with \(L_0^l\ge\sqrt q\) throughout, then take \(\nu\)
sufficiently small. Both terms save a power. The use of the square
sieve for small \(q\) matters because periodicity alone need not
save against a real phase. We make no mixed assertion in the
additional smooth range.

For the geometry, keep \(H,L\) and replace \(U\) throughout the
estimate by \(\lambda B/L\), with \(B^{-\gamma}\le\lambda\le1\)
and a sufficiently small fixed \(\gamma>0\). Use this new \(U\)
also in \(A\) and (8m). The power saving is uniform here. In fact
one can first allow \(\gamma\le a/2\), using \(U\ge B^{a/2-o(1)}\)
at the norm prime and \(A\ge B^n\) for large \(B\). All degree,
mesh, grid and exponent choices above are then uniform. Take
\(y=x+hu\) in the original norm band and impose
\[
              |dN_y(u)|\le \lambda B^{n-1} U.
\]
Use the signed field norm here, and split by sign if necessary.
This is a polynomial inequality in \(h\) of bounded degree,
so the interval argument applies. The inverse translates satisfy
\[
           |x-y|\ll\lambda B,\qquad
           |N(x)-N(y)|\ll \lambda^2 R .
\]
The linear term is bounded by \(L\lambda B^{n-1}U\) and all
higher terms together by \(O(B^{n-2}(LU)^2)\).
Thus for an original band of length \(\lambda^2 R\) all directions
fit in one enlarged band of that order. The normalised absolute
bound \(O(R B^{-\delta})\) even saves a power against
\(\lambda^3 R\) after taking \(3\gamma<\delta\).
This last scale allows for the band and a further factor \(\lambda\)
in the directional average. There is no lower bound here for the
number of eligible tangent directions at each point.

### A sufficient condition using only the incidence counts

One need not control a single large shifted sum if the eligible
directions cover the box sufficiently evenly. For example take
\(a=1/2\), fix the loss in (8m) and let \(d(y)\) be the proportion
of directions eligible at \(y\). If for some \(d_*=B^{-o(1)}>0\)
\[
       \sum_{|y|\ll B}|d(y)-d_*|=o(d_* B^n/\log B)               \tag{8r}
\]
on the generator box of each required sequence and fixed divisor,
then half-density follows without (C). Indeed take the eligibility
indicator in (8l), subtract \(d_*\sum f\), use (8r), and divide by
\(d_*\) in (8e). One may also take bounded nonnegative weights
constant along each line, or sum the discrepancy only on the support
of \(f\). One may include the preceding tangent restriction, with
\(d(y)\) then counting only eligible tangent directions. The tests
in (8m) use only conductor sizes and prime factors. The discrepancy in (8r) is **unproved**. In particular
a positive global proportion of eligible records would not suffice
for this argument. Beyond (8m), (8p) loses at \(Q^{3/2}\) compared
with \(A\). Neither the extra directions nor tangency remove that loss.

## An independent coefficient test

Return to **all** admissible primes, before imposing the first bit.
Let \(n_r=17447r,\ D_r=-n_r\), and use a star for \(r_*=19417\).
Write \(\Omega_r\) for the integral of the absolute minimal Néron
differential over \(A_r(\mathbb R)\).

Use the definite quaternion algebra ramified at \(431,\infty\),
a maximal order and its right ideal classes. Denote the left orders
by \(O_i\), and put \(w_i=|O_i^\times|/2\). Write \(f_i\) for the
primitive integral **function** on the ideal classes on the Hecke
line of \(E\). In divisor notation its coordinates are \(f_i/w_i\).
Take the sign giving positive value at the class with \(w_i=3\).
For \(n>0\) put
\[
 R_i(n)=\#\{v\in(2O_i+\mathbb Z)\cap B^0:\operatorname{nrd}(v)=n\},
 \qquad C(n)=\sum_i\frac{f_i}{2w_i}R_i(n),\qquad C_r=C(n_r),
 \tag{9}
\]
where \(B^0\) is the trace-zero subspace. This is one fixed
combination of ternary theta coefficients, equivalently a fixed
automorphic period sampled at varying quadratic discriminants.

**Theorem (Central ratios and the finite prime calculation).**
For any admissible \(r\),
\[
 \frac{L(A_r,1)/\Omega_r}{L(A_*,1)/\Omega_*}
        =\left(\frac{C_r}{120}\right)^2 .                       \tag{10}
\]
When \(C_r\ne0\) the rank is zero and the whole Tate–Shafarevich
group is finite. For admissible primes up to 500000 the exact counts are

| \(v_2(C_r)\) | 2 | 3 | 4 | 5 | 6 | 7 | infinite |
|---|---:|---:|---:|---:|---:|---:|---:|
| Count | 100 | 62 | 26 | 14 | 11 | 3 | 7 |

The first bit is one exactly in the first column in this range by
a separate two-descent calculation. Thus 116 of the 123 first-bit
survivors have certified rank zero and finite primary group containing
\((\mathbb Z/4)^2\). This last conclusion uses no leading-term formula.

**Proof.** Each \(D_r\) is a negative fundamental discriminant, one
modulo eight, prime to 431, with \((D_r/431)=-1\).
Apply [Cai–Shu–Tian, Theorem 1.2, pp. 2526–2527](sources/cai-shu-tian-explicit-waldspurger.pdf#page=5)
to the weight-two newform of \(E\) of prime level 431 and trivial
class character of conductor one over \(\mathbb Q(\sqrt{D_r})\).
The nonsplit set is exactly \(431,\infty\), with conductor exponent
one at 431. The shared-prime count is zero, the unit index is one
and there is no ring conductor factor. Quadratic induction gives
\(L(E,1)L(A_r,1)\), with the local factors included.

With the convention (9) the class sum in that formula is \(C_r\).
The trace-zero vectors in (9) correspond to embeddings of the
maximal quadratic order by sending \(\sqrt{D_r}\) to \(v\).
Indeed \(v=2a-\operatorname{tr}(a)\) and its odd norm forces
the trace of \(a\) to be odd. Each orbit under conjugation by
\(O_i^\times\) has size \(w_i\) since the stabiliser consists
of the quadratic units. There are two packets of embeddings.
To see the count, fix an embedding and represent the pairs of
an ideal class and an embedding up to left-order units by
the double quotient of the finite adelic transporters by the
rational quadratic multiplicative group on the left and the
maximal compact order units on the right. This follows by
conjugacy of rational embeddings. At each split quaternion place
the allowed local lattices are fractional ideals of the local
maximal quadratic order, hence a single orbit under the quadratic
multiplicative group. At 431 the division order is unique and the
unramified quadratic multiplicative group has even quaternion
valuation. There are exactly two orbits there. Each packet is
therefore a copy of the quadratic class group, with local unit
stabilisers. Precomposing by quadratic conjugation exchanges the
two packets without changing the ideal class, since the nontrivial
automorphism of the unramified quadratic extension is implemented
by an odd-valuation element. The two class sums agree. Hence
\(\sum_i f_iR_i(n_r)/w_i\) counts the class sum twice. The factor
\(1/2\) in (9) has already removed this duplication. This corrects
the extra division by two in Volume IV §8 and leaves (10) unchanged. Thus
\(\sqrt{n_r}L(E,1)L(A_r,1)\) is a fixed positive multiple of
\(C_r^2\).

The minimal discriminant is \(-431D_r^6\). The odd fundamental
twist is integral with this discriminant (use the usual odd
twist with \(D_r\equiv1\bmod4\)), and every valuation is below
12. Explicitly one can multiply the three roots of the completed
cubic by \(D_r\) and subtract \((x+1)^2/4\) again. The discriminant
is negative, so there is one real component. Comparison with the
twist by \(-1\) on completed cubics over the reals gives
\(\sqrt{n_r}\Omega_r\) constant, since the differential scales
by \(1/\sqrt{n_r}\). The checker gives \(C_*=120\), so neither
factor at the reference vanishes. This proves (10). Apply
[Kato, Corollary 14.3](https://smf.emath.fr/system/files/filepdf/AST_2004__295__117_2.pdf#page=120)
as in [the rank-zero argument](HECKE_PRIME_DEPTH.md#elliptic-route-and-comparison)
to each nonvanishing twist. These elliptic curves are modular
by quadratic twisting and are isogenous to modular quotients.
The passage to the primary subgroup uses the finite Selmer group
including 2. Alternation and the two-dimensional residual Selmer
space then give two equal cyclic factors, and a zero first bit
forces both to have order at least four.

There is already a limitation on a class-number test. At \(15193\)
and \(19417\) the fields \(\mathbb Q(\sqrt{-r})\) both have class
number 68. The geometric certificates give opposite second bits.
This excludes a function of that class number valid everywhere.

### Replaying the table

The [checker](hecke-slice-profiles/replay/check_prime_spin.py)
uses the [431 right ideals and Hom lattices](hecke-slice-profiles/replay/check_raised_brandt.py).
The 37 inequivalent classes exhaust the mass \(430/12\).
Counting norm-\(\ell\) maps and dividing by the source unit
count gives the action on functions by summing over index
\(\ell^2\) subideals. The \(-1\)-eigenspace for \(T_2\) has
dimension two and imposing \(T_3=3\) leaves dimension one.
These are the coefficients of \(E\), so the Hecke line is
identified by the existence statement of Cai–Shu–Tian.
The resulting primitive vector has \(w_i\mid f_i\) for each \(i\).

To count exactly, let \(G\) be a reduced norm Gram matrix with
top row \(a,b,c\). Put \(l=ax+by+cz\). Completing the first
square gives
\[
    an=l^2+431(Ay^2+2Byz+Cz^2),\qquad AC-B^2=4a .
\]
The three minors and the determinant are checked integrally.
The [enumerator](hecke-slice-profiles/replay/prime_spin_theta.cpp)
uses one of the opposite nonzero roots modulo 431, counting
\(R_i(n)/2\). For each \(l\) it tests the two possible signs of
\(Cz+By\), the congruence for \(x\), and counts a zero root only
once. Integer comparisons certify the square roots. The loop
bounds follow from the two completed squares. It returns
\(C_{15193}=C_{331217}=0\) and \(C_{19417}=120\), agreeing with
the [geometric examples](HECKE_PRIME_PAIRING.md). For the first
form alone we use the third entry of PARI's ellrank, as in that
calculation. No numerical evaluation of a central value is used.

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_prime_spin.py --jobs 4 --table
~~~

The last line of the replay reports the valuation count and refers to
the BSD interpretation. The two-part needed for that interpretation
at 431 follows from [(T5)](HECKE_PRIME_TRANSFER.md#an-optimal-modification).
The checker also counts primitive reduced forms, using
\(0\le b\le\sqrt{|D|/3}\), \(ac=(b^2-D)/4\) and \(b\le a\le c\),
counting both signs of \(b\) except at \(b=0,b=a,a=c\).
This gives the two class numbers above and
\[
 h(-17447\cdot27457)=h(-17447\cdot60737)=21864,
 \qquad (C_{27457},C_{60737})=(0,-8).
\]
Here \(h\) is the class number for the displayed discriminant.
Thus the full twist discriminant class number does not even
decide central vanishing on the first-zero set. By (T6) it also
misses the second bit.

## Absolute central values and full group orders

**Theorem (Absolute calibration at 431).**
Let \(D<0\) be any odd
fundamental discriminant with \((D/431)=-1\). Put \(T=E^{(D)}\)
and use the whole real Néron period. With exactly the function in (9),
\[
                 L(T,1)/\Omega_T=C(|D|)^2.                       \tag{11}
\]
The calibration uses only classical inputs and a small-conductor
case of BSD. It is independent of the December preprints.

**Proof.** In the packet calculation above write
\(u=|\mathcal O_D^\times|/2\). The stabiliser now gives \(w_i/u\)
vectors per orbit, so that \(C(|D|)=P^0_{\mathbf1}(f)/u\), where
\(P^0_{\mathbf1}(f)\) is the class sum in Cai–Shu–Tian. This accounts
for exactly the \(u^{-2}\) in their Theorem 1.2. The minimal twist
argument above only uses \(D\equiv1\bmod4\) and \(431\nmid D\).
Thus the same constant works even at \(D=-3\). Here the class
number is one and \(u=3\). The two embeddings land in the order
with \(w_i=3\) and \(f_i=3\), giving \(C(3)=1\). The direct norm
count below also verifies this exceptional unit case.

Write \(T_0=E^{(-3)}=[1,-1,0,-78,287]\). Its discriminant is
\(-431\cdot3^6\). At 431 it has type \(I_1\). At 3 the ramified
quadratic twist of a good curve has type \(I_0^*\) with conductor
exponent two. The three nonidentity outer components are permuted
as the roots of the reduced good cubic, by the cubic step of Tate's
algorithm. Here \(a_3(E)=3\), hence \(\#E(\mathbf F_3)=1\) and
the cubic has no rational root. Thus all Tamagawa numbers are one.
In fact every \(T\) above has trivial rational torsion. Its two-torsion
module is that of \(E\), with no fixed vector, and the odd torsion
injects at 2 into a group of order 2 or 4 since \(a_2(E)=-1\).

The nonzero packet implies \(L(T_0,1)\ne0\). Its conductor is
\(3879<5000\), so [Creutz–Miller, Theorem 1.1, p. 2](sources/creutz-miller-second-descent-1105.4018v2.pdf#page=2)
identifies \(L(T_0,1)/\Omega_{T_0}\) with the order of its finite
Tate–Shafarevich group. This is a positive square by the perfect
alternating Cassels–Tate pairing. To distinguish one from four,
put \(g_0=x^3-3x^2/4-78x+287\). Completing the square and integrating
both branches gives
\[
  \Omega_{T_0} \ge\int_4^\infty dx/\sqrt{g_0(x)}
          >\int_4^\infty x^{-3/2}\,dx=1 .
\]
Indeed \(g_0\) has just one real root, negative, and \(g_0(x)<x^3\)
for \(x\ge4\). The sign is positive by nonvanishing. Splitting
the Mellin integral of the weight-two form at \(1/\sqrt{3879}\)
and applying the Fricke involution to the lower half gives
\(L(T_0,1)=2\sum_{n\ge1}a_n t^n/n\) with
\(t=\exp(-2\pi/\sqrt{3879})\). The Euler recurrences and Hasse bound
give \(|a_n|\le d(n)\sqrt n\le2n\), with \(d(n)\) the divisor count.
For \(l=90/100<t<h=91/100\), exact point counts give
\[
  2\sum_{n=1}^{45}\frac{\max(a_n,0)h^n+\min(a_n,0)l^n}{n}
       +\frac{4h^{46}}{1-h}<3.82 .
\]
Thus the square is one. This fixes the constant in (11).

The [calibration checker](hecke-slice-profiles/replay/check_431_calibration.py)
counts affine points directly, compares the coefficients with PARI
and uses rational bounds for the exponential and tail. It reconstructs
the Gram matrices from the minors and counts **both** signs by PARI,
giving \(1,1,-1,-1,-2,0\) at \(3,15,23,55,119,17447\).
It shares the Brandt line with the original replay. With Sage 10.9 run

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_431_calibration.py
~~~

**Corollary (Full order from the elliptic quotient).**
Use
[OpenAI, Theorem 1.8, p. 7](sources/openai-strong-elliptic-bsd-2026-12-25.pdf#page=7)
as an external input. If \(C(|D|)\ne0\), then
\[
   \#\Sha(T)=\frac{C(|D|)^2}{\prod_{p\mid D}(1+t_p)},\qquad
   t_p=\#\{x\in\mathbf F_p:4x^3-3x^2-34x-31=0\}.               \tag{12}
\]
For \(D=-17447m\), with \(m\) any squarefree product of admissible
primes, this is \(C(17447m)^2/4\). In particular the **whole** groups
at 11497, 19417 and 60737 are respectively
\((\mathbf Z/64)^2,(\mathbf Z/60)^2,(\mathbf Z/4)^2\).

**Proof.** By (11) and Kato as above both \(T\) and \(T_0\) have
rank zero and finite Sha. They are geometrically isomorphic. Apply
the quotient theorem with exponents \(1,-1\). The ratio of their
central values is the ratio of their BSD expressions. The reference
has trivial Sha, both regulators are one and torsion is trivial.
At each odd \(p\mid D\) the scaled completed cubic has distinct
residual roots after undoing the uniformiser, since \(p\ne431\).
The \(I_0^*\) component calculation above therefore gives \(1+t_p\),
including at 3. This proves (12). The two transpositions at 73 and
239 each contribute two, and every added three-cycle contributes
one. The three sample coefficients are \(-128,120,-8\). The binary
plane forces exactly two cyclic factors in the two-primary group,
of equal order by alternation. At 19417 each of the odd parts at 3
and 5 has order the square of its prime and is paired as well.
There is no order formula from the central **value** when it is zero.

In particular the quotient input suffices for the filtration below
and for [the finite screen](HECKE_FIXED_MARKS.md#screening-the-first-ten-marks).
On every indicated product with nonzero coefficient the first failure
is at \(v_2(C(17447m))-1\) by the same plane and lifting radicals.
For zero coefficient the argument below gives rank two on the same
plane. This deduction uses neither the October exact-formula proof
nor the short-sum hypothesis. The quotient input itself uses the
harmonic comparison (1.2), Theorem 1.7 and the real sign argument
on p. 7. Its upstream synthetic cohomology proof has not been
independently verified here.

## Reading every stage under the rank-zero BSD input

**Corollary (Vanishing and indefinite survival).**
For every admissible prime the rank of \(A_r\) is two when
\(C_r=0\) and zero otherwise. In the first case every lift survives
and the entire two-primary Tate–Shafarevich group is trivial. The
seven primes through 500000 in the first case are
\[
 2393,\ 15193,\ 27457,\ 251561,\ 331217,\ 413417,\ 418073 .
\]

**Proof.** By (10) the central value vanishes exactly for \(C_r=0\).
Use [OpenAI, rank equality, Theorem 1.1](sources/openai-elliptic-bsd-rank-2026-12-19.pdf)
over the rationals. A vanishing central value gives positive rank.
The residual plane has dimension two with no rational two-torsion.
By [finiteness, Theorem 1.1](sources/openai-sha-finiteness-2026-12-19.pdf)
the two-torsion dimension of Sha is even by the perfect alternating
Cassels–Tate pairing on the elliptic curve. Kummer thus forces rank
two and zero two-primary group. Rational points lift at every stage.
For the nonzero coefficients rank zero and finiteness force a finite
first failure. The seven values follow by taking the zero rows in
the replay above. The previous
[all-prime Selmer converse, Theorem 1.1](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
also gives survival by contraposition, without deciding its source.

An alternative proof uses (BSD0) for these twists. When the full two-power Selmer
corank is zero, the central value is nonzero and the **two-part**
of the rank-zero leading-term formula holds for the full real
period and all finite Tamagawa factors. This is the specialisation
at corank zero of [Exact Birch–Swinnerton-Dyer Formula from Low
Selmer Corank, Theorem 1.1](sources/openai-exact-bsd-low-selmer-corank-2026-10-07.pdf#page=3).
It is a separate hypothesis here. The exact integral comparison
in that preprint has not been independently audited. Kato's
finiteness implication alone supplies neither direction of this
valuation identity.

**Corollary (Higher filtration from one coefficient).**
If \(C_r\ne0\), the first
nonzero bit is at \(h=v_2(C_r)-1\), and the full two-primary
group is \((\mathbb Z/2^h)^2\). If \(C_r=0\) all bits vanish.
In particular on \(\mathcal P\) the second bit is one exactly for
\(C_r\equiv8\bmod16\). The count up to 500000 is
\(62/123\). At \(11497\) the coefficient is \(-128\), giving
a pair of order 64.

**Proof.** Apply [(T5)–(T6)](HECKE_PRIME_TRANSFER.md#an-optimal-modification)
to the single factor \(r\). This only uses the two-part at 431.
Here is the alternative argument under (BSD0), using just the ratios.
At 431 the reduction is multiplicative of discriminant
valuation one and the Tamagawa number is one. At \(73,239,r\)
twisting good reduction by a uniformiser gives type \(I_0^*\).
The three outer components other than the identity component
are permuted as the three residual roots, by the cubic step
of Tate's algorithm. Frobenius is a transposition at 73 and 239
and a three-cycle at \(r\), giving factors \(2,2,1\).
At two we have good reduction. There is no rational two-torsion.
Thus the Tamagawa product is four throughout, the torsion
denominator is odd, and the rank-zero regulator is one.

Whenever \(C_r\ne0\), finiteness gives the required corank zero
and the two-primary group is a pair of equal cyclic factors.
At the reference the [direct obstruction](HECKE_PRIME_PAIRING.md#the-local-obstruction-at-19417)
gives order 16 for the whole primary group. Taking valuations in
(10) under (BSD0) gives
\[
    v_2|\Sha(A_r)[2^\infty]|=4+2(v_2(C_r)-3)=2(v_2(C_r)-1).
\]
Thus the comparison needs no unknown Manin factor or period
unit. Conversely any finite first failure forces corank zero by
the Selmer filtration and hence nonvanishing by (BSD0). This
proves the zero-coefficient assertion without presuming the
rational rank in the infinite-survival case.

For any finite \(h\) the exact rank-zero pair of exponent \(2^h\)
therefore corresponds to the single congruence
\(C_r\equiv 2^{h+1}\bmod 2^{h+2}\). The distribution of these
congruences beyond \(h=2\) is unresolved here. The counts in the
table and the half-density for the second bit under (C) cannot
establish successive independent halvings. In particular a fixed
half-integral-weight coefficient formula does not by itself give
a finite Frobenius rule at squarefree indices.

## Isolating primes in the ternary coefficient problem

The exceptional set \(O(X/\log\log X)\) in
[Martin, Theorem 1.1 and §1.2](https://hexagonmath.org/pdf/2612.05682v2#page=3)
can include this entire prime family. Even nonvanishing throughout
would leave the classes zero and eight modulo sixteen to distinguish.
Instead of estimating central values in absolute value, we can isolate
the required **signed** prime sum inside a sum over squarefree integers.
The error below saves a power of the lower prime cutoff, uniformly in
the number of prime factors.

Let \(\mathcal S\) consist of squarefree products of primes in
\(\mathcal P\), and put \(s_2(m)=(-1)^{B_2(m)}\), with \(s_2(1)=1\).
Write \(P_2(m)\) for the second largest prime factor, padded with 1,
and \(P^-(m)\) for the smallest prime factor of \(m>1\).
For a function \(w\) on primes put \(w(m)=\prod_{p\mid m}w(p)\)
on \(\mathcal S\).

**Theorem (Cancellation with two large prime factors).**
There is a \(\delta>0\) such that, for every fixed \(K\ge1\),
uniformly in \(|w(p)|\le K\), \(Y\ge2\) and \(X\ge3\),
\[
 \left|\sum_{\substack{m\le X,\ m\in\mathcal S\\ P_2(m)\ge Y}}
                      s_2(m)w(m)\right|
           \ll_K \frac{X}{\log X}Y^{-\delta}.                   \tag{13}
\]
There is no short-sum or leading-term assumption in (13). In
particular, by setting \(w\) to zero below \(Y\) we obtain
\[
 \sum_{\substack{1<m\le X,\ m\in\mathcal S\\ P^-(m)\ge Y}}
                  s_2(m) w(m)
   = \sum_{\substack{Y\le p\le X\\p\in\mathcal P}}s_2(p) w(p)
                    + O_K(XY^{-\delta}/\log X).                \tag{14}
\]
Even though the right side has prime scale, the left side allows
arbitrarily many factors. Cancellations in (13) use the actual pair
signs. They work with arbitrary individual prime signs absorbed into
the weights.

### A power estimate on one pair

**Proof.** For dyadic \(P\le Q\) take \(p\asymp P,\ q\asymp Q\)
in \(\mathcal P\), with \(p<q\), separate weights of modulus at most
one, and any interval of allowed \(p\)'s depending on \(q\). We claim
\[
 \left|\sum_{p,q} u_p v_q s_2(pq)\right|
            \ll P^{1-\delta_0}\frac{Q}{\log(2Q)}                 \tag{15}
\]
for fixed \(\delta_0>0\). The [growing graph estimate (5)](HECKE_GROWING_PAIRINGS.md#the-saving-in-a-box)
gives a stretched exponential in \(\log P\). To get a power, we
use the [quadratic ray character of the difference](HECKE_SHUFFLED_GRAPH.md#the-variable-characters)
on a **fixed** field. We give details because a second moment over
all long generators alone can lose the logarithm when \(P\) is small.

Use the finitely many fields \(J\) and Frobenius pieces there.
For each \(q\) in a piece choose one allowed degree-one prime
\(\mathfrak q\) of \(J\). Then
\[
               s_2(pq)= s_2(q)c_{p,g}\xi_{p,g}(\mathfrak q).
\]
For \(p\) outside the fixed support, \(\xi_{p,g}\) has conductor
dividing a fixed modulus times \(p\mathcal O_J\), and it **ramifies**
somewhere above \(p\). Indeed if it did not, the normal closure of
its class field together with the fixed data would be unramified
at \(p\). On this piece the right hand factor
\(c_{p,g}\xi_{p,g}(\mathfrak q)\) would be determined by rational
Frobenius in that closure. To see the determination, the Frobenius
class gives the multiset of readings at the eligible degree-one
primes by taking cosets, and all their readings agree. But the
[double commutator with inertia at \(p\)](HECKE_PRIME_PAIRING.md#what-the-difference-law-implies-for-one-moving-prime)
fixes that closure and reverses the difference on this very piece.
Chebotarev gives a contradiction. Bounded \(P\) may throughout be
handled by the trivial prime bound.

Split the long primes by ideal class, take balanced generators
\((\beta_q)=\mathfrak c\mathfrak q\) with a fixed multiplier, and
partition by signs and fixed residue classes away from the support
of \(\mathfrak c\), using fixed local unit parts there. For each
\(p\) the remaining dependence is a nontrivial multiplicative
character \(K_p(\beta_q)\) modulo \(p\mathcal O_J\), extended by
zero off units. Indeed take ratios of generators to cancel the
multiplier and apply the ray character to the principal quotient.
Its fixed local parts cancel, and the tame local characters at
\(p\) give \(K_p\). A reference generator in the part with
\(q\ne p\) suffices for each \(p\). All constants enter \(u_p\)
and \(s_2(q)\) enters \(v_q\). The periodic functions \(K_p\)
have mean zero, as do \(K_p\overline{K_{p'}}\) for distinct
primes by the Chinese remainder theorem.

Write \(n=[J:\mathbb Q]\). For \(P\le Q^{1/(200n)}\), use the
[Selberg square in (8c)](#keeping-the-logarithm-on-prime-ideals)
with short scale \(P\), long scale \(Q\), norm scale \(PQ\).
The proof uses only the box, period \(pp'\), complete mean zero
off the diagonal and the exclusion of primes up to \(2P\) from
the sieve support. The maximal interval second moment there is
\(\ll QP(\log(2P))^C/\log(2Q)\). Cauchy over the selected
\(O(Q/\log(2Q))\) long primes proves (15) in this range.

For \(P>Q^{1/(200n)}\) take an integer \(j>4n\). First use a
rectangle of \(D\le 2P\) short primes and \(E\) long primes.
Raise the long sum to power \(j\) after Hölder in \(p\).
For clarity, bound the sum of absolute \(j\)-th powers using a
phase for each \(p\). In the products \(z=\prod_{i=1}^j\beta_{q_i}\)
each coefficient has multiplicity at most \(j!\), since the ideal
after cancelling \(\mathfrak c^j\) recovers the unordered primes.
Its squared coefficient norm summed over \(z\) is at most \(j! E^j\).
Cauchy and enlargement to the whole box of side \(O(Q^{j/n})\)
now give for the rectangle sum \(T\)
\[
 |T|^{2j}\ll_j D^{2j-2} E^j
          \left(DQ^j+D^2 Q^{j-j/n}P^2\right).
\]
Indeed the second term is the boundary from tiling by periods
\(pp'\), and is absorbed by the first. Thus
\(|T|\ll_j D^{1-1/(2j)}(EQ)^{1/2}\).
Decompose each interval of \(p\)'s into binary blocks as in (8c).
At each depth each long prime occurs at most twice and the distinct
short blocks are disjoint. Cauchy over blocks and
\(\sum D^{2-1/j}\ll P^{2-1/j}\) cost in total
\(O_j(P^{1-1/(2j)}Q\log(2P))\) over all depths. Since
\(\log Q\ll_n\log P\), this proves (15) with, for example,
\(\delta_0=1/(4j)\), minimised over the finite list of fields.

### Summing all smaller factors

Write \(m=dpq\) with \(p<q\) the largest two primes.
By the [quadratic law (Q)](HECKE_PRIME_PAIRING.md#reciprocity-on-all-subproducts)
the sign \(s_2(dpq)/s_2(pq)\) separates into a constant depending
on \(d\) times a function of \(p\) times a function of \(q\), all
of modulus one. In fact the exponent of this quotient is
\[
 B_2(d)+\sum_{\ell\mid d}\big(B_2(\ell p)+B_2(\ell q)\big)
                   +(\omega(d)\bmod2)(B_2(p)+B_2(q)).
\]
For \(p\in[P,2P)\) fix \(d\) with all prime factors below \(2P\).
The restrictions \(p>P^+(d)\), \(p\ge Y\), \(p<q\) and \(dpq\le X\)
are an interval in \(p\), taking \(P^+(1)=1\). Sum (15) over dyadic
\(Q\) from \(P\) to \(Z=X/(dP)\), skipping \(Z<P\).
This gives
\[
      \ll_K \frac{X P^{-\delta_0} K^{\omega(d)}}{d\log(2Z)} .
\]
Since \(Z\ge P\), \(\log X/\log(2Z)\le 2+\log d/\log(2P)\).
Over all such squarefree \(d\) the sum of
\(K^{\omega(d)}(2+\log d/\log(2P))/d\) is
\(\ll_K(\log(2P))^{O_K(1)}\). Expand the Euler product of
\(1+K/\ell\) and use the rational Mertens bound, with
\(\sum_{\ell<2P}(\log\ell)/\ell\ll\log(2P)\) for the log weight
over primes. The dyadic tail \(P>Y/2\) proves (13), say with
\(\delta=\delta_0/2\). \(\square\)

### What remains for the theta series

**Corollary (A squarefree theta test).**
Put
\[
           F(m)=\cos\!\left(\pi C(17447m)/8\right).
\]
Then (13) and (14) hold with \(F\) in place of \(s_2\). For any
fixed prime stratum \(\mathcal T\subseteq\mathcal P\) defined by a
Frobenius refinement of positive density, half-density there is
equivalent to
\[
 \lim_{Y\to\infty}\limsup_{X\to\infty}\frac{\log X}{X}
 \left|\sum_{\substack{1<m\le X,\ m\ {\rm squarefree}\\
                 p\mid m\ \Rightarrow\ p\in\mathcal T,\ p\ge Y}}
                     F(m)\right|=0.                              \tag{16}
\]
One alternative sufficient test, with **no** lower prime cutoff, is
\[
 \sum_{\substack{1<m\le X,\ m\ {\rm squarefree}\\
                      p\mid m\ \Rightarrow\ p\in\mathcal T}}
            z^{\omega(m)} F(m)=o_z(X/\log X)                      \tag{17}
\]
for each fixed \(z\) in any set with a finite accumulation point,
for instance \(1+1/j,\ j\ge1\).
For the simultaneous law on **all** fixed refinements there is a
simpler equivalence. It suffices and is necessary that (17) hold
at \(z=1\) on every such refinement, allowing deletion of any
fixed finite set of primes.

**Proof.** All these products have the same residual plane and zero
first bit. By [(T6)](HECKE_PRIME_TRANSFER.md#an-optimal-modification)
we have \(v_2(C)\ge3\), with equality exactly for \(B_2(m)=1\).
Zero coefficients give indefinite survival by the same comparison. Hence \(F(m)=s_2(m)\)
including the zero case. Apply (14) with the stratum indicator and
take the limits in order. The finitely many omitted primes for
each fixed \(Y\) do not affect the normalised limsup. For (17),
multiply the polynomial on the left by \((\log X)/X\). These
polynomials are locally uniformly bounded on the complex plane by
(13) at \(Y=2\) and the prime bound. Every sequence with \(X\to\infty\)
has a locally uniformly convergent subsequence, by Cauchy's
coefficient bounds on successively larger discs and diagonal
extraction. Under (17) its entire limit is zero by the identity
theorem. The linear coefficients therefore tend to zero, proving
the prime assertion.

Finally, the simultaneous test at \(z=1\) implies (16) by deleting
the primes below \(Y\) for each fixed \(Y\). Conversely assume the
simultaneous prime law. Split the sum in (17) at \(P_2(m)\ge Y\)
and use (13) on this part. The other products either come from a
fixed finite set or have the form \(d q\) with \(q\ge Y\) prime
and all factors of \(d\) below \(Y\). For each of the finitely many
\(d\), (Q) gives
\[
 s_2(dq)=s_2(d)s_2(q)
     \prod_{\ell\mid d}(-1)^{D_\ell(q)+B_2(\ell)} .
\]
Each \(D_\ell(q)=B_2(\ell q)+B_2(q)\) is a fixed Frobenius test
in \(q\). Thus the prime law on the joint refinements gives
\(o_Y(X/\log X)\) for these terms. Let \(Y\) tend to infinity.
The argument in this direction even permits every fixed \(z\).
\(\square\)

Neither (16) nor (17) is proved here. The missing gain is from
\(O(X/\log X)\) to little-oh for a **nonlinear** function of the
coefficient. To see why the arithmetic of the individual values
matters, replace every vertex sign by \(+1\) and keep the pair signs
in (Q). The proof of (13) still works because the change at the two free
vertices is absorbed into the separate weights for each fixed \(d\).
The new prime sum has full bias. This is a counterexample to inferring
(16) from the pair estimate alone, with no assertion that the changed
signs come from a theta series.
