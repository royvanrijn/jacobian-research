# Hodge endomorphism fields from ordinary primes on K3 surfaces

Let \(X/\mathbf Q\) be a projective K3 surface. Take an integer \(B\ge1\)
divisible by every prime of bad reduction, allowing extra exclusions.
Fix \(\overline{\mathbf Q}\subset\mathbf C\). Write \(H=H^2(X(\mathbf C),\mathbf Z(1))\),
\(N=\operatorname{NS}(X_{\overline{\mathbf Q}})\subset H\),
\(r=\operatorname{rk}N\), \(T=N^\perp\) for cup product, and
\(E=\operatorname{End}_{\rm Hdg}(T_{\mathbf Q})\), embedded by its action
on the holomorphic two-form line. Use geometric Frobenius throughout.

**One bit per prime determines \(E\).** List the Galois fields of degree
at most 21 unramified outside \(2B\). Discard a field as soon as an
observed ordinary prime fails to split completely in it. The largest
remaining field is \(E\). The reason is that the transcendental trace
vanishes outside \(G_E\) and varies on **every** open coset inside it.
A finite test for a trace to take only specified integer values makes
this distinction effective.

For even \(m\ge2\) and integers \(h\ge2\), the two available cutoffs are
\[
 \begin{aligned}
 L(h,m)&=(2^{h+1}m)^{310\cdot 2^{h+1}} &&\text{unconditionally},\\
 L_{\rm ERH}(h,m)&=\big((h+10)2^h\lfloor\log_2 m\rfloor\big)^2
                              &&\text{under Dedekind ERH}.
 \end{aligned}
\]
Use one version throughout each algorithm and write \(L\) for it. Both bound
the primes queried. There is no comparable running-time claim.

**Theorem (Recovery from prime counts).**

Given \(B\), each row independently suffices, using all primes
\(p\nmid 2B\) up to the indicated cutoff. The input is promised to come
from such a surface. Write \(n_p=\#X_p(\mathbf F_p)\).

| Datum at \(p\) | Cutoff | Computable output |
|---|---|---|
| Ordinarity bit | \(L(3393,2B)\) | The actual field \(E\) |
| \(n_p\bmod p\) | \(L(7744,2B)\) | \(r\), \(E\) and any further such residue outside \(2B\) |
| Exact \(n_p\) | \(L(968,2B)\) | \(r\), \(E\), the rational divisor Galois module \(N_{\mathbf Q}\) and any further such count outside \(2B\) |

In particular the exact-count row uses
\[
  p\le (2^{969}\cdot 2B)^{310\cdot 2^{969}},\qquad
  \text{or under ERH}\quad
  p\le \big(978\cdot 2^{968}\lfloor\log_2(2B)\rfloor\big)^2 .       \tag{1}
\]
All ranks, real multiplication and CM are included. No equation,
polarization degree, count over an extension field, uniform lifting
bound or description of a representation is supplied. Equal residue
data even force isomorphism of the full transcendental Galois
representations over each \(\mathbf Q_\ell\).
[Different divisor characters](#what-residues-forget) can give the same residues.

The [one-prime Hodge test](K3_SMALL_PRIMES.md#a-single-prime-at-arbitrary-picard-ranks)
already gives uniqueness of the rank and field from exact counts under
its hypotheses. A terminating algorithm needs more. We first recover
further observations to enable a search for a surface with a matching
character, allowing extra bad primes in its presentation. The
[bit algorithm](#one-bit-per-prime) bypasses this search entirely.

There is also a [direct residual algorithm](#one-large-residual-module)
under the uniform lifting input. It avoids the search for equations.
The [lattice list](#an-explicit-list-with-galois-action) uses the uniform
discriminant input. Even all common good counts can leave different
rational intersection forms, as the [Kummer example](#two-different-lattices)
shows.

[Charles, Theorem 6 and Remarks 7–8](https://arxiv.org/pdf/1111.4117#page=3)
starts with a surface and explains the possible termination issue for
odd dimension over a totally real field acting without known algebraic
correspondences. [Poonen–Testa–van Luijk, Theorem 8.38](sources/poonen-testa-van-luijk-1210.3720v4.pdf#page=20)
already computes the geometric Néron–Severi Galois module from a presented
K3 over a finitely generated field of characteristic different from two.
Here only the prime observations in the table are available.

## A finite trace test at every depth

### A prime in each class

**Lemma (Uniform prime cutoffs).**

For a Galois extension \(K/\mathbf Q\) of degree at most \(2^h\),
unramified outside \(m\), every class is hit by some \(p\nmid m\)
through \(L(h,m)\).

For the unconditional bound adjoin \(\sqrt{\operatorname{rad}(m)}\)
to \(K\), taking the product of the distinct primes of \(m\) under
the radical sign. The quadratic discriminant is \(4\operatorname{rad}(m)\)
since \(m\) is even. The compositum \(K'\) is nontrivial, Galois and
ramified at **every** prime dividing \(m\), with no other finite
ramification. Its degree \(n\) is at most \(2^{h+1}\). The
[local different estimate](K3_SMALL_PRIMES.md#a-class-outside-a-prescribed-set)
gives \(|D_{K'}|\le(mn)^n\) unconditionally. Choose a lift of the desired
element to \(K'\) and request the inverse class for arithmetic Frobenius.
[Zaman, Theorem 1.1](https://arxiv.org/pdf/1508.00287#page=2) gives
\(p\ll |D_{K'}|^{40}\) with an effective absolute constant. For a
fully numerical cutoff use [Kadiri–Wong, v2, Theorem 1](https://arxiv.org/pdf/2105.14181#page=1)
over \(\mathbf Q\), which gives \(p\le |D_{K'}|^{310}\). Unramified
primes for this application automatically avoid all the exclusions.

Under Dedekind ERH apply the [prime lemma with exclusions](K3_SMALL_PRIMES.md#a-class-outside-a-prescribed-set)
directly to \(K\). It uses [Grenié–Molteni, v2, theorem on p. 2](https://arxiv.org/pdf/1906.01994#page=2)
with \(k=\omega(m)\), giving at least \(k+1\) primes per class before
exclusion. Put \(M=2^h\), \(t=\lfloor\log_2m\rfloor\ge1\). Then
\(k\le t\), \(\log(Mm)\le(h+2)t\log 2\), \(\log(Mk)\le(h+1)t\).
Thus the three terms \(1.075M\log(Mm),\sqrt{2Mk\log(Mk)},2M+15\)
are bounded by \((h+2)Mt,2Mt,6Mt\), respectively. This gives
\(L_{\rm ERH}\).

### Linear tests

**Lemma (Finite trace comparison).**

Let \(m\ge2\) be even, \(d\ge1\), \(a=2d^2\), \(M=2^a\). Put
\[
 W(d,m)=L(a,m).
\]
Then two continuous representations of \(G_{\mathbf Q}\)
into \(\operatorname{GL}_d(R)\), unramified outside \(m\), have identical
trace functions if they agree in trace at the primes \(p\nmid m\)
through \(W(d,m)\). Here \(R=\mathbf Z_2\) or \(\mathbf Z/2^j\) for
any \(j\ge1\). No semisimplicity is required.

This is the Faltings comparison argument. Compare
[Alpöge–Lawrence, Definition 6.2 and Lemmas 6.1, 6.3](https://arxiv.org/pdf/2408.11653#page=17)
for finite levels and [Chen–Swidinsky, Propositions 3.3 and 4.1](https://arxiv.org/pdf/2501.00202#page=7)
for the degree estimate over a discrete valuation ring.

Take the \(R\)-span \(A\) of the paired image in \(M_d(R)^2\).
It is a unital algebra, generated as a module by at most \(a\) elements.
At finite depth lift the submodule to its inverse image in
\(\mathbf Z_2^a\), free of rank \(a\), and reduce generators.
The image in \((A/2A)^\times\) has order at most \(M\).
The quotient is continuous (in the infinite case the lattice topology
on \(A\) is the induced topology). In particular we reduce **in the
span**, since entrywise reduction can lose trace differences.

The prime cutoff above hits every class of this quotient through
\(W(d,m)\). Include all conjugates of the chosen Frobenius lifts.
Their paired matrices span \(A/2A\) and hence
\(A\) by Nakayama. The trace difference is linear and vanishes on
these matrices, proving the lemma.

### Finite sets of trace values

**Lemma (Finite value test).**

Take a tuple \(\rho\) of continuous representations over \(R\) as
above, unramified outside \(m\), with block sizes \(d_i\). Put
\(a=\sum_i d_i^2\). Let \(f\) be an \(R\)-linear combination of block
traces and \(S\) a set of integers distinct modulo \(2^s\), \(s\ge1\).
At finite depth take \(j\ge s\) and read membership in \(S\) in \(R\).
Also take a finite quotient \(\pi:G_{\mathbf Q}\to J\) unramified
outside \(m\), with \(|J|\le2^c\), for an integer \(c\ge0\), and a union
\(D\) of classes of \(J\).
Then
\[
  f(g)\in S\quad\text{for all }g\in\pi^{-1}D
\]
is equivalent to this test on the Frobenius elements in that set at
\(p\nmid m\) through \(L((s+1)a+c,m)\).

Over \(\mathbf Z_2\) one could test the polynomial
\(\prod_{b\in S}(f-b)\) by linearity on tensor powers, retaining the
finite quotient to select the classes. The direct test below also
works at finite depth, where a zero product need not have a zero factor.

Put \(U=\ker(\rho\bmod 2^s)\cap\ker\pi\), of index at most \(2^{sa+c}\).
On each coset \(\gamma U\) the trace combination is fixed modulo \(2^s\).
Hence all sampled values there that belong to \(S\) must agree in \(R\).
To force constancy on the whole coset form the module
\[
  A=\operatorname{span}_R\{\rho(u)-1:u\in U\}
                 \subseteq\prod_i M_{d_i}(R).
\]
It is closed under multiplication by expanding
\((\rho(u)-1)(\rho(v)-1)\), and invariant under conjugation by the
full image. It has at most \(a\) generators as above. The subgroup
\[
  K=\{u\in U:\rho(u)-1\in 2A\}
\]
is normal in \(G_{\mathbf Q}\) and open. Indeed left multiplication
by \(\rho(U)\) preserves \(A\) and \(2A\), so two differences represent
the same class modulo \(2A\) exactly when their arguments agree modulo
\(K\). This gives \([U:K]\le2^a\). Openness follows from the induced
lattice topology, or finiteness of the coefficient ring.

The quotient by \(K\) is unramified outside \(m\). By the prime cutoff
and allowing conjugates of the Frobenius lifts, every element of this
quotient is represented. For \(\pi(\gamma)\in D\), choose lifts
\(\gamma u_i\) representing every element of \(\gamma U/K\), with
\(u_0\in K\). They pass the test since \(D\) and \(f\) are
conjugacy invariant. All \(f(\gamma u_i)\) thus have a common value
in \(S\). The differences \(\rho(u_i)-\rho(u_0)\) span \(A/2A\)
after reduction, hence \(A\). The linear functional given by the same
trace combination after left multiplication by \(\rho(\gamma)\)
kills these differences, so kills \(A\). This proves the claimed
constancy on \(\gamma U\).

### Effective enumeration

We give details of the finite searches. A Euclidean lattice of rank \(s\)
with covolume at most \(P\ge1\) and minimum length at least one contains
\(s\) independent vectors of lengths at most \(R_s=(4s)^sP\).
Indeed some translate of the radius \(R_s/2\) ball contains at least
\((R_s/\sqrt s)^s/P\) points, by averaging over a fundamental cell and
using the inscribed cube. Subtract one of the points. If the differences
span dimension at most \(s-1\), packing open radius \(1/2\) balls in
that span gives at most \((2R_s+1)^{s-1}\) points, strictly less.

To list Galois extensions of degree \(s\) unramified outside \(m\),
use \(|D_L|\le(ms)^s\) by the local estimate above. Embed the integers of \(L\) by all embeddings with
conjugate pairs counted twice in the norm. The Euclidean covolume is
\(\sqrt{|D_L|}\) by the discriminant determinant, and the minimum is
at least one by the norm. Take \(P=(ms)^s\) above. A combination of the
independent integers with coefficients in \(\{0,\ldots,\binom{s}{2}\}\)
has distinct conjugates for some choice. Each pair forbids a proper
linear hyperplane, containing at most a reciprocal grid side fraction
of the grid. Thus a primitive element has conjugates bounded by
\(s(1+\binom{s}{2})R_s\), also for \(s=1\). The elementary symmetric
functions bound its polynomial coefficients explicitly. Enumerate these
monic polynomials and test irreducibility, normality and ramification
by number field arithmetic. Duplicates are harmless.

For any finite group \(J\), enumerate these fields through degree
\(|J|\), their Galois groups and all homomorphisms to \(J\).
This includes every continuous representation into \(J\) unramified
outside \(m\), by taking the field of its kernel. Frobenius classes are
computable by reduction at a prime above \(p\) and inversion.

### From the input to additional traces

For \(p\nmid 2B\) put \(a_p=\#X_p(\mathbf F_p)-1-p^2\).
The trace formula and smooth proper base change give the trace \(a_p/p\)
on \(H\otimes\mathbf Z_2\), unramified outside \(2B\).
The Weil bound gives \(|a_p|\le22p\), as in the
[small-prime argument](K3_SMALL_PRIMES.md#from-a-residual-line-to-a-geometric-divisor).
Given any \(q\nmid 2B\) prime, choose \(2^j>44q\).
Enumerate the representations into \(\operatorname{GL}_{22}(\mathbf Z/2^j)\)
unramified outside \(2B\), keeping those with the indicated traces
modulo \(2^j\) on the chosen range in (1). The genuine representation survives. By the lemma
all survivors have the same trace at \(q\). Multiply by \(q\) and take
the unique representative in \([-22q,22q]\). This recovers \(a_q\).
The candidates at different depths need never be made compatible.

## Recovering the divisor character

Enumerate smooth projective K3 surfaces \(Y/\mathbf Q\) with an integer
\(b\ge1\) certifying a smooth proper model away from \(b\). Concretely,
enumerate homogeneous equations, test smoothness and pure dimension two,
\(h^0(\mathcal O)=1,\ h^1(\mathcal O)=0\), and triviality of the canonical
bundle. The cohomology tests use graded resolutions and projective
space cohomology. For the last test one can enumerate a trivialization
and inverse on a finite affine cover, checking the identities on
overlaps. Dovetail these searches. A Gröbner basis over \(\mathbf Q\)
with leading coefficients and division identities cleared after
inverting \(b\) gives flatness by the standard monomial basis.
On each affine chart the Jacobian smoothness certificates persist after
inverting finitely many more primes, absorbed in \(b\). This allows
arbitrarily many extra exclusions and includes a presentation of \(X\).

For each such pair test equality of the prime counts outside \(2Bb\)
through \(W(22,2Bb)\), computing the counts for \(Y\) directly and those
for \(X\) as above. Stop at the first match. A match exists, and the
lemma now over \(\mathbf Z_2\) gives equality of the full twisted trace
functions. The unknown surface and the one found may be different.

Here and below we use [Tankeev as stated in Charles, Theorem 12 and §2.2](https://arxiv.org/pdf/1111.4117#page=5).
For a K3 over a number field the connected algebraic monodromy on
second cohomology is the Mumford–Tate group after scalar extension.
Apply the untwisted theorem to the endomorphism representation
and its subquotients. The twist cancels on endomorphisms, and the
twisted second cohomology is Hom from the line of a rational ample
class into untwisted second cohomology, both for Galois and for Hodge
structures. Thus one takes the image of the same connected group.
In particular the connected action is reductive, its fixed space on
twisted cohomology is \(N\otimes\mathbf Q_2\) by Lefschetz \((1,1)\),
and its commutant on \(T\otimes\mathbf Q_2\) is \(E\otimes\mathbf Q_2\).
Indeed fixed tensors of the Mumford–Tate group are precisely the Hodge
tensors, and these invariants commute with scalar extension.

The two representations are semisimple by reductivity and averaging
over the finite group of components in characteristic zero. Equal
characters therefore give an isomorphism by Brauer–Nesbitt. The
finite-orbit subspace is exactly the connected fixed space, since
every finite-index subgroup has Zariski closure containing the identity
component, and the component group is finite. Thus the rational divisor
characters agree. Apply Poonen–Testa–van Luijk, Theorems 8.33 and 8.38,
to \(Y\). Its computed rational divisor module gives \(r\) and
\(N_{\mathbf Q}\) for \(X\), since finite-image rational representations
are determined by their characters (pass to a common finite quotient).
In particular we have the exact finite quotient acting faithfully
on \(N\), and can subtract its trace from \(a_p/p\) to compute the
transcendental trace at any \(p\nmid 2B\).

## The field from the transcendental trace

**Proposition (Trace support).**

Write \(\chi\) for the trace on \(T\otimes\mathbf Q_2\). The field
\(E/\mathbf Q\) is Galois, and for every finite Galois \(F/\mathbf Q\)
inside \(\overline{\mathbf Q}\),
\[
      \chi|_{G_{\mathbf Q}\setminus G_F}=0
                       \quad\Longleftrightarrow\quad F\subseteq E. \tag{2}
\]
In particular the closure of the nonzero locus of \(\chi\) is \(G_E\).

First identify the action on the field. Compare
[Elsenhans–Jahnel, Theorem 7.5 and Lemma 7.6](https://arxiv.org/pdf/2304.07585#page=21),
which assume the Hodge conjecture for the square in those statements.
For this application absolute Hodge morphisms suffice.
By [Madapusi Pera, §§1.1–1.3 and Proposition 4.6(3)](sources/madapusi-pera-1301.6326v3.pdf#page=5)
the primitive motive over \(\overline{\mathbf Q}\), using an oriented
primitive polarization, belongs to the category generated by abelian
motives for absolute Hodge cycles. Add the algebraic line. Full
faithfulness over this algebraically closed field makes every rational
Hodge endomorphism an absolute Hodge morphism with compatible Betti,
de Rham and étale realizations. See also the
[Galois action on Hodge maps](K3_FREY_MAZUR.md#the-galois-action-on-hodge-maps).

Extend \(u\in E\) by zero on the algebraic part. Conjugation preserves
this summand of endomorphisms because both \(N\) and its orthogonal
complement are stable in the realizations. On the untwisted de Rham
line \(H^0(X,\Omega^2)\otimes\overline{\mathbf Q}\) the map is
multiplication by \(\iota(u)\), the holomorphic eigenvalue by comparison.
This is an embedding since \(E\) is a field and the unit acts as identity
there. As the line is defined over \(\mathbf Q\), semilinear transport
gives
\[
             \iota({}^{\sigma}u)=\sigma(\iota(u)).
\]
On étale cohomology the same transport is conjugation by the Galois
representation. Thus \(\iota(E)\) is normal and the kernel of the
action on \(E\) is exactly \(G_E\). Inertia outside \(2B\) acts
trivially by smooth proper base change. Also \([E:\mathbf Q]\mid 22-r\).

Over \(\overline{\mathbf Q}_2\), split \(T\) into eigenspaces \(V_\tau\)
labelled by the embeddings of \(E\). An element outside \(G_E\) permutes
them without a fixed label, by composition with a nonidentity field
automorphism. Its trace is zero.

Conversely every open coset \(\gamma U\) inside \(G_E\) contains a
point of nonzero trace. Shrink the open subgroup \(U\) into the
preimage of the identity component. Its Zariski closure is that
component. By the commutant computation above and semisimplicity the
\(V_\tau\) are irreducible and pairwise inequivalent for \(U\). Indeed
the commutant is precisely the product of the scalar algebras on the
labelled spaces. By the double centralizer theorem the linear span of
the image of \(U\) is the product of the full matrix algebras on them.
The matrix of \(\gamma^{-1}\) is block diagonal, so belongs to this
span. If all traces on \(\gamma U\) vanished, linearity would give
\(\operatorname{tr}(1)=0\), impossible. This proves the closure assertion
and (2), since \(G_F\) is closed.

For an algorithm list Galois fields \(F\) unramified outside \(2B\)
of degree \(f\mid 22-r\). Write \(V_2=T\otimes\mathbf Q_2\).
Compare the traces of
\[
    V_2\otimes \mathbf Q_2[\operatorname{Gal}(F/\mathbf Q)]
             \quad\text{and}\quad V_2^{\oplus f}.
\]
The regular character is \(f\) on \(G_F\) and zero elsewhere.
Both representations have stable integral lattices and are unramified
outside \(2B\). Thus (2) is decided by testing \(\chi(\mathrm{Frob}_p)=0\)
at the primes outside \(2B\) through \(W(f(22-r),2B)\) that do not
split completely in \(F\). All required traces are computable from (1).
The unique largest passing field is \(E\). This finishes the proof of
recovery. No splitting statistics or decision on algebraicity of Hodge
cycles is needed.

## One bit per prime

**Lemma (Locally constant traces).**

Let \(V_i\) be the twisted transcendental \(\mathbf Q_\ell\)-spaces of
finitely many projective K3 surfaces over \(\mathbf Q\), with actions
\(\rho_i\). If a linear combination of their traces is constant on
an open coset \(\gamma U\) of \(G_{\mathbf Q}\), that constant is zero.

Each \(V_i\) is semisimple on \(U\) with no \(U\)-fixed vectors.
Indeed the [connected fixed-space calculation](#recovering-the-divisor-character)
works at every \(\ell\), and the closure of \(U\) in each monodromy
group contains the identity component. Over \(\overline{\mathbf Q}_\ell\)
adjoin one trivial summand to \(\bigoplus_i V_i\). The image of the
group algebra of \(U\) contains the projection onto that summand by
semisimplicity and the double centralizer theorem. Thus there exist
finitely many \(u_j\in U\) and scalars \(\lambda_j\) with
\[
  \sum_j\lambda_j=1,\qquad
  \sum_j\lambda_j\rho_i(u_j)=0\quad\text{for every }i .
\]
Multiply by \(\rho_i(\gamma)\) on the left and take traces. The weighted
sum of the alleged constant equals both the constant and zero.

**Theorem (Ordinary witnesses and field recovery).**

Write \(\tau\) for the trace on \(H\otimes\mathbf Q_2\) and put
\[
 P(t)=\prod_{j=-22}^{22}(t-j).
\]
Then the closure of \(\{g:P(\tau(g))\ne0\}\) in \(G_{\mathbf Q}\)
equals \(G_E\). More precisely, for any quotient \(\pi\) as in the
finite value test with \(m\) divisible by \(2B\), **every** fibre
meeting \(G_E\) contains a lift of geometric Frobenius at an ordinary
prime \(p\nmid m\) with
\[
                        p\le L(3388+c,m).                         \tag{6}
\]
The other fibres contain no ordinary lifts at \(p\nmid m\). The bit row of the
recovery theorem follows.

At \(p\nmid m\) we have \(\tau(\mathrm{Frob}_p)=a_p/p\).
[Bogomolov–Zarhin, §1.1 and Lemma 1.4](https://arxiv.org/pdf/0902.1548#page=3)
give
\[
 b_p=0\ \Longleftrightarrow\ p\mid a_p
        \ \Longleftrightarrow\ P(\tau(\mathrm{Frob}_p))=0 .
\]
The sign of their first coefficient is \(-a_p\).
Off \(G_E\), [trace support](#the-field-from-the-transcendental-trace)
gives \(\chi=0\). The remaining divisor trace is an integer of
absolute value at most \(r\), so \(P(\tau)=0\) there.

Inside \(G_E\), if \(\tau\) were finite-valued on a nonempty open
coset, continuity and local constancy of the divisor trace would give
a smaller open coset of constant \(\chi\). The lemma makes this
constant zero, contradicting (2) and its closure assertion. This proves
the closure claim. Equivalently, on the algebraic monodromy of twisted
second cohomology the components where \(P(\tau)\) vanishes identically
are exactly those acting nontrivially on \(E\). Indeed conjugation
on \(E\otimes\mathbf Q_2\) has finite image, hence is constant on
each component, and the Galois points are dense on each component.

Take \(D\) to be the conjugacy class of the fibre label. If the fibre
meets \(G_E\), their intersection is open and nonempty.
Thus the finite value test fails on \(\pi^{-1}D\) for \(f=\tau\),
\(S=[-22,22]\cap\mathbf Z\). We can take \(s=6\) since \(64>44\),
giving \(7\cdot22^2=3388\). The failing prime is ordinary, and
conjugating its lift gives the specified label. Conversely \(G_E\)
is normal, so the other fibres cannot contain such a lift.

Any open coset is a union of such fibres after taking the normal core
and enlarging \(m\) for ramification. The bound is uniform in \(X\)
given \(m,c\). Dependence on the quotient cannot simply be dropped.
Even the composita of \(E\) with the \(2\)-power cyclotomic fields
have unboundedly many classes over the identity of \(\operatorname{Gal}(E/\mathbf Q)\),
distinguished by the cyclotomic projection.

For reconstruction use the [field enumeration](#effective-enumeration)
through degree 21 with \(m=2B\). It includes \(E\) since \(r\ge1\)
and \([E:\mathbf Q]\mid 22-r\). For each Galois candidate \(F\) apply
(6) to its Galois group with \(c=5\). The observed ordinary primes all
split completely in \(F\) if and only if the image of \(G_E\) there
is trivial, equivalently \(F\subseteq E\). Thus the survivor of greatest
degree is uniquely \(E\), ignoring duplicates. No divisor trace or
Picard rank is needed.

### Density within splitting classes

**Corollary (Ordinary density).**

For any finite quotient \(\pi\) as in (6) and union \(D\) of classes,
the ordinary primes with Frobenius in \(D\) have natural density
\[
                   \frac{\#(D\cap\pi(G_E))}{[E:\mathbf Q]\cdot\#\pi(G_E)} .
\]
In particular the density over \(\mathbf Q\) is \(1/[E:\mathbf Q]\).

It suffices to show that the nonordinary primes splitting in \(E\)
have density zero. On the compact image \(\Gamma\) of \(G_E\) on
\(H\otimes\mathbf Z_2\) the closed locus \(P(\tau)=0\) has Haar
measure zero. Here is a direct argument. Otherwise choose an
irreducible algebraic subvariety of this locus over
\(\overline{\mathbf Q}_2\) of least dimension having positive measure
on \(\Gamma\). Distinct left translates by \(\Gamma\) meet in smaller
dimension inside each translate, hence in measure zero by translation
back and minimality. Only finitely many distinct translates are
possible in a probability space. Its stabilizer is closed (preserving
the subvariety is a closed condition) and of finite index, hence open.
Translating any point of the intersection with \(\Gamma\) by this
stabilizer gives an open coset in the zero locus, a contradiction.

Apply [finite Chebotarev, Lenstra, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
to the joint quotient on \(E\) and \(H/2^jH\). The densities of the
conditions of splitting in \(E\) and \(P(\tau)\equiv0\bmod 2^j\)
decrease to zero by continuity of Haar measure from above. This bounds
the exceptional set in upper density. For the remaining splitting
condition apply finite Chebotarev to the joint quotient on \(E\)
and \(J\). Its kernel over \(\operatorname{Gal}(E/\mathbf Q)\)
identifies with \(\pi(G_E)\), proving the formula.

Compare [Sawin, Theorem 1](https://arxiv.org/abs/1506.04784v2)
for the constant-trace component method on abelian surfaces.
[Can–Lin, Theorem 1.1 and Corollary 1.2](https://arxiv.org/pdf/2609.34093#page=2)
prove density one for \(\mu\)-ordinary reduction and deduce the ordinary
density over a number field \(L_0\) for non-CM surfaces with
\(E/\mathbf Q\) abelian, connectedness field contained in \(E L_0\)
and, for totally real \(E\), even \(\dim_E T_{\mathbf Q}\).
They report a more general unpublished result of Sawin, which we do
not use. Here the base is
\(\mathbf Q\) and the question is ordinary reduction. The argument
does not determine the generic Newton polygon at nonsplit primes.

## Counts modulo the residue characteristic

**Theorem (Residue recovery and transcendental rigidity).**

For two such surfaces with a common exclusion bound \(B\), the
following are equivalent.

1. Their counts agree modulo \(p\) for \(p\nmid 2B\) through
   \(L(7744,2B)\).
2. Their twisted transcendental representations are isomorphic as
   \(G_{\mathbf Q}\)-modules over \(\mathbf Q_\ell\) for every \(\ell\).
3. Their counts agree modulo \(p\) at every common good prime.

From the finite data alone one can compute all further residues
outside \(2B\), the rank \(r\) and the field \(E\).

To pass from the first condition to the second, put \(f=\tau_X-\tau_Y\). At each tested Frobenius
the difference lies in
\(S=[-44,44]\cap\mathbf Z\) by divisibility and the Weil bounds.
Apply the finite value test with two blocks of size 22, trivial \(J\)
and \(s=7\) since \(128>88\). This gives \(8\cdot 2\cdot22^2=7744\).
Now \(f\) takes values in \(S\) everywhere. Subtract the difference
of the divisor characters. The resulting difference of transcendental
traces is continuous and finite-valued, hence locally constant.
By the locally constant trace lemma it vanishes on **every** open coset of constancy.
Thus the transcendental traces agree on every component. Semisimplicity and Brauer–Nesbitt give an isomorphism at two, in
particular equal ranks. At every \(p\nmid 2B\ell\) the same equality
holds at \(\ell\), since both total traces and divisor traces there are
rational and independent of \(\ell\). Finite Chebotarev and continuity
give equality everywhere, hence an isomorphism at \(\ell\) as well. Conversely at
each common good \(p\) choose \(\ell\ne p\). Only the integral divisor
traces can differ, which proves the third condition. It implies the first immediately.

### Computing the rank

To compute the residue at a further \(q\nmid 2B\), take \(j\ge7\)
with \(2^j>88q\). Enumerate representations into
\(\operatorname{GL}_{22}(\mathbf Z/2^j)\) unramified outside \(2B\)
as in [effective enumeration](#effective-enumeration). At each input
prime require the trace times \(p\) to be congruent modulo \(2^j\)
to an integer \(z_p\in[-22p,22p]\) with
\(z_p\equiv n_p-1\bmod p\). At \(q\) require only the analogous
size condition, retaining the representative \(z_q\). The genuine
representation survives.

For any two survivors the input trace differences belong to \(S\)
in \(\mathbf Z/2^j\), using the chosen representatives at each prime.
The finite value test works at this very depth. Thus at \(q\)
\[
                 z_q-z'_q\equiv kq\pmod{2^j},\qquad |k|\le44.
\]
The two sides differ by at most \(88q\), so equality holds in
\(\mathbf Z\). All survivors give the same answer \(1+z_q\bmod q\).
This use of finite depth avoids assuming that an arbitrary lift of
the input residues to exact counts is geometrically realizable.

Now [enumerate presentations](#recovering-the-divisor-character)
\((Y,b)\), comparing residues outside \(2Bb\) through \(L(7744,2Bb)\).
The previous step supplies all extra queries. A presentation of \(X\)
eventually occurs. On the first match the equivalence above applies
with \(Bb\) in place of \(B\). Compute the rank on \(Y\) by
Poonen–Testa–van Luijk, Theorem 8.38. The original residues already
give the ordinarity bits through (6) for the candidate fields,
so they separately give \(E\).

### What residues forget

**Proposition (Different divisor characters).**

Even all odd-prime residues can leave the rational divisor module
undetermined. Take
\[
  C:y^2=x^3+x,\qquad C':y^2=x^3-4x .
\]
They are 2-isogenous over \(\mathbf Q\) by
\((x,y)\mapsto(x+1/x,y(1-1/x^2))\), by substitution and the quadratic
equation for \(x\). Both have good reduction away from two.
Compare the Kummer surfaces of \(C'\times C'\) and \(C'\times C\).
As in the [blowup calculation](#two-different-lattices), the product
parts agree by isogeny, including their rational divisor spaces.
The exceptional summands of twisted cohomology are permutation
modules on the sixteen geometric two-torsion points. The construction
is smooth away from two, as can be checked after étale base change
splitting those points. All four points of \(C'[2]\) are rational,
whereas \(C[2]\) has two rational points and a pair interchanged
over \(\mathbf Q(i)\). The divisor traces therefore differ by 8 at
\(p\equiv3\bmod4\) and by zero at \(p\equiv1\bmod4\). The counts
differ by \(8p\) or zero, respectively.

## One large residual module

**Proposition (Residual recovery).**

There is a second algorithm under the
[uniform semisimplicity and lifting theorem, (1)](K3_FREY_MAZUR.md#inputs-and-cutoff).
Take \(D=3^{484}\) and fix any prime \(\ell>\max(44,C(D))\).
For \(V=H/\ell H\) with image \(\Gamma\), compute
\[
 \begin{split}
 W_0&=\{v\in V:|\Gamma v|\le D\},\\
 A_0&=\{a\in\operatorname{End}(V):|\Gamma\cdot a|\le D\},
            \qquad \gamma\cdot a=\gamma a\gamma^{-1},\\
 I_0&=\{a\in A_0:aW_0=0\}.
 \end{split}                                                     \tag{3}
\]
Then \(W_0=N/\ell N\), \(A_0=\operatorname{End}_{\rm Hdg}(H)/\ell\)
and \(E\) is the fixed field of the kernel of conjugation on \(I_0\).
These sets are automatically vector spaces.

Under Dedekind ERH, to obtain \(V\) directly use the counts away from \(2\ell B\) through
\[
     U(\ell^{968},2\ell B)\ll_\ell \log^2(2B)                     \tag{4}
\]
with \(U\) from the [ERH prime lemma](K3_SMALL_PRIMES.md#a-class-outside-a-prescribed-set).
Unconditionally use \(L(h,2\ell B)\) with \(h=\lceil\log_2(\ell^{968})\rceil\)
instead. If only (1) is supplied, compute those traces by finite-level
comparison. Enumerate semisimple
representations into \(\operatorname{GL}_{22}(\mathbf F_\ell)\)
unramified outside \(2\ell B\), testing the traces \(a_p/p\bmod\ell\).
Semisimplicity is a finite submodule and complement test. The true
module is semisimple by hypothesis. For any **pair** of survivors
the compositum of their kernel fields has degree at most \(\ell^{968}\),
so the corresponding prime cutoff gives equality of traces everywhere.
On the image of the group algebra
on their direct sum over \(\overline{\mathbf F}_\ell\), diagonal matrix
units read off multiplicities modulo \(\ell\), hence exactly since they
are at most 22. Semisimplicity persists over this extension since the
base is perfect. The resulting isomorphism descends by the nonzero
determinant polynomial on the intertwiner space, of degree \(22<\ell\).
This is the [Frobenius recognition argument](K3_FREY_MAZUR.md#recognition-by-frobenius).
Keep one survivor with its defining Galois field.

Let \(L=\operatorname{End}_{\rm Hdg}(H)\). Both \(N\) and \(L\) are
saturated in their ambient integral modules. The kernel of the action
on \(H/3H\) has index at most \(D\) and fixes \(N,L\) pointwise.
Indeed their actions are finite and trivial modulo three on this
kernel, by saturation and simultaneous comparison. The first
congruence subgroup at three is torsion-free, by the binomial expansion.
Consequently \(N/\ell N\subseteq W_0,\ L/\ell L\subseteq A_0\).

Conversely the stabilizer of an element of either set cuts out a
field of degree at most \(D\), possibly nonnormal. Over that field
the lifting theorem with \(Y=X\) lifts every invariant residual
endomorphism to an integral Hodge endomorphism. This gives the equality
for \(A_0\). To handle a vector \(v\in W_0\), take a primitive class
\(h\) along a ray of an ample line bundle over \(\mathbf Q\), fixed over \(\mathbf Q\). Its reduction
is nonzero by primitivity. By semisimplicity there is an invariant
functional \(\lambda\) on \(V\) with \(\lambda(\bar h)=1\), obtained by
splitting off its line. Lift \(x\mapsto\lambda(x)v\) over the stabilizer
field of \(v\). Evaluating the lift at \(h\) gives a divisor class by
Lefschetz \((1,1)\), reducing to \(v\). This proves the equality for
\(W_0\) without dividing by the ample square or needing \(h\) as input.
In particular \(r=\dim W_0\), equivalently the maximum of
\(\dim V^J\) over \(J\le\Gamma\) of index at most \(D\), since a single
such subgroup fixes all of \(N/\ell N\).

Finally \(L_{\mathbf Q}=\operatorname{End}(N_{\mathbf Q})\times E\),
as Hodge maps preserve both summands. Let \(I\) be the saturated
sublattice killing \(N\), so \(I_{\mathbf Q}=E\). Then \(I/\ell I\)
injects into \(I_0\). Restriction \(A_0\to\operatorname{End}(W_0)\)
is onto. Over the level-three field the module is semisimple and
\(W_0\) trivial, so any endomorphism of \(W_0\) extends by zero on
a stable complement and belongs to \(A_0\). Comparing dimensions now
gives \(I_0=I/\ell I\). Reduction at the odd prime \(\ell\) is injective
on the finite image of conjugation on \(I\), by the same congruence
argument. Its kernel is \(G_E\) by the holomorphic-line
calculation. Compute the fixed subfield in the retained Galois field.
The finite algebra alone would forget this Galois action.

The action on \(W_0\) likewise detects the kernel on \(N\). Each
integral trace on \(N\) lies in \([-r,r]\) by finite order, so its
residue determines it. This recovers the rational character for the
next construction.

## An explicit list with Galois action

**Corollary (Equivariant lattice list).**

Assume also the [uniform Picard discriminant estimate (1)](UNIFORM_K3_BRAUER.md).
Write \(\Pi\) for the recovered finite quotient acting faithfully on
\(N\), \(g=|\Pi|\le3^{r^2}\) by reduction at three. Put
\[
 P=512^r R_{\rm Br}(1),\qquad R=(4r)^rP ,
\]
where \(R_{\rm Br}(1)\) is \(R\) of that estimate at ground-field degree
one, using the dimension-1024 endomorphism input. A list containing
the geometric lattice with its \(\Pi\)-action has size at most
\[
        (2R^2+1)^{r(r+1)/2+(g-1)r^2}\,R^{2r^2}.                   \tag{5}
\]
It may contain repetitions and lattices with no realizing surface.

Indeed \(|\det N|\le P\), and \(N\) has signature \((1,r-1)\).
Use a \(\Pi\)-fixed positive real unit vector \(x\) on the ample sheet
and the positive metric
\(\|v\|_x^2=2(x,v)^2-v^2\). Its covolume is \(\sqrt{|\det N|}\)
and \(|(v,w)|\le\|v\|_x\|w\|_x\), by sign reversal on \(x^\perp\).
We can arrange minimum length at least one while keeping \(x\) fixed
by the group. In fact any shorter primitive vector is null by integrality.
Choose its sign so that \((x,e)>0\). Two such vectors must be proportional,
since independent null vectors have nonzero integral pairing, so \(e\)
is fixed. Put \(c=(x,e),\ f=(x-e/(2c))/c\). Then \(f\) is fixed and
null, \((e,f)=1\). Replace \(x\) by \((e+f)/\sqrt2\). Now \(e\) has
length one, every independent integral null vector has length at least
one by pairing with \(e\), and the same holds for non-null vectors by
integrality. Only a positive vector is needed after this move.

Take independent \(v_1,\ldots,v_r\) of lengths at most \(R\) by the
[Euclidean estimate](#effective-enumeration). Enumerate symmetric Gram
matrices and, for each nonidentity \(\gamma\in\Pi\), matrices of the
pairings \((v_i,\gamma v_j)\), all integral with entries of magnitude
at most \(R^2\). The metric is group invariant. Retain the required
signature and solve for the rational action matrices by inverting the
Gram matrix. Test the group law, isometry condition and recovered
character. The lattice \(N_0\) generated by the \(v_i\) need not be
stable. Its discriminant is at most \(R^{2r}\) by Hadamard in the
positive metric, which has the same absolute determinant.
Every possible \(N\) lies between \(N_0\) and its dual. Enumerate
subgroups of the discriminant group by ordered \(r\)-tuples, since
their inverse images are free of rank \(r\). Retain even integral
inverse images of discriminant at most \(P\) preserved by the action.
This gives (5) with exact rational and integer operations.

## Two different lattices

**Proposition (Failure of uniqueness).**

Already at \(B=6\) there are two rank-19 K3 surfaces over \(\mathbf Q\)
with matching counts at every prime outside \(B\), even over all finite
extensions, and distinct rational Picard determinant classes.

Take
\[
 A:y^2=x(x-1)(x-4),\qquad A':y^2=x(x+1)(x+9).
\]
The map \(X=y^2/x^2,\ Y=y(1-4/x^2)\) gives the rational 2-isogeny
\(A\to A'\). Indeed \(X=x-5+4/x\) and \(Y^2=X((X+5)^2-16)\).
It extends to the smooth curves, sends the origin to the origin and
has degree two from the quadratic equation for \(x\) and recovery of
\(y\) (the two choices are exchanged by
\((x,y)\mapsto(4/x,-4y/x^2)\)). Both curves have full rational two-torsion and
good reduction away from six.

For completeness \(A\) has geometric endomorphism rank one. At 5 and
13 the nonzero square values of the cubic occur respectively at
\(2,3\) and \(2,7,8,9,11,12\), giving traces \(-2,-2\).
At either prime the Frobenius eigenvalue ratio is not a root of unity,
since its sum with its reciprocal is \(4/p-2\), a nonintegral rational.
On the rational 3-adic Tate module the centralizer of every positive
power therefore equals that of Frobenius. The latter fields are
\(\mathbf Q_3(\sqrt{-1})\) and \(\mathbf Q_3(\sqrt{-3})\), respectively
unramified and ramified, by the two quadratic polynomials. Every
geometric endomorphism commutes with some power at each place, as
it is defined over a finite extension. The endomorphism algebra tensored
with \(\mathbf Q_3\) injects into both centralizers by comparison with
the action on integral homology of the complex torus. Thus it has
dimension one.

Take the Kummer surfaces of \(A\times A\) and \(A\times A'\).
In the [blowup and quotient construction, Skorobogatov–Zarhin, §2](https://arxiv.org/pdf/1612.05993#page=4),
blow up the sixteen two-torsion sections and divide by negation.
It works smoothly away from six. Locally at a section take parameters
anti-invariant under negation by subtracting their transforms and
dividing by two. In a blowup chart the action negates one parameter
and fixes the ratio, so the quotient is smooth. Pullback on rational
second cohomology is injective by push-pull and an isomorphism by
dimension \(6+16=22\). The products have isomorphic rational étale
cohomology by isogeny, and all exceptional classes match. Smooth proper
base change and the trace formula give the asserted equalities.

On either product the two factors and the graph of the identity or
2-isogeny form a rational divisor basis. Indeed the cross term in Künneth
has Hodge classes identified via the elliptic polarization with rational
Hodge maps between first cohomologies. These are rational homomorphisms
of the complex tori by clearing denominators on their lattices, and
have dimension one by the isogeny and the preceding computation.
The three curves have square zero by translation and pairwise intersections
\(1,d,1\), where \(d=1,2\) respectively, so their Gram determinant is
\(2d\). Blowing up adds sixteen orthogonal negative units. Pullback from
the Kummer surface identifies the rational divisor spaces by Lefschetz
\((1,1)\) and multiplies the form by two. Thus the Kummer Picard
determinants have square classes \([2d/2^{19}]=[d]\), as claimed.

## Scope of review

The polynomial cutoffs use Kadiri–Wong. Only the smaller logarithmic
cutoffs use the [Dedekind zeta input](K3_SMALL_PRIMES.md#a-class-outside-a-prescribed-set).
The residual alternative and lattice bound import their respective
uniform arithmetic results separately. The Kummer examples use neither
uniformity nor ERH. These are written arguments. Independent review is
due for the two prime cutoffs, the coset span at finite depth, the
absolute Hodge action, ordinary support and density, the variable
exclusion searches, both residual constructions and the examples.
The recovery algorithms have not been run. No external formal
development was replayed and no priority claim is made.
