# Slice ranks of mod 2 Hecke algebras

For a finite commutative algebra \(A\) over a field \(k\) and a functional
\(\lambda\in A^*\), the *slice* is the symmetric bilinear form
\(B_\lambda(x,y)=\lambda(xy)\). Over a finite field the *slice profile* of \(A\)
counts the functionals by \(\operatorname{rank}B_\lambda\). This note records
what slices say about the non-Gorenstein local factors of mod 2 Hecke algebras
in the database of Kilford and Wiese.

The lead result is a pair. At each of the levels 4481 and 11321 the weight 2
Hecke algebra mod 2 has exactly one non-Gorenstein local factor with residue
field \(\mathbb F_2\). This is computed here from modular symbols and agrees
with the database. The two factors have the same dimension 8, embedding dimension 4,
nilpotency order 2, socle dimension 3 and Hilbert function \((1,4,3)\). For a
functional \(\mu=(x,y,z)\) on \(\mathfrak m^2\) the form \(\mu(vw)\) on
\(\mathfrak m/\mathfrak m^2\) has determinant \(x^2z^2\) at level 4481 and
\(y^4\) at level 11321. In the projective plane of \(\mu\) the reduced locus of
degenerate forms is two lines in the first case and one line in the second. So
the two factors are not isomorphic over the algebraic closure of
\(\mathbb F_2\). Their slice profiles differ as well.

The local equations from the two cubic fields recover both multiplication
laws in fixed Hecke coordinates. Their linear multiples kill all cubics, so
the identification follows from the first-order check and dimension eight.
A separate blind test at 5447 recovered the exact quadratic truncation.
A subsequent [full presentation at 5447](#full-reconstruction-at-5447)
recovers the algebra in named operators and yields all quadratic twist
gradings there under the stated arithmetic inputs. At 5447 only the
quadratic truncation was predicted
blind. At [8759](#blind-full-reconstruction-at-8759) the full presentation
and dimension were fixed before modular symbols. All 256 basis products
agree. A [transfer criterion](#transferring-the-presentation) explains
the common presentation and reduces sharpness to two odd-operator products.
[Explicit norm counts](#an-arithmetic-lower-bound-from-norm-counts) now
separate those products and prove the lower bound of 16 at both levels
without modular symbols. The upper bound retains its arithmetic hypotheses.

For a [two-prime family](#completeness-for-a-two-prime-family) the
local equations give the **entire block** from field hypotheses alone.
A derivation from diamond operators and a multiplicity theorem force
the lower bound without a measured dimension. A [blind test at 6167](#blind-comparison-at-6167)
predicted a third multiplication law with the same \((1,4,3)\) and
socle dimension 3 as the opening pair. Its largest slice rank is 4.
Fresh modular symbols confirm all 64 products and the full profile.

The [general theorem](HECKE_GENUS_AND_SLICES.md) now treats any number
of level primes for negative discriminant. The quadratic class group's
4-rank counts the twist directions without independent square-zero
coordinates. When it vanishes, the same cubic unit and odd class number
conditions give the full presentation. In addition the geometric
maximum slice rank scales exactly under free extensions with complete
intersection fibre.

Beyond the pair, slices give the following for the 153 database tables with
residue field \(\mathbb F_2\).

- The rank of a slice is the length of a Gorenstein quotient. The profile is
  determined by the linear system of forms \(\mu(xy)\) on the maximal ideal,
  for \(\mu\) a functional on its square.
- The largest slice rank equals the bound given by the socle for 131 tables.
  For the other 22 it is smaller by 2, 4 or 6, and a square-zero ideal gives
  the exact value.
- The square-zero ideals of that size form families. For all 22 tables they
  are the isotropic subspaces of half dimension in an explicit quotient, over
  every extension field. For 21 tables this gives the family and its size
  over every finite field of characteristic 2. For level 3431 only the number
  of members over \(\mathbb F_2\) is known.
- Each factor belongs to a cubic field \(K_3\) of discriminant \(\pm N\). On
  all 153 tables the embedding dimension is the number of primes of \(N\) plus
  the dimension of the 2-Selmer group of \(K_3\). At the 13 composite levels
  the deficit has an arithmetic cause, verified at those levels: quadratic
  twists by the characters of conductor dividing \(N\) grade the factor, some
  \(T_p\) is a unit of odd degree, the factor is then free of rank
  \(2^{\omega(N)-1}\) over its even part, and this caps the slice rank at
  exactly the observed value. If the gradings exist in general, every
  non-Gorenstein factor of this kind at a composite level is deficient. At a
  prime level no \(T_p\) is a unit of
  odd degree, and the nine deficient prime levels are not explained.
  Predictions from these statements were tested at four levels outside the
  database. Three came out as predicted in every respect. At the fourth,
  7223, the prediction that the factor attains the type bound was wrong: its
  deficit is 6, because its even part is itself deficient. From that example
  a second prediction was written down for the 13 further composite levels
  at which \(T_2\) and the \(U_\ell\) have even degree: the even part is
  deficient. It was tested at two of them, 13823 and 14351, and held at both,
  with deficit 6 for the factor each time.
- On the Galois side, quadratic twists grade a deformation ring modulo 2 and
  act on it modulo 4, and the condition of unipotent inertia at a prime of
  \(N\) is compatible with both. This explains why the twists act on these
  factors, and on the stored blocks a twist grades a block exactly when the
  representation is ramified at the primes of its conductor. The embedding
  dimension is at most \(\omega(N)+\dim\operatorname{Sel}_2(K_3)\), by a proof
  from quoted standard facts, and the cotangent space of the algebra
  generated by the \(T_p\) with \(p\nmid2N\) is described by residue symbols
  in \(K_3\); the description was tested at 21 levels and held. For \(D<0\)
  theta series of weight one give a quotient of the factor on which the
  gradings exist by genus theory, and \(e\ge\omega(N)\); the quotient was
  found in the stored blocks at all 18 recomputed levels with \(D<0\). For
  the even characters \(\chi_d\), \(d\equiv1\bmod4\), the grading is proved
  from quoted standard facts, under a condition on elliptic points: the forms
  of level \(N\) with character \(\chi_d\) are the forms without character
  modulo 2, and the twist is an automorphism of their Hecke algebra. For
  \(D<0\) these characters suffice: a factor at a composite level is free of
  rank \(2^{\omega(N)-1}\) over an even part, and it is deficient whenever it
  is not Gorenstein. The proofs were not reviewed. The conjecture on the
  gradings remains open in general for odd characters, and the conjecture on the
  embedding dimension remains open.

The slice calculations are checked by
[check_slice_profiles.py](hecke-slice-profiles/check_slice_profiles.py), which
uses the Python standard library and the files in
[hecke-slice-profiles/data](hecke-slice-profiles/data). The arithmetic checks use
[check_arithmetic_fingerprints.py](hecke-slice-profiles/check_arithmetic_fingerprints.py) and
[check_reconstruction.py](hecke-slice-profiles/replay/check_reconstruction.py).
The tables at levels 431, 503, 2089, 4481 and 11321 were recomputed in this
repository from PARI modular symbols, without the database, by the scripts in
[hecke-slice-profiles/replay](hecke-slice-profiles/replay). A second script
recomputed the factors at 21 levels with named Hecke operators: 431, 503,
2089, 4481, the 13 composite database levels and four levels outside the
database. At the composite database levels the recomputed factor agrees with
the table in dimension, Hilbert function and largest slice rank, and no
isomorphism was sought. For the 135 tables at other levels the database is the
only source, and its decoding was not repeated here. The last section lists
what was run where.

## Two algebras with Hilbert function (1,4,3)

For a local algebra with maximal ideal \(\mathfrak m\) and a functional \(\mu\)
on \(\mathfrak m^2\), write \(G_\mu(v,w)=\mu(vw)\). When \(\mathfrak m^3=0\) it
is a symmetric form on \(\mathfrak m/\mathfrak m^2\).

Over any field \(k\) let \(\mathsf A\) and \(\mathsf B\) have basis
\(1,a,b,c,d,w_1,w_2,w_3\), with \(\mathfrak m^3=0\) and the following products
of generators, all others being zero.

| Algebra | Nonzero products |
|---|---|
| \(\mathsf A\) | \(a^2=c^2=w_2\), \(ad=w_3\), \(bc=w_1\) |
| \(\mathsf B\) | \(a^2=bd=w_1\), \(ab=cd=w_2\), \(ad=w_3\) |

**Theorem (Two nets of forms).**
Both algebras have dimension 8, embedding dimension 4, nilpotency order 2,
socle \(\mathfrak m^2\) of dimension 3 and Hilbert function \((1,4,3)\). For
\(\mu=xw_1^*+yw_2^*+zw_3^*\),

\[
  \det G_\mu=x^2z^2\ \text{for }\mathsf A,\qquad \det G_\mu=y^4\ \text{for }\mathsf B .
\]

In the projective plane of \(\mu\) the reduced locus \(\det G_\mu=0\) is the
pair of lines \(xz=0\) for \(\mathsf A\) and the single line \(y=0\) for
\(\mathsf B\). Hence \(\mathsf A_K\not\cong\mathsf B_K\) for every field \(K\),
algebraically closed fields included. Over \(\mathbb F_q\) the numbers of
nonzero \(\mu\) with \(G_\mu\) of rank \(4,3,2\) are
\(q(q-1)^2,\ 2(q-1)^2,\ 3(q-1)\) for \(\mathsf A\) and
\(q^2(q-1),\ q(q-1),\ q-1\) for \(\mathsf B\). Over \(\mathbb F_2\) the slice
profiles, for ranks 0 to 8, are

\[
  1,1,30,0,96,64,64,0,0\qquad\text{and}\qquad 1,1,30,0,32,64,128,0,0 .
\]

In characteristic 2 each algebra has a hyperplane of \(v\in\mathfrak m/\mathfrak m^2\)
with \(v^2=0\), so the squaring map does not separate them.

*Proof.* In the basis \(a,b,c,d\) the Gram matrices are

\[
  \begin{pmatrix}y&0&0&z\\0&0&x&0\\0&x&y&0\\z&0&0&0\end{pmatrix},\qquad
  \begin{pmatrix}x&y&0&z\\y&0&0&x\\0&0&0&y\\z&x&y&0\end{pmatrix}.
\]

The first is the sum of the blocks on \(\{a,d\}\) and \(\{b,c\}\), with
determinants \(-z^2\) and \(-x^2\). Expanding the second along its third row
gives \(y\cdot y^3\). An isomorphism induces linear bijections of
\(\mathfrak m/\mathfrak m^2\) and of \((\mathfrak m^2)^*\) that carry one
determinant to a nonzero multiple of the other, so it induces a projective
linear map between the two zero loci. Over the algebraic closure one locus has
two components and the other has one. The ranks on the zero sets are read from
the matrices, the socle from the products with \(a,b,c,d\), and the profiles
from the reduction theorem in the section on slices below. In
characteristic 2, \(v^2=(\alpha^2+\gamma^2)w_2\) in \(\mathsf A\) and
\(v^2=\alpha^2w_1\) in \(\mathsf B\) for \(v=\alpha a+\beta b+\gamma c+\delta d\). ∎

A third algebra \(\mathsf C\) with the same invariants is
\(k[u_1,u_2,u_3]/(u)^2\otimes k[\tau]/(\tau^2)\). Every nonzero \(G_\mu\) has
rank 2, and the profile over \(\mathbb F_2\) is \(1,1,30,0,224,0,0,0,0\).

The profile is a point count and does not refine the Hilbert function:
\(\mathbb F_2[x,y]/(x^2,\mathfrak m^3)\) and \(\mathbb F_2[x,y]/(xy,y^2,x^4)\)
have Hilbert functions \((1,2,2)\) and \((1,2,1,1)\) and the same profile
\(1,1,6,8,16,0\).

## Levels 4481 and 11321

For a prime \(N\) let \(T\) be the ring generated by all Hecke operators
\(T_n\) on the weight 2 cusp forms of level \(\Gamma_0(N)\), and let \(g\) be
the dimension of that space of forms.

**Proposition (Cyclic Hecke lattices).**
Let \(S\) be a rational vector space of dimension \(g\) on which \(T\) acts
faithfully. Let \(v\in S\) and let \(L\) be the subgroup generated by the
vectors \(T_nv\) with \(n\le B\), for some \(B\ge(N+1)/6-1\). If \(L\) has rank
\(g\), then \(t\mapsto tv\) is an isomorphism of \(T\)-modules from \(T\) to
\(L\), and \(L/2L\) is the regular representation of \(T/2T\).

*Proof.* The group \(\Gamma_0(N)\) has index \(N+1\) in the modular group. By
Theorem 9.23 of Stein's *Modular Forms, a Computational Approach*
([online edition](https://wstein.org/books/modform/modform/newforms.html)),
the operators \(T_n\) with \(n\le 2(N+1)/12-N/N\) generate \(T\) as a group. So
\(L=Tv\). If \(tv=0\) then \(t\) kills \(Tv\), which spans \(S\), and \(t=0\)
because the action is faithful. ∎

The space \(S\) used here is the cuspidal part of the modular symbols of sign
\(+1\) computed by PARI/GP with `msinit(N,2,1)`. The integration pairing
between cuspidal modular symbols of sign \(+1\) and cusp forms is nondegenerate
and compatible with the Hecke operators (the theorem on that pairing in
Stein's chapter on
[general modular symbols](https://wstein.org/books/modform/modform/modular_symbols.html),
after Shokurov and Merel), so an integer polynomial in the \(T_n\) vanishes on
one space exactly when it vanishes on the other. That PARI's space carries this
Hecke action, and that `msinit` and `mshecke` are correct, is taken on trust.

The computation has three steps.

1. [hecke_vectors.gp](hecke-slice-profiles/replay/hecke_vectors.gp) takes
   \(v=(T_3-4)u\) for an integer vector \(u\) drawn with a fixed seed. The
   operator \(T_3-4\) vanishes on the Eisenstein quotient and has rank \(g\), so
   its image is \(S\). The vectors \(T_nv\) for
   \(n\le B=\lfloor(N+1)/6\rfloor+1\) are obtained from
   \(T_{pm}v=T_p(T_mv)-pT_{m/p}v\), the last term being present only when
   \(p\) divides \(m\), with \(p\) the largest prime factor of \(pm\). The
   relation holds because \(pm<N\).
2. [hecke_lattice.gp](hecke-slice-profiles/replay/hecke_lattice.gp) works with
   2-adic coordinates. The left kernel of \(T_3-4\) is spanned by a primitive
   integer functional that vanishes on \(S\), and dropping a coordinate at
   which it is odd is injective on the integer vectors of \(S\). The script
   brings the dropped vectors \(T_nv\) to Hermite normal form modulo \(2^K\)
   and requires the pivots to multiply to \(2^e\) with \(e<K\). Then
   \(2^{K-1}\mathbb Z^g\subset L+2^K\mathbb Z^g\), so
   \(2^{K-1}\mathbb Z_2^g\subset L\otimes\mathbb Z_2\) by Nakayama's lemma:
   \(L\) has rank \(g\) and the columns of the normal form are a basis of
   \(L\otimes\mathbb Z_2\). The matrices of \(T_2,T_3,\dots,T_{37}\) in this
   basis are found by solving a triangular system modulo \(2^{2K+8}\), which
   determines them modulo \(2^{K+9}\), and are reduced mod 2.
3. [ms_tables.py](hecke-slice-profiles/replay/ms_tables.py) splits \(L/2L\)
   into the joint generalized eigenspaces of the twelve operators with
   eigenvalues in \(\mathbb F_2\) and computes, on each, the algebra they
   generate.

A local factor of \(T/2T\) with residue field \(\mathbb F_2\) lies in one of
these eigenspaces. Each eigenspace is an ideal of \(T/2T\), hence a product of
local factors, and the algebra generated on it by the twelve operators consists
of scalars plus nilpotents, so it is local. When that algebra has the dimension
of the eigenspace it is the whole product, which then has one factor. This
holds for every eigenspace in the table below, so the listed blocks are exactly
the local factors of \(T/2T\) with residue field \(\mathbb F_2\).

| \(N\) | \(g\) | \(B\) | Seed | \(e\) | Blocks: dimension and Hilbert function |
|---|---|---|---|---|---|
| 431 | 36 | 73 | 1 | 1 | 4 with \((1,3)\) |
| 503 | 42 | 85 | 1 | 3 | 4 with \((1,3)\) |
| 2089 | 173 | 349 | 2 | 39 | 1; 18 with \((1,4,3,2,2,2,2,2)\) |
| 4481 | 373 | 748 | 1 | 27 | 31 with \((1,1,\dots,1)\); 8 with \((1,4,3)\) |
| 11321 | 943 | 1888 | 1 | 71 | 1; 8 with \((1,4,3)\); 6 with \((1,1,1,1,1,1)\) |

In every run \(K=256\). At level 2089 the vector with seed 1 gives vectors
\(T_nv\) of rank 172, so it has no component along one eigenform, and seed 2
was used. At each of the five levels exactly one block has socle dimension
greater than 1. It has socle dimension 3 and the Hilbert function and slice
profile of the decoded database table of that level.

**Theorem (Tables at levels 4481 and 11321).**
Three tables at level 4481 are isomorphic over \(\mathbb F_2\) to \(\mathsf A\),
and the corresponding three at level 11321 are isomorphic to \(\mathsf B\):

1. the table decoded from the database record of weight 2, characteristic 2
   and residue field \(\mathbb F_2\);
2. the table of the block of dimension 8 and socle dimension 3 in the
   modular-symbols output retained from the originating session;
3. the table of the block of dimension 8 and socle dimension 3 recomputed in
   this repository.

*Proof.* For each table
[witnesses.json](hecke-slice-profiles/data/witnesses.json) lists elements
\(a,b,c,d\). The checker forms \(w_1,w_2,w_3\) from them by the defining
products, confirms that \(1,a,b,c,d,w_1,w_2,w_3\) is a basis, and confirms that
all 64 products of basis elements are those of the presentation. As a second
test it minimises a canonical basis of the space of forms \(G_\mu\) over
\(GL_4(\mathbb F_2)\); an algebra with \(\mathfrak m^3=0\) and Hilbert function
\((1,4,3)\) is determined by the orbit of that space. ∎

**Corollary (Hecke factors at levels 4481 and 11321).**
For \(N=4481\) and for \(N=11321\) the algebra \(T/2T\) has exactly one
non-Gorenstein local factor with residue field \(\mathbb F_2\). It is
isomorphic to \(\mathsf A\) for \(N=4481\) and to \(\mathsf B\) for
\(N=11321\). Hence these two factors share dimension, embedding dimension,
nilpotency order, Gorenstein defect and Hilbert function, are not isomorphic
over any extension of \(\mathbb F_2\), the algebraic closure included, and have
different slice profiles.

*Proof.* By the proposition and the three steps above, the retained matrices
give the action of \(T_2,\dots,T_{37}\) on the regular representation of
\(T/2T\), and the blocks are its local factors with residue field
\(\mathbb F_2\). The checker confirms that every block is cyclic with an algebra
of its own dimension and that exactly one is not Gorenstein. Item 3 of the
theorem identifies it, and the theorem on \(\mathsf A\) and \(\mathsf B\) gives
the rest. ∎

The corollary depends on PARI's modular symbols and on the two cited theorems.
It does not depend on the database, on the reading of its format in the next
section, or on Magma. The database, which was computed in Magma by a different
method, gives the same two algebras by item 1, and so does the computation of
the originating session by item 2. That session used the same PARI functions
through `cypari`, with its own scripts
([msroute.py](hecke-slice-profiles/src/msroute.py),
[msA.py](hecke-slice-profiles/src/msA.py) and
[msB.py](hecke-slice-profiles/src/msB.py)) and other seeds; its tables are in
[data/modular_symbols](hecke-slice-profiles/data/modular_symbols). The agreement
of these computations is evidence, but nobody outside this project has repeated
any of them.

One shortcut fails and is kept as a warning. The Hecke algebra does not act
faithfully on integral \(+1\) cuspidal modular symbols reduced mod 2: at level
4481 that action gives an algebra of dimension 5 on the block of dimension 8
([ms_4481_symbols.json](hecke-slice-profiles/data/modular_symbols/ms_4481_symbols.json)).

Among the 153 tables seven have Hilbert function \((1,4,3)\). The checker finds
three isomorphism classes: levels 4481 and 27673 are of type \(\mathsf A\),
level 11321 is of type \(\mathsf B\), and levels 2071, 4087, 4415 and 25409 are
of type \(\mathsf C\), the tensor product of the table at level 431 with the
dual numbers. The profile separates the three classes.

## The database of Kilford and Wiese

Kilford and Wiese computed local factors of Hecke algebras over finite fields
in weight equal to the characteristic and published 384 non-Gorenstein cases,
all of Gorenstein defect 2, that is, socle dimension 3
([arXiv:math/0612317](https://arxiv.org/abs/math/0612317); the data and the
Magma package are at
[Wiese's package page](https://math.uni.lu/wiese/programs/HeckeAlgebra/)).
[records.json](hecke-slice-profiles/data/records.json) is a parsed copy of the
records made by [parse.py](hecke-slice-profiles/src/parse.py) in the
originating session. The archive itself is not kept here. Of the records, 153
have characteristic 2 and residue field \(\mathbb F_2\): 140 from the
prime-level file and 13 from the squarefree-level file.

Each record stores the algebra as relations \(\langle d,i,v\rangle\). The
reading used here was first inferred from the data and was then compared with
the package source
[old/HeckeAlgebra.mg](https://math.uni.lu/wiese/programs/HeckeAlgebra/old/HeckeAlgebra.mg)
(version of 11 September 2006), functions `HomogeneousBasis`,
`AffineAlgebraTup` and `StoreData`.

- The monomials of degree \(d\) are listed by multiplying the list of degree
  \(d-1\) by \(x_1,\dots,x_e\) in turn and keeping first occurrences. By
  induction on \(d\) this is the lexicographically descending order of exponent
  vectors: a monomial first appears from its quotient by its last variable,
  which is the earliest divisor in the previous list.
- Walking through the monomials of degree \(1,\dots,N\) in that order, a
  monomial whose image is independent of the earlier standard monomials becomes
  a standard monomial. Otherwise \(v\) holds its coordinates in the standard
  monomials found so far, and \(\langle d,i,v\rangle\) is stored unless the
  relation already follows from the stored ones and \(\mathfrak m^{N+1}=0\).
- So an unlisted monomial is either standard or a consequence of earlier
  relations, and the algebra is
  \(k[x_1,\dots,x_e]/(\text{relations},\mathfrak m^{N+1})\).
  [decode2.py](hecke-slice-profiles/src/decode2.py) decides between the two
  cases by linear algebra modulo the ideal generated so far.

The reconstruction routine in the same source file indexes \(v\) by all
unlisted monomials. That agrees with the above only when no relation was
omitted earlier, and the package routine was not run. Whether the archive was
written by this version or by the later one was not determined.

[decoded_gf2_lexdesc.json](hecke-slice-profiles/data/decoded_gf2_lexdesc.json)
holds the 153 multiplication tables. The checker confirms that each is a
commutative associative local algebra with the stored dimension, embedding
dimension, nilpotency order and socle dimension 3.

## Slices and Gorenstein quotients

Let \(A\) be a finite commutative local \(k\)-algebra with maximal ideal
\(\mathfrak m\ne0\) and residue field \(k\). Put \(n=\dim A\),
\(e=\dim\mathfrak m/\mathfrak m^2\), \(t=\dim\operatorname{soc}A\) with
\(\operatorname{soc}A=\operatorname{Ann}\mathfrak m\), and
\(s=n-1-t=\dim\mathfrak m/\operatorname{soc}A\). The algebra acts on \(A^*\) by
\((a\lambda)(x)=\lambda(ax)\).

**Proposition (Slice rank and Gorenstein quotients).**
For \(\lambda\ne0\) the radical of \(B_\lambda\) is
\(\operatorname{Ann}(\lambda)=\{x:\lambda(xA)=0\}\), the largest ideal inside
\(\ker\lambda\). The quotient \(A/\operatorname{Ann}(\lambda)\) is Gorenstein and

\[
  \operatorname{rank}B_\lambda=\dim A/\operatorname{Ann}(\lambda)=\dim A\lambda .
\]

Every Gorenstein quotient of \(A\) arises in this way. Hence the slice ranks are
the lengths of the Gorenstein quotients of \(A\), and \(A\) is Gorenstein
exactly when some slice is invertible.

*Proof.* An element \(x\) is in the radical exactly when \(\lambda(xy)=0\) for
all \(y\). This set is an ideal inside \(\ker\lambda\), and it contains every
such ideal. On \(\bar A=A/\operatorname{Ann}(\lambda)\) the form is
nondegenerate, and \(x\in\operatorname{soc}\bar A\) exactly when \(x\) is
orthogonal to the maximal ideal, so the socle has dimension one. Conversely, in
a Gorenstein quotient \(A/I\) every nonzero ideal contains the socle line. A
functional on \(A/I\) that is nonzero on that line has no nonzero ideal in its
kernel, so its pullback has annihilator \(I\). ∎

This is the usual correspondence between cyclic submodules of the dual module
and Gorenstein quotients. For a Hecke algebra the dual of the reduction mod
\(p\) is a space of cusp forms mod \(p\) under \((T,f)\mapsto a_1(Tf)\), and the
slice rank of a form is then the dimension of the Hecke module it generates.
That duality is not used below and was not checked against a source for this
note.

**Theorem (Reduction to the square of the maximal ideal).**
For \(\mu\in(\mathfrak m^2)^*\) let \(G_\mu(x,y)=\mu(xy)\) on \(\mathfrak m\); it
factors through \(\mathfrak m/\operatorname{soc}A\). If
\(\lambda|_{\mathfrak m}\ne0\) and \(\mu=\lambda|_{\mathfrak m^2}\), then

\[
  \operatorname{rank}B_\lambda=2+\operatorname{rank}G_\mu\le n-t+1 .
\]

Over \(k=\mathbb F_q\) the profile is therefore: one functional of rank 0;
\(q-1\) of rank 1; \(q(q^e-1)\) of rank 2; and \(q^{e+1}\) functionals of rank
\(r+2\) for each nonzero \(\mu\) with \(\operatorname{rank}G_\mu=r\).

*Proof.* Let \(j\) be largest with \(\lambda(\mathfrak m^j)\ne0\) and choose
\(s_0\in\mathfrak m^j\) with \(\lambda(s_0)=1\). Then
\(\lambda(s_0\mathfrak m)=0\). Write \(A=k\oplus ks_0\oplus N\) with
\(N=\ker\lambda\cap\mathfrak m\). In this decomposition the Gram matrix of
\(B_\lambda\) is the sum of \(\begin{pmatrix}\lambda(1)&1\\1&0\end{pmatrix}\) and
\(G_\mu|_N\). The element \(s_0\) lies in the radical of \(G_\mu\) on
\(\mathfrak m=ks_0\oplus N\), so \(G_\mu|_N\) and \(G_\mu\) have the same rank.
The socle is in the radical of \(G_\mu\), so that rank is at most \(s\). The
count follows: \(\lambda\) is zero, or a nonzero multiple of the residue map, or
has \(\mu=0\) and \(\lambda|_{\mathfrak m}\ne0\), or has \(\mu\ne0\), and a given
\(\mu\) has \(q\cdot q^{e}\) extensions. ∎

We call \(n-t+1\) the *type bound*.

## Square-zero ideals

Products of elements of \(\mathfrak m\) depend only on their classes modulo the
socle. A subspace \(U\subset\mathfrak m/\operatorname{soc}A\) is *square-zero*
if all products of its elements vanish. Extension fields are written \(K\), and
\(W_K=W\otimes_kK\).

**Proposition (Square-zero cap and forced elements).**
Let \(U\) be square-zero of dimension \(u\).

1. Over every extension \(K\) and for every \(\mu\),
   \(\operatorname{rank}G_\mu\le2(s-u)\).
2. Call \(U\) *tight* if some \(\mu\) over \(k\) attains \(2(s-u)\). Then the
   largest rank of \(G_\mu\) is \(2(s-u)\) over every \(K\), the square-zero
   subspaces of dimension \(u\) over \(K\) are exactly the tight ones, and the
   preimage in \(\mathfrak m_K\) of each is an ideal, a *tight ideal*.
3. Every tight ideal over \(K\) contains the socle and the kernel of every
   \(G_\mu\) of rank \(2(s-u)\).
4. Let \(k\) be perfect of characteristic 2 and \(J\subset\mathfrak m\) a
   square-zero ideal with \(J_K\) inside every tight ideal over every \(K\).
   Then \(X=\{x\in\mathfrak m:x^2=0,\ xJ=0\}\) is an ideal,
   \(\{x\in\mathfrak m_K:x^2=0,\ xJ=0\}=X_K\), and the tight ideals over \(K\)
   correspond to the subspaces of \((X/J)_K\) of dimension
   \(d=\dim(\text{tight ideal})-\dim J\) on which all products vanish.
5. In (4), every \(x\in X\) with \(xX=0\) lies in every tight ideal over every
   \(K\). If a slice restricted to \(X/J\) has rank \(2(y-d)\) with
   \(y=\dim X/J\), its radical does too. In both cases the elements added to
   \(J\) form an ideal.

*Proof.* In a basis adapted to \(U\) the Gram matrix of \(G_\mu\) on
\(\mathfrak m/\operatorname{soc}A\) has a zero block of size \(u\), which gives
(1). For (2), the cap from \(U\) holds over \(K\) and is attained over \(k\). If
\(I\) is the preimage of a square-zero subspace of dimension \(u\) then \(AI\)
is square-zero and contains \(I\). A strictly larger image would give a cap
below the rank attained, so \(AI=I\). The same argument shows that a tight
ideal is a maximal square-zero subspace. For (3), if \(R\) is the radical of a
form of rank \(2(s-u)\), then \(U+R\) is totally isotropic and the cap forces
\(R\subset U\).

For (4), squaring is additive, so \(X\) is a subspace, and it is stable under
multiplication. Choose a basis \(b_i\) of \(\{x:xJ=0\}\) whose first \(r\)
members span \(X\). The squares \(b_i^2\), \(i>r\), are independent: a relation
\(\sum a_ib_i^2=0\) is \((\sum\sqrt{a_i}\,b_i)^2=0\). So
\((\sum c_ib_i)^2=\sum_{i>r}c_i^2b_i^2\) vanishes over \(K\) only if \(c_i=0\)
for \(i>r\). A tight ideal contains \(J_K\) and is square-zero, so it lies in
\(X_K\). Conversely a subspace between \(J_K\) and \(X_K\) is square-zero
exactly when products vanish on its image, because \(JX=0\) and squares vanish
on \(X_K\). By (2) those of the right dimension are the tight ideals.

For (5), if \(xX=0\) and \(I\) is tight over \(K\), then \(I+Kx\) is square-zero
and maximality gives \(x\in I\). The image of \(I\) in \((X/J)_K\) is totally
isotropic of dimension \(d\) for every slice. If a slice has rank \(2(y-d)\)
with radical \(R\), a totally isotropic subspace together with \(R\) has
dimension at most \(d\), so \(R\) lies in the image of \(I\). The elements with
\(xX=0\), and the preimage \(\{x\in X:\lambda(xX)=0\}\) of the radical, are
stable under multiplication because \(X\) is. ∎

**Proposition (Free modules of rank two).**
Let \(K\) be a field, \(R=K[\tau]/(\tau^k)\), \(V\) a free \(R\)-module of rank
2, and \(B\) a \(K\)-bilinear form on \(V\) with \(B(\tau x,y)=B(x,\tau y)\) and
\(B(\tau^ix,x)=0\) for all \(x\in V\) and \(i\ge0\). Then \(B\) vanishes on
every \(R\)-submodule of \(V\) of length \(k\). For \(K=\mathbb F_q\) there are
\((q^{k+1}-1)/(q-1)\) such submodules.

*Proof.* Put \(\beta(x,y)=\sum_{i=0}^{k-1}B(\tau^{k-1-i}x,y)\,\tau^i\in R\). The
first hypothesis and \(\tau^k=0\) make \(\beta\) bilinear over \(R\), and the
second gives \(\beta(x,x)=0\). An alternating \(R\)-bilinear form on a free
module of rank 2 is \(c\cdot\det\) for some \(c\in R\). Let \(N\) be a submodule
of length \(k\). By the elementary divisor theorem, applied to the preimage of
\(N\) in \(K[\tau]^2\), there is a basis \(e_1,e_2\) of \(V\) with
\(N=\tau^ae_1R+\tau^be_2R\), and \(a+b\) is the length of \(V/N\), which is
\(k\). So \(\det\) maps \(N\times N\) into \(\tau^{a+b}R=0\), and \(B(x,y)\), the
coefficient of \(\tau^{k-1}\) in \(\beta(x,y)\), vanishes on \(N\). The
submodules of length \(k\) are the images of the sublattices of \(K[[\tau]]^2\)
of colength \(k\). Each has a unique basis \((\tau^a,f),(0,\tau^b)\) with
\(a+b=k\) and \(\deg f<b\), which gives \(\sum_{b=0}^kq^b\). ∎

A form \(\omega\) is *alternating* if \(\omega(x,x)=0\) for all \(x\).

**Proposition (Lagrangians of a space of forms).**
Let \(V\) be a vector space of dimension \(2d\) over a field \(K\) and
\(\Lambda\) a space of alternating forms on \(V\) with a nondegenerate member
\(\omega_0\). For \(\omega\in\Lambda\) let \(T_\omega\) be the operator with
\(\omega(x,y)=\omega_0(T_\omega x,y)\). Then every \(T_\omega\) is self-adjoint
for \(\omega_0\). A subspace \(P\) of dimension \(d\) is isotropic for every
member of \(\Lambda\) exactly when it is isotropic for \(\omega_0\) and stable
under every \(T_\omega\), hence under the algebra that the \(T_\omega\)
generate.

*Proof.* We have
\(\omega_0(T_\omega x,y)=\omega(x,y)=-\omega(y,x)=-\omega_0(T_\omega y,x)=\omega_0(x,T_\omega y)\).
If \(P\) is isotropic for \(\omega_0\) and has dimension \(d\), it equals its
orthogonal complement for \(\omega_0\). So \(\omega(P,P)=\omega_0(T_\omega P,P)\)
vanishes exactly when \(T_\omega P\subset P\). ∎

**Proposition (Lagrangian submodules of a hyperbolic module).**
Let \(K\) be a field of characteristic 2 and
\(\mathcal A=K[a,b]/(ab,b^2,a^3)\), with basis \(1,a,a^2,b\) and maximal ideal
\(\mathfrak n=(a,b)\). Let \(V=\mathcal A\oplus\mathcal A^*\) with the form
\(\omega((u,\varphi),(u',\varphi'))=\varphi(u')+\varphi'(u)\). Call a submodule
of \(V\) *Lagrangian* if it has dimension 4 and \(\omega\) vanishes on it.

1. For \(c\in\mathcal A\) and \(x,y\in V\), \(\omega(cx,y)=\omega(x,cy)\) and
   \(\omega(cx,x)=0\).
2. For \(K=\mathbb F_q\) there are \(2q^4+2q^3+q^2+q+1\) Lagrangian
   submodules. If \(r\) is the dimension of the image of \(P\) in
   \(V/\mathfrak nV\), there are \(q+1\) with \(r=0\), all containing
   \(\mathfrak n^2V\); \(q^4+q^3\) with \(r=1\) that meet \(\mathfrak n^2V\) in
   a line; \(q^3+q^2\) with \(r=1\) that contain \(\mathfrak n^2V\); and
   \(q^4\) with \(r=2\), which meet \(\mathfrak n^2V\) in a line.

*Proof.* Item 1: \(\omega(c(u,\varphi),(u',\varphi'))=\varphi(cu')+\varphi'(cu)\)
is unchanged when \(c\) is moved to the other argument, and for
\((u',\varphi')=(u,\varphi)\) it is \(2\varphi(cu)=0\).

Let \(e=(1,0)\), let \(f,g\in\mathcal A^*\) be the coordinates of \(a^2\) and
\(b\) in the basis \(1,a,a^2,b\), and put \(z=a^2f\). Then \(af\) and \(z\) are
the coordinates of \(a\) and \(1\), and \(bg=z\), \(bf=0\), \(ag=0\). So \(V\)
has basis \(e,ae,a^2e,be,f,af,z,g\). The form pairs \(e\) with \(z\), \(ae\)
with \(af\), \(a^2e\) with \(f\) and \(be\) with \(g\), and all other pairs of
basis vectors are orthogonal. From the basis,

\[
  \mathfrak nV=\langle ae,a^2e,be,af,z\rangle,\qquad
  \mathfrak n^2V=\langle a^2e,z\rangle,\qquad
  \Sigma=\{x:\mathfrak nx=0\}=\langle a^2e,be,z\rangle ,
\]

\(b\,\mathfrak nV=0\) and \(a\,\mathfrak nV=\mathfrak n^2V\). By item 1 the
orthogonal complement of \(\mathfrak nV\) is \(\Sigma\). For
\(x=\alpha e+\beta f+\gamma g+n\) with \(n\in\mathfrak nV\) we get

\[
  a^2x=\alpha a^2e+\beta z,\qquad bx=\alpha be+\gamma z,\qquad
  ax\equiv\alpha ae+\beta af \bmod \mathfrak n^2V ,
\]

and \(\omega(x,s)=\beta s_1+\gamma s_2+\alpha s_3\) for
\(s=s_1a^2e+s_2be+s_3z\).

Let \(P\) be Lagrangian. Then \(P\) is its own orthogonal complement, so
\(P\cap\Sigma\) is the complement of \(P+\mathfrak nV\) and has dimension
\(3-r\), while \(P\cap\mathfrak nV\) has dimension \(4-r\). If some \(x\in P\)
has \(\alpha\ne0\), then \(a^2x\) and \(bx\) are independent elements of
\(P\cap\Sigma\), so \(r\le1\).

*The case \(r=0\).* Here \(\Sigma\subset P\subset\mathfrak nV\), so \(P\) is the
preimage of a line of \(\mathfrak nV/\Sigma\), which has dimension 2.
Conversely every such preimage is a submodule, because
\(\mathfrak n\cdot\mathfrak nV\subset\Sigma\), and is isotropic, because
\(\Sigma\) is orthogonal to \(\mathfrak nV\). This gives \(q+1\).

*The case \(r=1\), \((\alpha,\beta)\ne0\).* Let \(x\in P\) be outside
\(\mathfrak nV\). Then \(ax\in P\cap\mathfrak nV\) is not in \(\Sigma\), and
\(P\cap\Sigma\) is the complement of \(Kx+\mathfrak nV\), which is
\(\Sigma_x=\{s\in\Sigma:\omega(x,s)=0\}\), of dimension 2. So

\[
  P=Kx+K\,ax+\Sigma_x .
\]

Conversely, for every \(x\) with \((\alpha,\beta)\ne0\) this subspace has
dimension 4. It is a submodule: \(a^2x\) and \(bx\) lie in \(\Sigma_x\) because
\(\omega(x,a^2x)=\omega(ax,ax)=0\) and \(\omega(x,bx)=0\) by item 1, and
\(b\,ax=0\). It is isotropic: \(\omega(x,ax)=0\) by item 1,
\(\omega(ax,\Sigma_x)=\omega(x,a\Sigma_x)=0\), and \(\Sigma\) is isotropic. Two
vectors \(x,x'\) with the same image in \(V/\mathfrak nV\) give the same
submodule exactly when \(x-x'\) lies in \(K\,ax+\Sigma_x\), of dimension 3 in
\(\mathfrak nV\), of dimension 5. There are \(q^2+q\) lines in
\(V/\mathfrak nV\) with \((\alpha,\beta)\ne0\), hence \((q^2+q)q^2\)
submodules. Each meets \(\mathfrak n^2V\) in the line
\(\beta s_1+\alpha s_3=0\).

*The case \(r=1\), \(\alpha=\beta=0\).* Take \(x=g+n\in P\). Now
\(P\cap\Sigma=\Sigma_x=\mathfrak n^2V\), so
\(P=Kx+\mathfrak n^2V+Ky\) with \(y\in\mathfrak nV\) outside \(\Sigma\). Every
such subspace is a submodule, since \(ax\in\mathfrak n^2V\), \(bx=z\) and
\(\mathfrak ny\subset\mathfrak n^2V\). It is isotropic exactly when
\(\omega(x,y)=0\), because \(\mathfrak n^2V\) is orthogonal to \(x\) and to
\(\mathfrak nV\). The subspace \(\mathfrak n^2V+Ky\) is one of the \(q^2+q\)
lines of \(\mathfrak nV/\mathfrak n^2V\) other than \(\Sigma/\mathfrak n^2V\).
For a fixed line, \(n\) is determined by \(P\) modulo \(\mathfrak n^2V+Ky\),
and the condition \(\omega(n,y)=\omega(g,y)\) is one affine condition on the
class of \(n\) in a space of dimension 2. It is not vacuous: for
\(y\equiv y_1ae+y_4af+y_3be\) the left side is \(n_1y_4+n_4y_1\) and
\((y_1,y_4)\ne0\). This gives \((q^2+q)q\).

*The case \(r=2\).* By the remark before the cases every \(x\in P\) has
\(\alpha=0\), so \(P\) contains \(x_1=f+n\) and \(x_2=g+n'\) with
\(n,n'\in\mathfrak nV\). Then \(ax_1\equiv af\) is not in \(\Sigma\) and
\(a^2x_1=z\), so \(P\cap\mathfrak nV=\langle ax_1,z\rangle\) and
\(P\cap\Sigma=Kz\). Since \(ax_2=an'\) lies in \(P\cap\mathfrak n^2V=Kz\), the
coefficient of \(ae\) in \(n'\) is zero. Reducing \(n\) and \(n'\) modulo
\(\langle ax_1,z\rangle\) we may write

\[
  x_1=f+n_1ae+n_2a^2e+n_3be,\qquad x_2=g+n_2'a^2e+n_3'be,\qquad
  ax_1\equiv af+n_1a^2e \bmod z ,
\]

and these coefficients are determined by \(P\). The span of \(x_1,x_2,ax_1,z\)
is a submodule. All pairings among the four vectors vanish identically except
\(\omega(x_1,x_2)=n_2'+n_3\). So \(P\) is Lagrangian exactly when
\(n_2'=n_3\), which leaves \(q^4\) choices. Each such \(P\) meets
\(\mathfrak n^2V\) in \(Kz\).

The four cases add up to \(2q^4+2q^3+q^2+q+1\). ∎

**Proposition (Lagrangians over a square-zero radical).**
Let \(V\) be a vector space of dimension \(2m\) over a field \(K\) with a
nondegenerate alternating form \(\omega_0\), and let \(\mathcal N\) be a space
of operators on \(V\), self-adjoint for \(\omega_0\), with \(rr'=0\) and
\(\omega_0(rx,x)=0\) for \(r,r'\in\mathcal N\). Suppose that
\(L_0=\mathcal NV\) is its own orthogonal complement, and put \(U=V/L_0\).

1. For \(r\in\mathcal N\) the form \(\beta_r(x,y)=\omega_0(rx,y)\) is a
   well-defined alternating form on \(U\).
2. An isotropic subspace \(P\) of dimension \(m\) is stable under \(\mathcal N\)
   exactly when its image in \(U\) is isotropic for every \(\beta_r\).
3. For \(K=\mathbb F_q\) the number of such \(P\) is
   \(\sum_jN_j\,q^{j(j+1)/2}\), where \(N_j\) is the number of subspaces of
   dimension \(j\) of \(U\) that are isotropic for every \(\beta_r\).

*Proof.* Since \(\mathcal N\mathcal N=0\), the operators vanish on \(L_0\), and
\(\omega_0(rx,L_0)=\omega_0(x,rL_0)=0\). This gives item 1. Let \(P\) be
isotropic of dimension \(m\) with image \(\bar P\) of dimension \(j\). Then
\(P\cap L_0\) is the orthogonal complement of \(P+L_0\) and has dimension
\(m-j\). For \(x\in P\) the vector \(rx\) lies in \(L_0\), so it lies in \(P\)
exactly when it is orthogonal to \(P+L_0\), that is, when
\(\beta_r(\bar x,\bar P)=0\). This gives item 2. For item 3 fix \(\bar P\) and
let \(R\subset L_0\) be the orthogonal complement of its preimage \(\tilde P\).
The quotient \(\tilde P/R\) has dimension \(2j\) and carries a nondegenerate
alternating form, \(L_0/R\) is an isotropic subspace of dimension \(j\) in it,
and the subspaces \(P\) with image \(\bar P\) correspond to the isotropic
complements of \(L_0/R\). Relative to one such complement \(L_1\) the others are
the graphs of the maps \(\varphi\colon L_1\to L_0/R\) for which
\(\omega_0(x,\varphi y)\) is a symmetric bilinear form on \(L_1\), and there are
\(q^{j(j+1)/2}\) symmetric bilinear forms. ∎

For example let \(V=\mathcal C\oplus\mathcal C^*\) with
\(\mathcal C=K[s,t]/(s,t)^2\) and the form of the previous proposition, in
characteristic 2. With \(e=(1,0)\) and \(f,g\) the coordinates of \(s\) and
\(t\), the space \(U\) has basis \(\bar e,\bar f,\bar g\) and the two forms are
\(\bar e\wedge\bar f\) and \(\bar e\wedge\bar g\). Every line is isotropic, the
only isotropic plane is \(\langle\bar f,\bar g\rangle\), and the count is
\(1+q(q^2+q+1)+q^3=2q^3+q^2+q+1\).

**Proposition (Nets of alternating forms in five variables).**
Let \(U\) have dimension 5 over \(K=\mathbb F_q\) and let \(\mathcal B\) be a
space of dimension 3 of alternating forms on \(U\) such that no nonzero member
of \(\mathcal B\otimes\bar K\) has rank at most 2. Then every line of \(U\) is
isotropic for \(\mathcal B\), exactly \(q^3+q^2+q+1\) planes are, and no
subspace of dimension 3 is.

*Proof.* Every nonzero member has rank 4 and a kernel of dimension 1, over
\(K\) and over \(\bar K\). Two independent members \(\beta,\beta'\) have
different kernels: otherwise the pencil they span induces a pencil of
alternating forms on a quotient of dimension 4, whose Pfaffian is a binary
quadratic form with a zero over \(\bar K\), and the corresponding member has
rank at most 2. So \(\beta\mapsto\ker\beta\) is injective on the \(q^2+q+1\)
points of the projective plane of \(\mathcal B\).

For \(x\ne0\) let \(x^\perp\) be the set of \(y\) with \(\beta(x,y)=0\) for all
\(\beta\in\mathcal B\). The map \(\beta\mapsto\beta(x,\cdot)\) on \(\mathcal B\)
has a kernel exactly when \(x\) spans the kernel of a member, and that kernel
then has dimension 1. So \(x^\perp\) has dimension 3 for the \(q^2+q+1\) lines
\(Kx\) of that kind and dimension 2 for the other \(q^4+q^3\) lines. The
isotropic planes through \(Kx\) are the lines of \(x^\perp/Kx\). Counting pairs
of an isotropic plane and a line in it gives
\((q^2+q+1)(q+1)+q^4+q^3=(q+1)(q^3+q^2+q+1)\), and each plane has \(q+1\)
lines.

Let \(\pi\) be isotropic of dimension 3. Each member induces a map
\(\pi\to(U/\pi)^*\), and this defines a linear map from \(\mathcal B\) to a
space of \(3\times2\) matrices. If it is not injective some nonzero member has
\(\pi\) in its kernel. If it is injective, its image over \(\bar K\) is a
projective plane in a projective space of dimension 5, and it meets the
threefold of matrices of rank at most 1. For the corresponding member the map
\(\pi\to(U/\pi)^*\) has a kernel of dimension at least 2, which lies in the
kernel of the form. In both cases a nonzero member has rank at most 2. ∎

A form of rank at most 2 is a point of the Grassmannian of planes in the dual
space, in its Plücker embedding in \(\mathbb P^9\). The planes of \(U\)
isotropic for \(\mathcal B\) are the points of \(\operatorname{Gr}(2,5)\) on
the linear subspace of codimension 3 that \(\mathcal B\) defines, and the
hypothesis says that the plane \(\mathbb P(\mathcal B)\) misses the dual
Grassmannian. This is the classical condition for that linear section, a
quintic del Pezzo threefold, to be smooth; the classical statement was not
checked against a source for this note and is not used.

## The largest slice rank

**Theorem (Top slice rank of the 153 tables).**
For the 153 decoded tables, with \(n\) the dimension:

1. the socle has dimension 3, so the type bound is \(n-2\) and no slice is
   invertible;
2. for 131 tables some functional over \(\mathbb F_2\) attains \(n-2\);
3. for the other 22 tables the largest slice rank is \(n-2-\delta\) over every
   extension field, with \(\delta=2\) for 17 tables, \(\delta=4\) for four and
   \(\delta=6\) at level 3471. In each case an explicit functional over
   \(\mathbb F_2\) attains the value and an explicit tight ideal gives the
   matching cap;
4. all 13 tables from the squarefree-level file are among the 22, and 9 of the
   140 from the prime-level file are;
5. of the 142 tables of dimension at most 26, thirteen groups share dimension,
   embedding dimension and nilpotency order. Seven of the groups contain more
   than one profile, each with two tables of equal Hilbert function and
   different profiles.

The 22 levels are 1055, 1727, 2071, 2631, 2991, 3095, 3431, 3471, 3639, 4031,
4087, 4119, 4415, 15641, 18097, 21737, 25409, 32009, 35401, 36191, 37087 and
39023. The certificates, each with its own multiplication table, are in
[singular_factor_certificates.json](hecke-slice-profiles/data/singular_factor_certificates.json).
The checker verifies every certificate against the decoded table, finds a
functional attaining \(n-2\) for each of the other 131 tables, and recomputes
134 of the 142 stored profiles by the reduction theorem. The remaining eight
profiles, in dimensions 24 and 26, are recomputed with `--full`, which has not
been run here. Item 5 uses the stored profiles of those eight tables.

No explanation is recorded for item 4. An annihilator of a power of the
maximal ideal is a tight ideal in only two of the 22 cases, levels 4119 and
32009.

## Families of tight ideals

For each of the 22 tables let \(C\) be the intersection of the tight ideals
over \(\mathbb F_2\), \(X=\{x\in\mathfrak m:x^2=0,\ xC=0\}\), \(V=X/C\) and
\(d\) the dimension of a tight ideal minus \(\dim C\).

**Theorem (Families of tight ideals).**

1. The numbers of tight ideals over \(\mathbb F_2\) are as follows.

   | Tight ideals | Levels |
   |---|---|
   | 1 | 2071, 3471, 4087, 4415, 15641, 25409 |
   | 3 | 1727, 2631, 2991, 3095, 4031, 4119, 32009 |
   | 7 | 21737, 35401 |
   | 15, 31 | 1055, 3639 |
   | 45, 55, 87, 115, 183 | 37087, 39023, 3431, 36191, 18097 |

2. In all 22 cases the rules of part 5 of the square-zero proposition, started
   from the socle, reach \(C\). Hence over every extension \(K\) the tight
   ideals are the subspaces of \(V_K\) of dimension \(d\) on which all products
   vanish. In every case \(\dim V=2d\).
3. At the six levels with one tight ideal, \(d=0\), and there is one tight
   ideal over every extension.
4. At the seven levels with three, \(\dim V=2\) and \(\mathfrak m\) acts by zero
   on \(V\). Over \(\mathbb F_q\) there are \(q+1\) tight ideals.
5. At levels 21737, 1055 and 3639 some \(h\in\mathfrak m\) makes \(V\) free of
   rank 2 over \(\mathbb F_2[h]/(h^k)\) with \(k=d=2,3,4\). Over every
   extension the tight ideals are exactly the submodules of length \(k\), and
   over \(\mathbb F_q\) there are \((q^{k+1}-1)/(q-1)\) of them.
6. At level 35401, \(\dim V=4\), \(\mathfrak m\) acts by zero on \(V\), and the
   slices on \(V\) span a pencil with members of rank 4, 2, 4. For a
   nondegenerate member \(\omega_0\) and the member \(\omega_1\) of rank 2, the
   operator \(T\) with \(\omega_1(x,y)=\omega_0(Tx,y)\) has \(T^2=0\) and rank
   2. Over every extension the tight ideals are the \(T\)-stable planes, and
   over \(\mathbb F_q\) there are \(q^2+q+1\).
7. At level 39023, \(d=4\). There are \(a,b\in\mathfrak m\), elements
   \(e,f,g\in X\) and a functional \(\lambda_0\) with the following
   properties. The elements \(ab\), \(b^2\) and \(a^3\) act as zero on \(V\).
   The classes of \(e,ae,a^2e,be,f,af,a^2f,g\) are a basis of \(V\), and
   \(bg=a^2f\), \(bf=ag=0\) in \(V\). The slice of \(\lambda_0\) pairs \(e\)
   with \(a^2f\), \(ae\) with \(af\), \(a^2e\) with \(f\) and \(be\) with
   \(g\), and vanishes on all other pairs of these basis vectors. Every slice
   on \(V\) is \((x,y)\mapsto\lambda_0(cxy)\) for some \(c\) in the span of
   \(1,a,a^2,b\). So \(V\) with its slices is the hyperbolic module of the
   proposition over \(\mathbb F_2[a,b]/(ab,b^2,a^3)\). Over every extension
   the tight ideals are its Lagrangian submodules, and over \(\mathbb F_q\)
   there are \(2q^4+2q^3+q^2+q+1\).
8. At level 37087, \(d=4\). There are three functionals whose slices
   \(\omega_0,\omega_1,\omega_E\) on \(V\) have \(\omega_0\) nondegenerate and
   define operators \(T\) and \(E\), by \(\omega_1(x,y)=\omega_0(Tx,y)\) and
   \(\omega_E(x,y)=\omega_0(Ex,y)\), with \(E^2=E\) of rank 6, \(TE=ET=T\),
   \(T^3=0\), \(\operatorname{rank}T=4\) and \(\operatorname{rank}T^2=2\).
   Every slice on \(V\) is \(\omega_0(Cx,y)\) for some \(C\) in the span of
   \(1,E,T,T^2\). Over every extension \(K\) the tight ideals are the sums
   \(P_1\oplus P_2\) of a \(T\)-stable subspace \(P_1\) of dimension 3 of
   \(EV_K\) and a line \(P_2\) of \((1+E)V_K\). Over \(\mathbb F_q\) there are
   \((q+1)(q^3+q^2+q+1)\). The operator \(E\) is not the action of an element
   of the algebra.
9. At level 36191, \(d=5\). There are four functionals whose slices
   \(\omega_0,\omega_Z,\omega_S,\omega_T\) on \(V\) have \(\omega_0\)
   nondegenerate and define operators \(Z,S,T\) with the following
   properties. The operator \(E=Z^3\) is an idempotent of rank 4, \(Z=ZE\) and
   \(Z^2+Z+E=0\). The operators \(S\) and \(T\) vanish on \(EV\) and
   \(S^2=T^2=ST=0\). Every slice on \(V\) is \(\omega_0(Cx,y)\) for some \(C\)
   in the span of \(1,E,Z,S,T\). There are \(e,f,g\in X\) whose classes lie in
   \((1+E)V\), such that \(e,Se,Te,f,g,Sf\) is a basis of \((1+E)V\),
   \(Tg=Sf\), \(Tf=Sg=0\), and \(\omega_0\) pairs \(e\) with \(Sf\), \(Se\)
   with \(f\) and \(Te\) with \(g\) and vanishes on the other pairs. Over every
   extension \(K\) the tight ideals are the sums \(P_1\oplus P_2\) of a
   \(Z\)-stable isotropic plane \(P_1\) of \(EV_K\) and an isotropic subspace
   \(P_2\) of dimension 3 of \((1+E)V_K\) stable under \(S\) and \(T\). Over
   \(\mathbb F_q\) there are

   \[
     (2q^3+q^2+q+1)(q^2+1)\quad\text{or}\quad(2q^3+q^2+q+1)(q+1)^2
   \]

   of them, the first when \(q\) is an odd power of 2 and the second when
   \(q\) is an even power of 2. The operators \(E\) and \(Z\) are not actions
   of elements of the algebra.
10. At level 18097, \(d=5\). The operators \(T_\omega\) of the slices on
    \(V\), relative to a nondegenerate slice \(\omega_0\), span
    \(\mathbb F_2\oplus\mathcal N\) with \(\mathcal N\) of dimension 3 and
    \(\mathcal N\mathcal N=0\). The subspace \(\mathcal NV\) has dimension 5
    and is its own orthogonal complement for \(\omega_0\). The forms
    \(\omega_0(rx,y)\), \(r\in\mathcal N\), on \(U=V/\mathcal NV\) are a space
    of dimension 3 of alternating forms in five variables, and no nonzero
    member has rank at most 2 over the algebraic closure. Over every extension
    \(K\) the tight ideals are the isotropic subspaces of dimension 5 of
    \(V_K\) whose image in \(U_K\) is isotropic for these forms. Over
    \(\mathbb F_q\) there are

    \[
      1+q\,(q^4+q^3+q^2+q+1)+q^3(q^3+q^2+q+1)=q^6+2q^5+2q^4+2q^3+q^2+q+1 ,
    \]

    with image of dimension 0, 1 and 2 respectively.
11. At level 3431, \(d=5\). The slices on \(V\) span a space of dimension 5,
    and one is nondegenerate. The operators \(T_\omega\) relative to it
    commute and generate a local algebra \(\mathcal B\) of dimension 6 whose
    radical \(J\) has powers of dimension 5, 2, 1, 0. The subspaces \(JV\),
    \(J^2V\), \(J^3V\) have dimension 7, 4, 2. Of the 87 tight ideals over
    \(\mathbb F_2\), seven lie in \(JV\) and 80 have an image of dimension 1 in
    \(V/JV\).
12. At the five levels of items 7 to 11 the image of the algebra in the
    endomorphisms of \(V\) has Hilbert function \((1,1,1)\) at 37087,
    \((1,2,1)\) at 39023 and \((1,2)\) at 3431, 36191 and 18097. So
    \(h^{d-1}\) acts as zero on \(V\) for every \(h\in\mathfrak m\), and \(V\)
    is not free of rank 2 over \(\mathbb F_2[h]/(h^d)\). That image lies in the
    algebra generated by the operators \(T_\omega\), which has dimension 4, 4,
    6, 5 and 4 at 37087, 39023, 3431, 36191 and 18097. The two are equal only
    at 39023.

*Proof.* Items 1, 2, 11 and 12, the dimensions, the vanishing of the action,
the existence of \(h\), \(\omega_0\) and \(T\), and the elements, functionals
and identities named in items 7 to 10 are finite checks over
\(\mathbb F_2\), made by the checker: it applies the two rules, enumerates the
subspaces of \(V\) of dimension \(d\) on which products vanish, intersects
them, and runs through the image of \(\mathfrak m\) in the endomorphisms of
\(V\). The description over \(K\) in item 2 is part 4 of the proposition, and
item 3 follows.

Every slice is alternating on \(V_K\) because squares vanish on \(X_K\). In
item 4 every line of the plane \(V_K\) is therefore isotropic. In item 5 a
tight ideal over \(K\) is an ideal, so its image is a submodule of length \(k\)
of \(V_K\), which is free of rank 2 over \(K[h]/(h^k)\). Conversely each slice
satisfies \(B_\lambda(hx,y)=\lambda(hxy)=B_\lambda(x,hy)\) and
\(B_\lambda(h^ix,x)=\lambda(h^ix^2)=0\), so by the proposition on free modules
it vanishes on every submodule of length \(k\).

In item 6 the operator \(T\) is self-adjoint for \(\omega_0\) because
\(\omega_1\) is symmetric, \(\omega_0(Tx,x)=\omega_1(x,x)=0\), and \(V_K\) is
free of rank 2 over \(K[T]/(T^2)\). By the same proposition \(\omega_0\)
vanishes on every \(T\)-stable plane \(P\), and then
\(\omega_1(P,P)=\omega_0(TP,P)=0\). Conversely a plane isotropic for
\(\omega_0\) equals its own orthogonal complement, so
\(\omega_0(TP,P)=0\) gives \(TP\subset P\).

In item 7 the slices on \(V_K\) are the forms \(\omega_0(c\,\cdot,\cdot)\) with
\(\omega_0\) the slice of \(\lambda_0\) and \(c\) in the span of \(1,a,a^2,b\)
over \(K\). By the proposition on Lagrangians a subspace of dimension 4 is
isotropic for all of them exactly when it is isotropic for \(\omega_0\) and
stable under \(a\) and \(b\), that is, when it is a Lagrangian submodule. The
count is the proposition on the hyperbolic module.

In item 8 the operators \(E\) and \(T\) are self-adjoint for \(\omega_0\). So
\(V_1=EV_K\) and \(V_2=(1+E)V_K\), of dimensions 6 and 2, are orthogonal for
\(\omega_0\), which is then nondegenerate on each. The operator \(T\) vanishes
on \(V_2\) and maps \(V_1\) to itself with \(T^3=0\) and a kernel of dimension
2, so \(V_1\) is free of rank 2 over \(K[T]/(T^3)\). By the proposition on
Lagrangians the tight ideals over \(K\) are the subspaces \(P\) of dimension 4
that are isotropic for \(\omega_0\) and stable under \(E\) and \(T\). Stability
under \(E\) gives \(P=P_1\oplus P_2\) with \(P_i\subset V_i\). Each \(P_i\) is
isotropic in \(V_i\), so \(\dim P_1\le3\) and \(\dim P_2\le1\), with equality
because the dimensions add up to 4, and \(P_1\) is \(T\)-stable. Conversely let
\(P_1\subset V_1\) be \(T\)-stable of dimension 3 and \(P_2\subset V_2\) a
line. On \(V_1\) we have \(\omega_0(Tx,y)=\omega_0(x,Ty)\),
\(\omega_0(x,x)=0\), \(\omega_0(Tx,x)=\omega_1(x,x)=0\) and
\(\omega_0(T^2x,x)=\omega_0(Tx,Tx)=0\), so \(\omega_0\) vanishes on \(P_1\) by
the proposition on free modules. It vanishes on the line \(P_2\) and on
\(P_1\times P_2\). So \(P_1\oplus P_2\) is isotropic for \(\omega_0\) and stable
under \(E\) and \(T\). There are \(q^3+q^2+q+1\) choices of \(P_1\) and \(q+1\)
of \(P_2\). Finally an element of the local algebra acts on \(V_K\) as a
nilpotent or as an invertible operator, and \(E\) is neither.

In item 9 put \(V_1=EV_K\) and \(V_2=(1+E)V_K\), of dimensions 4 and 6. As in
item 8 they are orthogonal for \(\omega_0\), and the tight ideals over \(K\)
are the sums \(P_1\oplus P_2\) of isotropic subspaces \(P_i\subset V_i\) of
dimensions 2 and 3, with \(P_1\) stable under \(Z\) and \(P_2\) under \(S\) and
\(T\). On \(V_2\) the span \(\mathcal N\) of \(S\) and \(T\) satisfies the
hypotheses of the proposition on a square-zero radical:
\(\mathcal NV_2=\langle Se,Te,Sf\rangle\) is isotropic of dimension 3, and
\(\omega_0(rx,x)=0\) because \(\omega_0(r\,\cdot,\cdot)\) is a slice. The two
forms on \(V_2/\mathcal NV_2\) are \(\bar e\wedge\bar f\) and
\(\bar e\wedge\bar g\), so there are \(2q^3+q^2+q+1\) choices of \(P_2\) by the
example after that proposition. On \(V_1\) we have \(Z^2+Z+1=0\). If \(K\)
contains a root \(\zeta\) of \(x^2+x+1\), then \(V_1\) is the sum of the
eigenspaces \(W\) and \(W'\) of \(Z\) for \(\zeta\) and \(\zeta^2\), each of
dimension 2 because \(Z\) is defined over \(\mathbb F_2\). For \(x\in W\) and
\(y\in W'\), \(\zeta\omega_0(x,y)=\omega_0(Zx,y)=\omega_0(x,Zy)=\zeta^2\omega_0(x,y)\),
so \(W\) and \(W'\) are orthogonal and \(\omega_0\) is nondegenerate on each. A
\(Z\)-stable plane is the sum of its intersections with \(W\) and \(W'\), and
it is isotropic exactly when both are lines: \((q+1)^2\) planes. If \(K\) has
no such root, \(K[Z]\) is a field with \(q^2\) elements, \(V_1\) is a plane
over it, and the \(Z\)-stable planes are its \(q^2+1\) lines \(Kx+KZx\). Each
is isotropic because \(\omega_0(Zx,x)=\omega_Z(x,x)=0\). A field with \(q\)
elements contains \(\zeta\) exactly when \(q\) is an even power of 2. As in
item 8, \(E\) and \(Z\) are neither nilpotent nor invertible.

In item 10 the tight ideals over \(K\) are the isotropic subspaces of
dimension 5 stable under \(\mathcal N\), by the proposition on Lagrangians.
The forms \(\omega_0(rx,y)\) are slices, hence alternating, so the proposition
on a square-zero radical applies and gives \(\sum_jN_jq^{j(j+1)/2}\). The
numbers \(N_0=1\), \(N_1=q^4+q^3+q^2+q+1\), \(N_2=q^3+q^2+q+1\) and \(N_j=0\)
for \(j\ge3\) are the proposition on nets. Its hypothesis is checked as
follows: a form in five variables has rank at most 2 exactly when its five
Pfaffians of order 4 vanish, these are quadratic forms in the three
coordinates of the net, and the checker confirms that the ideal they generate
contains every monomial of degree 3 or every monomial of degree 4. ∎

For \(q=4\) items 4 to 6 give 5 tight ideals for the seven pencils, 21, 85 and
341 at levels 21737, 1055 and 3639, and 21 at level 35401. These are the
numbers found by enumeration over \(\mathbb F_4\) in the originating session.
At level 21737 nine of the 21 pairs of tight ideals meet outside \(C\), as the
description by submodules predicts: \(hV\) meets each of the six cyclic
submodules, and three pairs of cyclic submodules share a line of \(hV\).

For \(q=4\) items 7 and 8 give 661 and 425 tight ideals at levels 39023 and
37087. These are the numbers found by enumeration over \(\mathbb F_4\) in the
originating session ([lfam.py](hecke-slice-profiles/src/lfam.py) with
[iso4.c](hecke-slice-profiles/src/iso4.c)). That enumeration was not repeated
here. For \(q=4\) items 9 and 10 give \(149\cdot25=3725\) and 6805; no
enumeration over \(\mathbb F_4\) is recorded for levels 36191 and 18097. Over
\(\mathbb F_2\) the checker confirms the four cases of the proposition on the
hyperbolic module at level 39023, with 3, 24, 12 and 16 members, the splitting
of all 45 tight ideals at level 37087, the splitting of all 115 at level 36191
into 5 planes and 23 subspaces, and the 1, 62 and 120 tight ideals at level
18097 with their 15 isotropic planes.

The number of tight ideals at level 36191 is not a polynomial in \(q\): the
slices on \(V\) define a field with four elements acting on a summand of
\(V\), and the count depends on whether that field embeds in
\(\mathbb F_q\).

The family at level 3431, with 87 members over \(\mathbb F_2\), is not
described over extension fields. By the proposition on Lagrangians its members
are the isotropic subspaces of dimension 5 of \(V\) stable under the algebra
\(\mathcal B\) of item 11. That algebra has embedding dimension 3, while the
Hecke algebra acts on \(V\) through a quotient of dimension 3 in which all
products of nilpotent elements vanish, so most of \(\mathcal B\) does not come
from the Hecke action.

## Arithmetic of the slice deficit

The database factors with residue field \(\mathbb F_2\) come from cubic fields.
This section compares the tables with class-field data of those fields and with
quadratic twists. Its outcome is a splitting of the deficit into two parts.
Let \(t\) be the socle dimension of a factor, \(\omega(N)\) the number of primes
of the level, \(r=\omega(N)-1\), and \(A_0\) the part of the factor of degree 0
for the gradings by quadratic twists. At the 21 levels computed,

\[
  \text{deficit}=(2^r-1)(t-1)+2^r\delta_0,
\]

where \(\delta_0\) is the deficit of \(A_0\).

- The first term is a baseline that the gradings explain. It is 0 at a prime
  level, 2 at the levels with two primes and 6 at level 3471. It follows at
  every composite level from the conjecture on twist gradings.
- The second term is the deficit of the even part. It is nonzero at nine prime
  levels and at one composite level, 7223, where the baseline is 2 and the
  deficit is 6. It is not explained.

The subsections first establish the baseline: the cubic fields, a criterion on
the second socle, free extensions, and the gradings by quadratic twists. The
subsection on twists of deformations then gives the reason on the Galois side
why these twists act on these factors and not on others, and proves an upper
bound for the embedding dimension. The last two subsections test predictions
at levels outside the database and isolate \(\delta_0\).

Three kinds of statement occur and are labelled:
propositions with proofs; finite computations on the 153 tables, on a list of
cubic fields and on factors recomputed with named Hecke operators; and
conjectures. The computations are checked by
[check_arithmetic_fingerprints.py](hecke-slice-profiles/check_arithmetic_fingerprints.py),
which recomputes
[arithmetic_fingerprint.json](hecke-slice-profiles/data/arithmetic_fingerprint.json).

### The cubic fields

Let \(N\) be odd and squarefree, \(D\in\{N,-N\}\) with \(D\equiv1\bmod8\), and
\(K_3\) a cubic field of discriminant \(D\) in which 2 splits completely. Put
\(k=\mathbb Q(\sqrt D)\). The Galois closure of \(K_3\) is unramified over \(k\)
and has group \(S_3=\mathrm{GL}_2(\mathbb F_2)\) over \(\mathbb Q\). The
resulting representation \(\bar\rho\) is unramified at 2 with
\(\bar\rho(\mathrm{Frob}_2)=1\), inertia at each prime of \(N\) has order 2, the
Artin conductor is \(N\), and for a prime \(p\nmid2N\) the trace of
\(\bar\rho(\mathrm{Frob}_p)\) is 1 if the cubic polynomial has no root mod \(p\)
and 0 otherwise. For a number field \(K\) let
\(\operatorname{Sel}_2(K)\subset K^\times/K^{\times2}\) be the classes with all
valuations even. Its dimension is \(r_1+r_2+\dim\operatorname{Cl}(K)/2\).
For a prime \(\ell\) put \(\ell^*=\pm\ell\equiv1\bmod4\), and for squarefree odd
\(d\) let \(d^*\) be the product of the \(\ell^*\) and \(\chi_d\) the Kronecker
symbol of \(d^*\), the quadratic character of conductor \(d\). So
\(D=N^*\).

[class_field_fingerprint.json](hecke-slice-profiles/data/class_field_fingerprint.json)
is the list of the pairs \((N,K_3)\) with \(N\le40000\) found by PARI/GP with
[class_field_fingerprint.gp](hecke-slice-profiles/fingerprint/class_field_fingerprint.gp):
422 fields at 419 levels. For each field it holds the class groups of \(k\) and
\(K_3\), both certified by `bnfcertify`, and bases of
\(\operatorname{Sel}_2(k)\) and \(\operatorname{Sel}_2(K_3)\) with the square
classes at the primes above 2, the signs at the real places and the residue
symbols at the primes above \(N\). That the list is complete rests on PARI's
`quadclassunit`, used to skip the \(D\) whose class number is prime to 3, and
`nflist`. Whether these routines assume the generalized Riemann hypothesis was
not examined, and the list was not recomputed by another method.

**Theorem (Cubic fields of the database factors).**

1. The database has a table with residue field \(\mathbb F_2\) at a prime
   level \(N\le40000\) exactly when the list has a field at \(N\). These are
   137 levels, and the number of tables equals the number of fields: four at
   level 28279 and one elsewhere. It has such a table at a composite level
   \(N\le4415\) exactly when the list has a field at \(N\). These are 13
   levels with one field each. The list has 269 further composite levels up to
   40000.
2. For all 153 tables \(e=\omega(N)+\dim\operatorname{Sel}_2(K_3)\), where
   \(\omega(N)\) is the number of primes of \(N\); at level 28279 this is an
   equality of multisets. The value is 3 for 80 tables, 4 for 66 and 5 for 7.
3. The 80 tables with \(e=3\) attain the type bound and the 7 tables with
   \(e=5\) do not.
4. Among the prime levels, \(\operatorname{Sel}_2(K_3)\) contains a nonzero
   class that is a square at all three primes above 2 exactly at 25409, 32009
   and 37087. All three tables are deficient.

*Proof.* The checker compares the two files. ∎

The comparison in part 1 is by level and by count. At the 17 database levels
of the theorem on twist gradings below, the recomputed factor was matched to
its field by the eigenvalues of \(T_p\), \(p\le37\). The conductor of the
reduction of the representation of a newform divides its level, a standard
fact that is quoted here and not proved. Since \(\bar\rho\) has conductor
\(N\), no form of lower level contributes to these factors. So old forms do
not explain the deficit at composite levels.

Part 1 also describes the selection in the database. In its range it contains
every field of the list. If the list is complete, the 131 tables that attain
the type bound and the 22 that do not are not a sample chosen by deficit.

The deficits at prime level, by the sign of \(D\) and the sizes of the
subgroups of \(\operatorname{Sel}_2(K_3)\) of classes that are unramified at
the primes above 2, and that are squares there, are as follows.

| \(D\) | \(\dim\operatorname{Sel}_2(K_3)\) | \(\log_2\) unramified at 2 | \(\log_2\) square at 2 | Tables by deficit |
|---|---|---|---|---|
| \(<0\) | 2 | 0 | 0 | 80 with deficit 0 |
| \(<0\) | 3 | 1 | 0 | 29 with deficit 0 |
| \(<0\) | 3 | 1 | 1 | 37087, deficit 4 |
| \(<0\) | 4 | 2 | 0 | 36191 and 39023, deficit 4 |
| \(>0\) | 3 | 0 | 0 | 13 with deficit 0; 15641, deficit 2 |
| \(>0\) | 3 | 1 | 0 | 9 with deficit 0 |
| \(>0\) | 3 | 1 | 1 | 25409 and 32009, deficit 2 |
| \(>0\) | 4 | 1 | 0 | 35401, deficit 4 |
| \(>0\) | 4 | 2 | 0 | 18097 and 21737, deficit 2 |

**Conjecture (Embedding dimension).**
For every pair \((N,K_3)\) as above, the local factor at \(\bar\rho\) of the
weight 2 Hecke algebra of level \(N\) modulo 2 has embedding dimension
\(\omega(N)+\dim\operatorname{Sel}_2(K_3)\).

Beyond the 153 tables it holds at the four levels outside the database that
were computed for the section on quadratic twists.

The inequality \(e\le\omega(N)+\dim\operatorname{Sel}_2(K_3)\) is proved in the
subsection on twists of deformations, from standard facts about the Galois
representations of newforms that are quoted there. The number is the dimension
of the space of first-order deformations of \(\bar\rho\) with unipotent inertia
at the primes of \(N\) and a flat restriction at 2, plus one for \(T_2\). So
the conjecture says that each of these first-order deformations occurs in the
Hecke algebra and that \(T_2\) is a further generator. The same subsection
identifies the cotangent space of the algebra generated by the \(T_p\),
\(p\nmid2N\), with residue symbols in \(K_3\), checks this at 21 levels, and
proves \(e\ge\omega(N)\) for \(D<0\). The literature on these Hecke algebras
was not searched for this formula.

### The second socle

Let \(A\) be as in the section on slices, \(\Sigma=\operatorname{soc}A\) and
\(\Sigma_2=\{x\in\mathfrak m:x\mathfrak m\subset\Sigma\}\). Multiplication gives
an injective map
\(\varphi:\Sigma_2/\Sigma\to\operatorname{Hom}(\mathfrak m/\mathfrak m^2,\Sigma)\).

**Proposition (Second socle criterion).**
Let \(\lambda\in A^*\) and \(\mu=\lambda|_\Sigma\ne0\). Then

\[
  \operatorname{rank}B_\lambda\le n-t+1-\dim\ker(\mu\circ\varphi),
\]

and \(\operatorname{rank}B_\lambda=n-t+1\) exactly when
\(\mu\circ\varphi:\Sigma_2/\Sigma\to(\mathfrak m/\mathfrak m^2)^*\) is injective.
If \(\mu=0\) the rank is at most \(n-t\). In particular, if
\(\dim\Sigma_2/\Sigma>e\) then over every extension field every slice has rank
at most \(n-t+1-(\dim\Sigma_2/\Sigma-e)\).

*Proof.* Every subspace of \(\Sigma\) is an ideal, so
\(\operatorname{Ann}(\lambda)\cap\Sigma=\ker\mu\). If \(\mu=0\) the annihilator
contains \(\Sigma\). Let \(\mu\ne0\), choose \(\sigma\in\Sigma\) with
\(\lambda(\sigma)=1\), and let \(x\in\Sigma_2\) with \(\mu(x\mathfrak m)=0\). Then
\(x'=x-\lambda(x)\sigma\) satisfies \(\lambda(x')=0\) and
\(\lambda(x'\mathfrak m)=\mu(x\mathfrak m)=0\), so
\(x'\in\operatorname{Ann}(\lambda)\). These \(x'\) form a hyperplane in the
preimage of \(\ker(\mu\circ\varphi)\) in \(\Sigma_2\), of dimension
\(t-1+\dim\ker(\mu\circ\varphi)\). This gives the inequality. Conversely let
\(\mu\circ\varphi\) be injective and suppose
\(I=\operatorname{Ann}(\lambda)\not\subset\Sigma\). Take \(j\ge0\) largest with
\(I\mathfrak m^j\not\subset\Sigma\) and \(y\in I\mathfrak m^j\) outside
\(\Sigma\). Then \(y\mathfrak m\subset I\cap\Sigma=\ker\mu\) and
\(y\in\Sigma_2\), so the class of \(y\) is a nonzero element of
\(\ker(\mu\circ\varphi)\), a contradiction. Hence \(I=\ker\mu\) has dimension
\(t-1\). The last statement holds because \(\Sigma\), \(\Sigma_2\) and
\(\mathfrak m/\mathfrak m^2\) commute with extension of the field. ∎

For the 153 tables, with \(\mu\) running over the seven nonzero functionals
over \(\mathbb F_2\), the checker finds the following. Some \(\mu\circ\varphi\)
is injective exactly at the 131 tables that attain the type bound. Of the 22
deficient tables, 13 have \(\dim\Sigma_2/\Sigma>e\), and the other 9 have
\(\dim\Sigma_2/\Sigma=e=4\) and no injective \(\mu\circ\varphi\) over
\(\mathbb F_2\). The triples \((e,\dim\Sigma_2/\Sigma,\text{deficit})\) are
\((3,0,0)\) for 36 tables, \((3,2,0)\) for 44, \((4,4,0)\) for 51, \((4,4,2)\)
for 9, \((4,5,2)\) for 5, \((4,5,4)\) for 37087, \((5,7,2)\) for 3,
\((5,7,4)\) for 3 and \((5,7,6)\) for 3471. So every table with \(e=5\) has
\(\dim\Sigma_2/\Sigma=7\), and its deficit already follows from the
proposition.

### Free extensions and units of odd degree

**Proposition (Free extensions and slice rank).**
Let \(A\) be a finite local \(k\)-algebra with residue field \(k\) and
\(A_0\subset A\) a subalgebra over which \(A\) is a free module of rank \(m\).
Put \(t_0=\dim\operatorname{soc}A_0\).

1. Every slice of \(A\) has rank at most \(n-m(t_0-1)\).
2. Let \(A=\bigoplus_{g\in G}A_g\) be graded by \(G=(\mathbb Z/2)^r\), and
   suppose homogeneous units of \(A\) have degrees that generate \(G\). Then
   \(A\) is free of rank \(2^r\) over the part \(A_0\) of degree 0,
   \(\dim\operatorname{soc}A_0=t\), and every slice of \(A\) has rank at most
   \(n-2^r(t-1)\). For \(t\ge2\) and \(r\ge1\) this is less than the type
   bound.
3. In characteristic 2 a grading \(A=A_0\oplus A_1\) by \(\mathbb Z/2\) is the
   same as a derivation \(D\) of \(A\) with \(D^2=D\): \(A_0=\ker D\) and
   \(A_1=D(A)\). A grading by \((\mathbb Z/2)^r\) is the same as \(r\)
   commuting derivations of this kind.
4. In the situation of 2, a functional \(\lambda_0\) on \(A_0\), extended by
   zero on the other \(A_g\), has slice rank \(2^r\operatorname{rank}B_{\lambda_0}\)
   on \(A\). Let \(n_0=\dim A_0\). If \(A_0\) attains its type bound, or if its
   largest slice rank is \(2(n_0-u_0)\) for a subspace of \(A_0\) of dimension
   \(u_0\) on which all products vanish, then the largest slice rank of \(A\)
   over every extension field is \(2^r\) times that of \(A_0\). If \(A_0\)
   then falls short of its type bound by \(\delta_0\), \(A\) falls short of its
   type bound by \((2^r-1)(t-1)+2^r\delta_0\).

*Proof.* (1) The subalgebra is local with maximal ideal
\(\mathfrak m_0=\mathfrak m\cap A_0\), and \(A^*\cong(A_0^*)^m\) as
\(A_0\)-modules. The quotient \(A^*/\mathfrak m_0A^*\) is dual to
\(\{x\in A:\mathfrak m_0x=0\}\), which has dimension \(mt_0\). The module
\(A\lambda\) is generated over \(A_0\) by \(m\) elements, so its image in
\(A^*/\mathfrak m_0A^*\) has dimension at most \(m\), and
\(\operatorname{rank}B_\lambda=\dim A\lambda\le m+n-mt_0\).

(2) If \(u\) is a homogeneous unit of degree \(g\) and \(v=\sum v_h\) its
inverse, then \(uv_h\) has degree \(g+h\) and \(uv=1\), so \(v=v_g\). Products
of the given units give a unit \(u_g\) in every degree, and multiplication by
\(u_g\) maps \(A_0\) onto \(A_g\). So \(A=\bigoplus_gu_gA_0\) is free of rank
\(2^r\). Let \(c_g\in k^\times\) be the residue of \(u_g\). The maximal ideal of
\(A\) is \(\mathfrak m_0A+\sum_g(u_g-c_g)A_0\). An element
\(x=\sum_gu_ga_g\) is killed by \(\mathfrak m_0\) exactly when all \(a_g\) lie in
\(\operatorname{soc}A_0\). On the socle of \(A_0\) the unit
\(u_hu_gu_{g+h}^{-1}\in A_0\) acts as \(c_hc_g/c_{g+h}\). Comparing the
components of \(u_hx\) and \(c_hx\) shows that such an \(x\) is killed by all
\(u_h-c_h\) exactly when \(c_ga_g\) does not depend on \(g\). So the socle of
\(A\) is \(\{\sum_gc_g^{-1}u_ga:a\in\operatorname{soc}A_0\}\), of dimension
\(t_0\), and (1) gives the bound. It is smaller than \(n-t+1\) by
\((2^r-1)(t-1)\).

(3) For \(x\in A_i\), \(y\in A_j\) the projection \(D\) onto \(A_1\) satisfies
\(D(xy)=(i+j)xy=xD(y)+D(x)y\), where \(i+j\) is read modulo 2 on the left and
\(2xy=0\) makes the two sides agree. Conversely, if \(D\) is a derivation with
\(D^2=D\), then \(A=\ker D\oplus\ker(D-1)\) and the Leibniz rule gives the
grading. Commuting projections have common eigenspaces.

(4) For \(x\in A_g\) and \(y\in A_h\) the product lies in \(A_{g+h}\), so
\(B_\lambda(x,y)=0\) unless \(g=h\). On \(A_g=u_gA_0\) the form is
\((u_ga,u_gb)\mapsto\lambda_0(u_g^2ab)\), the slice of \(A_0\) for the
functional \(u_g^2\lambda_0\), which has the rank of \(B_{\lambda_0}\) because
\(u_g^2\) is a unit of \(A_0\). So the largest slice rank of \(A\) is at least
\(2^r\) times that of \(A_0\). If \(A_0\) attains \(n_0-t+1\), this is the
bound of 2. If all products vanish on \(I_0\subset A_0\) of dimension \(u_0\),
they vanish on \(\bigoplus_gu_gI_0\), of dimension \(2^ru_0\), and a symmetric
form that vanishes on a subspace of dimension \(u\) has rank at most
\(2(n-u)\). Both bounds hold over every extension field. The last statement is
\(n-t+1-2^r(n_0-t+1-\delta_0)\) with \(n=2^rn_0\). ∎

### Quadratic twists

**Proposition (Twist grading of a depleted Hecke algebra).**
Let \(\chi\) be a primitive quadratic Dirichlet character of conductor \(d\)
and \(M\) a multiple of \(d^2\). Let \(V\) be the group of cusp forms of weight
2 on \(\Gamma_0(M)\) with integral \(q\)-expansion and \(a_n=0\) whenever
\((n,d)>1\), and \(\mathbb T_\chi\subset\operatorname{End}V\) the ring generated
by the \(T_p\) for the primes \(p\nmid d\). Let \(V_\pm\subset V\) be the forms
with \(a_n=0\) unless \(\chi(n)=\pm1\). Then \(V=V_+\oplus V_-\), and
\(\mathbb T_\chi=\mathbb T_\chi^0\oplus\mathbb T_\chi^1\) is a ring graded by
\(\mathbb Z/2\): the elements of \(\mathbb T_\chi^0\) preserve \(V_+\) and
\(V_-\), those of \(\mathbb T_\chi^1\) exchange them, and \(T_p\) has degree 0
if \(\chi(p)=1\) and degree 1 if \(\chi(p)=-1\). Hence
\(\mathbb T_\chi/2\mathbb T_\chi\) and each of its local factors are graded in
the same way, and the projection \(D\) onto the part of degree 1 is a
derivation with \(D^2=D\), \(D(T_p)=T_p\) if \(\chi(p)=-1\) and \(D(T_p)=0\) if
\(\chi(p)=1\).

*Proof.* For a cusp form \(f=\sum a_nq^n\) on \(\Gamma_0(M)\) put
\(\sigma f=\sum\chi(n)a_nq^n\). This is again a cusp form on \(\Gamma_0(M)\),
by the usual argument. Let \(\alpha_u\) be the translation \(z\mapsto z+u/d\).
The Gauss sum identity for a primitive character, which is quoted, gives
\(g(\chi)\,\sigma f=\sum_{u\bmod d}\chi(u)\,f|\alpha_u\) with \(g(\chi)\ne0\).
Let \(\gamma\in\Gamma_0(M)\) have diagonal entries \(a,e\) and lower left
entry \(c\). Then \(ae\equiv1\bmod d\), and for \(u'=e^2u\) the matrix
\(\alpha_u\gamma\alpha_{u'}^{-1}\) has upper right entry
\(b+(eu-au')/d-cuu'/d^2\), an integer because \(d^2\mid c\), and lower left
entry \(c\). So it lies in \(\Gamma_0(M)\) and
\(f|\alpha_u|\gamma=f|\alpha_{u'}\). Since \(\chi(u')=\chi(u)\), the sum is
invariant under \(\gamma\).

On \(V\) the map \(\sigma\) is an involution, and
\((f\pm\sigma f)/2=\sum_{\chi(n)=\pm1}a_nq^n\) has integral coefficients, so it
lies in \(V_\pm\) and \(V=V_+\oplus V_-\). For a prime \(p\nmid d\) the
coefficient \(a_n(T_pf)\) is \(a_{np}+pa_{n/p}\), or \(a_{np}\) if \(p\mid M\),
and \(\chi(np)=\chi(n/p)=\chi(n)\chi(p)\). So \(T_p\) preserves \(V\); it
preserves \(V_+\) and \(V_-\) if \(\chi(p)=1\) and exchanges them if
\(\chi(p)=-1\). The endomorphisms of \(V\) that preserve, and those that
exchange, \(V_+\) and \(V_-\) form a ring graded by \(\mathbb Z/2\), and a
subring generated by homogeneous elements is the sum of its homogeneous parts.
Reduction modulo 2 keeps the grading. In a commutative graded ring of
characteristic 2 an idempotent \(\varepsilon=\varepsilon_0+\varepsilon_1\)
satisfies \(\varepsilon=\varepsilon^2=\varepsilon_0^2+\varepsilon_1^2\), which
has degree 0; so the local factors are graded. The statement on \(D\) is part
3 of the proposition on free extensions. ∎

Gradings of this kind are known when the character is ramified at the residue
characteristic. Deo and Medvedovsky
([arXiv:2208.00429](https://arxiv.org/abs/2208.00429), Section 3) consider the
Hecke algebra \(A(N,\mathbb F)\) generated by the \(T_m\) with \(m\) prime to
\(Np\), acting on the modular forms of level \(\Gamma_0(N)\) modulo \(p\) of
all weights that are killed by \(U_p\). Their Lemma 3.1 states that for a
quadratic character \(\chi\) of modulus \(p^rM\) with \(M^2\mid N\) and a form
\(\sum a_nq^n\) of level \(N\) modulo \(p\), the series \(\sum\chi(n)a_nq^n\),
\(\sum_{\chi(n)=1}a_nq^n\) and \(\sum_{\chi(n)=-1}a_nq^n\) are again forms of
level \(N\) modulo \(p\). The proof twists in characteristic zero, which
raises the level to \(Np^{2r}\), and then uses that forms of level \(Np^{2r}\)
are \(p\)-adic limits of forms of level \(N\). Their Theorem 3.4 deduces a
grading of \(A(N,\mathbb F)\) and, for \(p=2\) or
\(\bar\rho\simeq\bar\rho\otimes\omega^{(p-1)/2}\), of its local factors by the
2-Frattini quotient of \(\mathbb Z_p^\times\), which is \((\mathbb Z/8)^\times\)
for \(p=2\), with \(T_m\) in degree \(m\). Their Corollary 3.5 extends this to
the algebra that also contains \(U_N\). In their Section 6.3 they state a
theorem of Bellaïche, unpublished: for odd \(M\) the universal deformation ring
of the pseudorepresentation \(1\oplus1\) of the Galois group \(G_{\mathbb Q,2M}\)
of the maximal extension unramified outside \(2M\), modulo 2, is graded by the
whole 2-Frattini quotient of \(G_{\mathbb Q,2M}\); the part of degree \(i\) is
generated by the traces of the elements of the coset \(i\). For prime \(N\)
that group is \((\mathbb Z/8)^\times\times\mathbb F_N^\times/(\mathbb F_N^\times)^2\).
Their Corollary 6.4 shows that the quotient by their condition of level \(N\)
shape, \(t(di)=t(d)\) for \(d\) in a decomposition group and \(i\) in the
inertia group at \(N\), keeps the grading by \((\mathbb Z/8)^\times\), because
\(\mathbb Q(\zeta_8)\) is unramified at \(N\). They remark that the proof
suggests that the grading by \(\mathbb F_N^\times/(\mathbb F_N^\times)^2\) is
lost in that quotient. These statements and their proofs were read in Sections
3 and 6.3 of the arXiv version. The rest of the paper was not read.

The gradings below differ in three ways. The characters are ramified at primes
that divide the level exactly once, and not at 2. The algebra has weight 2 and
contains \(T_2\). And the argument of their Lemma 3.1 is not available: a
twist by \(\chi_d\) raises the level to \(Nd\), and forms of level \(Nd\)
modulo 2 are not limits of forms of level \(N\). In their setting the
deformation ring carries more gradings than the quotient of level \(N\) shape,
and the ones that are lost are the ones by characters ramified at \(N\). Here
those are the gradings that exist. The subsection on twists of deformations
gives the reason: \(1\oplus1\) is unramified at \(N\), and \(\bar\rho\) is
ramified at every prime of \(N\). No statement of the gradings below was found
in the literature. This is the outcome of one search, and nothing here is
claimed to be new.

For squarefree \(N\) and \(d\mid N\) the proposition applies at level \(Nd\)
and not at level \(N\). The forms of level \(N\), with their coefficients at
the \(n\) with \((n,d)>1\) removed, form a \(\mathbb T_\chi\)-stable subgroup
of \(V\) at level \(Nd\). The involution does not preserve it: it sends a
newform of level \(N\) to its twist, a newform of level \(Nd\). The next
statement says what is needed at level \(N\).

**Proposition (Twist gradings and q-expansions).**
Let \(N\) be squarefree, \(d>1\) a divisor of \(N\) and \(\chi=\chi_d\). Let
\(L\) be the group of the series \(\sum_{(n,d)=1}a_n(f)q^n\) with integral
coefficients, for \(f\) a cusp form of weight 2 on \(\Gamma_0(N)\) with rational
coefficients, and \(\mathbb T^{(d)}\subset\operatorname{End}L\) the ring
generated by the \(T_p\) for the primes \(p\nmid d\), with \(U_p\) for
\(p\mid N\). The following are equivalent.

1. \(\mathbb T^{(d)}/2\mathbb T^{(d)}\) has a grading by \(\mathbb Z/2\) in which
   \(T_p\) has degree 0 if \(\chi(p)=1\) and degree 1 if \(\chi(p)=-1\), for
   every prime \(p\nmid d\).
2. \(L/2L\subset\mathbb F_2[[q]]\) is stable under
   \(\pi:\sum a_nq^n\mapsto\sum_{\chi(n)=-1}a_nq^n\).

*Proof.* For \(p\nmid d\) and \((n,d)=1\) the coefficient \(a_n(T_pf)\) involves
only coefficients of \(f\) at integers prime to \(d\), so \(T_p\) acts on \(L\).
The operators \(T_n\) with \((n,d)=1\), defined by the usual recursion, span
\(\mathbb T^{(d)}\) over \(\mathbb Z\), and \(a_1(T_ng)=a_n(g)\) for \(g\in L\).
So \((T,g)\mapsto a_1(Tg)\) is a pairing of \(\mathbb T^{(d)}\) and \(L\) with
trivial kernels. A homomorphism \(\varphi:\mathbb T^{(d)}\to\mathbb Z\) is
given over \(\mathbb Q\) by some \(g\), whose coefficients \(\varphi(T_n)\) are
integers, so \(g\in L\). Hence \(L=\operatorname{Hom}(\mathbb T^{(d)},\mathbb Z)\)
and \(L/2L=\operatorname{Hom}(\mathbb T^{(d)}/2\mathbb T^{(d)},\mathbb F_2)\),
where \(\varphi\) corresponds to \(\sum\varphi(T_n)q^n\), and
\(\mathbb T^{(d)}/2\mathbb T^{(d)}\) acts faithfully on \(L/2L\).

Assume 1. Each \(T_n\) with \((n,d)=1\) is a polynomial in the \(T_p\) all of
whose monomials have the parity of the number of prime factors \(p\) of \(n\),
counted with multiplicity, with \(\chi(p)=-1\). So \(T_n\) is homogeneous, of
degree 1 exactly when \(\chi(n)=-1\). If \(\varphi_1\) is \(\varphi\) composed
with the projection onto degree 1, then
\(\sum\varphi_1(T_n)q^n=\pi(\sum\varphi(T_n)q^n)\), which gives 2. Assume 2.
Then \(L/2L=\ker\pi\oplus\operatorname{im}\pi\), and by the formula for
\(a_n(T_pf)\) the operator \(T_p\) preserves the two summands if
\(\chi(p)=1\) and exchanges them if \(\chi(p)=-1\). As in the previous proof
the algebra they generate is graded. ∎

For \(f\) of level \(N\) with integral coefficients, the series
\(\sum_{\chi(n)=-1}a_n(f)q^n\) is half the difference of the depleted form and
its twist, an integral form of level \(Nd\). Condition 2 says that modulo 2 it
is also the reduction of a depleted form of level \(N\). The proposition
concerns the algebra generated by the \(T_p\) with \(p\nmid d\). Its relation
to the factor of the full Hecke algebra, in which the conjecture below is
stated and the computations were made, is this: at a factor of this section
every \(U_\ell\) lies in the subalgebra generated by the \(T_p\) with
\(p\nmid2N\). This is part of the proposition on the upper bound for the
embedding dimension, and the checker confirms it at the computed levels. So
the local factor of \(\mathbb T^{(d)}/2\) is the factor itself.

**Proposition (The twist modulo 4).**
In the setting of the previous proposition let \(\mathbb T^0\) and
\(\mathbb T^1\) be the subgroups of \(\mathbb T^{(d)}\) spanned by the \(T_n\),
\((n,d)=1\), with \(\chi(n)=1\) and with \(\chi(n)=-1\). Conditions 1 and 2 are
equivalent to each of the following.

3. \(\mathbb T^0\cap\mathbb T^1\subset2\,\mathbb T^{(d)}\).
4. There is a ring automorphism \(\theta\) of
   \(\mathbb T^{(d)}/4\,\mathbb T^{(d)}\) with \(\theta(T_p)=\chi(p)T_p\) for
   every prime \(p\nmid d\).
5. \(L/4L\subset(\mathbb Z/4)[[q]]\) is stable under the twist
   \(\sum a_nq^n\mapsto\sum\chi(n)a_nq^n\).

More generally, for \(k\ge1\) an automorphism of
\(\mathbb T^{(d)}/2^{k+1}\mathbb T^{(d)}\) with these values exists exactly when
\(\mathbb T^0\cap\mathbb T^1\subset2^k\mathbb T^{(d)}\).

*Proof.* Write \(\mathbb T\) for \(\mathbb T^{(d)}\). By the recursion
\(T_pT_m=T_{pm}+pT_{m/p}\), without the last term if \(p\mid N\) or
\(p\nmid m\), and \(\chi(pm)=\chi(m/p)=\chi(p)\chi(m)\), the group
\(\mathbb T^i\) is also the span of the monomials in the \(T_p\) in which the
number of factors with \(\chi(p)=-1\) is congruent to \(i\) modulo 2. So
\(\mathbb T^i\mathbb T^j\subset\mathbb T^{i+j}\) and
\(\mathbb T^0+\mathbb T^1=\mathbb T\).

The images \(B_i\) of \(\mathbb T^i\) in \(\mathbb T/2\mathbb T\) satisfy
\(B_iB_j\subset B_{i+j}\) and \(B_0+B_1=\mathbb T/2\mathbb T\), and the parts
of a grading as in 1 contain them, hence equal them. So 1 holds exactly when
\(B_0\cap B_1=0\), that is, when \(x\in\mathbb T^0\), \(y\in\mathbb T^1\) and
\(x-y\in2\mathbb T\) imply \(y\in2\mathbb T\). With \(x=y\) this gives 3.
Conversely, if 3 holds and \(x-y=2(x'+y')\) with \(x'\in\mathbb T^0\),
\(y'\in\mathbb T^1\), then \(x-2x'=y+2y'\) lies in
\(\mathbb T^0\cap\mathbb T^1\subset2\mathbb T\), so \(y\in2\mathbb T\).

A ring endomorphism as in 4 is \(+1\) on the image of \(\mathbb T^0\) and
\(-1\) on the image of \(\mathbb T^1\). An additive map with this property
exists exactly when \(x+y\in2^{k+1}\mathbb T\) implies
\(x-y\in2^{k+1}\mathbb T\) for \(x\in\mathbb T^0\), \(y\in\mathbb T^1\), and
it is then a ring automorphism because
\(\mathbb T^i\mathbb T^j\subset\mathbb T^{i+j}\). Since \(x-y=(x+y)-2y\) and
\(\mathbb T\) has no torsion, the condition says that
\(x+y\in2^{k+1}\mathbb T\) implies \(y\in2^k\mathbb T\). If
\(\mathbb T^0\cap\mathbb T^1\subset2^k\mathbb T\) and
\(x+y=2^{k+1}(x'+y')\), then \(x-2^{k+1}x'=-(y-2^{k+1}y')\) lies in the
intersection, so \(y\in2^k\mathbb T\). Conversely, for \(u\) in the
intersection take \(x=u\) and \(y=-u\). For \(k=1\) this is the equivalence of
3 and 4.

By the previous proof \(L/4L=\operatorname{Hom}(\mathbb T/4\mathbb T,\mathbb Z/4)\),
with \(\varphi\) corresponding to \(\sum\varphi(T_n)q^n\). The transpose of
\(\theta\) sends this series to \(\sum\chi(n)\varphi(T_n)q^n\), so 4 implies 5.
If 5 holds, the transpose of the twist is an additive map of
\(\mathbb T/4\mathbb T\) that sends \(T_n\) to \(\chi(n)T_n\), which is the map
of 4. ∎

So the grading modulo 2 is the first-order part of a twist that exists modulo
4: \(\theta=1+2D\). The twist does not exist on \(\mathbb T^{(d)}\) itself,
because the twist of a newform of level \(N\) has level \(Nd\). The largest
\(k\) with \(\mathbb T^0\cap\mathbb T^1\subset2^k\mathbb T^{(d)}\) was not
computed; the stored files hold the operators modulo 2 only. The subsection
on twists of deformations shows that on the factors of this section the twist
cannot exist modulo 8, and that modulo 4 it is what the Galois side predicts:
minus a unipotent matrix has trace 2 modulo 4.

For prime \(d=\ell\) the series of condition 2 is a combination of translates.
Let \(\zeta=e^{2\pi i/\ell}\). For \(f=\sum a_nq^n\),

\[
  \sum_{\chi(n)=-1}a_nq^n=\frac1\ell\sum_{u\bmod\ell}\eta_u\,f(z+u/\ell),
  \qquad\eta_u=\sum_{\chi(b)=-1}\zeta^{-ub},
\]

because \(\frac1\ell\sum_u\eta_u\zeta^{un}\) counts the \(b\equiv n\) with
\(\chi(b)=-1\). Here \(\eta_0=(\ell-1)/2\), and for \(u\ne0\) the number
\(\eta_u\) is one of the two Gaussian periods \((-1\pm\sqrt{\ell^*})/2\),
according to \(\chi(-u)\); they are algebraic integers because
\(\ell^*\equiv1\bmod4\). So the conjecture below asks whether this combination
of translates of a form of level \(N\), a form of level \(N\ell\) with
2-integral coefficients, is congruent modulo 2 to a depleted form of level
\(N\). No argument of this kind was found. The reason on the Galois side why
the twist should act is given in the subsection on twists of deformations,
together with the one case in which the statement is classical: for theta
series of weight one of the field \(k\), the twist by \(\chi_d\) multiplies
the class group character by a genus character and keeps the level.

**Conjecture (Twist grading at squarefree level).**
Let \((N,K_3)\) be as above, \(\mathbb T\) the local factor at \(\bar\rho\) of
the weight 2 Hecke algebra of level \(N\) modulo 2, and \(d>1\) a divisor of
\(N\). Then \(\mathbb T\) has a derivation \(D_d\) with \(D_d(T_p)=T_p\) if
\(\chi_d(p)=-1\) and \(D_d(T_p)=0\) if \(\chi_d(p)=1\), for every prime
\(p\nmid d\). Here \(T_p\) means \(U_p\) for \(p\mid N\), and \(p=2\) is
included.

Suppose the conjecture holds for \(N\) and the \(T_p\) with \(p\nmid N\)
generate \(\mathbb T\), as they do at every level computed below. A derivation
that vanishes on generators is zero, and in characteristic 2 the square of a
derivation and the commutator of two derivations are derivations. So each
\(D_d\) is unique, \(D_d^2=D_d\), the \(D_d\) commute and
\(D_d+D_{d'}=D_{dd'/\gcd(d,d')^2}\). Hence \(\mathbb T\) is graded by the dual
of the group of the characters \(\chi_d\), \(d\mid N\), which has order
\(2^{\omega(N)}\), and \(T_p\) has the degree \(\chi\mapsto\chi(p)\).

An operator \(T_p\) is a unit of \(\mathbb T\) exactly when its eigenvalue is
1. For \(p\nmid2N\) this means that \(\bar\rho(\mathrm{Frob}_p)\) has order 3.
Then \(p\) splits in \(k\), so \(\chi_N(p)=1\). Also \(\chi_N(2)=1\). This
separates prime from composite levels.

- At a prime level the only character is \(\chi_N\). If \(\chi_N(p)=-1\) then
  \(T_p\) has eigenvalue 0. So \(D_N\) maps the generators \(T_p-a_p\) of the
  maximal ideal into it, the part of odd degree lies in the maximal ideal, and
  there is no unit of odd degree. The proposition on free extensions gives
  nothing.
- At a composite level let \(\ell\) be a prime of \(N\). The field
  \(\mathbb Q(\sqrt{\ell^*})\) is not \(k\), so the Galois closure of \(K_3\)
  and \(\mathbb Q(\sqrt{\ell^*})\) generate a field with group
  \(S_3\times\mathbb Z/2\), and by Chebotarev's density theorem there are
  primes \(p\nmid2N\) with \(\bar\rho(\mathrm{Frob}_p)\) of order 3 and
  \(\chi_\ell(p)=-1\). For such \(p\) the operator \(T_p\) is a unit of odd
  degree for \(\chi_\ell\). In the same way the degrees of the units \(T_p\)
  fill the subgroup of the dual that is trivial on \(\chi_N\), of rank
  \(r=\omega(N)-1\). Let \(A_0\) be the part of \(\mathbb T\) of degree 0 for
  the characters unramified at one chosen prime of \(N\). These form a group
  of rank \(r\) that does not contain \(\chi_N\). By the proposition on free
  extensions \(\mathbb T\) is free of rank \(2^r\) over \(A_0\),
  \(\dim\operatorname{soc}A_0=t\), and every slice of \(\mathbb T\) has rank at
  most \(n-2^r(t-1)\).

So if the conjecture and the generation hypothesis hold, a factor at a
composite level falls short of its type bound by at least
\((2^{\omega(N)-1}-1)(t-1)\). Every factor seen has \(t=3\), which gives at
least 2 for two primes and 6 for three. By part 4 of the proposition the
deficit is
\((2^r-1)(t-1)+2^r\delta_0\) when \(A_0\) falls short of its type bound by
\(\delta_0\) and its largest slice rank is the type bound or a square-zero cap.
The operators \(T_2\) and \(U_\ell\) are units as well. For \(d\) prime to
them, \(T_2\) has odd degree for \(\chi_d\) when \(d^*\equiv5\bmod8\), and
\(U_\ell\) when \(\chi_d(\ell)=-1\).

The factors at the following 21 levels were recomputed from modular symbols by
the scripts in [hecke-slice-profiles/replay](hecke-slice-profiles/replay),
with the operators \(T_2\), \(T_p\) for the odd primes \(p\le37\) and
\(U_\ell\) for the primes of \(N\) as named elements: the prime levels 431,
503, 2089 and 4481, the 13 composite database levels, and the levels 5095,
5497, 5543 and 7223, which are not in the database. In the table, \(A_0\) is
the part of degree 0 for \(\chi_\ell\) with \(\ell\) the smallest prime of
\(N\), and for \(\chi_3\) and \(\chi_{13}\) at level 3471. A pair \((d^*,p)\)
means that \(T_2\) or \(U_p\) has odd degree for \(\chi_d\), with \(d\) prime
to \(p\). The next column lists the \(p\le37\) prime to \(2N\) for which
\(T_p\) is a unit of odd degree for the characters that define \(A_0\). The
last two columns give the largest slice rank and the type bound.

| Level | \(n\) | \(e\) | \(w\) | \(T_2\), \(U_\ell\) of odd degree | \(T_p\) of odd degree | \(r\) | \(\dim A_0\) | \(e(A_0)\) | Largest rank of \(A_0\) | Largest rank |
|---|---|---|---|---|---|---|---|---|---|---|
| 431 | 4 | 3 | 1 | none | none | 0 | 4 | 3 | 2 of 2 | 2 of 2 |
| 503 | 4 | 3 | 1 | none | none | 0 | 4 | 3 | 2 of 2 | 2 of 2 |
| 1055 = 5·211 | 24 | 4 | 4 | \((-211,2)\), \((5,2)\) | 3, 7, 17, 23 | 1 | 12 | 4 | 10 of 10 | 20 of 22 |
| 1727 = 11·157 | 16 | 4 | 4 | \((-11,2)\), \((157,2)\) | 7, 29 | 1 | 8 | 4 | 6 of 6 | 12 of 14 |
| 2071 = 19·109 | 8 | 4 | 2 | \((-19,2)\), \((-19,109)\), \((109,2)\), \((109,19)\) | 13, 37 | 1 | 4 | 3 | 2 of 2 | 4 of 6 |
| 2089 | 18 | 4 | 2 | none | none | 0 | 18 | 4 | 16 of 16 | 16 of 16 |
| 2631 = 3·877 | 40 | 4 | 16 | \((-3,2)\), \((877,2)\) | 5, 11, 17 | 1 | 20 | 4 | 18 of 18 | 36 of 38 |
| 2991 = 3·997 | 40 | 4 | 16 | \((-3,2)\), \((997,2)\) | 5, 11, 17, 29 | 1 | 20 | 4 | 18 of 18 | 36 of 38 |
| 3095 = 5·619 | 40 | 4 | 16 | \((-619,2)\), \((5,2)\) | 3, 13, 17 | 1 | 20 | 4 | 18 of 18 | 36 of 38 |
| 3431 = 47·73 | 24 | 5 | 6 | \((-47,73)\), \((73,47)\) | 5, 13, 29 | 1 | 12 | 4 | 10 of 10 | 20 of 22 |
| 3471 = 3·13·89 | 16 | 5 | 4 | \((-267,2)\), \((-267,13)\), \((-3,2)\), \((-3,89)\), \((13,2)\), \((13,89)\), \((89,3)\), \((89,13)\), \((1157,2)\), \((1157,3)\) | \(\chi_{3}\): 5, 11, 23, 29; \(\chi_{13}\): 5, 7, 11, 19, 31 | 2 | 4 | 3 | 2 of 2 | 8 of 14 |
| 3639 = 3·1213 | 28 | 4 | 4 | \((-3,2)\), \((1213,2)\) | 5, 17, 23 | 1 | 14 | 4 | 12 of 12 | 24 of 26 |
| 4031 = 29·139 | 16 | 4 | 4 | \((-139,2)\), \((29,2)\) | 3, 17, 19 | 1 | 8 | 4 | 6 of 6 | 12 of 14 |
| 4087 = 61·67 | 8 | 4 | 2 | \((-67,2)\), \((-67,61)\), \((61,2)\), \((61,67)\) | 7, 11, 31 | 1 | 4 | 3 | 2 of 2 | 4 of 6 |
| 4119 = 3·1373 | 12 | 4 | 2 | \((-3,2)\), \((-3,1373)\), \((1373,2)\), \((1373,3)\) | 5, 29 | 1 | 6 | 3 | 4 of 4 | 8 of 10 |
| 4415 = 5·883 | 8 | 4 | 2 | \((-883,2)\), \((-883,5)\), \((5,2)\), \((5,883)\) | 3, 7, 23, 37 | 1 | 4 | 3 | 2 of 2 | 4 of 6 |
| 4481 | 8 | 4 | 2 | none | none | 0 | 8 | 4 | 6 of 6 | 6 of 6 |
| 5095 = 5·1019 | 40 | 4 | 16 | \((-1019,2)\), \((5,2)\) | 7, 13, 37 | 1 | 20 | 4 | 18 of 18 | 36 of 38 |
| 5497 = 23·239 | 32 | 5 | 6 | \((-239,23)\) | 7, 19, 37 | 1 | 16 | 4 | 14 of 14 | 28 of 30 |
| 5543 = 23·241 | 16 | 4 | 2 | \((-23,241)\), \((241,23)\) | 11, 17, 19, 37 | 1 | 8 | 3 | 6 of 6 | 12 of 14 |
| 7223 = 31·233 | 24 | 4 | 4 | none | 3, 11 | 1 | 12 | 4 | 8 of 10 | 16 of 22 |

**Theorem (Twist gradings of the recomputed factors).**
At each of these 21 levels the following hold for the block of \(T/2T\) whose
eigenvalues are the traces of \(\bar\rho\), with eigenvalue 1 for \(T_2\) and
the \(U_\ell\). Let \(T'\) be the subalgebra generated by the \(T_p\) for the
odd primes \(p\le37\) not dividing \(N\), and \(w=n-\dim T'\).

1. There is exactly one such block. At the 17 database levels it has the
   dimension and Hilbert function of the database table. The named operators
   generate it, \(U_\ell\in T'\) and \((U_\ell-1)^2=0\) for every prime
   \(\ell\) of \(N\), and at the 17 composite levels the block is free over
   \(\mathbb F_2[U_\ell]\).
2. For every divisor \(d>1\) of \(N\) there is exactly one derivation \(D_d\)
   of the block with \(D_d(T_p)=T_p\) if \(\chi_d(p)=-1\) and \(D_d(T_p)=0\) if
   \(\chi_d(p)=1\) for all named primes \(p\nmid d\). It satisfies
   \(D_d^2=D_d\), and \(D_d+D_{d'}=D_{dd'/\gcd(d,d')^2}\).
3. A named operator is a unit exactly when its eigenvalue is 1, and it then
   has odd degree for \(\chi_d\), \(d\) prime to it, exactly when \(\chi_d\)
   takes the value \(-1\) on it. At each of the 17 composite levels some
   \(T_p\) with \(p\le37\) prime to \(2N\) is a unit of odd degree, and the
   degrees of the named units have rank \(r=\omega(N)-1\). At the four prime
   levels no named unit has odd degree.
4. The block is free of rank \(2^r\) over \(A_0\), which has socle dimension
   3, and its largest slice rank over every extension field is \(2^r\) times
   that of \(A_0\). At 16 of the 17 composite levels \(A_0\) attains its type
   bound. At level 7223 the largest slice rank of \(A_0\) is 8, two less than
   its type bound, and \(A_0\) has a subspace of dimension 8 on which all
   products vanish. So the deficit is 2 at the fifteen other levels with two
   primes, 6 at level 3471 and 6 at level 7223.
5. Level 7223 is the only one of the 17 composite levels at which \(T_2\) and
   every \(U_\ell\) have even degree for all characters prime to them.
6. For a prime \(\ell\) of \(N\) the operator \(U_\ell\) is homogeneous for
   \(\chi_\ell\), which is ramified at \(\ell\), at the levels and primes
   \((1727,11)\), \((2071,19)\), \((2991,3)\), \((3095,619)\), \((4087,67)\),
   \((4119,1373)\), \((4415,883)\) and \((5095,1019)\), and at no other of the
   21 levels.
7. \(T'\) has embedding dimension \(e-1\), and the largest ideal of the block
   that lies in \(T'\) has dimension \(n-2w\). The socle of \(T'\) has
   dimension 2, except at level 5497, where it has dimension 3. At the 17 of
   these levels with \(D<0\) and \(\operatorname{Cl}(K_3)\) of odd order, \(w\)
   is the order of the 2-Sylow subgroup of \(\operatorname{Cl}(k)\). At levels
   2089 and 4481, where \(D>0\), \(w=2\), and at level 5497, where \(D>0\),
   \(w=6\); in these three cases both class groups have odd order. At level
   3431, \(w=6\), \(\operatorname{Cl}(k)\) is cyclic of order 66 and
   \(\operatorname{Cl}(K_3)\) has order 2.
8. At the 13 composite database levels neither \(T_2-1\) nor any
   \(U_\ell-1\) lies in \(X\). So the square-zero ideal generated by
   \(U_\ell-1\), of dimension \(n/2\), lies in no tight ideal.
9. The gradings of item 2 are a grading of the entire block by the dual of
   the group of the characters \(\chi_d\), \(d\mid N\): the common eigenspaces
   of the \(D_\ell\), \(\ell\mid N\), have dimensions that add up to \(n\), the
   unit lies in degree 0, the product of any two elements of a basis of
   homogeneous elements lies in the degree of the sum, and the block is
   generated by \(T_2\) and the \(T_p\) with \(p\le37\) prime to \(N\), which
   are homogeneous of degree \(\chi\mapsto\chi(p)\). This check does not use
   that the \(D_d\) are derivations, and it is separate from the agreement
   with the named operators in item 2.
10. Let \(\chi\) be one of the characters of discriminant \(-4d^*\), \(8d^*\)
    or \(-8d^*\) with \(d\mid N\), which are ramified at 2. The block has no
    derivation with \(D(T_p)=T_p\) if \(\chi(p)=-1\) and \(D(T_p)=0\) if
    \(\chi(p)=1\) for the named odd primes \(p\) prime to \(d\), even with no
    condition on \(T_2\). These are 240 characters at the 21 levels.

*Proof.* The checker recomputes each item from the stored blocks. For item 4
it finds the largest slice rank of \(A_0\) over \(\mathbb F_2\) by running
through all functionals on the square of its maximal ideal, and at level 7223
it exhibits the subspace. Part 4 of the proposition on free extensions then
gives the largest slice rank of the block. At the 17 database levels this
agrees with the theorem on the top slice rank, and at all 21 levels a sampled
form attains it. ∎

Items 2 to 4 are the conjecture and its consequences at these levels, for the
named primes. They account for the deficit at all 13 composite database
levels and give its value. Item 8 rules out an earlier guess, that the ideal
\((U_\ell-1)\) of the Atkin–Lehner sign accounts for the cap. Item 10 says
that the group of characters that grade the factor is no larger than the
conjecture states: the gradings by \((\mathbb Z/8)^\times\) of Deo and
Medvedovsky, on the algebra of all weights, have no counterpart in weight 2.

The gradings are a property of these factors and are not shared by every
block. Level 3471 has a second non-Gorenstein block, of dimension 25 and socle
dimension 4, in which every \(T_p\) with \(p\) prime to \(2N\) is nilpotent;
it has none of the seven derivations. The theorem on the conductor law in the
next subsection says which derivations the other stored blocks have. The same
subsection gives a reading of item 6: the element \(D_\ell(U_\ell)\) measures
how far Frobenius at \(\ell\) is from a scalar.

### Twists of deformations

This subsection works on the Galois side. Its statements, in order:

- quadratic twists grade a deformation ring modulo 2, and the honest twist
  acts on it modulo 4 (proved);
- the condition of unipotent inertia at a prime of \(N\) is compatible with
  both (proved), which is why these twists act on these factors and not on
  others, as a computation on the stored blocks confirms;
- \(e\le\omega(N)+\dim\operatorname{Sel}_2(K_3)\), with a description of the
  cotangent space of the anemic Hecke algebra by residue symbols in \(K_3\)
  (proved from quoted facts, and tested on the stored blocks);
- for \(D<0\), a quotient of the factor of dimension twice the order of the
  2-Sylow subgroup of \(\operatorname{Cl}(k)\), built from theta series of
  weight one, on which the gradings exist; it gives \(e\ge\omega(N)\)
  (proved from quoted facts).

The conjecture on twist gradings is not proved; what is missing is stated at
the end. A quadratic character is written \(\chi=(-1)^c\) with \(c\) a
homomorphism to \(\mathbb Z/2\).

**Proposition (Quadratic twists grade a deformation ring).**
Let \(\Gamma\) be a profinite group, \(c:\Gamma\to\mathbb Z/2\) a continuous
homomorphism, \(\mathbb F\) a finite field of characteristic 2 with ring of
Witt vectors \(W\), and \(\bar\rho:\Gamma\to\mathrm{GL}_2(\mathbb F)\) a
continuous representation. Let \(R\) be a complete local noetherian
\(W\)-algebra with residue field \(\mathbb F\) and
\(\rho:\Gamma\to\mathrm{GL}_2(R)\) a lift of \(\bar\rho\) that is universal for
the lifts of \(\bar\rho\) with a fixed determinant \(\delta\). Then
\(R=R_0\oplus R_1\) is graded by \(\mathbb Z/2\) as a \(W\)-algebra, and every
matrix entry of \(\rho(g)\) lies in \(R_{c(g)}\). The same holds for a universal
deformation ring, with the traces of \(\rho(g)\) in place of the entries. For
several homomorphisms \(c\) the projections commute, so they give a grading by
a power of \(\mathbb Z/2\).

*Proof.* Put \(R'=R[z]/(z^2-1)\). Since \((z-1)^2=-2(z-1)\), the element
\(z-1\) is topologically nilpotent, so \(R'\) is a complete local noetherian
\(W\)-algebra with residue field \(\mathbb F\). The map \(\psi=z^c\) is a
character of \(\Gamma\) with values in \(R'\), with \(\psi^2=1\) and trivial
reduction. So \(\psi\rho\) is a lift of \(\bar\rho\) to \(R'\) with determinant
\(\psi^2\delta=\delta\), and there is a unique homomorphism
\(\alpha:R\to R'\) of local \(W\)-algebras with
\(\alpha(\rho(g))=z^{c(g)}\rho(g)\), entry by entry. Write
\(\alpha(x)=\alpha_0(x)+\alpha_1(x)z\) with \(W\)-linear maps
\(\alpha_0,\alpha_1:R\to R\). Composing \(\alpha\) with \(z\mapsto1\) gives the
homomorphism that belongs to \(\rho\) itself, the identity, so
\(\alpha_0+\alpha_1=1\). Two homomorphisms from \(R\) to
\(R[z,z']/(z^2-1,z'^2-1)\) belong to the lift \((zz')^c\rho\) and are therefore
equal: apply \(\alpha\) with the variable \(z'\) to the coefficients of
\(\alpha(x)\), or substitute \(zz'\) for \(z\) in \(\alpha(x)\). Comparing the
coefficients of \(1,z,z',zz'\) gives \(\alpha_0^2=\alpha_0\),
\(\alpha_1^2=\alpha_1\) and \(\alpha_0\alpha_1=\alpha_1\alpha_0=0\). So
\(R=R_0\oplus R_1\) with \(R_i=\alpha_i(R)\), and \(x\in R_i\) exactly when
\(\alpha(x)=xz^i\). Since \(\alpha\) is a ring homomorphism,
\(R_iR_j\subset R_{i+j}\), and \(\alpha(\rho(g))=z^{c(g)}\rho(g)\) says that the
entries of \(\rho(g)\) lie in \(R_{c(g)}\). For a universal deformation ring the
same argument applies to deformations, and the traces do not depend on the
lift in a deformation. For two homomorphisms \(c,c'\) the lift
\(z^cz'^{c'}\rho\) shows that the two maps \(\alpha\) commute. ∎

In other words the twists by \(\psi\) are an action of the group scheme
\(\mu_2\) on the space of lifts, and an action of \(\mu_2\) on an affine scheme
is a grading of its ring by \(\mathbb Z/2\). Modulo 2 put \(z=1+\epsilon\);
then \(\epsilon^2=0\) and \(\alpha(x)=x+D(x)\epsilon\) with \(D=\alpha_1\) the
derivation of part 3 of the proposition on free extensions. A quotient
\(R/I\) inherits the grading exactly when \(I\) is homogeneous, for instance
when \(I\) is generated by homogeneous elements. If \(R/I\) is universal for a
condition on lifts, this means that the condition is preserved by
\(\rho\mapsto z^c\rho\).

Putting \(z=-1\) in place of \(z=1+\epsilon\) gives the twist itself:
\(\theta=\alpha_0-\alpha_1\) is an involution of the ring \(R\) with
\(\theta(\rho(g))=(-1)^{c(g)}\rho(g)\), it is \(+1\) on \(R_0\) and \(-1\) on
\(R_1\), and \(\theta=1-2\alpha_1\). An ideal \(I\) is stable under \(\theta\)
exactly when \(2\alpha_1(I)\subset I\). So \(\theta\) acts on more quotients
than the grading does, and on \(R/(4,I)\) it acts as soon as
\(\alpha_1(I)\subset(2,I)\), that is, as soon as \((2,I)\) is homogeneous.

**Lemma (Unipotent inertia at a prime of the level).**
Let \(\ell\) be an odd prime, \(\Gamma\) the absolute Galois group of
\(\mathbb Q_\ell\), and \(\bar\rho:\Gamma\to\mathrm{GL}_2(\mathbb F_2)\) a
representation under which inertia has image of order 2. Let \(\tau\) be an
element of inertia whose image generates the pro-2 part of tame inertia,
\(\sigma\) a lift of Frobenius, \(\delta\) the 2-adic cyclotomic character,
\(R\) the universal ring for lifts of \(\bar\rho\) with determinant \(\delta\),
and \(R^{\mathrm u}=R/(\operatorname{tr}\rho(\tau)-2)\).

1. \(R^{\mathrm u}\cong\mathbb Z_2[[x_1,x_2,x_3]][\nu]/(\nu^2-1)\). Over
   \(R^{\mathrm u}\) the matrix \(n=\rho(\tau)-1\) has square zero and a unit
   entry, the coinvariants of inertia form a free module of rank 1, and
   \(\nu\) is the scalar by which every lift of Frobenius acts on them.
2. For every continuous \(c:\Gamma\to\mathbb Z/2\), ramified or not, the ideal
   \((2,\operatorname{tr}\rho(\tau)-2)\) of \(R\) is homogeneous for the
   grading of the proposition. So \(R^{\mathrm u}/2\) is graded.
3. In \(R^{\mathrm u}/2\) write \(\rho(\sigma)=\nu+sn\). If \(c\) is
   unramified, \(D(\nu)=c(\sigma)\nu\). If \(c\) is ramified,
   \(D(\nu)=c(\sigma)\nu+s\). In the second case \(\nu\) is homogeneous exactly
   when \(\rho(\sigma_0)\) is the scalar \(\nu\) for one of the two lifts of
   Frobenius \(\sigma_0\in\{\sigma,\sigma\tau\}\), and its degree is then
   \(c(\sigma_0)\).
4. If \(c\) is ramified and \(I\) is a homogeneous ideal of \(R/2\) modulo
   which \(\rho(\tau)=1\), then \(I\) is the unit ideal.

*Proof.* The group \(\bar\rho(\Gamma)\) normalises the image of inertia, a
subgroup of order 2 of \(\mathrm{GL}_2(\mathbb F_2)=S_3\), so it has order 2.
For an artinian local ring \(B\) with residue field \(\mathbb F_2\) the kernel
of \(\mathrm{GL}_2(B)\to\mathrm{GL}_2(\mathbb F_2)\) is a 2-group. So every lift
to \(B\) factors through the maximal pro-2 quotient of \(\Gamma\). By the
structure of the tame quotient, which is quoted, that group is topologically
generated by \(\sigma\) and \(\tau\) with the one relation
\(\sigma\tau\sigma^{-1}=\tau^\ell\). Choose the basis in which
\(\bar\rho(\tau)\) is upper unitriangular. Let \(\rho\) be a lift to \(B\) with
\(\operatorname{tr}\rho(\tau)=2\) and \(n=\rho(\tau)-1\). Then
\(\operatorname{tr}n=0\), and \(\det\rho(\tau)=1\) gives \(\det n=0\), so
\(n^2=0\). Its upper right entry \(b\) is a unit, its diagonal entries are
\(a,-a\) with \(a\) in the maximal ideal, and its lower left entry is
\(-a^2/b\). Put \(w=e_2\) and \(v=nw\). Then \(v,w\) is a basis, \(nv=0\) and
\(nw=v\). The relation says \(\rho(\sigma)n=\ell n\rho(\sigma)\), which in this
basis means that \(\rho(\sigma)\) is upper triangular with diagonal entries
\(\ell\nu,\nu\); its determinant is \(\ell\), so \(\nu^2=1\). Conversely \(a\),
\(b\), the upper right entry \(q\) of \(\rho(\sigma)\) and a \(\nu\) with
\(\nu^2=1\) give a lift. This proves 1; the coinvariants \(B^2/nB^2\) are
spanned by \(w\), on which \(\tau\) acts trivially and \(\sigma\) by \(\nu\).

For 2, \(\operatorname{tr}\rho(\tau)\) is homogeneous by the proposition, and
\((2,\operatorname{tr}\rho(\tau)-2)=(2,\operatorname{tr}\rho(\tau))\).

For 3 let \(B\) have characteristic 2, so that \(\rho(\sigma)=\nu+qn\) and
\(s=q\), and let \(\rho'=z^c\rho\) over \(B[\epsilon]/(\epsilon^2)\). If
\(c(\tau)=0\), then \(n\) and the basis are unchanged and \(\nu\) becomes
\(z^{c(\sigma)}\nu=\nu+c(\sigma)\nu\epsilon\). If \(c(\tau)=1\), then
\(n'=z\rho(\tau)-1=\epsilon+(1+\epsilon)n\), so \(n'w=\epsilon w+(1+\epsilon)v\)
and \(n'v=\epsilon v=\epsilon\,n'w\). The coinvariants are the quotient by
\(n'w\); they are spanned by \(w\), and \(v\equiv\epsilon w\) in them. Hence
\(\rho'(\sigma)w=z^{c(\sigma)}(\nu w+sv)\equiv(1+c(\sigma)\epsilon)(\nu+s\epsilon)w\),
and \(\nu\) becomes \(\nu+(c(\sigma)\nu+s)\epsilon\). Since \(\alpha(\nu)=\nu+D(\nu)\epsilon\), these are the formulas.
Replacing \(\sigma\) by \(\sigma\tau\) changes \(c(\sigma)\) to \(c(\sigma)+1\)
and \(s\) to \(s+\nu\), because \((\nu+sn)(1+n)=\nu+(s+\nu)n\). So
\(D(\nu)\in\{0,\nu\}\) exactly when \(s=0\) for one of the two choices.

For 4, the upper left entry of \(\rho(\tau)\) has degree 1 and the element 1
has degree 0. A homogeneous ideal that contains their difference contains
both. ∎

What the lemma says about the Hecke factors has three parts, of different
standing.

*Why the twist direction survives at a prime of \(N\).* For the factors of
this section \(\bar\rho\) is ramified at every prime \(\ell\) of \(N\), with
inertia of order 2. Every newform of level \(N\) has unipotent inertia at
\(\ell\), which is the condition \(\operatorname{tr}\rho(\tau)=2\), and by part
1 no further condition is needed: \(R^{\mathrm u}\) is flat over
\(\mathbb Z_2\), its two components \(\nu=1\) and \(\nu=-1\) are the special
representation and its unramified quadratic twist, and \(\nu\) is the
eigenvalue of \(U_\ell\). This also gives \((U_\ell-1)^2=0\) modulo 2. By part
2 the condition modulo 2 is preserved by the twist by every quadratic
character, including \(\chi_\ell\), which is ramified at \(\ell\). Integrally
it is not preserved: \(\operatorname{tr}\rho(\tau)\) has degree 1 and the
number 2 has degree 0.

*The twist modulo 4.* By part 2 and the remark before the lemma, the twist
\(\theta\) by a character ramified at \(\ell\) acts on
\(R^{\mathrm u}/4\). Directly: \(\theta(\operatorname{tr}\rho(\tau)-2)=
-(\operatorname{tr}\rho(\tau)-2)-4\), because minus a unipotent matrix has
trace \(-2\), which is 2 modulo 4. It does not act on \(R^{\mathrm u}/8\):
\(R^{\mathrm u}\) is flat over \(\mathbb Z_2\) by part 1, so 4 does not lie in
\((8,\operatorname{tr}\rho(\tau)-2)\). So for a newform \(f\) of level \(N\)
in one of the factors and \(d\mid N\), the representation of the twist
\(f\otimes\chi_d\), a newform of level \(Nd\), satisfies modulo 4 all the local
conditions of level \(N\): it is unramified outside \(2N\), has unipotent
inertia modulo 4 at the primes of \(N\), and at 2 it is an unramified twist of
the representation of \(f\). Conditions 4 and 5 of the proposition on the
twist modulo 4 therefore say that these twists can be lowered from level
\(Nd\) to level \(N\) modulo 4, as systems of eigenvalues with their
multiplicities; this is what an isomorphism of the Hecke algebra with a
deformation ring would give modulo 4. Modulo 8 the automorphism of condition 4
cannot exist on the localisation at such a factor, given the representation
over \(T'\) of fact (a) below: Frobenius elements are dense, so there is a
prime \(p\) with \(\chi_d(p)=-1\) and \(T_p\equiv\operatorname{tr}\rho(\tau)=2\)
modulo 8, and \(\theta(T_p)=-T_p\) with \(\theta(2)=2\) would give
\(4\equiv0\) modulo 8 in a ring without torsion. So on these factors the
twist can exist modulo 4 and never modulo 8, which answers the question of
the largest \(k\) left open after that proposition. The literature on level
lowering modulo prime powers was not consulted.

*Why it is lost where \(\bar\rho\) is unramified.* On a form that is old at
\(\ell\) inertia at \(\ell\) acts trivially. By part 4 a condition that
includes \(\rho(\tau)=1\) is not preserved by a twist that is ramified at
\(\ell\). This is the situation of Deo and Medvedovsky: \(1\oplus1\) is
unramified at \(N\), their condition of level \(N\) shape is
\(t(d\tau)=t(d)\), whose two sides have different degrees for a character
ramified at \(N\), and they find that the grading by
\(\mathbb F_N^\times/(\mathbb F_N^\times)^2\) is lost. For a block of
\(\mathbb T/2\mathbb T\) whose \(\bar\rho\) is irreducible and unramified at a
prime \(\ell\) of \(N\), the lemma does not decide whether a grading by
\(\chi_\ell\) can exist, because such a block can contain forms that are new
at \(\ell\) beside the old ones. The computation below finds that it never
does.

*The operator \(U_\ell\) for its own character.* If the grading of a factor is
induced from a deformation ring as in part 2, then part 3 gives
\(D_d(U_\ell)=U_\ell\) or \(0\) according to \(\chi_d(\ell)\) for \(d\) prime
to \(\ell\), as observed, and for \(\ell\mid d\) it gives
\(D_d(U_\ell)=c(\sigma)U_\ell+s\), where \(s\) is defined by
\(\rho(\sigma)=U_\ell+s(\rho(\tau)-1)\) on a decomposition group at \(\ell\).
So \(U_\ell\) is homogeneous for a character ramified at \(\ell\) exactly when
a Frobenius of one of the two ramified quadratic extensions of
\(\mathbb Q_\ell\) acts as a scalar on the representation carried by the
factor. This is a reading of item 6 of the theorem above. It was not tested:
the stored files do not contain the matrices of \(\rho\).

**Theorem (Conductor law on the stored blocks).**
The files of the named operators at the 21 levels hold 51 blocks of
\(T/2T\). [block_fields.json](hecke-slice-profiles/data/block_fields.json)
lists, for each of these levels, the non-cyclic cubic fields whose
discriminant has absolute value \(d\) or \(4d\) for a divisor \(d>1\) of
\(N\).

1. In 19 blocks every \(T_p\) with \(p\le37\) prime to \(2N\) has eigenvalue
   0. Each of the other 32 blocks has, for those \(p\), the eigenvalues of
   exactly one field of the list: eigenvalue 1 when the cubic polynomial has
   no root modulo \(p\).
2. Let \(d>1\) divide \(N\). One of these 32 blocks has a derivation with
   \(D(T_p)=T_p\) if \(\chi_d(p)=-1\) and \(D(T_p)=0\) if \(\chi_d(p)=1\), for
   all named primes \(p\nmid d\), exactly when \(d\) divides the odd part of
   the discriminant of its field, that is, when the representation of the
   field is ramified at every prime of \(d\).
3. For 23 of the 32 blocks the odd part is \(N\): the 21 factors of the
   previous theorem, and one more block each at levels 5095 and 5497, whose
   fields have discriminants \(4\cdot5095\) and \(-4\cdot5497\). For the other
   9 the odd part is a proper divisor of \(N\): 157 at level 1727, 19 at 2071,
   267 and 1157 at 3471, 29 at 4031, 67 at 4087, 1373 at 4119, 883 at 4415
   and 233 at 7223.
4. Of the 19 blocks of item 1, 14 have such a derivation for \(d=N\) and for
   no other \(d\), and the blocks at levels 3431, 3471, 5497, 5543 and 7223
   have none.

*Proof.* The checker recomputes the items from the stored blocks and the
list. ∎

The list was made by `nflist` of PARI/GP with
[block_fields.gp](hecke-slice-profiles/fingerprint/block_fields.gp); its
completeness was not examined. The match in item 1 uses the eigenvalues at the
eleven or twelve primes \(p\le37\) prime to \(2N\). That the residual
representation of the block is the one of the matched field is not proved by
this. Item 2 was predicted from the lemma before the computation: existence
where \(\bar\rho\) is ramified, as in the conjecture, and failure where it is
unramified. The prediction was not written to a file first, so this order
rests on this note. Item 2 extends the conjecture on twist gradings in two
directions: to factors in which 2 is ramified in the cubic field, four of
them with \(T_2\) nilpotent, and to factors whose representation has a
conductor smaller than \(N\), where the characters that grade are those of
conductor dividing the conductor of \(\bar\rho\). Item 4 concerns blocks of
the kind studied by Deo and Medvedovsky and is recorded without
interpretation.

**Lemma (Flat modules of order 4).**
Call a finite module under the Galois group of \(\mathbb Q_2\) flat if it is
the group of points of a finite flat commutative group scheme over
\(\mathbb Z_2\). Two facts are quoted. (i) The schematic closure, in a finite
flat group scheme \(\mathcal G\) over \(\mathbb Z_2\), of a stable subgroup of
its points is a finite flat closed subgroup scheme \(\mathcal H\), and
\(\mathcal G/\mathcal H\) is finite flat (Raynaud). (ii) A finite flat group
scheme of order 2 over \(\mathbb Z_2\) is \(\mathbb Z/2\) or \(\mu_2\) (Oort
and Tate).

1. Submodules and quotients of flat modules are flat.
2. Let \(E\) be a flat module of order 4 that is killed by 2, with trivial
   action on a subgroup \(E'\) of order 2 and on \(E/E'\), and let
   \(h\in\operatorname{Hom}(G_{\mathbb Q_2},\mathbb F_2)
   =\mathbb Q_2^\times/\mathbb Q_2^{\times2}\) be its class as an extension.
   Then \(h\) is the class of a unit.

*Proof.* Part 1 is (i). For part 2 let \(\mathcal G\) be a model of \(E\),
\(\mathcal H\) the closure of \(E'\) and \(\mathcal Q=\mathcal G/\mathcal H\).
By (ii) each of the two is \(\mathbb Z/2\) or \(\mu_2\). If both are
\(\mathbb Z/2\), then \(\mathcal G\) is étale, \(E\) is unramified and \(h\) is
the class of 1 or of 5. If both are \(\mu_2\), the Cartier dual of
\(\mathcal G\) is étale; its points are \(\operatorname{Hom}(E,\mu_2)\), an
extension with the same class \(h\), which is again unramified. If
\(\mathcal H=\mu_2\) and \(\mathcal Q=\mathbb Z/2\), the fibre of
\(\mathcal G\to\mathcal Q\) over the section 1 is a torsor under \(\mu_2\)
over \(\mathbb Z_2\) for the flat topology. By the Kummer sequence and the
vanishing of the Picard group of \(\mathbb Z_2\) it is the torsor
\(x^2=u\) of a unit \(u\), and \(h\) is the character by which the Galois
group permutes its two points, the class of \(u\). If
\(\mathcal H=\mathbb Z/2\) and \(\mathcal Q=\mu_2\), let \(\mathcal G^0\) be
the connected component, a finite flat subgroup scheme with étale quotient;
this is quoted. It is not trivial, because \(\mathcal Q\) is not étale, and it
meets \(\mathcal H\) trivially, because the two points of the special fibre
of \(\mathcal H\) are distinct. So \(\mathcal G^0\to\mathcal Q\) is an
isomorphism, the extension splits and \(h=0\). ∎

**Proposition (Upper bound for the embedding dimension).**
Let \((N,K_3)\) be as in this section and \(\mathbb T\) the local factor at
\(\bar\rho\) of the weight 2 Hecke algebra of level \(N\) modulo 2. Assume the
facts (a) to (c) below and the two facts quoted in the lemma. Then the image
\(T''\) in \(\mathbb T\) of the algebra generated by the \(T_p\),
\(p\nmid2N\), contains every \(U_\ell\) and has embedding dimension at most
\(\omega(N)+\dim\operatorname{Sel}_2(K_3)-1\), and

\[
  e(\mathbb T)\le\omega(N)+\dim\operatorname{Sel}_2(K_3).
\]

The facts are standard. They are quoted from memory, were not checked against
their sources for this note, and are not proved here.

- (a) Let \(T'\) be the completion, at the maximal ideal of the factor, of the
  ring generated by the \(T_p\), \(p\nmid2N\), on the cusp forms of weight 2
  and level \(N\). It is a subring of the product of the coefficient rings of
  the eigenforms in the factor. Since \(\bar\rho\) is absolutely irreducible,
  there is a representation \(\rho\) of \(G_{\mathbb Q,2N}\) over \(T'\) that
  lifts \(\bar\rho\), with \(\operatorname{tr}\rho(\mathrm{Frob}_p)=T_p\) and
  determinant the cyclotomic character (Carayol).
- (b) The eigenforms in the factor are newforms of level \(N\), because
  \(\bar\rho\) has conductor \(N\). For each of them and each prime \(\ell\)
  of \(N\), inertia at \(\ell\) acts unipotently and Frobenius acts on the
  coinvariants of inertia by the eigenvalue of \(U_\ell\).
- (c) The representation \(\rho\otimes\mathbb Q\) is a direct summand of the
  rational 2-adic Tate module of the Jacobian \(J_0(N)\) (Eichler and
  Shimura), and \(J_0(N)\) has good reduction at 2 (Igusa), so that the
  Galois modules \(J_0(N)[2^m]\) are flat at 2 in the sense of the lemma.

*Proof.* By (a) and (b), \(\operatorname{tr}\rho(\tau)=2\) for \(\tau\) as in
the lemma on unipotent inertia at each prime \(\ell\) of \(N\), since this
holds at every eigenform and \(T'\) is a subring of the product. By part 1 of
that lemma, applied to the artinian quotients of \(T'\), the coinvariants of
inertia at \(\ell\) are free of rank 1 and Frobenius acts on them by an
element \(\nu_\ell\) of \(T'\), which by (b) is \(U_\ell\) at every eigenform.
The eigenforms of the anemic algebra in the factor are newforms of level
\(N\), so they are eigenforms of \(U_\ell\) and span the forms of the factor;
hence \(U_\ell=\nu_\ell\) lies in the image of \(T'\), and \(\mathbb T\) is
generated by \(T''\) and \(T_2\). Let \(V\) be the cotangent space of \(T''\)
and \(B=\mathbb F_2\oplus V\) the quotient of \(T''\) by the square of its
maximal ideal. The maximal ideal of \(\mathbb T\) is generated by that of
\(T''\) and \(T_2-1\), so \(e(\mathbb T)\le\dim V+1\).

For a nonzero functional \(\lambda\) on \(V\) let \(\rho_\lambda\) be the
image of \(\rho\) over \(\mathbb F_2[\epsilon]/(\epsilon^2)\) under
\(T'\to B\) and \(1\oplus\lambda\epsilon\). It is a lift of \(\bar\rho\) that
is unramified outside \(2N\), has determinant 1 and satisfies
\(\operatorname{tr}\rho_\lambda(\tau)=0\) at the primes of \(N\). It is flat
at 2: let \(L=T'^2\) be the lattice of \(\rho\), \(L'=\mathfrak aL\) for the
kernel \(\mathfrak a\) of \(T'\to\mathbb F_2[\epsilon]\), so that
\(\rho_\lambda=L/L'\), let \(\Lambda_0\) be the Tate module of \(J_0(N)\) and
\(M\) a stable lattice in a complement of \(\rho\otimes\mathbb Q\), which
exists by (c). For large \(m\),
\(2^m\Lambda_0\subset L'\oplus M\subset L\oplus M\subset2^{-m}\Lambda_0\), so
\(L/L'\) is a quotient of a submodule of
\(2^{-m}\Lambda_0/2^m\Lambda_0\simeq J_0(N)[2^{2m}]\), and part 1 of the lemma
on flat modules applies. If \(\rho_\lambda\) is conjugate to the constant
lift, its traces are those of \(\bar\rho\), so \(\lambda\) vanishes on the
classes of the \(T_p-\operatorname{tr}\bar\rho(\mathrm{Frob}_p)\), which span
\(V\). So \(\dim V\) is at most the dimension of the space \(\mathcal T\) of
such lifts up to conjugation.

A lift is \((1+\epsilon\varphi)\bar\rho\) with \(\varphi\) a cocycle with
values in the matrices of trace zero, \(M^0\), and two lifts are conjugate
when the cocycles differ by the coboundary of a matrix. So \(\mathcal T\) is a
subspace of \(H^1(G_{\mathbb Q,2N},M^0)/\langle\kappa\rangle\), where
\(\kappa\) is the class of the coboundary of a matrix of trace 1. Under
\(S_3=\mathrm{GL}_2(\mathbb F_2)\) the space \(M^0\) is the permutation module
on the three nilpotent matrices, which correspond to the three lines of
\(\mathbb F_2^2\), so it is induced from the trivial module of
\(G_{K_3}\). By Shapiro's lemma
\(H^1(G_{\mathbb Q},M^0)=H^1(G_{K_3},\mathbb F_2)=K_3^\times/K_3^{\times2}\).
The class \(\kappa\) is the class of the character \(\chi_D\) with values in
the scalar matrices, because the twist of \(\bar\rho\) by \(\chi_D\) is
isomorphic to \(\bar\rho\); it corresponds to the class of \(D\), which is not
a square in \(K_3\).

The properties of \(\rho_\lambda\) translate as follows for the class \(x\) of
\(K_3^\times/K_3^{\times2}\). Unramified outside \(2N\): the valuation of \(x\)
is even at the primes not above \(2N\). At a prime \(\ell\) of \(N\) write
\(\ell=\mathfrak p_1\mathfrak p_2^2\). The nilpotent matrix
\(\bar\rho(\tau)-1\) is fixed by \(\bar\rho(\tau)\) and belongs to
\(\mathfrak p_1\); the other two are exchanged and belong to
\(\mathfrak p_2\). The condition \(\operatorname{tr}\rho_\lambda(\tau)=0\) is
\(\operatorname{tr}(\varphi(\tau)(\bar\rho(\tau)-1))=0\), which says that the
two coefficients of \(\varphi(\tau)\) at the exchanged matrices are equal.
Their sum is the value at \(\tau^2\) of the homomorphism at
\(\mathfrak p_2\), and \(\tau^2\) generates the pro-2 tame inertia there. So
the valuation of \(x\) at \(\mathfrak p_2\) is even, and there is no condition
at \(\mathfrak p_1\). At 2, which splits completely, \(\varphi\) restricted to
a decomposition group is a homomorphism to \(M^0\). For a vector \(u\) of
\(\mathbb F_2^2\) and a functional \(\mu\) on \(\mathbb F_2^2\), the module
\(\rho_\lambda\) has the subquotient
\((\mathbb F_2u+\epsilon\mathbb F_2^2)/\epsilon\ker\mu\), of order 4, an
extension of \(\mathbb F_2\) by \(\mathbb F_2\) with class
\(g\mapsto\mu(\varphi(g)u)\). It is flat by part 1 of the lemma on flat
modules, so its class is a unit class by part 2. The unit classes form a
subgroup, and the functions \(\varphi\mapsto\mu(\varphi u)\) span the linear
functions of \(\varphi\). So the three coefficients of \(\varphi\) at the
nilpotent matrices, which are the images of \(x\) in the three completions at
2, are unit classes, and \(x\) has even valuation at the primes above 2.

Let \(X\) be the group of the classes with even valuation at every prime
other than the primes \(\mathfrak p_1\). Then \(\mathcal T\) lies in the image
of \(X\). The valuations at the primes \(\mathfrak p_1\) map \(X\) onto
\((\mathbb Z/2)^{\omega(N)}\), because \(\ell\) has valuations 1 and 2 at the
two primes above it, with kernel \(\operatorname{Sel}_2(K_3)\); and \(X\)
contains \(D\). So
\(\dim V\le\dim\mathcal T\le\dim X-1=\dim\operatorname{Sel}_2(K_3)+\omega(N)-1\).
∎

The proof was reread step by step in a later session. The lemma on flat
modules replaces two facts that had been quoted more loosely, the argument for
flatness of \(\rho_\lambda\) and for \(U_\ell\in T''\) was written out, and no
error was found. The rereading was done inside this project and not by an
independent reader, and (a), (b), (c) and the facts quoted in the lemma were
not compared with their sources. Two remarks on scope. The proof does not use
that \(T_2\) has eigenvalue 1. And \(T''\) is a quotient of \(T'/2T'\), which
may be a proper quotient.

The bound is an equality at all 157 factors computed. The classes
\(\ell^*\), \(\ell\mid N\), lie in \(X\); they are the first-order twists by
the \(\chi_\ell\), and modulo \(D\) they span \(\omega(N)-1\) dimensions. The
proof gives more than the dimension: it says what the classes of the Hecke
operators in the cotangent space are.

**Corollary (Cotangent space and residue symbols).**
In the setting of the proposition and under the same facts, let \(X\) be the
group of its proof. For \(x\in X\) and a prime \(p\nmid2N\) put \([x,p]=0\) if
\(p\) splits completely in \(K_3\); otherwise let \(\mathfrak q\) be the prime
of \(K_3\) above \(p\) of degree 2 or 3, and put \([x,p]=1\) if \(x\), divided
by an even power of a uniformiser, is not a square in the residue field of
\(\mathfrak q\), and \([x,p]=0\) if it is. For a prime \(\ell\) of \(N\)
define \([x,\ell]\) in the same way at the ramified prime \(\mathfrak p_2\)
above \(\ell\). Then \([D,p]=[D,\ell]=0\), and there is an injective linear
map \(\lambda\mapsto x_\lambda\) from the dual of the cotangent space \(V\) of
\(T''\) to \(X/\langle D\rangle\) with

\[
  \lambda(T_p-a_p)=[x_\lambda,p],\qquad\lambda(U_\ell-1)=[x_\lambda,\ell],
\]

where \(a_p\) is the trace of \(\bar\rho(\mathrm{Frob}_p)\). So \(T_p\) lies
in the square of the maximal ideal of \(T''\) when \(p\) splits completely in
\(K_3\), and a combination of the \(T_p-a_p\) and \(U_\ell-1\) lies in it
whenever the same combination of the symbols vanishes on \(X\). If
\(e(T'')=\dim X-1\), the map is an isomorphism and the converse holds.

*Proof.* The map is \(\lambda\mapsto\varphi_\lambda\) of the proof above, and
\(\lambda(T_p-a_p)\) is the coefficient of \(\epsilon\) in
\(\operatorname{tr}\rho_\lambda(g)\) for a Frobenius \(g\) at \(p\), which is
\(\operatorname{tr}(\varphi(g)\bar\rho(g))\). Write \(\varphi(g)\) in the
basis of the three nilpotent matrices. If \(\bar\rho(g)=1\) this trace is
\(\operatorname{tr}\varphi(g)=0\). If \(\bar\rho(g)=1+n_1\) has order 2, it is
\(\operatorname{tr}(\varphi(g)n_1)\), the sum of the coefficients at the two
other nilpotent matrices; by the cocycle relation this sum is the coefficient
of \(\varphi(g^2)\) at either of them, and \(g^2\) is a Frobenius of the prime
of degree 2, at which the homomorphism belonging to \(x\) is unramified. If
\(\bar\rho(g)\) has order 3, the trace is the sum of the three coefficients,
which is the coefficient of \(\varphi(g^3)\) at each nilpotent matrix, and
\(g^3\) is a Frobenius of the inert prime. In both cases the value is 1
exactly when \(x\) is not a square in the residue field. At a prime \(\ell\)
of \(N\) choose the lift \(\sigma\) of Frobenius with \(\bar\rho(\sigma)=1\).
In the basis of the lemma on unipotent inertia, with \(w\) the second basis
vector, the first basis vector is a multiple of \(\epsilon\) modulo the image
of \(\rho_\lambda(\tau)-1\), so
\(\rho_\lambda(\sigma)w\equiv(1+\epsilon\gamma)w\) with \(\gamma\) the lower
right entry of \(\varphi(\sigma)\). That entry is the coefficient of
\(\varphi(\sigma)\) at one of the two nilpotent matrices exchanged by
\(\bar\rho(\tau)\), that is, the value at a Frobenius of the homomorphism at
\(\mathfrak p_2\), which is unramified. The symbols of \(D\) vanish because
\(D\) corresponds to the lift that is conjugate to the constant one; directly,
\(D\) is a square in \(\mathbb F_{p^2}\), a square modulo \(p\) when \(p\)
splits in \(k\), and a square in the completion at \(\mathfrak p_2\), which is
\(\mathbb Q_\ell(\sqrt D)\). ∎

**Theorem (Residue symbols at the recomputed levels).**
[cotangent_symbols.json](hecke-slice-profiles/data/cotangent_symbols.json)
holds, for the 21 fields of the theorem on twist gradings, generators of
\(X\) and their symbols at the odd primes \(p\le37\) prime to \(N\) and at the
primes of \(N\); these are 12 or 13 primes for each field. Let \(T'\) be the
subalgebra of the block generated by the \(T_p\) for those \(p\).

1. The generators have even valuation at the primes above 2, their number is
   \(\omega(N)+\dim\operatorname{Sel}_2(K_3)=e\), and the symbols of \(D\)
   vanish.
2. At each of the 21 blocks, a combination of the classes of the \(T_p-a_p\)
   and \(U_\ell-1\) lies in the square of the maximal ideal of \(T'\) exactly
   when the same combination of the rows of symbols is zero. The same holds
   with the square of the maximal ideal of the whole block. The symbols have
   rank \(e-1\).
3. \(T_2-1\) is not a combination of those classes modulo the square of the
   maximal ideal of the block.

*Proof.* The checker recomputes the three items from the stored blocks and
the file. ∎

The file was computed by
[cotangent_symbols.gp](hecke-slice-profiles/fingerprint/cotangent_symbols.gp)
with PARI/GP; the class groups and units it uses were not certified in that
run. One direction of item 2 is the corollary, and with item 7 of the theorem
on twist gradings, \(e(T')=e-1\), the corollary also gives the other. So item
2 tests the proposition and its proof at these levels: a wrong local condition
at 2 or at a prime of \(N\) in the proof would change \(X\) and the relations.
The test was written down as a consequence of the corollary before it was run,
in the docstring of the checker and not in a separate file. It passed at all
21 blocks; the spaces of relations that have to agree have dimension 8 to 11
inside \(\mathbb F_2^{12}\) or \(\mathbb F_2^{13}\).

Three consequences at these 21 levels, given the facts of the proposition.
The map of the corollary is an isomorphism: every first-order deformation of
\(\bar\rho\) with unipotent inertia at the primes of \(N\) and a flat
restriction at 2 occurs in the Hecke algebra. \(T'\), generated by the \(T_p\)
with \(p\le37\), is all of \(T''\), by Nakayama's lemma. And \(T_2-1\) is one
further generator of the maximal ideal. By the count of dimensions the first
statement also holds at the 136 other database tables. So the question about
cotangent spaces has a positive answer wherever it was computed, with an
explicit description, and the conjecture on the embedding dimension is the
statement that this continues: that every class of \(X/\langle D\rangle\) is
the first-order deformation of a system of Hecke eigenvalues of level \(N\)
with values in \(\mathbb F_2[\epsilon]\), and that \(T_2-1\) is independent of
them.

The corollary describes the classes of the operators modulo
\(\mathfrak m^2\). The next statement is a first step one order further: it
gives the operators at the primes that split completely in \(K_3\) modulo
\(\mathfrak m^3\), as quadratic expressions in residue symbols.

**Proposition (Hecke operators at primes that split completely).**
In the setting of the proposition on the upper bound and under fact (a), let
\(\rho\) be the representation over \(T'/2T'\), let \(\mathfrak m\) be the
maximal ideal of \(T''\), and let \(h\) be an element of the kernel of
\(\bar\rho\).

1. \(\operatorname{tr}\rho(h)=\det(\rho(h)-1)\). In particular
   \(T_p=\det(\rho(\mathrm{Frob})-1)\) in \(T''\) for a prime \(p\nmid2N\)
   that splits completely in \(K_3\) and a Frobenius at \(p\).
2. Let \(p\nmid2N\) split completely in \(K_3\), with primes
   \(\mathfrak p_1,\mathfrak p_2,\mathfrak p_3\) above it. Let
   \(\ell_i\in\mathfrak m/\mathfrak m^2\) be the class with
   \(\lambda(\ell_i)=1\) exactly when \(x_\lambda\) is not a square modulo
   \(\mathfrak p_i\), for every \(\lambda\) in the dual of the cotangent
   space, with \(x_\lambda\) as in the corollary. Then

\[
  T_p\equiv\ell_1\ell_2+\ell_2\ell_3+\ell_3\ell_1\pmod{\mathfrak m^3}.
\]

If the functional \(x\mapsto[x,\mathfrak p_i]\) on \(X\) is the sum of the
functionals \(x\mapsto[x,q]\) over a set of primes \(q\) of the corollary,
then \(\ell_i\) is the sum of the classes of the \(T_q-a_q\), or
\(U_q-1\), over that set.

*Proof.* The determinant of \(\rho\) is the cyclotomic character, which is 1
modulo 2. For \(Z=\rho(h)-1\), a matrix of size 2,
\(\det(1+Z)=1+\operatorname{tr}Z+\det Z\), so
\(\operatorname{tr}Z=\det Z\), and
\(\operatorname{tr}\rho(h)=2+\operatorname{tr}Z=\operatorname{tr}Z\). This is
item 1. The entries of \(Z\) lie in \(\mathfrak m\), so \(\det Z\) modulo
\(\mathfrak m^3\) depends only on \(Z\) modulo \(\mathfrak m^2\). On the
kernel of \(\bar\rho\) the map \(h\mapsto Z(h)\) modulo \(\mathfrak m^2\) is
the homomorphism \(\varphi\) of the proof of the upper bound, with values in
the span of the three nilpotent matrices \(n_1,n_2,n_3\) with coefficients in
\(\mathfrak m/\mathfrak m^2\); the coefficient at \(n_i\) is the Kummer
character of the \(i\)-th conjugate of the class. With
\(n_1=\begin{pmatrix}0&1\\0&0\end{pmatrix}\),
\(n_2=\begin{pmatrix}0&0\\1&0\end{pmatrix}\),
\(n_3=\begin{pmatrix}1&1\\1&1\end{pmatrix}\) one has
\(\det(an_1+bn_2+cn_3)=c^2+(a+c)(b+c)=ab+bc+ca\). For a Frobenius \(h\) at a
prime of the Galois closure above \(p\), the three coefficients are the
values of the homomorphisms at the Frobenius elements of
\(\mathfrak p_1,\mathfrak p_2,\mathfrak p_3\), which are the \(\ell_i\). The
last sentence holds because \(\lambda(T_q-a_q)=[x_\lambda,q]\). ∎

The proposition was derived before it was compared with the tables. Eleven
pairs \((N,p)\) with \(p\le37\) split completely in \(K_3\) occur at the 23
levels with named operators: \((3431,11)\), \((3431,31)\), \((3471,37)\),
\((3639,19)\), \((4031,5)\), \((4415,29)\), \((5543,7)\), \((7223,17)\),
\((13823,19)\), \((14351,23)\), \((14351,31)\).
[cotangent_symbols.gp](hecke-slice-profiles/fingerprint/cotangent_symbols.gp)
now also records the symbols at the three primes above such \(p\). At all
eleven pairs each of the three symbols is a sum of rows of named primes, and
the checker finds
\(T_p\equiv\ell_1\ell_2+\ell_2\ell_3+\ell_3\ell_1\) modulo \(\mathfrak m^3\)
of the block. At six pairs, \((3431,11)\), \((3431,31)\), \((5543,7)\),
\((7223,17)\), \((13823,19)\) and \((14351,23)\), both sides are nonzero in
\(\mathfrak m^2/\mathfrak m^3\), a space of dimension 5 to 8; at the other
five both vanish there. The proof was not reviewed outside this project.

In any finite Galois quotient through which \(\rho\bmod\mathfrak m^3\)
and \(\bar\rho\) factor, Chebotarev realizes each conjugacy class in the
residual kernel by a prime that splits completely in \(K_3\). Item 2 gives
the quadratic expression for its trace in the Hecke algebra.

#### Ordinary descent at 2

Here is the integral step behind the six equations at 2. Keep the hypotheses
and facts of the embedding dimension bound, including absolute irreducibility,
and take an ordinary factor with residual \(T_2=1\). Write \(H\) for the
local factor of the **full** \(\mathbb Z_2\)-Hecke algebra and
\(\mathbb T=H/2H\). Extend the representation of fact (a) along \(T'\to H\).
All statements about \(\rho\) over \(\mathbb T\) use this base change.

The inclusion of \(H\) into the product of its characteristic-zero
eigenform fields is injective. Indeed the integral algebra acts faithfully
on a lattice, hence is torsion-free, and so is its local direct summand.
After inverting 2 the forms here are new by (b), so a simultaneous
eigenbasis diagonalises the full algebra including the bad operators.
For each eigenform \(f\) the specialised representation has the traces of
\(\rho_f\) away from \(2N\). Chebotarev and continuity give equality of
characters. By characteristic-zero semisimplicity of the irreducible
eigenform representation and Brauer–Nesbitt, the specialisation has
irreducible semisimplification and thus is itself isomorphic to \(\rho_f\).

In the complete local ring \(H\), the simple root 1 modulo its maximal
ideal lifts uniquely to a unit root \(\alpha\) of \(X^2-T_2X+2\).
Consequently \(\alpha=T_2-2/\alpha\). Define the unramified character
\(\psi\) of \(G_{\mathbb Q_2}\) with arithmetic Frobenius value \(\alpha\)
by passage to the finite unit groups of the Artinian quotients of \(H\).
Write \(\chi\) for the 2-adic cyclotomic character.

For the ordinary input see Calegari and Specter,
[Pseudo-representations of weight one are unramified, Definition 2.5(3),
Lemma 2.6 and Fact 2.7(2)](https://arxiv.org/pdf/1906.10473#page=5).
Use \(p=2\), weight 2, trivial character and odd tame level \(N\ge5\).
For a tame eigenform \(f\), its old stabilisation
\(f(q)-(2/\alpha_f)f(q^2)\) has \(U_2\)-eigenvalue \(\alpha_f\).
Fact 2.7(2) gives an unramified quotient with character \(\psi_f\)
and a line with character \(\chi\psi_f^{-1}\). The paper uses the
ordered product in a trace identity with an arbitrary global multiplier.
Here the matrix identity follows directly. For all \(g,h\in G_{\mathbb Q_2}\),

\[
  \big(\rho(g)-\chi(g)\psi(g)^{-1}I\big)
  \big(\rho(h)-\psi(h)I\big)=0\quad\text{in }M_2(H).
\]

Indeed the right factor maps into the line killed by the left factor at
every eigenform, in any basis. Apply the integral injection entry by entry
**before** reduction. This uses neither a common ordinary line over \(H\)
nor any injectivity on reducing the product of eigenform fields modulo 2.
In particular it allows the residual local characters to coincide.

Choose inertia \(\tau\) and a Frobenius lift \(\sigma\) corresponding in
local reciprocity to \(-1\) and 2, with uniformisers giving arithmetic
Frobenius. Now work modulo 2. Put \(A=\rho(\tau)-I,\ C=\rho(\sigma)-I\),
\(t=T_2-1\) and \(s=T_2+T_2^{-1}=t^2/(1+t)\). The four ordered choices
of \(g,h\) give exact identities

\[
 A^2=0,\qquad AC=tA,\qquad CA=(t+s)A,\qquad
 (C+(t+s)I)(C+tI)=0 .
\]

Also \(\operatorname{tr}A=0,\ \operatorname{tr}C=s\), by the same
specialisations. In particular \(AC+CA=sA\) in the full block. Replacing
\(CA\) by \(tA\) is justified to quadratic order only.

Since 2 splits completely, \(A,C\) have entries in \(\mathfrak m\).
In the notation of the split-prime proof write
\(L(v)=\sum v_i n_i=\left(\begin{smallmatrix}v_3&v_1+v_3\\v_2+v_3&v_3\end{smallmatrix}\right)\).
The first-order Kummer calculation gives \(A_1=L(\varepsilon)\),
\(C_1=L(\gamma)\). At the three 2-adic places the bits on a unit \(x\)
are respectively \(x\equiv3\bmod4\) and \(x\equiv\pm3\bmod8\), by
the Hilbert symbols with \(-1\) and 2. Thus in degree two we impose
\(\det A_1=0,\ \det C_1=t^2\) and the four entries of \(A_1 C_1+tA_1=0\).
These six equations can be dependent. For
\(B_{ij}=\varepsilon_i\gamma_j+\varepsilon_j\gamma_i\) and
\(R_{ij}=B_{ij}+t(\varepsilon_i+\varepsilon_j)\), the **diagonal** sum
is \(\sum_{i<j}B_{ij}\), the off-diagonal entries are \(R_{13},R_{23}\),
and the sum of all four entries is \(R_{12}\). The reverse product
interchanges the diagonal entries. The checker uses the matrix entries.

Add \(u_\ell^2=0\) for \(u_\ell=U_\ell-1\), using the squarefree newform
identity \(U_\ell^2=1\) as an input. For \(D>0\) also impose
\(\det L(v)=0\) for the three real sign bits, since complex conjugation
has residual image 1 and square 1. This argument proves necessity under the
stated inputs. Completeness in degree two remains open in general.

**Proposition (Local relations in the Hecke algebra).**
In the setting of the proposition on the upper bound, assume its facts and
the facts (d) and (e) below. Let \(\mathfrak m\) be the maximal ideal of the
factor \(\mathbb T\) and \(t=T_2-1\). A linear functional \(\theta\) on
\(X/\langle D\rangle\) defines, by the corollary on cotangent spaces, the
class in \(\mathfrak m/\mathfrak m^2\) on which \(\lambda\) takes the value
\(\theta(x_\lambda)\). Let \(\mathfrak p_1,\mathfrak p_2,\mathfrak p_3\) be
the primes of \(K_3\) above 2, each with completion \(\mathbb Q_2\). For
\(x\) in \(X\), divided by an even power of 2 at \(\mathfrak p_i\), let
\(\varepsilon_i\) be the class of "\(x\equiv3\bmod4\) at \(\mathfrak p_i\)"
and \(\gamma_i\) the class of "\(x\equiv3\) or \(5\bmod8\) at
\(\mathfrak p_i\)". For \(D>0\) let \(s_i\) be the class of "\(x\) is
negative at the \(i\)-th real place". Let \(u_\ell\) be the class of
\(U_\ell-1\), and write \(e_2(a)=a_1a_2+a_2a_3+a_3a_1\). Then modulo
\(\mathfrak m^3\):

1. \(e_2(\varepsilon)=0\) and \(e_2(\gamma)=t^2\);
2. \(\varepsilon_i\gamma_j+\varepsilon_j\gamma_i=t(\varepsilon_i+\varepsilon_j)\)
   for \(i<j\), and
   \(\varepsilon_1\gamma_2+\varepsilon_1\gamma_3+\varepsilon_3\gamma_2=t\varepsilon_3\);
3. \(u_\ell^2=0\) for each prime \(\ell\) of \(N\); here
   \((U_\ell-1)^2=0\) holds in \(\mathbb T\) itself;
4. \(e_2(s)=0\) when \(D>0\).

The span of the relations of items 1 and 2 does not depend on the numbering
of the three primes.

For (d) see the ordinary descent argument above. Fact (e) remains a quoted
input.

- (d) Every eigenform \(f\) of the factor has \(a_2(f)\) a 2-adic unit, and
  the restriction of \(\rho_f\) to a decomposition group at 2 has an
  unramified quotient of rank one on which Frobenius acts by the unit root
  of \(X^2-a_2(f)X+2\) (Deligne; Wiles).
- (e) \(U_\ell^2=1\) on the newforms of weight 2, level \(N\) and trivial
  character, for a prime \(\ell\) of the squarefree \(N\) (Atkin and Lehner).

*Proof.* Item 3 is (e) with fact (b): \((U_\ell-1)^2=U_\ell^2-1\) modulo 2.
For the others let \(H\) be the kernel of \(\bar\rho\) and, for \(g\) in
\(H\), \(Z(g)=\rho(g)-1\), a matrix with entries in \(\mathfrak m\). As in
the proof of the proposition on primes that split completely, \(Z(g)\) is
\(\sum_i\varphi_i(g)n_i\) modulo \(\mathfrak m^2\), where \(\varphi_i(g)\) is
the class of the functional "the Kummer character of the \(i\)-th conjugate
of \(x\) is nontrivial at \(g\)". The three matrices satisfy \(n_i^2=0\) and
\(n_in_j+n_jn_i=1\) for \(i\ne j\). So for \(a=\sum a_in_i\) and
\(b=\sum b_in_i\) with coefficients in \(\mathfrak m/\mathfrak m^2\),

\[
  a^2=e_2(a),\qquad ab+ba=\sum_{i\ne j}a_ib_j .
\]

*Infinity.* For \(D>0\) the Galois closure of \(K_3\) is totally real, so a
complex conjugation \(c\) lies in \(H\). From \(\rho(c)^2=1\) and
characteristic 2, \(Z(c)^2=0\), and \(\varphi_i(c)=s_i\) for a suitable
numbering. This is item 4.

*The prime 2.* Use the integral descent proved above and reduce the ordered
product identity in the full block. Write \(G_v\) for the decomposition group.
Let \(\tau\) in the inertia group and \(\sigma\) in \(G_v\) have images in
the abelianisation that correspond to \(-1\) and to 2 under the reciprocity
map of \(\mathbb Q_2\), and put \(A=Z(\tau)\), \(C=Z(\sigma)\). The Kummer
character of a unit \(x\) of \(\mathbb Q_2\) is nontrivial at \(\tau\) when
the Hilbert symbol \((x,-1)\) is \(-1\), that is \(x\equiv3\bmod4\), and at
\(\sigma\) when \((x,2)=-1\), that is \(x\equiv\pm3\bmod8\). So
\(A\equiv\sum\varepsilon_in_i\) and \(C\equiv\sum\gamma_in_i\) modulo
\(\mathfrak m^2\). The identity with \((g,h)=(\tau,\tau)\) is \(A^2=0\); with
\((\sigma,\sigma)\) it is \((C+t+t^2+\dots)(C+t)=0\), that is \(C^2=t^2\)
modulo \(\mathfrak m^3\); with \((\tau,\sigma)\) and \((\sigma,\tau)\) it is
\(AC=tA\) and \(CA=tA\) modulo \(\mathfrak m^3\). The first two are item 1.
With \(n_1,n_2,n_3\) as in the earlier proof, the entries of \(AC+tA\) are

\[
  \varepsilon_1\gamma_2+\varepsilon_1\gamma_3+\varepsilon_3\gamma_2+t\varepsilon_3,\quad
  \varepsilon_1\gamma_3+\varepsilon_3\gamma_1+t(\varepsilon_1+\varepsilon_3),\quad
  \varepsilon_2\gamma_3+\varepsilon_3\gamma_2+t(\varepsilon_2+\varepsilon_3),\quad
  \varepsilon_2\gamma_1+\varepsilon_3\gamma_1+\varepsilon_2\gamma_3+t\varepsilon_3,
\]

and \(CA+tA\) interchanges the diagonal entries. The diagonal sum is
\(\sum_{i\ne j}\varepsilon_i\gamma_j\). As computed above the sum of all
four entries gives \(R_{12}\). Thus the entries span item 2. Renumbering
the three nilpotents is simultaneous conjugation by an element of
\(\mathrm{GL}_2(\mathbb F_2)\), so the span is invariant. ∎

A first-order deformation need not have an unramified quotient at 2: the
class \(-1\) of \(X\) is the twist by the character of \(\mathbb Q(i)\). The
identity of the proof is a product of two factors that vanish modulo
\(\mathfrak m\), so it has no content at first order and it is the source of
quadratic relations. It is also where \(T_2\), which is not a trace of
\(\rho\), enters.

**Theorem (Local relations at the recomputed levels).**
[cotangent_symbols.json](hecke-slice-profiles/data/cotangent_symbols.json)
holds, for the 23 fields at the levels with named operators, the residues
modulo 8 of the generators of \(X\) at the three primes above 2 and their
signs at the real places. Form the relations of the proposition from that
file, in the variables \(t\) and the classes of a set of primes whose rows of
residue symbols are a basis of the rows.

1. At each of the 23 blocks every relation holds modulo \(\mathfrak m^3\).
2. At each of the 23 blocks the relations span the whole kernel of
   \(\operatorname{Sym}^2(\mathfrak m/\mathfrak m^2)\to\mathfrak m^2/\mathfrak m^3\).
   That kernel has dimension 5 to 8.

*Proof.* The checker forms the relations from the file and evaluates them in
the stored blocks. ∎

So at these 23 levels the algebra \(\mathbb T/\mathfrak m^3\) is the quotient
of the polynomial ring in \(e\) variables by the relations of the proposition
and the cubes, and its presentation is computed from the cubic field: the
group \(X\), residue symbols that identify the generators, residues modulo 8
at the primes above 2, and signs. Item 1 is what the proposition proves, given
its facts. Item 2 is an observation, and it is the content of the
reconstruction: no proof is known here that the local conditions at 2, at the
primes of \(N\) and at infinity give every quadratic relation. The relations
and the two tests were written in
[local_relations_prediction.json](hecke-slice-profiles/data/pilot/local_relations_prediction.json)
after the derivation and before the residues modulo 8 and the signs were
computed for any field, and before any relation was evaluated in a table. The
file was untracked when written, so no commit certifies the order.

*The pilot: levels 4481 and 11321 from the two cubic fields.* The goal is to
predict the multiplication of a factor from \(K_3\) and its local data,
without computing modular forms. Both factors have Hilbert function
\((1,4,3)\); over the algebraic closure the Gram determinant vanishes on two
lines at 4481 and on one line at 11321. The task was to derive that
difference from the fields \(x^3-17x-8\) and \(x^3-29x-44\) without using
either table. The checker does the following for each of the two fields, from
the symbols alone, and consults the database table only in the last step.

- The relations of the proposition span a space of dimension 7 among the ten
  products of the four generators. Neither the number 7 nor the dimension of
  \(\mathfrak m^2\) is supplied.
- The ideal they generate contains all 20 cubic monomials. So the quotient
  of the polynomial ring by the relations alone is an algebra with Hilbert
  function \((1,4,3)\).
- Its Gram determinant is the product of the squares of two lines for
  \(x^3-17x-8\) and the fourth power of a line for \(x^3-29x-44\).
- The predicted algebra is isomorphic to the database table at both levels;
  the checker finds a linear substitution of generators that carries the
  relations into the table.

For 4481 the predicted table, in the coordinates \(t=T_2-1\), \(a=T_7-1\),
\(b=T_3\), \(c=T_{17}\) with \(P=t^2\), \(Q=tb\), \(R=ab\), is

\[
  ta=tc=b^2=0,\qquad a^2=c^2=bc=P,\qquad ac=R,
\]

and the stored block with named operators has exactly these products. Here
\(U_N-1\equiv b\) modulo \(\mathfrak m^2\), and \(b^2=0\) is item 3. For 11321
the prediction, in the coordinates \(t\), \(p=T_7-1\), \(q=T_{11}\),
\(r=T_{23}\) with \(P=t^2\), \(Q=tq\), \(R=tr\), is

\[
  tp=qr=P,\qquad p^2=q^2=r^2=0,\qquad pq=pr=Q+R .
\]

The original comparison at 11321 used only the isomorphism class. The
fixed-coordinate reconstruction below recovers the operator labels at
11321 from retained matrices. It tests the first-order identification at
both levels and explains why dimension eight suffices for completeness.
The products at 4481 had been printed in arithmetic coordinates, and both Gram
determinants were known, before the relations were derived; the derivation
does not use them, and the 21 other tables were not consulted for it.
The original field calculations used uncertified PARI/GP inputs. The
three-field check below calls `bnfcertify` separately.

A separate test of the operator formula in the pilot block. Among the primes
\(p\le300\), seven split completely in \(x^3-17x-8\). For 71, the smallest
above 37 with a nonzero predicted value, the formula of the proposition on
primes that split completely gives \(T_{71}=(T_2-1)^2\); it gives
\(T_{53}=0\) and \(T_{131}=(T_2-1)^2\).
[split_prime_prediction_4481.json](hecke-slice-profiles/data/pilot/split_prime_prediction_4481.json)
was written from
[symbols_4481.json](hecke-slice-profiles/data/pilot/symbols_4481.json)
before these operators were computed. A run of the modular symbols script
with the three further primes, stored in
[named_4481.json](hecke-slice-profiles/data/pilot/named_4481.json) beside
the earlier run, confirms all three. This checks that the arithmetic
coordinates and the multiplication table describe the same operators; it
uses the products of the table and is not part of the reconstruction.

**Open question (Completeness of the local relations).**
Do the relations of the proposition on local relations span the kernel of
\(\operatorname{Sym}^2(\mathfrak m/\mathfrak m^2)\to\mathfrak m^2/\mathfrak m^3\)
for every pair \((N,K_3)\) of this section? One possible approach is to
compare with a deformation ring at second order, including the flat
condition at 2 and the operator \(T_2\). Identifying these obstructions
with those of the Hecke algebra would itself need proof. The calculation
at 5447 below illustrates the additional information needed in degree three.

#### Reconstruction in fixed Hecke coordinates

[check_reconstruction.py](hecke-slice-profiles/replay/check_reconstruction.py)
uses residue symbols in the specified coordinates, forms the local equations
above, and compares their entire row space with the kernel of multiplication
into \(\mathfrak m^2/\mathfrak m^3\). All ranks are over \(\mathbb F_2\).
It recomputes the three cubic fields and calls `bnfcertify` on each.
Their class groups are trivial. The basis of \(X\) is \(-1\), the fundamental
units and the level primes, so \(\dim X=4\) in each case.

For each field exactly one stored block matches the specified eigenvalues
at the retained primes. The comparison uses the residual traces at the good
odd primes, \(T_2=1\) and, when retained, \(U_\ell=1\) in the residue field.
The finite tests concern these blocks. The Galois interpretation assumes
the associated ordinary factor exists, so uniqueness among the matches
identifies it. A finite list of traces alone would not prove equality
of global representations.

**The first-order check.** The three indicated odd rows have rank three,
and their operators together with \(t\) give a basis modulo
\(\mathfrak m^2\) by a rank computation in each block. Under the hypotheses
of the cotangent corollary the map from the cotangent space of \(T''\) to
that of the full block therefore has rank at least three. Its source has
dimension at most \(\dim X-1=3\). Hence it is injective, the dual map to
\(X/\langle D\rangle\) is an isomorphism, and \(t\) supplies the remaining
coordinate. This justifies using the local functionals in these coordinates.

**4481 and 11321.** The original modular-symbols runs retained, in order,
the matrices at every prime through 37 at
[4481](hecke-slice-profiles/data/replay/hecke_mod2_4481.json.gz) and
[11321](hecke-slice-profiles/data/replay/hecke_mod2_11321.json.gz).
The operator order is set in
[hecke_vectors.gp](hecke-slice-profiles/replay/hecke_vectors.gp) and
[hecke_lattice.gp](hecke-slice-profiles/replay/hecke_lattice.gp).
Restrict these matrices to the matched block and express them in its
regular representation. At 11321 the rows at \(7,11,23\) are
\((1,0,0,0),(0,0,1,0),(0,1,1,0)\), in the order above. In the basis
\(t,p=T_7-1,q=T_{11},r=T_{23}\) the shifted operators at the twelve
primes, in increasing order, have classes
\[
 t,\ 0,\ 0,\ p,\ q,\ q,\ 0,\ p,\ r,\ q+r,\ q,\ 0 .
\]
This check needs no \(U_{11321}\) matrix. All eleven odd coordinates at
each level and all ten pair products agree without a change of basis.

At each level the field equations have rank seven in degree two and
their linear multiples have rank twenty in degree three. The associated
graded algebra is a quotient of the homogeneous model because the four
classes span degree one. Thus \(\mathfrak m^3=\mathfrak m^4\), hence
\(\mathfrak m^3=0\) by nilpotence. The quadratic relations now hold
exactly on the named lifts. These generate the block, by successive
lifting through the powers of \(\mathfrak m\). The resulting surjection
from the model of dimension \(1+4+3=8\) to the measured eight-dimensional
block is an isomorphism. This argument uses no general completeness
conjecture. Both tables were known before this comparison.

**One blind test at \(5447=13\cdot419\).**
[The prediction](hecke-slice-profiles/data/pilot/prediction_5447.json)
was committed as `5e4d79eaf` before starting modular symbols. The selection
rule was the least composite level above 4415 in the field list with no
named table. The field \(x^3-x^2-14x+40\) has discriminant \(-5447\).
For \(t=T_2-1,\ a=T_3-1,\ b=T_5,\ c=T_{11}-1\), put \(d=t+c\).
The symbols give
\[
 \varepsilon=(a+b,a,a+b),\qquad \gamma=(a+c,a+c,a+c),\qquad
 (u_{13},u_{419})=(b,a)
\]
in degree one. The predicted kernel is
\[
 \langle a^2,b^2,d^2,ad,bd+ab\rangle.
\]
Indeed the homogeneous quotient is free over \(\mathbb F_2[t]\)
on \(1,a,b,d,ab\). In the other three variables the only surviving
quadratic is \(ab=bd\), and all its products with those variables vanish.
The degree-three rank of the ideal is 15 out of 20. The prediction is
**only** the truncation with Hilbert function \((1,4,5)\).

The [matrices](hecke-slice-profiles/data/pilot/hecke_named_5447.json.gz)
give two blocks with residue field \(\mathbb F_2\) of dimensions 3 and 16.
The second matches. All twelve odd coordinates and the full five-dimensional
kernel agree. The observed Hilbert function is \((1,4,5,3,2,1)\) and the
socle has dimension 3. In particular the quadratic initial forms cannot be
read as exact equations on the named lifts. In this block
\(a^2=b^2=t^4\ne0\), even though \(u_{13}^2=u_{419}^2=0\).

#### What removes two cubics at 5447

**After the test.** The [full reconstruction](#full-reconstruction-at-5447)
below explains the higher layers and both twist gradings, conditional on
the stated arithmetic inputs. In its notation
\(w=a+c+ac,\ E=t+w\), and \(w^2\) and \(E\) both annihilate \(a,b\).
Since \(E^2=w^4+(w^2+w^3)E\), this gives \(t^2a=t^2b=0\) exactly.
Of the five cubics left by the quadratic model, \(t^3,t^2d,tab\)
are therefore a basis in degree three by the Hilbert function.
In addition \(a^2=b^2=w^4=t^4\), and
\(d^2\equiv t^2d\bmod\mathfrak m^4\) by the same presentation.
This calculation uses a quotient with specified operators at composite
level. For comparison, [Taylor, Theorem 1.1](https://arxiv.org/pdf/2001.01814#page=1)
bounds dimensions at odd prime level.

**Replay.** From `research/arithmetic/hecke-slice-profiles` run
`python3 replay/check_reconstruction.py` with PARI/GP 2.15.4 and
Python 3.12. This rebuilds the blocks from retained matrices. To regenerate
the new matrices set `HECKE_LEVEL=5447`, `HECKE_SEED=1`,
`HECKE_PRECISION=256`, `HECKE_THREADS=4` and `HECKE_WORK` to a fresh
empty directory for `gp -q replay/hecke_squarefree.gp`, without extra
primes. The run gave dimension 489, bound 980 and index valuation 22.
Pass `--raw-5447 WORK/named_5447.json` to the checker to compare every
column and the metadata with the retained record. The block extraction uses
[named_tables.py](hecke-slice-profiles/replay/named_tables.py).
Use `--model-only` to check just the quadratic field input and the full
presentation without opening modular symbols or any retained matrices.
The prediction and the subsequent checks are separate in the code.
This is internal evidence. The modular-symbols runs have no independent
replay here and the conditional arguments have no external review.

#### Comparison with deformation results

The initial literature search identified Mazur's description of the
quadratic relations of a deformation ring by the cup product; Böckle and
Juschka, who describe the quadratic parts of the relations of local
deformation rings by a cup product and a Bockstein map, for odd \(p\); Wake
and Wang-Erickson, "The rank of Mazur's Eisenstein ideal" (arXiv
1707.01894), who express the rank of the Hecke algebra at an Eisenstein prime
by Massey products in Galois cohomology; and Calegari and Geraghty,
"Modularity lifting beyond the Taylor–Wiles method" (arXiv 1207.4224), with
Kilford and Wiese, "On the failure of the Gorenstein property for Hecke
algebras of prime weight" (arXiv math/0612317), for Hecke algebras of this
kind and forms of weight one. The first search was followed by the comparisons below.
In Wake and Wang-Erickson, Theorems 1.2.1 and 14.0.1 connect the rank of the
prime-level Eisenstein Hecke algebra to cup and higher Massey products.
The deformation problem here has absolutely irreducible residual image
\(S_3\) and different local conditions. Calegari and Geraghty's Theorem 1.4
identifies an unramified minimal weight-one deformation ring with a Hecke
algebra for \(p\ge3\), whereas the present problem has \(p=2\) and uses the
flat weight-two condition at 2. The [integral comparison](HECKE_DEFORMATION_COMPARISON.md)
uses an ordinary parameter and ordered matrix equations. It applies to
the opening pair and the elementary and one higher cyclic factor cases.

For \(D<0\) the classes \(\ell^*\) and the generator \(T_2-1\) can be
accounted for without any computation, by forms of weight one.

**Proposition (The dihedral quotient).**
Let \((N,K_3)\) be as in this section with \(D<0\), let \(P\) be the 2-Sylow
subgroup of \(\operatorname{Cl}(k)\), \(h_2\) its order, and
\(\psi:\operatorname{Cl}(k)\to\mu_3\) the character of the Galois closure of
\(K_3\) over \(k\). Let \(O=\mathbb Z_2[\zeta_3]\), let \(\iota\) be the
automorphism of the group ring \(O[P]\) with
\(\iota(\zeta[g])=\zeta^{-1}[g^{-1}]\), and \(\mathbb D=O[P]^\iota/2\). For an
ideal \(\mathfrak a\) of \(k\) let \(c(\mathfrak a)=\psi(\mathfrak a)[\mathfrak a]\in O[P]\),
with \([\mathfrak a]\) the component in \(P\) of its class, and for a prime
\(p\) let \(t_p\in\mathbb D\) be the class of the sum of the
\(c(\mathfrak p)\) over the primes \(\mathfrak p\) of \(k\) of norm \(p\).
Assume the facts (e) and (f) below. Then:

1. There is a surjective homomorphism from the factor \(\mathbb T\) onto
   \(\mathbb D_2=\mathbb D[Y]/(Y^2+t_2Y+1)\) with \(T_p\mapsto t_p\) for the
   odd primes \(p\), including \(U_\ell\mapsto t_\ell\), and \(T_2\mapsto Y\).
   It maps \(T''\) onto \(\mathbb D\). So \(\dim\mathbb T\ge2h_2\) and
   \(\dim T''\ge h_2\).
2. \(\mathbb D\otimes\mathbb F_4\simeq\mathbb F_4[P]\). So \(\mathbb D\) is a
   complete intersection of dimension \(h_2\) and embedding dimension
   \(\omega(N)-1\), \(\mathbb D_2\) has embedding dimension \(\omega(N)\), and
   \[
     e(T'')\ge\omega(N)-1,\qquad e(\mathbb T)\ge\omega(N).
   \]
3. For \(d\mid N\) the genus character
   \(\gamma_d(\mathfrak a)=\chi_d(\mathrm N\mathfrak a)\), for \(\mathfrak a\)
   prime to \(d\), is a character of \(P\). The decomposition of \(O[P]\) into
   the spans of the \([g]\) with \(\gamma_d(g)=1\) and with \(\gamma_d(g)=-1\)
   makes \(\mathbb D_2\) a graded ring in which \(T_p\) has degree 0 if
   \(\chi_d(p)=1\) and degree 1 if \(\chi_d(p)=-1\), for every prime
   \(p\nmid d\), with \(p=2\) and the primes of \(N/d\) included. On
   \(O[P]^\iota\) the twist \([g]\mapsto\gamma_d(g)[g]\) is an automorphism
   before reduction modulo 2.
4. The classes \(\ell^*\), \(\ell\mid N\), of \(X/\langle D\rangle\) lie in
   the image of the map of the corollary.

The facts, standard and quoted from memory:

- (e) For a character \(\xi\) of \(\operatorname{Cl}(k)\) with \(\xi^2\ne1\),
  the theta series \(\theta_\xi=\sum_{\mathfrak a}\xi(\mathfrak a)q^{\mathrm N\mathfrak a}\)
  is a cusp form of weight 1, level \(N\) and character \(\chi_D\), and the
  theta series \(\Theta_0=\sum q^{Q(x,y)}\) of the principal form \(Q\) of
  discriminant \(D\) is a modular form of the same weight, level and
  character (Hecke). The \(\gamma_d\) of item 3 are well defined on
  \(\operatorname{Cl}(k)\), they are all its characters of order at most 2,
  and its 2-rank is \(\omega(N)-1\) (Gauss).
- (f) A power series with coefficients in \(\mathbb Z_2\) that is a
  combination of cusp forms of weight 2 on \(\Gamma_0(N)\) with coefficients
  in \(\bar{\mathbb Q}_2\) is a combination with coefficients in
  \(\mathbb Z_2\) of such forms with integral \(q\)-expansions.

*Proof.* Since \(\iota(c(\mathfrak a))=c(\bar{\mathfrak a})\), the sum
\(s_n\) of the \(c(\mathfrak a)\) over the ideals of norm \(n\) lies in
\(O[P]^\iota\). A character \(\eta\) of \(P\) sends \(\sum s_nq^n\) to
\(\theta_{\psi\eta}\). So for a \(\mathbb Z_2\)-linear functional \(\phi\) on
\(O[P]^\iota\) the series \(g_\phi=\sum\phi(s_n)q^n\) is a combination of the
\(\theta_{\psi\eta}\), which are cusp forms by (e) because \(\psi\eta\) has
order divisible by 3. Let \(\Lambda\) be the group of the \(g_\phi\). The
class group is the product of \(P\) and a group of odd order on which
\(\psi\) is not trivial, so by Chebotarev's theorem every pair in
\(\mu_3\times P\) is \((\psi(\mathfrak p),[\mathfrak p])\) for a prime
\(\mathfrak p\) of degree 1 and odd norm prime to \(N\). The elements
\(\zeta[g]+\zeta^{-1}[g^{-1}]\) span \(O[P]^\iota\) over \(\mathbb Z_2\),
because \(O\) is unramified over \(\mathbb Z_2\) and the trace from \(O\) is
surjective. Hence the \(s_p\) for the odd primes \(p\nmid N\) span
\(O[P]^\iota\), the map \(\phi\mapsto g_\phi\) is injective modulo 2, and
\(\Lambda/2\Lambda\) is the dual of \(\mathbb D\), on which the Hecke operator
of weight 1 at a prime \(p\) acts as multiplication by \(t_p\).

Since \(\Theta_0\equiv1\) modulo 2, the product \(g\Theta_0\) for
\(g\in\Lambda\) is a cusp form of weight 2 on \(\Gamma_0(N)\) with the
\(q\)-expansion of \(g\) modulo 2, and \(g^2\) is one with the
\(q\)-expansion \(g(q^2)\) modulo 2; (f) places both in the lattice \(S\) of
forms with integral \(q\)-expansions, tensored with \(\mathbb Z_2\). This
gives two additive maps \(i\) and \(v\) from \(\Lambda/2\Lambda\) to \(S/2S\).
For an odd prime \(p\) the Hecke operators of weights 1 and 2 agree on
\(q\)-expansions modulo 2, since \(p\equiv\chi_D(p)\) modulo 2 for
\(p\nmid N\), and they commute with \(q\mapsto q^2\). So \(T_p\) acts on the
images of \(i\) and of \(v\) as \(t_p\). The operator \(T_2\) of weight 2 is
\(\sum a_nq^n\mapsto\sum a_{2n}q^n\) modulo 2, and that of weight 1 adds
\(g(q^2)\), because \(\chi_D(2)=1\). So \(T_2\,i(g)=i(t_2g)+v(g)\) and
\(T_2\,v(g)=i(g)\). The images of \(i\) and \(v\) meet in 0: a series in both
has no odd coefficients, so the functional that gives it vanishes on the
\(t_p\) for odd \(p\), which span \(\mathbb D\). So \(W=\operatorname{im}i\oplus\operatorname{im}v\)
is a Hecke-stable subspace of \(S/2S\) of dimension \(2h_2\), on which
\(T_2^2+t_2T_2+1=0\) and on which \(\mathbb D[Y]/(Y^2+t_2Y+1)\) acts
faithfully. The ring \(\mathbb D\) is local, with \(t_p\) mapping to
\(\psi(\mathfrak p)+\psi(\mathfrak p)^{-1}\), the trace of
\(\bar\rho(\mathrm{Frob}_p)\), and \(t_2=[\mathfrak p_2]+[\mathfrak p_2]^{-1}\)
is nilpotent, because \(\psi\) is trivial on the primes above 2. So \(W\) lies
in the part of \(S/2S\) that belongs to the factor, which is the dual of
\(\mathbb T\), and 1 follows.

For 2, \(O[P]^\iota\otimes_{\mathbb Z_2}O=O[P]\) by descent along the
unramified extension \(O\). The group algebra \(\mathbb F_4[P]\) is a
truncated polynomial ring in as many variables as \(P\) has cyclic factors,
which is \(\omega(N)-1\) by (e), and the embedding dimension does not change
under the extension of \(\mathbb F_2\) to \(\mathbb F_4\). In
\(\mathbb F_4[P]\) the element \([g]+[g]^{-1}=[g]^{-1}([g]-1)^2\) lies in the
square of the maximal ideal, so with \(Y'=Y-1\) the relation
\(Y'^2+t_2Y'+t_2\) does too, and \(Y'\) is a further generator. For 3, the
decomposition is stable under \(\iota\) and is a grading of the group ring;
\(s_p\) is homogeneous of the degree of \(\gamma_d(\mathfrak p)=\chi_d(p)\)
for the split primes and for the ramified primes not dividing \(d\); and the
relation \(Y^2+t_2Y+1\) is homogeneous when \(Y\) is given the degree of
\(t_2\). For 4, compose the map of 1 with the homomorphism from
\(\mathbb D\otimes\mathbb F_4=\mathbb F_4[P]\) to
\(\mathbb F_4[\epsilon]\) that sends \([g]\) to \(1+c_\ell(g)\epsilon\), where
\(\gamma_\ell=(-1)^{c_\ell}\). It sends \(T_p\) to \(a_p(1+c\,\epsilon)\) with
\((-1)^c=\chi_\ell(p)\). These are the traces of the first-order twist of
\(\bar\rho\) by \(\chi_\ell\), the lift that belongs to the class \(\ell^*\),
and a lift of the absolutely irreducible \(\bar\rho\) is determined up to
conjugation by its traces (Carayol; quoted). ∎

The proof was not reviewed. Item 1 was compared with the stored blocks at the
18 recomputed levels with \(D<0\).
[dihedral_quotient.json](hecke-slice-profiles/data/dihedral_quotient.json),
computed by
[dihedral_quotient.gp](hecke-slice-profiles/fingerprint/dihedral_quotient.gp),
holds the class group of \(k\), a cubic character \(\psi\) that is trivial
exactly on the primes whose norm splits completely in \(K_3\), and the pair
\((\psi(\mathfrak p),[\mathfrak p])\) for a prime above 2, above each odd
\(p\le37\) and above each prime of \(N\). The checker builds
\(\mathbb F_4[P][Y]/(Y^2+t_2Y+1)\) and the subalgebra of the product of the
block with it that is generated by the pairs \((T_p,t_p)\), \((U_\ell,t_\ell)\)
and \((T_2,Y)\). At all 18 levels this subalgebra has the dimension \(n\) of
the block, so it is the graph of a homomorphism, its image has dimension
\(2h_2\), and the image of \(T'\) has dimension \(h_2\). Here \(h_2\) is 1 at
the two prime levels and 2, 4 or 16 at the composite ones. The class groups
were not certified in that run. At the 17 of these levels where
\(\operatorname{Cl}(K_3)\) has odd order, item 7 of the theorem on twist
gradings finds \(n-\dim T'=h_2\) and an ideal of dimension \(n-2h_2\) inside
\(T'\); at level 3431, \(n-\dim T'=6\) and \(h_2=2\). With the upper bound the
proposition gives, for \(D<0\),

\[
  \omega(N)\le e(\mathbb T)\le\omega(N)+\dim\operatorname{Sel}_2(K_3).
\]

What it explains: on the quotient \(\mathbb D_2\) the gradings of the
conjecture exist for a reason, genus theory. The twist of the theta series of
\(\xi\) by \(\chi_d\) is the theta series of \(\xi\gamma_d\), again of level
\(N\), because \(\gamma_d\) is unramified. In weight one the twist therefore
acts at level \(N\) in characteristic zero, while in weight two it acts at
most modulo 4. The units of odd degree are the \(t_p\) with \(\psi(\mathfrak p)\ne1\)
and \([\mathfrak p]\) outside the kernel of \(\gamma_d\), and \(\mathbb D\) is
free of rank \(2^{\omega(N)-1}\) over its part of degree 0, the invariants of
\(\iota\) in \(\mathbb F_4[P^2]\). The next argument identifies the kernel under
an odd class number hypothesis. For \(D>0\) the analogue is open.
There are no such imaginary quadratic theta series although \(n-\dim T'\)
is 2 or 6 at the three such levels computed.

#### The kernel of the dihedral quotient

The ordinary identity identifies an ideal contained in the anemic
subalgebra at squarefree level. For comparison,
[Taylor, Theorem 1.1](https://arxiv.org/pdf/2103.00649#page=1) identifies
the index of the anemic algebra in terms of Katz weight one at prime level.
Here we work inside a single mod 2 factor, with \(T''\) the **image** of
the anemic algebra.

**Proposition (Inertia and the anemic subalgebra).**
Assume \(D<0\), odd class number of \(K_3\) and the hypotheses of ordinary
descent and of the dihedral quotient. Put \(B=T''\), and let \(I\) be
the ideal in \(B\) generated by the entries of \(\rho(\tau)-1\) for
all inertia elements at 2. Then
\[
 I=\ker(\mathbb T\longrightarrow\mathbb D_2)
   =\{b\in B:b\mathbb T\subset B\},\qquad
 B/I=\mathbb D,\qquad \dim_{\mathbb F_2}(\mathbb T/B)=h_2 .
\]
In particular the dimension of this largest ideal of \(\mathbb T\)
inside \(B\) is \(\dim\mathbb T-2h_2\).

*Proof.* Write \(L\) for the Galois closure of \(K_3\), with quadratic
subfield \(k\). The representation has entries in \(B\) and
\(\mathbb T=B[T_2]\). For each inertia element the ordinary identity
\((\rho(\tau)-1)(\rho(\sigma)-1)=t(\rho(\tau)-1)\) shows \(tI\subset I\).
Thus \(I\) is already a full ideal. Also
\(T_2^2+sT_2+1=0\) with \(s=\operatorname{tr}\rho(\sigma)\in B\).

We record how traces detect matrices here. Four residual group elements
span \(M_2(\mathbb F_2)\), since the group contains the two elementary
transvections, their product and the identity. Their lifts form a basis
over any of our local coefficient rings. The pairing \((P,Q)\mapsto
\operatorname{tr}(PQ)\) is perfect, including in characteristic 2.
Consequently any group relation that holds in another representation with
the same traces holds here. Multiply the difference by each lifted basis
element and compare traces.

Over \(\mathbb D_2\otimes\mathbb F_4\), the traces agree with those of
the induction of the unramified class character
\(\mathfrak a\mapsto\psi(\mathfrak a)[\mathfrak a]\) from \(k\).
Indeed they agree at every good odd prime by the quotient formula,
hence everywhere by Chebotarev. In particular inertia at 2 acts trivially
and the image of \(G_k\) is abelian in this quotient. Thus \(B/I\)
surjects onto \(\mathbb D\).

Conversely, in the representation over \(B/I\) the restriction to \(G_k\)
is unramified at every finite prime. At primes of \(N\) inertia factors
through the residual order-two quotient. Indeed the tame pro-2
generator has unipotent image, whose square is 1 in characteristic 2,
and wild inertia is trivial by the unipotent inertia lemma. The subgroup
of inertia over \(k\) is the kernel of this order-two quotient. At 2 this
is the definition of \(I\). To see why the representation is dihedral
we use the Frattini criterion of [Deo and Wiese, Theorem 1.1](https://arxiv.org/pdf/1805.05438#page=3).
Here are the details of the criterion in this case.

Let \(P_0\) be the image of \(G_L\), a finite 2-group in the congruence
kernel. Its elementary abelian quotient \(P_0/\Phi(P_0)\) is a quotient
of \(\operatorname{Cl}(L)/2\) by class field theory, equivariantly for
\(S_3\). There is no infinite ramification to consider since \(L\) is
totally imaginary. For a transposition \(r\) the norm to \(L^{\langle
r\rangle}\), followed by extension of ideals, is \(1+r\) on the class
group. The fixed field is conjugate to \(K_3\), so this composite kills
the 2-part. Each transposition acts by inversion on that part, hence
the subgroup of order three acts trivially. A lift of order three in
the image of \(G_k\) therefore centralises \(P_0\). Indeed the automorphisms
of a finite 2-group acting trivially on its Frattini quotient form a
2-group. They act freely on lifts of an ordered basis, since such lifts
generate, and the number of lifts is a power of two.

After extending coefficients to \(\mathbb F_4\), the lift has distinct
cube-root eigenvalues and two free eigenlines. The image of \(G_k\)
is generated by it and \(P_0\), hence acts diagonally. An element outside
\(G_k\) interchanges the lines, as it does residually. More explicitly
it normalises the abelian image and inverts its unique subgroup of order
three. The two diagonal characters are inverses since the determinant is
1. Either character factors through \(\operatorname{Cl}(k)\), and on the
odd part it is fixed by its residual value since the principal units are
a 2-group. Thus all traces lie in the image of the group algebra
\(\mathbb F_4[P]\) under evaluation at the character of the 2-part
\(P\). They generate \((B/I)\otimes\mathbb F_4\), giving the upper
bound \(h_2\). This proves \(B/I=\mathbb D\).

The monic quadratic for \(T_2\) gives \(\dim(\mathbb T/I)\le 2h_2\).
The dihedral quotient attains this bound. Its subalgebra \(\mathbb D\)
contains no nonzero ideal of \(\mathbb D_2\), by the basis \(1,Y\).
This gives both the conductor assertion and the dimensions. ∎

This explains the codimension and conductor dimensions in item 7 of the
theorem on recomputed twist gradings whenever
the stated class number and sign hypotheses hold and the named generators
give the anemic image. The argument does not apply to the even class
number at 3431. Only the forward trace comparison, which needs no
class-number hypothesis on \(K_3\), is needed in the next proof.

#### Full reconstruction at 5447

The idea is to impose the desired degrees on formal twists of the actual
traces and bound the dimension of the resulting algebra. Augmentation
maps it onto the Hecke factor. If the bound is sharp, this proves that
the prescribed degrees descend. In particular this method can use a
derivation on the larger algebra before any grading of the factor is known.

**Theorem (Full reconstruction and quadratic twists at 5447).**
Take the ordinary factor for the cubic field of discriminant \(-5447\).
Assume the inputs of the cotangent bound, the flat-module lemma,
ordinary descent and the dihedral quotient, including the association
of the factor to the residual representation. Set
\[
 a=T_3-1,\qquad b=T_5,\qquad w=T_3T_{11}-1,\qquad E=T_2+T_3T_{11}.
\]
There is a surjection onto the factor from
\[
 \mathcal P=\mathbb F_2[w,a,b,E]\big/
 \left(a^2+w^4,\ b^2+w^4,\ w^2a,\ w^2b,\ Ea,\ Eb,\
 E^2+(w^2+w^3)E+w^4\right).
\]
The presentation gives an upper bound of 16. The [arithmetic lower
bound](#an-arithmetic-lower-bound-from-norm-counts) gives equality.
Thus this is an isomorphism, and the factor has the twist
gradings for **every** divisor of 5447. This includes the odd discriminants
\(-419,-5447\). The degrees hold at every prime away from each character's
conductor, including 2 and the other level prime when applicable.

*Proof.* Write \(V=(\mathbb Z/2)^2\), with coordinates given by
\(\chi_{13},\chi_{-5447}\), and \(\nu(g)\) for their two bits on a
Galois element. In the group ring \(R=\mathbb T[V]\) put
\[
 \rho_*(g)=[\nu(g)]\rho(g),\qquad
 y=[\nu(\sigma)]T_2,\qquad
 B=\mathbb F_2[\operatorname{tr}\rho_*(g):g\in G_{\mathbb Q}],\qquad
 H=B[y].
\]
The ring \(R\) is local with residue field \(\mathbb F_2\), because the
augmentation ideal is nilpotent modulo the maximal ideal of \(\mathbb T\).
The same holds for \(B,H\). By Chebotarev, \(B\) is generated by the
twisted good odd operators. Both subalgebras are graded inside \(R\) and
augmentation sends \(H\) onto \(\mathbb T\). Until we apply augmentation,
use \(T_p\) for the twisted good operators and \(T_2=y\). The symbols
\(a,b,w,E\) use the displayed formulas with these conventions.
Projection to degree one in the first coordinate is a derivation
\(\partial\). Since the signs of \(\chi_{13}\) at \(2,3,5,11\) are
\(-,+,-,-\),
\[
 \partial w=1+w,\quad \partial a=0,\quad\partial b=b,\quad
 \partial E=E .
\]

**Descent to the trace ring.** Choose four group elements whose residual
matrices form a basis as above. Their matrices in \(R\) span a free
rank-four \(B\)-algebra \(\mathcal M\) containing all group matrices.
Indeed the trace pairing in that basis has invertible determinant in
\(B\), and traces of products are in \(B\), so all coordinates of group
matrices are in \(B\). Modulo the maximal ideal \(\mathfrak n\) of
\(B\) this algebra is \(M_2(\mathbb F_2)\). Lift the first diagonal
matrix unit to an idempotent \(q\) in \(\mathcal M\) by repeatedly
squaring a lift, since its idempotence error is nilpotent.
The direct summand \(\mathcal M q\) is free of rank two over \(B\).
Its left action gives a representation over \(B\) which becomes the
given representation over \(R\), since \(\mathcal M\otimes_B R=M_2(R)\)
and the lifted idempotent has rank one. Choose the residual basis to
agree with the cotangent calculation.

The argument of the cotangent bound applies to this representation.
Here are the checks for the extra twist and the smaller ring.

- The determinant stays 1. Inertia at the level primes still has trace
  zero and its residual action is nontrivial. Thus the unipotent inertia
  lemma gives rank-one coinvariants and scalars \(1+u,1+v\) at 419 and
  13 respectively, with \(u^2=v^2=0\). Under augmentation these are the
  original \(U_\ell\) eigenvalues before subtracting 1.
- At 2 the twist is unramified. The module \(\mathbb T^2\) of the
  original representation is finite flat in the sense of the flat-module
  lemma. It is a quotient of finitely many copies of the reduction of
  the lattice in fact (a) of the upper bound, since the finite algebra is
  generated as a module over its anemic image. The lattice argument
  using (c) works for that reduction. On \(R^2\) the twist permutes
  copies of this module by an unramified involution. This is still flat.
  Over the unramified quadratic extension take the product of copies
  of a flat model and descend with the same permutation by finite étale
  descent. The module \(B^2\) is a stable submodule of \(R^2\) after
  the change of basis above. Thus it and its tangent quotients are flat.
- The ordinary line characters are both multiplied by the same
  unramified order-two character with Frobenius value \([\nu(\sigma)]\).
  The exact matrix identities hold over \(H\) with \(t=y-1\) and
  \(s=y+y^{-1}\in B\), by the inclusion into \(R\).

Consequently \(\mathfrak n/\mathfrak n^2\) is spanned by \(a,b,c=T_{11}-1\).
Indeed the three odd rows form a basis of the dual of \(X/\langle D\rangle\)
and the dual cotangent space injects into \(X/\langle D\rangle\) by the
proof of the cotangent corollary. No equality in the bound is needed.
In particular \(\mathfrak n=(a,b,w)\). Number the three primes above 2
as in the field calculation, permuting the nilpotent basis by conjugation
if necessary. The level and local rows give
\(u\equiv a,\ v\equiv b\bmod\mathfrak n^2\), and
\[
 A=\rho_*(\tau)-1=\begin{pmatrix}h&\kappa\\j&h\end{pmatrix},\qquad
 C=\rho_*(\sigma)-1=\begin{pmatrix}z&f\\g&z+s\end{pmatrix},
 \qquad
 A\equiv(a+b)I+bE_{21},\quad C\equiv wI\pmod{\mathfrak n^2}.
\]
The equalities on the diagonals use the exact traces. These congruences
are in the trace ring filtration throughout.

**The dihedral restriction.** Compose augmentation on \(B\) with the
dihedral quotient to get \(\pi:B\twoheadrightarrow\mathbb D\).
The class group of the quadratic field of discriminant \(-5447\) is
cyclic of order 60. The projections of primes above \(2,3,11,13,419\)
to its 2-part have orders \(4,1,4,2,2\), respectively. The prime 5
is inert. These are field calculations in the checker. Over
\(\mathbb F_4\) the target is \(\mathbb F_4[x]/x^4\) with \(1+x\) the
class above 2. Thus
\[
 \pi(a)=\pi(b)=0,\quad\pi(u)=\pi(v)=x^2,\quad
 \pi(w)\equiv x\bmod x^2,\quad \pi(s)=x^2+x^3 .
\]
For the linear term at 11 expand
\(\zeta(1+x)^i+\zeta^{-1}(1+x)^{-i}\) with \(i\) odd and
\(\zeta+\zeta^{-1}=1\). The trace at 3 is 1, and at 2 the weight-one
trace is \((1+x)+(1+x)^{-1}\). In particular \(\pi(w)\) generates the
four-dimensional target already over \(\mathbb F_2\).

Let \(J=(a,b)\) in \(B\). For \(u+a\in\mathfrak n^2\) write
\(u+a=w^2r+P\), \(P\in\mathfrak nJ\). Its image shows \(r\equiv1\bmod
\mathfrak n\). Squaring gives \(w^4r^2=a^2+P^2\), so \(w^4\in J^2\).
Consequently \(B/J\) has dimension at most four, proving \(J=\ker\pi\).
Also \(\mathfrak n^2\cap J=\mathfrak nJ\). Indeed, for an element
\(w^2r'+P'\) of the intersection, \(P'\in\mathfrak nJ\), the image
of \(r'\) is divisible by \(\pi(w)^2\), and \(w^4\in J^2\).
By the trace comparison for the dihedral quotient, \(\pi(A)=0\).
The first-order formulas and Nakayama now give
\[
 J=(h,j),\qquad \kappa\in\mathfrak nJ .
\]

There is one more consequence of trace comparison. In the quotient
\(1+\pi(C)\) commutes with the image \(M\) of an element of \(G_k\)
of residual order three, since 2 splits in \(k\). Both off-diagonal
entries of the residual \(M\) and its trace are 1. Comparing the
off-diagonal entries in the commutation identity gives
\[
 \pi(f)\operatorname{tr}M=\pi(s)M_{12},\qquad
 \pi(g)\operatorname{tr}M=\pi(s)M_{21}.
\]
Thus \(f,g\equiv w^2\bmod(\mathfrak nJ+\mathfrak n^3)\).
For example, write \(f=w^2r'+P'\) as above and compare the coefficient
of \(x^2\). This is where the quotient determines a second-order
matrix entry without any assumption about the odd grading of the block.

**Bounding the kernel.** Since \(\det(1+C)=1\),
\((1+z)s=z^2+fg\), so \(s\equiv w^2\bmod\mathfrak n^3\).
Put \(e=t+z\). The entries of \(AC=tA\) and \(AC+CA=sA\) give
\[
 eh=\kappa g,\qquad ej=hg,\qquad hf=(e+s)\kappa,\qquad jf+\kappa g=sh .
\]
It follows that \(eJ\subset\mathfrak n^2J\), and the same holds for
\(EJ\) since \(E=e+z+w\). In particular \(hf\in\mathfrak n^3J\).
Replacing \(f\) by \(w^2\) first in \(hf\) and then in \(jf\) gives
\[
 w^2J\subset\mathfrak nJ^2+\mathfrak n^3J
       \subset\mathfrak nJ^2+\mathfrak n(w^2J).
\]
Nakayama applied modulo \(\mathfrak nJ^2\) yields
\(w^2J\subset\mathfrak nJ^2\). Also
\(EJ\subset\mathfrak n^2J=w^2J+\mathfrak nJ^2\).

The ideal \(L_0=w^2J+EJ\) of \(B\) is stable under \(\partial\) since
\(J\) is stable, \(\partial E=E\) and \(\partial(w^2)=0\). For
\(r_0\in L_0\subset\mathfrak nJ^2\) write \(r_0=wq_0+q_1\) with
\(q_0\in J^2,\ q_1\in J^3\). Then
\(\partial r_0\equiv q_0\bmod\mathfrak nJ^2\), so
\(q_0\in\mathfrak nJ^2\). Hence \(L_0\subset w^2J^2+J^3\subset
JL_0+J^3\). A second application of Nakayama gives \(L_0\subset J^3\).

Since \(u,v\) are square-zero lifts of the classes of \(a,b\),
both \(a^2,b^2\) lie in \(w^4B+\mathfrak n^2J^2\). Thus
\[
 J^3=(a^2,b^2)J\subset w^4J+\mathfrak n^2J^3
 \subset\mathfrak n^2J^3 .
\]
The last inclusion uses \(w^2J\subset J^3\). We conclude
\(J^3=0,\ w^2J=EJ=0\). Now \(w^6=0\) since \(w^4\in J^2\).
The square of \(u+a=w^2r+P\) gives \(a^2=w^4\), because
\(\mathfrak n^2J^2=0\) and \(w^4\mathfrak n^2=0\).
The same argument with \(v+b\) gives \(b^2=w^4\).

**Closing the presentation.** We have
\(\mathfrak n^5=\langle w^5\rangle\) and \(\mathfrak n^6=0\).
In \((1+z)s=z^2+fg\) the product \(fg\equiv w^4\bmod\mathfrak n^5\)
by the congruences for \(f,g\) and \(w^2J=0\). Therefore
\[
 s\equiv z^2+z^3\equiv w^2+w^3\pmod{\mathfrak n^5}.
\]
For the second congruence put \(P=z+w\equiv\lambda w^2\bmod
(\mathfrak nJ+\mathfrak n^3)\). The two corrections \(P^2,w^2P\)
both equal \(\lambda w^4\) modulo \(\mathfrak n^5\) and cancel.
Both \(s=y+y^{-1}\) and \(w^2+w^3\) have derivative equal to themselves.
Their difference must vanish, since \(\partial(w^5)=w^4+w^5\) and
\(w^4=0\) would also kill \(w^5\). Finally \(t^2=s(1+t)\) gives
\(E^2=(w^2+w^3)E+w^4\).

These relations give a surjection \(\mathcal P\to H\) since
\(B\) is generated by \(w,a,b\) and \(t=E+w\).
The following 16 monomials span \(\mathcal P\),
\[
  1,w,\ldots,w^5,\quad a,aw,b,bw,ab,abw,\quad E,Ew,Ew^2,Ew^3 .
\]
Indeed \(w^6=Ew^4=0\) follows from the displayed relations in the
presentation itself. The arithmetic lower bound of 16 at the final target of
\(\mathcal P\twoheadrightarrow H\twoheadrightarrow\mathbb T\)
forces both maps to be isomorphisms.

The grading of \(H\) now gives the asserted degrees of all good
operators and of \(T_2\). For a level prime \(\ell\) and a character
unramified there, project the group ring to the single bit of that
character. On inertia coinvariants the scalar is the original
\(U_\ell\) multiplied by the group element of Frobenius, since the
specialised twist is unramified. Coinvariants commute with this base
change and are free of rank one. Their scalar \(1+u\) or \(1+v\)
in \(H\) is the unique lift of \(U_\ell\) under augmentation.
The projection to the single bit sums the two sets of homogeneous
components separately, and the original grading is a direct sum after
identifying \(H\) with \(\mathbb T\). Hence \(U_\ell\) has the claimed
degree for that character as well.
There is no prescription for a character ramified at \(\ell\). ∎

At 5447 the anemic image has the twelve basis words without \(E\).
Its conductor in the full block is \((a,b)\) of dimension eight. Indeed
the kernel of multiplication by \(E\) from this subalgebra into the
quotient vector space by it is spanned by \(w^4,w^5,a,aw,b,bw,ab,abw\).
The exact lifts matter. Replacing \(w=a+c+ac\) by \(a+c\) preserves the
linear term but changes the product \(Ea\) from zero to \(a^2c=w^5\ne0\).

The [checker](hecke-slice-profiles/replay/check_reconstruction.py) constructs
the multiplication table from these monomials alone, verifies associativity,
Hilbert function \((1,4,5,3,2,1)\) and socle dimension 3, then evaluates
the monomials on the retained operators. Their rank is 16 and all 256
ordered products agree. It verifies the conductor, the containment of all
retained odd operators in the subalgebra and the three gradings
on the retained primes away from the appropriate conductor. These finite
checks are independent of the argument for the unrestricted prime set.
The arithmetic argument is conditional and has not been independently
reviewed.

#### Transferring the presentation

The [5447 proof](#full-reconstruction-at-5447) separates into a field
test giving an upper bound and a small test for sharpness. The latter
can be made entirely inside the image of the good odd operators.

**Proposition (Transfer of the 16-dimensional presentation).**
Let \(N=r\ell\) for distinct primes \(r\equiv3,\ \ell\equiv5\bmod8\).
Take a cubic field of discriminant \(D=-N\) in which 2 splits completely.
Assume the arithmetic hypotheses of the theorem at 5447 for this field
and factor. Impose these further conditions, all on the fields.

1. The 2-part of \(\operatorname{Cl}(k)\) is cyclic of order four,
   generated by a prime above 2. Both ramified primes project to elements
   of order two.
2. \(\mathcal R=(X/\langle D\rangle)^*\) has dimension three and is spanned by
   good odd rows. The three \(\gamma_i\) coincide, with value \(\gamma\).
   The level rows \(u_0,v_0\) at \(r,\ell\), together with \(\gamma\),
   form a basis of \(\mathcal R\).
3. After a permutation the \(\varepsilon_i\) are
   \(h_0,h_0+j_0,h_0\), where \(h_0,j_0\) span the plane
   \(\langle u_0,v_0\rangle\).

Using the traces and twist algebra \(B\subset H\) of that proof, take
\(w,a,b\) lifting \(\gamma,u_0,v_0\) respectively. Require that \(1+w\)
be odd for the \(\chi_\ell\) grading and that \(\pi(a)=\pi(b)=0\) in
the dihedral quotient. Such expressions in good odd traces exist.
With \(E=y+1+w\) the same seven relations give surjections
\[
             \mathcal P\longrightarrow H\longrightarrow\mathbb T .
\]
They are isomorphisms if and only if the images of \(w^5,abw\) in
\(\mathbb T\) are linearly independent. In this case the twist gradings
descend for every divisor of \(N\), with the same conductor restrictions
as at 5447.

*Proof.* Use the two bits \(\chi_\ell,\chi_D\). Descent of the matrices,
flatness at 2 and the cotangent bound use only the standing inputs.
The row map \(\mathcal R\to\mathfrak n/\mathfrak n^2\) is surjective, so it
suffices to lift rows. In particular we need no prior injectivity.
Write \(\partial\) for projection to the odd part for \(\chi_\ell\).

First take \(w_0\) to be any sum of residually shifted good traces
representing \(\gamma\). The residue of the derivative of each shifted
trace is its row evaluated on the rational generator \(\ell\) of \(X\).
Indeed only a degree-three prime can contribute. Its residue symbol on
\(\ell\) is given by \(\chi_\ell\), while a rational unit is a square
over the degree-two residue field. Thus \(\partial w_0\) has residue 1
by \(\ell\equiv5\bmod8\). Write \(1+w_0=O+Q\) with \(O\) odd and \(Q\)
even. Set \(1+w=O(1+Q)\). This changes the lift by
\((O+1)Q\in\mathfrak n^2\).

The map \(\pi\) respects this grading by the genus character in the
dihedral proposition, as is seen on all good traces. Over \(\mathbb F_4\)
write \(1+x\) for the class above 2. An odd unit with residue 1 is a
linear combination of \(1+x,(1+x)^3\) whose coefficients sum to 1.
Thus \(\pi(w)\equiv x\bmod x^2\), and \(\pi(w)\) generates \(\mathbb D\)
over \(\mathbb F_2\). Both level scalars minus 1 have image \(x^2\).
Consequently arbitrary lifts of \(u_0,v_0\) map into the square of the
maximal ideal of \(\mathbb D\). Subtract the unique combinations of
\(w^2,w^3\) that kill their images to obtain \(a,b\).

Here are the points at which the previous proof uses the field.
The square-zero lift \(u\) of \(u_0\) has \(u+a=w^2R+P\) with
\(R\) a unit and \(P\in\mathfrak n(a,b)\), by comparison at \(x^2\).
This gives \(w^4\in(a,b)^2\) and hence \(J=(a,b)=\ker\pi\) as before.
In particular \(J\) is stable under \(\partial\), even without specifying
degrees for its two generators. The inertia matrix has first-order
entries \(h_0,j_0\) in the two positions used at 5447, so \(J=(h,j)\)
and \(\kappa\in\mathfrak nJ\). The Frobenius matrix has scalar first
order \(wI\). Its trace in the quotient is still \(x^2+x^3\), so commuting
with the residual order-three lift again gives
\(f,g\equiv w^2\bmod(\mathfrak nJ+\mathfrak n^3)\).
These are precisely the inputs to the two ideal bounds at 5447.
In particular \(\partial E=E\), since \(\chi_\ell(2)=-1\).
The same ordered ordinary identities, derivation and Nakayama arguments
give \(w^2J=EJ=J^3=0\). Applying the square-zero comparison to *both*
level lifts gives \(a^2=b^2=w^4\). The determinant and derivative
calculation for \(s\) is unchanged, giving the last relation for \(E\).
This proves the two surjections.

The socle of \(\mathcal P\) has basis \(w^5,abw,Ew^3\), by multiplication
on the displayed 16 words. In the quotient \(\mathbb D_2\) the first
two vanish but the third has nonzero \(Y\)-coefficient \(\pi(w)^3\)
in the free basis \(1,Y\) of the dihedral proposition. Thus injectivity
on the socle reduces to the two stated images. Every nonzero ideal in
an Artinian local ring meets the socle, by taking its last nonzero
multiple by a power of the maximal ideal. Hence this test detects any
kernel of the composite. When it passes, augmentation identifies the
grading with one on the factor, including the unramified level operators
by the coinvariant argument at 5447. ∎

The lower bound matters. For example \(\mathcal P/(w^4)\) still maps
onto \(\mathbb D_2\), satisfies the seven identities and has the same
layers through degree three. Its dimension is 14, since only \(w^4,w^5\)
are lost. This is an algebraic control. There is no claim that this
smaller quotient occurs as a Hecke factor.

#### Blind full reconstruction at 8759

[The prediction](hecke-slice-profiles/data/pilot/prediction_8759.json)
was committed as `1cff2e486` before computing modular symbols at this
level. The level was selected by field data to test transfer from 5447,
so this is a targeted test on one unseen factor. The frozen coordinates are
\[
  w=T_{13}+1,\qquad a=T_{23}+T_{13}^2,\qquad b=T_7,
  \qquad E=T_2+T_{13}.
\]
The prediction gives the seven relations of \(\mathcal P\), dimension
16, Hilbert function \((1,4,5,3,2,1)\) and socle dimension 3.
In degree two the kernel is spanned by \(a^2,b^2,Ea,Eb,E^2\).
Their ideal leaves five cubics \(w^3,w^2a,w^2b,w^2E,wab\).
The full presentation kills \(w^2a,w^2b\) and
specifies the higher terms of the squares.

**Field audit.** Here \(8759=19\cdot461\) and the cubic polynomial is
\(z^3-z^2+18z+16\). The field has discriminant \(-8759\), index of the
power basis 2 and class number one. In the basis \((-1,\eta,19,461)\)
of \(X\), with \(\eta=1689519z^2-429767z-1490841\), the good rows are

| Prime | Residual trace | Row | Class |
|---:|---:|:---:|:---:|
| 13 | 1 | `0011` | \(w\) |
| 23 | 1 | `1110` | \(a\) |
| 7 | 0 | `0100` | \(b\) |

The two level rows are \(a,b\) in order. The unit residues above 2
are \(7,1,1\bmod8\), giving \(\varepsilon=(a,a+b,a+b)\) and
\(\gamma=(w,w,w)\). Moving the exceptional entry to the second
position gives \(h_0=a+b,\ j_0=b\). Thus the first-order assumptions
are checked in the field, before any equality in the cotangent bound.

The quadratic class group is cyclic of order 108. In the 2-part, the
classes above \(2,13,19,23,461\) have orders \(4,4,2,2,2\), respectively.
The prime 7 is inert in \(k\). At 23 both inverse classes project to
\((1+x)^2\) and the cubic character values add to 1. Thus the trace there
is \(1+x^2\). The trace at 13 has constant and linear coefficients 1,
so its square is also \(1+x^2\). This explains the correction in \(a\).
The signs of \(\chi_{461}\) at \(2,13,23,7\) are \(-,-,+,-\).
In particular \(1+w\) has the required degree and the transfer proposition
applies.

**A four-operator check.** The short calculation below was devised after
the prediction. It uses no cyclic Hecke lattice. In PARI's full weight-two
symbol space of sign \(+1\), let \(L\) be the \(\mathbb Z_2\)-lattice of
symbols integral on every path. The matrix of values of PARI's basis on
the 1541 path generators is integral of rank 772 modulo 2. Hence that basis
spans \(L\), by a unit minor. Here we use
[PARI's descriptions of `mspathgens` and `mseval`](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#mspathgens).
At weight two all Hecke operators preserve \(L\), since the double coset
action sums values on paths and the coefficient action is trivial.

On \(L/2L\) take just
\[
             V=\ker (T_{23}+1)^{1024}.
\]
This stabilised kernel has dimension 16. The checker verifies over the
rationals that \(T_{23}\) acts by 24 on the three-dimensional Eisenstein
space. Thus the primary summand lifting \(V\) is cuspidal.
The restrictions of \(T_{23},T_2,T_7,T_{13}\) have residues \(1,1,0,1\)
and generate a local algebra of dimension 16 on \(V\).

Why does this identify a full factor? The idempotent selecting
\(T_{23}\equiv1\) lifts in the finite Hecke algebra over \(\mathbb Z_2\)
by the coprime factorisation of the characteristic polynomial modulo 2.
Write \(e\) for it. Then \(eL\) is free of rank 16. The corresponding
summand of the cuspidal Hecke algebra has the same rank. Indeed over
characteristic zero the integration pairing used in the cyclic lattice
argument identifies the ranks on symbols and forms. On forms the
pairing \((T,f)\mapsto a_1(Tf)\) is perfect over the field. The
operators \(T_n\) detect every coefficient, and an operator in the left
kernel kills every form by commutation with all \(T_n\). Restrict by
\(e\) and use torsion-freeness. Consequently the mod 2 Hecke summand
has dimension 16 and its image already contains a 16-dimensional local
algebra. It acts faithfully and is that local algebra.

This rank argument avoids a possible error in using the path lattice.
For the maximal ideal \(\mathfrak m\) the module \(V\) has
\(\dim V/\mathfrak mV=\dim V[\mathfrak m]=2\), computed by the sum of
images and intersection of kernels of the four shifted operators.
In particular \(V\) is neither cyclic nor the dual of the regular module.
The algebra has socle dimension 3. On \(V\) the three socle **operators** are
independent, although their values on any one vector lie in a space of
dimension two.

**Comparison in the frozen coordinates.** The short calculation finds rank
16 for the predicted words. All seven relations and all 256 ordered basis
products agree, including the terms in degrees four and five. The measured
Hilbert function is \((1,4,5,3,2,1)\) and the socle dimension is 3.
As a negative control set \(a'=T_{23}+1=a+w^2\). It has exactly the same
linear term. Nevertheless
\[
       (a')^2=0\ne w^4,\qquad w^2a'=w^4\ne0,\qquad Ea'=Ew^2\ne0 .
\]
Thus three exact equations would fail without the predicted correction.

The [checker](hecke-slice-profiles/replay/check_blind_8759.py) checks the
frozen digest, certifies both fields with `bnfcertify` and recomputes the
local rows. It builds the model by eliminating all monomial multiples of
the seven relations modulo degree seven. This suffices because the
relations already give \(w^6=Ew^4=0\), and reduction to the 16 words
never decreases total degree. Degree six vanishes in the elimination.
The comparison uses no search for a basis change.

From `hecke-slice-profiles/` with Python 3.12 and PARI/GP 2.15.4 run

```sh
python3 replay/check_blind_8759.py --model-only
python3 replay/check_blind_8759.py --short
```

The first command uses only the prediction and field data. The second
recomputes the four modular-symbol matrices from scratch.

**Regular representation.** The longer calculation uses the cyclic
lattice of the squarefree-level replay. There are 769 cusp forms, 1540
Hecke vectors and lattice index \(2^6\) in the chosen coordinates.
Of the three rational blocks of dimensions 3, 8 and 16, exactly one
matches the field traces, ordinarity and the level eigenvalues.
Its residue tuple in increasing prime order is `1110010111101`.
On this block the [retained matrices](hecke-slice-profiles/data/pilot/hecke_named_8759.json.gz)
give the same seven relations, full rank and all 256 ordered products.
The three socle operators have independent images on a common vector
here. The twelve shifted odd operators have the predicted first-order
rows and lie in the span of the twelve words without \(E\).
The entire quadratic kernel agrees. The named operators give graded
dimensions \((12,4),(8,8),(8,8)\) for \(\chi_{-8759},\chi_{461},\chi_{-19}\)
respectively, omitting primes dividing the corresponding conductor.

Run `python3 replay/check_blind_8759.py` for the retained matrices.
To compare every column with fresh GP output, use a new empty directory
for `WORK` and run

```sh
HECKE_LEVEL=8759 HECKE_SEED=1 HECKE_PRECISION=256 HECKE_THREADS=4 HECKE_WORK=WORK \
  gp -q replay/hecke_squarefree.gp
python3 replay/check_blind_8759.py --raw WORK/named_8759.json
```

Both calculations use PARI's modular symbols and the same polynomial
comparison. They are internal checks on different lattices. The exact
presentation of the measured factor follows from the rank and product
checks. Its identification with the field's ordinary factor and the
argument giving twist degrees at **all** allowed primes retain the
arithmetic hypotheses above. The field criterion proves an upper bound.
The matching lower bound follows independently below.

#### An arithmetic lower bound from norm counts

There is a direct way to reach both missing socle classes. Construct two
weight-two cusp forms on which the two operators give the identity matrix
times a single residual eigenform. Localising preserves that eigenform.
The construction below uses only integral quadratic forms, congruences and
the cubic fields. It neither isolates a space of modular symbols nor uses a
measured Hecke dimension.

**Theorem (Arithmetic witnesses at 5447 and 8759).**
For either row of the table let \(F\) be the normalised mod 2 eigenform
constructed below and \(\mathbb T\) its local factor in the full weight-two
Hecke algebra of \(\Gamma_0(N)\) modulo 2. Use these exact operators.

| \(N\) | Cubic polynomial | \(w\) | \(a\) | \(b\) |
|---:|---|---|---|---|
| 5447 | \(z^3-z^2-14z+40\) | \(T_3T_{11}+1\) | \(T_3+1\) | \(T_5\) |
| 8759 | \(z^3-z^2+18z+16\) | \(T_{13}+1\) | \(T_{23}+T_{13}^2\) | \(T_7\) |

There are two mod 2 cusp forms \(f_1,f_2\) at level \(N\) such that
\[
  \begin{pmatrix}w^5 f_1 & w^5 f_2\\ abw f_1 & abw f_2\end{pmatrix}
  =\begin{pmatrix}F&0\\0&F\end{pmatrix}.
\]
In particular \(w^5,abw\) are independent in \(\mathbb T\).
In fact \(\dim_{\mathbb F_2}\mathbb T\ge16\) at both levels. This is a
finite arithmetic proof with the classical theta and Sturm inputs below.
It does not require the hypotheses giving the upper bound. With those
hypotheses, the transfer proposition now gives the full presentation and
twist gradings at both levels without using modular symbols.

*Proof.* We first specify the target, then give an exact certificate for
the displayed identities. The last step gives the stronger dimension
bound without using the presentation.

**The target.** Put \(k=\mathbb Q(\sqrt{-N})\). Each cubic is irreducible
modulo the prime \(s_0=3,23\) respectively and has discriminant \(-4N\).
At 2 its simple odd root lifts and the discriminant is a square in
\(\mathbb Q_2\), so all three roots lie there. Its splitting field is an
\(S_3\)-extension with quadratic subfield \(k\). The cubic extension of
\(k\) is unramified. Indeed at each odd ramified prime the discriminant
has valuation one, so inertia is a transposition and already acts
faithfully on \(k\). Thus by class field theory we have a cubic class
character \(\psi\), unique up to inversion by the class calculation below.

Write \(g=\sum_{\mathfrak a}\psi(\mathfrak a)q_{\rm exp}^{\mathrm N\mathfrak a}\)
over integral nonzero ideals, with \(q_{\rm exp}\) the Fourier variable.
This is the weight-one cusp eigenform of character \(\chi_{-N}\) attached
to the nonreal character \(\psi\). See
[Conrey and Iwaniec, §2, (2.14)–(2.18) and the nonreal case after (2.20)](https://arxiv.org/pdf/math/0111012).
The coefficients are integral by pairing conjugate ideals. The full theta
series \(\Theta_0\) of the principal binary norm form has the same
weight and character and reduces to 1 by sign symmetry. Hence
\[
 F=\overline{g\Theta_0+g^2}
   =\bar g(q_{\rm exp})+\bar g(q_{\rm exp}^2)
\]
is the reduction of an integral weight-two cusp form, with first
coefficient 1. Its odd eigenvalues are the residual cubic traces,
including 1 at each ramified prime. This follows from the Euler factors
and the odd Hecke formula modulo 2. At 2 the weight-one coefficient
is 2, so \(T_2\bar g(q_{\rm exp})=\bar g(q_{\rm exp}^2)\) in weight two
and \(T_2 F=F\). Here the weight-two \(T_2\) acts
on the indicated reductions. The checker therefore sets \(c_1=1\), \(c_r=1\) at
primes dividing \(2N\) and, at every other prime, \(c_r=1\) exactly
when the cubic has no root modulo \(r\). It uses
\(c_{rn}=c_r c_n+[r\nmid 2N,\ r\mid n]c_{n/r}\) modulo 2.

**The source forms.** The construction is related to
[Kohel's quaternionic theta pairing, p. 9](https://www.i2m.univ-amu.fr/perso/david.kohel/pub/hecke.pdf).
Here we verify the required Hecke identities on lattices directly. We do
not require a basis theorem or faithfulness of a quaternionic module.
Write \(N=pq\). In the following table each four-tuple is a row of a
basis \(A_h\), in the order shown.

| \(N\) | \((p,q,m)\) | \(h\) | Rows of \(A_h\) |
|---:|---|---:|---|
| 5447 | \((13,419,2)\) | 1 | \((4,0,0,0),(0,4,0,0),(2,2,2,0),(2,1,0,1)\) |
| 8759 | \((19,461,1)\) | 1 | \((4,0,0,0),(0,4,0,0),(2,0,2,0),(0,2,0,2)\) |
| 8759 | \((19,461,1)\) | 3 | \((12,0,0,0),(0,12,0,0),(-2,-8,2,0),(-4,-2,0,2)\) |

Take \(t\) the least nonnegative root of \(t^2=-m\bmod q\).
For \(x=(a_0,b_0,c_0,d_0)\in\mathbb Z^4 A_h\) put
\[
 Q_h(x)=\frac{a_0^2+mb_0^2+pc_0^2+mpd_0^2}{16h},\qquad
 M(x)=\begin{pmatrix}a_0+tb_0&-p(c_0+td_0)\\
                    c_0-td_0&a_0-tb_0\end{pmatrix}\pmod q .
\]
For \(X\in\mathbb P^1(\mathbb F_q)\) impose \((-2,1)M(x)X=0\),
writing \(X\) as a column. Let \(\Theta_{h,X}\) be the full theta
series of this sublattice. The checker constructs an index-\(q\) kernel
basis and verifies for each Gram matrix \(G\) that it is even integral,
\(\det G=N^2\) and \(NG^{-1}\) is even integral. Hence the series are
holomorphic of weight two, level dividing \(N\), with trivial character,
by the even-lattice theta transformation theorem as stated in
[Rouse, §2](https://arxiv.org/pdf/1802.03437v1).

For each column take the cusp form
\[
                 H_{h,X}=\frac{(T_{s_0}-(s_0+1))\Theta_{h,X}}2 .
\]
Here is why the division is legitimate. In weight two at squarefree
level every good \(T_s\) multiplies the constant term at **each** cusp
by \(s+1\). Indeed the determinant-\(s\) representatives
\(\mathrm{diag}(s,1)\) and \(\left(\begin{smallmatrix}1&j\\0&s\end{smallmatrix}\right)\)
for \(0\le j<s\) preserve the gcd of the cusp denominator with \(N\),
which determines the cusp at squarefree level. For the latter assertion,
given two scaling matrices with lower rows \((c,d),(c',d')\), choose a
translation by \(u\) between them with \(c'd-d'c-uc'c=0\bmod N\)
prime by prime. Of the \(s+1\) images of a primitive cusp column, one
has content \(s\) and the others have content 1. Upon completing the
primitive image to a scaling matrix the upper triangular remainder
has diagonal \(e,s/e\) for content \(e\). Its weight-two factor on the
constant is \(e^2/s\), with sum \(s+1\). This proves cuspidality.
All positive theta coefficients are even by \(x\leftrightarrow-x\).
Thus the divided cusp form has integral Fourier coefficients.

**Arithmetic implementation of a good operator.** For each required odd
prime \(s\) and each \(h\), the checker constructs \(s+1\) substitutions.
For each substitution take a source lattice from the table at the same
level, indexed by \(k'\). Its coefficient vector \(u\) maps to \(uR\)
in the \(h\)-basis. The following are checked over the integers or the
specified finite fields.

1. \(R\) is integral of determinant \(\pm s^2\) and
   \(Q_h(uRA_h)=s Q_{k'}(u A_{k'})\).
2. The images modulo \(s\) are planes meeting pairwise only at zero.
   Their union is exactly the zero set of \(Q_h\) on the coefficient
   space modulo \(s\), checked by enumerating all \(s^4\) vectors.
3. For an explicit invertible two-by-two matrix \(D\) modulo \(q\),
   \(M(uRA_h)\) is a fixed nonzero scalar times \(M(uA_{k'})D\).
   This linear identity is checked on the four basis rows.

To find substitutions, `neighbours` tries vectors \(v\) with
\(Q_1(v)=shk'\). The matrix `W` in the checker is right multiplication
by \(v\) in the basis \(1,i,j,ij\) with \(i^2=-m,\ j^2=-p,\ ij=-ji\).
It solves \(4k'R A_h=A_{k'}W\) and takes \(D=M(v)\). Only the three
checks above matter for the proof.

Each image lattice is the full inverse image of its plane by the index
check. Therefore a vector of norm \(sn\) enters exactly once unless
its coefficient vector is divisible by \(s\), when it enters \(s+1\)
times. In the latter case dividing by \(s\) preserves the line condition
and gives norm \(n/s\). Thus the positive coefficients count
\(r_{h,X}(sn)+s r_{h,X}(n/s)\), where \(r\) counts representations and
the second term vanishes for \(s\nmid n\). The constants agree as well.
This proves the exact identity
\[
           T_s\Theta_{h,X}=\sum_{\text{substitutions}}\Theta_{k',DX}.
\]
In particular arbitrarily long words can be evaluated by composing
substitutions without increasing the Fourier cutoff.

**The finite certificate.** Run
`python3 replay/check_arithmetic_lower_bound.py` from
`hecke-slice-profiles/` with Python 3.12. The
[standalone checker](hecke-slice-profiles/replay/check_arithmetic_lower_bound.py)
contains the two masks per level in `WITNESSES`. The low bit comes first,
with increasing \(h\) and lines \((1,0),\ldots,(1,q-1),(0,1)\) within
each lattice. Define \(f_i\) to be the reduction of the sum of the
\(H_{h,X}\) selected by mask \(i\). To find such masks one can solve a
binary linear system with a column for each \(H_{h,X}\), stacking the
coefficients of the six operator images below. Verification just evaluates
the specified sums.

The checker enumerates one vector of each nonzero sign pair in a norm
ball by the triangular basis, using integer square roots. The last nonzero
coordinate is positive. Each vector satisfies either one line condition or
all of them. These counts give half the positive theta coefficients.
On them the cusp operation reduces to \(T_{s_0}\) since \(s_0+1\) is
even. Each substitution sum is also compared with the direct Hecke rule
through \(\lfloor B/s\rfloor\) where the input coefficients suffice.

| \(N\) | Sublattices | Primes in substitutions | \(B\) | Odd coefficients of \(F\) through \(B\) |
|---:|---:|---|---:|---:|
| 5447 | 420 | \(3,5,11\) | 980 | 317 |
| 8759 | 924 | \(7,13,23\) | 1540 | 485 |

For \(w^5,abw\) the resulting columns through \(B\) are \((F,0)\)
and \((0,F)\). In addition each of
\[
              w^2a,\quad w^2b,\quad a^2+w^4,\quad b^2+w^4
\]
kills **both witnesses** through \(B\). No relation in the full algebra
was assumed. Since \(B=[\mathrm{SL}_2(\mathbb Z):\Gamma_0(N)]/6\),
[Sturm's theorem, Stein Theorem 9.18](https://wstein.org/books/modform/modform/newforms.html)
at weight two and the prime 2 gives the identities in every degree.
The constant coefficients vanish by cuspidality.

**Localisation and eight kernel elements.** Apply the local idempotent
of \(F\) to the witnesses. It fixes the nonzero \(F\) and commutes
with the operators.
The two displayed responses therefore prove independence in \(\mathbb T\).
We claim that the following eight elements are independent in this factor.
\[
                 a,b,\quad aw,bw,\quad w^4,ab,\quad w^5,abw.
\]
To see this apply a putative relation to the two projected witnesses.
Multiplying first by \(aw\) isolates the coefficients of \(a,b\) against
the two responses \(w^5,abw\). All other terms vanish on the witnesses,
since \(w^2a,w^2b\) kill them and \(w,a,b\) kill \(F\).
After removing \(a,b\), multiplication by \(w\) isolates the coefficients
of \(w^4,ab\). Multiplication by \(a\) then isolates those of \(aw,bw\).
The final pair is already independent.

**Eight more dimensions.** We spell out the part of the dihedral argument
needed here. The class groups have orders \(H=60,108\), generated by
primes over \(11,13\), respectively. The checker counts reduced positive
binary forms of discriminant \(-N\) for the upper bound. Indeed each
ideal class gives a primitive norm form up to proper equivalence,
and reducing by translations and oriented swaps gives
\(|b|\le a\le c\), with \(b\ge0\) on the boundary. For a split prime
\(l\) the form of a prime power of exponent \(j\) has first coefficient
\(l^j\) and middle coefficient a lift of a root of
\(b^2=-N\bmod 4l^j\). This follows from the ideal
\((l^j,(-b+\sqrt{-N})/2)\), whose quotient is cyclic. Thus the ideal
is supported at only one prime above \(l\). Either choice of prime
gives the same minimum. The reduced minimum is \(a\), as the form dominates
\(a(x^2-|xy|+y^2)\), and equals 1
precisely for a principal ideal. The generator test checks exponent
\(H\) and excludes \(H/d\) for each prime \(d\mid H\).
The same minimum test gives order four above 2 in the 2-part, order one above
3 at 5447 and order two above 23 at 8759.

Use \(R=\mathbb F_4[C_4]=\mathbb F_4[x]/(x^4)\) with \(1+x\) the
class above 2 in the 2-part. Let \(G\) be the series of \(g\) with
each coefficient contribution tagged by the 2-part of the ideal class
in \(R\). It defines an \(R\)-valued reduced weight-two cusp form by
multiplication by \(\Theta_0\) before reduction. In detail, in
characteristic zero each component is a combination of the
weight-one series of \(\psi\eta\) for characters \(\eta\) of the
2-part by finite Fourier inversion. They are all cuspidal. The actual
component sums have integral coefficients in \(\mathbb Z[\zeta_3]\),
so the division in Fourier inversion occurs only in characteristic
zero. Equivalently one can take the two integral coordinates in
\(1,\zeta_3\) by using conjugation.

The good odd operators on \(G\) act by the tagged traces and the level
operators by the tagged ramified classes. At 2 let \(t_2\) be the tagged
trace. The same coefficient calculation as for \(F\) gives
\(T_2G=t_2G+G(q_{\rm exp}^2)\) and \(T_2G(q_{\rm exp}^2)=G\).
The two series are independent over \(R\) by their first two coefficients.
Their span belongs to the factor of \(F\), since all odd residues agree
and \(T_2\) has only eigenvalue 1 modulo \(x\).

On this span \(w\) acts by a uniformiser of \(R\) and \(a,b\) act by
zero. Indeed a generator class at 11 or 13 with nontrivial cubic value
gives a trace with constant and linear coefficients 1. The trace at 3
at 5447 is 1. At 8759 the trace at 23 is \(1+x^2\), the square of
the trace at 13. The primes 5 at 5447 and 7 at 8759 are inert in \(k\).
This kills all eight independent elements just found. Meanwhile
\(w^j,T_2w^j\) for \(0\le j<4\) have independent images already by
applying them to \(G\), since \(G,T_2G\) are an \(R\)-basis.
This proves the lower bound. ∎

The argument gives an arithmetic certificate at the two specified
levels. It leaves open a uniform construction of the witness forms
from the field conditions of the transfer proposition alone.

#### Completeness for a two-prime family

Here a socle bound and a single derivation suffice to prove that the local
equations are complete. In particular there is no need to measure the
cotangent space first.

**Theorem (Completeness for a two-prime family).**
Let \(N=r\ell\) for distinct odd primes with
\[
 r\equiv3\bmod4,\qquad \ell\equiv1\bmod4,\qquad
 N\equiv7\bmod8,\qquad (\ell/r)=-1.
\]
Let the cubic field \(K_3\) have discriminant \(D=-N\), odd class number and complete
splitting at 2. Choose a fundamental unit \(\eta\) of norm \(-1\).
Require its three values in \(\mathbb Z_2^\times\) to be pairwise distinct
modulo 8. This condition is unchanged by inversion.

The natural residual \(S_3\) representation defines an ordinary full
weight-two factor \(\mathbb T\) of \(\Gamma_0(N)\) modulo 2. Then, in the coordinates defined below,
\[
 \mathbb T=\mathbb T/\mathfrak m^3
 \simeq P=\mathbb F_2[u,x,b,h]/\big(u^2,(x,b,h)^2\big).
\]
In particular the Hilbert function is \((1,4,3)\), the dimension is 8,
the socle has dimension 3 and the maximum slice rank is 4. Neither the
embedding dimension nor any Hecke dimension is a hypothesis.

*Proof.* We first justify the arithmetic steps used in this family.
We work with the full integral algebra at tame level before reducing
modulo 2. Two changes from the general arguments simplify the proof.
A lattice in a rational **subquotient** of copies of the Tate module
suffices for flatness. A single calculation on \(X_1(N)\) gives both
the socle bound and the derivation. It avoids twisting newforms at a
prime of their conductor.

**The curve and the residual system.** We can extend scalars to the
integers \(\mathcal O\) of an unramified extension of \(\mathbb Q_2\)
containing the \(N\)-th roots of unity. Write \(E\) for the residue
field. Dimensions, kernels and the claimed isomorphism in specified
coordinates can be checked after this faithfully flat extension.
The relevant maximal ideals have residue field \(\mathbb F_2\)
before extension.

Use [Conrad, Arithmetic moduli of generalized elliptic curves](https://math.stanford.edu/~conrad/papers/kmpaper.pdf),
Theorems 3.2.7, 4.2.1, 4.3.6 and 4.3.7, with auxiliary level 1,
\(N\ge5\) and \(2\nmid N\). The compactified \(X_1(N)\) over
\(\mathcal O\) is a smooth proper curve with geometrically connected
fibres, a scheme with a relatively ample cusp divisor. At this good
prime the reduced cusps are relatively étale (the Tate charts have
width dividing \(N\)). At infinity use the Tate curve with a primitive
\(N\)-th root as point and parameter \(q\). In the one-gon chart of
Theorem 4.3.7 one can rescale the parameter by a root of unity.

We use the usual complex uniformisation of this moduli problem.
Weight-two cusp forms are regular differentials \(f(q)\,dq/q\),
and allowing simple poles at the cusps gives all weight-two forms.
See [Darmon, Diamond and Taylor](https://wstein.org/edu/Fall2003/252/references/darmon-diamond-taylor/Darmon-Diamond-Taylor-Fermats_Last_Theorem.pdf)
(hereafter DDT), Theorem 1.15 and §1.3. This identification also
specifies the lattice. For either differential bundle, or the Hodge
bundle in weight one with cuspidal vanishing, a section in characteristic
zero with integral expansion at infinity extends. Indeed the only possible
vertical pole is along the single special fibre. Multiplying by the least
power of 2 clearing a positive pole would give a nonzero reduction with
zero expansion, impossible on the geometrically integral fibre. The same
expansion argument gives descent of a characteristic-zero section with
coefficients in the ground field, by taking finitely many coefficients
that separate a basis. For weight one use the invariant differential
of the Tate curve to trivialise the Hodge bundle. In particular reduction
of such a section gives a Katz form. For regular and logarithmic
differentials reduction gives the whole corresponding space by base
change (duality and connectedness for the former, vanishing of \(H^1\)
for the latter).

The discriminant is fundamental. The normal closure has group \(S_3\)
and is cyclic of degree three and unramified over \(k=\mathbb Q(\sqrt D)\).
Indeed inertia at a prime of \(N\) is a transposition by squarefreeness,
and \(k\) is imaginary. Take the cubic class character cutting out this
extension. As in [the theta construction](#an-arithmetic-lower-bound-from-norm-counts),
[Conrey and Iwaniec, §2, (2.14)–(2.18) and the nonreal case after (2.20)](https://arxiv.org/pdf/math/0111012)
give an integral weight-one theta eigenform \(g\) of character \(\chi_D\)
and the principal theta series \(\Theta_0=2\theta_{[1]}\equiv1\bmod2\).
Here \(N\) is odd squarefree and \(D<-4\). Conjugate ideals pair the
nonrational coefficients. The induced representation reduces to the
natural \(S_3=\mathrm{GL}_2(\mathbb F_2)\) representation \(\bar\rho\),
as seen from the good Euler factors. Its two order-three eigenlines are
exchanged by a transposition, so it is absolutely irreducible. Complete
splitting gives \(\bar\rho(\mathrm{Frob}_2)=I\). The theta calculation
above gives the normalised eigenform
\(F=\overline{g\Theta_0+g^2}=\bar g(q)+\bar g(q^2)\) of weight two
with trivial character, \(T_2=1\) and \(U_r=U_\ell=1\) on \(F\).
This gives the required full maximal ideal at both levels of structure.

**Galois representations and the bad operators.** Write \(H\) for
the local integral \(\Gamma_0(N)\) algebra at this system. We use DDT,
Theorem 1.22, Lemma 1.48, (3.1.1) and Theorem 3.1(a)–(e). These state
the newform decomposition and the weight-two representation results
in the arithmetic Frobenius convention. For the local compatibility
underlying (d) and (e) see [Carayol, §0.3–0.7, Théorème (A)](https://numdam.org/item/10.24033/asens.1512.pdf).
Here the base field has degree one, so the extra even-degree hypothesis
does not apply. Both level primes differ from the coefficient prime.
Carayol uses geometric reciprocity. We use the explicit Tate-module
normalisation of DDT throughout.

Every characteristic-zero eigensystem in this summand is new at both
level primes. Indeed its residual characteristic polynomials agree at
good primes with those of \(\bar\rho\), hence everywhere by Chebotarev
and continuity. Brauer–Nesbitt and absolute irreducibility identify
the reduction of any stable lattice. A form from a proper divisor of
\(N\) would give an unramified representation at a missing prime,
contrary to the residual inertia there. Consequently \(H\) embeds
in a product of coefficient integer rings. It is torsion-free by its
action on a lattice, and the full characteristic-zero action here
diagonalises. At \(s=r,\ell\), DDT 3.1(e) gives the upper triangular
characters \(\nu_s\chi_{\rm cyc},\nu_s\) with \(\nu_s\) unramified
and \(\nu_s(\mathrm{Frob}_s)=a_s\). Comparing determinants gives
\(a_s^2=1\), hence \(U_s^2=1\) integrally.

Here are details of descent to the ring of traces, to avoid assuming
a representation over a possibly nonnormal order. Put
\(A=\mathbb Z_2[T_p:p\nmid2N]\subset H\). This is finite, closed and
local with residue \(\mathbb F_2\) since \(H\) is
integral over \(A\) and local. In each coefficient field choose a
stable lattice with residual matrices \(\bar\rho\) in the same basis over their respective residue fields.
A finite coefficient extension is harmless. For the tuple of representations
\(R\), all traces belong to \(A\) by Chebotarev. Choose four group elements
whose residual matrices form a basis, for example the identity, the two
elementary transvections and their product. The trace pairing on matrices
is perfect, so their Gram matrix is invertible over \(A\). Taking traces
against these four matrices expresses every \(R(g)\) uniquely in their
\(A\)-span, by checking in each coefficient field. This span is therefore
an algebra free of rank four reducing to \(M_2(\mathbb F_2)\).

Lift the first diagonal matrix unit to an idempotent \(e\) by Hensel
lifting in the commutative subalgebra generated by a lift. The left
ideal generated by \(e\) is a direct summand of rank two. Left action
on it gives an isomorphism with its endomorphism ring by reduction
and Nakayama. Over each coefficient field this is the usual column
representation. Thus we have \(\rho\) over \(A\) with the required traces,
determinant and specialisations. At either level prime the tame
inertia generator has trace 2 and nontrivial residual image. For
\(n=\rho(\tau)-1\), \(n^2=0\) and some entry is a unit. The basis
\(nw,w\) of the unipotent inertia lemma gives free rank-one
coinvariants and a Frobenius scalar in \(A\). In every specialisation
this scalar is \(a_s\), so \(U_s\in A\). Consequently \(H=A[T_2]\).

**Flatness for the cotangent calculation.** By the construction in
DDT (3.1.1), each rational representation just used occurs in the
rational Tate module of a quotient of \(J_1(N)\), allowing finite
direct sums for extension of coefficients. The rational module of
\(A^2\) embeds in their direct sum by the coefficient projections.
It is thus a subquotient of a finite sum of \(V_2J_1(N)\). Good reduction
of \(J_1(N)\) follows from the smooth proper model above.

For clarity, let \(V'\) be the subspace of that sum surjecting
onto this rational module and \(L_0\) the ambient Tate lattice. The
image of \(V'\cap L_0\) is a stable full lattice \(L\). For any
finite quotient \(A^2/L'\) in the cotangent argument, choose \(m\)
with \(2^m L\subset L'\subset A^2\subset2^{-m}L\). Then \(A^2/L'\)
is a subquotient of \(L/2^{2m}L\), itself a quotient of a submodule
of \(L_0/2^{2m}L_0\) by saturation. This last module comes from
finite flat torsion over \(\mathbb Z_2\). This proves exactly the
lattice assertion needed there without an integral splitting.

We justify both inputs of the flat modules lemma. The schematic
closure of a generic subgroup is finite flat since its coordinate
ring is a finite torsion-free quotient obtained by contraction.
Flatness of products extends the group laws. For the quotient apply
[Stacks, Tag 07S7](https://stacks.math.columbia.edu/tag/07S7) to the
free translation action on an affine scheme. The resulting torsor is
finite faithfully flat. Its base is flat over the DVR by descent and
finite since it is of finite type, universally closed with finite
fibres and separated (the equivalence relation is closed, checked
after the torsor cover). For a model of order two the generic group
is split. The coordinate order in \(\mathbb Z_2^2\) is generated by
\(1\) and \(v=(0,2^i)\) for some \(i\ge0\), by the two evaluations.
The coproduct of \(v\) is
\(v\otimes1+1\otimes v-2^{1-i}v\otimes v\). Thus \(i=0,1\),
giving the constant group and \(\mu_2\). In the last case of the
lemma's proof, with subgroup constant and quotient \(\mu_2\), the
identity component over the henselian base has rank two. Indeed the
special fibre over \(\mu_2\) is an étale double cover split over its
unique reduced point. The component maps isomorphically to \(\mu_2\)
by reduction and Nakayama. This also proves the splitting used there.

We can now apply the proof of the cotangent bound and its residue-symbol
corollary with \(A\) in place of \(T'\) and \(T''\) its image in
\(\mathbb T\). Only the subquotient argument above is needed in place
of (c). For (d) at 2 use [Calegari and Specter, Lemma 2.6 and Fact 2.7(2)](https://arxiv.org/pdf/1906.10473#page=5)
on the ordinary old stabilisation in [ordinary descent](#ordinary-descent-at-2).
Here the weight is 2, the tame character is trivial and the root lifting
1 is a unit. DDT 3.1(f) requires an odd coefficient prime and cannot be
used at 2.

There is also a direct check of this local input. Take the ordinary
maximal ideal on \(\Gamma_1(N)\) specified by \(F\). By
[Wiese, Situation 1.1(II) and Theorem 2.1(a)](https://arxiv.org/pdf/math/0612318)
the corresponding 2-divisible group of \(J_1(N)\) has a Hecke-stable
multiplicative part with étale quotient. Pass to rational Tate modules
and project onto the two-dimensional \(f\)-quotient in (3.1.1). Inertia
acts cyclotomically on the multiplicative part and trivially on the
étale quotient. The image of the former has dimension
one, since the determinant is cyclotomic and its restriction to inertia
has infinite order. On the resulting unramified line quotient arithmetic
Frobenius acts by a unit \(\alpha_f\). On the étale Tate module one
can compute this action on the special fibre. The Eichler–Shimura
relation (DDT Theorem 1.29) there gives
\(a_2(f)=\alpha_f+2/\alpha_f\), since diamonds act trivially on this
quotient and Verschiebung times Frobenius is 2. This recovers exactly
the two characters used in ordinary descent. The ordered matrix product
descends by the injection of \(H\) before reduction, as proved there.
This supplies all six equations at 2.

**Effective diamonds and the lower bound.** Work now at \(\Gamma_1(N)\).
The diamond group in weight two is
\(\Delta=(\mathbb Z/N)^\times/\{\pm1\}=C\times C'\) with \(C\)
its 2-primary part. Since \(r\equiv3\bmod4\), the 2-part of the
\(r\)-factor has order two. Dividing by the diagonal sign leaves \(C\)
cyclic of order \(2^{v_2(\ell-1)}\). Its unique nontrivial quadratic
character is induced by \(\chi_\ell\).

This is the point at which the group matters in comparing with
[Kilford and Wiese, Proposition 2.4](https://arxiv.org/abs/math/0612317).
Summing over the unreduced unit group in weight two would give zero
modulo 2. Also [Wiese, Lemma 7.3 and Remark 7.5](https://arxiv.org/pdf/math/0511115)
discuss freeness with weight two treated separately. We give the
argument needed here on the effective cover.

The group \(C\) acts freely on \(X_1(N)\). At a noncuspidal geometric
point fixed by a nontrivial subgroup we could take a stabilising
involution. For a representative \(d\) it gives an automorphism
\(\alpha\) of the elliptic curve with \(\alpha(P)=dP\) on the marked
point of order \(N\). Then \(d^2=\pm1\bmod N\), with the minus sign
impossible modulo \(r\). Thus \(\alpha^2=1\) by the fine moduli
property, so \(\alpha=\pm1\) since the endomorphism ring has no zero
divisors. This contradicts the choice of involution. At cusps in
characteristic zero a stabiliser in \(\Gamma_0(N)\) has, up to sign,
trace 2 and lower right entry \(d\) satisfying \((d-1)^2=0\bmod N\).
Squarefreeness gives \(d=1\bmod N\). There can be no isolated new
fixed points on the special fibre. A fixed locus on the smooth
relative curve is cut out locally by one equation, pulled back from
the diagonal. A nonempty vertical locus would contain the entire
irreducible special fibre by the principal ideal theorem.

Over \(E\) the quotient by \(C\) is therefore an étale torsor by
[Tag 07S7](https://stacks.math.columbia.edu/tag/07S7) applied to a
projective curve and a constant group. Write \(Z\) for the quotient
and \(B\) for its reduced cusp divisor. Let \(L\) be the space of
differentials on the upper curve with at most simple poles at the
cusps. Étale descent gives \(L^C=H^0(Z,\Omega^1(B))\). By
Riemann–Roch and the étale degree formula,
\[
 \dim L=|C|(g(Z)-1+\deg B)=|C|\dim L^C .
\]
The cusp divisor is nonempty. For a generator \(c\) of \(C\) each
Jordan block of \(c-1\) has size at most \(|C|\) and contributes one
invariant. Thus \(L\) is free over \(E[C]\).

We need the same conclusion for cusp forms at our maximal ideal.
Choose a prime \(p\equiv1\bmod N\) with Frobenius of order three in
the normal closure. This is possible by Chebotarev since the intersection
with the cyclotomic field is at most the quadratic subfield. Then
\(T_p\) has residue 1 at our ideal. On the quotient by cusp forms
it acts by \(p+1\). To see this in characteristic zero, use the
\(p+1\) pullbacks of DDT §1.3, taking the upper right entries of
the triangular representatives divisible by \(N\) (use translations).
All representatives are then identity modulo \(N\). At a cusp given
by a primitive column, the image column has content \(a=p\) for one
representative and \(a=1\) for the other \(p\), by their distinct
kernels modulo \(p\). Dividing by \(a\) gives the same cusp, since
the primitive columns agree modulo \(N\) and can be completed to
congruent unimodular matrices. In cusp coordinates the upper
triangular change has diagonal \(a,p/a\). Thus the residue is
multiplied in total by \(p+p(1/p)=p+1\). The sum preserves integral
expansions by the Fourier formula. Cusp differentials form a saturated
sublattice by residues, so the scalar assertion reduces modulo 2.
Consequently the generalised 1-space of \(T_p\) on \(L\) lies in the
cusp space and is a direct summand over \(E[C]\). Localising that
space at the full maximal ideal takes a further direct summand, free
since \(E[C]\) is local.

Write \(R\) for the corresponding full mod 2 Hecke factor upstairs
over \(E\). Coefficient duality makes \(R\) free over \(E[C]\) too.
Indeed the pairing \((T,f)\mapsto a_1(Tf)\) is perfect in characteristic
zero since the \(T_n\) detect every coefficient and commute. The full
dual integral lattice corresponds exactly to integral expansions.
Indeed the \(T_n\) test integrality of all coefficients in one
direction. In the other direction an integral expansion gives a
regular integral differential as shown above. Every diamond preserves
this lattice by its action on the moduli scheme. Hence so do all the
prime operators by the Fourier formulas of DDT §1.3, including the
operators at 2 and the level primes. This proves perfectness after
reduction as well.
Dualising a free regular module preserves freeness.

On our summand \(C'\) acts trivially by odd-order averaging. The
invariants of the reduced cusp space here are precisely the reduction
of the trivial-character cusp space at the corresponding ideal.
Indeed invariants of a free \(E[C]\)-module are the image of
\(\sum_{a\in C} a\). Lift a preimage to the integral cusp lattice,
average over \(C'\), and apply this same sum to obtain an invariant
integral lift. Conversely trivial-character forms upstairs are exactly
the forms of \(\Gamma_0(N)\) by their transformation law, with the
same expansion lattice. This argument commutes with localisation
since all operators commute and the full system specifies the ideal.
Duality now gives
\[
 R/(c-1)R=\mathbb T\otimes E,\qquad
 R/(c-1)R\xrightarrow[\ \sim\ ]{\ \sum_{a\in C}a\ }R^C .
\]
Since \(c-1\) belongs to the maximal ideal, taking socles shows that
the two Hecke factors have equal type.

Apply [Wiese, Situation 1.1(II), Corollaries 4.2 and 4.4](https://arxiv.org/pdf/math/0612318)
upstairs at \(p=2\), odd \(N\), weight two and the ordinary absolutely
irreducible system above. The representation is unramified at 2,
the reduced theta eigenform supplies the required Katz weight-one
form, and Frobenius at 2 is scalar. Thus its multiplicity \(M\) on
\(J_1(N)\) is greater than one and
\[
          \dim_{\mathbb F_2}\operatorname{soc}\mathbb T
             =\dim_E\operatorname{soc} R=2M-1\ge3.
\]
We have proved the character transfer directly. The fixed-character
defect formula of Kilford and Wiese is consistent with this argument.

**The derivation from adjoints.** Put \(\delta=c-1\) in \(R\). Since
\(R/\delta R\) is generated by the \(T_p\) for \(p\nmid N\), including 2,
the \(E[C]\)-algebra they generate in \(R\) is all of \(R\) by
Nakayama. Here we used the bad-operator descent in \(H\).
The Petersson adjoint preserves the algebra generated by these good
operators and diamonds, sending
\[
 T_p\longmapsto\langle p\rangle^{-1}T_p,\qquad
 \langle d\rangle\longmapsto\langle d\rangle^{-1}
\]
by DDT Proposition 1.19. These substitutions give an integral ring
involution on that algebra before localisation. Indeed they preserve
every integer relation by adjunction and commutativity, and then
extend linearly to \(\mathcal O\). The good-operator and diamond
system at hand is fixed modulo the maximal ideal.

We spell out why this involution descends to \(R\). Localise the
integral good-operator algebra at this residual system. Its full
integral Hecke algebra above it has only one residual maximal ideal.
In fact all residual diamonds are 1, so at any such ideal reduction
kills \(c-1\) and is trivial on \(C'\). The preceding freeness and
norm proof applies to the whole generalised 1-space at the auxiliary
prime and then to any of these summands. Hence each system comes from
trivial character. There it is unique by newness and \(U_s^2=1\)
at both level primes. Therefore the local good-operator algebra maps
injectively to the single integral full factor (take the same direct
summand of the original inclusion). It surjects modulo 2 by the
generation just proved, hence integrally by Nakayama. This justifies
reduction of the involution \(\iota\) on the full factor.

Now \(\iota\) is the identity modulo \(\delta\), with
\(\iota(\delta)=\delta\bmod \delta^2\). Multiplication by \(\delta\) identifies
\(R/\delta R\) with \(\delta R/\delta^2R\) by freeness over \(E[C]\) and \(|C|\ge2\).
Consequently
\[
       \partial(\bar y)=(\iota(y)-y)/\delta \pmod \delta
\]
is well-defined and is a derivation by the product rule. On good
\(T_p\) it is \(T_p\) if \(\chi_\ell(p)=-1\), and zero otherwise,
by the unique quadratic character of \(C\). In particular it descends
to \(\mathbb F_2\) by the good generators.

We only need \(\partial(U_r-1)\) to be a unit. Reduce \(\partial\)
modulo the maximal ideal and restrict to the cotangent space of
\(T''\). On \(T_p-a_p\) for \(p\nmid2N\) this functional equals
\([\ell,p]\). For degree three, by quadratic reciprocity since \(\ell\equiv1\bmod4\),
the symbol of the rational unit
\(\ell\) is the Legendre bit and \(a_p=1\). For degree two a rational
unit is a square in the residue field and \(a_p=0\). For complete
splitting both sides vanish. These good classes span. More explicitly,
evaluation on \(\ell\) in the formal row space agrees with the functional
on every good row, and those rows span that formal space. To see the
latter, a square class annihilated by all good rows gives by Shapiro
the trace-zero first variation at every good Frobenius, hence everywhere
by continuity and Chebotarev. Such a lift is conjugate to the constant
one. Indeed the four residual basis matrices used above lift to a
basis over the dual numbers with unchanged trace Gram matrix and
unchanged traces of all triple products. Thus multiplication constants
are unchanged and all group matrices correspond under a matrix algebra
automorphism. It is inner by choosing bases for the images of the two
diagonal units matched by the off-diagonal units. The cotangent proof
identifies this kernel with \(\langle D\rangle\). Therefore the value
on \(U_r-1\) is \([\ell,r]=1\) by the assumed nonsquare at \(r\).
This replaces the appeal to the even-character grading theorem and
uses neither (g) nor (h).

**The upper bound in formal coordinates.** The group \(X\) of the cotangent
corollary has basis \((-1,\eta,r,\ell)\) by the odd class number and the
two independent valuation parities at the unramified level primes.
The discriminant has vector \((1,0,1,1)\). Work first with formal rows
in \(Y=(X/\langle D\rangle)^*\). Dualising the injection of the corollary
maps \(Y\) onto the cotangent space of \(T''\). Its image in the full
cotangent space together with \(t=T_2-1\) spans, since
\(\mathbb T=T''[T_2]\). These maps may a priori lose directions.

Take \(u\) to be the row of \(U_r-1\) and put
\[
 h=(1,0,1,0),\qquad b=(0,1,0,0),\qquad
 z=(0,0,\kappa,\kappa),\qquad x=t+z ,
\]
where \(\kappa=0,1\) for \((r,\ell)\equiv(7,1),(3,5)\bmod8\)
respectively. The last entry of \(u\) is 1 by the symbol at the ramified
prime over \(r\), so \(u,h,b\) form a basis of \(Y\). The unit values
are \(5,3,1\) in some order, since their product is \(-1\bmod8\).
In this order \(\varepsilon=(h,h+b,h)\), \(\gamma=(z+b,z+b,z)\).
The two first-order matrices of [ordinary descent](#ordinary-descent-at-2) are
\[
 A_1=\begin{pmatrix}h&0\\ b&h\end{pmatrix},\qquad
 C_1=\begin{pmatrix}z&b\\ b&z\end{pmatrix}.
\]
The two determinant equations give \(h^2,x^2+b^2\). The entries of
\(A_1(C_1+tI)\) give \(hx,hb,bx,hx+b^2\). Their span is the entire
degree-two part of \((x,b,h)^2\). Add \(u^2\) by the level involution.
The other level square is redundant since its row lies in \(Y\).

Every cubic is divisible by one of these seven monomial relations.
Thus \(\mathfrak m^3/\mathfrak m^4=0\) and nilpotence gives \(\mathfrak m^3=0\).
The equations now hold exactly for any lifts. Take \(u=U_r-1\) and
choose lifts of \(x,b,h\). They give a surjection \(P\to\mathbb T\).

**Why no relations are missing.** We proved that \(\partial u\) is a unit.
If \(uy=0\), then \((\partial u)y=u\partial y\), so \(y\in u\mathbb T\).
The reverse inclusion follows from \(u^2=0\). Thus multiplication by \(u\) identifies
\(Q=\mathbb T/u\mathbb T\) with \(u\mathbb T\) as modules. In particular
\[
 \dim\mathbb T=2\dim Q,\qquad
 \operatorname{soc}\mathbb T=u\,\operatorname{soc} Q
\]
where the second expression means multiplication of any lifts. Indeed
every socle element is killed by \(u\). The radical of \(Q\) has square
zero and dimension \(j\le3\). Its socle has dimension \(j\) for \(j>0\)
and 1 for \(j=0\). The lower bound forces \(j=3\), so the surjection is
an isomorphism and \(M=2\). This also proves the first-order identification.
For comparison, \(P/(ux)\) still has four generators and socle basis
\(x,ub,uh\). The derivation excludes precisely this kind of loss.

**Slices.** Write \(W=\langle x,b,h\rangle\). A nonzero functional \(\mu\)
on \(uW\) induces on \(\langle u\rangle\oplus W\) a matrix with zero
diagonal blocks and off-diagonal row \(w\mapsto\mu(uw)\) and its transpose.
Its rank is 2 over every extension. The unit and one vector in \(uW\)
contribute two more ranks to the full slice. This gives \(7\cdot32=224\)
slices of rank 4. When \(\mu=0\) the 30 functionals nonzero on the
cotangent space give rank 2, and the remaining two give ranks 0 and 1.
The deficit from the type bound \(8+1-3=6\) is 2. ∎

**Scope of the proof.** For these fields the argument supplies the
representation, flatness, ordinary and bad-prime inputs of the earlier
conditional propositions. The free diamond action and the adjoint
calculation replace the separate even-character theorem. The proof
uses the cited theorems with their stated hypotheses and requires no
extra conjecture or computed Hecke dimension. It does not settle the
general cotangent or twist questions. This source audit is internal.

#### Blind comparison at 6167

The [prediction](hecke-slice-profiles/data/pilot/prediction_6167.json)
was committed as `03aa32d129b2c340ce43cce57f1c84567041753a` before
opening modular symbols for this level. The choice was made from field
data outside the earlier composite tables. The proof of completeness
above was developed separately from the frozen numerical prediction.

For \(N=7\cdot881\) the polynomial is \(X^3-X^2-14X-32\).
The field has discriminant \(-6167\), class number one and unit
\(-2490445X^2+6683763X+29553045\) with the required residues.
Use the committed variables
\[
 t=T_2+1,\qquad a=T_3+1,\qquad b=T_5,\qquad c=T_{11}+1.
\]
The three odd rows are \(1101,0100,1110\) in the field basis.
Thus \(u=a,\ h=b+c,\ x=t\) in degree one, and \(U_{881}+1\)
has row \(a+b+c\). The algebra is determined by the following comparison.

| Quantity | Field prediction | Fresh modular symbols |
|---|---|---|
| Quadratic kernel basis | \(t^2,a^2,b^2,c^2,tb,tc,bc\) | same seven in these coordinates |
| Surviving basis | \(1,t,a,b,c,ta,ab,ac\) | rank 8, all 64 ordered products agree |
| Degree three | linear multiples span 20 of 20 | \(\mathfrak m^3=0\) |
| Dimension, Hilbert function, socle dimension | \(8,(1,4,3),3\) | \(8,(1,4,3),3\) |
| Seven nonzero quadratic slices | all rank 2 | all rank 2 |
| Counts at ranks 0 through 4 | \(1,1,30,0,224\) | \(1,1,30,0,224\) |
| Maximum rank, deficit | \(4,2\) | \(4,2\) |

The determinant vanishes identically by the three-dimensional square-zero
subspace. At 4481 and 11321 the same dimension, Hilbert function and socle
dimension allow nonzero determinants \(x^2z^2,y^4\) and maximum rank 6.
The deficit at 6167 equals the baseline for two primes. Predicting a
further loss inside a larger even part remains open.

The [checker](hecke-slice-profiles/replay/check_complete_6167.py) verifies
the frozen digest, certifies the cubic field and computes the local rows.
From `research/arithmetic/hecke-slice-profiles` with Python 3.12 and
PARI/GP 2.15.4 run

```sh
python3 replay/check_complete_6167.py --field-only
python3 replay/check_complete_6167.py
```

The second command also rebuilds the twelve prime operators through 37.
On the plus path lattice of dimension 590 the 1177 path evaluations
have full column rank modulo 2. The kernel of \((T_3+1)^{1024}\)
has dimension 8, and \(T_3\) acts by 4 on the three Eisenstein dimensions.
The [rank argument at 8759](#blind-full-reconstruction-at-8759) therefore
gives rank 8 for this cuspidal Hecke summand. The restricted operators
commute, have the field's residual tuple and generate a local image
of dimension 8. This proves faithfulness and identifies a single full
block without assuming a cyclic path module. All eleven shifted odd
operators through 37 match the first-order rows, including \(U_7\).
The prediction for the row at 881 enters the field calculation only.
The checker recomputes the kernel, products and slices on the image.
This is an internal check of one example. The family proof uses neither
this measurement nor a conjecture that the sampled levels are typical.
The written proof has not had independent review.

#### Remaining general questions

*What a proof of the two conjectures still needs.* For the conditions away
from 2, the proposition and the lemma show that the universal ring modulo 2 is
graded by the dual of the group of the \(\chi_d\), \(d\mid N\), with
\(\operatorname{tr}\rho(\mathrm{Frob}_p)\) in degree \(\chi\mapsto\chi(p)\)
and \(\nu_\ell\) in degree \(\chi_d\mapsto\chi_d(\ell)\) for \(d\) prime to
\(\ell\). The \(\chi_d\) are unramified at 2, a flat representation stays flat
under an unramified twist, and the unit root of Frobenius at 2, which is
\(T_2\) modulo 2, is multiplied by \(z^{c(\mathrm{Frob}_2)}\), the degree
observed for \(T_2\). So the conjecture on twist gradings would follow if the
kernel of the map from such a ring modulo 2 to the factor were homogeneous,
for instance if the map were an isomorphism, and the conjecture on the
embedding dimension asks that it be injective on cotangent spaces. Two things
were not done. The local problem at 2 was not set up: \(\bar\rho\) is trivial
on the decomposition group at 2, the unit root is not a function on the flat
deformation ring, and the factor is not Gorenstein. And no theorem that
identifies such a deformation ring with the Hecke algebra was found for
residue characteristic 2, image \(S_3\) and trivial restriction at 2. One
search was made; it pointed to work of Dickinson, of Allen and of Calegari and
Emerton on \(p=2\) and dihedral image, none of which was read. Nothing is
claimed about what is or is not known.

Three weaker statements would each give part of the conjectures without such
a theorem. Their standing:

- *Injectivity on cotangent spaces.* This is the conjecture on the embedding
  dimension. By the corollary it holds at every factor computed, with the
  cotangent space of \(T''\) dual to \(X/\langle D\rangle\). For \(D<0\) the
  proposition on the dihedral quotient proves the part of it that concerns the
  \(\omega(N)-1\) classes \(\ell^*\) and the generator \(T_2-1\). For the two-prime family above, the
  complete identification now follows from the field hypotheses. Open in
  general is the part that comes from \(\operatorname{Sel}_2(K_3)\): for each class \(x\) of
  \(\operatorname{Sel}_2(K_3)\), a system of eigenvalues of level \(N\) with
  values in \(\mathbb F_2[\epsilon]\) whose first-order part is given by the
  symbols \([x,p]\). A class \(x\) defines a quadratic extension of \(K_3\)
  and so, for \(x\) not rational, an extension of \(\mathbb Q\) whose group
  maps onto \(S_4\); whether forms of weight one with projective image
  \(S_4\) supply these systems, as the theta series do for the \(\ell^*\), was
  not examined.
- *The twist modulo 4.* On the Galois side the twist acts modulo 4 and not
  modulo 8, and conditions 4 and 5 of the proposition on the twist modulo 4
  say that the twists \(f\otimes\chi_d\) can be lowered to level \(N\) modulo
  4. For the even characters the next subsection proves the grading by
  another route: the twist is an automorphism of the algebra of the forms
  with character \(\chi_d\), which is the factor modulo 2. At 5447 and 8759 the proof uses
  a sharp dimension bound. No general proof for odd characters is given. In weight
  one the corresponding statement is genus theory.
- *Homogeneity of a kernel.* For a prime \(\ell\) of \(N\) the first
  proposition of the subsection on quadratic twists applies at level
  \(N\ell\): the algebra \(\mathbb T_\chi\) of the forms of level \(N\ell\)
  with the coefficients at the multiples of \(\ell\) removed is graded for
  \(\chi_\ell\). The algebra \(\mathbb T^{(\ell)}\) of level \(N\) is its
  quotient by the operators that vanish on the forms of level \(N\), and
  condition 1 says that this kernel is homogeneous modulo 2. On the forms of
  level \(N\) inertia at \(\ell\) has trace 2, so the kernel contains the
  elements \(\operatorname{tr}\rho(g)-2\) for \(g\) in inertia at \(\ell\),
  which are homogeneous modulo 2 by the lemma on unipotent inertia. The
  conjecture for \(\chi_\ell\) would follow if, at the factor, these elements
  and 2 generated the kernel: a statement about forms of level \(N\ell\)
  modulo 2 that are killed by the traces of inertia. It was not tested. The
  smallest case is level \(5275=5^2\cdot211\) for \(N=1055\), with about 530
  cusp forms, and the scripts in this repository handle squarefree levels
  only.

Since the units of odd degree make the factor a torsor under
\(\mu_2^{\,r}\) over \(A_0\), the even part should be read as the ring of the
representation up to the quadratic twists of conductor dividing \(N\). This
reading was not made precise.

### Even characters: the grading through forms with a character

For a divisor \(d>1\) of \(N\) with \(d\equiv1\bmod4\) the character
\(\chi_d\) is even, so there are cusp forms of weight 2, level \(N\) and
character \(\chi_d\). Two things hold for them. They are congruent modulo 2 to
the forms without character, as spaces of \(q\)-expansions and not only form
by form. And the twist by \(\chi_d\) maps them to themselves, because it turns
a character of conductor \(\ell\) at a prime \(\ell\mid d\) into an unramified
one and back. So the twist is an automorphism of a Hecke algebra whose
reduction modulo 2 is the factor. This proves the conjecture on twist
gradings for these \(d\), under a condition on elliptic points, from standard
facts that are quoted and were not compared with their sources.

Notation. Let \(\Gamma_\chi\subset\Gamma_0(N)\) be the kernel of \(\chi_d\)
applied to the lower right entry, \(\Delta=\Gamma_0(N)/\Gamma_\chi=\{1,\delta\}\),
and \(X\), \(Y\) the modular curves of \(\Gamma_0(N)\) and \(\Gamma_\chi\). Let
\(S(1)\) and \(S(\chi_d)\) be the \(\mathbb Z_2\)-modules of cusp forms of
weight 2 and level \(N\), with trivial character and with character
\(\chi_d\), whose \(q\)-expansions at \(\infty\) have coefficients in
\(\mathbb Z_2\), and \(\mathbb T(1)\), \(\mathbb T(\chi_d)\) the rings
generated over \(\mathbb Z_2\) by all \(T_n\) on them, with \(T_\ell=U_\ell\)
for \(\ell\mid N\). Let \(\mathcal H\) be the polynomial ring over
\(\mathbb Z_2\) in symbols \(t_n\), \(n\ge1\), acting through the \(T_n\), and
\(\mathcal H^{(d)}\) the subring of the \(t_n\) with \((n,d)=1\). For a module
over \(\mathcal H^{(d)}\) that is finitely generated over \(\mathbb Z_2\), or
killed by 2 and finite, its *part at \(\bar\rho\)* is the largest direct
summand on which \(t_n-c_n\) is topologically nilpotent for all \(n\) prime to
\(d\), where \(c_n\in\mathbb F_2\) is the image of \(T_n\) in the residue
field of the factor \(\mathbb T\).

**Theorem (Twist gradings for even characters).**
Let \((N,K_3)\) be as in this section and \(d>1\) a divisor of \(N\) with
\(d\equiv1\bmod4\). Suppose that \(N\) has a prime divisor
\(\equiv3\bmod4\), or that \(d\equiv1\bmod8\). Assume the facts (a) and (b) of
the proposition on the upper bound and the facts (g) and (h) below. Then:

1. The parts at \(\bar\rho\) of \(S(1)/2S(1)\) and of
   \(S(\chi_d)/2S(\chi_d)\) are the same subspace of \(\mathbb F_2[[q]]\),
   and every \(T_n\) acts on it by the same formula for both. So the part at
   \(\bar\rho\) of \(\mathbb T(\chi_d)\), reduced modulo 2, is the factor
   \(\mathbb T\), with \(T_n\) corresponding to \(T_n\) for every \(n\).
2. The part at \(\bar\rho\) of \(\mathbb T(\chi_d)\) is generated by the
   \(T_n\) with \((n,d)=1\) and has a ring automorphism \(\theta\) with
   \(\theta(T_n)=\chi_d(n)T_n\) for these \(n\).
3. \(D_d=(\theta-1)/2\) modulo 2 is a derivation of \(\mathbb T\) with
   \(D_d(T_n)=T_n\) if \(\chi_d(n)=-1\) and \(D_d(T_n)=0\) if
   \(\chi_d(n)=1\), for every \(n\) prime to \(d\), in particular for
   \(T_2\) and for \(U_\ell\) with \(\ell\mid N/d\). It satisfies
   \(D_d^2=D_d\), and \(D_d+D_{d'}=D_{dd'/(d,d')^2}\) for two such \(d\).
   So the conjecture on twist gradings holds for these \(d\).

The facts, standard and quoted from memory:

- (g) \(X\) has a smooth proper model over \(\mathbb Z_2\) with geometrically
  connected fibres (Igusa; Deligne and Rapoport). The normalisation \(Y\) of
  this model in the function field of the curve of \(\Gamma_\chi\) is étale
  over it at the generic point of the special fibre, because away from the
  points with extra automorphisms the structure of level \(\Gamma_\chi\) is
  étale over that of level \(\Gamma_0(N)\). One of the two cusps of \(Y\)
  above \(\infty\) is a section over \(\mathbb Z_2\) with parameter \(q\), and
  a differential on \(Y_{\mathbb Q_2}\) with at most simple poles at the cusps
  extends to \(Y\) exactly when its expansion in \(q\) has coefficients in
  \(\mathbb Z_2\) (Katz, the \(q\)-expansion principle); these differentials
  are the \(f\,dq/q\) for the modular forms \(f\) of weight 2 on
  \(\Gamma_\chi\).
- (h) \(S(\chi_d)\otimes\overline{\mathbb Q}_2\) is spanned by the forms
  \(g(ez)\) for the newforms \(g\) of character \(\chi_d\) and level \(M\)
  with \(d\mid M\mid N\) and the \(e\mid N/M\) (Atkin, Lehner, Li). For such
  \(g\) the series \(\sum_{(n,d)=1}\chi_d(n)a_n(g)q^n\) is, in its
  coefficients prime to \(d\), a newform \(g'\) of the same level and
  character (Atkin and Li, twists by the part of the character at a prime
  that divides the level once).

*Proof.* The cover \(Y\to X\) is étale. Over \(\mathbb Q\) it can ramify only
at cusps and elliptic points. A unipotent element of \(\Gamma_0(N)\) has
diagonal entries \(a\) with \((a-1)^2\equiv0\) and so \(a\equiv1\bmod N\),
since \(N\) is squarefree; it lies in \(\Gamma_\chi\). An element of order 3
or 6 has trivial image in \(\Delta\). An element \(\gamma\) with
\(\gamma^2=-1\) has lower right entry \(a\) with \(a^2\equiv-1\bmod N\), which
exists only if all primes of \(N\) are \(\equiv1\bmod4\), and then
\(\chi_d(a)=\prod_{\ell\mid d}(-1)^{(\ell-1)/4}=\chi_d(2)\), which is 1 for
\(d\equiv1\bmod8\). So under the hypothesis the cover is unramified over
\(\mathbb Q\). By (g) it is étale at the generic point of the special fibre,
hence at all points of codimension 1 of the regular scheme \(X\), hence
everywhere, by purity of the branch locus for the normal scheme \(Y\). So
\(Y\) is smooth over \(\mathbb Z_2\), a torsor under \(\Delta\) over \(X\),
and its special fibre is connected and smooth, hence irreducible.

Let \(F=\Omega^1_{X/\mathbb Z_2}(\text{cusps})\) and \(\pi:Y\to X\). The module
\(M=H^0(Y,\pi^*F)=H^0(X,F\otimes\pi_*\mathcal O_Y)\) is free over
\(\mathbb Z_2[\Delta]\). Indeed \(\pi_*\mathcal O_Y\) is locally free of rank 1
over \(\mathcal O_X[\Delta]\), so a Čech complex computes
\(R\Gamma(X,F\otimes\pi_*\mathcal O_Y)\) by flat \(\mathbb Z_2[\Delta]\)-modules,
and its derived tensor product with \(\mathbb F_2\) over
\(\mathbb Z_2[\Delta]\) is \(R\Gamma\) of \(F\) on the special fibre of \(X\),
because the coinvariants of \(\pi_*\mathcal O_Y\) are \(\mathcal O_X\) by the
trace. \(F\) has degree larger than \(2g-2\) on the fibres, so both complexes
have cohomology in degree 0 only. Hence
\(\operatorname{Tor}_1^{\mathbb Z_2[\Delta]}(M,\mathbb F_2)=0\) and \(M\) is
free. By (g), \(M\) is the module of all modular forms of weight 2 on
\(\Gamma_\chi\) with \(q\)-expansion in \(\mathbb Z_2[[q]]\); it is stable
under the \(T_n\), by their formulas on \(q\)-expansions and because
\(\delta\) is an automorphism of \(Y\).

In a free \(\mathbb Z_2[\Delta]\)-module the eigenspaces of \(\delta\) are
\((1+\delta)M\) and \((1-\delta)M\), each is saturated, and both have the
image \((1+\delta)(M/2M)\) in \(M/2M\). These eigenspaces are the modules
\(M(1)\) and \(M(\chi_d)\) of all modular forms, cuspidal or not, with trivial
character and with character \(\chi_d\) and integral \(q\)-expansion. So
\(M(1)/2\) and \(M(\chi_d)/2\) are the same subspace of
\(M/2M\subset\mathbb F_2[[q]]\). On it \(\delta\) is the identity, so \(T_p\)
acts by \(a_n\mapsto a_{pn}+a_{n/p}\) for odd \(p\nmid N\), and \(T_2\) and
the \(U_\ell\) by \(a_n\mapsto a_{2n}\) and \(a_n\mapsto a_{\ell n}\); these
are the reductions of the formulas for both characters. The quotients
\(M(1)/S(1)\) and \(M(\chi_d)/S(\chi_d)\) have no torsion and are spanned
rationally by Eisenstein series, on which \(T_p\) has eigenvalues
\(\pm1\pm p\) for the odd \(p\nmid N\), all in the maximal ideal. Some
\(c_p\) is 1, for a prime whose Frobenius has order 3. So these quotients have
no part at \(\bar\rho\), and the parts at \(\bar\rho\) of \(S(1)/2\) and of
\(S(\chi_d)/2\) coincide. The pairing \((t,f)\mapsto a_1(tf)\) between
\(\mathbb T(\chi)\) and \(S(\chi)\) is perfect for both characters, because
\(S(\chi)\) consists of all forms with integral \(q\)-expansion. So
\(\mathbb T(\chi)/2\) acts faithfully on \(S(\chi)/2\) and is the algebra
generated by the \(T_n\) on that space, and the parts at \(\bar\rho\) of the
two algebras modulo 2 are equal. For the trivial character this part is
\(\mathbb T\): by (b) an eigenform whose eigenvalues prime to \(d\) reduce to
the \(c_n\) is a newform of level \(N\), with \(U_\ell=\pm1\) for
\(\ell\mid d\), so no other local factor of \(\mathbb T(1)/2\) lies in the
part at \(\bar\rho\). This is 1.

By the proposition on the upper bound every \(U_\ell\) lies in the image of
the algebra of the \(T_p\), \(p\nmid2N\), so \(\mathcal H^{(d)}\) maps onto
\(\mathbb T\). By 1 the image \(B\) of \(\mathcal H^{(d)}\) in the part
\(\mathbb T(\chi_d)_{\bar\rho}\) satisfies
\(B+2\,\mathbb T(\chi_d)_{\bar\rho}=\mathbb T(\chi_d)_{\bar\rho}\), so
\(B=\mathbb T(\chi_d)_{\bar\rho}\) by Nakayama's lemma. Since
\(T_mT_n=\sum_e e\chi_d(e)T_{mn/e^2}\), over the \(e\mid(m,n)\) prime to
\(N\), the ring \(B\) is spanned over \(\mathbb Z_2\) by the \(T_n\) with
\((n,d)=1\). With the pairing this gives: a form \(f\) in
\(S(\chi_d)_{\bar\rho}\otimes\mathbb Q_2\) is determined by its coefficients
\(a_n(f)\), \((n,d)=1\), and lies in \(S(\chi_d)_{\bar\rho}\) exactly when
they are in \(\mathbb Z_2\). Let \(\tau\) be the twist
\(\sum a_nq^n\mapsto\sum\chi_d(n)a_nq^n\) on series with coefficients at the
\(n\) prime to \(d\). It satisfies \(\tau T_n=\chi_d(n)T_n\tau\) for
\((n,d)=1\). By (h) it maps the space \(W\) of such series of the forms in
\(S(\chi_d)\otimes\overline{\mathbb Q}_2\) to itself: the series of \(g(ez)\)
goes to \(\chi_d(e)\) times that of \(g'(ez)\). The automorphism
\(t_n\mapsto\chi_d(n)t_n\) of \(\mathcal H^{(d)}\) is the identity modulo 2,
so \(\tau\) preserves the part of \(W\) at \(\bar\rho\), and it preserves
integrality. Hence there is an involution \(R\) of
\(S(\chi_d)_{\bar\rho}\) with \(RT_n=\chi_d(n)T_nR\), and
\(\theta(t)=RtR^{-1}\) is the automorphism of 2.

\(\theta\) is the identity modulo 2 on the generators \(T_n\), and
\(\theta(ab)-ab=(\theta(a)-a)\theta(b)+a(\theta(b)-b)\), so
\(\theta(t)-t\in2\,\mathbb T(\chi_d)_{\bar\rho}\) for all \(t\). The ring has
no torsion, so \(D=(\theta-1)/2\) is defined, \(D(2t)\in2\,\mathbb T(\chi_d)_{\bar\rho}\),
and \(D(ab)=D(a)b+aD(b)+2D(a)D(b)\). Modulo 2 it is a derivation of
\(\mathbb T\) with \(D(T_n)=-T_n\) or 0. In characteristic 2 the square of a
derivation is a derivation, and \(D_d^2-D_d\) and
\(D_d+D_{d'}-D_{dd'/(d,d')^2}\) vanish on the \(T_n\) with \(n\) prime to
\(dd'\), which generate \(\mathbb T\). ∎

The hypothesis on \(N\) and \(d\) is needed for the argument. If all primes
of \(N\) are \(\equiv1\bmod4\) and \(\chi_d(2)=-1\), the cover \(Y\to X\) is
ramified at the elliptic points of order 2, and the spaces differ already in
dimension.
[nebentypus_congruence.gp](hecke-slice-profiles/fingerprint/nebentypus_congruence.gp),
with PARI's `mfinit`, compared the characteristic polynomials of the \(T_p\),
\(p\le23\) prime to \(N\), on \(S_2(\Gamma_0(N))\) and on \(S_2(N,\chi_d)\)
modulo 2 at 24 pairs \((N,d)\) with \(N\le415\); the output is
[nebentypus_congruence.json](hecke-slice-profiles/data/nebentypus_congruence.json),
which the checker reads and does not recompute. This tests item 1 up to
semisimplification and at small levels only; no factor of this note is among
them. At the 16 pairs that satisfy
the hypothesis the dimensions differ by 1 and the polynomials differ by the
factor \(x-1-p\) of an Eisenstein series; at the 8 others, with \(N\) one of
65, 85, 145 and 221, the space with character is larger by 1. For these the
statement of the theorem is open. Carayol's lemma on changing the character
modulo \(p\) excludes for \(p=2\) only representations induced from
\(\mathbb Q(i)\), which \(\bar\rho\) is not, so the theorem may hold there
too; the lemma lifts eigenforms and does not by itself compare the algebras.

The theorem does not reach the odd characters, those of the \(d\) with
\(d^*<0\): there are no forms of weight 2 with an odd character. For them
the same argument would run in weight 3 or weight 1, where the forms modulo 2
are not the forms of weight 2; the proposition on the dihedral quotient is
the case of weight 1 and \(\chi_D\).

**Corollary (Negative discriminant and composite level).**
Let \(D<0\) and \(r=\omega(N)-1\ge1\), and assume the facts of the theorem.
Then \(\mathbb T\) is graded by the dual of the group \(G^+\) of the
\(\chi_d\) with \(d\mid N\), \(d\equiv1\bmod4\), which has order \(2^r\); it
is free of rank \(2^r\) over its part \(A_0^+\) of degree 0;
\(\dim\operatorname{soc}A_0^+=\dim\operatorname{soc}\mathbb T=t\); and every
slice of \(\mathbb T\) has rank at most \(n-2^r(t-1)\). So a factor of this
kind that is not Gorenstein does not attain its type bound: its deficit is at
least \((2^r-1)(t-1)\).

*Proof.* \(N\equiv7\bmod8\), so \(N\) has a prime \(\equiv3\bmod4\), and of
\(d\) and \(N/d\) exactly one is \(\equiv1\bmod4\). So the theorem applies to
the \(2^r-1\) divisors \(d>1\) in question, and their derivations commute and
give the grading by item 3 of the proposition on free extensions. The field
\(F\) generated by the \(\sqrt d\), \(d\in G^+\), is real of degree \(2^r\),
and it meets the Galois closure \(L\) of \(K_3\) in \(\mathbb Q\), because
the only quadratic subfield of \(L\) is \(\mathbb Q(\sqrt D)\) with \(D<0\).
By Chebotarev's theorem, for every element \(c\) of the dual of \(G^+\) there
is a prime \(p\nmid2N\) whose Frobenius has order 3 in
\(\operatorname{Gal}(L/\mathbb Q)\) and \(\chi_d(p)=c(d)\) for all \(d\). For
it \(T_p\) is a unit, homogeneous of degree \(c\). Item 2 of the proposition
on free extensions gives the rest. ∎

For \(D<0\) this turns the baseline deficit of the introduction into a
theorem, subject to the quoted facts: the part \((2^r-1)(t-1)\) of the
deficit needs no computation, and what remains is the deficit \(\delta_0\) of
\(A_0^+\). If the conjecture also holds for \(\chi_D\), then \(A_0^+\) is the
even part \(A_0\) of the earlier subsections, because the factor is free of
rank \(2^r\) over both; at the 18 recomputed levels with \(D<0\) this is so
for the named operators. For \(D>0\) the theorem gives the gradings for a
subgroup \(C\) of index 1 or 2 of the characters. It contains \(\chi_D\), for
which no unit has odd degree, so the degrees of the units span the dual of
\(C/\langle\chi_D\rangle\) only, and the factor is free of rank
\(|C|/2\) over the corresponding even part: the \(2^r\) of the conjecture
or half of it.

For \(D<0\) the [effective diamond argument](HECKE_GENUS_AND_SLICES.md#the-arithmetic-calculation)
now gives the grading at the good primes and proves the corollary's
conclusions on freeness, type and deficit without (g) or (h).

Neither the theorem nor the corollary was read by anyone outside this
project, the facts (g) and (h) were not compared with their sources, and no
search of the literature was made for this argument; nothing is claimed about
whether it is known.

### Levels outside the database

[fresh_level_predictions.json](hecke-slice-profiles/data/fresh_level_predictions.json)
holds predictions for levels 5095, 5497, 5543 and 7223. The file entered Git
in commit `6c794826e`; the timing of the runs is recorded in this note.
The predictions apply to the class-field list the
conjecture on the embedding dimension, socle dimension 3, the conjecture on
twist gradings, the relation of \(w\) to the class group in item 7, and one
more rule: a factor is deficient exactly when \(T_2\) or some \(U_\ell\) has
odd degree. The file also records the competing guess that every factor at a
composite level is deficient.

| Level | \(e\) predicted, found | Socle | \(w\) | Twist gradings | Deficient predicted | Found |
|---|---|---|---|---|---|---|
| 5095 = 5·1019 | 4, 4 | 3, 3 | 16, 16 | exist | yes | yes, deficit 2 |
| 5497 = 23·239 | 5, 5 | 3, 3 | no prediction, 6 | exist | yes | yes, deficit 2 |
| 5543 = 23·241 | 4, 4 | 3, 3 | 2, 2 | exist | yes | yes, deficit 2 |
| 7223 = 31·233 | 4, 4 | 3, 3 | 4, 4 | exist | no | yes, deficit 6 |

The embedding dimension, the socle, \(w\) and the gradings came out as
predicted at all four levels. So did the operators \(U_\ell\) of odd degree:
\(U_{23}\) at level 5497, and \(U_{23}\) and \(U_{241}\) at level 5543, where
\(U_\ell-1\) splits off a tensor factor \(\mathbb F_2[x]/(x^2)\).

The prediction that level 7223 is not deficient was wrong. The rule behind it
overlooked that the \(T_p\) with odd eigenvalue are units: \(T_3\) and
\(T_{11}\) have odd degree for \(\chi_{31}\) at level 7223. The competing guess
was right at this level, and the argument after the conjecture now derives it
from the conjecture at every composite level. The deficit at level 7223 is
larger than that argument gives, because there \(A_0\) is itself deficient.
This was not predicted by either rule.

Two things were seen at these levels that no rule anticipated: the socle of
\(T'\) at level 5497, and the deficit of \(A_0\) at level 7223.

A second file,
[even_part_predictions.json](hecke-slice-profiles/data/even_part_predictions.json),
was written after these outcomes and before any of its levels was computed.
It covers the 13 composite levels beyond 7223, up to 40000, at which \(T_2\)
and every \(U_\ell\) are expected to have even degree; they are listed in the
next subsection. Its main prediction is that the even part \(A_0\) is
deficient at each of them, so that the deficit of the factor is at least 4.
This is a guess from the one example 7223. The file says how each outcome is
to be read: \(\delta_0=0\) at one level refutes the rule; \(\delta_0>0\) at a
level with predicted \(e(A_0)=4\) supports it; and \(\delta_0>0\) at 13823,
24727 or 34559, where the predicted \(e(A_0)\) is 5, is weak support only,
because at prime level every factor seen with embedding dimension 5 is
deficient. The sharpest test of the smallest size is level
\(14351=113\cdot127\), with predicted \(e=4\) and \(w=16\). The SHA-256 of the
file begins `1d0f79fe`; the same bytes are in commit `10ded1fc3`, before
the two named blocks entered Git in `7e61d07c1`. The run logs record that
hash before computation. Runs at levels 13823 and 14351,
each with about 1200 cusp forms, were started at lowest priority on one
thread. The checker reports the outcome of every level of the file whose
block is present in [data/named](hecke-slice-profiles/data/named), and treats
a refuted prediction as a result and not as a failure.

*Outcome at level 13823.* The run finished after 3 hours 57 minutes. Every
prediction of the file for this level is confirmed, and none is refuted. The
factor has dimension 52, Hilbert function \((1,5,8,9,8,6,5,4,4,2)\), socle
dimension 3 and \(e=5\). The three twist gradings exist for the named
operators, and \(T_2\), \(U_{23}\) and \(U_{601}\) have even degree. The even
part \(A_0\) has dimension 26, Hilbert function \((1,5,7,3,2,2,2,2,2)\),
socle dimension 3 and \(e(A_0)=5\). Its largest slice rank is 22, against the
type bound 24, so \(\delta_0=2\); the bound 22 is certified by a subspace on
which all products vanish. The factor has largest slice rank 44 against the
type bound 50: deficit \(6=2+2\delta_0\). By the reading fixed in the file
this is weak support for the rule, because \(e(A_0)=5\): it is the second
composite level with a deficient even part, and it does not separate the rule
from the embedding dimension. Here \(\operatorname{Cl}(K_3)\) has order 2,
\(n-\dim T'=8\) and \(h_2=4\); the file made no prediction for
\(n-\dim T'\) at this level.

*Outcome at level 14351.* The run finished after 4 hours 11 minutes. Again
every prediction of the file is confirmed and none is refuted. The factor has
dimension 48, Hilbert function
\((1,4,5,5,5,3,2,2,2,2,2,2,2,2,2,2,2,1,1,1)\), socle dimension 3 and \(e=4\).
The three twist gradings exist for the named operators, and \(T_2\),
\(U_{113}\) and \(U_{127}\) have even degree. The even part \(A_0\) has
dimension 24, Hilbert function \((1,4,5,3,2,2,2,2,2,1)\), socle dimension 3
and \(e(A_0)=4\). Its largest slice rank is 20, against the type bound 22, so
\(\delta_0=2\), again certified by a subspace on which all products vanish.
The factor has largest slice rank 40 against the type bound 46: deficit 6.
Also \(n-\dim T'=16=h_2\), as predicted. This is the outcome the file reads as
support for the rule: the even part is deficient although its embedding
dimension is 4, so embedding dimension 5 is not what makes the even part
deficient at these levels. It is a third example and proves nothing.

*Residue symbols and dihedral quotient at 13823 and 14351.* Both tests of
the subsection on the embedding dimension were then run on these two blocks,
with the same scripts and the primes \(p\le37\). The generators of \(X\)
number \(\omega(N)+\dim\operatorname{Sel}_2(K_3)\), 5 and 4. The relations
among the rows of residue symbols are exactly the relations among the classes
of the \(T_p-a_p\) and \(U_\ell-1\) modulo the square of the maximal ideal,
in \(T'\) and in the block, the symbols have rank \(e-1\), and \(T_2-1\) is a
further generator. The primes \(p\le37\) that split completely in \(K_3\) are
19 at 13823 and 23, 31 at 14351, and for these \(T_p\) lies in the square of
the maximal ideal. For the dihedral quotient, \(T_p\mapsto t_p\),
\(U_\ell\mapsto t_\ell\), \(T_2\mapsto Y\) is a homomorphism from the block
onto an algebra of dimension \(2h_2\), 8 and 32, and \(T'\) maps onto an
algebra of dimension \(h_2\). So the items tested at the 21 levels also hold
at these two.

So the even part is deficient, with \(\delta_0=2\), at all three composite
levels computed at which \(T_2\) and the \(U_\ell\) have even degree, 7223,
13823 and 14351, and at none of the 16 where one of them has odd degree. The
first of the three suggested the rule and the other two were predicted. The
eleven other levels of the file were not computed.

### The deficit of the even part

For the recomputed factors the deficit is \((2^r-1)\cdot2+2^r\delta_0\), where
\(\delta_0\) is the deficit of \(A_0\). At a prime level \(A_0\) is the factor
itself. What remains is \(\delta_0\). It is nonzero for 9 of the 140 tables at
prime levels, at 15641, 18097, 21737, 25409, 32009, 35401, 36191, 37087 and
39023, and for one of the 17 composite levels computed first, 7223. Levels
13823 and 14351, computed afterwards as tests, are two more, both with
\(\delta_0=2\), and with \(e(A_0)=5\) and \(e(A_0)=4\); see the previous
subsection. What is known:

- All nine tables have \(e\ge4\), and \(e=5\) at 18097, 21737, 35401, 36191
  and 39023, where the second socle criterion gives a deficit. At level 7223
  the algebra \(A_0\) has dimension 12, Hilbert function \((1,4,5,2)\) and
  \(\dim\Sigma_2/\Sigma=5>4\), so the criterion applies there too. The
  database table at the prime level 32009 has the same Hilbert function, the
  same slice profile over \(\mathbb F_2\) and the same deficit. The two
  algebras are not isomorphic: their derivation spaces have dimensions 35 and
  38.
- Level 7223 is the only one of the 17 composite levels computed first at
  which \(T_2\) and all \(U_\ell\) have even degree. At a prime level \(T_2\)
  always has even degree. Levels 13823 and 14351 were chosen by this
  condition. Three examples, two of them predicted, do not make a rule. The
  condition is that
  \(\ell^*\equiv1\bmod8\) for every prime \(\ell\) of \(N\) and
  \(\chi_\ell(\ell')=1\) for all primes \(\ell\ne\ell'\) of \(N\). It holds
  at 14 of the 269 composite levels of the list beyond the database: 7223,
  13823, 14351, 19847, 21623, 21959, 24727, 26207, 26231, 26519, 26791, 32543,
  34207 and 34559. All have two prime factors and \(D<0\). There the condition
  says that 2 splits completely in \(\mathbb Q(\sqrt{\ell^*},\sqrt{\ell'^*})\)
  and that the class group of \(k\) has an element of order 4. The second
  part follows from the [Rédei calculation](HECKE_GENUS_AND_SLICES.md#the-arithmetic-calculation).
  The checker confirms it for the fields of the list with two primes
  and \(D<0\).
- A search with a fixed seed among the derivations of each of the 22 deficient
  database tables finds a grading \(A=A_0\oplus aA_0\), free of rank two over
  \(A_0\) with \(\dim\operatorname{soc}A_0=3\), at the 13 composite levels and
  at 25409 and 32009. At the other seven the search found none; this does not
  show that none exists. No such grading exists for a table that attains the
  type bound. If the conjecture holds at 25409 and 32009 with the generation
  hypothesis, the grading found there is not the twist grading, which has no
  unit of odd degree at a prime level. Its origin is not known; those levels
  were not recomputed with named operators.
- The classes of part 4 of the theorem on cubic fields single out 25409,
  32009 and 37087: \(K_3\) has an unramified quadratic extension in which the
  three primes above 2 split. The deficient table at 15641 has the same
  summary as 13 tables that attain the type bound. No composite level of the
  list has such a class, so this condition does not account for the deficit
  of \(A_0\) at level 7223.
- The idempotent \(E\) at level 37087 says that \(X\) is a sum of two ideals
  that contain \(C\) and annihilate each other. Whether this splitting comes
  from the quadratic extension just described, and what the field with four
  elements at level 36191 and the hyperbolic module at level 39023 mean, was
  not determined. It needs the factors at those levels with named operators.

*The value \(\delta_0=2\) and the operators \(U_\ell\).* The deficit of the
even part is 2 at all three composite levels where it is nonzero. A deficit
is certified by a subspace \(I\) on which all products vanish: every slice
rank is at most \(2(\dim A_0-\dim I)\). For \(t=3\) the type bound allows
\(\dim I=\dim A_0/2+1\), and \(\delta_0=2\) means that some \(I\) has
dimension \(\dim A_0/2+2\). The following was computed on the stored blocks
to see whether the named operators, the residue symbols or the dihedral
quotient produce such an \(I\). It was done after the three outcomes were
known and predicts nothing.

- Let \(u=U_\ell-1\). At all 19 blocks at composite levels and for every
  prime \(\ell\) of the level, \(u^2=0\) and the annihilator of \(u\) is the
  ideal \((u)\), of dimension \(n/2\). That \(u^2=0\) is expected: the factor
  is new at \(\ell\), where \(U_\ell^2=1\). The second statement says that
  the block is free over \(\mathbb F_2[u]/(u^2)\).
- A first explanation fails. If \(A_0=C[u]/(u^2)\) for a subalgebra \(C\)
  with socle of dimension \(t\) inside \(\mathfrak m_C\), then
  \(\operatorname{soc}C\oplus u\,\mathfrak m_C\) is an ideal on which all
  products vanish, of dimension \(\dim A_0/2+t-1\), and the deficit of
  \(A_0\) is at least \(t-1=2\). Such a \(C\) gives the derivation \(d/du\),
  which sends \(u\) to 1. At 7223, 13823 and 14351 no derivation of the
  block or of \(A_0\) sends \(U_\ell-1\) to 1, for either prime. So neither
  algebra has this form.
- The ideal \(I_\ell=\mathfrak m^2\cap\operatorname{Ann}(\mathfrak m u)\) of
  \(A_0\), for the prime \(\ell\) with \(U_\ell-1\in A_0\), has all products
  zero and dimension \(\dim A_0/2+2\) at 13823 and 14351: dimensions 15 of 26
  and 14 of 24. There it certifies the largest slice ranks 22 and 20, so the
  two units lost in the even part are accounted for by an ideal defined from
  \(U_\ell\) alone. At 7223 it has dimension 7 of 12, one too few, and
  certifies nothing; there the algebra has \(\mathfrak m^4=0\) and ideals such
  as \(\operatorname{Ann}(\mathfrak m^2)\) have the required dimension 8. At
  the composite levels where the even part attains its type bound,
  \(I_\ell\) either has a nonzero product or is no larger than the type
  bound allows, as it must.
- In the whole block the same ideal, for either prime, has all products zero
  and gives the largest slice rank at 10 of the 19 composite levels: 1055,
  1727, 2631, 2991, 3095, 3431, 3639, 4031, 5095 and 5497, all with deficit
  2. At these it is an explicit certificate for the deficit that the twist
  gradings explain. It does not reach the largest slice rank at the other
  nine, which include 7223, 13823 and 14351.
- The dihedral quotient does not give a certificate. Its kernel \(K\) has
  dimension \(n-2h_2\): 16, 44 and 16 at the three levels. \(K\) has nonzero
  products, and \(K\cap\operatorname{Ann}(K)\), on which all products vanish,
  has dimension 8, 10 and 8, against the 16, 30 and 28 needed in the block.
  The residue symbols describe \(\mathfrak m/\mathfrak m^2\) only and enter
  the ideal above through \(\mathfrak m^2\).
- A search among ideals built from \(\mathfrak m\), \((U_\ell-1)\),
  \((T_2-1)\), \(K\) and the ideal generated by the odd part for \(\chi_D\),
  by sums, intersections, products and annihilators, found one expression
  with the required dimension and all products zero at all three levels. It
  fails at 7223 for the even part of the other character of conductor
  dividing \(N\) and different from \(\chi_D\), which also has deficit 2. It
  is taken to be an accident of the search and is not recorded. The search
  was a scratch computation and is not part of the checker.

*Level 7223 and the second socle.* The ideal \(I_\ell\) is the kernel of
\(x\mapsto ux\) modulo the socle on \(\mathfrak m^2\): to annihilate
\(\mathfrak mu\) is to have \(ux\) killed by \(\mathfrak m\). At 7223 the
even part has three subspaces of dimension 8 with all products zero. All are
ideals, and exactly one contains \(I_\ell\). It is \(I_\ell+\mathbb F_2g\)
for one further element \(g\), with these properties: \(g\) is a generator,
that is \(g\notin\mathfrak m^2+I_\ell\); \(g^2=0\); \(g\mathfrak m\) lies in
the socle, so \(g\) is in the second socle \(\Sigma_2\) and kills
\(\mathfrak m^2\); and \(ug\) is a nonzero element of the socle. So the
shortfall at 7223 is one generator, and it comes from the second socle. This
suggested the ideal \(I_\ell+\Sigma_2\). At a level with two primes there are
two even parts, one for each character of prime conductor, and the
comparison was made on both. The checker confirms the following.

- Of the 36 even parts at the 18 composite levels with two primes, six are
  deficient: both at each of 7223, 13823 and 14351, each with deficit 2.
- In each of these six, and for every prime \(\ell\) with \(U_\ell-1\) in it,
  \(I_\ell+\Sigma_2\) has all products zero and the dimension
  \(\dim A_0/2+2\) that gives the largest slice rank. At 13823 and 14351 it
  equals \(I_\ell\), because \(\Sigma_2\subset I_\ell\) there; at 7223 it is
  larger by the element \(g\). At 14351 with the character \(-127\) both
  \(U_{113}-1\) and \(U_{127}-1\) lie in the even part and both give such an
  ideal.
- In the 30 even parts that attain the type bound, \(I_\ell+\Sigma_2\) has a
  nonzero product, with one exception, 5497, where it has all products zero
  and gives exactly the type bound.
- \(\dim\Sigma_2/\Sigma>e\) holds in exactly the six deficient even parts:
  \(\dim\Sigma_2/\Sigma\) is 5, 7 and 5 against \(e=4,5,4\). So the second
  socle criterion, a proved proposition, gives a deficit at all three levels:
  at least 1, 2 and 1. In the six, squaring is zero on \(\Sigma_2\).

So one ideal, \(I_\ell+\Sigma_2\), certifies the value \(\delta_0=2\) in all
six deficient even parts, and it is defined from \(U_\ell\) and the algebra
alone. It was found after the outcomes were known, from 7223, and tested only
on the tables from which it was read off, so it is a description and not yet
a prediction. As a prediction for a level not yet computed it would read: if
\(T_2\) and the \(U_\ell\) have even degree, then
\(\dim\Sigma_2/\Sigma>e\) in the even part and \(I_\ell+\Sigma_2\) has all
products zero and dimension \(\dim A_0/2+2\). Why the second socle of the
even part is larger at these levels is not known, and nothing here connects
it to \(K_3\) or \(k\).

The control at 5497 shows what has to be explained. There
\(I_\ell+\Sigma_2\) also has all products zero, and it only reaches the type
bound. The deficit is the extra dimension of \(\Sigma_2\), not the vanishing
of the products.

**Lemma (The second socle and the dual module).**
Let \(A\) be a finite local algebra over a field with maximal ideal
\(\mathfrak m\), \(\mathfrak m^2\ne0\), and let \(M=A^*\) with
\((x\varphi)(a)=\varphi(xa)\). Under the pairing \(A\times M\to k\) the
annihilator of \(\mathfrak m^kM\) is \(\operatorname{Ann}(\mathfrak m^k)\).
So \(M/\mathfrak mM\) is dual to \(\Sigma\), and
\(\mathfrak mM/\mathfrak m^2M\) is dual to \(\Sigma_2/\Sigma\).

*Proof.* An element \(a\) pairs to zero with \(\mathfrak m^kM\) exactly when
\(\varphi(xa)=0\) for all \(\varphi\) and all \(x\in\mathfrak m^k\), that is
when \(a\mathfrak m^k=0\). For \(k=1\) this is \(\Sigma\). For \(k=2\),
\(\operatorname{Ann}(\mathfrak m^2)\) contains no unit and equals
\(\{x\in\mathfrak m:x\mathfrak m\subset\Sigma\}=\Sigma_2\). ∎

For \(A=A_0\) this moves the question to a module. Multiplication gives a
surjection
\(\mathfrak m/\mathfrak m^2\otimes M/\mathfrak mM\to\mathfrak mM/\mathfrak m^2M\)
from a space of dimension \(et\), and the question is why its image has
dimension greater than \(e\) at 7223, 13823 and 14351. The image has
dimension 5, 7, 5 at those levels. Among the 30 even parts at the other
15 levels with two primes, the dimension equals \(e\) in 20, is \(e-1\)
in four, and is \(e-3\) in six. The last six have \(\mathfrak m^2=0\),
so \(\Sigma_2=\Sigma=\mathfrak m\) there. The dual of the factor is
the part at \(\bar\rho\) of the cusp forms modulo 2, by the pairing of fact
(g), and the dual of \(A_0\) is the subspace of forms \(f\) with
\(a_1(Tf)=0\) for every \(T\) of odd degree. So the target is one layer,
\(\mathfrak mM/\mathfrak m^2M\), of this space of forms, to be compared with
\(\mathfrak m/\mathfrak m^2\), which the residue symbols describe. This
identification of \(M\) was not checked on the tables, and no arithmetic
description of the layer is known.

**The second socle after quotienting by a level operator.**
Let \(A=A_0\) with \(\mathfrak m^2\ne0\), and suppose \(u=U_\ell-1\)
belongs to \(A\) and \(\operatorname{Ann}_A(u)=uA\). Write
\(B=A/uA\) and \(\mathfrak n=\mathfrak m_B\). Multiplication by \(u\)
identifies \(B\) with \(uA\) as \(A\)-modules. Since the socle of \(A\)
is killed by \(u\), it identifies with \(\operatorname{soc}B\).
Similarly \(\Sigma_2\cap uA\) identifies with
\(\operatorname{Ann}_B(\mathfrak n^2)\). For \(x\in\Sigma_2\) we have
\(ux\in\Sigma\), so the image of \(\Sigma_2\) in \(B\) lies in
\(\operatorname{soc}B\). Thus \(\dim\Sigma_2/\Sigma\) is the sum of
\[
  \dim\operatorname{Ann}_B(\mathfrak n^2)-\dim\operatorname{soc}B
  \quad\text{and}\quad
  \dim\operatorname{im}(\Sigma_2\longrightarrow\operatorname{soc}B).
\]
The second term measures which socle classes of \(B\) lift to the second
socle of \(A\). On the dual module \(M=A^*\), the dual of \(B\) is
\(\ker(u:M\to M)\), so the quotient can also be studied on the modular
forms killed by \(U_\ell-1\). The checker verifies the annihilator hypothesis and both
dimensions for all eligible choices of an even part and a level prime
in the 36 even parts above. The pairs are \((2,3)\) at 7223, \((4,3)\)
at 13823 and \((3,2)\) at 14351, for every eligible choice at those
levels. The controls give \((1,3)\) or \((2,2)\). At 7223 both terms take
their largest control values simultaneously. At 14351 the first term
exceeds both control values. Comparing the quotient
\(A_0/(U_\ell-1)\) and the liftability of its socle classes at the holdout
19847 would test which contribution accounts for any excess there. These
dimensions were inspected after the outcomes at the three deficient levels
were available.

*Two predictions for one level.*
[second_socle_prediction.json](hecke-slice-profiles/data/second_socle_prediction.json)
records two predictions for level 19847, the smallest of the eleven levels
not computed. First: in both even parts, \(\dim\Sigma_2/\Sigma>e\). Second:
in both even parts and for every prime \(\ell\) with \(U_\ell-1\) in the even
part, \(I_\ell+\Sigma_2\) has all products zero and dimension
\(\dim A_0/2+2\), and the largest slice rank is \(\dim A_0-4\). The file fixes
how to read the outcomes. The level counts as one holdout: its two even parts
are two views of one factor, and a prediction is confirmed only if it holds
in both. The level was not computed, and the run was not started.

**Observation (The operators \(U_\ell\) at composite levels).**
At the 19 blocks at composite levels computed and for every prime \(\ell\) of
the level, \((U_\ell-1)^2=0\) and
\(\operatorname{Ann}(U_\ell-1)=(U_\ell-1)\), an ideal of dimension \(n/2\).
So multiplication by \(u=U_\ell-1\) arranges the block in chains of length
two: it is free over \(\mathbb F_2[u]/(u^2)\). This does not say that the
block is \(C\otimes\mathbb F_2[u]/(u^2)\) for a subalgebra \(C\). That
stronger statement fails at 7223, 13823 and 14351, where no derivation sends
\(u\) to 1. The checker verifies both statements. \((U_\ell-1)^2=0\) holds
at every level, by item 3 of the proposition on local relations; the
statement on the annihilator is not proved for a general level.

**Open question (Deficit of the even part).**
For which pairs \((N,K_3)\) does the part \(A_0\) of degree 0 fall short of its
type bound? In particular, is it deficient at the 13 composite levels listed
above, as it is at 7223, 13823 and 14351, and does it attain its type bound
at every composite
level where \(T_2\) or some \(U_\ell\) has odd degree, as it does at the 16
such levels computed?

## Tensor rank does not isolate congruences

The first attempt used the rank of the multiplication tensor. It was dropped
for the following reasons.

**Proposition (Integral depth of a split order).**
Let \(O\subset\mathbb Z^n\) be a subring of finite index. The least \(c\ge1\)
such that \(c\) times the multiplication tensor of \(O\) is a sum of \(n\)
tensors \(\alpha\otimes\beta\otimes z\) with \(\alpha,\beta\in O^*\) and
\(z\in O\) is the exponent of the group \(\mathbb Z^n/O\).

*Proof.* Over \(\mathbb Q\) the tensor is \(\sum_i\chi_i\otimes\chi_i\otimes e_i\)
with \(\chi_i\) the coordinates and \(e_i\) the idempotents, and a
decomposition into \(n\) terms is unique up to order and scaling. Each
\(\chi_i\) is surjective on \(O\), hence primitive in \(O^*\). So the \(i\)-th
term is \(a_i\chi_i\otimes b_i\chi_i\otimes c_ie_i\) with integers \(a_i,b_i\),
\(c_ie_i\in O\) and \(a_ib_ic_i=c\). Such terms exist exactly when
\(ce_i\in O\) for all \(i\). ∎

For \(\{a\equiv b\bmod2\}\) and \(\{a\equiv b\bmod4\}\) in \(\mathbb Z^2\) the
values are 2 and 4. The weight 2 Hecke algebra of level 37 is the first of
these: in the basis \(g,h=(g-f)/2\) of the two newforms, \(T_2\) has matrix
\(\begin{pmatrix}0&1\\0&-2\end{pmatrix}\).

So this depth is the classical index data. Exact tensor rank is no better. By
the theorem of Alder and Strassen (Theoretical Computer Science 15, 1981) the
rank of an algebra is at least twice its dimension minus the number of maximal
ideals, so the rank also rises at inert primes, where no congruence is present.
A field factor is Gorenstein, so slice ranks do not have this defect. In
\(\mathbb Z^4\) the orders \(\{a\equiv b,\ c\equiv d\bmod2\}\) and
\(\{a\equiv b\equiv c\bmod2\}\) have the same index, discriminant and tensor
rank mod 2. Their slice profiles are \(1,2,5,4,4\) and \(1,2,7,6,0\); only the
first is Gorenstein mod 2.

The originating session also asserted that the multiplication tensor of a
reduced Hecke algebra mod \(p\) has border rank \(n\), by semicontinuity over
\(\mathbb Z\). The lower bound holds because the tensor of a unital algebra is
concise. The upper bound needs the border-rank-\(n\) locus in characteristic
\(p\) to be the whole special fibre of the flat closure of the characteristic
zero locus, which was not shown. The statement is not recorded as a result and
nothing here uses it.

## What was run, and what is open

In this repository, on 18 December 2026, with PARI/GP 2.15.4 and Python
3.12.3, from the directory `research/arithmetic/hecke-slice-profiles`:

```sh
bash replay/run_replay.sh 431 1 WORK
bash replay/run_replay.sh 503 1 WORK
bash replay/run_replay.sh 2089 1 WORK 2
bash replay/run_replay.sh 4481 2 WORK
bash replay/run_replay.sh 11321 4 WORK
python3 replay/ms_tables.py check
python3 find_witnesses.py
python3 check_slice_profiles.py
```

The arguments of `run_replay.sh` are the level, the number of processes, a
scratch directory and the seed, which is 1 unless given. The runs took under
ten seconds at levels 431, 503 and 2089, 45 seconds at level 4481 and ten
minutes at level 11321. They wrote the files in
[data/replay](hecke-slice-profiles/data/replay): `hecke_mod2_N.json.gz` holds
the parameters of the run and the matrices mod 2 of \(T_2,\dots,T_{37}\) on
\(L/2L\), and `ms_replay_N.json` holds the blocks. A second run of all five
levels reproduced the ten files byte for byte. `ms_tables.py check` recomputes
the blocks from the matrices and printed `ALL PASS`.
[find_witnesses.py](hecke-slice-profiles/find_witnesses.py) searched for the
generators and models in `witnesses.json`; the checker verifies them without
relying on the search.

For the section on arithmetic, from the same directory:

```sh
python3 fingerprint/build_fingerprint.py run 3 40000
bash replay/run_named.sh LEVEL WORK
python3 replay/named_tables.py check
BLOCK_LEVELS="[431,503,...,7223]" gp -q fingerprint/block_fields.gp < /dev/null > data/block_fields.json
BLOCK_LEVELS="[431,503,...,7223]" gp -q fingerprint/cotangent_symbols.gp < /dev/null > data/cotangent_symbols.json
BLOCK_LEVELS="[431,503,...,7223]" gp -q fingerprint/dihedral_quotient.gp < /dev/null > data/dihedral_quotient.json
gp -q fingerprint/nebentypus_congruence.gp < /dev/null > data/nebentypus_congruence.json
python3 check_arithmetic_fingerprints.py --write
python3 check_arithmetic_fingerprints.py
```

In the line for `block_fields.gp` the vector is the list of the 21 levels of
the theorem on twist gradings. In the line for `cotangent_symbols.gp` it is
that list followed by 13823 and 14351, and in the line for
`dihedral_quotient.gp` the 20 of these 23 levels with \(D<0\). Adding the two
levels left the entries of the other levels unchanged. Each of these scripts
ran in about a second, and
`nebentypus_congruence.gp`, whose list of pairs is in the script, in 26
seconds.

`build_fingerprint.py` runs
[class_field_fingerprint.gp](hecke-slice-profiles/fingerprint/class_field_fingerprint.gp)
and wrote `class_field_fingerprint.json` in 17 seconds; a second run of the
PARI script gave the same output. `run_named.sh` was run once, with seed 1,
at each of the 21 levels of the theorem on twist gradings. It wrote the files
in [data/named](hecke-slice-profiles/data/named): `hecke_named_N.json.gz`
holds the parameters of the run and the matrices mod 2 of the named operators,
and `named_N.json` holds the blocks with the coordinates of the named
operators. Level 4031 needed 512 bits of 2-adic precision in place of 256. The
runs took at most four minutes at the database levels, between four and six
minutes at levels 5095, 5497 and 5543, and twelve minutes at level 7223, at
low priority. These runs were not repeated. Two optional environment
variables of
[hecke_squarefree.gp](hecke-slice-profiles/replay/hecke_squarefree.gp) were
added afterwards for larger levels: `HECKE_THREADS` sets the number of PARI
threads and `HECKE_STACKMAX` the stack limit in bytes. With one thread the
output at levels 1727 and 2071 is byte for byte the stored one. Without them a
run at level 13823 stopped with a stack overflow in a thread.
`named_tables.py check`
recomputes the blocks from the matrices and printed `ALL PASS`.
For the pilot, a third optional variable `HECKE_EXTRA` names further primes
to record, and `named_tables.py build FILE DIRECTORY` writes to another
directory. The files of
[data/pilot](hecke-slice-profiles/data/pilot) were produced as follows:
`symbols_4481.json` and `symbols_11321.json` by `cotangent_symbols.gp` with
`BLOCK_LEVELS="[4481]" SYMBOL_BOUND=300` and `BLOCK_LEVELS="[11321]"`, in
seconds and without modular forms; `hecke_named_4481.json.gz` and
`named_4481.json` by `hecke_squarefree.gp` with `HECKE_LEVEL=4481`,
`HECKE_SEED=1`, `HECKE_PRECISION=256`, `HECKE_THREADS=1` and
`HECKE_EXTRA="[53,71,131]"`, in 162 seconds. `symbols_4481.json` predates
the fields `two_adic` and `real_signs` of the script.
`check_arithmetic_fingerprints.py` ran in about 46 seconds and printed 79
lines `PASS` and `ALL PASS`;
with `--write` it rewrites `arithmetic_fingerprint.json`, and without it
compares. Its searches have fixed seeds and supply witnesses only, with one
exception: the statement that no grading was found at seven deficient prime
levels reports a search and proves nothing.

The checker ran in a few seconds and printed `ALL PASS`. It recomputes from
the files in `data/` every finite statement of the theorems on \(\mathsf A\)
and \(\mathsf B\), on the tables at levels 4481 and 11321, on the blocks of the
recomputed modular-symbols tables, on the top slice rank and on the families of
tight ideals, with the exception of the eight large profiles. Lines it prints
as `RECORDED` repeat stored numbers without recomputing them. Its random
choices have fixed seeds and only supply witnesses.

Not run here:

- the scripts in [src](hecke-slice-profiles/src). They are kept byte for byte
  from the originating session, expect its directory layout under one absolute
  root, and need `galois`, `numpy`, `sympy`, `cypari` and a C compiler. They
  parsed and decoded the records, produced the stored profiles, certificates
  and counts, and made the counts over \(\mathbb F_4\);
- the checker with `--full`, which recomputes the eight large profiles;
- any comparison with Magma, and the decoding of the database. For the 135
  tables at levels other than 431, 503, 2089, 4481, 11321 and the 13 composite
  levels the database is the only source. At levels 431, 503 and 2089 the
  recomputed tables agree with the decoded ones in Hilbert function, socle
  dimension and profile, and at the composite levels in dimension, Hilbert
  function and largest slice rank; no isomorphism was sought;
- the factors with named operators at the deficient prime levels and at the
  13 further composite levels where \(T_2\) and the \(U_\ell\) are expected to
  have even degree. The run at level 7223, with 623 cusp forms, took twelve
  minutes. Of these, levels 13823 and 14351 were computed, each on one
  thread, in 3 hours 57 minutes and 4 hours 11 minutes; see the subsection
  on levels outside the database. The other eleven composite levels and the
  prime levels were not run;
- the other eleven levels of the second prediction file. They are left
  unrun until there is a test that distinguishes explanations of the deficit
  of the even part; a further confirmation of the even-degree rule would not;
- the twist gradings and the residue symbols for primes \(p>37\);
- any computation modulo 4, and any computation at a level \(N\ell\);
- a certification of the class groups and units used for
  `cotangent_symbols.json` and `dihedral_quotient.json`, and any check
  against their sources of the
  quoted facts (a), (b), (c), (e), (f), (g), (h) and of those in the lemma
  on flat modules;
- a comparison of the algebra of the forms with character \(\chi_d\) modulo
  2 with a stored block: `nebentypus_congruence.json` compares
  characteristic polynomials at levels up to 415 only.

The replay is a recomputation inside this project with new scripts. It is not
an independent replay, a formal verification or an external review.

Open questions:

- the structure of the family with 87 tight ideals at level 3431;
- which Hecke operators act as \(h\) at levels 21737, 1055 and 3639 and as
  \(a\) and \(b\) at level 39023, and what the slice operators that do not come
  from the Hecke action mean for modular forms: the idempotent at level 37087,
  the field with four elements at level 36191, and the extra nilpotent
  operators at levels 18097 and 3431;
- the conjecture on twist gradings, which would make every non-Gorenstein
  factor of this kind at a composite level deficient. Old forms do not enter:
  the representation has conductor \(N\). For the \(d\equiv1\bmod4\) it is
  proved from quoted facts when \(N\) has a prime \(\equiv3\bmod4\) or
  \(d\equiv1\bmod8\), and this gives the deficiency for \(D<0\).
  The full presentation gives the grading at 5447 and 8759 for all
  characters under its hypotheses. Open in general are the odd characters, among them
  \(\chi_D\) for \(D<0\), and the pairs \((N,d)\)
  with all primes of \(N\) \(\equiv1\bmod4\) and \(\chi_d(2)=-1\); and with
  them half of the grading group when \(D>0\) and \(N\) has a prime
  \(\equiv3\bmod4\). For the open cases the subsection on twists of
  deformations gives a reduction to one of three statements, none of them
  proved:
  that the twists \(f\otimes\chi_d\) can be lowered to level \(N\) modulo 4;
  that the kernel from the graded algebra of level \(N\ell\) is homogeneous;
  or an identification of the factor with a deformation ring;
- the conjecture on the embedding dimension. The upper bound is proved from
  quoted facts and, for \(D<0\), so is \(e\ge\omega(N)\). Open is whether
  the classes of \(\operatorname{Sel}_2(K_3)\) always occur in the cotangent
  space, as they do at every factor computed;
- an independent reading of the proofs of the upper bound, of the dihedral
  quotient, the inertia ideal, the transfer argument at 5447 and 8759 and the
  theorem on even characters, and a comparison of the
  quoted facts with their sources;
- which even parts \(A_0\) are deficient: nine prime levels and composite
  levels 7223, 13823 and 14351 are known, and eleven composite tests remain;
- why \(U_\ell\) is homogeneous for the character ramified only at \(\ell\) at
  eight levels, and what determines \(w\) when \(D>0\), where there are no
  theta series of weight one;
- the 231 database records with larger residue fields, which the decoder does
  not handle. Nothing in the section on arithmetic was tested on them.

No search of the literature for slice profiles of Hecke algebras was made
beyond the sources named in this note, and no novelty is claimed. For the
gradings by quadratic twists one search was made, with the result stated in
the section on arithmetic. The
originating session read the following for orientation. Their statements were
not checked for this note and no result here depends on them: Calegari and
Stein on discriminants of Hecke algebras at prime level
([arXiv:math/0406243](https://arxiv.org/abs/math/0406243)), Wake and
Wang-Erickson on the rank of Mazur's Eisenstein ideal
([arXiv:1707.01894](https://arxiv.org/abs/1707.01894)), Conti and Gräf on deep
congruences between newforms
([arXiv:2602.15211](https://arxiv.org/abs/2602.15211)), and Agashe on the index
of a quotient of the Hecke algebra in its normalization
([arXiv:2602.02954](https://arxiv.org/abs/2602.02954)).
