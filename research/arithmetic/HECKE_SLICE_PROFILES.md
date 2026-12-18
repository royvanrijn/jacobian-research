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
  deficit is 6, because its even part is itself deficient.

Every finite statement about tables is checked by
[check_slice_profiles.py](hecke-slice-profiles/check_slice_profiles.py), which
uses the Python standard library and the files in
[hecke-slice-profiles/data](hecke-slice-profiles/data). The statements of the
section on arithmetic are checked by
[check_arithmetic_fingerprints.py](hecke-slice-profiles/check_arithmetic_fingerprints.py).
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
Hecke algebra and that \(T_2\) is a further generator. The literature on these
Hecke algebras was not searched for this formula.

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
stated and the computations were made, was not worked out beyond the fact
that at the computed levels \(U_\ell\) lies in the subalgebra generated by the
other operators.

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
computed; the stored files hold the operators modulo 2 only.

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
\(N\). This route was not pursued. The reason on the Galois side why the
twist should act is given in the subsection on twists of deformations.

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

This subsection works on the Galois side. It has two proved statements about
deformation rings, a finite computation that tests what they suggest, and a
proved upper bound for the embedding dimension. It does not prove the
conjecture on twist gradings; what is missing is stated at the end. A
quadratic character is written \(\chi=(-1)^c\) with \(c\) a homomorphism to
\(\mathbb Z/2\).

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
number 2 has degree 0. This matches the proposition on the twist modulo 4:
the grading exists modulo 2 although the twist of a newform of level \(N\) has
level \(N\ell\).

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

**Proposition (Upper bound for the embedding dimension).**
Let \((N,K_3)\) be as in this section and \(\mathbb T\) the local factor at
\(\bar\rho\) of the weight 2 Hecke algebra of level \(N\) modulo 2. Assume the
facts (a) to (d) below. Then the image \(T''\) in \(\mathbb T\) of the algebra
generated by the \(T_p\), \(p\nmid2N\), contains every \(U_\ell\) and has
embedding dimension at most \(\omega(N)+\dim\operatorname{Sel}_2(K_3)-1\), and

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
- (c) For each of them the restriction to a decomposition group at 2 is
  flat: every finite quotient of a stable lattice is the generic fibre of a
  finite flat group scheme over \(\mathbb Z_2\). Submodules and quotients of
  such modules are again of this kind.
- (d) A finite flat group scheme of order 2 over \(\mathbb Z_2\) is
  \(\mathbb Z/2\) or \(\mu_2\) (Oort and Tate). The extensions of
  \(\mathbb Z/2\) by \(\mu_2\) over \(\mathbb Z_2\) are classified by
  \(\mathbb Z_2^\times/\mathbb Z_2^{\times2}\), and an extension of a
  connected group scheme by an étale one splits.

*Proof.* By (a) and (b), \(\operatorname{tr}\rho(\tau)=2\) for \(\tau\) as in
the lemma at each prime \(\ell\) of \(N\), since this holds at every eigenform
and \(T'\) is a subring of the product. By part 1 of the lemma, applied to the
artinian quotients of \(T'\), the coinvariants of inertia at \(\ell\) are free
of rank 1 and Frobenius acts on them by an element \(\nu_\ell\) of \(T'\),
which by (b) is \(U_\ell\) at every eigenform. So \(U_\ell\in T'\), and
\(\mathbb T\) is generated by \(T''\) and \(T_2\). Let \(V\) be the cotangent
space of \(T''\) and \(B=\mathbb F_2\oplus V\) the quotient of \(T''\) by the
square of its maximal ideal. Then \(e(\mathbb T)\le\dim V+1\).

For a functional \(\lambda\) on \(V\) let \(\rho_\lambda\) be the image of
\(\rho\) over \(\mathbb F_2[\epsilon]/(\epsilon^2)\) under \(T'\to B\) and
\(1\oplus\lambda\epsilon\). It is a lift of \(\bar\rho\) that is unramified
outside \(2N\), has determinant 1, satisfies
\(\operatorname{tr}\rho_\lambda(\tau)=0\) at the primes of \(N\), and is flat
at 2 by (c), being a quotient of a submodule of a finite quotient of the sum
of the lattices of the eigenforms. If \(\rho_\lambda\) is conjugate to the
constant lift, its traces are those of \(\bar\rho\), so \(\lambda\) vanishes on
the classes of the \(T_p-\operatorname{tr}\bar\rho(\mathrm{Frob}_p)\), which
span \(V\). So \(\dim V\) is at most the dimension of the space \(\mathcal T\)
of such lifts up to conjugation.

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
a decomposition group is a homomorphism to \(M^0\). Each of its matrix entries
is the class of an extension of \(\mathbb F_2\) by \(\mathbb F_2\) that is a
quotient of a submodule of \(\rho_\lambda\), hence flat, and by (d) such a
class is a unit class: the subgroup and the quotient are \(\mathbb Z/2\) or
\(\mu_2\), extensions of étale by étale and their duals are unramified,
extensions of \(\mathbb Z/2\) by \(\mu_2\) have unit classes and extensions of
\(\mu_2\) by \(\mathbb Z/2\) split. The entries span the three components of
\(x\) above 2, so \(x\) has even valuation at the primes above 2.

Hence \(\mathcal T\) lies in the image of the group of classes with even
valuation outside the primes \(\mathfrak p_1\). That group contains
\(\operatorname{Sel}_2(K_3)\) with a quotient of dimension at most
\(\omega(N)\), and it contains \(D\). So
\(\dim V\le\dim\mathcal T\le\dim\operatorname{Sel}_2(K_3)+\omega(N)-1\). ∎

The bound is an equality at all 157 factors computed, and \(T'\) has embedding
dimension \(e-1\) at the 21 recomputed levels. The classes
\(\ell^*\), \(\ell\mid N\), lie in the group of the proof; they are the
first-order twists by the \(\chi_\ell\), and modulo \(D\) they span
\(\omega(N)-1\) dimensions. This proposition was written at the end of a
session and its proof has not been reread or reviewed.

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

Since the units of odd degree make the factor a torsor under
\(\mu_2^{\,r}\) over \(A_0\), the even part should be read as the ring of the
representation up to the quadratic twists of conductor dividing \(N\). This
reading was not made precise.

### Levels outside the database

[fresh_level_predictions.json](hecke-slice-profiles/data/fresh_level_predictions.json)
holds predictions for levels 5095, 5497, 5543 and 7223, written before those
levels were computed. The file is not under version control, so the order of
events rests on this note. The predictions apply to the class-field list the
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

### The deficit of the even part

By the theorem the deficit of a factor is \((2^r-1)\cdot2+2^r\delta_0\), where
\(\delta_0\) is the deficit of \(A_0\). At a prime level \(A_0\) is the factor
itself. What remains is \(\delta_0\). It is nonzero for 9 of the 140 tables at
prime levels, at 15641, 18097, 21737, 25409, 32009, 35401, 36191, 37087 and
39023, and for one of the 17 composite levels computed, 7223. What is known:

- All nine tables have \(e\ge4\), and \(e=5\) at 18097, 21737, 35401, 36191
  and 39023, where the second socle criterion gives a deficit. At level 7223
  the algebra \(A_0\) has dimension 12, Hilbert function \((1,4,5,2)\) and
  \(\dim\Sigma_2/\Sigma=5>4\), so the criterion applies there too. The
  database table at the prime level 32009 has the same Hilbert function, the
  same slice profile over \(\mathbb F_2\) and the same deficit. The two
  algebras are not isomorphic: their derivation spaces have dimensions 35 and
  38.
- Level 7223 is the only composite level computed at which \(T_2\) and all
  \(U_\ell\) lie in \(A_0\). At a prime level \(T_2\) always has even degree.
  This is one example, and no rule is claimed. The condition is that
  \(\ell^*\equiv1\bmod8\) for every prime \(\ell\) of \(N\) and
  \(\chi_\ell(\ell')=1\) for all primes \(\ell\ne\ell'\) of \(N\). It holds
  at 14 of the 269 composite levels of the list beyond the database: 7223,
  13823, 14351, 19847, 21623, 21959, 24727, 26207, 26231, 26519, 26791, 32543,
  34207 and 34559. All have two prime factors and \(D<0\). There the condition
  says that 2 splits completely in \(\mathbb Q(\sqrt{\ell^*},\sqrt{\ell'^*})\)
  and that the class group of \(k\) has an element of order 4. The second
  part is the criterion of Rédei and Reichardt, which is quoted from memory
  without a source; the checker confirms it for the fields of the list with
  two primes and \(D<0\).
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

**Open question (Deficit of the even part).**
For which pairs \((N,K_3)\) does the part \(A_0\) of degree 0 fall short of its
type bound? In particular, is it deficient at the 13 composite levels listed
above, as it is at 7223, and does it attain its type bound at every composite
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
python3 check_arithmetic_fingerprints.py --write
python3 check_arithmetic_fingerprints.py
```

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
low priority. These runs were not repeated. `named_tables.py check`
recomputes the blocks from the matrices and printed `ALL PASS`.
`check_arithmetic_fingerprints.py` ran in about 15 seconds and printed
`ALL PASS`;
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
  minutes. The smallest of those levels are 13823 and 15641, with about twice
  as many cusp forms, and no run was attempted;
- the twist gradings for primes \(p>37\).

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
  factor of this kind at a composite level deficient, and the conjecture on
  the embedding
  dimension. Old forms do not enter: the representation has conductor \(N\);
- which even parts \(A_0\) are deficient: nine prime levels and level 7223
  are known, and 13 composite levels are listed as tests;
- why \(U_\ell\) is homogeneous for the character ramified only at \(\ell\) at
  eight levels, and what determines \(w\) when \(D>0\);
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
