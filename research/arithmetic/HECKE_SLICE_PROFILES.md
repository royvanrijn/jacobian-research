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
  every extension field. For 19 tables this gives the family in closed form.
  For three tables only the number of members over \(\mathbb F_2\) is known.

Every finite statement about tables is checked by
[check_slice_profiles.py](hecke-slice-profiles/check_slice_profiles.py), which
uses the Python standard library and the files in
[hecke-slice-profiles/data](hecke-slice-profiles/data). The tables at levels
431, 503, 2089, 4481 and 11321 were recomputed in this repository from PARI
modular symbols, without the database, by the scripts in
[hecke-slice-profiles/replay](hecke-slice-profiles/replay). For the other 148
tables the database is the only source, and its decoding was not repeated
here. The last section lists what was run where.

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
9. At levels 3431, 36191 and 18097, \(d=5\). The slices on \(V\) span a space
   of dimension 5, 5 and 4, and one of them is nondegenerate. The operators
   \(T_\omega\) of the slices relative to it commute and generate an algebra
   of dimension 6, 5 and 4. That algebra is local at 3431 and 18097. At 36191
   it has two local factors and its quotient by the radical has dimension 3,
   so one residue field is \(\mathbb F_4\).
10. At the five levels of items 7 to 9 the image of the algebra in the
    endomorphisms of \(V\) has Hilbert function \((1,1,1)\) at 37087,
    \((1,2,1)\) at 39023 and \((1,2)\) at 3431, 36191 and 18097. So
    \(h^{d-1}\) acts as zero on \(V\) for every \(h\in\mathfrak m\), and \(V\)
    is not free of rank 2 over \(\mathbb F_2[h]/(h^d)\).

*Proof.* Items 1, 2, 9 and 10, the dimensions, the vanishing of the action,
the existence of \(h\), \(\omega_0\) and \(T\), and the elements, functionals
and identities named in items 7 and 8 are finite checks over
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
nilpotent or as an invertible operator, and \(E\) is neither. ∎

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
here. Over \(\mathbb F_2\) the checker confirms the four cases of the
proposition on the hyperbolic module at level 39023, with 3, 24, 12 and 16
members, and the splitting of all 45 tight ideals at level 37087.

The families at levels 3431, 36191 and 18097, with 87, 115 and 183 members
over \(\mathbb F_2\), are not described. By the proposition on Lagrangians
they are the subspaces of dimension 5 of \(V\) that are isotropic for one
nondegenerate slice and stable under the algebra of item 9. At level 36191
that algebra has a residue field \(\mathbb F_4\), so the number of tight ideals
over \(\mathbb F_q\) may depend on whether \(q\) is a square.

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
- any comparison with Magma, and the decoding of the database. For the 148
  tables other than those of levels 431, 503, 2089, 4481 and 11321 the
  database is the only source. At levels 431, 503 and 2089 the recomputed
  tables agree with the decoded ones in Hilbert function, socle dimension and
  profile, and no isomorphism was sought.

The replay is a recomputation inside this project with new scripts. It is not
an independent replay, a formal verification or an external review.

Open questions:

- the structure of the families with 87, 115 and 183 tight ideals at levels
  3431, 36191 and 18097;
- which Hecke operators act as \(h\) at levels 21737, 1055 and 3639 and as
  \(a\) and \(b\) at level 39023, and what the idempotent \(E\) at level 37087
  means for modular forms;
- whether squarefree composite level forces a deficit, and whether old forms
  explain it;
- the 231 database records with larger residue fields, which the decoder does
  not handle.

No search of the literature for slice profiles of Hecke algebras was made
beyond the sources named in this note, and no novelty is claimed. The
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
