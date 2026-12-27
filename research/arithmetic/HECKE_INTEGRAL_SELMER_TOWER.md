# All elementary divisors in a multiquadratic tower

Write \(X(B/L)=\Sha(B/L)[2^\infty]\), \(C_m=\mathbb Z/m\), and
let \(D\) on finite abelian two-groups **double the order of every
cyclic factor**, so \(D(0)=0\). The [character theorem](HECKE_SELMER_SPECTRUM.md#what-survives-multiplication-by-the-field-degree)
determines \(nX\) in degree \(n\). To recover the smaller factors
we arrange a stronger independence condition over intermediate fields.
At each chosen quadratic step, the two lower groups give exactly \(2X\)
by restriction. Local data then count the generators of \(X\).

Two distinctions matter. This is a construction with extra choices of
ramification. The character groups alone do not determine the answer.
Also the recursion for a subfield requires **affine** sets of characters,
even when the question concerns only the original curve.

## The full group at every finite level

**Theorem (Integral tower by successive quadratic cuts).**
Let \(E/K\) be an elliptic curve over a number field with full \(S_3\)
image on \(V=E[2]\), rank zero and finite \(Y_0=X(E/K)\). Fix a finite
set of places containing infinity, two and all bad places. On
\(W=\bigoplus_{j\ge1}\mathbb F_2\) prescribe
\(Y_w=B_w\oplus B_w\) for each \(w\ne0\), with arbitrary finite
abelian two-groups \(B_w\), including zero.

There are independent squareclasses with generators \(d_j\) square
at the fixed places and generating pairwise coprime squarefree
principal ideals. Write \(d(w)=\prod_j d_j^{w_j}\) for the element
attached to a vector \(w\). For any finite affine space \(A=v+U\) in \(W\)
write
\[
 F_U=K(\sqrt{d(w)}:w\in U),\qquad X_A=X(E^{d(v)}/F_U).
\]
Use compatible square roots to change representatives and to take
signed restrictions along inclusions of affine spaces. All these curves
have rank zero and finite primary group. At a point \(X_{\{w\}}=Y_w\)
up to isomorphism. The following rules prescribe the **whole abelian
group** at every other \(A\).

* Split at the largest varying coordinate \(k\), into \(A_0,A_1\)
  according to the bit there. Let \(b(A)=\frac12\dim X_A[2]\).
  At a point use the given group. Otherwise use the local count below.
* There is an internal direct sum by signed restriction
  \[
                 2X_A=X_{A_0}\oplus X_{A_1}.                       \tag{1}
  \]
  Consequently
  \[
   X_A\simeq D X_{A_0}\oplus D X_{A_1}
        \oplus C_2^{\,2(b(A)-b(A_0)-b(A_1))}.                     \tag{2}
  \]
  In cyclic bases the two restrictions send each generator to twice
  its corresponding generator. One can use the prescribed bases on
  both children. Signed traces in these bases are the two projections
  reducing the raised cyclic orders and killing the extra binary part.

Here is the input for the count. At stage \(j\) we specify a finite list
of good odd primes split in \(K(V)\), called the block at \(j\). For each
prime \(p\) in the block specify a linear form \(\ell_p\) in the earlier
bits. The local squareclass of \(d(w)\) has coordinates
\[
                      \lambda_p(w)=(w_j,\ell_p(w))
\]
in the basis consisting of the ramified class of \(d_j\) and the
unramified nonsquare. Other support primes have three-cycle Frobenius
and cost zero. The [construction below](#separating-every-cut) chooses
the lists by finite binary linear algebra before choosing the fields.

Put \(U'=\ker(w_k|_U)\), where \(w_k\) denotes the coordinate function,
and let \(L_p=\lambda_p(U')\). In the quotient by \(L_p\) compare the
two values on \(A_0,A_1\). Count \(p\) if their difference is ramified,
or if it is nontrivial unramified and the curve on the first half is
ramified. Equivalently use this table, with \(r=\dim U\).

| \(L_p\) | When to count | Contribution to \(b(A)\) |
|---|---|---:|
| zero | The halves have different ramification bits, or both bits are one and their unit bits differ | \(2^{r-1}\) |
| the unramified line | The ramification bits differ | \(2^{r-2}\) |
| contains a ramified class | never | 0 |

Sum the contributions. Only blocks up to the last index used by \(A\)
matter. The second row requires \(r\ge2\). In particular we specify
the multiplicity of \(C_{2^{i+1}}\) for \(0\le i<r\) by summing
the binary exponents in (2) over nodes at depth \(i\). At depth \(r\)
each factor of \(Y_w\) has been raised by \(r\) orders of doubling.
All finite subextensions correspond to linear \(U\), including
non-coordinate ones. On the degree images the restriction and trace
description of the character theorem still holds.

### Why the cut works

The rationalised point group decomposes into the indicated characters.
All point groups are finite of odd order once the point targets are
realised at rank zero. Indeed each nonempty product ramifies outside
the residual ramification set, so no \(F_U\) contains the quadratic
sign field. Its intersection with \(K(V)\) is trivial over \(K\).
The [signed trace argument](HECKE_SELMER_SPECTRUM.md#what-survives-multiplication-by-the-field-degree)
gives finiteness by finite descent, under just primary finiteness on
the characters. Thus Kummer identifies \(X_A[2]\) with binary Selmer,
and restriction on residual cohomology is injective by
inflation–restriction. The finite primary pairings are perfect
alternating. Restriction and trace are adjoints by
[Morgan–Smith, Corollary 4.9](https://arxiv.org/pdf/2206.13403#page=14),
using Kummer conditions preserved by pullback and the norm of points.

For the quadratic step write \(g\) for the nonidentity automorphism,
using a representative on the zero half. Let \(i_\pm,t_\pm\) be
the signed restrictions and traces. Suppose the two lower binary
Selmer groups have zero intersection in \(H^1(F_{U'},V)\). Their
joint restriction is injective on two-torsion, hence injective.
Its adjoint is onto, and \(i_\pm t_\pm=1\pm g\). Adding proves
(1). In particular \(i_\pm t_\pm x\) are the unique two components
of \(2x\). This proves the trace assertion and shows that \(g\)
fixes \(X_A[2]\). To lift bases of the children choose halves of
the basis generators. Their bottom order-two elements stay independent,
so they give a direct sum. Extend their binary subgroup to all of
\(X_A[2]\) by a complement, which completes the group since their
doubles generate \(2X_A\).

By inflation–restriction \(X_A[2]\) now descends to binary classes
over \(F_{U'}\) satisfying the preimages of the upper local conditions.
At a place where the lower Kummer conditions differ, these conditions
are transverse planes. The upper preimage contains both, hence is the
whole local space. Where they agree the preimage is their common
condition. Here are the details.

* The protected places split. At a three-cycle the residual local
  cohomology vanishes even after residue degree two. Elsewhere away
  from the blocks, good unramified conditions descend on unchanged
  inertia.
* At a block prime \(V\) is trivial locally. The unramified plane
  and the two ramified planes are pairwise transverse by
  [Klagsbrun–Mazur–Rubin, Proposition 5.8 and the proof of 5.9](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=16)
  at coefficient prime two. This holds also over the lower completion
  with the original good curve. The local kernel on squareclasses
  is \(L_p\) by Kummer theory. If it contains a ramified class,
  every base squareclass becomes unramified, since it can be multiplied
  by that class. A further step is split or unramified. If \(L_p\)
  is the unramified line, exactly the ramification bit survives.
  With \(L_p=0\) the two values give the first row of the table.
  Equal conditions occur only at a split step or an unramified
  step with good reduction, where the preceding inertia test applies.

Thus descent relaxes precisely the counted places. The strict group
there is zero by the intersection hypothesis. The relaxed group maps
injectively onto a Lagrangian in their local sum. For this last fact
take the global localisation Lagrangian in the proof of
[Klagsbrun–Mazur–Rubin, Theorem 3.9](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=9)
and impose the common Lagrangians at the other places. Projection to
the remaining factors is self-orthogonal and equal to its orthogonal
complement, by taking the orthogonal of the intersection before
projecting. Hence the dimension is two per counted place of the lower
field. There are \(2^{r-1}/|L_p|\) places over \(p\). This proves the
table and (2) once we separate the halves.

This is the zero-intersection mechanism of
[Morgan–Paterson, Lemma 4.6 and Corollary 4.8](https://arxiv.org/pdf/2011.04374)
for a quadratic extension of \(\mathbb Q\), used here over varying
number fields with vanishing residual points. For multiquadratic
extensions of \(\mathbb Q\),
[Paterson, Proposition 2.2](https://arxiv.org/pdf/2401.08828#page=5)
bounds the dimension using genus theory and corestriction. The extra
step here is to force the needed intersections to vanish at every
chosen cut, including on translates. The [quadratic recursion with
overlap](HECKE_PAIRED_PATHS.md#elementary-divisors-at-a-quadratic-step)
would otherwise need more pairing data.

## Separating every cut

For an affine space \(C\) define \(R_C\subset H^1(K,V)\) by keeping
the common local binary conditions on its vertices wherever they agree
and relaxing completely wherever they differ. Then
\[
             X_C[2]^{\operatorname{Gal}(F_{C-C}/K)}=R_C             \tag{3}
\]
by residual restriction. Indeed the action on \(V\) ignores signs.
Distinct local planes together span the local cohomology. If all
are equal at a block prime, either the local field is unchanged
or all twists there are unramified with just unramified extension.
This proves the same preimage test as above.

It suffices at each cut to arrange
\[
                         R_{A_0}\cap R_{A_1}=0.                    \tag{4}
\]
The lower intersection is stable under the common lower Galois
group. A nonzero binary space with this action has a nonzero fixed
vector, by counting orbits of a two-group. Such a vector would give
a nonzero class in (4) by (3). This reduction avoids choosing any
primes by evaluations of classes over moving fields.

### Coordinates over the ground field

Take \(2a=\dim Y_0[2]\) auxiliary good odd transposition primes
with evaluations dual to a chosen basis of \(\operatorname{Sel}_2(E/K)\).
Call their coordinates roots. Keep every twist square there.
At a root take the ramified Kummer line as reference, at a block
prime take the unramified plane. In both cases use the other chosen
transverse singular space for the input coordinate \(z\), with the
reference coordinate as dual output. At roots the input is thus
unramified. Imposing all reference conditions gives zero. Pairing
with the original basis by global reciprocity first kills all
ramified root entries. The class then belongs to the original
Selmer group and vanishes at all roots.

Relax the roots and all block primes so far. The localisation
Lagrangian argument above makes the relaxed classes exactly a graph
\[
                             (z,Mz)
\]
for a binary alternating matrix \(M\), since projection onto inputs
has zero kernel. The root corner vanishes by the original classes.
To impose the actual conditions keep all roots, with zero output.
At an inactive block put the input equal to zero and ignore its
output. At an active prime impose output \(\ell_p(w)Jz_p\), where
\(J=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\).
The chosen transverse plane here is that of \(d_j\). Hence for a
vertex take the principal matrix on the kept coordinates, adding
\(\ell_p(w)J\) to each active diagonal block, and take its kernel.
For \(R_C\) simply omit both constraints at each relaxed prime.

We recall why this graph and the labels can be chosen. With
full \(S_3\) image,
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
allows any evaluations of an independent finite list on
\(V/(\sigma-1)V\) while keeping residual and abelian actions fixed.
Apply Chebotarev in the finite compositum as in the
[prime selection argument](HECKE_SELMER_SPECTRUM.md#two-ways-to-choose-primes).
This gives the roots, then all entries from a new split prime to
the earlier inputs, by evaluating their basis classes. Those classes
are unchanged when the new input is zero. Reciprocity gives the
transpose. Old quadratic characters can take any specified bits at
the new prime, because the old tower misses the sign field.
The two choices of ramified plane toggle the internal edge of that
prime, keeping the other entries fixed. Use the
[split-prime graph construction](HECKE_SELMER_SPECTRUM.md#varying-an-alternating-matrix-with-the-old-twist)
and its ray class argument to realise the required local classes of
\(d_j\) with one further fresh three-cycle prime. This works also
for an empty block. The old support is protected at each later stage.

### Adding one block

Suppose all indices below \(j\) have been settled. Write \(x\) for the
earlier bits. We first specify the new vertex kernels, then add
coordinates which leave them unchanged up to unique extension.

1. For each label \(x\) reserve a separate set of
   \(\dim Y_{(x,1)}[2]\) new coordinates in prime pairs of label zero.
   On the old inputs and all reserved coordinates, prescribe the
   effective matrix at \(x\) to have exchange pairs everywhere
   except for the free set reserved for \(x\). Pair roots together
   and pair the two coordinates of each old prime together.
   Deleting inactive old pairs thus leaves the indicated kernel,
   supported on its own free set.
2. To obtain these matrices, subtract the already specified old
   matrix including the old unit terms, extending it to the full
   list before deletion. Implement the desired alternating correction
   entry by entry using the indicator construction in the
   [proof of (5)](HECKE_SELMER_SPECTRUM.md#varying-an-alternating-matrix-with-the-old-twist).
   Explicitly an indicator of a label is a product of bits
   \(1+x_i+y_i\) for specified \(y_i\). Put them on the superdiagonal
   of a unit upper bidiagonal matrix \(T\) of size \(j\). Use
   \(\left(\begin{smallmatrix}0&T\\T^t&0\end{smallmatrix}\right)\)
   on fresh coordinates \(r_i,s_i\), pairing \(r_i,s_{i+1}\) as
   primes of label \(x_i\) and \(r_j,s_1\) as one of label zero.
   Attach the two endpoints of the desired entry to \(s_1,r_j\).
   Elimination adds exactly that product by the corner entry of
   \(T^{-1}\). At \(j=1\) the product is one. All auxiliary variables
   are uniquely determined. Elimination commutes with deleting old
   prime pairs since the auxiliary block is always active here.
3. For each old input, including roots, attach a fresh exchange
   pair of label zero by joining the input to just one member.
   Its elimination adds zero. These primes will detect the old
   inputs when splitting at \(j\).
4. In order \(i=1,\ldots,j-1\), take **every** input already present,
   including the auxiliary inputs and those added at smaller indices
   in this step. For each such input \(z_c\) add a separate four
   coordinates with cross matrix
   \[
        T_i=\begin{pmatrix}x_i&1\\1&1+x_i\end{pmatrix},\qquad
        \begin{pmatrix}0&T_i\\T_i^t&0\end{pmatrix}
        \quad\text{on } r_1,r_2,s_1,s_2 .
   \]
   The primes are \((r_1,s_1),(r_2,s_2)\), both labelled \(x_i\).
   Join \(c\) only to \(r_1\) in this block. The determinant of
   \(T_i\) is one for either bit. Elimination again adds zero
   because the inverse alternating matrix has zero diagonal.
   Eliminate these additions in reverse order.

Now take any non-singleton \(A\) whose last used index is \(j\).
Later blocks have zero inputs and impose no output equations.

* If \(j\) varies, a class common to both \(R\)'s has all block
  \(j\) inputs zero on account of the inactive half. At the primes
  in step 3 the active half has a single ramified plane. The common
  class therefore also has zero outputs there. The rows attached
  to old inputs force every old input to vanish.
* Otherwise \(w_j=1\) throughout. Let \(k<j\) be the largest varying
  bit. In step 4 at index \(k\) the two halves impose opposite
  ramified planes at each of its primes. A common class has zero
  inputs and outputs there. All additions for \(i>k\) have constant
  bits on the whole space. Eliminate them backwards with zero
  correction. The \(r_1\) rows at \(k\) now force every preceding
  input to vanish. The eliminated inputs vanish by uniqueness.

This proves (4), including for translates with several constant
nonzero bits. It also explains why just keeping all old characters
square at the new primes would miss a step of the construction.

### Setting the orders

Projection onto the reserved inputs proves directness of all the
new vertex spaces together with the old ones. Thus their exterior
squares inject in direct sum. Use the
[simultaneous prescription of higher pairings](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#a-finite-averaging-argument-for-all-heights)
on the new list with every used place protected. In the marked basis
for a pair of factors of order \(2^e\), use the exchange form at
height \(e\), zero earlier and no cross terms, up to the maximum
height needed in this finite batch. Omit the adjustment for an
all-zero batch. The [termination argument](HECKE_SELMER_SPECTRUM.md#how-the-forms-determine-the-group)
gives the exact groups and rank zero. These extra three-cycle primes
do not affect the local counts or any graph, and preserve the
squarefree coprime supports. Each step has fresh choices. Every
finite affine space is settled at its last used index, proving the
theorem. \(\square\)

The proof permits any finite initial construction in these coordinates
with the given independent vertex spaces, correct point groups and
(4) at its required cuts. In particular one can start with the following
smaller example in two directions.

## Choosing the order-two and order-four factors

**Theorem (Biquadratic prescription).**
Keep the hypotheses above, with arbitrary targets on the three
nontrivial characters. Order the characters as \(1,2,3=1+2\) so
that their half binary dimensions are \(b\le c\le d\), and write
\(a=\frac12\dim Y_0[2]\). For integers \(u,h\ge0\) put
\[
           m(u)=\max(0,a+b-c-d,a-d-u).
\]
Except for \(u=0,h=1\) when all four groups vanish, one can
start the infinite tower with
\[
  \boxed{\displaystyle
 X_{\{0,1,2,3\}}\simeq
 \bigoplus_{i=0}^3 D^2Y_i\ \oplus\
 C_4^{\,2(m(u)+h)}\ \oplus\ C_2^{\,4u} .}                    \tag{5}
\]
Relabel the remaining targets by the same change of basis if
needed. The disjoint supports refer to the chosen
basis. The [restriction construction below](#restriction-maps-on-every-biquadratic-diagram)
describes the three quadratic subgroups in a common model.

This range is exact for the ordered three kinds of primes below
with (4) at the cut \(01,23\) and independent character spaces.
If \(a\le d\), it is exact even among all biquadratic starts with
disjoint squarefree supports away from the protected places, square
at those places, rank zero and independent binary spaces, without
the cut hypothesis. In this case any even order-four multiplicity
and any multiple of four for the order-two multiplicity work, subject
to the one exception.

For example, take \(Y_0=0\), \(B_1=C_2\), \(B_2=C_4\),
\(B_3=C_2\oplus C_8\). The choice \(h=u=1\) gives
\(C_2^4\oplus C_4^2\oplus C_8^4\oplus C_{16}^2\oplus C_{32}^2\).
Taking both parameters zero leaves just the last three terms.
In particular even fixing all character groups throughout the tower
cannot recover the missing factors without more information.

### Three kinds of primes

Use \(p\) first-block primes \(P\), then \(q\) second-block primes
\(Q\) of label zero and \(s\) second-block primes \(S\) of label
\(x=w_1\). These numbers count primes, two coordinates apiece.
Use \(01,23\) for the two parallel edges cut out by \(w_2\).
For this plane and its edges the table reads

| Space | \(01\) | \(23\) | \(02\) | \(13\) | \(03\) | \(12\) | plane |
|---|---:|---:|---:|---:|---:|---:|---:|
| Half binary dimension | \(p\) | \(p+s\) | \(q+s\) | \(q+s\) | \(p+q+s\) | \(p+q+s\) | \(2q+s\) |

Indeed the \(S\) primes see the first direction as unramified
quadratic. They count once at the last step, and also once on
edge \(23\) because its base curve is ramified there. With (4),
formula (2) gives \(4(q-p)\) order-two factors and
\(2(2p+s-a-b-c-d)\) order-four factors. In particular a pair
of order-two factors alone cannot be added in this construction.
Put \(u=q-p\). The edge counts force
\(p\ge a+b,\ p+s\ge c+d,\ q+s\ge a+c\) since all vertex spaces
are independent. Hence \(2p+s-a-b-c-d\ge m(u)\).

### A small initial graph

Take \(p=a+b,\ q=p+u\). Use pairs of coordinates as units in the
description. A link means the identity \(2\)-by-\(2\) cross block
and its transpose. A diagonal entry indicated by a bit means that
bit times \(J\). Omitted entries are zero.

* For each of the \(a\) root pairs \(Z\), link \(Z\) to its own
  \(P\) and its own \(Q\). Put a bit \(\epsilon\) on \(Q\).
  The root supplies one pair at 0. At 1 it is matched to \(P\),
  and at 2 to \(Q\), with zero kernel in each case. At 3 the
  equations are \(P+Q=0,\ Z=0,\ Z+\epsilon JQ=0\). There is one
  pair there precisely when \(\epsilon=0\).
* For each of the \(b\) other \(P\)'s link it to its own \(Q\),
  with bit \(\epsilon\) on \(Q\). This supplies one pair at 1
  and, precisely for \(\epsilon=0\), one at 2. At 3 the link
  gives an invertible block.
* Set \(\epsilon=0\) on \(\min(a,d)\) pairs of the first kind
  and all \(b\) pairs of the second kind. Give each of the \(u\)
  spare \(Q\)'s bit one initially. Put
  \[
                 t=\min((a-d)_+,c-b,u),\qquad z_+=\max(z,0).
  \]
  On \(t\) first-kind blocks with \(\epsilon=1\) each take one
  different spare \(Q'\), change its bit to zero and link it to \(P\).
  At 2 it gives one free pair. At 3 the \(Q'\) row gives \(P=0\),
  then the root row gives \(Q=0\) and the other rows kill the rest.
  Supply the remaining \(c-b-t\) pairs at 2 and \((d-a)_+\) at 3
  by isolated \(S\)'s with bits \(x\) and \(1+x\), respectively.

The four kernel spaces are independent by these coordinates. For
(4) on the plane, \(R_{01}\) consists just of the roots and the
second kind of \(P\) inputs. The root rows kill the first kind of
\(P\). The \(Q\) rows evaluate injectively on this space. They must
vanish on a common class since its \(Q\) input is zero and \(23\)
imposes a fixed ramified plane there. Thus the cut works. We have
\(s=c-b-t+(d-a)_+\), giving (5) with \(h=0\) since
\((a-d)_+-t=m(u)\).

To increase \(s\) by \(h\ge2\) add \(h\) primes of type \(S\)
with cross matrix \(xI+T\) on the first and second coordinates
of those primes, as in step 4 above. Choose \(T\) with both \(T\)
and \(T+I\) invertible, using companion blocks for \(t^2+t+1\)
and \(t^3+t+1\) since every such \(h\) is a sum of twos and threes.
This adds no kernel. For \(h=1\) use the first applicable choice.

1. If \(t>0\), repeat the construction with \(t-1\).
2. If any \(\epsilon=0\), change one to one and supply its lost
   pair with a single \(S\).
3. If there is an isolated \(S\) with bit \(f=x\) or \(1+x\),
   replace it with two having cross matrix
   \(\left(\begin{smallmatrix}f&1\\0&f\end{smallmatrix}\right)\).
   Its alternating block has nullity two precisely at \(f=0\).
4. If any target is still nonzero, we have \(a>0=b=c=d\). Link a new
   \(S\) of bit \(1+x\) to one first-kind \(Q\), whose bit is one.
   At 2 the root forces \(Q=0\) and the new bit is one.
   At 3 the \(P\) row kills the root and the \(S\) row kills \(Q\),
   hence all inputs vanish.
5. For all-zero targets and \(u>0\), change a spare \(Q\) to bit
   zero and link it to a new \(S\) of bit \(x\). The link makes
   the block invertible at 2 and 3. It is absent at 0 and 1.

None of these changes affects detection at \(Q\) on \(R_{01}\).
The vertex spaces stay independent. The marked pairing construction
at the two stages gives the specified orders and the infinite
continuation above applies.

### Two necessary conditions without the chosen cut

Consider any such disjoint-support start, allowing all good odd
Frobenius types. Even if the sign field occurs, the residual
image over an abelian extension contains the three-cycles, so
there are still no residual points. Write \(X\) for the group on the plane and \(g\)
for simultaneous reversal of the two square roots. The groups on
\(03,12\) identify with \(\ker(1-g),\ker(1+g)\) in \(X\).
Indeed the field on \(03\) ramifies at every support prime.
The remaining local step is unramified and the curve for either
sign has good reduction there, since even a ramified twist becomes
an unramified twist over the first ramified quadratic extension.
The same unramified Kummer descent works at every torsion level
away from the split protected places. Inflation–restriction on
torsion is exact here since the upper group has no two-primary
points. This proves the identifications. Since \(1-g\) has image
the entire negative group by trace surjectivity,
\[
               \log_2|X|=\log_2|X_{03}|+\log_2|X_{12}|.
\]
On each edge the binary dimension is
\(T=\sum_p\dim V^{\operatorname{Frob}_p}\) over all support primes.
Indeed at each such prime the two endpoints have opposite
ramification bits. The local planes or lines are transverse, also
at transpositions by the proof of KMR Proposition 5.9. The
zero-intersection argument for a quadratic step therefore applies
on both edges. In particular \(T\) is even by alternation, and
\[
        \log_2|X|-\sum_i\log_2|Y_i|=2T.
\]
Independence gives \(4X\simeq\bigoplus_iY_i\). The large factors
contribute \(4(a+b+c+d)\) to the difference, and the number of
order-four factors is even. This forces the multiplicity at two
to be divisible by four. More precisely write the multiplicities
at two and four as \(4u,2v\). The two disjoint supports contribute
at least \(2(a+b)\) and \(2(a+c)\) to \(T\), by the same quadratic
argument on \(01,02\). Comparing lengths gives
\(T=2(a+b+c+d+u+v)\), hence \(v\ge a-d-u\).
In particular the range is also exact for a given \(u\) whenever
\(a+b-c-d\le\max(0,a-d-u)\).

Finally \(X=C_4^2\) is impossible when all characters vanish.
For every \(z\) we have \(\langle z,(1+g)z\rangle=0\) by trace
adjunction and alternation downstairs. Thus \(\langle z,gz\rangle=0\).
In a symplectic basis over \(\mathbb Z/4\) this forces \(g\) scalar
by testing each basis vector and their sum. As an automorphism it is
\(1\) or \(-1\), making one of the two edge groups the whole \(X\).
Both are killed by two, a contradiction. This proves the exception
and the asserted ranges. \(\square\)

## Restriction maps on every biquadratic diagram

**Proposition (Simultaneous restriction through degree four).**
The graph, its local labels and the marked vertex data in the
construction determine, up to simultaneous isomorphism of abelian
groups, all restrictions on affine spaces of dimension at most two.
This includes the three intermediate fields of **every** biquadratic
subfield and both signs on the edges. The following presentation
uses only binary linear systems and the given cyclic orders.
It also works for a different initial graph satisfying (4).

Here are the vertex markings. At vertex \(i\) put \(S_i=Y_i[2]\)
in the graph coordinates. For each of the paired generators \(y\)
of order \(2^e\) specify its bottom vector \(s_y=2^{e-1}y\) in
\(S_i\) and the binary functional
\(\theta_y(t)=\langle y,t\rangle_i\) on \(S_i\), reading half-values
as bits. In the construction take the bottom vectors to be the
marked basis and each functional dual to the partner. Indeed the
prescribed height-\(e\) form gives exactly these values on the span
of bottom vectors of lengths at least \(e\). Pairings with shorter
ones can be adjusted by adding elements killed by \(2^{e-1}\).
Perfect duality gives precisely the functionals vanishing on
\(S_i\cap 2^{e-1}Y_i\) this way. The generators so lifted are
independent on their bottom vectors and account for the full order.
At 0 one may first choose symplectic cyclic pairs in the given
finite perfect alternating group, splitting off a longest pair
and its orthogonal complement repeatedly.

### Comparing two halves of one generator

For an edge \(L\) incident to \(i\) let \(P_L\) be the block
primes where its endpoint planes differ. Write \(K_{i,p}\) for
the local Kummer plane and
\(T_{i,p}=H^1(K_p,V)/K_{i,p}\). Denote the local quotient map
by \(\pi_{i,p}\), also applied to global classes by localisation.
The polar pairing between \(T_{i,p}\) and \(K_{i,p}\) is the
ordinary dual pairing in the graph coordinates. For each \(y\)
choose a tuple \(l_{y,L}\) supported on \(P_L\) satisfying
\[
       \sum_{p\in P_L}\langle l_{y,L,p},t_p\rangle_p
                    =\theta_y(t)\qquad(t\in S_i).                \tag{6}
\]
Use any solution. For two incident edges \(L,M\) in a plane \(A\)
solve for \(r_{y,L,M}\in R_A\) with
\[
               \pi_i r_{y,L,M}=l_{y,L}+l_{y,M}.                  \tag{7}
\]
Here \(\pi_i\) lists all block primes, with zeros understood off
the finite support. Resolve ambiguity modulo \(S_i\) by setting
a fixed set of pivot coordinates for \(S_i\) to zero. Use the same
pivots for this vertex everywhere. In particular the differences
add on triples.

To verify these instructions, by (1) on an edge, \(y\) has a half
\(z\) there. With \(i\) taken as the positive endpoint, the other
component of \(2z\) is zero, so \((1-g)z=0\). Thus \(z\) descends
to a Weil–Châtelet class for the twist at \(i\) over \(K\).
Inflation–restriction applies on the primary part because the
upper point group has odd order. Downstairs \(2z=y\) by injectivity.
Its localisations are killed by two, hence are in the local
quotients by Kummer. Outside \(P_L\) they vanish by the local
preimage test, including at the protected places.

The tuple of \(z\) satisfies (6). In
[Morgan–Smith, Definition 3.2 and proof of Proposition 3.5](https://arxiv.org/pdf/2103.08530v3#page=14)
use
\[
  0\longrightarrow V\longrightarrow E^{d(i)}[2^{e+1}]
       \xrightarrow{2} E^{d(i)}[2^e]\longrightarrow0
\]
with Kummer conditions. The class \(z\) lifts to global cohomology
at \(2^{e+1}\) and projects to the unique representative of \(y\)
by the odd point group. Taking this global cocycle lift makes its
differential zero. Subtracting local Kummer lifts gives exactly
the localisations of \(z\) modulo the binary Kummer planes.
The resulting local cup sum is (6), by the identification with
the classical pairing in their Example 1.4.

Conversely the differences between solutions of (6) are precisely
\(\pi_i R_L\). Reciprocity gives containment. Evaluation of \(S_i\)
on \(P_L\) is injective by zero intersection of the two vertex
spaces, so the homogeneous dimension is \(2|P_L|-\dim S_i\).
This is \(\dim R_L-\dim S_i\) by the edge count and (3), and the
kernel of \(\pi_i\) there is \(S_i\). Thus adjust \(z\) by an edge
binary class to get the chosen tuple. Two such downstairs halves
of the same \(y\) differ by a binary global class, unique in
residual cohomology by the odd point group. It lies in \(R_A\)
by its localisations, proving (7). To achieve the pivot convention
simultaneously, fix one reference edge at the vertex. Adjust each
half by \(S_i\) to zero the pivots of its difference from the
reference half. These adjustments change no tuple. This argument
also works across different planes, since all differences live
over \(K\) and finite graph coordinates extend by zero.

### Assembling the common group

On edge \(L\) take the binary space \(R_L\) and adjoin one generator
\(z_{y,L}\) per cyclic generator at each endpoint, with relations
\[
                2^e z_{y,L}=s_y,\qquad y\longmapsto 2z_{y,L}.
\]
The arrow specifies the vertex restriction. The presentation gives
the group because its doubles are the independent vertex groups and
its binary part is \(R_L\).

For a plane \(A\) start with a binary space \(N\) of dimension
\(2b(A)\) containing \(R_A\), using any complement. Include all
\(R_L\) by their graph coordinates. Adjoin the same edge generators
with the preceding relations and impose
\[
                       z_{y,L}-z_{y,M}=r_{y,L,M}.
\]
These are exactly the relations in the subgroup \(H\) they generate
with \(N\). Indeed take \(N=X_A[2]\) via (3), extending the prescribed
identification of \(R_A\). The constructed halves give the indicated
map to \(X_A\). After choosing one incident edge at each vertex,
the presentation has at most \(|N|\prod_{i\in A}|Y_i|\) elements.
The image has this order since its doubles are the independent
vertex groups and it contains \(N\).

In \(H\) let \(M_A\) be the sum of the two parallel edge groups
in (1). Thus \(M_A=2X_A\), and \(2H=4X_A\).
\(M_A/2H\) is binary since \(M_A\subset H\).
For a basis of this quotient choose representatives \(m\) and adjoin
one generator \(x_m\) with \(2x_m=m\) for each. This completes
\(X_A\), with the full edge maps given by inclusion. In fact
doubling identifies \(X_A/H\) with \(M_A/2H\) because \(H\)
contains all binary classes. Actual halves exist and realise the
presentation without further relations. No choices of coordinates
on one plane require changing the shared edge presentations. \(\square\)

## Checks and scope

As a finite check on the initial graph, run from the repository root

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_integral_selmer_tower.py
```

With Python 3.12.3, the [checker](hecke-slice-profiles/replay/check_integral_selmer_tower.py)
passed 1,999 graphs and rejected a deleted link. It uses binary
elimination for \(0\le a,h\le4\), \(0\le b\le c\le d\le3\),
\(0\le u\le3\), omitting the proved exception. It checks the four
kernels, directness, six relaxed edge dimensions, the plane's relaxed
dimension, (4) and the two counts from the table. These checks do
not compute arithmetic groups or verify the general proof.

The input groups do not require a uniform exponent bound. Formula
(2) controls all elementary divisors, and (1) specifies the maps at
the chosen cuts, also on translates. The presentation through degree
four addresses simultaneous maps beyond a single chain. The
[infinite-field theorem](HECKE_INFINITE_SHA.md) gives exact descent
and simultaneous restrictions and traces in every dimension using
the finite Galois and local data of the realised tower. The
[four-face test](HECKE_SHA_CUBE_RESTRICTIONS.md) shows the graph
and marked vertices do not determine simultaneous restrictions
into a cube, even with zero vertex groups. The determination of all
pairings remains separate.
When \(a+b-c-d>\max(0,a-d-u)\), the lower bound \(m(u)\)
in (5) uses the specified cut and types. Sharpness outside those
conditions is not asserted. These are internal
written arguments, with the same dependence on the number-field
pairing prescription as the character theorem. No independent review
or priority claim is made.
