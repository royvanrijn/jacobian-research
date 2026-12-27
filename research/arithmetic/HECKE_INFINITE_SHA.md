# Divisible Tate–Shafarevich groups in a multiquadratic extension

Halving at the last varying bit has two consequences. In an infinite
field one can always find a new bit. Over a finite field the half can
be chosen **invariant** after just one more cut. Local ramification
explains why this half need not be locally trivial downstairs.

Use the [integral tower](HECKE_INTEGRAL_SELMER_TOWER.md#the-full-group-at-every-finite-level)
over a number field \(K\). Thus \(E/K\) has full \(S_3\) image on
\(V=E[2]\), rank zero and finite two-primary Sha. Allow all the
prescribed finite paired character groups there. Keep its split
blocks, three-cycle primes and protected places. Write
\[
 W_n=\langle e_1,\ldots,e_n\rangle,\quad W=\bigcup_n W_n,\qquad
 F_U=K(\sqrt{d(u)}:u\in U),\quad F_\infty=F_W,\quad
 G=\operatorname{Gal}(F_\infty/K)=\prod_{j\ge1} C_2 .
\]
Here \(U\le W\) can be infinite. Put \(H_U=U^\perp\le G\) for the
annihilator under the sign characters \(\chi_u\). These give all
intermediate fields and closed subgroups by finite Galois correspondence
and passage to the union. For \(A=v+U\) put \(B=E^{d(v)}\) and
\[
 X_A=\Sha(B/F_U)[2^\infty],\qquad M=X_W,\qquad
 I_A=\{x\in M:hx=\chi_v(h)x\text{ for all }h\in H_U\}.
\]
Sha always means the kernel on \(H^1\) of localisation at **all
completions**. Use compatible roots of the generators to identify the
twists over \(F_\infty\), and view \(X_A\) inside \(M\) by restriction
as justified below. Changing \(v\) within \(A\) uses the same
identification. The action on \(X_A\) corresponding to the ordinary
action on \(B/F_U\) is \(g\mapsto\chi_v(g)g\).

## The infinite group

**Theorem (Divisibility and the zero case).**
The point group \(E(F_\infty)\) is finite of odd order. For every
\(v+U\), restriction induces an isomorphism
\[
 \varinjlim_{T\le U,\ \dim T<\infty} X_{v+T}
       \ \xrightarrow{\ \sim\ }\ X_{v+U}.                         \tag{1}
\]
The comparison (1) also holds for full Sha. If at least one split
block is nonempty, then for **every** infinite
\(F_U/K\) and every \(v\in W\),
\[
 \boxed{\quad E(F_U)\otimes\mathbb Q=0,\qquad
 X_{v+U}\simeq\bigoplus_{\mathbb N}\mathbb Q_2/\mathbb Z_2 .\quad}   \tag{2}
\]
One may always ensure this with the prescribed character groups.
If every split block is empty, \(M=0\).

### Completions and global classes

Every point belongs to a finite layer, whose point group is finite
of odd order by the integral theorem. At any place of \(K\) the
completion upstairs is already a finite local extension. Indeed the
local squareclass group is finite (deep enough principal units are
squares by Hensel at finite places). In a compatible tower of completions
the compositum of the quadratic extensions is therefore attained at
a finite stage and is complete. It contains the field densely.
At two good primes of different residue characteristics, simultaneous
reduction embeds the torsion in the product of two finite groups.
The kernel at either prime has torsion only at its residue
characteristic by the formal group. This proves the point assertion,
also bounding the point groups of all the twists inside this field.

For any intermediate \(L\subseteq L'\) and \(m=2^a\), Kummer gives
\(H^1(L,B[m])=H^1(L,B)[m]\) since \(B(L)\) is odd and finite.
Restriction identifies this with the invariant group at \(L'\) by
inflation–restriction, since \(B[m](L')=0\). In particular all these
restrictions are injective. On odd torsion restriction at any
finite step is injective by corestriction, since the degree is a
power of two. A class trivial over the union is already trivial at
some finite stage, as a point of the corresponding torsor uses only
finitely many coordinates.

For descent in the other direction, every Weil–Châtelet class is
killed by some positive integer \(m\), since a torsor has a point
over a finite extension and one can corestrict. Lift it by Kummer
to a cocycle with coefficients in \(B[m]\). This cocycle on the
closed absolute subgroup factors through its image in a finite
Galois quotient of the ground field that also records the coefficient
action. The decreasing images for the finite stages stabilise there
at the image of the intersection, by compactness. Inflate the same
cocycle at such a stage.

A finite-level class has only finitely many nonzero localisations.
Outside the places dividing \(m\), infinite places, bad places and
those ramified in the finite quotient, the Kummer representative
is unramified. At good places prime to \(m\) the Kummer condition
is exactly unramified. Indeed division of integral points is étale,
and both groups have size
\(\#\widetilde B(k)[m]\) by reduction and the Frobenius coinvariants
of \(B[m]\), with \(k\) the residue field.

If the class is locally trivial over the union, choose one prolongation
of each exceptional place. Its completion stabilises as above. At that
stage the obstruction is killed at **every** place above the given
one by Galois conjugacy. Take a common finite stage for these finitely
many requirements. This proves surjectivity in (1). It avoids commuting
a direct limit with an unrestricted product of local groups. For
the primary comparison take \(m\) a power of two throughout.

### Halves and the number of summands

If \(U\) is infinite and \(T\le U\) finite dimensional, take \(u\in U\)
whose last nonzero bit is beyond the supports of \(v,T\). In
\(v+T+\langle u\rangle\) the chosen cut has \(v+T\) as its zero half.
The [direct sum at the cut](HECKE_INTEGRAL_SELMER_TOWER.md#why-the-cut-works)
therefore puts \(X_{v+T}\) inside twice the larger group. This proves
divisibility by (1), since odd integers act invertibly.

Write \(F_n=F_{W_n}\). At a full prefix of positive dimension \(n\)
only the block at \(n\) contributes to the binary dimension. Each
earlier block already has a ramified class in the lower field. Thus
\(X_{W_n}\ne0\) exactly when block \(n\) is nonempty. Injectivity
shows that from the first such block on, every block is nonempty.
For \(v+U\) choose \(r\) independent directions in \(U\) with strictly
increasing last indices beyond this threshold and the support of \(v\).
At the last cut every prime of that last block has different
ramification bits and the lower local image is at most the unramified
line. For \(r\ge2\) even one prime gives binary dimension at least
\(2^{r-1}\) by the integral count. This proves infinite binary dimension,
and (1) gives countability. If no block occurs, the cofinal prefix
groups all vanish.

For clarity, lift each element of a basis of \(X_A[2]\) along an
infinite chain of halves. The resulting Prüfer groups are independent
by testing the elements of order two. Their sum exhausts the group
by induction on the order, lifting the double and subtracting.
This proves (2) as an abstract group.

Any nonzero target, including the initial one, forces a nonempty
block by injection. If all targets vanish, one may start with a
single split prime at bit one. Take the two coordinates with
invertible exchange matrix, so the active vertex kernel is zero.
The inactive vertex is zero too, the required intersection vanishes,
and the first quadratic group is \(C_2^2\). Continue by
[adding blocks](HECKE_INTEGRAL_SELMER_TOWER.md#adding-one-block).
Here all vertex Selmer groups vanish before the higher pairing step,
so that step is unnecessary. Alternatively, using only fresh
three-cycle primes, square at all protected and earlier support
places, keeps the zero Selmer group on every character and gives
the zero case. This distinguishes existence from a claim about
every choice of tower. \(\square\)

### A curve with no new points

Take \(E=[1,-1,1,-9,-8]\) over \(\mathbb Q\). The
[431 calculation](HECKE_SELMER_SPECTRUM.md#eight-dimensions-from-six-cubic-classes)
gives zero initial two-Selmer and the irreducible two-division cubic
with nonsquare discriminant. Protect the real place and \(2,431,3,11\).
The resulting field is totally real. The discriminant in \(y\) is
\(4x^3-3x^2-34x-31\). It is always \(2\bmod 3\), and modulo 11 it
is a nonzero square exactly at \(x=2,3,5,6,9\), with no zeros.
Thus the two good reductions have orders 1 and 11. Reduction at 3
leaves only possible 3-primary torsion, and reduction at 11 rules
that out. In the nonempty construction just given,
\[
 E(F_\infty)=0,\qquad Y_w=0\quad(w\in W),\qquad
 M\simeq(\mathbb Q_2/\mathbb Z_2)^{(\mathbb N)} .
\]
In particular even simultaneous vanishing on **all** the rational
characters allows this phenomenon. The two small reduction counts
are by direct substitution. The initial Selmer certificate and its
[replay](hecke-slice-profiles/replay/check_selmer_spectrum.py)
concern the base curve. No enumeration of infinite fields is involved.

## Fixed classes and exact descent

**Theorem (Signed invariants and norms).**
For all affine \(A=v+U\) one has the intrinsic recovery formula
\[
                         \boxed{X_A=2(I_A).}                     \tag{3}
\]
For \(U\) finite dimensional put \(L=F_U,\ \Delta=G/H_U\). Let \(g_j\)
flip just root \(j\). For a block prime \(p\) let \(\Delta_p\) be
its decomposition group in \(\Delta\). There is an exact sequence,
with the action on the first two terms multiplied by \(\chi_v\),
\[
 0\longrightarrow X_A\longrightarrow I_A\longrightarrow
 \bigoplus_{\substack{p\text{ in block }j\\g_j\in H_U}}
       \mathbb F_2[\Delta/\Delta_p]^{\,2}\longrightarrow0.       \tag{4}
\]
In the sum \(\Delta_p\) is trivial or has order two according as
\(\ell_p|_U\) vanishes or not. In the nonzero tower, as groups,
\[
                I_A\simeq D X_A\oplus C_2^{(\mathbb N)},         \tag{5}
\]
where \(D\) doubles each cyclic order. No equivariant splitting is
asserted.

For \(A=v+U\subseteq C=v+T\) with \(\dim(T/U)<\infty\), restriction
is inclusion in \(M\), and the signed trace is
\[
 N_{C/A}x=\sum_{h\in H_U/H_T}\chi_v(h)h x,\qquad
                     N_{C/A}X_C=X_A.                            \tag{6}
\]
Use any representatives of the cosets. Thus even inside a single
finite ambient group **every** subfield image is the image of a
norm operator, including the subfields missed by the chosen cuts.

### Local kernels

By global restriction on Weil–Châtelet classes proved above,
\(I_A\) for finite \(U\) corresponds to the classes over \(L\) whose
localisations die in the tower. We compute each local kernel.
The protected places split. At a three-cycle prime the binary local
cohomology vanishes, also after residue degree two, since Frobenius
still has no fixed vectors on \(V\). This follows from unramified
cohomology and the tame inertia term, on which the mod-two
cyclotomic character is trivial. Hence local primary Weil–Châtelet
cohomology vanishes by Kummer. Good unramified steps on a good
curve give zero kernel by the unchanged inertia test above.

At a block prime \(p\) the full inertia is \(\langle g_j\rangle\).
If \(g_j\notin H_U\), the lower field already ramifies. All base
squareclasses become unramified there, so \(B\) has good reduction
and the remaining extension is unramified. Otherwise a completion
\(k\) of \(L\) above \(p\) is unramified over \(K_p\). Its extension
\(k'/k\) to the top is ramified quadratic or biquadratic with
ramification index two, and \(V\) is trivial locally. We claim the
kernel is precisely \(H^1(k,B)[2]\).

First it is killed by two. For good \(B\), pass first to the maximal
unramified subextension of \(k'/k\), where restriction is injective,
then apply restriction and corestriction at degree two. For ramified
\(B\), the kernel is \(H^1(\operatorname{Gal}(k'/k),B(k'))\).
Identify the points with \(E(k')\) with twisted action. Reduction
induces an isomorphism on this cohomology since the formal group is
uniquely two-divisible. Inertia has a central element \(s\) acting
by \(-1\) on the twisted reduction group. For every cocycle \(c\),
commuting \(s\) and \(t\) gives \(2c(t)=(1-t)c(s)\), a coboundary.
This also covers the biquadratic case where the degree bound alone
would give only four.

Conversely every binary class dies. Its lift in \(H^1(k,V)\)
restricts to an unramified class because the tame inertia index is
two. Upstairs \(B\) becomes the good curve \(E\). The local quotient
by the Kummer plane has dimension two, since \(H^1(k,V)\) has
dimension four and the Kummer image has dimension two (at odd
residue characteristic the point quotient modulo two has size
\(\#B(k)[2]\)). The decomposition group acts trivially on this
quotient. Indeed \(V\) is trivial over \(K_p\), and
\(k^\times/k^{\times2}\) has a uniformiser from \(K_p\) and a unique
nonsquare unit class. Permuting places gives exactly (4)'s summands.

### Realising the local classes

Here is a dimension argument using the cut, which also proves
surjectivity without assuming finiteness at any odd prime. Given
a finite list of contributing places of \(L\), enlarge it to a
finite set \(P\) including the contributing places for a fresh cut
\(v+U+\langle e_j\rangle\) beyond the support of \(v,U\).
At that cut every place where the two lower conditions differ is
in \(P\). The subgroup of \(\operatorname{Sel}_2(B/L)\) zero at
\(P\) is zero, since it is in the intersection of the two lower
binary groups. Put \(s=\dim X_A[2]\).

Relaxing exactly \(P\) gives a binary space of dimension \(2|P|\)
by the [localisation Lagrangian argument](HECKE_INTEGRAL_SELMER_TOWER.md#why-the-cut-works).
Indeed its localisation is Lagrangian in dimension \(4|P|\), with
the strict kernel just proved zero. Its image in the sum of local
Weil–Châtelet quotients has codimension \(s\), since the kernel
there is precisely \(X_A[2]\).

For any \(y\in X_A\) take a half \(z\) in the fresh upper group.
Writing \(\tau\) for the new involution, the other component of
\(2z\) is \((1-\tau)z=0\) by the cut formula, using \(B\) as the
positive curve. Thus \(z\) descends to a global Weil–Châtelet
class over \(L\) with double \(y\). Its localisations are supported
in \(P\). In fact at this quadratic step outside the differing
planes there is only splitting, a good unramified step, or zero
local cohomology. The localisation of this half modulo the preceding
binary image defines a map from \(X_A/2X_A\). Choices differ by
binary classes, and a double in \(X_A\) admits a locally trivial
half. Conversely a zero image lets us subtract a binary class to
get a locally trivial half. This map is therefore injective, hence
onto by dimension \(s\). Every tuple on \(P\) occurs. Taking zeros
at the added places proves (4), as global localisations have finite
support.

### Recovery and transfer

The binary local kernels give \(2I_A\subset X_A\) for finite \(U\).
The fresh invariant halves give the reverse inclusion. Since every
sufficiently late block contributes to (4) in the nonzero case,
lifting a cyclic basis of \(X_A\) and completing its bottom vectors
to a basis of \(I_A[2]\) gives (5). In particular taking invariants
and doubling do not commute.

For infinite \(U\), any \(x\in I_A\) lies in a prefix \(X_{W_n}\)
with \(v\in W_n\). The image of \(H_U\) on that prefix is the
annihilator of \(U\cap W_n\), since a functional on \(W_n\) killing
that intersection extends to one killing \(U\). Thus
\(x\in I_{v+(U\cap W_n)}\) and \(2x\in X_A\) by the finite result.
The reverse inclusion follows from divisibility. In fact \(X_A\)
is then the maximal divisible subgroup of \(I_A\).

For (6) first take \(T\) finite dimensional. Use the ordinary trace on \(B\) over \(F_T/F_U\).
Restricting it back up gives the sum of conjugates, which in the
chosen identification gives the displayed signs. The summands are
independent of representatives because \(X_C\subset I_C\).
Trace is onto by adjunction to injective restriction under the
finite perfect Cassels–Tate pairings, as in the
[proof of the cut](HECKE_INTEGRAL_SELMER_TOWER.md#why-the-cut-works).
In particular trace after restriction is multiplication by the
relative degree. More generally, choose a finite dimensional
complement \(J\) to \(U\) in \(T\). Exhaust \(U\) by finite spaces
\(U_0\) and pair them with \(U_0+J\). The relative Galois groups
are all the dual of \(J\), so the sums in (6) agree under inclusion.
Passing to the union proves the assertion at finite relative degree.

No trace from \(M\) onto a nonzero finite group
is possible, since every such homomorphism vanishes by divisibility.
Instead the same adjunction identifies the compact dual as
\[
          M^\vee \simeq \varprojlim_{\mathrm{tr}} X_{W_n}
                  \simeq \prod_{\mathbb N}\mathbb Z_2
                  \quad\text{in the nonzero case},
\]
the first isomorphism equivariant and the second only topological
and additive. This dual is not finitely generated over
\(\mathbb Z_2[[G]]\), since its coinvariants modulo two are dual
to the infinite \((M[2])^G\) by (5). \(\square\)

## A presentation of the full action

There are two different input questions. For a given tower, the
following gives the integral module, including the extension data in
its action. It uses finite arithmetic of the chosen radicands.
Determining the same matrices from just the binary graph over \(K\)
and the marked vertex groups remains a stronger question.

**Theorem (Prefix modules and simultaneous maps).**
With the coordinate characters fixed, a complete isomorphism
invariant of the discrete \(G\)-module \(M\) is the sequence of
isomorphism types of the finite
\(\mathbb Z_2[G/H_{W_n}]\)-modules \(X_{W_n}\). No transition maps
are required as additional invariants. The recursion below presents
these modules from the curve, finite prefixes of the radicands and
the finite orders in the integral theorem. At each cut, after the
child generators have been represented, only binary affine equations
for their halves and binary linear algebra are needed given the
finite Galois and local Kummer data specified below. It gives all
signed restrictions and traces simultaneously.

Indeed (3) extracts the prefix modules from \(M\). Conversely an
isomorphism of two prefix modules at any one height carries every
lower affine image to its counterpart by (6) and respects all
traces. Given isomorphic modules at arbitrarily large heights,
restrict the isomorphisms to lower prefixes this way. At any fixed
height the set of possible isomorphisms is finite. Successively
retain an infinite subsequence agreeing at each height and take
the compatible diagonal. Its union is the required \(G\)-isomorphism.
Each element is in a finite prefix, so continuity for the discrete
topology is automatic.

### How much the action can vary

In fact the very same targets admit continuum many nonisomorphic
actions, even allowing a continuous relabelling of \(G\). Write
\(m_j\) for the number of split primes in block \(j\). For any
\(0\ne u\in W\) the quadratic case of the local count gives
\[
 \tfrac12\dim_{\mathbb F_2}\bigl(2(M^{\ker\chi_u})\bigr)[2]
                          =\sum_{j:u_j=1}m_j .
\]
Indeed the edge from \(0\) to \(u\) counts exactly the changed
ramification bits. The set of these values is intrinsic, since
the open subgroups of index two are permuted by relabelling.

At the end of the binary construction of block \(j\), before
selecting primes, append any number of isolated exchange pairs of
label zero. Each gives one split prime. On a vertex its input is
either deleted or forced to zero by the invertible pair. At a cut
varying bit \(j\) the inactive half forces zero there, and at a
cut with constant bit one the condition is the same invertible
one on both halves. Thus separation, vertex markings and the
prescription step persist. Include these inputs as old coordinates
when constructing the next block.

At each node of a binary tree of choices take two different
possible totals \(m_j>\sum_{i<j}m_i\). Along each branch the set of
nonempty finite subset sums recovers the sequence. Its least element
is \(m_1\) and its least element not representable with the first
\(j\) weights is \(m_{j+1}\). Distinct branches therefore give
different actions. This also works for the all-zero example.

### From the two children to one action matrix

Compute the prefix \(W_n\) by the tree of cuts in the integral
theorem. At a node \(v+W_i\), take \(v\) supported above \(i\),
and use the ordinary action on the curve \(B=E^{d(v)}\). Let
\(L=F_{i-1}\), \(L'=F_i\), \(\tau\) flip root \(i\), and set
\(B_0=B,\ B_1=B^{d_i}\). The child groups \(Y_b=X_{v+be_i+W_{i-1}}\)
are represented on \(B_b/L\) with their ordinary actions. Denote the
parent group by \(Z\).

1. Let \(P\) be the places of \(L\) where the two binary Kummer
   conditions differ. Compute \(R\subset H^1(L,V)\) by relaxing
   precisely \(P\) and keeping the common conditions elsewhere.
   By the [binary descent at the cut](HECKE_INTEGRAL_SELMER_TOWER.md#why-the-cut-works),
   restriction identifies \(R=Z[2]\). Use the ordinary conjugation
   action on this space. Both \(Y_b[2]\) are already subspaces of
   \(R\) with zero intersection.
2. For each cyclic generator \(y_j\) of order \(2^{a_j}\) in child
   \(b\), choose a Weil–Châtelet class \(w_j\) for \(B_b/L\) with
   \(2w_j=y_j\) and zero localisations off \(P\). Existence follows
   from the invariant half argument, with \(B_b\) taken positive.
   Conversely any such choice restricts, after the twist
   identification, to a half \(z_j\in Z\). Indeed the localisations
   on \(P\) are binary, and the two transverse lower planes span
   the whole local cohomology and both restrict into the upper
   Kummer condition. These choices of \(w_j\) form a torsor under
   \(R\), since their differences are exactly the binary classes
   satisfying the conditions off \(P\).
3. Present \(Z\) by \(R\) and the \(z_j\), with relations
   \[
        2^{a_j}z_j=2^{a_j-1}y_j\in R,\qquad
                     y_j\longmapsto 2z_j .
   \]
   The arrow is the child inclusion. This presentation maps onto
   \(Z\) because its doubles exhaust \(2Z=Y_0\oplus Y_1\) and it
   contains \(Z[2]\). The relations bound its order by
   \(|R|\prod_j2^{a_j}=|Z|\). A cyclic basis is given by the \(z_j\)
   and a binary complement to the child bottom vectors in \(R\).
4. The involution \(\tau\) fixes \(R\) and acts on \(z_j\) by
   \((-1)^b\). Lift \(h\in\operatorname{Gal}(L/K)\) to the element
   fixing root \(i\). In the appropriate child write
   \(hy_j=\sum_k a_{kj}(h)y_k\), taking integral representatives
   and using only this child's generators. Then
   \[
   \begin{aligned}
      r_{hj}&=hw_j-\sum_k a_{kj}(h)w_k\ \in R,\\
      hz_j&=\sum_k a_{kj}(h)z_k+r_{hj}.
   \end{aligned}                                                 \tag{7}
   \]
   The first difference is binary by doubling and locally trivial
   off \(P\). The lift fixes the twisting root, so restriction gives
   the second line. Thus the binary correction in (7) retains the
   action on chosen halves. Merely lifting the child matrices as
   integers would omit this term.

The maps and group laws follow from the exhibited isomorphism to
\(Z\). Changing the halves translates generators by elements of \(R\).
For a compatible presentation choose each untwisted prefix once
and reuse it as the zero child of the next. Continue its cyclic
generators by their indicated halves. Each newly added generator
starts another Prüfer summand. Formula (7) at the finite stage of
any element specifies its action in this basis. For any finite list
of affine spaces, a prefix containing them all now gives one common
presentation by (6). In particular intersections of images are
computed in the same ambient group.

### Finite inputs for the corrections

We give details to ensure that (7) requires no unknown higher
restriction, trace or action matrices. For a prefix of height \(n\)
take
\[
 a=\max\bigl(1,n+\max_{w\in W_n}\log_2\exp Y_w\bigr),
 \qquad \exp 0=1,
\]
where here \(Y_w\) denotes the original vertex target. This bounds
the logarithmic orders needed at every node by the doubling
recursion. Let \(S\) contain infinity, two, the bad primes and
the supports of the first \(n\) radicands. Start with
\(Q_0=F_n K(E[2^a])\). For \(1\le t\le a\) let \(Q_t\) adjoin to
\(Q_{t-1}\) the square roots of all squareclasses of even valuation
outside the places over \(S\). These are finite Galois extensions
over \(K\). Indeed the squareclasses map by halving the outside
divisor to the two-torsion of the \(S\)-class group, with kernel
the \(S\)-units modulo squares, both finite. The construction is
stable under conjugation.

Use the multiplication table of \(\operatorname{Gal}(Q_a/K)\),
its subgroups for the layers, and its actions on the division
points with the stated twist signs. This suffices for **all** the
global cocycles used here. They are unramified outside \(S\) by
the local Kummer test. Over \(Q_0\) each cocycle is a homomorphism
to a group killed by \(2^a\). On passing from \(Q_{t-1}\) to \(Q_t\)
its image lies in twice its previous image, by applying all binary
characters of that image and quadratic Kummer theory. Thus it
vanishes on the absolute group of \(Q_a\). Inflation from this
finite quotient loses no cohomology classes, as the coefficients
factor through it.

At a place over \(S\) use the local Kummer subgroup at the current
precision \(2^d\), for the current curve and field. Concretely, take
representatives of the local points modulo \(2^d\), divide them by
\(2^d\) and compare their coboundaries with the restricted cocycle
modulo coboundaries of torsion points. The comparison can be done
on the local compositum of the chosen division fields and the
completion of \(Q_a\), enlarged to be Galois. The local point
quotient is finite. At a finite place a sufficiently small formal
subgroup is an additive ideal by the formal logarithm, so one can
work modulo its \(2^d\)-multiple, a subgroup of finite index by
compactness. At infinity use the component group.

At the vertices take cyclic bases at the target exponents by the
cocycle and local tests, using the odd global point groups.
Equivalently, test finite lists of representatives
of the given orders for independent bottom vectors and the correct
product of orders. Kummer and the vertex theorem guarantee success.
To pass up a cut, represent \(y_j\) by a cocycle \(c\) with values in
\(B_b[2^{a_j}]\). Seek \(f\) with \(2f=c\) pointwise in the next
division module. Any cohomological lift can be made pointwise by
subtracting a coboundary of a half of a torsion point. Choose
pointwise halves \(f_0\) arbitrarily. In \(f=f_0+u\) the unknown
values of \(u\) lie in \(V\), and the equations are
\[
 u(\sigma\delta)-u(\sigma)-\sigma u(\delta)
       = f_0(\sigma)+\sigma f_0(\delta)-f_0(\sigma\delta).
\]
The right side lies in \(V\). Local Kummer membership off \(P\) at
the places over \(S\) imposes affine binary conditions since the
allowed local cochains form a subgroup. This constructs \(w_j\).
Restrict the resulting cocycles to represent the parent generators.

For (7) take the differences at a common precision, using
\((hf)(\sigma)=h f(h^{-1}\sigma h)\) for any Galois lift of \(h\).
The double of the difference is a coboundary. Its defining torsion
point can be taken in the image of doubling, since modulo that image
it is invariant and \(V(L)=0\). Subtract the coboundary of a half
of this point from the difference. This leaves an actual \(V\)-valued
cocycle, uniquely determined in cohomology. Hence (7) is read in
the already calculated binary basis. These finite equations are a
presentation for each realised tower. Their size may grow rapidly.
No computation of general division fields is claimed here. \(\square\)

## Comparisons and scope

[Kurihara, Theorem 0.1 and Remark 0.2(2)](https://kurihara.math.keio.ac.jp/supersingular.pdf#page=2)
gives rank zero in every cyclotomic layer and a free
rank-one Iwasawa dual of primary Sha for odd supersingular \(p\),
under the unit, Tamagawa and surjectivity hypotheses there.
[Kurihara–Otsuki, Theorem 0.1](https://kurihara.math.keio.ac.jp/ssZ2%28KuriharaOtsuki%29.pdf#page=2)
obtain a free rank-one **Selmer** dual in the cyclotomic
\(\mathbb Z_2\)-extension for supersingular \(a_2=\pm2\) and both
unit conditions. Their positive finite layers have Selmer corank
one. Here the Galois group has exponent two, all finite layers
have rank zero and finite primary Sha, and the dual in the nonzero
case requires infinitely many generators.

For finite extensions of number fields the invariant order in
[González-Avilés, Theorem 4.4](https://arxiv.org/pdf/math/9804163#page=8)
uses full finiteness and hypotheses (A) and (B). The
[transposition-prime descent](HECKE_SHA_EXPONENT.md#the-extra-invariant-classes-and-the-order-in-every-degree)
includes a finite module calculation in a different family.
Here split block primes can have local degree four, and the new
invariant halves give both (3) and the dimension argument for (4).

The representation uses the actual finite Galois and local data.
Whether the graph and marked vertex groups alone determine every
higher restriction as in the
[biquadratic presentation](HECKE_INTEGRAL_SELMER_TOWER.md#restriction-maps-on-every-biquadratic-diagram)
is left open. The comparison (1) gives no size claim at odd primes.
The presentation does not classify the Cassels–Tate pairings. These are internal written
proofs, without an independent review or a priority claim.
