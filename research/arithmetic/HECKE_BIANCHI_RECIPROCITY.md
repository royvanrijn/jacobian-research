# The absolute marked comparison modulo four

**Theorem (All traces through length 28).**
Over \(F=\mathbb Q(\sqrt{-31})\) at level 431 the unique local
isomorphism of [the last line](HECKE_BIANCHI_CUBIC.md#the-one-remaining-line)
taking the trace at \(101_{38}\) to its Hecke value matches **every**
spherical trace away from \(2,431\). In particular
\[
 R/4R\simeq T/4T,\qquad \ell=28,\qquad
 \mathfrak o\subseteq 4L,\qquad \ell(\mathfrak o)\le 10
\]
with both quotient signs and both ordered ordinary roots, where
\(L=T_{\rm tors}\). In the [local row order](HECKE_BIANCHI_MARKS.md#linear-corrections-for-every-small-step)
the absolute defect vector of the good-trace class is
\[
                000\mid 00\mid 00\mid 000\mid 000.
\]
The other local isomorphism changes the fourteen trace readings by
\(2x^2\) times \(00000110000011\). Complex conjugation fixes both maps.

The key is to use different fields for the differences and the common
part of three coordinates. The differences reduce to one squareclass
over the sextic field. For the common part pass to a quartic extension
of \(F\) where the two first derivatives agree modulo two. Their
commutator then gives a scalar cup product. Two quadratic norm
identities integrate the carries, and fourteen degree-one primes of
this auxiliary field fix the relevant character by global class field
theory. This uses additional Hecke operators.

For context, [Hevesi, Theorem 1.4 and Remark 1.5](https://arxiv.org/pdf/2311.13514#page=6)
require another place above \(p\) of the real subfield and allow
enlarging the nilpotent ideal. Here the real subfield is \(\mathbb Q\).
The norm construction is related to
[Stevenhagen, Lemma 5.1](https://arxiv.org/pdf/1806.06250#page=9)
on the normal closure obtained by taking a square root of an element
of prescribed quadratic norm in characteristic different from two.
We give the cochains directly, including the twist of the fourth-root
exponent. No general local-global compatibility assertion at two or
reciprocity law for higher symbols is needed.

## Keeping the square modulo four

**Proof.** Use the [good-trace representation and local criterion](HECKE_BIANCHI_MARKS.md#the-full-image-and-the-local-tests).
It exists before testing the marks. By the
[cubic calculation](HECKE_BIANCHI_CUBIC.md) it suffices to evaluate it
on \(D_*\). There the dyadic minors already vanish. Use the same
notation and put
\[
 b_0=T_{2_0}-3,\quad s=x^2,\quad q=2s,\quad
 d_0=x+y+b_0,\quad t_x=x,\quad t_y=y-y^2,\quad t=t_x+t_y .
\]
In the free mod-four basis \(1,a,x,y,b_0,s\) we have
\[
 xy=sx=sy=0,\quad y^2=2d_0-s,\quad y^3=0,\quad
 t^2=2d_0,\quad t^3=0,\quad ax=2x,\quad ay=as=q,\quad ab_0=2x+3s .
\]
These are products in the [Smith table](hecke-slice-profiles/data/bianchi-marks/minus31.json)
under the displayed map to \(D_*\) in the cubic calculation.
Throughout remove the scalar
\((1+a)^{c}(1+2a\chi_{-2})\), \(c=\chi_{-1}\), from the
representation and the traces. We use **binary** characters and
write \(p(g)\) for the sign bit of the root permutation.

Use the halves, \(j=e_4(P,Q),M,N_i,D_i\) and
[formula (17)](HECKE_BIANCHI_MARKS.md#the-lifts-and-their-determinant).
For \(d=u,v\) write \(W_i^4=-d_i\), using \(d_i\) here for conjugates,
\(U_i=W_i^2/j\) for \(u\) and \(V_i=W_i^2/j\) for \(v\), with products
\(1,31\). Let \(k_i\) be the exponents on these \(W_i\), \(a_i=k_i\bmod2\),
\(e_i=a_i+c\), and \(f_i\) the auxiliary bits of (17), always indexed by
destination. Here \(a_i\) denotes the low bit of the exponent. Put
\[
 \Theta_x=\theta_{2u},\quad\Theta_y=\theta_{-w},\quad
 L_d=\sum k_iN_i,\quad E_d=\sum f_i I+\Theta_d,\quad
 X=L_u+2E_u,\quad Y=L_v+2E_v
\]
where the subscripts \(x,u\) and \(y,v\) correspond. Write \(K_d=L_d\bmod2\).
Let \(B_d^+\) denote the quadratic matrix in the
[binary formula](HECKE_BIANCHI_CUBIC.md#a-third-order-binary-lift)
with \(\iota=1\) for **both** variables. Substituting \(t_y\) for
\(y\) absorbs the extra \(K_v\) since \(y^3=0\). Put \(h=\chi_{\pi\delta}\).

### Three differences

Write \(S_0=\sum N_i\). Then \(S_0\bmod2=I\) and
\[
 M(g)S_0M(g)^{-1}=(-1)^{p(g)}S_0.
\]
Indeed the extra signs on the offsets in (17) sum to
\(\chi_{431}=c+p\), since \((4\prod D_i)^2=431\).
Define
\[
 P_d=(I+2t_d E_d)\prod_{i=1}^3(I+t_d k_i N_i),\qquad
 C_d=\sum_{i<j}k_i k_jN_iN_j .
\]
These factors have determinant one. In the eight binary cases
\(a_1,a_2,a_3\) the matrix \(B_d^+-C_d\bmod2\) is scalar.
Indeed \(c=\sum a_i\bmod2\), and with the quaternion sign removed
the scalar bits in lexicographic order are 01111011 by substituting
\(V=\sum(a_i+c)\bar N_i\) in
\(([V\ne0]+c)m_1m_2+cV+K_d-C_d\).
Write the two scalar differences, including the sign and adding \(h\)
on the second, as \(b_x,b_y\).

After alignment modulo \(q\) the actual untwisted representation has form
\[
 P_uP_v (I+2d_0 b_y I)
             (I+s\textstyle\sum_i z_i N_i)M,                 \tag{1}
\]
where \(z_i\bmod2=b_x+b_y\). Indeed this is the known lower class,
all indicated factors before \(M\) have determinant one, and the
freedom at \(q\) is precisely a traceless binary matrix. Put
\[
 \begin{split}
 R_i(g)={}&(z_j-z_k)/2\\
   &+\sum_{d=u,v}\left(
     \lfloor k_i/2\rfloor+f_j+f_k+
                 a_i\sum_{l<i}a_l\right)\pmod2,\qquad
              \{i,j,k\}=\{1,2,3\}.                           \tag{2}
 \end{split}
\]
Then \(R\) is a permutation cocycle and \(\sum R_i=c\).

Here are details of the carries. Transport the second argument of
a product by the permutation of the first, using primes to denote
transported bits. For a traceless coefficient with all three
coordinates equal modulo two, taking half the difference of the
other two coordinates is equivariant. Indeed the scalar sum \(S_0\)
is carried to its positive or negative, and the even remainder is
permuted. In collecting the ordered product, interchanging two
indices \(l,m\) contributes their exponent product times
\([N_l,N_m]\) to the quadratic coefficient. Its three half-differences
are one on the pair and zero off it. This follows directly from
\(N_1=E_{12},N_2=-E_{21},N_3=N_1+N_2+\operatorname{diag}(-1,1)\).
The contributions from the two variables add modulo two, since
\(t_y^2=2d_0-s\). The part at \(2d_0\) is accounted for by the
binary scalar \(b_y\).

Thus the cross terms at index \(i\) are
\(\sum_{l>i}a_l a_i'+\sum_{l<i}a_i a_l'\).
Restoring the order of the transported factors also counts
\(a_i'a_l'\) on each reversed pair containing \(i\).
The coboundary of \(a_i\sum_{l<i}a_l\) removes these reversals
and changes the cross terms to \(\sum_{l\ne i}a_l a_i'\).
This is exactly the carry of the high bit for
\(k_i+(-1)^c k_i'\).
Finally let \(d_l^*\) denote the sign on the offset transported
to \(l\) by the **first** argument. Factoring its extra scalar
\(2t_d d_l^*a_l'I\) out of an elementary factor in (17)
leaves the extra \(2t_d^2 d_l^*a_l' N_l\).
The two terms with \(l\ne i\) are precisely the coboundary of
\(f_j+f_k\). The factors \(2t_d E_d\) obtained in this collection
commute with the linear factors modulo scalar quadratic terms,
since binary traceless matrices have scalar commutator.
This proves the cocycle identity. Summing (2) gives the sum of
the high bits of the two totals \(\sum k_i\), including the carries
within each total. Both totals have parity \(c\), and the ratio of
the two products of fourth roots squares to \(31\) or its inverse.
Thus their high-bit difference is \(\chi_{31}=c\) over \(F\).

The calculation may use local frames. More explicitly, changes of
radicals with fixed \(j\) have the same multiplication rules, with
even total exponent parity for each variable. The ordered linear
factors give the changes of frame in (17), and the binary quadratic
frame of the cubic calculation supplies the common parity of the
\(z_i\). The remaining frame coefficient at \(q\) can be arbitrary
with the required determinant. Changes of halves use the same
offset rule. If \(j\) changes sign, the fourth-root exponent
coordinate is reversed and the square roots \(W_i^2/j\) are
renormalised to the same products. Equivalently compare the
two frames by the matrix of the basis change, using \(c\) equal
to its determinant bit and \(\sum a_i=c\) in each triple. The
calculation above is a composition identity for these transitions
as well. Hence (2) changes by a permutation coboundary, with
relabelling. In particular its fixed-index values and its orbit
sums are independent of these choices. One can also fix \(j\)
throughout by choosing the local embedding of the cyclotomic field
to agree with the pairing. All the classes here are unramified
outside \(2,31,431\) by the support and unit arguments of (17)
and the cubic calculation.

### The transpositions

At a transposition order the fixed root first. The \(s\)-coordinate
of the untwisted trace is the trace against \(M\) of
\[
 C_u+2E_uK_u-C_v-2E_vK_v+Y+
 (b_x+b_y)S_0+2N_2\left(R_1+
     \sum_{d=u,v}(\lfloor k_1/2\rfloor+f_2+f_3)\right).       \tag{3}
\]
Indeed \(\bar N_1\) contributes zero and the other two each
contribute one. The term \(Y\) comes from \(-y^2Y\). The
[checker](hecke-slice-profiles/replay/check_bianchi_reciprocity.py)
evaluates (3) by arithmetic Frobenius on the halves and radicals,
using the quaternion equations of the cubic calculation. For
\(7_3,7_5,47_{22},47_{26},67_{31},67_{37},71_{27},101_{38},101_{64}\)
the required \(R_1\)'s are
\[
                         010110010 .
\]
At 31 use the lift fixing a fourth root of \(-31\). On the exchanged
orbit divide \(-v\) by \(-31\) as in (17), so the new product of
the \(V_i\) is \(-1\). The two exchanged \(f\)-bits for \(v\) sum
to **one** since \(9r^2+4r-19\) is a nonsquare in the degree-two
residue field. The unit part of \(-w\) there is square. The
coefficient of \(b_x+b_y\) in (3) is zero at 31. The required
\(R_1\) there is zero.

Now \(R^0=R+c(1,1,1)\) has sum zero. On a transposition its exchanged-orbit sum
is its fixed-index bit, and its three-cycle sum is zero.
[Shapiro and the rank-thirteen matrix](HECKE_BIANCHI_MARKS.md#linear-corrections-for-every-small-step)
therefore give the following local values **of this cocycle**:
\[
                  011\mid10\mid01\mid000\mid000.             \tag{4}
\]
In particular its exchanged reading at 31 is one, as needed
after restoring \(c\). On tame inertia at 431 use the paired
radicals of (17), with \(W_i^2\) reducing to \(366,367\) for
the two variables on the double root. The \(k_i,f_i\) vanish,
the remaining linear corrections are upper unipotent, and
\(b_x+b_y=e\) for \(e=[o=206\bmod431]\) as also computed below.
Thus the trace minus two in units of \(q\) is \(e+R_1=0\),
using \(\operatorname{tr}(S_0 M)=-2\) on this generator.
This already gives the two tame traces.

## A scalar primitive over the quartic extension

Put \(Z_i=U_iV_i,\ T_0=\sum Z_i,\ H=F(T_0),\ J=H(r)\).
Writing \(d=uv\), the equations are
\[
 T_0^4-30T_0^2-248T_0-1883=0,\qquad
 Z=\frac{T_0^2+2d-15}{2T_0+62/d},\qquad Z^2=d.
\]
Indeed \(\sum d_i=15,\prod Z_i=31\), so
\((T_0-Z_i)^2=15-d_i+62/Z_i\). The field degrees over
\(\mathbb Q\) are 8 and 24, checked by composita. On \(G_H\)
the two even sign patterns are identical. In particular
\(K_u=K_v=K\) and
\[
 B=(Y-X)/2\bmod2,\qquad
 \operatorname{tr}(B(g)\,{}^gK(g'))=
                    \sum_i l_i(g)\,{}^ge_i(g') .
\]
Here \(l_i\) are the permutation bits for \(\ell=-2Zw\) over \(J\).
Take the square roots using \(W_{v,i}/W_{u,i}\) times the two
correction roots for \(2u,-w\). This gives \(B=\theta_\ell\)
up to a scalar. The trace pairing on the \(\bar N_i\) has zeros
on the diagonal and ones off it, and \(\sum a_i=c\), giving
the asserted pairing.

Put
\[
 \gamma=1+\operatorname{Tr}_{J/H}
            \left(\frac{453r^2+619r+838}{31} Z\right),\qquad
 D=\gamma\pi\delta,\qquad d_*=\chi_D .
\]
Then \(b_x+b_y=d_*\). Indeed the ratio of the two rotations
of the cubic construction is the matrix \(\Omega\) of
[the simultaneous binary lift](HECKE_BIANCHI_MARKS.md#a-simultaneous-lift-for-the-two-cubic-classes).
On taking the ratio of the quaternions the common right factor
cancels. The remaining axis acts by conjugation because the
two patterns agree. It preserves the scalar coordinate
\(\sqrt\gamma/2\), so the sum of the two sign bits is
\(\chi_\gamma\). The extra \(h\) gives the formula. In particular \(D\) is a
scalar radicand in \(H\), even though the factors defining
\(\Omega\) use the individual roots.

### Two norms and their signs

Use the [exact certificate](hecke-slice-profiles/data/bianchi-marks/reciprocity.json)
for
\[
       A^2-431 B_0^2=D\quad(H),\qquad
       C^2-u E^2=\ell\quad(J).                                \tag{5}
\]
The two lists start with the two pairs in order. The first list
continues with fifteen \(S\)-units of \(H\), \(S\) above
\(2,31,431\). Each row is a common denominator followed by
numerators on \(T_0^i o^j r^k\), \(0\le i<4,\ 0\le j<2\),
\(k=0\) or \(0\le k<3\) respectively, \(i\) varying fastest.
One way to find the second norm is to put \(J_0=F(r,Z)\),
\(b=15-Z^2+62/Z\). Multiply norms from adjoining \(\sqrt u\)
and \(\sqrt{ub}\) to \(J_0\), using \(\sqrt b=T_0-Z\) over \(J\).
Search the two groups of \(S\)-units modulo squares by their
residue bits and absorb the square remainder. Only the exact
identities and support checks are used.

Let \(s_0=4\prod D_i,\ s_0^2=431,\ b=\chi_{431}\).
Take \(Q^4=D,\ L_0^2=A+B_0s_0\) and let \(k_*\) be the exponent
of \(j\) on \(Q\). Define \(f_*\) by
\[
 gL_0=(-1)^{f_*}
       \begin{cases}L_0&b=0,\\ Q^2/L_0&b=1.\end{cases}
\]
Similarly use the roots of \(C_i+E_i U_i\), with replacement
\(\sqrt{\ell_i}/\sqrt{C_i+E_i U_i}\) at a destination with
\(e_i=1\). Write \(F_0\) for the sum of their sign bits.
The required primitive is
\[
             n=k_*+2(f_*+b d_*+F_0)\pmod4 .                  \tag{6}
\]
In fact \(f_*\) has binary coboundary \(d_*\cup b\), so adding
\(b d_*\) reverses the order. The coboundary of \(F_0\) is the
sum of \(l_i\cup e_i\) with transport. Both assertions follow
by applying two substitutions, as in (17). The exponent \(k_*\)
composes with multiplier \((-1)^c\), whereas \(S_0\) transforms
by \((-1)^p\). Since \(b=c+p\), this gives exactly
\[
 n(gg')=n(g)+(-1)^{p(g)}n(g')+
                   2\operatorname{tr}(B(g)\,{}^gK(g')) .
\]

Consequently the following is a reference representation on \(G_H\):
\[
 (I+tX+t^2 B_u^+)
 (I+2t_y B)
 (I+2d_0 d_* I)
 (I+s n S_0) M .                                             \tag{7}
\]
The first factor before \(M\) is a cocycle by the binary
quadratic calculation since \(2t^2=t^3=0\). The second is
a cocycle since \(B\) is one. Commuting the second past the
transported first introduces exactly the scalar trace pairing
times \(q\), cancelled by (6). The last two factors do not
interact with the others and all determinants before \(M\)
are one. Modulo \(q\), \(2d_0+s=y^2\), which verifies agreement
with the lower representation. The reference is unramified
outside \(S\). In (5) all coefficients are integral there and
the norms are units except possibly \(D\) above 26959.
At the two exceptional primes the valuations of \((D,A,B_0)\)
are \((2,1,1)\). Both conjugate factors have valuation one.
On inertia the fourth-root exponent two cancels twice the
sign bit one in (6). This checks support even at the extra
prime in the trace-form formula.

Write the actual representation as (7) multiplied on the left
by \(I+q\sum_i P_i\bar N_i\), where \(P_i\) are now correction
bits. Let \(\psi=\sum P_i\). It is an \(S\)-unramified character
of \(H\). To recover the other two dimensions put
\(\mu_i=(k_{v,i}-k_{u,i})/2\bmod2,\ f_i^\Delta=f_{v,i}+f_{u,i}\).
Then
\[
 P_i+\psi=R_i+\mu_i+f_j^\Delta+f_k^\Delta .                    \tag{8}
\]
Indeed \(P_i+\psi=P_j+P_k\). Compare the \(s\) coefficients in
(1) and (7), cancelling \(Y\) on both sides. Apart from multiples
of \(S_0\), the difference divided by two is scalar modulo two
after removing the \(z_i\)-term. To see it, the ordered products
give \(\sum_{i<j}(\mu_i a_j+a_i \mu_j)\bar N_i\bar N_j\).
The remaining products modulo scalars give
\(K\sum \mu_i\bar N_i\), since \(E_u+E_v\) commutes with \(K\)
modulo scalars. These cancel by \(\bar N_i^2=0\) and scalar
commutators. Now use (2), where the two ordering terms cancel.

## Global determination of the scalar character

The fourteen further readings used here are at
\[
 5_2,5_4,19_{14},19_6,59_{49},59_{11},97_{78},97_{20},
 149_{39},149_{111},163_{68},163_{96},173_{42},283_{48}.
\]
Each has a unique degree-one continuation to \(H\). Frobenius
cycles the three roots, and has exactly one fixed choice among
the four sign triples of product 31 on the \(Z_i\). In (7)
choose both \(U,V\) cyclically with their prescribed products.
Then \(K=cI\), and \(F_0\) is the nonsquare bit of \(C+E\sqrt u\)
on the degree-three orbit. These choices can be made with the
**same global** character. Indeed the action on the roots over
\(H\) is \(S_3\) by the cubic degree and the nonsquare
discriminant \(-431\) (use a prime of ramification index one above
431). On adjoining the roots the group of sign changes of the
\(U_i\) is the full even plane. It is permutation stable, and
nonzero because \(u\) is nonsquare on a ramified cubic orbit at
431 with residue \(85\), while \(u/(-431)\) has odd valuation
at a simple prime of \(J\) there. Thus \(u\) is nonsquare even
over \(J(\sqrt{-431})\). Conjugating a three-cycle by this plane
kills its even sign pattern. This gives the indicated cyclic
choices without changing \(\psi\).

For clarity, the trace of (7) at these primes is independent of
the remaining auxiliary choices. With \(X_M=\operatorname{tr}(XM)\)
and \(Y_M=\operatorname{tr}(YM)\), its \(s\)-coordinate is
\[
         Y_M-c(Y_M-X_M)+n\operatorname{tr}(S_0M).             \tag{9}
\]
The first two derivatives are frame independent by (17).
Changing a half basis has determinant bit \(c_0\) and changes
the product of offsets by a sign \(b_0'\). The transported
\(S_0\) gains sign \(c_0+b_0'\), while the exponent in (6)
is negated for \(c_0=1\) and \(f_*\) changes by \(b_0'd_*\)
on interchanging the two norm factors. These changes cancel.
Changing \(Q\) by \(j\) changes \(n\) by \(2p\), zero here.
The correction to (9) is exactly \(2\psi\) because the
three-cycle trace sums the three permutation coordinates.
Thus the same calculation calibrates (7) even when a frame is
first fixed to suit one particular local test.

The replay rebuilds these Hecke operators from symbols. Removing
the scalar before (1) is important: multiplication by \(1+a\)
adds \(2y_{\rm coeff}+3(b_0)_{\rm coeff}+2s_{\rm coeff}\)
to the last coordinate. Subtracting (9) and dividing by two
gives
\[
       \psi:\quad 01001100101100 .
\]
The reading matrix on the fifteen supplied units has rank 14.
The \(S\)-class group is trivial by certified class group
calculation, with eleven primes in \(S\). Thus the entire space
of quadratic characters unramified outside \(S\) has dimension
\(3+1+11=15\) by Kummer theory and the unit theorem. The kernel
is exactly the line of \(-431\), which vanishes on rotations.
One solution is the character of the product \(\xi\) with exponents
\[
                      000101111110011 .
\]
Here are the dual test rows in rotation order. They give a direct
reciprocity calculation of the five remaining scalar readings. The
last column is the dot product with \(01001100101100\).

| Local evaluation | Rotation row | Bit |
|---|---|---|
| Inertia at 31 | 10010101110111 | 1 |
| Frobenius at \(431_{206}\) | 10001011011011 | 0 |
| Frobenius at \(431_{226}\) | 10111000101011 | 1 |
| Over 5, even \(o\) | 11001111010000 | 1 |
| Over 5, odd \(o\) | 11001111100000 | 0 |

For the last two rows use the linear extension specified below.
Write \(L_{\rm rot}\) for the rotation matrix on the fifteen units
and \(L_{\rm exc}\) for their local readings at these five elements.
The displayed matrix \(D_{\rm test}\) satisfies
\(D_{\rm test}L_{\rm rot}=L_{\rm exc}\).
In local reciprocity terms each row pairs the exceptional argument
and the indicated uniformisers at the rotation primes against
quadratic squareclasses. The product of the local signs is one on
the fifteen units by this matrix identity, and on \(-431\) since
every argument here has even permutation. This proves the relation
on the entire global space by the rank calculation. Even if the
units span only a complement to the sign line, adjoining that line
suffices. Thus one may evaluate \(\psi\) without selecting \(\xi\).
We check both calculations.

## The absolute local values

**Inertia at 31.** This fixes the roots and lies in \(G_H\).
The \(V_i\) have integral valuations over \(F\) since the original
\(v_i\) have even valuation. In the simple-first order
\(\mu=(0,1,1)\) and the auxiliary inertia bits vanish. Thus
(4) and (8) give \(P_i=\psi\) for each \(i\). Both \(X,Y\)
vanish by the cancellation with \(-w\) in (17). Also \(B_u^+=0\).
The unique prime in \(H\) has residue degree four. There
\(D\) is a unit and \(A,B_0\) have valuation \(-1\), so
\(f_*=1\) because the valuations of the conjugate factors are \(-1,1\).
Over this prime the triples of valuations of \((\ell,C,E)\)
in \(J\) are
\((0,0,0),(2,1,1),(2,1,1)\).
The valuations of \(C+E\sqrt u\) therefore sum to an even
number and \(F_0=0\). Only the last unit has odd valuation,
so \(\psi=1\), cancelling \(n=2\). This gives trivial inertia,
and (3)–(4) give the prescribed trace at 31.

**At the two level primes.** Use the [Tate basis and Frobenius](HECKE_BIANCHI_MARKS.md#coinvariants-at-431)
with the simple root first. On the double root take the paired
values \(jU=366,\ jV=367\) in the residue field, as above.
The simple values of \(U,V\) reduce to \(1/85,31/214\).
Thus \(Z_1\) reduces to \(31/(85\cdot214)\) and
\(T_0=Z_1+\sqrt{15-Z_1^2+62/Z_1}\) reduces to 413,
taking the second summand to reduce to \(-2\cdot366\cdot367\).
This gives a degree-one place where the whole local group is in
\(G_H\). Here \(D\) has valuation \(e\), giving the inertia
parity used in (3).

For Frobenius \(\Phi\) we have \(p=0,b=1\).
In (6) the contribution before \(2F_0\) is zero.
Indeed put \(v_0=L_0/Q\). It is a unit since the conjugate
norm factors have equal valuation. Then
\[
 j^{k_*+2(f_*+b d_*)}=\Phi(v_0)v_0
    \equiv v_0^{432}
    =\left(\frac{A+B_0s_0}{A-B_0s_0}\right)^{108}
    \equiv 1 .
\]
The two summands in each factor have distinct valuations when
nonzero, so the ratio reduces to \(1\) or \(-1\). This also
gives \(d_*(\Phi)=0\).
The two ramified terms in \(F_0\) cancel. In detail the
valuation of \(\ell\) there is zero, and \(\Phi\) interchanges
the two norm factors since \(85\) is nonsquare. Both are units.
Use paired roots for the corrections \(2u,-w\) and for the
fourth roots, so the two replacements use the same residue
of \(\sqrt\ell\). Thus the sign bits agree. At the simple
root \(C+E U_1\) is a square unit by the replay, giving
\(n(\Phi)=0\). Removing powers of \(-431\) in the fifteen
unit readings gives \(\psi(\Phi)=1-e\).

For (8), \(R_3(\Phi)=e\) by (4), \(\mu_3=1\) by the square
characters of 366 and 367, and
\(f_1^\Delta=f_2^\Delta=1\). Indeed the simple auxiliary
characters are those of \(2(222+357\cdot108)\) and
\(2(89+115\cdot108)\), and on the double root use
\(2\cdot366,2\cdot367\). Thus \(P_3=0\).
The lower right entries of \(X,Y\) are \(0,2\) by (17) with
the corrections \(2u,-w\). The binary first matrix is
\(K=\bar N_1\). The lower right entry of \(B_u^+\) is one by
[the cubic sign calculation](HECKE_BIANCHI_CUBIC.md#the-level-signs).
Changing the two paired signs conjugates at first order by a
multiple of \(m_1\), commuting with \(K\), and leaves that entry
unchanged.

The normalised coinvariant row has first coordinate in
\((s,2d_0)\), since on inertia the linear corrections are
upper unipotent and the other terms are multiples of these
two elements. It annihilates the Frobenius upper right entry,
which belongs to \((x,y,2d_0)\). Hence the sign is read from
the lower right entry. Restoring the scalar gives by (7)
\[
       -(1+a)(1+2a)(1+2y-2y^2+2d_0)
                   =-1+a+2x+2b_0 .
\]
This is the negative of the raw level operator at each place.

**The two dyadic triples.** Keep the
[local radicals and generator \(\sigma\) over 5](HECKE_BIANCHI_CUBIC.md#computing-the-dyadic-matrices).
With \(g=\sqrt5,\ o'=(1+g)/2,\ \eta=1+4o'\), this generator
fixes \(L_2=\mathbb Q_2(g,j)\), which contains the chosen \(U,V\).
On \(j^l g^m\eta^n\) its square-root bit is \(l\bmod2\).
The high-bit difference \(\mu_i\) is \(110\), and the individual
auxiliary lists \(111,110\) for \(u,v\) give \(f^\Delta=001\).
Thus (4) and (8) again give \(P_i=\psi\).
At both places \(D\) is square in \(L_2\), and \(s_0\) belongs
to \(L_2\). The bit \(n/2+\psi\) is the square-root bit of
\[
        \sqrt D\,(A+B_0s_0)\,\xi
                      \prod_i(C_i+E_i U_i).                  \tag{10}
\]
Here \(e_i=b=d_*=0\) on \(\sigma\). Changing the sign of
\(\sqrt D\) or \(s_0\) changes (10) by a square in \(L_2\).
For the two dual rows assign bit zero to the first of the
fifteen units with odd valuation in \(L_2\). This choice is free
in the span with \(j,g,\eta\) by valuation parity. The checker
divides out this unit according to valuation parity and verifies
a square decomposition on each input. In the product **without**
\(\xi\) in (10) the resulting bits are \(0,1\) at even and odd
\(o\). Adding the last two scalar readings gives \(1,1\).
The auxiliary choice drops out of (10). The checker verifies
directly that the complete product is \(j\) times a square times powers of
\(g,\eta\), at **both** embeddings. The replay uses 180 binary digits,
checks the norm equations locally to valuation above 100 and
the relative square errors to valuation above 50 with
\(v(2)=2\). These errors are squares by Hensel at 1.
The checks at 431 use 70 digits and more than ten relative
digits for the unit readings.

By the linear computation \(X(\sigma)=2\bar N_1,\quad
Y(\sigma)=2\bar N_2\), and \(B_u^+(\sigma)=0\). Thus the
\(s\)-coordinate after removing the scalar is
\(2\bar N_2+2I=2m_2\), from \(Y\) and (10).
This is precisely the \(s\)-coordinate of the required
\(I+2(\rho(\tau)-I)\). The two quadratic matrices at \(\tau\)
including the twist are \(I+m_1+\bar N_1=0\) and \(m_2\).
Restoring the scalar changes neither reading in this coordinate.
All other coordinates already agree modulo \(q\). The
[third-generator formula](HECKE_BIANCHI_CUBIC.md#a-formula-for-the-third-dyadic-generator)
and the minors therefore give both ordered local conditions.

This finishes the thirteen readings. The criterion and
[the equal lengths](HECKE_BIANCHI_MARKS.md#the-full-lengths-already-agree)
give the isomorphism. The integral obstruction was in \(2L\)
and is now in \(4T\cap L=4L\), of length \(16-6=10\).
Conjugation on the pair of rings preserves the set of two local
maps since it permutes the primes and the marks. It fixes the
unique map matching all traces, hence fixes the second as well.
\(\square\)

## Replay and remaining precision

From the [replay directory](hecke-slice-profiles/replay/check_bianchi_reciprocity.py)
with the [symbol prerequisites](hecke-slice-profiles/replay/check_bianchi_31.py)
run

    OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_reciprocity.py

The checker uses Sage 10.9 and PARI/GP 2.15.4. It rebuilds the
Hecke operators including the extra rotation primes, checks the
Smith table, both norm identities and their support, the two
reading calculations and the specified local arithmetic.
As negative controls, changing the last coordinate by two at
\(7_3\) or \(5_2\), or increasing the first numerator of \(C\) by
one, fails the corresponding assertion.
The group laws, comparison with the lower class and implications
for the rings are written arguments. The
[cubic replay](HECKE_BIANCHI_CUBIC.md#replay) supplies the prior
coefficient maps and minors.

The [mod-eight calculation](HECKE_BIANCHI_EIGHT.md) resolves
\(A_{3,3}\) of length eight and reduces \(A_{1,3}\) of length
six to three scalar readings. These are the last two columns
needed for the second layer in the
[separating table](HECKE_BIANCHI_MARKS.md#six-small-quotients-for-the-integral-test).
The higher integral obstruction and the derived action remain open.
