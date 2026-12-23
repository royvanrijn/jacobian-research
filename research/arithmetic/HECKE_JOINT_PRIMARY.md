# Selmer companionship at a degree-one dyadic place

At \(13361=431\cdot31\) the two opposite-sign lines are congruent
as Galois representations modulo \(64\), although each agrees with
the old elliptic curve only modulo four. On **every** quadratic twist
ramified at 31 the marked images from \(2,4,8,16,32\)-Selmer agree.
The first possible separation occurs at \(64\)-Selmer. It has
positive density, even if we require equal dimensions and different
subspaces. See [the mutual depth](#the-mutual-depth-of-the-two-lines),
[the local comparison](#one-digit-for-the-kummer-conditions) and
[the separation law](#how-often-the-marked-spaces-first-separate).

At \(5603=431\cdot13\) the mutual depth is two. Here we can
follow the two groups beyond the first possible separation.

When the twist ramifies at 13 their two-Selmer spaces coincide.
Otherwise one is a hyperplane in the other.
Once the two starting dimensions are known, the later
lifting steps on the two factors are independent in the limit.

At simultaneous rank zero with finite primary groups this gives a
sharp prescription rule. The groups must have the **same number of
binary generators**. Their exponents can then be specified separately at 5603.
For instance one group can be \((\mathbb Z/8)^2\) and the other
\((\mathbb Z/2)^2\).

## The distribution

Use the [two newform lines](HECKE_DEFORMATION_COMPARISON.md#large-coefficient-fields-on-two-prescribed-lines)
at \(431\cdot13\), with \(W_{431}=-1\), in order of global degrees
\(108,87\). Their \(W_{13}\) signs are \(+,-\).
Use the full integer models and the indicated degree-one places
\(\lambda_i\) of [the one-place theorem](HECKE_PRIME_DEPTH.md#quadratic-twists-at-a-degree-one-place)
(P11.1). Write \(A_i\) for the varieties, indexed by \(i=0,1\), and
\[
 X_i(d)=\Sha(A_i^{(d)}/\mathbb Q)[\lambda_i^\infty].
\]
Count all fundamental discriminants of either sign by \(|d|\). Put
\(Y_i=X_i/(X_i)_{\rm div}\), the finite quotient by the maximal
divisible subgroup. Use the root number of the individual twisted
newform, writing \(b_i=0\) for \(+\) and \(b_i=1\) for \(-\).

Let \(p(a\mid n)\) be the probability of nullity \(a\) for a uniform
alternating binary matrix of size \(n\), including \(p(0\mid0)=1\).
For \(n\ge0\) of parity \(b\) put
\[
 p_b(n)=
 \frac{2^{-n(n-1)/2}\prod_{l\ge1}(1-2^{1-2l})}
      {\prod_{l=1}^n(1-2^{-l})}.
\]
It is zero on the opposite parity. Write \(C=p_0(0)\simeq0.41942\)
in the numerical examples.

**Theorem (Joint primary law at 5603).**
For any finite abelian 2-groups \(B_i\) define the desired
Selmer dimensions by
\[
 n_{i,j}=b_i+2\dim_{\mathbb F_2}(2^{j-1}B_i/2^j B_i),
 \qquad n_i=n_{i,1}.
\]
The density of twists with the specified ordered signs and
\(Y_i\simeq B_i\oplus B_i\) for both \(i\) is
\[
 \boxed{\displaystyle
 w(b_0,b_1)\,M(n_0,n_1)
 \prod_{i=0}^1\prod_{j\ge1}p(n_{i,j+1}\mid n_{i,j}).}            \tag{1}
\]
Here \(w=1/28\) for each equal-sign pair and \(13/28\) for each
mixed pair. The initial probability \(M\), conditional on the signs,
is given by this table. For mixed signs, \(n_+\) and \(n_-\)
follow the signs, independently of the order of the two factors.

| Signs | Starting dimensions | \(M\) |
|---|---|---:|
| Equal, with bit \(b\) | \(n_0=n_1=n\) | \(p_b(n)\) |
| Mixed | \(n_-=n_++1\) | \(2^{-n_+}p_0(n_+)\) |
| Mixed | \(n_-=n_+-1\) | \((1-2^{-n_+})p_0(n_+)\) |
| Any | All other cases | \(0\) |

All products terminate because \(p(b\mid b)=1\). These masses sum
to one. The conditional law is unchanged on any nonempty family
with fixed local quadratic characters at \(2,13,431,\infty\).

**Both signs positive.** Formula (1) gives the density of rank
zero on both factors with the actual \(X_i\) finite and prescribed,
without any conjecture on finiteness. Unequal generator counts
are impossible in this event, even on exceptional twists. Every
compatible prescription has positive mass. Given common dimension
two on this stratum, the two groups are \((\mathbb Z/2^{a_i})^2\)
with probabilities \(2^{-a_0-a_1}\) for \(a_0,a_1\ge1\).

**Mixed signs.** The negative-sign finite quotient has either the
same number of binary generators as the positive one or two fewer,
up to density zero. In either ordered mixed family the probabilities
for the pair \((Y_+,Y_-)\) are

| Outcome | Conditional probability |
|---|---:|
| Both trivial | \(C\) |
| Only \(Y_-\) trivial | \(C\) |
| Only \(Y_+\) trivial | \(0\) |
| Both nontrivial | \(1-2C\) |

Indeed \(n_+=0\) forces \(n_-=1\), and \(p_1(1)=2C\).
When \(n_+=2\), the negative starting dimension is one with
probability \(3/4\) and three with probability \(1/4\).
By [finiteness](HECKE_BSD.md) all the corank comes from rational
points. The quotient calculation here does not require that input.

There are three steps. Identify the two first spaces using the
congruence modulo four and the one exceptional local condition.
The failure of congruence modulo eight makes the **difference**
of the first pairings random on the intersection. At every later
step we lower a difference of pairings by one level on an auxiliary
lattice. This needs simultaneous tests on Smith's grids. Applying
a one-module distribution theorem to a direct sum would predict
spurious entries between the summands.

### Inputs and conventions

Use the following primary sources, with theorem numbers in the linked versions.

* [Morgan–Smith](https://arxiv.org/pdf/2103.08530v3) (MS), Theorem 1.3,
  Example 1.4, Theorem 1.7, Remark 1.8 and Definition 3.2, for
  naturality, alternation and the local difference formula.
* [Smith I](https://arxiv.org/pdf/2207.05674v2) (I), §§3–4 for
  ramification parameters and pairings, §§6–8 for the test estimate.
* [Smith II](https://arxiv.org/pdf/2207.05143v2) (II), §2 for the
  marginal law, §§5–7 for counting with parameters and §§8–10 for
  passage to conductor order. We use the alternating matrix
  probabilities in I, Definition 4.17, as in P11.1.

Suppressing twists, write \(T_i\) for the two Tate lattices,
\(V_i=T_i[1/2]\), \(N_i=V_i/T_i\), and \(U\) for the common
two-torsion. Write \(e\) for the determinant on \(U\).
For a twistable module \(N\) below use the rational finite local
subspaces, their images on \(N\), and preimages on \(N[2^j]\).
Write \(S_N\) for the infinite Selmer group on the twist in question,
\[
 F_{N,j}=2^{j-1}S_N[2^j],\qquad
 b_{N,j}(x,y)=\langle \widetilde x,y\rangle_N,\quad
 2^{j-1}\widetilde x=x,\quad \widetilde x\in S_N[2^j].
\]
Here the pairing is written in binary units on these arguments.
All residual modules will be sums of \(U\), without global invariants.
Thus the finite-level groups identify with \(S_N[2^j]\).
The forms are alternating with radical \(F_{N,j+1}\) by MS and
I (4.6). For \(N_i\) use the determinant pairing and the invariant
quadratic form equal to one on the three nonzero vectors of \(U\).
For the auxiliary module we give the pairing below. Write \(i\)
instead of \(N_i\) in subscripts.

By P11.1 and its [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex),
parity equals root sign on each twist, in the sense that
\(\dim F_{i,1}\equiv b_i\bmod 2\). The Selmer corank equals
\(b_i\) outside a density-zero set simultaneously for the two
factors. The Kummer kernel of \(S_i\to X_i\) is divisible.
Consequently \(Y_i=S_i/(S_i)_{\rm div}\) on every twist, since
the inverse image of a divisible subgroup under this surjection
is divisible. This quotient is a doubled finite group by
alternation and nondegeneracy. The eventual Selmer dimension adds
to each layer dimension of \(Y_i\), giving the formula for
\(n_{i,j}\) off the exceptional set. Finiteness of \(S_i\) is
equivalent to rank zero and finiteness of \(X_i\), in which case
\(S_i=X_i\) and necessarily \(b_i=0\).

At 5603 the two signs agree exactly for \(13\mid d\) by P11.1, with
probability \(1/14\). The common sign factor is fair in each
case, giving \(w\). We work in each fixed local family, allowing
ramification at two and at 431. No support restriction on moving
primes will enter.

## The mutual depth of the two lines

Use the set \(\mathcal Q\) of [the two-depth theorem](HECKE_DEFORMATION_COMPARISON.md#large-coefficient-fields-on-two-prescribed-lines).
Thus \(q\) is inert in the quadratic resolvent at 431 and the
normalised dyadic residues are \(1,*,5\) or \(5,*,1\), with
\(*=3,7\). The two lines have \(U_{431}=1,\ U_q=\sigma=\pm1\).
Set
\[
 d_\sigma=v_2(\sigma(q+1)-a_q(E)),\qquad
 t_\sigma=\begin{cases}5&d_\sigma=2,\\ d_\sigma+2&d_\sigma>2,\end{cases}
 \quad E=[1,-1,1,-9,-8].
\]
The first depth compares a line with \(E\). The second is the last
precision at which that line is unramified at \(q\).

**Theorem (Mutual depth at opposite signs).**
The largest \(D\) for which the two integral Galois representations
are isomorphic modulo \(2^D\) is
\[
 \boxed{D=\min\{1+v_2(q+1),\,1+t_+,\,1+t_-\}.}
\]
The comparison uses all good traces. The separate operators \(U_q\)
already differ modulo four. Conditional on \(q\in\mathcal Q\),
for \(s\ge2\) the natural prime density of \(D\ge s\) is
\[
  2^{-(s-2)-a(s)},\qquad
  a(s)=\begin{cases}0&2\le s\le6,\\ s-5&s\ge7.\end{cases}
\]

**Proof.** Put \(c=v_2(2(q+1))\), \(t=\min t_\sigma\).
Steinberg Frobenius has trace \(\sigma(q+1)\), giving the bound
\(c\). For a common lift modulo \(2^h\), a common inertia
difference \(P=\rho(\tau_q)-I\) satisfies \(P(F_q-\sigma I)=0\)
for both signs. Hence \(2P=0\) at this precision. Choosing the
tame generator, its least entry valuation on the shallower side
is \(t\), giving the bound \(t+1\).

For the converse use the [signed old and new intersection](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
in the proof of “Two independent congruence depths”. In the 431 order \(S\) at
\(U_{431}=1\), all good traces lie in \(\mathbb Z_2[T_q^{(0)}]\).
Indeed they lie in the trace order generated by \(T_3\) after
fixing the sign, and \(T_q^{(0)}-a_q(E)\) is a power series in
\(T_3-3\) with unit linear coefficient. For this generation
use the [cyclic trace order lemma](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
at depth two. The two good traces have nonzero row on the
unit after fixing the conductor sign, as checked in that proof
of the two-depth theorem. For each sign the common
weak quotient is
\[
 S/(T_q^{(0)}-\sigma(q+1))
  \simeq(\mathbb Z/2^{t_\sigma+1})[\epsilon]/(2\epsilon,\epsilon^2).
\]
Choose either of its two evaluations into the constant ring.
It agrees with the new line through \(t_\sigma\) digits. Thus
through \(\min(c,t)\) both lines give the same good traces.

If \(c>t\), then \(d_+=d_-\), since otherwise \(c=\min d_\sigma\).
Compare both weak evaluations through \(t+1\) digits. They still
give the same good traces. We must check that the corrections
back to the new lines agree. Subtract the actual evaluation from
the weak one on the **full raised order** and divide by \(2^t\)
modulo two. The two resulting derivations kill both tame marks
and take value one on the same inertia entry at \(q\). Indeed
the weak system is unramified, and the entry is a unit pivot
times the inertia coefficient in the full order, as in
[the integral inertia calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex).
By [the fixed-mark tangent calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
at the repeated root, the only tangent killing both marks and
that entry moves just the ordinary unit. It kills every good
odd trace. Apply this to the difference of the derivations.
This proves the extra digit on all good traces.

Chebotarev gives equality of traces on the whole group. Lift
four residual basis matrices. Their trace Gram matrix is a unit,
and the triple traces recover all structure constants. Matching
the matrices gives an algebra automorphism taking each group
element to its mate by the same trace pairing. Matrix units
show it is inner over the local coefficient ring. This proves
the Galois assertion and also shows that any two matchings differ
by a scalar, harmless for the marked subspaces.

For the density use the simultaneous trace and determinant digits
in the proof of the two-depth theorem. Conditional on the selection,
\(V=(a_q(E)-q-1)/4\) and \(U'=(q+1)/2\) are independent Haar
integers at every finite precision. Thus \(V,V+U'\) are independent.
The trace bound requires them to agree modulo \(2^{s-2}\).
The inertia bounds require both to be divisible by \(2^{a(s)}\).
Since \(a(s)\le s-2\), these tests give the stated probability.
In particular arbitrarily large mutual depths occur.

**The two checks.** At 13 the depths \(d_+,d_-\) are \(4,2\)
and \(D=2\). At 31 we have \(a_{31}(E)=4\), \(d_+=d_-=2\),
\(t_+=t_-=5\), \(c=6\). The signed [symbol calculation](hecke-slice-profiles/replay/check_431_signs.py)
gives the following residues modulo 256.

| Level | \(U_q\) | \(a_2\) | \(a_3\) | \(a_{19}\) |
|---:|---:|---:|---:|---:|
| 5603 | +1 | 15 | 211 | 183 |
| 5603 | −1 | 59 | 7 | 211 |
| 13361 | +1 | 203 | 119 | 163 |
| 13361 | −1 | 139 | 119 | 227 |

At 13361 the difference at 19 has valuation six, an independent
upper bound. Agreement of a few coefficients would give no
lower bound without the trace argument.

## One digit for the Kummer conditions

[Mazur–Rubin, Theorem 3.1 and Remark 3.2](https://arxiv.org/pdf/1203.0620)
already use an extra digit at two and identify actual subgroups for
elliptic curves. Their dyadic hypothesis excludes good reduction
over \(\mathbb Q_2\) at two.
[Jha–Majumdar–Shekhar, Corollary 0.2](https://arxiv.org/pdf/1806.04944)
assume an odd prime. [Abhishek–Jha–Shekhar, Theorem 0.3](https://arxiv.org/pdf/2506.23805)
compare residual Greenberg groups at two under conductor equality
at the odd level primes. Here at \(q\) the conductor drops, and we
compare the Kummer conditions at every indicated power.

**Theorem (One-digit Selmer companionship).**
Take two weight-two newforms of the same odd squarefree level
and trivial character as in P11.1, with coefficient completions
\(\mathbb Q_2\), good ordinary at two and the same residual
representation \(U\) of image \({\rm GL}_2(\mathbb F_2)\).
Assume \(U\) is trivial at two and the Tate lattices agree modulo
\(2^D\), \(D\ge2\). At each odd level prime require either

* primitive transvection inertia and the same Steinberg sign, or
* trivial residual inertia and a **ramified** local quadratic twist.

Twist both by the same quadratic character, arbitrary elsewhere.
Then for \(1\le j<D\) all local Kummer subgroups match and
\[
 \operatorname{Sel}_{2^j}(N_0^{(d)})
   =\operatorname{Sel}_{2^j}(N_1^{(d)}),\qquad F_{0,j}=F_{1,j}.
\]
The finite groups here are at the specified places, in common
cohomology under the matching. The pairings on these marked
spaces agree for \(j<D-1\).

**Proof.** Write \(T,V,N\) for the lattice, rational space and
divisible group of one factor, with twist understood. The coefficient
at level \(j\) is \(M_j=T/2^j=N[2^j]\).
Use local Kummer images \(L_{v,j}\) as in P11.1. Reduction
\(L_{v,h}\to L_{v,j}\) for \(h\ge j\) is onto, and reduction to
level one has kernel \(2L_{v,h}\). This follows from the description
by local points modulo powers of two on the full integer model.
The preimage convention in the inputs above gives the same groups.

**Odd places.** At good primes with unramified twist the condition
is unramified. At every odd place the rational finite space is zero,
so the local condition consists of connecting classes of \(N^{G_v}\).
When the twist ramifies and the original inertia is residually
trivial, a tame generator has twisted difference
\(-2I-P\), with \(P\) even and \(P^2=0\). This is twice an
invertible matrix. The invariants are killed by two, so taking
their \(2^j\)-th roots to form the connecting classes requires
only precision \(j+1\).

At a primitive Steinberg prime adapt both bases to the image of
the inertia difference before twisting. This saturated line is
recovered modulo \(2^D\) from a primitive column, so the bases can
still be matched to that precision. The diagonal characters agree
integrally by the sign hypothesis. For an unramified twist inertia
invariants are the entire divisible first line. Taking roots there
shows the connecting condition agrees. For a ramified twist the
fixed subgroup of the twisted inertia generator has order four
by the determinant of its difference from one, and its second
coordinates are killed by two. The invariant subgroups therefore
agree in the matched four-torsion. Align roots of a common invariant
in the two rational coordinate systems. Only the upper right
entry can differ and the second coordinate of a root is killed
by \(2^{j+1}\). Thus the coboundaries agree even if the first
coordinate requires \(j+2\) digits.

At infinity the negative cubic discriminant gives
a transvection in the 431 examples. Whenever complex conjugation
acts by a residual transvection, the finite module is induced
from the trivial subgroup (use a cyclic vector), so \(H^1=0\).
If conjugation reduces to the identity, the rational finite
condition is zero and its integral eigenspaces split under
\((1\pm\rho(c_\infty))/2\). Their reductions agree through
\(D-1\), giving the same condition from the negative eigenspace
by the cyclic cohomology formula.

**The dyadic line.** Before twisting write \(T^+\) for the
multiplicative line and \(T^-\) for the unramified quotient.
For inertia \(\tau\) with cyclotomic value \(-1\), the image
of \((\rho(\tau)-I)/2\) is exactly \(T^+\). Indeed it is integral
by the residual hypothesis, lands in that saturated line, and acts
on it by \(-1\). This lifts [the connected-line test](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/connected-lines.tex)
through \(D-1\) digits. The quotient characters even agree through
\(D\). In common coordinates with the first line horizontal,
the second has slope in \(2^{D-1}\mathbb Z_2\). Shearing it to
the horizontal changes its lower diagonal entry by the slope times
an even upper right entry. The common twist preserves the two
comparisons.

For unramified dyadic twists use good reduction. The local image
is flat cohomology by [Česnavičius, Proposition 2.5(d)](https://arxiv.org/pdf/1301.4724v4)
applied to multiplication by \(2^j\), then projected to the
chosen place. The matching extends to the ordinary finite flat
groups. In fact it respects the connected parts and étale
quotients, where it extends by étale equivalence and Cartier duality.
After finite unramified extension making the quotients constant,
the fibres are torsors for the connected part. Over each section
the equivariant isomorphisms form a finite flat torsor, so the
given generic isomorphism extends by properness. Compatibility
with addition and descent follow from generic equality and
flatness.

For ramified dyadic twists let the superscripts \(+,-\) now
include the twist. The rational finite space is the image of
\(H^1(\mathbb Q_2,V^+)\). Indeed after restriction to the field
killing the twist, Kummer classes project to unramified classes
on the étale quotient, by good reduction. Rationally this projection
vanishes because the unit root is no root of unity by the Weil
bound. Restriction is injective rationally. Both spaces have
dimension one by the local point rank and Euler characteristic,
since \(H^0(V^-)=0\) and \((V^+)^*(1)=V^-\).

The preimage of this space in \(H^1(T)\) is the sum of the
image of \(H^1(T^+)\) and the connecting classes of \(H^0(N)\).
Indeed its projection to \(H^1(T^-)\) is torsion. This torsion
comes from \(H^0(N^-)\), of order two by ramification. It lifts
to \(H^0(N)\) since \(N[2]\) is trivial locally. Subtract the
lifted boundary and use exactness. Reducing this integral
preimage gives the finite Kummer image by the inverse limit of
the local Kummer sequences. It suffices to add the boundary
of a single invariant of order two projecting nontrivially,
computed at precision \(j+1\).

Finally the image of \(H^1(T^+)\) in \(H^1(M_j^+)\) annihilates
exactly the connecting subgroup from \(H^0(N^-)/2^j\) in
\(H^1(M_j^-)\). This is local Tate duality applied to reduction
of \(T^+\) and the dual inclusion \(M_j^-\to N^-\). Again
\(j+1\) digits of the quotient character suffice, and the inclusion
of the positive line is needed only modulo \(2^j\). This proves
the local claim. The global equalities follow by taking kernels.
For the pairing at step \(j\), use I (4.6) with middle term
\(M_{j+1}\) and end terms \(U,M_j\). All finite local conditions
in this sequence agree for \(j+1<D\).

## The common first space at 5603

Apply the local comparison with \(D=2\), \(q=13\), common
Steinberg sign and primitive inertia at 431. For \(13\mid d\)
the residual conditions \(L_v\) coincide everywhere. Otherwise
they agree outside 13. At that prime the two twisted Steinberg
signs remain opposite.

### The two possibilities at 13

Write \(S=F_{0,1}+F_{1,1}\) and \(H=F_{0,1}\cap F_{1,1}\) in
the common \(H^1(\mathbb Q,U)\). If \(13\mid d\) we have
\(S=H=F_{0,1}=F_{1,1}\). Otherwise Frobenius at 13 acts on
\(U\) as a transvection by eligibility, so the local cohomology
has dimension two by local duality and the Euler characteristic.
The local conditions are lines by self-duality. They must
differ, since the global parities differ and all other local
conditions agree.
Their intersection is zero. Thus \(H\) is the space with zero
localisation at 13. The relaxed global image at 13 has dimension
one. Indeed it is isotropic by global reciprocity and the
self-dual conditions elsewhere, in a nondegenerate local
plane. It is nonzero by the different global parities. Each initial
space contains \(H\) with codimension at most one, and the two
codimensions have opposite parities. Hence one space is \(H\)
and the other is the full relaxed group \(S\).

This hyperplane argument applies unchanged at every
\(q\in\mathcal Q\) for \(q\nmid d\), since the good local
comparisons elsewhere still apply and the signs differ by P11.1.
Thus the residual images differ on every unramified twist at the
added prime, even for arbitrarily deep congruences.

At 5603 the two marginal laws in P11.1 now determine the joint starting
law. In the mixed case the only edges are between neighbouring
nonnegative integers of opposite parity. The mass at zero fixes
the first edge. Successive subtraction at \(1,2,\ldots\) fixes
all remaining edges. To check the table, write \(p(n)\) for
\(p_{n\bmod 2}(n)\) in this paragraph. Then
\[
       p(n)(1-2^{-n})=2^{1-n}p(n-1)\qquad(n\ge1).
\]
Thus the mass of edge \((n,n+1)\) is \(2^{-n}p(n)\) and the
two incident masses at every vertex sum to its marginal. This
also establishes uniqueness of the limit by tightness of the
marginals.

## The first difference at exact depth

Return to the one-digit theorem. Suppose the mutual depth
\(D\) is finite and exact. Put \(r=D-1\). On the twists specified
there write \(S=H=F_{0,1}=F_{1,1}\), \(n=\dim S\).
We also allow the earlier mixed case at 5603 with \(D=2\),
\(S\) the larger space and \(H\) the smaller one.

**Theorem (First separation of marked Selmer images).**
Count signed fundamental discriminants by absolute value on
any nonempty family with fixed local twists at the level, two
and infinity, subject to the ramification requirements. Use
a uniform basis of \(S\) to record the marks. Start with
the initial dimension law \(p_b\) of P11.1 at the common root
sign. Until \(F_r\) use one chain of uniform alternating forms
and take their radicals. Given this history, the two forms at
step \(r\) on the common \(F_r\) are independent uniform alternating
forms in the limit. In particular, conditional on \(\dim F_r=m\),
the limiting probability that \(F_{0,D}\ne F_{1,D}\) is
\[
  1-\sum_{h=0}^m \frac{p(h\mid m)^2}{G(m,h)},
  \qquad G(m,h)=\#\{h\text{-planes in }\mathbb F_2^m\}.
\]
Thus \(D\) is the **first** possible separation. This statement
concerns twists with matching residual conditions. For the mixed
case at 5603 we use only the difference calculation below on \(H\).

The argument has two parts. We compute the difference on the
surviving space from a bilinear form on the **initial** space.
Then we show that the difference and the history of either
single factor are asymptotically independent. This avoids applying
a one-module distribution theorem to the direct sum.

### A form visible before the higher lifts

Choose bases agreeing modulo \(2^D\), normalising the unit
multiples of the determinant pairings in these coordinates. Define
\[
 Z(g)=\frac{\rho_1(g)\rho_0(g)^{-1}-I}{2^D}\bmod 2
       \ \in\operatorname{End}U.
\]
It is a cocycle unchanged by the common twist. On \(G_K\),
\(K=\mathbb Q(U)\), it is a nonzero homomorphism. Indeed
\(H^1(S_3,\operatorname{End}U)=0\), by inflation from the quotient
of order two acting by Frobenius on the \(C_3\)-invariants
\(\mathbb F_4\), a free binary module. If \(Z\) vanished on \(G_K\),
a conjugation by \(1+2^D X\) would give one more digit of
congruence, contradicting exactness.

In both examples we can give a specific element. Take arithmetic
Frobenius \(g\) at 19 before twisting. The two traces are odd
with difference of valuation exactly \(D\), so the common
residual matrix has order three. For \(B_i=\rho_i(g)\) and
\(a_i=\operatorname{tr}B_i\), Cayley–Hamilton gives
\[
  B_i^3=(a_i^2-19)B_i-19a_i I.
\]
The first terms agree modulo \(2^{D+1}\) since \(a_i^2-19\)
is even and \(a_1^2-a_0^2\) is divisible by \(2^{D+1}\).
Thus \(g^3\in G_K\) and \(Z(g^3)=I\). On the corresponding
moving prime class the summand in (2) is simply the determinant
of the two ramification vectors.

At a fixed place \(v\), lift a common local class at level \(r\)
to the two Kummer conditions at level \(D\). Their difference in
\(H^1(M_D)\) comes from \(H^1(U)\). Its preimage is well defined
modulo \(L_{v,1}\). Indeed each lift ambiguity comes from
\(L_{v,1}\) by the preimage condition, and the connecting classes
of local invariants lie there too. Thus the difference is additive
into a binary quotient. It factors through \(L_{v,1}\) on the
source since \(L_{v,r}/2=L_{v,1}\). Pair it with a second
residual local class by Tate duality. This gives a bilinear
form independent of the lifts by self-orthogonality. In the
mixed case take the term at 13 to be zero since both arguments
restrict to zero there.

Let \(L\) on \(H\) be the sum of these forms on restrictions.
Then
\[
             b_{0,r}(x,y)+b_{1,r}(x,y)=L(x,y)
\]
for \(x,y\) in \(F_r\), or in \(H\) in the mixed case.
To see this, lift \(x\) to one common level-\(r\) Selmer class.
In MS, Definition 3.2, use the same global cochain and correction
cochain for both sequences \(0\to U\to M_D\to M_r\to0\).
The remaining local terms are exactly the differences above
paired with \(y\), by I (4.6). For \(r>1\) this argument proves
alternation only on \(F_r\). We address the initial space below.

Take a common unpacked starting tuple \((K/\mathbb Q,\Sigma,2)\)
as in I, Proposition 3.12, containing two, infinity and all level
primes in \(\Sigma\). Fix the local characters there. In the notation of
II, §5.2, a parameter \(m_x=(\phi_x,(n_{x,s})_s)\) for \(x\in S\)
consists of an old class and ramification vectors
\(n_{x,s}\in U^{\sigma_s}\) at the moving primes. Here \(\sigma_s\)
represents the prescribed Frobenius class. Write \(\mathcal M\)
for the parameter space and \(\mathcal M_0\) for the subspace
imposing the fixed local conditions on the factor being counted.
In the mixed case the extra condition cutting out \(H\) inside
either initial space is vanishing of the localisation at 13.

For \(x,y\in H\),
\[
 L(x,y)=L_\Sigma(x,y)+
              \sum_s e\big(Z(\sigma_s)n_{x,s},n_{y,s}\big).      \tag{2}
\]
Indeed \(L_\Sigma\) factors through restriction at just the fixed
places. At a moving prime \(s\) the twist has inertia \(-1\)
on the lattice. The local class comes from the invariant
\(n_{x,s}\), read off on inertia. Lift to the level-\(D\)
condition by taking the coboundary of a \(2^D\)-th root of
\(n_{x,s}\) in the \(2^{D+1}\)-torsion, in the same coordinates
for both roots. The difference is unramified with Frobenius
value \(Z(\sigma_s)n_{x,s}\) in coinvariants. Pairing with
the inertia value of \(y\) gives the summand by local duality.
The formula is constant in the moving prime classes by I,
Remark 3.7, applied to \(Z\) and then evaluated on a fixed vector.
At good unramified places the difference vanishes since both
conditions are unramified. Thus \(L\) is fixed on each initial
grid class, using I, Proposition 4.8 and the first paragraph
of its proof for the old restrictions.

### Counting with the sign in (2)

Use the good filtered grids and refinements of II, §§8–10. All uses
of the estimates below are for fixed tuple size and fixed step as
height tends to infinity. The bad ideals have negligible mass, also
with any fixed moment weight for either \(N_i\), by II, Theorem 2.6 and
§§9–10. Both ratios for each \(N_i\) are one. A fixed local
family has positive density and height a constant times \(|d|\).

For an ordered independent \(t\)-tuple, \(t\) fixed, the ramification
submodule \(Q\) of II, Definition 5.2, is all \(U^t\) on good grids
of sufficiently large height. Indeed \(U\) is simple with endomorphism
field \(\mathbb F_2\). A proper submodule would give a nonzero binary
combination with all moving entries zero (their common value would
be invariant). By (5.3) of II the old cocycle in this combination
is zero in the coinvariants at every Frobenius class, since all occur.
It vanishes on \(G_K\) by I, Remark 3.7, and \(H^1(S_3,U)=0\).
Conversely full \(Q\) implies independence.

Here is the useful quantifier in II, Assumption 7.6 and Proposition 7.7.
Take \(N=N_i^t,\ a=b=t,\ Q=U^t\) for either \(i\). **Any subset** of the
full-\(Q\) parameters in \(\mathcal M_0^t\) is allowed in this case.
Indeed an equivariant alternating map to the dual is a symmetric
binary matrix of copies of \(e\). They all commute with the connecting
maps since \(e\) lifts to the determinant duality. Equivalently,
for full \(Q\) both dual vectors in Definition 7.2 are prescribed,
and naturality of the connecting map and symmetry give equality
in its test (7.1). Thus no cancellable map triggers (7.5).
The other hypotheses are those verified for P11.1 on every local
family, and (7.4) follows from the good grid counts with balanced
representatives within classes as in II, §10. Assign them evenly within
classes since the maps to coinvariants depend only on the class.
The expected count of tuple parameters in any such subset is
\(2^{t(t+1)/2}\) times its proportion among full-\(Q\) parameters
plus \(o(1)\), uniformly by II, Proposition 9.3.

### Conditioning on which space is larger

Let \(\epsilon=0\) for the common space and \(1\) for mixed signs.
Choose \(i=0\) for equal signs. In the mixed case run the following
count for each \(i\) separately. We want only the event
\(S=F_{i,1}\), with \(\dim S=n\), \(\dim H=n-\epsilon\).

For the common space test the strictly upper triangular entries
in the ordered basis. This convention works before alternation
on the entire space has been checked.

Choose a nonzero wedge \(w\in\bigwedge^2\mathbb F_2^t\). For any
fixed \(a\ge0\) count independent tuples of length \(t+\epsilon+a\)
in \(F_{i,1}\), weighting them by the sign of (2) on \(w\) on the
first \(t\) arguments. In the mixed case require those arguments
to have zero localisation at 13 and the next argument to have
**nonzero** localisation there. The latter is a single prescribed
value in a binary line. It selects exactly the event that \(i\)
is larger. The last \(a\) arguments have no extra restrictions.

Apply the preceding parameter count to the two signs separately.
The new requirements are affine conditions of bounded codimension
on the parameters, since the restrictions at 13 are fixed linear
functions throughout the grid. If inconsistent the sum is zero.
Otherwise the exponent of the sign is a quadratic polynomial by
(2). Its polar rank tends to infinity. Indeed choose a
\(\sigma\in G_K\) with \(Z(\sigma)\ne0\). Its class in
\(\operatorname{Gal}(K(\Sigma)/\mathbb Q)\) is a singleton in
the equivalence of I, Definition 3.6. A growing number of positions
have this class, and each supplies a nonzero polar block on \(U^t\)
by any nonzero entry of \(w\). Blocks have disjoint variables.
The old restrictions contribute bounded rank, and restriction
to the fixed local conditions and the specified affine slice costs
at most twice their bounded codimension. Full \(Q\) has proportion
\(1-o(1)\) even after slicing by the growing number of identity
positions and the finite union over nonzero combinations.
Squaring the mean of a quadratic sign and summing over differences
bounds its absolute value by \(2^{-\mathrm{rank}/2}\) for polar
rank \(\mathrm{rank}\). This proves vanishing of the expected
**sum** of the sign over the specified tuples.

Let \(a_n\) be any simultaneous subsequential limits of the
probability of the indicated event at dimension \(n\) times the
conditional sign mean on a random independent \(t\)-tuple in
\(H\), zero for \(n<t+\epsilon\). Put
\[
 J(t,h)=\prod_{l=0}^{t-1}(2^h-2^l),\qquad
 A_n=a_n J(t,n-\epsilon)\,2^{\epsilon(n-1)}\quad(n\ge t+\epsilon)
\]
and \(A_n=0\) below this range. The factor \(2^{n-1}\) in the
mixed case counts the choices outside \(H\), all independent
of the first \(t\) vectors. Thus for every \(a\ge0\)
\[
 \sum_n A_n\prod_{l=t+\epsilon}^{t+\epsilon+a-1}(2^n-2^l)=0
\]
by the preceding count and uniform integrability from II, Theorem
2.6. These identities are triangular in powers of \(2^n\). Hence
\(f(z)=\sum_n A_n z^n\) vanishes at every \(2^a\) and by fixed
parity at \(-2^a\). Since \(|a_n|\le p_{b_i}(n)\), its maximum
on \(|z|=2^m\) is at most \(2^{m^2/2+O_t(m+1)}\).
If nonzero, after dividing out its initial power of \(z\), Jensen's
formula at that radius gives at least \(2^{m(m+1)+O_t(m+1)}\)
from the paired zeros, a contradiction. Taking \(t=n-\epsilon\)
for each \(n\) and using binary Fourier inversion proves the claim.
In dimensions zero and one there is just the zero alternating form.

### Independence from the common history

For the common-space assertion we need only **one** original
module here. On a ready initial grid class of bounded dimension,
Smith I, Definition 6.1 and Theorem 6.2, give vanishing of every
nontrivial alternating character at each fixed step, restricted
to any given earlier history. The mean is normalised by the size
of the initial class. There are no invariant vectors to divide
out, so the prefix kernels identify with the full initial spaces.
The size condition (6.2) holds for bounded dimensions and steps
as height grows. Fourier inversion and induction give uniform
alternating transitions in the common labels, with additive \(o(1)\)
on each prescribed history. The discarded mass tends to zero
by II, §10.4, using the single-module hypotheses of P11.1. In
particular, the chance of all forms through \(r-1\) being zero
on such a class is \(2^{-(r-1)\binom n2}+o(1)\). Hence on each
sufficiently large ready class some twist has \(F_r=S\).
Equation (2) is fixed there, so \(L\) is alternating on all
of \(S\). Exceptional classes also have negligible tuple mass
by II, Theorem 2.6. This justifies using wedges in the preceding
signed count. Equivalently, test the upper triangular entries
first and discard the exceptional classes at the end.

In a random initial basis, the signed count with \(\epsilon=0\)
therefore makes \(L\) uniform on alternating forms conditional
on \(n\). The single-module estimate on each initial class
is uniform in the labelling, and \(L\) is already fixed on that
class. Consequently the whole fixed finite history of factor
zero is independent of \(L\) in the limit. Restriction of a
uniform alternating form to any fixed subspace is uniform, by
extending a basis. Conditional on the common past, adding
\(L|_{F_r}\) to the uniform \(b_{0,r}\) thus gives an independent
uniform \(b_{1,r}\). Truncation at bounded \(n\) costs arbitrarily
little by P11.1. A uniform alternating form of nullity \(h\) has
uniform radical among the \(h\)-planes by change of basis.
This proves the formula. Positive mass at initial dimension
two or three according to parity, followed by zero forms up
to \(r-1\), proves sharpness in either parity. Only the single
module estimates of Smith are needed for this conclusion.

### How often the marked spaces first separate

For \(q\in\mathcal Q\), consider the largest \(k\) for which
every twist ramified at \(q\) has matching images through
\(2^k\)-Selmer. It is exactly \(D-1\). Indeed the one-digit
argument applies since 431 is primitive with common sign and
the residual inertia at \(q\) is trivial. The separation law
gives positive density of exceptions at \(k+1\) for each fixed
\(q\). Thus the proportion of these primes with \(k\ge s-1\)
is \(2^{-(s-2)-a(s)}\) for \(s\ge2\). This counts primes after
determining the threshold for each one, with no uniform error
estimate in the twist count.

At 13361 impose \(31\mid d\), with either local character there.
At 431 use primitive inertia from the discriminant of \(E\) and
the common sign. The residual restriction at two is trivial by
complete splitting. We obtain the following comparison.

| \(j\) | Marked images in \(H^1(\mathbb Q,U)\) |
|---|---|
| 1 through 5 | Equal on every twist in the family, including the full finite Selmer comparison at each precision |
| 6 | Two radicals on \(F_5\) with the independent law above |
| \(j>6\) | Each lies in its own sixth image. The individual chains follow P11.1. |

When \(F_5\) is a plane the sixth images are independently the
whole plane or zero, each with probability \(1/2\). Conditional
on a plane at **level one**, four common zero forms are required
first. Hence the chance of separation at six is \(2^{-4}/2=1/32\).
When \(\dim F_5=3\), each radical is the full space or one of its
seven lines with equal weights. The probability of different
subspaces is \(7/8\), while that of different dimensions is \(7/32\).

For every fixed \(j\ge6\) there is also a positive-density
event on which just one image is still the initial plane.
Given that plane at level one, the chance that factor zero
keeps it through \(j\) while factor one dies at six is \(2^{-j}\).
Indeed the first \(j-1\) forms of factor zero must vanish and
the independent \(L\) must be nonzero. We make no joint
independence claim beyond the first separation step when both
sixth images survive.

For example, conditional on a common plane at level one, for each
\(a\ge6\) the ordered pair of primary groups
\[
           (\mathbb Z/2^a)^2,\quad(\mathbb Z/32)^2
\]
with both factors of rank zero occurs with probability
\(2^{-a-1}\). The first form of factor zero that is nonzero
is its \(a\)-th, and \(L\) is nonzero on the plane. These
conditions are necessary and sufficient on that stratum.
Both chains terminate, so the Kummer formula identifies the
actual primary groups. Interchanging the factors gives the
same probability.

For an unconditional calculation **within** \(31\mid d\), start
with \(p_b\), apply the transition \(p(h\mid m)\) four times and
average the separation formula. For dimension alone delete the
Gaussian denominator. Both signs have weight \(1/2\) by P11.1.
The following are lower endpoints for the limiting probabilities,
each with error less than \(10^{-10}\).

| Common twisted root sign | Different sixth images | Different sixth dimensions |
|---|---:|---:|
| Positive | 0.0182291669 | 0.0182291665 |
| Negative | 0.0000344912 | 0.0000086228 |
| Either | 0.0091318290 | 0.0091188947 |

The [rational calculation](hecke-slice-profiles/replay/check_selmer_companionship.py)
uses alternating-matrix counts, with the convention checked at
the end of P11.1. It also grows the matrices by one row and column
at a time. A uniform column kills the old radical of dimension
\(h\) with probability \(2^{-h}\), increasing nullity by one,
and otherwise decreases it by one. For the initial law retain
\(n\le15\) and bound the omitted unnormalised mass by twice the
next term, since consecutive weights have ratio \(2/(2^{n+1}-1)\).
These are bounds on limiting constants, with no numerical
estimate for the error at a finite conductor cutoff.

From the repository root run

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_companionship.py --symbols
~~~

Python 3.12.3 and PARI/GP 2.15.4 suffice. Omitting the flag skips
the original modular-symbol replay. The remaining checks include
the elliptic traces, the congruence-depth count through threshold
11 and the rational probability bounds. No individual twist
descent or empirical twist frequency enters the calculation.

## Lowering the higher differences

Return now exclusively to 5603, so \(D=2\). Take \(B=N_0\oplus N_1\) and \(C=B/\Delta U\) with quotient
\(\phi\) and reverse map \(\psi\) induced by multiplication by two.
These are maps of twistable modules. On the common rational space
use twice the sum of determinants for \(C\). In the bases above the
new lattice is the inverse image of the diagonal two-torsion. Its
integral coordinates on a vector \((r,s)\) are
\((X,Z')=(2r,r-s)\). The new pairing is integral and perfect with
residual form
\[
 e_C((x,z),(y,w))=e(x,y)+e(x,w)+e(y,z).
\]
Indeed substitution gives also the integral term \(2e(Z',W')\)
which disappears on reduction. Thus \(\phi^\dagger=\psi\).
The action in these coordinates is
\[
 \begin{pmatrix}
 \rho_0&0\\ (\rho_0-\rho_1)/2&\rho_1
 \end{pmatrix}.
\]
In particular \(C[2]=U\oplus U\), with invariant quadratic refinement
\(\mathbf1_{x\ne0}+e(x,z)\). The connecting matrix at a
\(\sigma\) fixing \(U\) has lower left block \(Z(\sigma)\).
This is the reason to use the diagonal quotient even though its
two-torsion splits. The rational conditions are the direct sums on
both sides. They give dual local structures for the rescaled form,
and the automatic conditions away from \(\Sigma\) by I, §4.
The maps respect the local conditions in both directions.

Write \(\pi(x,z)=x,\ \iota(z)=(0,z)\).
On two-torsion \(\psi=(\pi,\pi)\) and \(\phi(u,v)=\iota(u+v)\).
Thus \(\pi F_{C,1}\subset H\) and \(\iota S\subset F_{C,1}\). In fact
\[
                 \ker(\pi|F_{C,1})=\iota S.                   \tag{3}
\]
For the reverse inclusion needed in (3), suppose \(\iota z\)
satisfies a local condition. Its image in \(H^1(C)\) is represented
by a rational finite class. Lift this class on the rational space
to \(B\) and subtract its image from \((z,0)\) in \(H^1(B)\).
The result comes from \(H^1(\Delta U)\). Thus \(z\) is a sum of
classes satisfying the two original local conditions. The sum
is \(L_v\) where the conditions coincide, and the full local
space at 13 for mixed signs. The resulting global space is
exactly \(S\) in both cases by the calculation at 13. This
proves (3).

For \(j\ge2\) take \(x,y\in F_{0,j}\cap F_{1,j}\) and put
\(T=F_{C,j-1},\ K'=\ker(\pi|T),\ \beta=b_{C,j-1}\).
We have
\[
 b_{0,j}(x,y)+b_{1,j}(x,y)=\beta(X,Y),\quad
 \pi X=x,\quad\pi Y=y,\qquad X,Y\in T\cap (K')^{\perp_\beta}.  \tag{4}
\]
Indeed lift \((x,x)\) to \(u\in S_B[2^j]\) under \(2^{j-1}\).
Then \(\phi u\) is killed by \(2^{j-1}\) and \(X=2^{j-2}\phi u\)
works. Naturality in MS, Theorem 1.3(ii), or I (4.6), gives
\(\langle\phi u,Y\rangle_C=\langle u,\psi Y\rangle_B\);
putting an element of \(K'\) in place of \(Y\) gives orthogonality.
The ambiguity is in \(K'\cap (K')^{\perp_\beta}\).
Adding \(\pi^*\eta\) to \(\beta\) preserves the choices and changes
(4) by \(\eta(x,y)\). This is the [pairing comparison](HECKE_SHARED_PLANES.md#lowering-the-pairing)
on coefficient lattices.

### Enough independent coordinates

On an initial grid class, keep \(n=\dim S\) bounded. The spaces and
maps on two-Selmer groups above are fixed in the parameters of I,
Definition 4.7 and Proposition 4.8, using the same ramification
sections for direct sums. Put \(c=\dim\pi F_{C,1}\), choose a basis
\(x_1,\ldots,x_n\) of \(S\) starting with a basis of this image,
extending first to \(H\), and take lifts \(X_l=(x_l,z_l)\) for
\(l\le c\). By (3) these lifts
and the \(\iota x_i\) form a basis upstairs.

The following availability statement is for almost all twists,
uniformly for these bounded dimensions. On the potential prefix
indices and the potential late indices of I, Definition 4.19,
every prescribed vector in \(U^{n+c}\) occurs arbitrarily often as
the ramification values of
\[
                  x_1,\ldots,x_n,z_1,\ldots,z_c.               \tag{5}
\]
It suffices that the number of occurrences exceed any fixed bound.
Here and below discard whole initial classes, using properties of
their two-Selmer parameters. We give the count since applying the
one-place theorem to \(C\) would bypass an extra submodule.

1. Choose \(i\) with \(F_{i,1}=S\), treating each possibility
   separately. For the \(x_l\) alone the full-\(Q\) count on
   \(N_i^n\) bounds all deficient tuples and hence those with the
   chosen larger factor. On a growing set of positions fixed by
   the residual action, independent
   uniform coordinates miss a given pattern except a bounded number
   of times with probability exponentially small in the set size.
   The same bound up to a constant holds on the bounded-codimension
   subspace. This also applies to the growing set of positions with
   the particular class \(\sigma\) of (2), where \(Z(\sigma)\ne0\).
2. Regard the whole tuple as a Selmer element for
   \(N'=C^c\oplus N_i^{n-c}\). Its ramification submodule must be
   full outside the exceptional set in step 1. Otherwise a binary
   combination of the \(z_l\) with coefficients \(a_l\), not all
   zero, would agree at every position with a combination of the
   \(x_i\). Apply that relation to the difference of (5.3) of II
   at two positions of class \(\sigma\). The common diagonal
   connecting blocks cancel. The result is
   \[
        Z(\sigma)\sum_{l\le c}a_l(n_{x_l,s}-n_{x_l,t})=0 .
   \]
   All patterns on the \(x_i\) occur there, a contradiction.
3. For this full submodule use II, Proposition 6.11 with \(Q=Q_0=N'[2]\)
   (ratio one) to discard borderline parameters in the terminology
   of II, Definition 6.5. For the remaining full tuples Proposition
   6.8 bounds the number of unignorable dual parameters per tuple by
   a constant, since all its quotient factors are trivial.
   In the character sum of II, §5.3 the ignorable terms contribute
   \(o(1)\) by Proposition 9.3 and §6.1, also after restricting the
   parameter set. The size of the full parameter space divided by
   the number of dual parameters is bounded by a constant, since
   \(\dim (N'[2])^{\sigma_s}=\dim (N'[2]^\vee)^{\sigma_s}\).
   Thus the expected number of deficient full tuples is at most
   a constant times their unrestricted proportion plus \(o(1)\).
   Use the same elementary counting bound as in step 1. This is
   the argument of II, §10.4 with the second step added.

The position sets in steps 1 and 3 grow by II, Notation 8.4(5),(7).
In the use of Proposition 6.11 the number of large identity
positions minus twice the number of small and medium positions
grows linearly in the number of positions by 8.4(3–5). The errors
in Proposition 9.3 absorb the exponential in the number of positions
for our fixed modules.
All estimates count tuples, so they allow any choice of basis and
lifts on the class. The finitely many \(n,c\) under a fixed cap
cost a bounded sum. The height, size and initial class density
requirements of I, Definition 4.19(1–3), hold after discarding
negligible mass as in II, §10.4. Proposition 9.2 of II accounts
for the multiplicities of refined tuples in the conductor count.

## A restricted simultaneous grid test

We spell out the modification of I, Theorem 6.2. It concerns a
fixed list of alternating modules with bounded initial ranks, at
fixed step \(k\). Only diagonal blocks of their pairing matrix are
tested. On a common initial grid class fix all the forms through
step \(k-1\), hence the spaces at step \(k\). Choose \(k\) prefix
positions with all initial ramification zero, and two late positions
\(a,b\) as in I, Definition 4.19. In each component \(D\) denote
the residual ramification maps by \(a_D,b_D\). Require
\(\operatorname{rank}a_D\le1\) on its initial space. The second map
is unrestricted. Define the alternating form
\[
 t_D(v,w)=e_D(a_D v,b_D w)+e_D(a_D w,b_D v).                   \tag{6}
\]
Restrict it to \(F_{D,k}\). For a test \(w_D\in\bigwedge^2 F_{D,k}\)
on each component, if \(\sum_D t_D(w_D)=1\), then
\[
 \frac1{|[x_0]|}\sum_{\substack{x\in[x_0]\\
                       \text{specified previous forms}}}
              (-1)^{\sum_D b_{D,k,x}(w_D)}=o(1).               \tag{7}
\]
The bound is relative to the **initial** class. Equivalently, with
any previous history imposed, the unnormalised distribution of
current forms is invariant up to \(o(1)\) under translation by
\((t_D)_D\). This follows by Fourier inversion in bounded dimension.

Here are the changes in the proof. The full readiness condition
I, Definition 4.19(5), would ask to separate arbitrary pairs in the
direct sum. In particular it would ask for tests across components.
Instead use the chosen positions for this one character.

* The higher class of the sum is exactly the intersection of the
  higher classes of the summands, since its forms are orthogonal
  sums. The covering by suitable prefixes in I, §6.2 uses only the
  sizes, prime classes and symbols once the active indices have
  been chosen. Work on one such prefix, as in I, Theorem 6.4.
* Choose \(u_D\) generating \(\operatorname{im}a_D\), zero for
  image zero. Construct **one** governing expansion of I,
  Definition 8.6 for the direct sum with initial vector
  \((u_D)_D\), by lifting this vector under \(\omega^k\) as on
  p. 68 of I. All submodules and quotients in that definition
  commute with finite direct sums. The same restriction of the
  expansion at \(b\), with scalar function \(g\) in I, Notation 8.11,
  therefore gives \(g u_D\) in each projection. This construction
  requires a vector of the residual module fixed at the active
  prime, with no requirement that it be the inertia value of a
  **single tested argument**. In detail the bound on governing
  classes in Proposition 8.16 uses the size of the module and its
  field. In Proposition 8.19 the nested commutator with the \(k\)
  prefix inertias sends the chosen lift to its \(\omega^k\)-multiple
  in the selected prefix coordinate. This acts componentwise and
  gives every required array of multiples of the tuple with the
  **same** coefficients. Thus Proposition 8.20, which requests
  differences in just that direction (the common offset disappears
  modulo the diagonal of Notation 8.8), and the density estimates
  of §8.3 apply with the sum as coefficient module. There is no
  assertion of independent governing expansions.
* On the small product of I, Notation 8.3, impose strict signatures
  componentwise as in Theorem 8.12. One can include the value at
  the fixed \(b\) inertia in the signature, as in Definition 8.4.
  The number of joint signatures is bounded at fixed \(k\) and
  initial dimensions by (8.1) and the finite signature target.
  Include also the values at a bounded number of constant inertia
  generators detecting the entire initial space of each component.
  Such generators exist by (5), using occurrences outside the fixed
  active set. Indeed any nonzero combination of the listed basis
  classes has a nonzero ramification value on some pattern. Successive
  choices thus need at most the initial dimension. These extra
  signature coordinates preserve the closure proof of Lemmas 8.5
  and 8.9. In (8.3) their values are constant, and (8.5) holds on
  their inertia since these primes belong to \(V_1\) of I, §8.
  When extending over a zero-sum relation with coefficient one at
  the new point, the correction is therefore zero at these generators
  and their values extend unchanged.
  Normalise cocycles by vanishing at the first prefix inertia.
  This is possible since the value there reduces to zero on
  residual projection, so belongs to \(2D[2^k]\), and a coboundary
  changes the value by \(-2\) times any element of \(D[2^k]\).
  The remaining coboundaries are binary and fixed. An element
  with zero signature is zero by reduction to the binary kernel
  of Definition 8.2 and induction on its order.
* To see closure, start with a point of the required history and
  signature. The set carrying certificates for all its normalised
  cocycles is closed by Lemma 8.9 and intersections. Indeed (8.4)
  holds with either the projected expansion or zero, by the rank
  condition at \(a\). This also works for cocycles of smaller
  order included in \(D[2^k]\), with zero expansion. The certificates
  preserve orders since the signature is injective. For a cocycle
  of order \(2^l\) its \(2^{l-1}\)-multiple has the same initial
  parameter everywhere on the piece. Indeed the constant inertia
  readings are preserved and distinguish these parameters.
  To check closure inside the prescribed history, adjoin a point
  in the closure of a common signature piece. By I, Definition 7.2
  there is a zero-sum-in-lines relation supported there with
  coefficient one at that point. In increasing order of earlier
  steps apply Lemma 8.10 to the smaller-order certificates. Each
  test wedge can be expanded into pairs with second argument in
  \(\ker a_D\), since the latter has codimension at most one.
  That argument is unramified at all varying positions. The
  zero expansion gives zero sum for each earlier entry. Its value
  at the added point must agree, so the radicals agree and the
  next step is on the same space. At the end the ranks through
  \(k\) agree, so containment of the strict signatures is equality
  by the order count at the end of Theorem 8.12. This proves
  closure of the pieces used in (7).
* At step \(k\) expand the character into the same kind of pairs.
  In a zero-sum-in-lines relation \(a'\), Lemma 8.10 gives zero
  if the first argument also has zero ramification at \(a\).
  Otherwise the coefficient of \(a'\cdot g\) is
  \(e_D(u_D,b_D w)\) for second argument \(w\).
  Summing gives exactly \(\sum_D t_D(w_D)\) in binary units.
  This replaces the last contraction in (8.9). Hence the
  discrepancy argument of Proposition 7.9 and Corollary 8.13
  gives the same vanishing test mean. The passage back to the
  suitable prefix and the initial class in §§8.3 and 6.2 only
  uses this estimate and the preceding size bounds.

This proves (7) for the specified tests. In particular there is no
need to infer conditional independence from uniform marginals.

## Separating the two chains

Work first in a good initial class of bounded dimension. All estimates
below are in mass relative to this class. Label \(S\) in a basis
adapted to \(H\), with the same labels on the intersection.

At the first step (5) permits \(a_i(v)=l(v)u,\ b_i(v)=m(v)v_0\)
on **both** original modules by restriction, for any linear forms
\(l,m\) on \(S\) and any \(e(u,v_0)=1\). Thus (7) gives common
translations by \(l\wedge m\), which span all alternating forms
on \(S\). These translations are transitive on pairs with the
given difference \(L\) on \(H\). In fact one factor has initial
space \(S\), so its entire form can be translated arbitrarily,
and the other form on \(H\) is then its restriction plus \(L\).
Thus the larger form is uniform to \(o(1)\) on each initial class.
Average over classes in a random basis of \(H\) extended to \(S\).
By the signed count with the localisation test, conditional on both
starting dimensions the first forms are independent uniform forms
in the limit.

At step \(j\ge2\) fix the earlier original forms. A character is
specified by two wedges \(w_i\in\bigwedge^2 F_{i,j}\). If their
sum in \(\bigwedge^2 S\) is nonzero, the same choice of \(l,m\)
detects it by (7) at \(k=j\).

Otherwise a nontrivial character is a common nonzero wedge \(w\)
on \(F_{0,j}\cap F_{1,j}\), by extending a basis of the intersection
to bases of the two spaces and then of their sum. Apply (7) at
\(k=j-1\) to \(N_0,N_1,C\). Partition by earlier auxiliary forms
through \(j-2\). Choose \(l,m\) on \(S\) with
\((l\wedge m)(w)=1\). Use (5) at \(a\) to set all \(x_i\) values
zero and the values of \(z_i\) to \(l(x_i)u\).
At \(b\) set the values of \(x_i\) to \(m(x_i)v_0\) and those
of \(z_i\) to zero. At the prefix use zeros everywhere.
The translation at step \(k\) is then
\[
                        (0,0,\pi^*(l\wedge m)).
\]
Indeed on the lifts the first map into \(C[2]\) takes values in
the second copy of \(U\), which pairs with the first copy at \(b\).
On \(\iota S\) it vanishes and the second map takes values in the
isotropic second copy.

Consequently this translation preserves **all** the imposed original
history, including the two forms at \(j-1\). Formula (4) makes the
character at \(j\) a function of these data and the auxiliary form
at \(j-1\), and the translation reverses its sign. For the finite
Fourier argument define that function to be zero when orthogonal
lifts do not exist. This exceptional condition is translation
invariant and never occurs on the specified actual history.
The resulting mean is zero in the limit. There are only boundedly
many histories in this calculation.

Thus, given the two starting dimensions, the two strings have
independent uniform alternating transitions at every fixed finite
depth. For a finite prescription it suffices to reach \(b_i\) at
the required step on each side, since the parity prevents any
further decrease. The probability of never reaching \(b_i\) in
the limiting chain is zero, since there is a positive chance of
decreasing from each larger state. The same holds for the pair
by the union bound. Summing over the local families gives (1).

### What is being counted

The simultaneous inputs are the weighted first difference (2)
with a prescribed local reading when the signs differ,
the use of \(Z\) to force the extra coordinates in (5), and the
restricted test (7). The latter is a proof adaptation of Smith I,
not an assertion that the direct sum satisfies its full readiness
hypothesis. The numerical check at 5603 concerns the eigenvalue
input. No empirical sampling of the joint distribution enters the
proof. The [application to rational lines](HECKE_BSD.md)
uses the uniform marked transitions proved here, together with
finiteness, to compare reductions of Mordell–Weil classes.
