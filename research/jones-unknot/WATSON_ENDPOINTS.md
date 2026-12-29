# Endpoint restrictions on zero Watson Euler polynomial

Let \(T\) be the preferred quotient of a strong inversion of a knot in
\(S^3\). Assume throughout that
\[
             \varkappa(T)\ne0,\qquad S_T(t)=0.
\]
Use \(\mathbb F_2\) for Khovanov homology unless specified, and take
dimension and Euler polynomials over \(\mathbb Z\). Let \(R_T\) be the
dimension of Watson's stable space and \(2n_1,\ldots,2n_N\) the lengths
of the reduced special components, so \(R_T=2\sum_i n_i\).

**Consequences for realization.**

* **\(R_T\ge12\)** at arbitrary grading span. This uses no divisibility
  conjecture on special lengths. At rank twelve the only half-length
  multisets left by the argument are
  \((2,2,1,1),(2,1,1,1,1),(1,1,1,1,1,1)\).
* If one special contributes half the stable rank, all others have
  forced relative shifts up to reversal. At most one can have length
  two, and then only at a particular interior position. In particular
  **three specials require rank at least sixteen**.
* For **\(R_T\le28\)** at least one component of the zero-surgery
  branch link is an unknot. The other has determinant one and zero
  quadratic Conway coefficient. At rank twelve both component Alexander
  polynomials are 1. For \(R_T\le20\) the other component's Alexander
  polynomial is either 1 or subject to the sparse fibered alternatives
  [below](#alexander-polynomials-at-small-rank).

These are necessary conditions. In particular the list at rank twelve
is not a list of realized examples.

## Two tests on the same endpoint space

The [strong inversion criterion](STRONG_INVERSION_JONES.md#the-lift-and-the-normalization)
and [stable Euler formula](STRONG_INVERSION_JONES.md#extracting-the-relative-euler-polynomial)
give a straight closure with the Jones polynomial of the two-component
unlink and linking number zero. The meridional closure is the unknot.
There is one rational component of slope zero and all specials are
vertical. We use the [special pairing and balance](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths)
and the [curved splitting argument](GEOMETRIC_SPLITTING.md#the-split-limit-and-a-second-order-obstruction).
Write \(u\) for homological degree and \(j=q/2\) for Jones degree.
Use integral coordinates up to an overall shift.

Let \(B_\bullet\) be the straight generator space of the minimal ordinary
Bar–Natan tangle complex \(Y\). It has a homogeneous basis with one
extra generator \(U\) and two ends per special, of degrees
\[
       L_i=(u_i,j_i),\qquad R_i=(u_i+2n_i+1,j_i+2n_i).             \tag{1}
\]
The starts of the elementary two-generator stable blocks are, up to a
common translation,
\[
                 (u_i+2a,j_i+2a),\qquad 0\le a<n_i .
\]
At each start level \(j\) their homological parities balance, by
cancelling the common Euler factor \(1-t^3\). Call a special **short**
if \(n_i=1\). On the basis (1) the leading operator \(P=b_0H_0a_0\)
of the splitting argument takes each short \(L_i\) to \(R_i\) and
vanishes on all other generators.

Here are details justifying the simultaneous grading and basis claims
for mixed lengths. In the reduced cone \(K(Y)\) the
[flag](GEOMETRIC_SPLITTING.md#excluding-all-stable-spans-at-most-four)
is \(\operatorname{im} b_0\subseteq\ker a_0\subseteq B_\bullet(K(Y))\).
The quotient by the kernel consists of the left ends, the image of
the right ends, and the intervening subquotient of the rational pair.
This follows from the two single-\(s\) arrows in each row of each
[displayed special complex](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths).
The flag is intrinsic under graded minimal isomorphisms, as is \(P\).
The latter goes across just the short rows. In cone coordinates
the flag spaces and \(P\) consist of two shifted copies of those on
\(Y\), since the extra term in \(P\) is \(b_0a_0=0\).

Thus in the dimension polynomials for each flag quotient, and also
for the domain modulo the kernel of \(P\), one cancels the same
two-copy factor \(1+xt\) up to a monomial, where \(x\) records \(u\)
and \(t\) records \(j\). Indeed the rows of each special have this
separation, and the first stable class is shifted from the upper left
end by \((1,0)\), independently of length. This gives (1), including
the degrees of the short inputs of \(P\) and their images. Choose
graded bases of these inputs modulo the kernel, take their images as
part of the right basis, and complete inside the flag and kernel.
No identification of individual cone copies with curves is needed.

### The ordinary matching and its missing degree

Specialize the ordinary differential to \(s=0,D_\bullet=1\) at the
straight vertex. Its nonzero entries satisfy
\[
                     \Delta u=1,\qquad \Delta j\ge1.              \tag{2}
\]
Its rank is \(N\) by the
[idempotent calculation](GEOMETRIC_SPLITTING.md#the-ordinary-differential-forces-incompatible-degrees).
We need the additional fact that the single surviving class has
**the same homological degree as \(U\)**.

Use the normalized cube with \(u=|v|-n_-\), as in
[KWZ, *On mutation invariance in Khovanov homology*, v1, §2.2 and Proposition 2.37](https://arxiv.org/pdf/2602.23442).
In this normalization the rational summand is \(K(A)\) without a
homological shift, where \(A\) is the trivial straight tangle.
Indeed pairing with the crossingless meridional cap gives the same
bigraded unknot homology as for \(A\). The special summands have
acyclic cap pairing, and the rational summand alone accounts for
the unique class. The rational flag subquotient of \(K(A)\) consists
of the two cone copies of the degree-zero straight generator. Hence
\(u(U)=0\).

For the surviving idempotent colouring close straight. On each component
the colour changes at every crossing passage. To identify its smoothing,
checkerboard-colour the regions and orient each strand so that the
region to the left determines its edge colour. This is possible by
choosing the initial direction on each component, since the region
colour on the left also changes at every passage. At a crossing
the oriented smoothing pairs equal colours. In fact the two incident
half-edges of a smoothing pair comprise one incoming and one outgoing
edge bounding the same sector. Thus the unique compatible resolution
is the oriented resolution for some orientation of the link. Reversing
one component interchanges the signs of its mixed crossings, of which
equally many have each sign by linking number zero. So \(n_-\) is
unchanged. The oriented state uses the 1-resolution at exactly the
negative crossings, giving \(u=0\) as required.

A square-zero matrix of rank \(N\) here has a matching of \(N\)
nonzero entries with **disjoint vertices**, leaving just one vertex
in the surviving degree. To see this, in each homological degree choose
a subset of the given basis projecting to a basis modulo the kernel.
Their images are a basis of the next boundary space. In the next
degree the chosen sources span a complement to the kernel, so
projection off those source coordinates is injective on the boundary
space. Select a nonsingular minor there and a nonzero permutation term.
Doing this in all degrees uses no vertex twice and leaves the homology
multiplicities uncovered.

Consequently the \(2N\) ends alone admit a pairing by adjacent
homological degrees. At least \(N-1\) pairs obey (2). If \(U\) is
matched, replace it in its pair by the uncovered end of the same
homological degree. Only this replacement pair can violate the
\(j\) condition. If it does, the original arrow involving \(U\)
still satisfies (2).

### The splitting test

Write \(L_s,R_s\) for the spans of the short left and right ends and
\(m=\dim L_s=\dim R_s\). Denote coordinate projection by \(\pi\).
The [scalar differential and cycle obstruction](GEOMETRIC_SPLITTING.md#the-split-limit-and-a-second-order-obstruction)
give \(C^2=0\), \(Q(\ker C)\subseteq\operatorname{im} C\), and
\[
   C:\quad (\Delta u,\Delta j)=(1-2i,-i)\quad(i\ge1),\qquad
   m\le\operatorname{rank}(C|_{L_s})+
                      \operatorname{rank}(\pi_{R_s}C).             \tag{3}
\]
Indeed \(\pi_{R_s}Q|_{L_s}\) is invertible. Its leading term \(P\)
identifies the bases, increasing \(u\) by three, and every correction
increases \(u\) by strictly less. Apply this injection to the kernel
of \(C|_{L_s}\) to obtain the inequality. In particular a short left
end with no possible outgoing scalar arrow requires an incoming
scalar arrow at its own right end, by applying \(Q\) to that basis
element.

We can reverse a configuration by negating both degrees, exchanging
left and right, and transposing the matrices. This preserves (2),
(3) and the missing-degree rule. In particular the two ranks in (3)
are interchanged. The starts in any one special reverse order up to
a common translation across specials, since its last start differs
from its right end by \((3,2)\).

## When one special supplies half the rank

Suppose one half-length equals the sum of the others, denoted by \(n\).
Write the remaining half-lengths in order as \(a_1,\ldots,a_r\), with
\(r\ge2\) by the [two-component exclusion](ZERO_WATSON_EULER.md#a-knot-filling-restricts-cancellations).
Set \(p_i=\sum_{k\le i}a_k\) and \(p_0=0\).

Translate the long special's left end to \((0,0)\). Balance requires
every other special to have odd starting \(u\). Its starts and those
of its companions must partition the long progression
\(0,2,\ldots,2n-2\) in \(j\). This defines their order. Write the ends
as
\[
 \begin{array}{ll}
 X=(0,0), & X'=(2n+1,2n),\\
 Y_i=(b_i,2p_{i-1}), & Y_i'=(b_i+2a_i+1,2p_i).
 \end{array}
\]
We claim that up to reversal the shifts are forced to be
\[
                         b_i=2(n-p_i)-1.                         \tag{4}
\]

In the endpoint pairing from (2) orient every pair by increasing \(u\),
including the possible replacement. The sum of even degrees minus the
sum of odd degrees is
\[
          -(2n+1)+\sum_i(2a_i+1)=r-1.
\]
There are \(r+1\) pairs, so precisely \(r\) point from odd to even,
and one from even to odd. Among ordinary arrows of the first type,
the only possibilities are \(Y_i\to Y_k'\) for \(i<k\).
Indeed \(X'\) cannot be a source and \(X\) cannot be a target by
their extreme levels, and \(i=k\) has too large a homological jump.
At most \(r-1\) such arrows are disjoint. Thus one odd-to-even pair
must be the replacement. The other \(r-1\) arrows are forced to be
\(Y_i\to Y_{i+1}'\), by starting with the last eligible source and
working backwards.

The four remaining ends are \(X,X',Y_r,Y_1'\). The two ends of the
long special cannot pair since their homological distance exceeds one.
Up to reversal the ordinary even-to-odd arrow is \(Y_1'\to X'\)
and the replacement is \(Y_r\to X\). This gives \(b_r=-1\) and
\(b_i=b_{i+1}+2a_{i+1}\), proving (4). The original arrow with \(U\)
has to be \(U\to X\) or \(Y_r\to U\). Thus in these translated
coordinates
\[
       u(U)=-1,\ j(U)<0 \qquad\text{or}\qquad
       u(U)=0,\ j(U)>2p_{r-1}.                                  \tag{5}
\]

We now bound the short specials. In (4) the right degrees are
\(u(Y_i')=2(n-p_{i-1})\). Among the small ends \(Y_i,Y_i'\), a
scalar arrow cannot go out of a left end or into a right end.
Indeed same-side parities coincide, and an arrow \(Y_i\to Y_k'\)
would require \(p_{i-1}>p_k\) and hence \(b_i<u(Y_k')\),
whereas scalar arrows decrease \(u\). Equation (5) precludes
\(Y_i\to U\) and \(U\to Y_i'\) by parity or degree. For a short
special the only possibilities relevant to (3) are therefore
\[
 \begin{array}{lll}
   Y_i\to X     &\Longrightarrow n-p_i=2p_{i-1}
                 &\Longrightarrow n=3p_{i-1}+1,\\
   X'\to Y_i'   &\Longrightarrow p_{i-1}+1=2(n-p_i)
                 &\Longrightarrow 2n=3p_{i-1}+3 .
 \end{array}                                                       \tag{6}
\]
The two alternatives require distinct residues of \(n\) modulo three,
and each specifies a unique prefix sum. Neither admits the first or
last position for \(n\ge2\). Thus there is at most one short special
and it must be interior. With exactly three specials, balance always
puts one alone on one sign, so this applies with \(r=2\). Both
\(a_i\) are then at least two, giving \(R_T=4n\ge16\).

## Rank eight at arbitrary span

The [general balance and matching bounds](ZERO_WATSON_EULER.md#a-knot-filling-restricts-cancellations)
give \(4\mid R_T\), \(R_T\ge8\) and \(N\ge3\).
For \(R_T=8\) the preceding argument removes \((2,1,1)\).
This leaves four short specials.

By balance and the [span bound](GEOMETRIC_SPLITTING.md#excluding-all-stable-spans-at-most-four)
the starts occur in two pairs at \(j=0,k\) with \(k\ge2\), after
translation. Each block has span three. Let \(I,J\) be the respective
two-element sets of starting homological degrees, each with one
element of each parity. Each right end adds \((3,2)\).

An ordinary arrow among these ends must go from the low pair or its
right ends to the high pair or its right ends. Within either group
a left-to-right arrow would require two starts differing by two,
which is impossible. The other direction between groups is excluded
by \(k\ge2\). The three required disjoint arrows give a multiset
intersection of size at least three between
\[
                  (I+1)\sqcup(I+4),\qquad J\sqcup(J+3).
\]
This implies \(J=I+1\). If \(I+1\) and \(J\) were disjoint, one
element of \(I+1\) and its translate by three would both have to
match across the two layers. This would require two elements of
\(J\) differing by six. Otherwise remove a common base element and
its translate from both multisets. The two remaining base elements
have the same parity, and a remaining match forces equality since
they cannot differ by three.

Now the left-to-left and right-to-right blocks of \(C\) vanish.
Indeed a high-to-low arrow would require \(x'-x=2-2k\) for two
elements of \(I\), an impossible nonzero even difference.
A left-to-right arrow is possible only for \(k>2\), from a high
left end indexed by \(x+1\) to a low right end indexed by \(x'+3\).
Equation (3) gives \(x-x'=2k-3\), allowing at most one entry.
Finally the right-from-left block of \(C^2=0\) reduces to the product
of the blocks \(U\to R_s\) and \(L_s\to U\). Since \(U\) is
one-dimensional, at least one of these blocks vanishes. The two
ranks in (3) thus sum to at most \(2\cdot1+1=3\), contradicting
\(m=4\).

This proves the rank bound. At rank twelve balance partitions the
half-lengths into two sides of sum three. A side consisting of just
3 is excluded by (6) or the two-component exclusion. Each side
is therefore \(2+1\) or \(1+1+1\), giving the three multisets stated
above.

## The component knots

Let \(K_1,K_2\) be the component knots of the straight closure, with
reduced ranks \(\rho_i\). Write \(a_2(K)\) for the quadratic Conway
coefficient, equivalently \(\Delta_K''(1)/2\) for the symmetric
Alexander polynomial with \(\Delta_K(1)=1\). These are invariants of
the **components**, separate from the Alexander test on the lift.

First
\[
                        a_2(K_1)+a_2(K_2)=0.                       \tag{7}
\]
Indeed apply [Murakami, *On derivatives of the Jones polynomial*,
Theorem 2](https://da.lib.kobe-u.ac.jp/da/kernel/E0034631/E0034631.pdf#page=2)
to the link and the two-component unlink. Both linking numbers are
zero and the polynomial values agree identically. The difference of
the second derivatives at 1 is \(12(a_2(K_1)+a_2(K_2))\).
Mirroring the skein convention has no effect on the conclusion.

The [component calculation](GEOMETRIC_SPLITTING.md#reading-the-obstruction-from-reduced-curves)
gives \(\rho_1\rho_2=1+2N-2\operatorname{rank}C\).
Separate the starts by the parity \(\epsilon\) of \(u_i\). Let
\(N_\epsilon\) count specials on that side and \(m_\epsilon\)
count the short ones there. The leading-term argument for (3)
applies to each parity separately. Both \(C\) and \(Q\) reverse
homological parity. For \(C\) this follows from (3), and for \(Q\)
from its expression \(V+W+bHa\), with each single coefficient
changing \(u\) by an odd number. A short right end has the opposite
parity from its left end. Thus if \(c_\epsilon\) is the rank of
\(C\) on the **whole** parity-\(\epsilon\) domain, the two ranks
in (3) restricted to short pairs starting in that parity are each
at most \(c_\epsilon\). In detail the projection to those right ends
sees only images of parity-\(\epsilon\) inputs. Hence
\(m_\epsilon\le2c_\epsilon\).

Balance assigns exactly \(R_T/4\) elementary starts to each parity.
Each nonshort special uses at least two of them. Therefore
\(2N_\epsilon-m_\epsilon\le R_T/4\), giving the rounded bound
\[
 \begin{split}
 \rho_1\rho_2
 &\le 1+2\sum_{\epsilon=0,1}
                \big(N_\epsilon-\lceil m_\epsilon/2\rceil\big)\\
 &\le 1+4\lfloor R_T/8\rfloor.                                  \tag{8}
 \end{split}
\]
The first bound is also at most \(1+2N-m\). In particular (8)
gives 5, 9 and 13 as upper bounds for ranks 12, 20 and 28.
The reduced ranks are odd by the Euler characteristic at 1. The
rational ranks are also odd and bounded by the mod-two ranks by
universal coefficients. A nontrivial knot has rational rank at least
three by [Kronheimer and Mrowka, Corollary 1.3, Proposition 1.4 and
the argument between them](https://arxiv.org/pdf/1005.4346).
Rational rank three forces a trefoil by
[Baldwin and Sivek, v2, Theorem 1.4](https://arxiv.org/pdf/1801.07634),
where the integral dimension is the free rank as in their proof.

If \(\rho_1\rho_2<15\), two nontrivial component knots would both be
trefoils. Either handedness has \(a_2=1\), contradicting (7). So one
component is unknotted and the other, say \(K\), has \(a_2(K)=0\).
The Conway substitution \(z=t^{1/2}-t^{-1/2}\) gives
\(\Delta_K(-1)\equiv1\bmod16\), since \(z^2=-4\) there. Moreover
\[
         |\Delta_K(-1)|\le \|\Delta_K\|_1\le \rho_K
\]
by [Kronheimer and Mrowka, Corollary 1.5](https://arxiv.org/pdf/1005.4346)
and universal coefficients. Hence \(\Delta_K(-1)=1\). This applies
when \(R_T\le28\) by (8), and more generally whenever \(1+2N-m<15\).
For the [specific models \(Y_n\)](GEOMETRIC_SPLITTING.md#testing-the-longer-formal-models)
with \(n\ge2\) it applies for every \(n\) since \(N=4\).

## Alexander polynomials at small rank

Suppose \(a_2(K)=0\) and \(\rho_K\le9\), as for the other component
at \(R_T\le20\) or for any of the specified \(Y_n\) above. Put
\(E_d=t^d+t^{-d}-2\). Besides \(\Delta_K=1\), the only possibilities
are the following necessary forms. In each nonconstant case \(K\)
is fibered of genus \(g\).

| \(\Delta_K\) | Restrictions | Minimum \(\rho_K\) |
| --- | --- | --- |
| \(1+E_a+E_{g-1}-E_g\) | \(a^2=2g-1,\ 0<a<g-1\) | 7 |
| \(1-E_a-E_{g-1}+E_g\) | same | 9 |
| \(1\pm(E_g+E_a-E_{g-1}-E_b)\) | \(b^2-a^2=2g-1,\ 0<a<b<g-1\) | 9 |

To prove this, write \(\Delta_K=1+\sum_{d>0} c_d E_d\). Then
\[
    \sum d^2c_d=0,\qquad
    2\sum |c_d|+\left|1-2\sum c_d\right|\le9.
\]
There are at most four signed squares counted with multiplicity.
One or two cannot give a nonempty reduced relation. With three,
two squares sum to a third, and the central coefficient is \(-1\)
or 3. With four, the central coefficient must have absolute value
one and \(\sum c_d\) is even, hence zero. Thus two squares sum to
two others. In either case the largest index \(g\) occurs only
once. Two copies of the largest square would exceed the opposite
sum in the four-term case.

Here the next index \(g-1\) must actually occur. To justify this
step, use complex instanton knot homology \(KHI\). By
[Kronheimer and Mrowka, Corollary 1.3, Proposition 1.4 and the
argument for Corollary 1.5](https://arxiv.org/pdf/1005.4346)
its dimension is bounded by the rational reduced Khovanov rank,
and its Alexander-graded Euler coefficients give the Alexander
polynomial up to overall sign. Extension from rational to complex
coefficients preserves dimension. Use
[Baldwin and Sivek, v2, §1.2, equations (1)–(2) and Theorem 1.7](https://arxiv.org/pdf/1801.07634)
for symmetry, genus and fiberedness detection and next-to-top
nonvanishing.

In the nonconstant cases the coefficient norm is at least seven.
An excess over an absolute coefficient in any positive Alexander
degree would cost at least two dimensions there by parity and two
more in the negative degree by symmetry. Thus all positive degrees
have exactly the absolute coefficient dimensions. In particular
\(g\) is the genus, the top dimension is one, and \(K\) is fibered.
The ambient manifold \(S^3\) satisfies the hypothesis of Theorem 1.7
for this positive genus. Since \(g>1\), nonvanishing in degree \(g-1\)
forces a nonzero coefficient there.

The three-square relation now gives the first two rows. In the
four-square relation \(g-1\) has to occur on the side opposite \(g\),
by size. If it occurred twice there, the remaining square would
satisfy \((g-2)^2-a^2=2\), impossible modulo four. This gives
the last row. In particular a nonconstant polynomial in the table
has genus at least five. For the first two rows \(a\) is odd and
at least three. In the last row \(g\le4\) would give \(b\le2\)
and no solution.

In particular when \(R_T=12\) the rank bound (8) gives
\(\rho_K\le5\). None of the nonconstant rows is possible. Thus
**both component Alexander polynomials are 1**. If the remaining
component is nontrivial, its reduced rank is five since rank three
would give a trefoil. Its instanton knot homology then has dimensions
\(2,1,2\) in Alexander degrees \(-g,0,g\) and vanishes elsewhere,
where \(g>0\) is its genus. Indeed the top dimension is positive
and even, its negative counterpart is equal, and the central
dimension is odd. Together they already cost five.

## Remaining realization problem

The rank-twelve multisets above all require short specials. The
first surviving rank under the extra assumption that all lengths
are divisible by four is still sixteen. For the formal \(Y_2\)
there must be an unknot and a nontrivial component of rank seven
or nine, now with the restrictions (7) and the displayed Alexander
alternatives including 1. Neither a compatible component pair nor
a formal complex by itself supplies a tangle diagram. The existence
of any nontrivial preferred quotient with \(S_T=0\) remains open
in this argument.

These are internal written proofs. No crossing-number enumeration,
independent verification, formal verification or external review
is claimed.
