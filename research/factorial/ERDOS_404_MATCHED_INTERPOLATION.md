# Sparse Fourier interpolation after paying a prescribed factorial label

At \(p=257\), the actual high digits above **every prescribed low
label** admit simultaneous interpolation at a growing number of
arbitrary distinct frequencies. The logarithm of the cost is
\(o(r)\) at jump depth \(r\). The construction is conditional
on earlier covers in the [polynomial schedule](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps).
It works at each individual multiple of \(p^r\).

The [progression filters](ERDOS_404_PROGRESSION_FILTERS.md)
remove frequencies on an intermediate quotient. Here one zero
on the high group removes **all** the frequency lifts of that
character to the full group. Every mask used by the filter
already matches the same required lower label. The main step
is to propagate a putative small exponential polynomial to many
labels, find two equations at the same new label and eliminate
a term. Only the proof of the existence of this pair uses
repeated sums. For any one primitive character we also obtain
\(p^{\Omega_{p,\alpha}(r/\log r)}\) separated actual phases at
resolution \(p^{-\alpha(r-s)}\), for each fixed \(0<\alpha<1\).

## The statement

Write \(J(v)=v_p(v!)\), \(e(x)=\exp(2\pi i x)\), and use natural
logarithms unless a base is specified. Take \(R\le r<R^3\)
in the schedule starting at \(19\) and iterating by cubing.
Assume the earlier all-label binary covers through \(R-1\)
in their scheduled caps. In particular the assumption includes
boundaries with extra divisibility. The assertion below holds
for sufficiently large \(r\).

For a positive multiple \(N\) of \(p^r\) put
\[
 L(t)=p^{\lceil\log_p(4t/\log_p t)\rceil},\qquad
 W=pL(r),\qquad A=N-W,\qquad w_n=n!/A!\quad(A\le n<N).
\]
Use \(L\) only for large \(t\). Put
\[
 D=J(W-1),\quad Q=p^{D+r},\quad q=p^{D+s},\quad M=p^{r-s},
 \quad 0\le s\le \exp(\sqrt{\log r}),\quad
 m=\lfloor(\log\log r)^{1/4}\rfloor ,
\]
where \(s\) is integral. Thus \(Q=qM\) and \(W=O_p(r/\log r)\).
For a chosen set of sites let \(X_b\subseteq\mathbb Z/M\) consist
of the \(z\) for which a binary mask on these sites has sum
\(b+qz\bmod Q\), using a fixed representative of \(b\bmod q\).

**Theorem (Sparse interpolation in each matched fibre).**
One can choose sites leaving the independent reserve described
below such that for every \(b\) and every \(T\subseteq\mathbb Z/M\)
with \(1\le |T|\le m\),
\[
 \max_{z\in X_b}\left|\sum_{a\in T} c_a e(az/M)\right|
     \ \ge\ p^{-E}\max_{a\in T}|c_a|,\qquad
                 E=O_p\!\left(\frac{m r}{\sqrt{\log r}}\right).       \tag{1}
\]
The bound is uniform in the complex coefficients. The sites
do not depend on \(b,T\) or the coefficients. In particular the
evaluation matrix has full column rank.

We first prove two ingredients for (1). The first uses the true
factorial recurrence. The second converts repeated sums of a
small set into two legal one-use choices.

## A long phase list from sparse masks

The order parameter of \(a\ne0\bmod M\) is \(t=r-s-v_p(a)\),
so the order of its character is \(p^t\). For the next lemma
write \(L=L(t)\) and
\[
                  d=s+J(pL-1).
\]
For \(t\ge\exp(\sqrt{\log r})\) we will also require
\(s=o(t/\log t)\), as ensured by the scale selection below.
Then \(d=\Theta_p(t/\log t)\). Use the band of sites
\([N-2L,N-L)\). From its layer starts (multiples of \(p\))
delete at most \(L^{0.7}\) sites. Deal the remaining starts
cyclically into \(m\) lists in increasing order and take any
one of them. The estimates hold as well for a cyclic deal
on the entire shell \([N-pL,N-L)\) restricted to this band.

**Lemma (Separated phases of repeated sparse choices).**
Suppose \((\log t)^{-1/10}\le\kappa\le 1/100\).
Set \(k=\lfloor t^\kappa\rfloor\) and let \(V\) be the set
of sums of at most \(\lfloor t^{1-\kappa/2}\rfloor\) distinct
sites of the chosen list, including the empty sum. Then
\[
 |V|\le p^{t^{1-\kappa/3}},\qquad
 \{a v/Q\bmod1:v\in kV\}
 \text{ contains }p^{3d}\text{ points separated by }
                  \Delta_t=p^{-t/\sqrt{\log t}}.                    \tag{2}
\]
Here \(kV\) permits repetition, and separation is circular distance.
The phase assertion works for every representative of \(a\).

**Proof.** The first bound follows by counting ordered choices,
since \(O_p(t^{1-\kappa/2}\log t)=o(t^{1-\kappa/3})\).
Put \(K=\lfloor t^{\kappa/4}\rfloor\). Every linear combination
of the listed weights with coefficients from \(0\) to \(K\)
is in \(kV\). Deal copies cyclically to \(k\) boxes, putting
all copies of each site consecutively in the deal. No box
gets two copies of a site, and the total load
\(O_p(LK)\) divided by \(k\) is \(o(t^{1-\kappa/2})\).

Write the sites as \(n_i=N-1-d_i\), \(d_0>\cdots>d_b\), and
let \(x_i\) be the centered phase \(a w_{n_i}/Q\).
Its denominator is exactly \(p^{s+t+J(d_i)}\) since
\(v_p(N-j)=v_p(j)\) for \(0<j\le W\). Write \(U=s+t+J(d_0)\),
so \(U=(1+o(1))t\le 2r\). We can always use Taylor order two.
For \(h_i=d_i-d_{i+2}\) the sum of **any** \(v\) of the \(h_i\)
is \(O_p(mv+L^{0.7})\). Indeed each ordinary gap costs at most
\(pm\) plus \(p\) times the deleted starts in that gap, and
each gap occurs at most twice. The distances from the list to
the band ends have the same single-gap bound.

Use the [cofactor recurrence](ERDOS_404_TAYLOR_ESCAPE.md#an-integer-test-on-irregular-observations)
of order two. The row at \(i\) of its integer matrix \(R_*\)
is supported on \(i,i+1,i+2\), with nonzero end entries,
\[
 R_*\mathbf x\in\mathbb Z^{b-1},\qquad
 |(R_*)_{ij}|\le C_i=2(1+2L)^{2h_i}.
\]
Indeed the three local products of the factors \(T-j\) have a
cofactor relation modulo \(T^2\), which becomes integral on
multiplying by \(x_i\) at \(T=N\). Put \(C=\max_i C_i\).
The product from the first site to the penultimate one has
base-\(p\) logarithm at least \((4-o(1))t\), by the band span
and \(\log_p L=(1-o(1))\log_p t\). Omitting the first site as
well makes no difference to this bound. We therefore have
the two conclusions of the
[separated subset argument](ERDOS_404_PROGRESSION_FILTERS.md#many-separated-values-from-a-sparse-sequence-of-sites).

* For \(0<|z|=p^{o(t)}\) some \(\|zx_i\|\ge 1/(3C)\).
  The initial denominator exponent is between \(U-o(t)\)
  and \(U\), and \(\log_p C=o(t)\), so the real inversion
  test applies with the same order two.
* An integer vector of maximum norm \(p^{o(t)}\) in
  \(\ker R_*\) is zero. Real inversion from the last two
  coordinates bounds each of the first two integers by
  \(p^{o(t)}p^{-(4-o(1))t}<1\), and the trailing coefficients
  propagate the zeros.

These are applications of the proof with the displayed growth
and cofactor bounds. A uniform small maximum gap on the whole
list is unnecessary.

Suppose (2) fails. Choose a maximal sublist whose sums with
digits \(0,\ldots,K\) have pairwise separated phases at
distance at least \(\Delta_t\), with different digit strings
required to give separated points. Its size \(v\) satisfies
\[
             v\le\frac{3d}{\log_p(K+1)}
                       =O_p\!\left(\frac{t}{\kappa\log^2 t}\right).
\]
If \(\theta\) is the column of selected phases, maximality gives
\[
             D_0\mathbf x=M_0\theta+\mathbf a+\mathbf e,\qquad
   \|\mathbf e\|_\infty<\Delta_t,\quad \mathbf a\text{ integral}.
\]
Here \(D_0\) is diagonal with entries in \(\{1,\ldots,K\}\),
and \(M_0\) is integral with entries of magnitude
at most \(K\). Indeed two strings become close on adding
any unselected site. The difference of their digits there
is nonzero, and gives its positive diagonal entry after
exchanging the strings if needed. Use identity rows on
the selected sites.

Clear the at most three denominators separately in each row
of \(R_*D_0^{-1}\), using a diagonal row multiplier \(B_0\)
with entries at most \(K^3\). Put \(H=B_0R_*D_0^{-1}M_0\).
It is integral, with row entries bounded by \(3K^4 C_i\)
and \(\|(H\theta)_i\|\le3K^3 C_i\Delta_t\).
For every minor of order at most \(v\), and also when one
column is replaced by the errors in \(H\theta\) divided
by \(\Delta_t\), the absolute determinant is bounded by
a number \(B\ge1\) satisfying
\[
 \log_p B=O_p\big((mv+L^{0.7})\log t\big)
           =o(t/\sqrt{\log t}).                                    \tag{3}
\]
Use the product of the **individual** row bounds times the
factorial of the minor order. The gap sum above proves the
first estimate. The second uses \(m=(\log t)^{o(1)}\) and
the lower bound on \(\kappa\).

The matrix \(H\) has full column rank. Otherwise a maximal
minor and an additional column give a nonzero integral null
vector \(c\) of norm at most \(B\), taking a coordinate vector
in rank zero. Then \(K!D_0^{-1}M_0c\) is a nonzero integer
vector in \(\ker R_*\), by the identity rows. Its log norm
is \(o(t)\), a contradiction. For an invertible full-column
minor with determinant \(z\), Cramer's rule gives
\[
  1\le |z|\le B,\qquad \max_j\|z\theta_j\|\le B\Delta_t .
\]
In size zero use \(z=1\) and omit the second inequality.
Returning to the site equations gives
\[
        \max_i\|K!z x_i\|
               \le K!(vK+1) B\Delta_t < 1/(3C).
\]
Here \(\log_p(K!)=o(t/\sqrt{\log t})\) and
\(\log_p C=O_p((m+L^{0.7})\log t)\). This contradicts
the first consequence of the recurrence and proves (2).

## Eliminating one character with two actual predecessors

Write \(\pi\) for the low label map modulo \(q\).
The shifts \(V\) in (2) project into the subgroup of order
\(p^d\), by their factorial valuations. We use a coset of
this subgroup, translated to the subgroup when convenient.

**Lemma (Two separated equations at many labels).**
Suppose \(Y\) is a set of labels in such a coset with
\[
                   |Y|\ge \tfrac12 p^{d-t^{1-2\kappa}}.
\]
Assign an arbitrary angle \(f(y)\in\mathbb R/\mathbb Z\)
to each \(y\in Y\). At least \(p^d/|V|\) distinct new labels
\(x=y-\pi(v)\) have two presentations \((y,v)\), \(v\in V\),
for which the angles
\[
                          f(y)+av/Q                                  \tag{4}
\]
differ by at least \(\Delta_t/8\) modulo one.

**Proof.** Write \(\Delta=\Delta_t\). Use as auxiliary coordinates
the label group and a cyclic grid of mesh \(1/Q\) in the circle.
Round each \(f(y)\) to the nearest grid point and thicken it
by the grid interval of radius \(\Delta/16\). Each such interval
has cardinality \(l\asymp Q\Delta\), since \(Q\Delta\to\infty\).
Let \(X\) be the resulting graph with thickened fibres, and
\[
                   B=\{(-\pi(v),av/Q):v\in V\}.
\]
At a label without the two presentations all angles lie within
\(\Delta/8\) of any one of them, so its fibre of \(X+B\) has
size \(O(l)\). At the other labels the bound is \(|V|l\), as a
shift fixes the original label. If the asserted count fails then
\[
           |X+B|\le O(p^d l),\qquad
           |X+B|/|X|\le O(p^{t^{1-2\kappa}}).
\]
By [Petridis, Theorem 3.1](https://arxiv.org/pdf/1101.3507v3)
applied to these nonempty finite sets in an abelian group, some
nonempty \(X'\subseteq X\) satisfies
\[
           |X'+kB|\le O(p^{t^{1-2\kappa}})^k|X'|=p^{o(d)}|X'|
                         \quad\text{as an upper bound}.
\]
Indeed \(k\le t^\kappa\) and \(t^{1-\kappa}=o(d)\).
But a largest fibre of \(X'\) contains at least \(|X'|/p^d\)
points in one short interval. Its \(p^{3d}\) translates from
(2) are disjoint by angular separation, giving at least
\(p^{2d}|X'|\) points. This contradiction proves the assertion.
Only the comparison with \(kB\) uses repetition.

Here is the application of (4). Suppose that at a label \(y\)
a polynomial
\[
                 1+\sum_{a\ne0} c_{a,y}e(a Z/Q)
\]
has modulus at most \(\epsilon\) for every legal sum \(Z\)
with that label on the still available sites. Set aside the
sites for \(V\). For any \(v\in V\) we get the same bound at
\(x=y-\pi(v)\) on the remaining sites, with the coefficient
at \(a\) multiplied by \(e(av/Q)\). Fix a term to eliminate,
with common frequency \(a\) across the labels. If it vanishes
on at least half the input labels, keep just those and use zero
as shift. Otherwise restrict to the nonzero half or more and
take \(f(y)=\arg(c_{a,y})/(2\pi)\) there. When the original
density is at least \(p^{-t^{1-2\kappa}}\), (4) applies.

At a label supplied by the lemma the two new coefficients
\(z_1,z_2\) obey
\[
     |z_1-z_2|\ge(\Delta_t/4)(|z_1|+|z_2|),
\]
by the chord bound, even for different magnitudes. Combine
the two polynomials \(F_1,F_2\) as
\((z_2 F_1-z_1 F_2)/(z_2-z_1)\). The constant stays one,
the designated term disappears and the bound becomes at most
\(4\epsilon/\Delta_t\). In either case the new label density
in the same coset is at least
\[
                          p^{-t^{1-\kappa/3}}.                       \tag{5}
\]
For the zero case use
\(\tfrac12 p^{-t^{1-2\kappa}}\ge p^{-t^{1-\kappa/3}}\).
This operation uses alternative equations. Each individual
mask uses the sparse shifts just once.

## Physical allocation and changes of scale

For a power \(L\) of \(p\) use the shell \([N-pL,N-L)\).
A layer starts at a multiple of \(p\) and has \(p\) sites.
On each sufficiently large shell up to width \(W\) we use
the following disjoint choices.

1. Payment sites cover the entire shell precision
   \(d'=J(pL-1)-J(L-1)\) in units of \((N-pL)!\).
2. On whole layers outside a loss of at most \(L^{0.7}\)
   sites we can use offset zero for the sparse choices in (2),
   template 4 for adding labels, and template 5 as an independent
   reserve. Template numbers are
   [indexed from zero](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#the-finite-third-coordinate).
   The sums from template 4 alone have at least
   \(p^{d'-L^{0.7}}\) distinct labels through the shell precision.

Here are the details from the
[exposed pairs construction](ERDOS_404_POSITIVE_FILTER_CUT.md#the-physical-allocation).
Take \(a'=\log_p(pL)\). The left end is divisible by \(p^{a'}\),
the length is less than \(p^{a'}\), the right end is divisible
by \(p^{\lceil\log_p a'\rceil+2}\), and every interior jump
including the right end is at most \(a'\). We have \(a'<R\).
These are the interior hypotheses of the
[block payment proof](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps).
Use the [sliding cost bound](ERDOS_404_KLOOSTERMAN_JUMP.md#three-choices-of-the-sliding-cut)
at this scale. On marked pieces use the earlier covers, and
on unmarked blocks use the entire startup and just templates
2 and 3 beyond the startup for payment. The cited proof of
coverage of these blocks is local to the interval. The marked
length, block count and total startup length are each
\(L^{0.63+o(1)}\) or smaller. On each usable run the normalized
collision of template 4 is at most \(p^{a'+1}\) through its
own precision by the same subinterval bound. Charge each
omitted jump digit by a factor \(p\) and multiply the upper
bounds. A coincidence must first match the prefix, and then
the probability of the required difference on the next piece
is at most its collision probability by Cauchy–Schwarz.
This gives normalized collision at most
\(p^{L^{0.63+o(1)}}\) on the shell. The support bound follows
by Cauchy–Schwarz, increasing the error exponent to \(0.7\).
The three extra choices on usable layers are disjoint, since
the templates use offsets starting at 2.

Fix these choices once for every sufficiently large shell,
with the shells taken at consecutive powers of \(p\). Allow all
sites at distances less than \(r^{1/10}\) from \(N\). At distances
at least \(r^{1/10}\) the independent
reserve consists of template 5 on the usable layers, which
we exclude from the sites in (1). We may use only part of
the remaining sites as needed. Shell payments concatenate
by forward subtraction and division by the actual factorial
multiplier. The template 4 support counts multiply as lower
bounds on consecutive shells by the first distinct label.

**Proof of the theorem.** Normalize a largest coefficient to
one and shift its frequency to zero. At fixed label \(b\) we
can write the resulting polynomial in the actual sum \(Z\)
using \(e(aZ/Q)\), since the factor \(e(-ab/Q)\) is absorbed
in each coefficient. Choose representatives \(0\le a<M\)
of the differences. Suppose the modulus is bounded by
\(\epsilon\) on all compatible masks. We eliminate the
nonconstant terms in order of decreasing \(t\), except for
a terminal group which an earlier cover handles at once.

First choose an unused range of orders. Set
\(u_0=\lceil\exp(\sqrt{\log r})\rceil\),
\(u_{j+1}=u_j^{20}\). One of the \(m\) disjoint intervals
\((u_j,u_{j+1}]\) for \(0\le j<m\) contains no \(t\) from
the at most \(m-1\) nonconstant terms. Write \(u=u_j\).
Since \(20^m=(\log r)^{o(1)}\),
\(u_m\le\exp((\log r)^{0.6})\) eventually. We have
\(s+u<R\). Keep the last
\[
                            H_0=p^{\lceil10\log_p u\rceil}
\]
sites untouched in all eliminations. They lie within
\(r^{1/10}\) sites of \(N\) and supply a full cover at
depth \(s+u\), since the required cap is at most
\(p(s+u)^9\le H_0\) for large \(u\). For padding, every
interior endpoint has depth \(j'\le\log_p H_0\) and its
distance from the aligned start is divisible by \(p^{j'}\).
Its earlier cap fits. Choosing caps backwards up to the
terminal cap and paying forwards proves the assertion.

Every remaining order to eliminate satisfies \(t>u^{20}\).
In particular \(s=o(t/\log t)\) and \(H_0<L(t)\).
Write these orders \(t_1\ge\cdots\ge t_l\), \(l<m\).
If \(l=0\) proceed directly to the terminal payment. Use
one distinct list of layer starts per term in its shell.
When several terms use the same shell, take different lists
in the cyclic deal of (2). All sparse choices are disjoint
from the payments, the additional labels and one another.

We specify the loss parameters so that we can always supply
the label density in the elimination step. Among the \(m\)
disjoint intervals
\[
 [\gamma,100^m\gamma],\qquad \gamma=1000^{-mi},
                           \quad 1\le i\le m ,
\]
choose one avoiding all the numbers
\(1-\log t_{j+1}/\log t_j\) for \(1\le j<l\).
Put \(\kappa_j=8^{m+2-j}\gamma\). These lie between
\((\log t_j)^{-1/10}\) and \(1/100\) for sufficiently large
\(r\), since \(m^2=o(\log\log r)\) and
\(\log t_j\ge\sqrt{\log r}\). Start a new group at \(j=1\)
and after every gap larger than \(100^m\gamma\).
Let \(D_j=s+J(pL(t_j)-1)\). Work in cosets of the label
subgroups of orders \(p^{D_j}\). They are nested in decreasing
order.

At the start \(j\) of a group, keep any one available equation
at any one current label, initially the prescribed \(b\).
Let \(B=pL(t_j)\) and let \(B'\) be \(pL(t_i)\) for the next
group start \(i\), or \(H_0\) if there is none. Use template 4
on the shells filling \([N-B,N-B')\). Subtracting these shifts
from the chosen label and rotating the coefficients as in (4)
gives equations in one coset at density at least
\[
             p^{-s-J(B'-1)-O_p(B^{0.7})}
                       \ \ge\ p^{-t_j^{1-2\kappa_j}}.             \tag{6}
\]
Indeed the shell losses sum geometrically. For a next group
\(t_i\le t_j^{1-100^m\gamma}\), with
\(100^m\gamma> 2\kappa_j\) by a factor tending to infinity.
The exponent difference times \(\log t_j\) tends to infinity.
For the last group \(H_0\le p t_j^{1/2}\).
These inequalities also ensure that the intervals for the
successive additions of labels are nonempty and disjoint.
Use one equation per label, discarding the other presentations.

Apply the elimination step at \(t_j\). Within a group,
\(t_{j+1}\ge t_j^{1-\gamma}\), and
\[
 (1-\gamma)(1-2\kappa_{j+1})\ge1-\kappa_j/3 .
\]
Thus (5) suffices for the next step, taking a densest smaller
coset within the current coset. This costs no relative density.
Between groups we use (6) afresh. At each step all equations
hold for every realization of their label from the remaining
sites. The untouched payments ensure these sets are nonempty.
No subtraction of equations imposes simultaneous use of their
two preceding masks.

Finally keep any remaining equation. Every surviving frequency
has \(p^{r-s-u}\mid a\). Pay up to \(N-H_0\) on the untouched
shell payments, and vary the last cover through its full
precision. This realizes the requested current label modulo
\(q\) and every one of its \(p^u\) lifts modulo \(q p^u\),
since the multiplier after dividing out its valuation is a
unit. On averaging over these lifts every nonconstant term
vanishes, while the constant is still one. Consequently
\[
                1\le\epsilon\prod_{j=1}^l(4/\Delta_{t_j}).
\]
Since \(t/\sqrt{\log t}\) is eventually increasing, this
proves (1). The argument uses \(p^r\mid N\) throughout, including
in the order-two recurrence. No step requires \(v_p(N)=r\).

## How many separated phases can a matched fibre supply?

**Corollary (Many actual phases for any one character).**
Fix \(0<\alpha<1\). There is \(c=c(p,\alpha)>0\) such that,
for every prescribed \(b\) and every \(a\) of order \(p^t\) with
\(t>\lceil\exp(\sqrt{\log r})\rceil^{20}\), the set
\[
             \{az/M\bmod 1:z\in X_b\}
\]
has at least \(p^{c t/\log_p t}\) points at pairwise circular
distance at least \(p^{-\alpha t}\). Their witnesses can depend
on the character. In particular for primitive characters this
attains the order of the logarithm of the **entire** number
of masks in width \(W\).

**Proof.** Use just one band at \(L=L(t)\), taking every available
layer start in it. Put \(d=s+J(pL-1)\) as before, and use the set
\(V\) of **all** binary sums on these starts. Take
\(\Delta=p^{-\alpha t}\). We first check that for a sufficiently
large **constant** \(K=K(p,\alpha)\), the repeated sum \(KV\)
has \(p^{3d}\) phase values separated by \(\Delta\).
All digit strings with digits \(0,\ldots,K\) are permitted there.

Repeat the maximal sublist argument in (2), now without thinning.
Under failure \(v\le 3d/\log_p(K+1)\). In (3) the determinant
logarithm is bounded by
\[
 C_p\big((v+L^{0.7})\log t+v\log(K+1)\big)
 \le C'_p t/\log_p(K+1)+o_{p,K}(t).
\]
Here the constants outside the error are independent of \(K\),
by the product of individual row bounds, and \(v\log(K+1)=O_p(d)\).
Choose \(K\) so this bound is eventually at most \(\alpha t/3\).
For clarity, the inversion steps still work at this larger bound.
A putative integer kernel vector after clearing denominators has
norm at most \(p^{\alpha t/3+o(t)}\), which is beaten by growth
\(p^{(4-o(1))t}\). The multiplier \(K!z\) in the phase test has
the same bound, leaving a nonzero first denominator of exponent
between \(t-\alpha t/3-o(t)\) and \(U\). Yet the claimed maximum
phase would be at most \(p^{-2\alpha t/3+o(t)}<1/(3C)\).
This proves the repeated-sum assertion.

For template 4 use the shells from \(N-pL\) up to
\(N-H_0\) with \(u=\lceil\exp(\sqrt{\log r})\rceil\) in
the definition of \(H_0\). As in (6), the resulting residual
labels \(y=b-\pi(v_y)\) number at least \(p^{d-o(d)}\),
choosing one template sum \(v_y\) for each. Indeed
\(s+J(H_0-1)+O_p(L^{0.7})=o(d)\). They belong to a coset of
size \(p^d\). For each further label \(x=y-\pi(v)\), \(v\in V\),
fix **one** payment \(P_x\) at \(x\) on the untouched sites.
Every \(v_y+v+P_x\) is legal and has low label \(b\).

Form the thickened graph \(X\) as in (4) with angles
\(av_y/Q\), and the same set \(B\) of shifts, using the new
\(V,\Delta\). If a maximal \(\Delta\)-separated selection in
the asserted matched phase set has size \(H\), intervals of
radius \(\Delta\) about it cover that whole set. At each \(x\)
the graph angles in \(X+B\) before thickening differ from the
matched angles only by the common translation \(a(b-P_x)/Q\).
Thus \(|X+B|\le O(p^d H l)\) with \(l\asymp Q\Delta\), whereas
\(|X|\ge p^{d-o(d)}l\). The same sumset iteration and disjoint
translates of a largest fibre give
\[
                       p^{2d}\le (H p^{o(d)})^K.
\]
It follows that \(H\ge p^{d/K}\) eventually, as claimed.
Only the growth argument uses the repeated sum. The conclusion
concerns legal binary masks at the original label. This packing
does not ensure that the angles reach every arc.

## Consequences at the fixed target

**Corollary (A filter on one label and a bound on the actual tail).**
At any \(b\), choose at most \(m-1\) nonzero high characters.
There is a complex measure of mass one and variation at most
\(m p^E\) on at most \(m\) legal masks with that label, annihilating the
chosen characters and all their lifts modulo \(Q\).
Indeed among the square evaluation matrices on these characters
and the constant choose one maximizing the absolute determinant.
It is invertible by (1). Each polynomial interpolating a single
coordinate vector on these rows has supremum at most one on
\(X_b\), by replacing the corresponding row of the determinant.
Its constant coefficient therefore has modulus at most \(p^E\).
These constant coefficients are the required weights by linearity.
Choose one mask per row. At \(Z=b+qz\bmod Q\),
\[
                e((a+Mj)Z/Q)=e(az/M)e((a+Mj)b/Q).
\]
The second factor is fixed throughout the fibre.
The measure serves only to test support.

Allow an additional independent family of legal sums, all
in one class \(b'\) modulo \(q\). Let \(\eta\) be any law
on their high parts modulo \(M\), with
\(\widehat\eta(a)=\mathbb E e(aZ'/M)\) for such a high part \(Z'\).
Here independence means that every combination with the
interpolation masks is legal. For a missed target use
\(b\) equal to its label minus \(b'\), and let \(z_*\) be
the high target after subtracting the two fixed representatives
and dividing by \(q\). For every \(z\in X_b\), inversion gives
\[
           0=M\eta(z_*-z)
            =1+\sum_{a\ne0}\widehat\eta(a)e(a(z-z_*)/M).
\]
Consequently for any choice \(T'\) of at most \(m-1\)
nonzero characters, including the largest ones in magnitude,
\[
                    \sum_{a\ne0,\ a\notin T'}
                       |\widehat\eta(a)|\ \ge\ p^{-E}.             \tag{7}
\]
This follows by applying (1) to the constant and retained terms.
The remaining characters are counted **after** matching the low
label. There is no sum of absolute values over their individual
lifts in (7).

The additional family can include actual earlier carries.
In the scheduled width \(U_r\ge W\), the prefix before \(A\)
can pay through the valuation of \(A!\) by the same backwards
cap placement at interior ends, all of depth at most
\(\log_p U_r<R\). Fix the required prefix label through that
valuation and express the excesses in \(A!\) units by dividing
out the factorial multiplier including its unit. One may combine
these with reserve masks and take any nonempty common class
\(b'\) of the combined values. For each such choice (7) holds
at the prescribed target if the lift fails.

The reserve within the short window alone gives a common class
of size \(2^{\Omega_p(r/\log r)}\). Take
\(h=\lfloor r/(4\log_p r)\rfloor\) and use only reserve sites
in \([N-h,N-\lceil r^{1/10}\rceil)\). There are
\((29/p-o(1))h\) such sites or more, by summing the omitted
layers geometrically over shells, counting the partial shell
as having at most the loss of its full shell. In \((N-h)!\)
units their subset sums are all distinct modulo \(p^r\).
Indeed at zero the absolute weights increase by factors at
least two, all differences are smaller than \(2h^h<p^r\) in
absolute value, and specialization is exact modulo \(p^r\).
Multiplication back to \(A!\) units preserves distinctness
modulo \(Q\). At most \(p^{s+J(h-1)}\) different low labels
occur, and
\[
                   29/p-\log_2(p)/(p-1)>0 .
\]
Pigeonholing gives the claim.

The estimate forbids a short list accounting for cancellation
with an exponentially small absolute remainder. It leaves open
a broad spectrum whose different terms cancel at the target.
In particular \(m\) grows much more slowly than \(M\), and (1)
does not prove positivity at a specified high residue. In fact
\(2^W=p^{o(r)}<M\) eventually, so using the short window alone
cannot cover the high group. Earlier carries are essential to
any full cover with this cut. The
[base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md) does not
supply the finite bridge to a sufficiently large cutoff.

## Integer checks

Run the [checker](verify_erdos404_matched_interpolation.py) with
assertions enabled from the repository root.

    python3 research/factorial/verify_erdos404_matched_interpolation.py

The checks cover the rational row multipliers, repeated-mask
allocation, angle separation with a common shifted label, scale
inequalities and Fourier rank on actual factorial sites. There are
243 denominator patterns and 12,200 deals in the small tests.

For the last check take \(W=3p,\ r=4,\ s=0,\ q=p^2\) and
\(N=5p^j\) for \(j=4,5,12\). Use one template 4 witness per
low label on the first two layers, and both offset-zero bits
as the sparse pool. For each requested \(b\), combine each of
the four shifts \(v\) with the template witness at \(b-v\bmod q\).
At **all 66,049 labels for each boundary**, these same four
masks give distinct angles from the first mask for at least
one alternative at each of \(a=1,p,p^2,p^3\). All three
four-column tests have rank four at every label, for the lists
\[
             (0,1,2,3),\quad (0,1,p,p^3),\quad (0,p^2,2p^2,p^3).
\]
Indeed the determinant expansion has at most 24 monomials
modulo \(X^M-1\). Any nonzero remainder vanishing at a primitive
\(M\)-th root would be a multiple of the cyclotomic polynomial
with a quotient of degree less than \(M/p\). Its nonzero terms
would therefore come in blocks of \(p>24\). The check is exact
and tests finite ingredients only.
