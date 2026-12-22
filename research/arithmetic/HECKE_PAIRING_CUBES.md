# Higher reciprocity on a cube of quadratic twists

Take the first opposite pair of the 431 cycle. Multiply four disjoint
blocks of four admissible primes in all sixteen ways. If every curve
retains its Selmer plane through the first two pairings, then the
**sixteen third bits sum to zero**. This is the only constraint besides
the zero at the empty product. Conditional on survival, each of the
\(2^{14}\) patterns has limiting probability \(2^{-14}\), in product
order. In particular *fourteen* of the fifteen nonempty twists can
have rank zero and primary group \((\mathbb Z/8)^2\) at once. All
fifteen cannot.

The [growing-dimension result](HECKE_GROWING_PAIRINGS.md)
counts the largest surviving cube both for a partition fixed in
advance and for disjoint blocks chosen after the pairings are known.

Two different principles explain the answer.

* Taking a difference in one direction lowers the pairing height by one.
  Full survival makes the lifts in this comparison interchangeable.
  After \(j-1\) differences only a first pairing remains.
* On an input involving \(d\) blocks, a test at height \(t\) can be
  separated from all tests on proper subproducts when one can choose
  \(t\) distinct primes meeting every one of the \(d\) blocks. For
  constant block size \(s\) this is exactly \(d\le t\le sd\).

The first principle gives an identity on each cube. The second gives
the distribution. The field calculation below gives exact
primary groups over multiquadratic fields of unbounded degree.
Already over \(\mathbb Q(\sqrt{69765281})\) it gives a
[concrete pair of order-eight classes](#an-explicit-quadratic-field-and-a-fixed-curve)
by combining two rational descents.

One can instead fix \(T=A^{(19417)}\) and require *every* rational
character group to be \((\mathbb Z/4)^2\), with rank zero. For
[admissible directions](HECKE_EQUAL_FOUR.md) the group over the
field is the square of a cyclic group-ring module and its exponent
is unbounded. At degree four the maximum is eight. Allowing
[transposition primes](HECKE_SHA_EXPONENT.md) moves the rational
Selmer planes and raises the maximum to \(4[F:\mathbb Q]\) in
every degree, including sixteen at degree four.

## The family and the meaning of probability

Use the notation of [Second pairings](HECKE_PRIME_PAIRING.md).
Let \(E=[1,-1,1,-9,-8]\), \(A=E^{(-17447)}\), \(V=A[2]\).
An admissible prime is positive, is one modulo eight, is a nonzero
square at each of \(431,73,79,239,743\), and makes \(X^3-X-8\)
irreducible. Denote the set by \(\mathcal U_0\). Also consider the
smaller set \(\mathcal P\) where \(B_1(p)=0\) on this plane.
These are fixed Frobenius sets of prime densities \(1/192,1/384\)
respectively, by [the graph count](HECKE_PRIME_PAIRING.md#the-graph-of-two-prime-twists).
We give the probabilities for both conventions.

Fix \(n\) labelled blocks, each of \(s\ge1\) distinct primes, with
no prime reused. Write \(u_i\) for the product in block \(i\),
\(m_I=\prod_{i\in I}u_i\), and \(A_I=A^{(m_I)}\) for
\(I\subseteq[n]\). The \(u_i\) are independent square classes.
We count by \(m_{[n]}\le Y\), or equivalently by the largest
conductor in the family, \(N(A)m_{[n]}^2\). One may assign any
fixed partition of the \(ns\) increasing prime positions to the
blocks, including consecutive groups, or count every labelled
partition. The primes are all in \(\mathcal U_0\) unless specified.
For a fixed partition the denominator, with prime density \(\delta\),
is asymptotic to
\[
       \frac{\delta^{ns}}{(ns-1)!}
       \frac{Y(\log\log Y)^{ns-1}}{\log Y}.
\]
This is the fixed-set count in the graph argument. Allowing all
partitions multiplies it by \((ns)!/(s!)^n\).

By the [graph construction](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero)
all the two-Selmer groups are the same plane \(S\) in
\(H^1(\mathbb Q,V)\). At a new prime \(H^1(\mathbb Q_p,V)=0\)
by the three-cycle action and local duality. At the original places,
including two and infinity, the twist is locally square.
Use [the lifting rule](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order)
\[
 F_t(I)=2^{t-1}\operatorname{Sel}_{2^t}(A_I),\qquad
 B_t(I)(x,y)=2^{t-1}\langle x_t,y_t\rangle_{\rm CT},\qquad
 \operatorname{rad}B_t(I)=F_{t+1}(I).
\]
Here \(x_t,y_t\) are Selmer lifts and the value is read in binary
units. A bit is the value of the alternating form on a basis of
the full plane. After the plane dies we assign no further bits.
Let \(\mathcal E_j\) mean \(F_j(I)=S\) for every \(I\), including
the empty set. Thus \(\mathcal E_1\) is automatic. The point and
torsion calculation in [the quadratic law](HECKE_PRIME_PAIRING.md#reciprocity-on-all-subproducts)
gives a nonzero rational class on \(A\) after replacing a
nontorsion point by a primitive one. It lifts forever. Alternation on
a plane forces \(B_t(\varnothing)=0\) and full survival for all \(t\).

## A difference lowers the height

**Theorem (Higher reciprocity).**
For any disjoint nonempty blocks as above, even of different sizes,
on \(\mathcal E_j\) the function \(I\mapsto B_j(I)\) has Boolean
degree at most \(j\). More precisely, for \(D\cap I=\varnothing\),
\(0\le |D|<j\), put \(K_D=\mathbb Q(\sqrt{u_i}:i\in D)\) and
\[
 R_D=\operatorname{Res}_{K_D/\mathbb Q}A_{K_D},\qquad
 T_D=\operatorname{Sel}_2(R_D).
\]
The two-Selmer space of \(R_D^{(m_I)}\) is \(T_D\), of dimension
\(2^{|D|}\dim S\). It survives in full through height \(j-|D|\).
With \(\pi_D:T_D\to S\) the surjective coordinate sum, its pairing
there is
\[
 B^{R_D}_{j-|D|}(I)=
 \pi_D^*\left(\sum_{J\subseteq D} B_j(I\cup J)\right).            \tag{1}
\]
The same result holds on a fixed higher-dimensional initial space
with all earlier forms zero, using form-valued differences.

**Proof.**
The coefficient module for \(R_D[2]\) is \(V\) tensored with a
regular permutation module of an elementary abelian two-group.
Its augmentation filtration refines to copies of \(V\). Hence it has
no global invariants and zero local \(H^1\) at all admissible
primes, including primes dividing the defining blocks. All the
two-Selmer spaces in the statement are consequently fixed. The
geometric product polarisation and sum of origin divisors descend.
The lifting rule applies to these varieties as well.

Suppose at one step the variety is \(B=R_D\), the current height
is \(k\ge2\), and \(a=u_i\) is a new direction. Suppress a common
remaining twist. Assume both \(B,B^{(a)}\) retain their whole
two-Selmer space \(T\) through \(k\). Pass to
\(R=\operatorname{Res}_{\mathbb Q(\sqrt a)/\mathbb Q}B_{\mathbb Q(\sqrt a)}\).
Write \(T'\) for its two-Selmer space. We claim
\[
  0\longrightarrow T\xrightarrow{\Delta} T'
        \xrightarrow{\pi} T\longrightarrow0,\qquad
  F_{k-1}(R)=T',\qquad
  B^R_{k-1}=\pi^*(B^B_k+B^{B^{(a)}}_k).                       \tag{2}
\]
In the residual sequence the maps are diagonal and sum. There are
no invariants in the quotient, so the diagonal is injective on
cohomology. For the middle kernel its unique preimage is Selmer.
At the original places the quadratic extension splits. At the
added primes there is local vanishing. Elsewhere inertia acts
trivially on the residual sequence, so restriction to inertia
detects the unramified condition also on the preimage.

For the other assertions take paired \(2^k\)-Selmer lifts \(v\)
of \((x,x)\), for every \(x\in T\), and use
\[
 \phi:B\times B^{(a)}\longrightarrow R,\qquad
       (P,Q)\longmapsto(P+Q,P-Q).
\]
In geometric coordinates \(\phi^\dagger\phi=[2]\). The image of
\(v\) in the infinite Selmer group is killed by \(2^{k-1}\)
since \(\phi\) kills the diagonal on two-torsion. Finite Selmer
identifies with the corresponding torsion in infinite Selmer by
absence of global invariants. Thus \(X=2^{k-2}\phi v\in F_{k-1}(R)\)
and \(\phi^\dagger X=(x,x)\), so \(\pi X=x\). The entire diagonal
also belongs to \(F_{k-1}(R)\), by functoriality of the inclusion
\(B\to R\) on lifts. This proves surjectivity and full survival.

For paired lifts \(v,w\) naturality gives
\(2^{k-2}\langle\phi v,\phi w\rangle=2^{k-1}\langle v,w\rangle\).
Every diagonal element pairs to zero against \(T'\) since the
adjoint of the inclusion is trace and \(B^B_{k-1}=0\). Thus the
calculation on these lifts proves (2) on **all** of \(T'\).
This uses [Morgan–Smith, Theorem 1.3(ii) and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
as in [the comparison in Theorem H](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order).
The full-survival assumption is what removes the need to choose
orthogonal representatives in that comparison.

Iterate (2). The fields are disjoint in the successive quadratic
directions, the traces compose, and induction gives (1).
For \(|D|=j-1\) we have a *first* pairing on fixed inputs. Its
change is additive in the remaining blocks. Here the local
qualification in [Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
matters. Take a cup primitive \(\gamma\) for inputs \(x,y\)
unramified outside the original and defining primes, removing
extraneous odd inertia by quadratic characters as in Theorem G.
At an original place the twisting character is trivial. At a
defining prime the character can be unramified nontrivial. Write
\(x=dP\) locally by vanishing and use the coboundary lift of
\(1\otimes P\) in Morgan's (3.5)–(3.6). The contribution is
\(\operatorname{inv}_v(\chi\cup(P\cup y+\gamma))\), linear in
\(\chi\). At each new ramified prime Frobenius minus one is
invertible by the filtration and the contribution is the fixed
single-prime reading of that proposition. This gives additivity
including the previously introduced bad places. Two more
differences therefore vanish. Pullback by \(\pi_D\) is injective,
so all differences of order \(j+1\) vanish. This includes \(j=1\)
with no restrictions of scalars. Boolean inversion proves the claim.

### The fourth difference

Write \(\Delta_i b(I)=b(I\cup\{i\})+b(I)\) for \(i\notin I\).
For \(n=4\), \(j=3\), apply (1) with \(D=\{1,2\}\).
The auxiliary space has dimension eight. On any two fixed lifts
of the original basis its first bits at \(1,u_3,u_4,u_3u_4\)
are \(c,c+v,c+w,c+v+w\). Thus
\[
         \bigoplus_{I\subseteq[4]} B_3(I)
            =\Delta_4\Delta_3\Delta_2\Delta_1 B_3(\varnothing)=0 .
\]
This proves the test on the actual pairings, with no density
exception. It uses full survival even at the last corner.

## The distribution in product order

Put \(m_t=\sum_{d=1}^{\min(t,n)}\binom nd\). The binary coefficient
at \(D\ne\varnothing\) is
\[
 c_{D,t}=\sum_{I\subseteq D} B_t(I).
\]
On \(\mathcal E_t\) one has
\(B_t(I)=\sum_{\varnothing\ne D\subseteq I,\ |D|\le t}c_{D,t}\).

**Theorem (Uniform coefficients).**
For any fixed \(j\ge1\) and \(s\ge j\), in the \(\mathcal U_0\)
population,
\[
 \Pr(\mathcal E_j)\ \longrightarrow\
       2^{-\sum_{t=1}^{j-1}m_t},\qquad
 \Pr((c_{D,j})_{1\le |D|\le j}=v\mid\mathcal E_j)\
       \longrightarrow 2^{-m_j}                               \tag{3}
\]
for every word \(v\). In the \(\mathcal P\) population all first
bits vanish. For \(j\ge2\) start the exponent sum at \(t=2\)
and keep the same conditional law. The survival formula alone
requires only \(s\ge j-1\).

Consequently for any list of subproducts the incidence matrix
with entries \(\mathbf1_{D\subseteq I}\), \(1\le |D|\le j\),
gives the exact limiting support and law. The image is the support,
each value has probability two to the negative rank, and the left
kernel gives every linear relation. There is no additional exclusion
even of a single polynomial. In particular these are all universal
relations in the stated range of block sizes.

### The estimate on one subset

Write \(d=|I|\ge1\). On the twist by \(m_I\) put
\[
 f_{I,t}=\mathbf1_{F_t(I)=S}\,(-1)^{B_t(I)}
\]
with value zero when the bit is unavailable. For each
\(d\le t\le sd\) the mean of this function times **any product**
of bounded functions of the primes on subsets \(J\) not containing
\(I\) is \(o(1)\). Take a bounded number of weights, of modulus
at most one, allowed to depend on \(Y\). In the \(\mathcal P\)
population use this only for \(t\ge2\).

Here are the analytic inputs and the uniformity needed for this
assertion. First count the \(b=sd\) primes of \(I\) alone, in
their inherited order, with cutoff \(X\) on their product. A
weight on a proper subset of the blocks omits every prime of
at least one block. Among the \(b\) prime positions choose \(t\)
active ones meeting every block, including the largest position.
This is possible also at \(t=d\). Each weight can be assigned
to one active position it omits. Multiply together the weights
assigned to the same position. For \(t\ge2\) we may also impose
\(\mathcal P\) instead of \(\mathcal U_0\) by single-prime
indicators, each assigned to another position.

We use the box estimate of [P14, One small prime for each reduction](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
in the proof of [Theorem H](HECKE_PRIME_DEPTH.md#a-fixed-number-of-twisting-primes).
The multiplicative-weight assertion alone would not suffice.
Specifically, in a box of disjoint ordered small prime intervals
and one independent large prime range, freeze the \(b-t\) inactive
small primes. For a character at height \(t\) nontrivial on the
simultaneous translations, with the earlier history prescribed,
the normalised sum against
\(\prod_{\nu=1}^t w_\nu(\mathbf p_{\widehat\nu})\)
is \(o(1)\) uniformly. Our one remaining plane has nonzero
exterior square, and the indicator in \(f_{I,t}\) prescribes
exactly the zero earlier history.

For clarity, the following are the steps in applying that estimate.

1. For the unweighted first step with no frozen primes use
   [Theorem G](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings).
   In the uniform box argument there can also be frozen primes,
   paired comparison primes and auxiliary restrictions. These
   are exactly the moving lists of P14. All frozen twists are
   locally square at the original places. The extra local terms
   use only quadratic labels by the coboundary calculation above.
   The final prime estimate there uses the nested commutator on
   the full set of comparison indices and the two conjugate-class
   estimates of [Thorner–Zaman, Theorems 1.4 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6).
   The element changing the sign fixes quadratic labels and kills
   the input cocycles. P14 checks cancellation of a possible
   exceptional term. Its bounded-degree fields have log discriminant
   \(O_b(1+\log Z)\), \(Z=X^{1/\log\log X}\).
2. At height \(t>1\), Cauchy–Schwarz in the other positions removes
   the first weight. Expanding in the first position gives a diagonal
   of cost at most the reciprocal of its prime count. Off the
   diagonal replace the two values by one comparison pair.
   Their sign product is a height-\((t-1)\) test on a restriction,
   with the old factors kept for the two history indicators.
   The full translation on the enlarged list preserves those
   indicators and reverses the character. This is the orthogonal
   comparison of H, with its zero extension when lifts fail.
   Each surviving weight still omits its assigned position. Thus
   the induction costs no division by a history probability.
3. To pass to the product cutoff let the \(b-1\) small primes run
   in disjoint geometric intervals of ratio \(1+\epsilon\)
   between \(\log X\) and \(Z\), taking the large prime last.
   The omitted tuples have negligible relative mass by the
   harmonic count of P14. On a box replace the last cutoff by
   its minimum. The relative loss is \(O_b(\epsilon)+o(1)\)
   by the prime number theorem in the fixed set. Uniform bounds
   on the other weights suffice. Sum the boxes, then let
   \(\epsilon\) tend to zero. At \(b=1\) use the ordinary prime
   count. The resulting signed sum is \(o(N_b(X))\) uniformly,
   where \(N_b\) denotes the increasing \(b\)-tuple count.

Finally fix the primes **outside** \(I\), of product \(a\).
The remaining cutoff is \(X=Y/a\). Every other weight now omits
a block of \(I\). Ordering relative to the outside primes imposes
only individual intervals. For \(t\ge2\) absorb these as additional
weights. At \(t=1\), \(I\) is one block and the remaining weights
are constant. The same small-prime boxes work by discarding boxes
crossing a fixed interval endpoint, of bounded harmonic mass.
For the largest prime subtract two cutoffs. A cutoff below
\(\sqrt X\) is negligible, and for larger cutoffs the same final
prime bound holds, since \(\log Z=o(\log\sqrt X)\). Equivalently
at \(t=1\) use additivity of first changes and the prime number
theorem for the two fixed first colours of the largest prime.
This covers also \(b=1\).

Summing the unsigned \(N_b(Y/a)\) over the frozen tuples costs
\(O(N_{ns}(Y))\). Indeed, even allowing coincidences this counts
products of \(ns\) primes with boundedly many decompositions.
For products above \(\sqrt Y\) count a largest prime last using
the prime upper bound, and sum the other reciprocal weights.
Smaller products cost \(O_{ns}(\sqrt Y)\). For \(Y/a\) bounded
the \(b\) free primes have finitely many choices and the
\(ns-b\) remaining primes give negligible mass. First taking a
large fixed lower cutoff on \(Y/a\), then sending it to infinity,
proves the asserted mean. In particular one need not assume
that the largest prime of the entire tuple is in the tested subset.

### From the estimate to a joint law

On \(\mathcal E_t\), the values at nonempty subsets of size at
most \(t\) and the coefficients of degree at most \(t\) determine
one another by a triangular binary change of coordinates. We
count **values** first. Impose \(\mathcal E_j\) and prescribe
these values at height \(j\). Process subsets in decreasing
order of cardinality. A subset \(I\) of size \(d\le j\) asks for
zero bits through \(j-1\), followed by one specified bit at \(j\).
There are no tests on larger subsets. Indeed to get
\(\mathcal E_{t+1}\) from \(\mathcal E_t\) one need only require zero
at sizes through \(t\), by higher reciprocity. This proves the
equivalence of the tests inductively starting at \(t=1\).

At the current \(I\), all remaining factors apart from its own
test omit a block of \(I\). For any requested bit \(b'\) use
\[
 \mathbf1_{F_t(I)=S,\ B_t(I)=b'}
    =\tfrac12\mathbf1_{F_t(I)=S}+\tfrac12(-1)^{b'} f_{I,t}.     \tag{4}
\]
The second term costs \(o(1)\) in the original average. The
first drops one requirement and supplies the factor \(1/2\).
Continue down to \(t=d\). The remaining requirement \(F_d(I)=S\)
is automatic in the presence of the proper-subset requirements.
Indeed at any earlier step \(v<d\), once all vertices of this
face survive to \(v\), the \(v\)-th polynomial on the face vanishes
on every proper subset. Its degree is less than \(d\), so it
vanishes on \(I\) too. Induct from \(v=1\). For \(\mathcal P\)
stop at \(t=\max(d,2)\) since the first form is already zero.
This reasoning never assigns an arbitrary bit to a dead plane.

Thus each \(I\) costs \(j-d+1\) fair bits in the first population,
with one saved for a singleton in the second. Summing by height
and dividing by the survival probability gives (3). The proof
for survival alone ends at \(j-1\).

### Exactly what fixed block size gives

There is a useful stronger version when \(s<j\). Set
\(d_0=\lceil j/s\rceil\). For \(j\ge2\) and either population,
keep all coefficients with \(d_0\le |D|\le j\). Write \(M\)
for their number. For any event \(W\) depending on the primes
in the smaller subsets **through a product of boundedly many
indicators, one per subset** of size less than \(d_0\), one has
\[
 \Pr_Y(\mathcal E_j,W,\text{kept coefficients}=v)
        = 2^{-M}\Pr_Y(\mathcal E_j,W)+o(1).                   \tag{5}
\]
Indeed process the large subsets as above and leave all smaller
requirements in the weights. For prescribed coefficients expand
over the finitely many possible smaller height-\(j\) values.
Each specification of the smaller values simply translates the
triangular change of variables. For survival alone the same
elimination stops a step earlier on each large subset. If a
size-\(j\) test was removed, survival on that subset was already
automatic from its proper subsets.

In particular **the homogeneous degree-\(j\) coefficients** are
independently fair on every survival event of positive lower
density, for every fixed \(s\ge1\). For \(s=4\) this gives a
conditional law without further assumptions through \(j=5\).
At five the singleton fifth bits are outside the estimate. At
six even the frequency of the conditioning event involves those
bits. Formula (5) has an absolute error before conditioning and
does not assert a relative estimate for a rare event. Taking
\(s\ge j\) gives the full law at arbitrary height without that issue.

### Arbitrary height with four-prime directions and a moving base

A common twist can supply all the extra primes. This changes
the experiment, since the base curve now varies as well. Choose
\(b\ge1\) additional admissible primes, the **smallest** \(b\)
positions in product order, and let \(v\) be their product.
Use a fixed partition into \(n\) blocks of size \(s\) on the
other positions. Count with \(v m_{[n]}\le Y\). Put
\(B_t^v(I)=B_t(v m_I)\) in twist notation and let
\(\mathcal E_j^v\) refer only to these translated vertices.

For every \(j\le b\), even with \(s=4\) or \(s=1\), (3) holds
with \(m_t\) replaced by \(1+m_t\) and **including the constant
coefficient**. The first bit is again identically zero for
primes in \(\mathcal P\), with the same omission of the first
stage. Thus one may also prescribe zero at the translated origin
at height \(j\) and retain the full nonconstant law.

To prove this, use (2) with the common twist included. At primes
of \(v\) the local cohomology still vanishes, and the extra
term in the first variation is linear just as at a defining
prime. Hence the degree bound holds on this face without any
condition on the opposite face. Now include the empty subset
in decreasing-subset elimination. At \(I\) of size \(d>0\),
each remaining weight may depend on **all** the primes of \(v\),
but it misses at least one of the \(d\) other blocks. For
\(d\le t\le b+sd\) choose a prime in each of these blocks,
including the largest prime of \(v m_I\), and fill out the
\(t\) active positions arbitrarily from \(v m_I\). The choice
of the smallest positions for \(v\) guarantees that the largest
is available even at \(t=d\). The box estimate applies unchanged.
At \(I=\varnothing\) there is just the single twist by \(v\)
and heights \(1\) through \(b\) are available. At \(t=1,d=1\)
any remaining weight on \(v\) omits the largest prime, so use
the same two-colour argument as before.

## Simultaneous primary groups over the rationals

Write \(h_I\) for the first nonzero bit at a vertex, allowing
infinity. If \(h_I=h<\infty\), then
\[
  \operatorname{rank}A_I(\mathbb Q)=0,\qquad
  \Sha(A_I/\mathbb Q)[2^\infty]\simeq(\mathbb Z/2^h)^2 .          \tag{6}
\]
Indeed the successive residual images have dimension two through
height \(h\) and zero thereafter. They count the cyclic summands
of length at least that height, including any divisible part.
The infinite Selmer group is therefore finite of the displayed
type. Apply Kummer. No central value or finiteness conjecture is
used. At the empty vertex we always have \(h_\varnothing=\infty\).

**Corollary (Simultaneous prescription).**
Assume \(2\le n\le s\). Choose any collection \(\mathcal L\) of
nonempty subsets of \([n]\) and prescribe integers \(h_I^*\) with
\[
                    n\le h_I^*\le s|I|\qquad(I\in\mathcal L).
\]
Require \(\mathcal E_n\) and \(h_I=h_I^*\) on the chosen subsets.
The limiting probability in the full admissible population is
\[
    2^{-\sum_{t=1}^{n-1}m_t-\sum_{I\in\mathcal L}(h_I^*-n+1)} .  \tag{7}
\]
In the \(\mathcal P\) population omit \(m_1\). This allows **all**
nonempty vertices at once. In particular for a common prescribed
height \(h\) and \(s\ge h\), simultaneous first failure at \(h\)
on every nonempty vertex is possible exactly when \(h\ge n\)
in the full admissible population.

**Proof.**
In the decreasing-subset elimination, first use (4) at each selected
\(I\) down from its own height through \(n\), before removing its
survival requirements below \(n\). Every other remaining test
still omits a block and all these additional heights are in
\([|I|,s|I|]\). This gives (7). For necessity, a bit which is
one exactly away from the origin has Boolean polynomial
\(1+\prod_{i=1}^n(1+x_i)\), of degree \(n\).

More generally, on \(\mathcal E_j\) for \(n>j\), at least
\(2^{n-j}-1\) nonempty twists must lift further. Indeed \(1+B_j\)
is one at the origin. Choose a highest monomial, of degree \(d\le j\).
On fixing the other coordinates, the sum on each resulting
\(d\)-dimensional face is one. Hence there are at least
\(2^{n-d}\) zeros of \(B_j\), including the origin. Equality
in the claimed bound is attained with positive conditional
probability for \(s\ge j\), by taking
\(B_j=1+\prod_{i=1}^{j}(1+x_i)\) in (3). Thus the sharp maximum
number of simultaneous height-\(j\) failures is
\(2^n-2^{n-j}\).

There is also a version of (7) for a moving base which allows
the directions to contain just one prime each. Use the positions
and cutoff of the [translated cube](#arbitrary-height-with-four-prime-directions-and-a-moving-base)
with \(b\ge n\). Prescribe a first failure \(a_I\) at **every**
translated vertex, including the origin, subject to
\(n\le a_I\le b+s|I|\). In the full population the probability
tends to
\[
        2^{-\sum_{I\subseteq[n]}(a_I-\max(1,|I|)+1)}.          \tag{7a}
\]
Indeed the translated estimate removes one test per height from
\(a_I\) down through \(\max(1,|I|)\) at each subset. All lower
steps on that subset follow from the proper subsets, which are
still required to vanish below \(n\). This only uses a degree
bound on faces where all earlier forms vanish.

### The sixteen vertices

Take \(s=n=4\). The first two layers have respectively four
and ten independent entries on the all-surviving branch. Thus
\(\mathcal E_3\) has relative density \(2^{-14}\), or \(2^{-10}\)
for primes in \(\mathcal P\). Given that event, the third bit is
\[
 \sum_i a_i x_i+\sum_{i<j} b_{ij}x_i x_j+
              \sum_{i<j<k}c_{ijk}x_i x_j x_k .
\]
All fourteen coefficients are independent fair bits. Equivalently
the support on the fifteen nonempty vertices is a uniform even
subset. Its size \(w\) has probability \(\binom{15}{w}/2^{14}\)
for \(w\) even.

One can also stop *all* the remaining nonempty vertices at the
very next step. For a prescribed subset \(Z\) of nonempty vertices
ask for (6) at height four on \(Z\) and height three elsewhere.
Given \(\mathcal E_3\) the limiting probability is
\[
             \begin{cases}
              2^{-14-|Z|} & |Z|\ \text{odd},\\
              0 & |Z|\ \text{even}.
             \end{cases}                                      \tag{8}
\]
To see this, eliminate the largest subsets first as above,
removing a fourth test by (4) wherever requested. At the
four-element subset keep only the third value forced by the
proper subsets and the fourth-difference identity. If it is
inconsistent, the event is empty. Otherwise its prescribed
history through three is automatic on the remaining event.
The other third entries give the fourteen free bits. This
proves (8) even when the sole height-four vertex is the full set.
For any specified singleton \(Z\) the unconditional density
in the full population is \(2^{-29}\).

## An exact group over the multiquadratic field

The character decomposition is only a rational isogeny. Taking the
direct sum of the groups over \(\mathbb Q\) would generally give
the wrong elementary divisors. We determine them in a range where
the exponents increase along the faces.

**Theorem (Integral change of field).**
Use \(r+1\) blocks labelled \(0,1,\ldots,r\), with \(r\ge1\).
Set
\[
 B=A^{(u_0)},\qquad F=\mathbb Q(\sqrt{u_1},\ldots,\sqrt{u_r}),
 \qquad G=\operatorname{Gal}(F/\mathbb Q).
\]
Suppose the first failures \(h_{\{0\}\cup I}=a_I\), \(I\subseteq[r]\),
are finite, \(a_\varnothing\ge r\), and \(a_I<a_J\) whenever
\(I\subsetneq J\). Then \(B(F)\) has rank zero and
\[
 \boxed{\displaystyle
 \Sha(B/F)[2^\infty]\simeq
   \bigoplus_{I\subseteq[r]}
       (\mathbb Z/2^{\,a_I+2|I|-r})^2 .}                       \tag{9}
\]
An exponent of zero contributes nothing. This gives an isomorphism
of abelian groups. The [equivariant pairing](HECKE_EQUAL_FOUR.md#one-relation-determines-the-integral-action)
also gives the action by a single relation. Its proof works
unchanged with \(A^{(u_0)}\) in place of \(T\).

**Proof.**
Let \(R=\operatorname{Res}_{F/\mathbb Q} B_F\).
The character maps give a rational isogeny from the product
of the \(2^r\) indicated twists to \(R\), with adjoint composite
\([2^r]\). By (6), \(R(\mathbb Q)=B(F)\) has rank zero and
\(X=\Sha(R/\mathbb Q)[2^\infty]\) is finite. Indeed the kernel of
the map from \(X\) to the product is killed by \(2^r\) and is
finite by finite-level descent. Kummer and Shapiro identify
\(X\) with the group on the left of (9). We use
[Morgan–Smith, Theorem 4.5 and Example 4.6](https://arxiv.org/pdf/2206.13403#page=13)
for the Selmer identification and compatibility of the pairings.

**Integral character subgroups.**
For a character \(\chi=\chi_I\) of \(G\), the map from the
corresponding twist \(B_\chi\) to \(R\) is the diagonal with
signs \(\chi(g)\) in geometric coordinates. We claim its image
identifies
\[
 \Sha(B_\chi/\mathbb Q)[2^\infty]
       \simeq X^{G,\chi}=\{x:gx=\chi(g)x\ \text{for all }g\}.
                                                                    \tag{10}
\]
Indeed the residual image over \(F\)
is still \(S_3\), since the only possible common quadratic field
is imaginary and \(F\) is totally real. Thus \(B(F)[2^\infty]=0\).
Inflation–restriction identifies global cohomology on the twist
with the signed invariants over \(F\). Under Shapiro this is the
signed diagonal, by evaluation in the identity coordinate.
To descend the local conditions, the original places split
completely. At every added prime the local \(H^1\) is zero at
each precision by the filtration by \(V\). At every other place
the extension is unramified and the good Kummer condition is
unramified, detected on the unchanged inertia group. This proves
the Selmer identification and (10) by passage to the direct limit.

The pairing on \(X\) is perfect, since \(X\) is finite and \(R\)
has its product principal polarisation. It is \(G\)-invariant.
It identifies the signed coinvariants \(X_\chi\) with the dual
of (10). Moreover the norm \(N_G=\sum_{g\in G}g\) maps \(X\)
onto \(X^G\). For the trivial character the adjoint to the diagonal
is trace. It is surjective on the primary groups by injectivity
of (10), perfectness and naturality. Its composite with the
diagonal on the target is \(N_G\). This is the saturation step.

**Two relations over the group ring.**
Put \(\Lambda=\mathbb Z_2[G]\). Since \(\dim X_G/2X_G=2\), choose
a surjection \(\Lambda^2\to X\) by Nakayama and call its kernel
\(Y\). It is free over \(\mathbb Z_2\) of rank \(2|G|\).
The map on invariants is onto by norm surjectivity. Hence
\(H^1(G,Y)=0\), as a regular lattice has zero first cohomology.
It follows that \((Y/2Y)^G=Y^G/2Y^G\) has dimension two.
The binary dual of \(Y/2Y\) has two generators over
\(\mathbb F_2[G]\) and dimension \(2|G|\), so is free. The
regular module is self-dual. Lift a free basis and use Nakayama
and equality of ranks. This proves an exact presentation
\[
              0\longrightarrow\Lambda^2
               \xrightarrow{M}\Lambda^2\longrightarrow X
               \longrightarrow0 .
\]
By right exactness of signed coinvariants and (6), (10), each
specialisation is \(M_I=2^{a_I}U_I\) with
\(U_I\in{\rm GL}_2(\mathbb Z_2)\).

**The integral elementary divisors.**
Index rows and columns of the character table by subsets,
\(H_{J,I}=(-1)^{|J\cap I|}\), and suppress tensoring scalar
matrices with \(I_2\). The integral convolution matrix is
\(2^{-r}H\operatorname{diag}(M_I)H^{\rm tr}\). By inclusion
and exclusion on rows, a unimodular operation, \(H\) becomes
\(((-2)^{|J|}\mathbf1_{J\subseteq I})_{J,I}\). Apply the transpose
operation to the columns of the convolution matrix. Up to signs
block \((J,K)\) becomes
\[
          2^{|J|+|K|-r}\sum_{I\supseteq J\cup K} 2^{a_I}U_I .
\]
Put \(b_J=a_J+2|J|-r\). Each diagonal block is \(2^{b_J}\)
times an invertible matrix by strict increase. Each off-diagonal
entry has valuation strictly greater than \((b_J+b_K)/2\),
since \(2a_{J\cup K}>a_J+a_K\) for distinct \(J,K\).
Pivot on a least \(b_J\). Both eliminations are integral and
each correction in the remaining \((K,L)\) block has valuation
strictly greater than
\((b_K+b_J)/2-b_J+(b_J+b_L)/2=(b_K+b_L)/2\).
This preserves both assertions, so induction proves (9).

### An explicit quadratic field and a fixed curve

**Corollary (A pair of order-eight classes).**
Fix \(T=A^{(19417)}\). For every \(p\in\mathcal U_0\) with
\(B_1(p)=1\) put \(F_p=\mathbb Q(\sqrt{19417p})\). Then
\[
       \operatorname{rank}T(F_p)=0,\qquad
       \Sha(T/F_p)[2^\infty]\simeq(\mathbb Z/8)^2 .
\]
These primes have density \(1/384\) among all primes by Theorem G.
For example \(p=3593\) gives \(F_p=\mathbb Q(\sqrt{69765281})\).

**Proof.**
The [first triple](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
at 3593 is \(100\). In general \(C=A^{(p)}\) has first failure
one by assumption. The [pencil at 19417](HECKE_PRIME_PAIRING.md#the-local-obstruction-at-19417)
gives first failure two on \(T\). The twist of \(C\) by
\(19417p\) is \(T\), so over \(F_p\) the curves are isomorphic.
The prime \(p\) occurs on both sides of this twisting identity.
Disjointness was used to count tuples, but is unnecessary for
(10). Indeed all original places split and at **both** ramified
primes the residual action is unramified with three-cycle
Frobenius, even though \(C\) has bad reduction at \(p\).
Over the ramified quadratic local extension the residue degree
is one, so local vanishing persists there too.

Here is a direct account of the integral step. Both rational
ranks vanish, so the quadratic isogeny gives rank zero and a
finite primary group \(X=\Sha(C/F_p)[2^\infty]\). With \(g\)
the involution, (10) gives
\(X^+=\ker(1-g)\simeq(\mathbb Z/2)^2\) and
\(X^-=\ker(1+g)\simeq(\mathbb Z/4)^2\).
The norm \(1+g\) maps onto \(X^+\), so \(|X|=64\). For
\(x\in X[2]\), \((1-g)x\) lies in \(X^-[2]=2X^-\).
Choose \(y\in X^-\) with \(2y=(1-g)x\). Then \(x-y\in X^+
\subset X^-\), hence \(X[2]=X^-[2]\). Finally \(2X\subset X^-\)
since \(X^+\) is killed by two. Thus \(X\) has two generators
and exponent at most eight, proving the assertion. This example
uses only the rational first and second descents and the
integral descent in (10). It is independent of the higher
distribution estimate.

### A family in every degree \(2^r\)

Take \(n=r\), the common twist \(u_0=v\) with \(b=r+1\)
smallest primes, and prescribe \(a_I=r+1+|I|\). Formula (7a)
works for **every** \(s\ge1\), so even \(2r+1\) twisting primes
in total suffice. The origin costs \(r+1\) bits and each other
vertex costs \(r+2\). For every \(r\ge1\) the specified profile
has limiting probability \(2^{-((r+2)2^r-1)}\) and gives
\[
 \operatorname{rank}B(F)=0,\qquad
 \Sha(B/F)[2^\infty]\simeq
   \bigoplus_{k=0}^r
       (\mathbb Z/2^{\,1+3k})^{\,2\binom rk}.                  \tag{11}
\]
For \(r=3\) the four blocks of four primes, with the first block
occupying the smallest four positions, give a degree-eight field
and the group
\[
       (\mathbb Z/2)^2\oplus(\mathbb Z/16)^6\oplus
       (\mathbb Z/128)^6\oplus(\mathbb Z/1024)^2 .
\]
This sufficient event has probability tending to \(2^{-39}\)
in the full population, also attainable with just seven primes.
If instead one imposes full survival to four on the entire
original cube, (7) gives \(2^{-28-20}=2^{-48}\) for that more
restrictive event with the four full blocks in any fixed positions.
These are lower bounds on the limiting lower frequency of the group,
since other profiles could give it too. Both the field and the curve vary.
Any fixed finite set of primes can be excluded without changing
the law. Thus infinitely many disjoint choices are possible.
All these constructions use quadratic twists with squared conductor
primes over \(\mathbb Q\).

## Checks and boundaries

Run the [checker](hecke-slice-profiles/replay/check_pairing_cubes.py)
from the repository root with Python 3.12.3 and PARI/GP 2.15.4.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_pairing_cubes.py
~~~

It replays the [base point](hecke-slice-profiles/replay/check_pairing_graph.py)
and [first-pairing data](hecke-slice-profiles/replay/check_selmer_line.py)
on the cycle, eight primes and their 28 pairs. It runs the
[pencil and local obstruction](hecke-slice-profiles/replay/check_prime_pairing.py)
at 19417 and checks the twists and splitting conditions over the
explicit quadratic field. The passage from the rational inputs
to the group over that field uses (10). It then tests all
32,768 origin-zero tables on four directions. For each of six
choices of the first two differences it checks the affine test
in the other two directions. Exactly 16,384 tables pass, with
weight counts \(1,105,1365,5005,6435,3003,455,15\) in order of
even weight. It checks the Boolean inversion and exponent counts
through eight directions. Finally it computes the Smith invariants
of 15 integral matrices in the field-change argument for
\(1\le r\le5\), including non-scalar specialisations.

The higher tables and matrices in this replay are finite algebra
tests. No numerical sixteen-curve third descent or sampling of
the limiting law enters the proof. In particular (3) and (11)
are existence results without a named tuple of sixteen primes.
The estimates do not settle the singleton fifth bit on a block
of four primes. No sparsity assertion there follows from the
law for larger subsets.

The sign estimate used here is the three-cycle argument of H and
P14. [Smith I, Definition 4.19](https://arxiv.org/pdf/2207.05674v2#page=33)
uses active positions with identity Frobenius, which these primes
cannot supply. The restriction comparison and weighted estimate
are prior inputs from this project. The additional steps are
full survival in (2), the subset elimination (4), and the passage
from the character groups to (9).
