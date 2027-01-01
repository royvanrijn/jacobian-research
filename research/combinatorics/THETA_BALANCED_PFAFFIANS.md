# Optimal fixed-order distances on the entire three-cycle family

The third bit gives relative minimum distance tending to **\(105/256\)**
at rate **\(1/128\)**. Eight translated readings of each four-space
suffice. Every message occurs, including the zero matrix and all
low-rank matrices. Every prime in
\[
 \mathcal Q_-=\{q\nmid862:\ q\text{ prime},\ q\equiv3\bmod4,
                X^3-X-8\text{ irreducible modulo }q\}
\]
gives a word. The law is exactly uniform in relative natural density
for each design, also in each compatible fixed reduced progression.
This population has density \(1/6\) among primes.

For **every fixed** \(s\ge2\) one can attain
\[
 \Delta_s=(1-2^{-2s})P_s,\qquad P_s=\prod_{j=1}^s(1-2^{1-2j})
\]
with a common positive rate \(2^{-21}\). The number of fixed primes is
\(O(4^s\sqrt n)\), with \(O(\sqrt n)\) factors per reading. Thus the
supremum with square-root pools is
\(\Delta_\infty=0.419422441795\ldots\). We also attain that limit
along a single sequence with **any diverging multiplier** on the
square-root pool bound. [The bounded multiplier at the limit](#the-pool-at-the-limit)
remains open.

The key is to average over offsets **inside** a word. A block then
hides some entries of the starting matrix from its distance function.
In dimension four we can hide all six for rank-two changes. In higher
dimension we hide six entries per block and arrange that the other
entries across all blocks require only \(o(n)\) bits to describe.

## Realizing translated restrictions

Use the [signed three-cycle theorem and (3)–(5)](THETA_THREE_CYCLES.md#reading-one-form-on-many-supports)
at 431. Write \(c\) for the integral level-1724 coefficients there.
Take the fixed primes from \(\mathcal P_1\) of that note. On an edgeless
core \(W=\mathbb F_2^t\) the actual first pairing \(B=B_W(-q)\)
is uniform on \(\operatorname{Alt}(W)\). One may take the zero-offset
core so its entries are the three-prime bits. We never need to read them.
All vector spaces below are binary.

Given \(n\) specified \(l=2s\) dimensional subspaces with bases and
specified alternating offsets, we can read each
\[
                   p(B|_V+A),\qquad p=\operatorname{Pf},
\]
as one bit. Choose \(m_0=\lceil 2^l(t+2t^{2/3})\rceil\) uniform
independent helper rows on \(W\), with \(n\) polynomial in \(t\).
For each listed \(V\) the count killing \(V\) has mean
\(\mu=m_0 2^{-l}\). It exceeds \(t+t^{2/3}\) simultaneously for
all listed spaces with probability tending to one. Indeed for a
binomial count \(C\), \(\mathbb E\exp(-z(C-\mu))\le
\exp(\mu z^2/2)\) for \(z>0\), by \(e^{-z}\le1-z+z^2/2\).
Use \(z=t^{2/3}/\mu\) and a union bound. Conditional on the indices
of the rows killing a given \(V\), those rows are independent
uniform in \(V^\perp\). If the count is large enough, the probability
of failing to span is at most \(2^{-t^{2/3}}\) by testing all nonzero
dual functionals. Another union bound gives a list from which each
space can take \(t-l\) rows forming a basis of its annihilator.

Also take \(b=\binom l2+\lceil\log_2(4n)\rceil\) alternating forms
on \(W\) whose restrictions span on each listed space. Independent
uniform forms work with positive probability by testing every nonzero
dual functional on each space, with failure bound
\(n2^{\binom l2-b}\). Every offset is a subset sum after restriction.

Use the [helper insertion](THETA_THREE_CYCLES.md#arbitrary-planes)
and then [matched auxiliary pairs](PFAFFIAN_DISTANCE.md#matched-auxiliary-pairs)
for the \(b\) generators, with no pivot. More explicitly, on the
reference twist choose independent helpers (no mutual edges) preserving
the core pairing on the common row kernel. Each new pair has just its
own edge, with no edges to helpers or core. Require its primes in
order to be one modulo eight and all earlier primes and \(13\bmod431\).
Prescribe zero insertion change on the core for the first, and the
generator on the core when inserting the second after its partner.
[The manuscript](../../unpublished/universal-binary-codes/main.tex),
§§8.2–8.3, gives the single-space law with the full row prescribed.
The second row detects the partner and kills the core.

These same changes apply on \(V\) with the chosen helpers and earlier
complete pairs present. In the comparison for each insertion the
classes on \(V\) have zero auxiliary components, satisfy the helper
rows and vanish locally at the inserting vertex. Its character splits
at two, infinity and all preceding vertices. At 431 the base units
become squares in the unramified quadratic extension. Elsewhere the
good unramified conditions agree. Thus the same local lifts work as in
the matched-pair proof. Finally the signed theorem compares the changes
under twisting by \(-q\) on this intersection with the core, for every
\(q\in\mathcal Q_-\).

The helper columns are independent and every matched edge is invertible,
so the old kernel is precisely \(V\). With \(j\) selected pairs, the
fixed support \(S\) has size \(2t-l+2j\), even. Equation (4) of the
three-cycle note reads
\[
             \frac{c(q\prod_{p\in S}p)}{2^{t+j}}\bmod2
                            =p(B|_V+A).                         \tag{1}
\]
The exponent is \((|S|+l)/2\), giving layer \(s+1\) relative to
the normalization \(2^{|S|/2}\). All indices are squarefree.
The pool has \(t+m_0+2b\) fixed primes. No prime-height bound is used.

For length \(n\) and limiting rate \(R\) take \(t\) largest with
\(K=\binom t2\le Rn\). Then \(K/n\to R\). We use complete blocks
and repeat any reading in the bounded remainder. Positive minimum
distance between all \(2^K\) messages gives injectivity, hence mass
\(2^{-K}\) per word. The image is **not affine**. Every marginal
has probability \(P_s\) of one by uniform restriction, strictly between
zero and one half, impossible on a uniform affine space.

## From 64 translations to eight

**Theorem N1 (The third bit).**
At \(R=1/128\), (1) with \(l=4\) gives \(d/n\to105/256\).
Eight is the minimum block size for exact half disagreement at every
starting matrix and every nonzero rank-two local difference.

Write \(Q(M)=M_{12}M_{34}+M_{13}M_{24}+M_{14}M_{23}\) and
\([M,D]=Q(M+D)+Q(M)+Q(D)\). The polar form is nonsingular.
In the block of all 64 translations the difference at offset \(A\)
is \(Q(D)+[M,D]+[A,D]\). Thus any nonzero local step flips 32 bits.
For a global step \(f\wedge g\) of rank two and four independent
uniform vectors of \(W\) sampled with replacement, the restriction
is nonzero with probability \(15\cdot14/256\), by independence of
the two rows of evaluations. This gives \(105/256\) after halving.

To preserve this balance for rank two we only need the characters
\((-1)^{[A,D]}\) to sum to zero for all 35 rank-two \(D\). In
particular, let \(D\) range over the three-dimensional space supported
on edges incident to vertex 1. Its nonzero members have rank two.
Fourier inversion forces equal multiplicity on all eight values of
\((A_{23},A_{24},A_{34})\), proving the lower bound. Conversely equality
forces pairwise nonsingular differences. Indeed every rank-two
difference could be put in position 12 by a change of basis and would
repeat one triple. The Pfaffian is invariant under binary basis changes,
and every rank-two \(D\) can be put in the same position. Thus pairwise
nonsingular differences also suffice at size eight, since the triples
are then distinct in every basis.

Use the following set in lexicographic upper-triangle order, bit 0
first. The masks in decimal are
\[
             \mathcal A=\{0,12,22,27,39,41,53,58\}.             \tag{2}
\]
This is a binary Kerdock set in the sense of
[Kantor, §2, p. 75](https://pages.uoregon.edu/kantor/PAPERS/ExpNumKerdockCodes.pdf#page=2).
We use the set of matrices as offsets. The code and distance argument
here concern evaluations of translated Pfaffians. To check (2), its
seven nonzero vectors have \(Q=1\) and pairwise polar products one
by substitution. Their Gram matrix has rank six and only the all-ones
relation. Thus the 28 unordered pair sums are distinct and exhaust
the rank-four matrices.

For rank-four \(D\), put \(S_D=\sum_{A\in\mathcal A}(-1)^{[A,D]}\).
Then
\[
 S_D^2=8+2\sum_{Q(X)=1}(-1)^{[X,D]}=16 .
\]
Indeed \(\sum_X(-1)^{Q(X)+[X,D]}=8(-1)^{Q(D)}\) by translation
and the count \(36-28=8\). Consequently adding an independent
uniform common shift to (2) gives fractional disagreement \(1/4\)
or \(3/4\) with equal probabilities for this \(D\), regardless of
the starting matrix. The shift leaves the rank-two balance exact.

### Simultaneous distance estimate

Sample \(N=\lfloor n/8\rfloor\) independent blocks with uniform
four-frames and independent common shifts. We can first use independent
vectors and require all samples to be frames at the end, since failure
has probability \(O(n2^{-t})\). For any fixed nonzero rank-two global
step, the block fractions are independent, have mean \(105/256\)
and do not depend on the starting message. There are at most \(2^{2t}\)
steps. The [bounded-variable estimate](PFAFFIAN_DISTANCE.md#from-a-single-test-to-minimum-distance)
with error \(n^{-1/5}\) works simultaneously for all of them. For
variables in \([0,1]\) the same proof applies since tilted variance
is at most \(1/4\).

For global rank \(2r\ge4\), let \(u=4^{-r}\). Write \(z,w\) for the
probabilities of local ranks zero and four. Then
\[
               z=(1+35u+28u^2)/64,\qquad
               w=28(1-5u+4u^2)/64.                           \tag{3}
\]
In symplectic normal form the pullback is a sum of \(r\) independent
uniform wedge steps. The [character identity (5)](PFAFFIAN_DISTANCE.md#the-local-calculation)
gives multipliers \(1,u,u^2\) by rank, since the polar pairing reverses
the six positions and preserves ranks. At a fixed rank-four point
the sum of rank-four characters is 4 as above, so that of rank-two
characters is \(-5\). Inversion gives (3).

For block fraction \(Z\), take \(x=3/5\). Then
\[
     \mathbb E x^{4Z}=m(u)=z+(1-z)x^2+w\,x(1-x)^2/2 .
\]
This polynomial is increasing for \(u\ge0\), by its coefficients.
At \(u=1/16,1/64\) the values are \(5219/12800,80879/204800\).
Direct powering gives
\[
        2^4m(1/16)^{64}<x^{105},\qquad
        2^8m(1/64)^{64}<x^{105}.
\]
Markov's inequality bounds the probability of mean below \(105/256\)
by \((m(u)x^{-105/64})^N\). At rank four we have at most
\(2^{K+4t}\) ordered pairs, using two wedges for the difference.
At all higher ranks use \(2^{2K}\). Since \(K/N\to1/16\), both
union bounds tend to zero. The rank-two estimate also gives the
matching upper limit. This proves N1 without deleting any message.

Keeping all 64 translations works too. For rank at least four the
mean is \((1-z)/2>0.47\) and the distances depend only on the step.
The bounded-variable estimate over \(\lfloor n/64\rfloor\) blocks,
with slack \(0.05\), beats the \(2^K\) steps at \(R=2^{-14}\).
The eight-offset proof uses the remaining variation at rank four
instead of requiring balance for every possible local step.

## A single positive rate for all fixed orders

**Theorem N2 (Uniform rate).**
Let \(R=2^{-21}\). For every \(s\ge2\) fixed, (1) gives
\(d/n\to\Delta_s\). In fact \(d/n=\Delta_s+o(1)\) holds for a
varying \(s\) with \(4\le l=2s\le\log_2 t\), at the same rate and
with the pool bound above.

For \(l=4\) use N1 at this smaller rate. For larger \(l\) a full
translation block on the whole restriction would grow with \(s\).
Instead use 64 translations on **just the last four vectors**.
Partition \(N=\lfloor n/64\rfloor\) blocks as evenly as possible
into \(g=\lceil t^{5/4}\rceil\) groups. Put \(h=l-4\) and
\(a=\lfloor\sqrt t\rfloor\).

* In group \(i\) choose independent uniform \(h\)- and \(a\)-frames
  \(U_i,L_i\) in \(W\), conditioned to be independent together.
  The groups are independent. Identify frames with their spans when
  restricting a form.
* In each block append to \(U_i\) a fresh uniform four-frame in
  \(L_i\). Choose a fresh uniform alternating \(l\)-matrix \(A\)
  independently. Use all 64 offsets \(A+H\), with \(H\) supported
  on the last four positions. Make these choices independently
  conditional on the groups.

For starting message \(B\) and step \(D\), average disagreement in a
block over \(H\). The six entries of \(B\) on the last four positions
only permute the terms of this average. Thus with \(D\) fixed, all
dependence on \(B\), **even before drawing the frames inside the
groups**, factors through
\[
        (B|_{U_i},B|_{U_i\times L_i})_{i=1}^g .
\]
This record takes at most \(2^e\) values with
\(e=g(\binom h2+ha)=O(t^{7/4}\log t)=o(n)\).
The common shift \(A\) makes the conditional mean for a given frame
equal to
\[
      F_l(E)=\Pr_M[p(M)\ne p(M+E)],                           \tag{4}
\]
where \(M\) is uniform and \(E\) is the local step. In particular
this mean is independent of the record. We next bound the mean after
drawing the last four vectors, averaged over the groups with their
block weights. These weights differ from equal weights by \(O(g/N)\)
in total.

### Steps of rank below 256

For each fixed \(D\) of rank \(2r\) with \(1\le r<128\), the group
means are independent in \([0,1]\). Unconditionally the concatenated
frame is uniform by change of basis. Replacing it by independent
uniform vectors costs at most \(2^{l-t}\) in probability. Its pulled
back step is then a sum of \(r\) independent uniform wedges. Thus
the expectation is within \(2^{l-t}\) of
[the probability \(q_r\) in (8)–(9)](PFAFFIAN_DISTANCE.md#comparing-two-messages),
equal to \(\Delta_s\) at \(r=1\) and above \(\Delta_s+0.04\)
otherwise. Only the exact wedge formula is used, with no hypothesis
on either message rank. The bounded-variable estimate with error
\(t^{-1/16}\) has failure probability at most
\(2\exp(-2g t^{-1/8})\) per step. There are at most \(2^{256t}\)
steps by padding the wedge representation. Hence all these weighted
means agree with \(q_r\) to \(o(1)\) simultaneously with probability
tending to one.

### Larger steps

We first show that for every \(D\) of rank \(d_0\ge256\) all but an
\(o(1)\) fraction of the groups have \(\operatorname{rank}(D|_{L_i})\ge20\).
To see this for one group use independent samples before conditioning
on a frame, which costs a factor at most two for large \(t\). Put
\(m=\lfloor a/2\rfloor\) and \(b_0=\lfloor\min(m,d_0)/2\rfloor\).
The first \(m\) vectors project to independent samples in the
\(d_0\)-dimensional symplectic quotient. The probability of span
dimension below \(b_0\) is at most
\[
                    4\cdot2^{-(m-b_0)(d_0-b_0)}
\]
by counting containing \(b_0\)-spaces as in
[the nullity estimate (6)](PFAFFIAN_DISTANCE.md#comparing-two-messages).
Otherwise select \(b_0\) independent projections. Pairing these
with the next \(m\) samples gives a uniform \(b_0\times m\) matrix,
of rank below 20 with probability at most
\(4\cdot2^{-(m-19)(b_0-19)}\) by the same count. Its rank is a lower
bound for the restriction rank. Thus the group failure probability
is at most \(2^{-c a\min(a,d_0)}\) for an absolute \(c>0\) and large
\(t\). With \(\eta=t^{-1/8}\), a union bound for at least \(\eta g\)
failures at rank \(d_0\) costs at most
\[
                2^{td_0+g-c\eta ga\min(a,d_0)} .
\]
Here \(2^{td_0}\) counts wedge descriptions. This sums to \(o(1)\)
over the ranks since \(\eta ga/t\) and \(\eta ga^2/t^2\) both
diverge.

In a good group the restriction of the step to the last four vectors
is within \(0.0001\) of uniform in total variation for large \(t\).
Indeed before frame conditioning all 63 nontrivial Fourier coefficients
are at most \(2^{-20}\) by the wedge calculation, and conditioning
costs at most \(15\cdot2^{-a}\). No independence of the other entries
is required. The rank on the whole frame is at least the rank on the
last four vectors.

Here are numerical bounds with room for this error. By
[the derivative (3) and translation bound (17)](PFAFFIAN_DISTANCE.md#a-small-space-of-translations),
\(F_l(E)=P_{s-1}\) at rank two. At rank at least four it is at least
\[
  2P_s(1-P_s)\left(1-\frac{2^{l-4}-1}{2^l-1}-4\cdot2^{-l}\right).
\]
In [the proof of (14)](PFAFFIAN_DISTANCE.md#covariance-of-two-tests)
we retained the exact upper bound for the probability that a uniform
nonzero vector is in the radical. Use \(2P_s(1-P_s)\ge35/72\).
For \(l=6\) every nonzero step therefore gives at least
\((35/72)(1-1/21-1/16)\), also below \(P_2\). Multiplying by
\(63/64\) gives more than \(0.425\). For \(l\ge8\) use \(0.448\)
at rank at least four and \(0.419\) at rank two. The latter follows
from \(P_5(1-\sum_{j>5}2^{1-2j})>0.419\). The weighted bound is
\((35\cdot0.419+28\cdot0.448)/64>0.425\).
After the total variation error, bad groups and rounding, the mean
is at least \(\Delta_s+0.004\) for all large \(t\), since
\(\Delta_s<0.42\).

### Keeping every message

Fix groups passing both estimates. Conditional on them, for rank
two there are at most \(2^{e+2t}\) records and steps to check. The
bounded-variable estimate over \(N\) independent blocks with error
\(t^{-1/16}\) beats this count since \(Nt^{-1/8}\gg e+t\) with
diverging ratio. This gives distance fraction \(\Delta_s+o(1)\)
for **every** rank-two pair. For all larger ranks use the one-sided
bound
\[
              2^{K+e}\exp(-2N\cdot0.004^2)=o(1),
\]
since \(R\log 2<2\cdot0.004^2/64\). Thus some fixed design works
on the entire cube. The samples in this proof choose the design
before any prime varies. They induce no restriction on the prime law.
This proves N2.

## The ceiling on the three-cycle family

**Theorem N3 (Converse without selection).**
For \(m=O(\sqrt n)\) fixed primes in \(\mathcal P_1\) take arbitrary
fixed even supports \(S_i\) and bits \(c(qP_{S_i})/2^{|S_i|/2+s_i}\bmod2\),
integral on all of \(\mathcal Q_-\), with \(s_i\ge0\). If the law
is uniform on a code of positive lower rate, then
\[
                  d/n\le n^{-1}\sum_i\Delta_{s_i}+o(1),          \tag{5}
\]
with \(\Delta_0=0\). In particular the distances in N1 and N2 are
optimal for their respective fixed orders.

Here we give the change of prime population and a short argument for
the unselected law. Denote the marked kernel on a support \(S\) by
\(K_S\). Jointly on these kernels the actual pairings have the law
of restrictions of a uniform form on the \(m\)-space **plus fixed
offsets**, conditional on \(q\bmod8\) and the \(m\) quadratic signs
at the pool primes. There are at most \(2^{m+1}\) components.

To verify this assertion, use the [signed calculation (2)](THETA_THREE_CYCLES.md#comparing-the-pairings)
for each basis entry \(x,y\) of each \(K_S\). Choose cocycles
linearly on the whole vertex space. Choose primitives separately
for the listed pairs, unramified away from the pool, two and 431.
All old local terms are fixed in the component. Indeed the character
of \(-q\) is fixed at infinity and 431, and is fixed locally at two
and each pool prime by the component labels. At the moving prime
the remaining term is
\[
          \gamma_{xy}(\tau)+e((\tau-1)^{-1}x(\tau),y(\tau)),
          \qquad \tau=\operatorname{Frob}_q
\]
with the inverse on the residual two-torsion space.

As in [§8.2 of the manuscript](../../unpublished/universal-binary-codes/main.tex),
a relation \(\sum x\wedge y=0\) writes \(\sum x\otimes y\) as a sum
of squares \(w\otimes w\). On two-torsion the invariant quadratic
form equal to one off zero polarizes to the Weil pairing \(e\).
Its value on \(w(\sigma)\) is a primitive for a square by the cocycle
rule. At \(\tau\) it cancels the second term for that square, since
\(e(P,(\tau-1)P)=Q_0((\tau-1)P)\) for this invariant form \(Q_0\).
The second term is bilinear in the inputs. The sum of the chosen
primitives differs from the sum for the squares by a quadratic
character ramified only at the indicated places. Its value is fixed
by the component since \((-431/q)=1\) and the other squareclasses
are generated by \(-1,2\) and the pool primes. Thus every wedge
relation gives a constant, including across different supports.

Conversely the [commutator argument](THETA_THREE_CYCLES.md#the-joint-distribution)
applies to the full vertex list. By the simultaneous evaluations
of the vertex cocycles one may prescribe two evaluations on
complementary lines, giving any decomposable dual wedge while
preserving the type and signs. These span the dual of the exterior
square, so all values allowed by the relations occur equally by
Chebotarev. This proves the claimed affine law. Pairwise agreement
on intersections alone would not have proved it.

Now (3)–(4) of the three-cycle note imply \(2s_i\le\dim K_{S_i}\),
since nonsingular forms occur with positive probability on each
even kernel, including the zero space. Strict inequality makes the bit
zero. Equality gives a translated Pfaffian, constant for dimension
zero. In each component, draw a uniform ambient \(B\) and independent
uniform covectors \(f,g\). The expected relative distance to the word
at \(B+f\wedge g\) is bounded by the mean in (5) without its error,
by [the flip formula (4)](PFAFFIAN_DISTANCE.md#the-local-calculation).

The probability of identical words in this experiment tends to zero
even without injectivity. Write \(\pi_j\) for the component weights,
\(\rho_{jx}\) for the conditional word probabilities and \(2^k\) for
the code size. By uniformity \(\pi_j\rho_{jx}\le2^{-k}\).
Apply [the Fourier calculation (11)](PFAFFIAN_DISTANCE.md#affine-families-in-a-dense-selection)
to the full word fibres in each component and average. For
\(L=\lceil 2\log_2 n\rceil\) the collision probability is at most
\[
  2^{2mL}\sum_{j,x}\pi_j\rho_{jx}^2+2^{-L}
             \le 2^{2mL+m+1-k}+2^{-L}=o(1).
\]
Distinct words are at distance at least \(d\), proving (5).

## The pool at the limit

Given any \(u(n)\to\infty\), take \(s\to\infty\) slowly enough
that \(4^s\le\min(u(n),t)\). Then N2 attains
\(\Delta_\infty\) with rate \(2^{-21}\), \(O(u(n)\sqrt n)\)
fixed primes and \(O(\sqrt n)\) factors per reading. For each fixed
distance below \(\Delta_\infty\) we may instead fix \(s\) once,
keeping the same rate and a square-root pool. N3 gives the matching
supremum in that model.

There is an obstruction to just shortening the helper list.
For any injective full-cube design of translated restrictions with
\(d/n\to\Delta_\infty\), every nonzero \(f\in W^\vee\) must vanish
on only \(o(n)\) tested spaces, uniformly in \(f\). Indeed fix \(f\)
and draw \(B,g\) uniformly. A coordinate where \(f|_V=0\) never
changes. At every other coordinate of dimension \(2s\) the mean
flip is
\[
                   (1-2^{1-2s})P_{s-1}=P_s ,
\]
by the probability that the second covector escapes the span
of the first and the derivative formula. The fraction of bounded orders tends to zero
by (5), or directly by averaging over both covectors using
injectivity. Hence the mean of these \(P_s\) over positive orders,
with zero contribution for constants, is \(\Delta_\infty+o(1)\).
The mean flip for each fixed nonzero \(f\) is at least
\((1-2^{1-t})d/n\), since a nonzero step gives distinct messages.
This proves the assertion.

If each space is cut out by rows from a shared list of \(O(t)\)
nonzero helpers, summing the assertion over the list forces **mean
codimension \(o(t)\)**. In particular this rules out the spaces of
N2 with a bounded pool multiplier at the infinite-product limit.

For **fixed** order \(s\) the same argument gives a sharp cost for
this construction. At distance fraction \(\Delta_s+o(1)\) a nonzero
row can vanish on at most \((2^{-l}+o(1))n\) spaces, since
\(\Delta_s/P_s=1-2^{-l}\). Each space needs at least \(t-l\)
vanishing rows from the shared list. Counting incidences forces
\((2^l-o(1))t\) rows, matching our list to leading order. This
lower bound concerns full-core designs using a shared list of
annihilating rows and an injective encoder.

Full-dimensional translations remain possible. In that case
one concrete sufficient target is a list of \(n=\Theta(t^2)\)
offsets in the span of \(O(t)\) generators on even-dimensional \(W\).
For every codimension-two \(H\) and every starting form on \(H\)
the translated restrictions to \(H\) should be nonsingular at least
a \(\Delta_\infty-o(1)\) fraction of the time. This is precisely
the rank-two distance condition by the derivative formula. Differences
of rank at least four must simultaneously meet the distance bound.
The [growing-order construction](PFAFFIAN_DISTANCE.md#the-rank-two-error-must-tend-to-zero)
controls the latter, but its rank-two argument permits exceptional
messages. Attainment with a bounded multiplier, positive lower rate
and no rejection is unresolved here.

## Checks and scope

Run from the repository root with assertions enabled.

~~~sh
python3 research/combinatorics/replay/balanced_pfaffians.py
python3 research/combinatorics/replay/pfaffian_distance.py
~~~

The [new checker](replay/balanced_pfaffians.py) uses the
[binary elimination and wedge routines](replay/pfaffian_distance.py).
On CPython 3.12.3 it checked all 4096 starting matrices and steps
in dimension four for each block family, detected a one-point
corruption, convolved up to three wedge steps and checked both
rational moment inequalities. In dimension six it checked all
512 prefixes and 64 starting tails for four specified rank-two
steps, and the rational bounds used for large steps. The companion
replay passed its [recorded finite checks](PFAFFIAN_DISTANCE.md#finite-checks-and-review-boundary).
The existence arguments and prime laws are written proofs. The
arithmetic uses the internal ordinary comparison with the
[existing review limits](../../unpublished/universal-binary-codes/README.md).
No independent replay, prime witnesses for these designs, formal
verification or priority claim is implied.
