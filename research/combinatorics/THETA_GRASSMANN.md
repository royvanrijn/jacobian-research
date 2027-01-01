# Quadratically many bits from one moving prime

One pivot prime turns the surviving Selmer space into a copy of a fixed
binary space \(W\). Each coordinate cuts this copy down to a prescribed
plane. The second coefficient bits evaluate **the same alternating form**
on those planes. Its \(\binom t2\) independent entries, where \(t=\dim W\),
are the message.

For \(0<\delta<3/8\) we obtain binary linear codes with limiting rate
\(1-H_2(\delta)\), distance at least \(\lceil\delta n\rceil\) and a uniform
law on half of the admissible primes. At \(\delta=3/8\) the same rate and
distance fraction hold **in the limit**. Larger limiting distances are
impossible at positive rate with \(O(\sqrt n)\) fixed primes and selection
density bounded below. At this endpoint the optimal fixed pool and maximum
number of factors per index in this regime are \(4\sqrt{2k}\) and
\(\tfrac32\sqrt{2k}\) to leading order, where \(k\) is the number of
information bits. Both lower bounds allow uniform nonlinear codes. For
linear codes in this regime the selected fraction cannot exceed \(1/2\)
for all sufficiently large lengths.

## Model and arithmetic inputs

Use [Universal Binary Codes in One Modular Form](../../unpublished/universal-binary-codes/main.tex),
Theorem 2.1, §§5–6 and §8. All primes are odd nonsquares modulo 431.
The \(m\) fixed primes are \(1\bmod4\), the single moving prime \(q\)
is \(3\bmod4\). Densities are relative natural densities among these
moving primes, **at fixed finite length and fixed pool**. The construction
also works in each compatible fixed reduced progression. See the separate
[finite laws for growing dimension](COMPLETE_PAIRING_HEIGHTS.md#single-coefficient-readings) for both fixed and adaptive supports.

Use a fixed odd subset \(S\) of the pool for each coordinate. With the
manuscript's integral weight-\(3/2\) form of level 1724, require the first
bit to vanish for every \(q\), and read
\[
 d_S(q)=2^{-(|S|+3)/2} c\left(q\prod_{p\in S}p\right)\bmod 2 .
\]
No reference subtraction or combination of readings is used. Write \(A\)
for the arithmetic adjacency matrix, \(z\) for the new row, \(K_S=\ker A[S]\)
extended by zeros, and \(B_Y\) for the first Cassels–Tate form in the
marked coordinates of §8.1. All spaces and forms below are binary.

* The old kernel has odd dimension at least three, equivalently the first
  bit vanishes identically. Only dimension three can give a nonzero second
  bit. If \(z|_{K_S}=0\) the bit is zero. Otherwise in dimension three it
  is \(B_{S\cup\{q\}}\) on any basis of the plane \(K_S\cap\ker z\).
  Indeed bordering changes the nullity by \(+1\) or \(-1\), respectively.
  The length formula and four-Selmer radical test in §8.1 give the plane
  rule. See also the [single-coordinate law](HIGHER_BITS.md).
* All rows occur uniformly. Lemma 8.2 gives a uniform alternating form on
  a single surviving space at fixed row. For different supports it gives
  restrictions of one uniform form **up to translation** on a refined
  progression. Lemma 8.3 chooses helper primes so that the restrictions
  agree pointwise with the actual form on the common core.

These arithmetic results have the manuscript's internal review status.
The coding arguments below do not verify its ordinary comparison.

## Reading arbitrary planes

**Theorem 1 (One pivot).**
Let \(t\ge2\) and take any finite list of two-dimensional subspaces
\(P_i=\langle u_i,v_i\rangle\) of \(W=\mathbb F_2^t\). Put
\[
 E(B)=(B(u_i,v_i))_i,\qquad C=E(\operatorname{Alt}(W)).
\]
One pool of \(O(t)\) fixed primes suffices even for all planes together.
The outputs belong to \(C\) for every \(q\). A single adjacency test of
density \(1/2\) gives the uniform law on \(C\). Conditional on failing
that test, the law is \(E(\lambda\wedge\mu)\) for independent uniform
\(\lambda,\mu\in W^\vee\).

**Proof.** Take an independent set \(X=\langle a\rangle\oplus W\) with
pivot vertex \(a\). Choose a list of linear forms on \(W\) whose members
vanishing on each \(P_i\) span \(P_i^\perp\). Extend them by zero on \(a\)
and choose the corresponding helpers by Lemma 8.3. For each reading use
all of \(X\) and \(t-2\) helpers giving a basis of \(P_i^\perp\). Thus
there are \(2t\) factors including \(q\). In the bipartite adjacency
matrix the independent helper columns force the helper coordinates to
vanish. The transpose imposes precisely the chosen equations, giving
\[
 K_i=\langle a\rangle\oplus P_i .
\]
The helpers can be shared because the lemma works for every subset
simultaneously. The common form is \(B=B_{X\cup\{q\}}|_{X\cap\ker z}\).

Select \(z(a)=1\), itself the first bit \(c(aq)/2\bmod2\). The isomorphism
\[
 J_z:W\longrightarrow X\cap\ker z,\qquad w\longmapsto w+z(w)a
\]
takes each plane onto the corresponding surviving plane. The word is
\(E(J_z^*B)\), uniform on the image even conditional on any such core
row. The dimension equals the rank of the columns \(u_i\wedge v_i\).
In particular all coordinate planes give all \(\binom t2\) entries.

When \(z(a)=0\), let \(\lambda=z|_W\) and extend \(B(a,-)\) from
\(\ker\lambda\) in \(W\) to \(\mu\in W^\vee\). On a detected plane the
surviving basis is \(a,\lambda(u_i)v_i+\lambda(v_i)u_i\). Its bit is
\((\lambda\wedge\mu)(u_i,v_i)\), also correct on an undetected plane.
The restriction being extended is uniform for each row, so a uniform
extension gives the asserted law, including \(\lambda=0\). As a check,
a single coordinate has unconditional frequency
\(\tfrac12\cdot\tfrac12+\tfrac12\cdot\tfrac38=7/16\).

For the helper list, sample \(16t\) uniform dual vectors independently.
For any plane \(P\) and \(w\notin P\), a sample vanishes on \(P\) and
takes value one on \(w\) with probability \(1/8\). There are fewer than
\(2^{3t}\) tests, and \(2^{3t}(7/8)^{16t}<1\). Passing them all gives
exactly the spanning condition by duality. For \(t=2\) no test is needed. This is the binary affine
blocking argument of [Bishnoi, D’haeseleer, Gijswijt and Potukuchi,
Theorem 1.1, proof for \(q=2\)](https://arxiv.org/pdf/2301.09457#page=12)
at codimension three. It gives the elementary \(17t+1\) pool without
any deletion of core vertices.

## Reusing core vertices as equations

**Theorem 2 (Smaller pool for polynomially many planes).**
For any list of \(n\le t^{O(1)}\) planes, the same laws hold with
\[
 m\le 4t+O(\sqrt{t\log t}),\qquad
 \max_i(|S_i|+1)\le \tfrac32t+O(\sqrt{t\log t}).
\]
The constants can depend on the polynomial bound. The improvement uses
the following simultaneous choice of the core. Theorem 1 alone suffices
for the order of growth.

### Deleting any core vertices

Choose the independent core \(X\) so that for **every** \(p\in X\),
writing \(X-p=X\setminus\{p\}\) and also using sets for their spans,
\[
                 B_X|_{X-p}=B_{X-p}. \tag{1}
\]
We give the argument because the [earlier deletion argument](HIGHER_BITS.md)
keeps one input in an initial block, whereas here both inputs may
involve later vertices.

For the comparison at \(p\), let \(V=E_0[2]\), \(\chi_p\) the character
of \(\mathbb Q(\sqrt p)\), and \(G=G_{\mathbb Q}\). Use the exact sequence
\[
 0\longrightarrow V\xrightarrow{\iota}\operatorname{Ind}_{\ker\chi_p}^G V
   \xrightarrow{\nu}V\longrightarrow0
\]
with diagonal and sum maps and the sum, induced Kummer and intersection
conditions. By [Morgan–Smith, Example 4.6 and §8.2, (8.2)–(8.4) and
Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=35), its pairing is
the sum of the two first pairings on common classes. We use this for
an elliptic curve over \(\mathbb Q\) twisted by the signed product of
the other vertices, with its canonical self-duality. The middle condition
is Kummer over the quadratic extension. The left kernel consists of
classes lifting with that condition. By [Morgan–Smith, Theorem 1.3 and
Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11), with a
global cocycle lift one may take zero primitive and compute the sum
by pairing the local discrepancies with the second input.

Induct on the independent core, starting with the empty set. All its
primes are chosen \(1\bmod8\), \(13\bmod431\) and one modulo each earlier
prime. Suppose (1) holds on \(X\). For each \(p\) the common space is
exactly \(X-p\) by §8.1. Hence for **every** basis class \(x\) in \(X-p\)
choose a global lift for the base twist by \(X-p\). Adjust by a coboundary
to lift the fixed representative of \(x\). In geometric coordinates write
\[
                 (x,0)+\iota b_{p,x},\qquad db_{p,x}=\chi_p\cup x .
\]
At the next prime \(s\) prescribe the congruences above, zero row on
\(X\) and \(B_{X+s}|_X=B_X\) by Lemma 8.2. We can require all the
chosen lifts to vanish locally at \(s\) as well.

Indeed work in a common finite Galois quotient including the lifts
and the Frobenius data in the proof of Lemma 8.2, avoiding ramification.
Every \(\chi_p\) splits at \(s\). For a candidate Frobenius \(\sigma\),
each \(x\) is locally zero already, so the extra test is
\(b_{p,x}(\sigma)\in(\sigma-1)V\). For \(g,h\) fixing \(V\),
\[
 b_{p,x}([g,h])=\chi_p(g)x(h)+\chi_p(h)x(g).
\]
For a chosen \(p\), take \(g\) with all old evaluations zero and
character vector the \(p\)-th unit vector. Take \(h\) with character
vector zero and arbitrary evaluations on the old basis. Section 6.2
gives these choices by disjointness over \(\mathbb Q(V)\) from the
cyclotomic extension and surjectivity onto \(V^{|X|}\). The characters
remain independent there by ramification at their distinct primes.
Left multiplication by this commutator adds the requested vector to
each \(b_{p,x}(\sigma)\) for that \(p\), independently over \(x\), and
zero for other \(p\). It preserves the row, residual action and
congruences. The pairing translation in Lemma 8.2 vanishes because
all old evaluations at \(g\) vanish. This realizes all local zero
conditions together. They are conjugacy invariant, so Chebotarev
supplies \(s\).

For old \(p\), those lifts still satisfy the induced Kummer condition
after adjoining \(s\) to the base twist by \(X-p\). At \(s\) they have
zero local class, at two and all old primes the new factor is a square,
and at 431 all units become squares over the unramified quadratic
extension defined by \(\chi_p\). At infinity \(s>0\), and elsewhere
both conditions are good and unramified. Thus the comparison on
\((X-p)+s\) kills \(X-p\) in its left kernel. Being alternating and
factoring through a space of dimension one, it vanishes. This proves
(1) at every old vertex, and the prescribed pairing proves it at \(s\).
At the next step choose the lifts afresh on the enlarged core.

Choose helpers for this final \(X\) by Lemma 8.3. For any core subset
\(T\), any helper subset \(H\) and any \(q\), the pairing on
\(T\cup H\cup\{q\}\) agrees with \(B_{X\cup\{q\}}\) on
\[
 T\cap\ker z\cap\bigcap_{h\in H}\ker\lambda_h ,
 \tag{2}
\]
where \(\lambda_h\) are the helper rows. First insert the helpers into
the full core with \(q\) present by Lemma 8.3. Delete omitted primes
one at a time. At deletion of \(p\), both inputs \(x,y\) in (2) are
common Selmer classes by the graph description. Use the global lift
of \(x\) from (1) for the full \(X-p\). At helpers, \(q\), and all core
vertices outside \(T\), including \(p\), the local class of \(y\)
vanishes by (2) and independence. Hence any discrepancy contributes
zero there. At retained vertices \(\chi_p\) splits by reciprocity and
the Kummer line on each copy is unchanged by §6.1, since both twists
are ramified there. At two \(\chi_p\) splits and the twists are
unramified with good reduction. At infinity local cohomology vanishes,
at 431 use the same unramified quadratic extension as above, and all
remaining conditions are good and unramified. Thus the lift is admissible
wherever needed, proving (2).

### Counting helpers and factors

Choose a basis of \(W\) in which every \(P_i\) has support size
\(s_i=3t/4+O(\sqrt{t\log t})\). In a uniformly random basis, an ordered
basis of one plane is two uniform vectors conditioned to be independent.
Before conditioning its support size is binomial \((t,3/4)\), and
conditioning costs a bounded factor. The binomial tail bound
\(2\exp(-2b^2/t)\) at deviation \(b\) and a union bound give the claim.
For this bound, the natural log moment generating function of a centered bit
has second derivative at most \(1/4\) (a tilted variance), so it is at
most \(\theta^2/8\) at \(\theta\). Multiply over the bits and optimize
the exponential Markov bound on both sides.

Now sample \(3t+C\sqrt{t\log t}\) independent uniform helper rows,
rounding up. Each vanishes on \(P_i\) with probability \(1/4\). By the
same tail bound, with \(C\) sufficiently large we have at least
\(s_i-2+\lceil 2\log_2(nt)\rceil\) such rows for every plane with
probability tending to one. For each fixed plane, conditional on which
rows vanish, their restrictions to its support are independent uniform
forms in its \((s_i-2)\)-dimensional annihilator there. Failure to span
has probability at most \((nt)^{-2}\) given enough rows, by testing all
nonzero dual vectors. A union bound suffices.

Keep the pivot, the support and \(s_i-2\) helpers giving a restricted
basis. The old kernel is still \(\langle a\rangle\oplus P_i\) and (2)
gives the identical readings. This costs \(2s_i\) factors including
\(q\) and proves Theorem 2.

## The distance of a random puncturing

Write \(H_2(x)=-x\log_2 x-(1-x)\log_2(1-x)\), with inverse taken on
\([0,1/2]\). Over the binary field each plane gives a single nonzero
Plücker vector. Using every plane in Theorem 1 gives the Grassmann code
\(C(2,t)\). The full weight formula below is the binary case of
[Nogin, *Codes associated to Grassmannians*, Theorem 3](https://www.researchgate.net/publication/245681409_Codes_associated_to_Grassmannians).
The rank-two words have bias tending to \(1/4\). Thus the vanishing
bias needed to take arbitrarily small slack in [Guruswami–Mosheiff,
Theorem 1](https://arxiv.org/pdf/2109.11725#page=8) is unavailable for
the whole code. We separate out the low ranks directly.

**Theorem 3 (Random puncturing).**
Suppose \(K=\binom t2\) and \(K/n\to R\in(0,1)\). Keep a uniformly
random set of \(n\) distinct planes. With probability tending to one
the dimension is \(K\), and the relative minimum distance converges
in probability to
\[
                    \min\{3/8,H_2^{-1}(1-R)\}. \tag{3}
\]
For \(0<\delta<3/8\) take the largest \(t\) with
\(K\le n(1-H_2(\delta))\). Then even \(d\ge\lceil\delta n\rceil\)
holds with probability tending to one.

**Proof.** Sample independently with replacement first. For a form of
rank \(r>0\), on two independent uniform vectors (allowing dependence
in the linear algebra sense) the bit is one with probability
\((1-2^{-r})/2\), by testing whether the first vector is in the radical.
It is zero on linearly dependent pairs. Each plane has six ordered
bases. Thus the number of planes and the probability of one are
\[
 N_t=\frac{(2^t-1)(2^t-2)}6,\qquad
 p_r=\frac{1-2^{-r}}{2(1-2^{-t})(1-2^{1-t})}.
\]
Weights for a fixed form are binomial \((n,p_r)\). In particular
\(p_r\ge p_2>3/8\). The chance of a repeated plane is at most
\(\binom n2/N_t=o(1)\), so all high probability conclusions transfer.

Let \(L=\lceil4\log_2 n\rceil\). There are at most \(2^{2tL}=2^{o(n)}\)
matrices of rank below \(L\), by factoring through dimension \(L\).
For fixed \(0<x<3/8\) the binomial tail bound above excludes weights
\(\le nx\) for all **nonzero** forms of these ranks with probability
tending to one. For ranks at least \(L\), \(p_r=1/2+O(n^{-4})\)
uniformly. Each specified word has probability \((1+o(1))2^{-n}\)
uniformly, by multiplying its coordinate probabilities. The expected
number of these forms giving weight \(\le nx\) is at most
\[
 O_x(n^{-1/2})\,2^{K-n(1-H_2(x))}.
\]
Indeed the binomial sum up to \(\lfloor nx\rfloor\) is at most a
constant times its last term by successive ratios, and Stirling's
formula bounds that term. This excludes every nonzero form in the
kernel as well, whenever \(K\le n(1-H_2(x))\). Taking any \(x\) below
(3) proves the lower limit. Taking \(x=\delta\) proves the rounding
assertion even without fixed rate slack.

For the upper limit a single rank-two form gives \(3/8+o(1)\) in
probability. To see the other bound, greedily pack alternating forms
starting with zero, deleting after each choice its translates of all
rank-below-\(L\) forms. After discarding zero there are still
\(2^{K-o(n)}\) forms with each rank and each pairwise difference rank
at least \(L\). For any two of them the four joint bit probabilities
are \(1/4+O(n^{-4})\). Indeed the three nonconstant signs have means
\(1-2p_r\) for the two forms and their sum. Thus the probability
of any two specified words is uniformly \((1+o(1))4^{-n}\).

For \(H_2^{-1}(1-R)<x<1/2\), count packed forms of weight
\(\lfloor nx\rfloor\). The expectation is
\(2^{K-n(1-H_2(x))-o(n)}\to\infty\) by the same binomial estimate
with its matching lower bound. The diagonal second moment contributes
only the mean, and the off-diagonal part is at most \(1+o(1)\) times
its square. Hence the count is positive with probability tending to one.
This proves (3). It concerns typical puncturings and gives no upper
bound of Gilbert–Varshamov type on exceptional designs.

Taking \(t\) as in the theorem costs less than \(t\) bits of rounding.
At \(\delta=3/8\) use the same choice and (3), choosing a sequence of
realizations with \(d/n\to3/8\). For example \(\delta=1/4\) gives
limiting rate \(1-H_2(1/4)>0.1887\). Theorems 1 and 2 realize the
puncturings with exactly one moving prime and selector \(z(a)=1\).
The construction proves existence and the random coding assertion.
It supplies neither efficient decoding nor a priority claim.

For injective puncturings the ceiling has a short deterministic proof.
Choose a uniformly random ordered pair of linearly independent
dual vectors. Their wedge is a nonzero rank-two form. At each retained plane
its probability of giving one is \(p_2\), by the same count with the
roles of the two spaces interchanged. Hence \(d\le np_2\), even with
repetitions. This argument alone would fail if many such words vanished
after puncturing or could be discarded by selection.

## How much information one prime can supply

For the converses allow **any** fixed supports with identically zero
first bits in the stated model. Allow any selection of primes giving
the asserted uniform law, even one depending on the output. We first
bound how much information could be hidden in the translates in
Lemma 8.2, regardless of the sizes of the primes.

**Proposition 4 (A finite mixture).**
For \(m\ge3\) the unselected law is a mixture of at most \(2^{2m+1}\)
uniform laws on affine subspaces. In each component the linear part is
evaluation of an arbitrary alternating form on planes in \(\ker z\),
with zero columns allowed. In particular any uniform selected code
of size \(2^k\) satisfies
\[
                   k\le\binom{m-1}{2}+2m+1. \tag{4}
\]

**Proof.** Record the \(m\) row bits, \(q\bmod8\) (two possibilities)
and the \(m\) signs \((q/p)\) at the fixed primes. For a fixed row the
planes and zero columns are fixed. Within each full progression of
Lemma 8.2, their readings are uniform on a coset of the same evaluation
space. Forms on the sum of the planes extend to the whole ambient space.

To merge progressions with the same records, compare \(q,q'\) as in
the proof of Lemma 8.2. The character of \(qq'\) splits at all old
places, including two, infinity and 431, by the recorded local square
classes and the common nonsquare condition at 431. Consequently the
same two-Frobenius difference formula applies. For every zero sum of
plane wedges, the residual term in that proof is the difference of
values of a quadratic character unramified outside two, 431, infinity
and the fixed primes. Such a character is given by the square root
of a signed squarefree product of the indicated finite primes. Its
two values coincide by quadratic reciprocity and the records. Hence
the word difference annihilates all column relations, so lies in the
evaluation space. This proves equality of the cosets without charging
one state for every residue of a potentially very large prime.
For nonzero \(z\) the dimension is at most \(\binom{m-1}2\), and
for \(z=0\) the word vanishes. Counting the union gives (4), since
each selected word of positive relative density must occur in it.

Without a distance requirement the leading constant in (4) is attained.
For \(t=m-1\), read just the coordinate planes. Their supports have size
two in \(W\) and need no helpers in (2). The \(m\) core primes alone
give exactly \(\binom{m-1}2\) independent bits on the pivot selector,
with four factors per index. Alternatively Lemma 8.2 alone gives the
selected law on these triples, since the surviving wedges form a basis
and translating the whole cube preserves its law. These independent
coordinates have distance one. The additional planes in Theorem 3 are
what supply redundancy.

## The distance ceiling and the cost at the endpoint

**Theorem 5 (Distance and costs).**
Let the selected law be uniform on a binary code \(C\) of length \(n\),
size \(2^k\) and minimum distance \(d\), with selection density bounded
below by a positive constant. Suppose \(k=\Omega(n)\) and
\(m=O(\sqrt n)\). Then
\[
 d\le \frac{3n}8-\left(\frac3{16}-o(1)\right)\sqrt{2k}. \tag{5}
\]
If \(d/n\to\delta>1/4\), then also
\[
 m\ge\left(\frac1{1-2\delta}-o(1)\right)\sqrt{2k},\qquad
 \max_i(|S_i|+1)\ge (4\delta-o(1))\sqrt{2k}. \tag{6}
\]
In particular Theorems 2–3 attain both leading constants at \(3/8\).
The inequalities in (6) concern the stated square-root pool regime.

**Proof.** Write \(\alpha>0\) for the density lower bound. By Proposition 4
the union of components of dimension below \(k-2m-3\) contains at most
\(2^{k-2}\) words. At least \(3/4\) of the selected mass lies outside
this union. Hence some component \(b+D\) has dimension
\(h\ge k-2m-3\) and at least a fraction \(\alpha/2\) of its words in
\(C\). Indeed the unselected mass in \(C\) outside that union is at
least \(3\alpha/4\), and each component is uniform. This argument needs
no separate density limits for selection inside each component.

Let \(Y=\mathbb F_2^m\) and \(M\subseteq\bigwedge^2Y\) be spanned by the
live plane columns in this component. Thus \(\dim M=h\). For
\(f\in Y^\vee\) let \(a(f)\) be the number of these planes on which
\(f\) is nonzero and let
\[
 r(f)=\dim\iota_f M,\qquad
 \iota_f(u\wedge v)=f(u)v+f(v)u.
\]
Varying the form through \(f\wedge g\) for arbitrary \(g\) gives a
subcode of \(D\) of dimension \(r(f)\), supported on \(a(f)\) places.
Some coset of this subcode in \(b+D\) contains \(N\) words of \(C\)
with \(N\ge(\alpha/2)2^{r(f)}\). Counting the distances
over unordered pairs of those words gives
\[
 \binom N2 d\le a(f)N^2/4,
\]
since a binary column separates at most \(N^2/4\) pairs. In particular
for \(r(f)\ge L=\lceil4\log_2 n\rceil\),
\[
                       a(f)\ge 2d-O_\alpha(n^{-3}). \tag{7}
\]

Let \(U\) be the common kernel of all \(f\) with \(r(f)<L\), and
\(u=\dim U\). Choose a basis of their span from among them. It has at most \(m\) members.
Intersecting the kernels of their contractions on \(M\) costs at most
\(mL\) dimensions. What remains is \(M\cap\bigwedge^2 U\), as is seen
in a basis adapted to \(U\). Thus
\[
       \binom u2\ge h-mL,\qquad u\ge(1-o(1))\sqrt{2k}.
\]
In particular \(U\subseteq\ker z\) since all live planes lie there.
Every form nonzero on \(U\) satisfies (7).

Choose \(j=\lfloor u/2\rfloor-L\) live positions, possible for large
\(n\) since there are at least \(h\) of them. Take \(f\) uniform
among functionals vanishing on their joint span, of dimension at
most \(2j\). The chance that \(f\) kills \(U\) is at most
\(2^{2j-u}\le2^{-2L}\). On each remaining plane the restriction is
uniform in a space of dimension at most two, hence nonzero with
probability at most \(3/4\). Averaging (7) gives
\[
       (1-2^{-2L})(2d-O_\alpha(n^{-3}))\le 3(n-j)/4 .
\]
This proves (5). In particular even the finite inequality \(d\ge3n/8\)
cannot persist under these hypotheses.

For (6), each fixed vertex \(p\) gives two functionals on \(Y\), its
coordinate \(f_p\) and the adjacency row \(g_p\). On the live plane
of \(S_i\), the former vanishes for \(p\notin S_i\) and the latter for
\(p\in S_i\). Their active positions are disjoint. Since \(4d>n\)
by a linear margin, (7) allows at most one to be nonzero on \(U\).
For each live position the specified equations, one per vertex,
cut out \(K_{S_i}\) in \(Y\), hence a space of dimension at most two
in \(U\subseteq\ker z\). At least \(u-2\) of them must be nonzero on
\(U\). Each such functional is available on at most
\(n-2d+O_\alpha(n^{-3})\) positions. More precisely, writing \(l\)
for the number of live positions gives
\[
             l(u-2)\le m(l-2d+O_\alpha(n^{-3})).
\]
Use \(l\le n\) to obtain the first bound of (6).

Let \(b_0\) be the number of coordinate forms \(f_p\) nonzero on \(U\),
so \(b_0\ge u\). At a live position let \(a_i\) count those active
there. They force \(a_i\) vertices into \(S_i\), all with \(g_p|_U=0\).
The number of useful equations is at most
\(b_0-a_i+|S_i|-a_i\), counting omitted coordinates and included
rows. Thus \(|S_i|\ge u-2-b_0+2a_i\). The mean of \(a_i\) over live
positions is at least \(b_0(2d-O_\alpha(n^{-3}))/l\) by (7).
Since \(4\delta>1\), averaging proves the second bound of (6).

## Why half the primes is sharp for linear codes

**Theorem 6 (A common direction is forced).**
Suppose the selected law is uniform on a linear code of dimension \(k\)
and \(k/m\to\infty\). If its relative density \(\beta\) is at least
\(1/2\), for all sufficiently large parameters all nonconstant coordinates
have old kernels containing the same nonzero vector \(a\in Y\). The
vector is not required to be a coordinate prime. In fact \(\beta=1/2\),
and selecting simply by \(z(a)=1\) already gives the same uniform law.
No distance assumption is needed.

**Proof.** Take an information set of \(k\) coordinates, independent
fair bits under selection. Each old kernel has dimension three.
For any sublist of \(s\) with kernels in direct sum, the unselected
probability of all ones is \((7/16)^s\). Indeed the row restrictions
are independent, each detects with probability \(7/8\), and conditional
on detection the surviving plane wedges are independent. Lemma 8.2
gives independent fair bits even with translations. Comparison with
the selected mass gives \(\beta\le(7/8)^s\), so \(s\le5\).

A maximal such sublist has total span of dimension at most 15 meeting
every information kernel nontrivially. Some nonzero \(a\) therefore
belongs to at least \(k/(2^{15}-1)\) information kernels. Among these
choose a maximal collection of \(r\) whose planes modulo \(a\) are
in direct sum. Let \(D_0\) be the preimage in \(Y\) of their joint
span, of dimension \(1+2r\). Each kernel through \(a\) in the sublist
of at least \(k/(2^{15}-1)\) meets \(D_0\) in dimension at least two.
Hence every surviving plane there meets \(D_0\) in at least a line.
Its wedge belongs to \(D_0\wedge Y\) of dimension at most \((1+2r)m\).
By the mixture count and full support on these information positions,
\[
               k/(2^{15}-1)\le 2m+1+(1+2r)m .
\]
Thus \(r\to\infty\).

On any \(s\) of the \(r\) positions the unselected all-ones probability is
\[
                       \tfrac12\,2^{-s}+\tfrac12(3/8)^s. \tag{8}
\]
When \(z(a)=1\) the surviving planes project isomorphically to the
independent quotient planes. When \(z(a)=0\), those planes are detected
independently with probability \(3/4\), and each detected wedge has
the form \(a\wedge w_i\) with the \(w_i\) independent modulo \(a\).
Apply Lemma 8.2 again.

If a nonconstant coordinate has kernel \(K\) missing \(a\), discard
at most three of the \(r\) planes so that \(K\) is disjoint from the
span of the remaining kernels. Indeed project \(K\) to \(Y/\langle a\rangle\).
On its intersection with the direct sum, projections to at most three
summands are jointly injective, by decreasing the common kernel one
dimension or more at each step. Discard these summands. Discard at most
one more so the extra coordinate is independent of the retained information
bits on the code, by dropping a term of its information-set expansion
if necessary. The extra kernel now supplies an independent factor \(7/16\)
in (8), by the direct sum of the two ambient blocks. For the remaining
\(s\ge r-4\), comparison with \(\beta 2^{-s-1}\) gives
\(\beta\le(7/16)(1+(3/4)^s)<1/2\) eventually, a contradiction.

On \(z(a)=0\) every detected wedge on the information set lies in
\(a\wedge Y\), of dimension \(m-1\). Proposition 4 bounds the number
of possible information strings there by \(2^{2m+1+m-1}=2^{3m}\).
Thus at most \(2^{3m}\) words of \(C\) can be supplied there and
the selected mass there is at most \(\beta 2^{3m-k}=o(1)\). With
\(\beta\ge1/2\) the selector must retain all but \(o(1)\) mass of the
rows with \(z(a)=1\). A zero coordinate of \(C\) therefore cannot have
a three-dimensional old kernel. Conditional on \(z(a)=1\) such a kernel
would be detected at least three quarters of the time and would give
a one at least three eighths of the time. Thus the zero coordinates
vanish globally.

On \(z(a)=1\) all components have the **same** direction space \(D\).
Indeed projection identifies \(\ker z\) with \(Y/\langle a\rangle\)
and each surviving plane with \(K_i/\langle a\rangle\) for the nonzero
coordinates. The conditional law may mix translates, but assigns equal
probability to words in the same coset of \(D\). At most \(2^{2m+1}\)
such cosets are supplied on this branch. Among the cosets meeting \(C\),
at most \(2^{3m}\) more can be supplied by the other branch. By linearity
all nonempty intersections with \(C\) have the same size, hence each
has at least
\[
                   2^k/(2^{2m+1}+2^{3m})>2^{3m}
\]
words eventually. Each therefore contains a word with no representative
on \(z(a)=0\). Its mass on \(z(a)=1\), measured among all primes, is
at least \(\beta 2^{-k}\). By constancy on cosets this lower bound holds
for **every** word of \(C\) on this branch. Summing gives \(\beta\le1/2\).
Equality exhausts that branch with equal masses, as claimed.

For the injective plane construction alone, any \(t\ge4\) already gives
the exact upper bound. A word from a form of rank four cannot occur off
the pivot, so its total mass \(2^{-\binom t2-1}\) suffices.

## A finite puncturing and replay

For \(t=4\), use the following Plücker columns, with the six bits
from least to most significant in the order \(12,13,14,23,24,34\),
\[
             1,2,3,5,10,17,21,25,30,36,42,51,55,56,62 .
\]
Use the four coordinate positions as the low to high bits of helper
masks \(3,5,6,9,10,13,15\). Together with the pivot and four basis
primes this uses 12 fixed primes. Use the support rule of Theorem 2
and choose independent vanishing rows in the displayed order. For
instance column 3 is \(e_1\wedge(e_2+e_3)\). On its support the first
useful helper is \(6\), imposing \(x_2+x_3=0\). This index uses six
factors including \(q\). The puncturing has parameters \([15,6,6]\)
and enumerator \(1+27Z^6+24Z^8+9Z^{10}+3Z^{12}\).

Run [the finite binary checker](replay/theta_grassmann.py) from the
repository root with `python3 research/combinatorics/replay/theta_grassmann.py`
(Python 3.12.3, standard library, assertions enabled). The internal run
checked the example including a missing-helper control, and every plane
for \(2\le t\le5\) with the full dual helper list. It checked the old
kernel, bordered nullities for all rows, surviving wedges on both
branches, joint ranks and the full weight spectra. At \(t=4,5\) the
nonzero weight counts were respectively \(35,28\) at \(16,20\) and
\(155,868\) at \(64,80\). This tests the finite linear algebra given
the common pairing. It does not construct arithmetic primes or verify
the density or asymptotic arguments.
