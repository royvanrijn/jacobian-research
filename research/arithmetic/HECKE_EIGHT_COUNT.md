# Counting exact two-primary groups of type (8,8) in a 431 cube

How many twists in one cube have rank zero and
\(\Sha[2^\infty]\simeq(\mathbb Z/8)^2\)? After the first pairing
vanishes, about a quarter do. There are two fluctuations of the
**same order**. Counting how many twists get through the second
test gives a discrete shift. Counting how many stop at the third
adds an independent Gaussian in the limit. Even the locations of
the largest 16-Selmer spaces at the critical dimension can be
retained in this comparison.

There is also a [finite test at every height](#a-finite-count-congruence-at-every-height).
A nonsingular six-dimensional slice forces an odd number of exact
eight groups. The [distribution on six-spaces](#the-full-count-law-on-six-dimensional-subspaces)
is binomial conditioned on odd parity. The corresponding dimension for exact sixteen is fourteen.
The [conductor counts](#counting-by-conductor) distinguish individual
twists from their appearances across different cubes.

## Which twists count

Use \(A=[1,-1,1,-9,-8]^{(-17447)}\). Choose uniformly a squarefree
product at most \(X\) of \(k\) primes congruent to one modulo eight,
nonzero squares at \(431,73,79,239,743\), with \(X^3-X-8\)
irreducible modulo each prime. Use either all these primes
(\(\mathcal U_0\)) or only those with zero first pairing
(\(\mathcal P\)). Let \(k\to\infty\), \(k\le C\log\log X\) for any
fixed \(C\). In each sample count **all subproducts**, including
the empty one. Write \(A_x\) for the corresponding twist.

By the [lifting filtration](HECKE_OVERLAPPING_CUBES.md#the-family-and-the-meaning-of-survival)
the marked residual Selmer space is a fixed plane. Set
\[
 K=\ker B_1,\qquad n=\dim K,\qquad Q=B_2|_K,\qquad
 Z=\{x\in K:Q(x)=0\},\qquad M=|Z|.
\]
Here \(n=k\) in \(\mathcal P\) and \(n=k-1\) with high probability
in \(\mathcal U_0\). For \(Y\subseteq Z\) let \(Z_8(Y)\) count the
rank-zero twists in \(Y\) with the exact group above. Then
\[
 Z_8=Z_8(Z),\qquad Z_8(Y)=\#\{x\in Y:B_3(x)=1\},\qquad
 Z_4=2^n-M,                                                    \tag{1}
\]
where the unsubscripted argument is omitted for counts in the whole
sampled cube and \(Z_4\) uses \((\mathbb Z/4)^2\).

Indeed no twist has rational two-torsion. The finite Selmer groups
identify with the corresponding torsion of the \(2^\infty\)-Selmer
group, by the multiplication sequences globally and the Kummer
condition locally. The dimension of its image
\(F_i=2^{i-1}\operatorname{Sel}_{2^i}\) counts cyclic summands of
length at least \(i\), counting divisible summands at every step.
This uses the structure of a cofinitely generated two-primary group.
On \(Z\), \(F_3\) is the plane, and \(B_3=1\) says \(F_4=0\) by
alternation and the radical identity. Thus exactly two length-three
summands occur, with no divisible part. Kummer gives rank zero and
the asserted group. The converse follows by the same sequences.
Outside \(Z\) the plane has already stopped. The origin passes
at every step and never contributes. No BSD assumption is used.

## Counting law

The history \(\mathscr H\) records the first colours, the coarse
prime size ranges specified below and the entire quadratic table
\(Q\) in prime coordinates. It does not record the primes themselves.
Write \(\Phi\) for the standard normal distribution function.

**Theorem (Exact eight count).**
On histories of total probability \(1-o(1)\), uniformly in \(t\),
\[
 \Pr\left(\left.\frac{2Z_8-M}{\sqrt M}\le t\ \right|\mathscr H\right)
                    =\Phi(t)+O_C(n^{-1/4}).                     \tag{2}
\]
In particular \(Z_8=2^{n-2}+O_{\Pr}(2^{n/2})\). Its fraction of all
\(2^k\) twists tends to \(1/4\) in \(\mathcal P\) and \(1/8\) in
\(\mathcal U_0\). Along either parity of \(n\),
\[
 \left(\frac{2^n-2Z_4}{2^{n/2}},\frac{4Z_8-2^n}{2^{n/2}}\right)
                   \ \Longrightarrow\ (D,D+\sqrt2\,G),          \tag{3}
\]
where \(G\) is standard normal independent of \(D\). Draw \(R\)
of that parity by
\[
 \Pr(R=r)=\frac{\prod_{i\ge1}(1-2^{1-2i})}
                  {2^{r(r-1)/2}\prod_{i=1}^{r}(1-2^{-i})}.
\]
Given \(R=r\), the variable \(D\) is zero with probability
\(1-2^{-r}\), and takes each of \(\pm2^{r/2}\) with probability
\(2^{-r-1}\). With only the product bound, the same approximation
applies using the sampled \(k\) and corresponding parity, averaged
over the prime count. This follows by restriction to the
[typical prime counts](HECKE_GROWING_PAIRINGS.md#typical-conductors-and-the-meaning-of-a-cube).
These are distributional statements within the cube. They give no
distribution for \(B_3\) at an individual prime.

**How to use the law.** Given the number \(Z_4\) stopping one step
earlier, centre at \((2^n-Z_4)/2\) with scale
\(\sqrt{2^n-Z_4}/2\). The error bound in (2) is on regular histories.
Averaging over the other data gives convergence in probability of
the conditional distribution given just \(Z_4,n\), by boundedness.
Centring at a quarter of \(2^n\) instead retains the shift in (3).

## A conditional moment estimate

Use the [size split and cuts](HECKE_EXACT_SIXTEEN.md#which-prime-averages-are-needed).
Order the primes increasingly, removing the first colour-one pivot
in the two-colour case by using \(e_i+B_1(p_i)e_{\rm pivot}\).
In the first-zero case use \(e_i\). Put
\(\eta=12(1+(\log\log X)/k)\log k\). Small positions have
\(\log\log p\le\eta\), tail positions have \(\log\log p>\eta\),
and late positions have \(\log\log p>2\eta\). The following
regularity conditions hold with probability \(1-o(1)\).

* Only \(O_C(\log n)\) positions are not late, and the pivot is
  small when required.
* The tail polar rank is at least \(n/3\), and every nonzero
  small word pairs with more than two tail coordinate vectors.
* The probability of this particular history is at least
  \(\exp(-n^4)\). Adding this cut costs at most
  \(2^{O(n^2)}\exp(-n^4)\) since \(Q\) is quadratic.

For \(Y\subset Z\) nonempty define
\(T(Y)=(2Z_8(Y)-|Y|)/\sqrt{|Y|}\). One can select subsets using
the history. One may also first prescribe third bits at any specified
points in \(U\cap Z\) for a history-selected subspace \(U\le K\)
of dimension \(d_0\le B\sqrt n\) whose nonzero words each use at
least three tail coordinates. Only consistent prescriptions are
allowed. Subsets may depend on these prescribed values.

**Proposition (Counts on selected subsets).**
On each regular history, under the optional conditioning above,
take \(1\le s\le\sqrt n\), with repetitions allowed among
\(Y_1,\ldots,Y_s\). Put \(M_a=|Y_a|\), \(M_*=\min_a M_a\).
The expectation of \(\prod_a T(Y_a)\) differs from the centred
Gaussian moment with covariance
\[
                      \frac{|Y_a\cap Y_b|}{\sqrt{M_aM_b}}
\]
by at most
\[
 2^{O_C(s^2+s d_0+(s+d_0)\log n)} M_*^{-1/2}
                   +O(\exp(-c n^6)).                           \tag{4}
\]
The constants are uniform for fixed \(B,C\). In particular (2)
holds with \(T(Y)\) for any \(|Y|\ge 2^{\gamma n}\), with the
constant also depending on \(\gamma>0,B\). For a fixed number of
subsets with a limiting covariance matrix there is joint normal
convergence whenever the bound tends to zero for every fixed
moment order. With \(d_0=0\), sizes growing faster than every power
of \(n\) suffice.

For instance choose a largest linear space in \(Z\) by a fixed
tie rule. Its dimension is \(n/2+O_{\Pr}(1)\) by the
[quadratic law](HECKE_SELMER_ORIGIN.md#the-exact-size-of-a-largest-surviving-subspace).
The standardized count there and the standardized count on \(Z\)
have independent standard normal limits. Their covariance in the
Gaussian comparison is the square root of the fraction occupied
by the space.

### Which signs cancel

On \(Z\) the third bit is an ambient zero-constant Boolean cubic
plus the fixed carry \(\widetilde Q/2\bmod 2\) of
[(1) in the threshold proof](HECKE_EXACT_SIXTEEN.md#reading-the-cubic-on-a-quadric).
For a sum of point evaluations on \(Z\), write \(\lambda\) for its
functional on ambient zero-constant cubics. The carry contributes
a known sign. The conditional mean of the sign of this sum of
third bits is \(O(\exp(-c n^6))\) in either case below.

1. \(\lambda(x_ix_jx_l)=1\) at distinct tail positions.
2. All such values vanish, and distinct late \(i,j\) satisfy
   \(\lambda(x_ix_j)=0\) but \(\lambda(x_ix_jx_h)=1\) at some
   small position \(h\).

Here we use the character argument in the
[joint restriction proof](HECKE_EXACT_SIXTEEN.md#restrictions-to-a-list-of-spaces),
before its count of the undetected characters. To see the uniformity
in the number of evaluations, delete the all-ones fibre in the
active positions. On cubics supported there, the functional in
case 1 is represented by one inside zero. In case 2 it is represented
by two inside zeros differing by the small word with entries
\(\lambda(x_ix_jx_h)\), as constructed by the polar cuts there.
The fibre lemma leaves only outside evaluations. Each of those
omits an active prime. Testing \(Q\) at singletons and pairs does
also, after omitting the forced pair in case 2. Thus the same
bounded-weight estimate applies regardless of the initial list.
Dividing by the history probability absorbs at most \(\exp(n^4)\).

The restrictions of distinct tail triples span all zero-constant
cubics on \(U\). Indeed deleting any two tail positions still
leaves linear forms spanning \(U^\vee\). Expand three factors
successively avoiding previous positions, repeating factors first
by Boolean idempotence for degrees one and two. Consequently every
nonzero functional \(\nu\) from the prescribed points on the
restricted cubic space is detected by case 1. If their evaluation
map has rank \(b\), each table consistent with the carry has
probability \(2^{-b}+O(\exp(-c n^6))\) by Fourier inversion. For
the conditional mean of a further sign, expand the prescription
in the same \(2^b\) characters. Unless \(\lambda+\nu\) escapes
both tests for some \(\nu\), the mean is still exponentially small
since \(b=O(d_0^3+d_0)\). At most one \(\nu\) can escape, by the
triple test. We always evaluate \(\nu\) after restriction to \(U\).

### Why only paired rows contribute at leading order

The full-cube moment method of
[Dalzell, Harrow, Koh and La Placa, Appendix C, Theorem 8](https://arxiv.org/pdf/1805.05224#page=27)
uses trilinearly orthogonal column spaces for uniformly random
binary cubics. Here the coefficients need not be uniform.
We have only the two cancellations above, a quadratic restriction
and possibly some already observed values. We give the column
argument with these changes.

Expand the moment using \(s\) rows \(x_a\in Y_a\). The summand has
sign \((-1)^{s+\sum_a B_3(x_a)}\). Write \(c_i\in\mathbb F_2^s\)
for column \(i\) of the rows, \(w_i\in\mathbb F_2^{d_0}\) for the
same column of a fixed basis of \(U\), and \(L_i\) for the linear
form it represents there. For an escaping tuple the triple test
says, at distinct tail positions,
\[
 \tau(c_i,c_j,c_l)+\nu(L_iL_jL_l)=0,\qquad
                   \tau(a,b,c)=\sum_h a_h b_h c_h .              \tag{5}
\]
Choose a basis among the late columns \((c_i,w_i)\), remove its
positions, and repeat twice more. The three spans are nested.
For the third span \(H\), put \(L=\{a:(a,0)\in H\}\), \(\ell=\dim L\).
Use one basis per argument of (5). Multilinearity then gives
\(\tau(L,L,L)=0\), even on repeated vectors. Thus \(L\) is
self-orthogonal since \(\tau(a,a,b)=a\cdot b\), and \(2\ell\le s\).

At equality, \(L=L^\perp\), so \(L\) contains the all-ones vector
and is closed under coordinatewise products. It consists of all
words constant on the classes of a partition. Indeed the indicators
of the classes of equal coordinate evaluations can be built by
multiplying words and their complements. Each class has even size
by self-orthogonality. There are \(s/2\) classes, hence all are pairs.

For **each** tail position \(i\), express \((a,0)\) twice using two
of the three bases avoiding \(i\). Equation (5) gives \(a\cdot c_i=0\)
for all \(a\in L\), hence \(c_i\in L\). Now all pure tail triple
values of \(\lambda\) vanish, forcing \(\nu=0\). The late pair
values vanish too. The mixed test therefore forces
\(\tau(c_i,c_j,c_h)=0\) for distinct late \(i,j\) and every small
\(h\). Using two bases as before gives \(c_h\in L\). Thus the rows
are paired as actual twists, including their small primes. Pure
late triples alone would leave the small columns undetermined.

### Counting the loss below equality

There are at most \(2(s+d_0)\) removed late positions before
the third span. Specify them, \(L\), and all row entries at those
and the \(O_C(\log n)\) nonlate positions. On remaining positions
\(c_i\bmod L\) is a linear function of \(w_i\), since the columns
belong to \(H\). Specify any extension of this function to the
whole \(d_0\)-space. The total cost so far is
\(O_C(s^2+s d_0+(s+d_0)\log n)\) bits.

Choose \(\ell\) row indices whose projection on \(L\) is bijective.
Their complement contains another such set. Indeed any word of
\(L\) supported on the first set is perpendicular to every pattern
there and hence zero. Use the cheaper of the two sets, with cost
in choices at most
\[
           \sqrt{\prod_{a=1}^s M_a}\ M_*^{-(s-2\ell)/2}.
\]
These rows determine the remaining entries uniquely. When
\(2\ell<s\) this proves the first error in (4) after normalization.
The exponentially small terms cost at most \(2^{ns}\) choices and
are absorbed in the second error.

For a pairing of row indices, equal rows give sign one. Counting
each pair independently gives exactly the Gaussian pairing formula
after normalization. The only overcount comes from coincidences
between pairs. Joining two pairs costs at least a factor \(M_*\)
against the upper bound \(\sqrt{M_aM_bM_cM_d}\), since their
fourfold intersection has size at most the smallest size. Summing
over matchings and collisions costs \(2^{O(s\log(s+1))}/M_*\),
covered by (4). Odd orders have no pairings.

### From moments to distribution functions

For fixed lists the moment assertion implies joint convergence by
normal moment determinacy, also for singular covariance. For one
subset of size at least \(2^{\gamma n}\), take even
\(s\asymp_{\gamma,B,C}\sqrt n\) with a sufficiently small constant.
All errors up to order \(s\) are \(\le e^{-c_\gamma n}\).
Taylor expansion to order \(s-1\) bounds the difference of the
characteristic functions at \(t\) by
\[
 e^{-c_\gamma n}(e^{|t|}-1)+
            \frac{3|t|^s}{2^{s/2}(s/2)!}.
\]
Integrating divided by \(|t|\) up to \(T=c_0\sqrt s\) in both
directions gives \(o(1/T)\) for small absolute \(c_0>0\).

For clarity, the smoothing step is the bounded-density case of
[Vershynin, Theorem 3.3](https://arxiv.org/pdf/2602.06234v2#page=6).
Convolve both distribution functions with a nonnegative Schwartz
density scaled by \(1/T\), with Fourier support in \([-T,T]\)
(obtain it by squaring a band-limited real Schwartz function and
normalizing). The smoothed difference is bounded by the preceding
integral up to an absolute factor, by Fourier inversion. The
unsmoothed difference is integrable by finite first moments and
its transform away from zero is the characteristic function
difference divided by \(\pm it\). Choose \(a\) so at least \(3/4\)
of the kernel mass lies within \(a/T\) of zero. At an approximate
positive maximum of absolute discrepancy \(\Delta\), shift right
by \(a/T\). Monotonicity and the normal density bound give a
smoothed discrepancy at least
\((3/4)(\Delta-O(1/T))-\Delta/4\) up to the approximation error.
Shift left for a negative extremum. This proves the claimed
\(O(n^{-1/4})\) bound. \(\square\)

## Why the whole count is not Gaussian

Apply (4) with \(Y=Z\). Squaring the quadratic sign sum and
summing first over translations bounds its absolute value by
\(2^{n-\rho/2}\) for polar rank \(\rho\). Hence \(M\sim2^{n-1}\)
uniformly on the regular histories. This proves (2). The
[whole-cube imbalance](HECKE_SELMER_ORIGIN.md#counting-exact-primary-groups-in-the-whole-cube)
gives the stated law for \(D_n=(2M-2^n)/2^{n/2}\). The identity
\[
          \frac{4Z_8-2^n}{2^{n/2}}=D_n+2\sqrt{M/2^n}\,T(Z)
\]
proves (3) and the assertions on size, since \(D_n\) is known
from the history and (2) is uniform there. \(\square\)

The first three even moments of the second limiting coordinate
are \(3,27,405\), just like a Gaussian of variance three. Its
eighth moment is **8535**, compared with **8505** for that Gaussian.
Indeed
\[
 \mathbb E D^{2j}=\mathbb E\,2^{(j-1)R}
       =\sum_{a=0}^{j-1}{j-1\brack a}_2\,2^{a(a+1)/2}
                       \quad(j\ge1).
\]
Here the bracket counts binary subspaces. In the uniform alternating
matrix model giving the law of \(R\), count maps from a
\((j-1)\)-space into the radical by their rank \(a\). Choose
the kernel, then inject the quotient in \(\prod_{i<a}(2^n-2^i)\)
ways. The radical condition costs \(an-a(a+1)/2\) bits. Passing
to the limit is justified by the same uniform bound one moment
higher. This gives \(1,3,15,135\) before the independent Gaussian
is added. These calculations are for the **limit law**. Dropping
rare histories in the arithmetic sample does not by itself give
unconditional moment convergence.

## Observing the critical 16-Selmer spaces

At the integer threshold we can retain more information than
the number of successful spaces. Let \(d^2+9d+8=6n\) and
\(\Xi\) be the unordered set of all \(d\)-spaces in \(Z\)
with zero third bit everywhere. Use the fixed \(k\) populations
along the critical subsequences, discarding the exceptional
pivot failure. Given the history, draw a Poisson variable of mean
\(\mu=\prod_{i\ge1}(1-2^{-i})^{-1}\). Independently sample that
many uniform \(d\)-spaces in \(Z\) meeting the polar radical only
at zero, ignoring repeats. Denote the resulting set by \(\Xi^*\).
Use an empty set on exceptional histories if necessary.

**Corollary (Critical locations and the exact count).**
The joint laws of \((\mathscr H,\Xi)\) and
\((\mathscr H,\Xi^*)\) differ by \(o(1)\) in total variation.
Moreover
\[
  \mathbb E\sup_t
  \left|\Pr\big(T(Z)\le t\mid\mathscr H,\Xi\big)-\Phi(t)\right|=o(1).
                                                                    \tag{6}
\]
Thus even observing that the maximum drops by one dimension
leaves the Gaussian part of the count law unchanged in the limit.

**Proof.** Work on the regular histories. Write
\(m_j(d)=\sum_{i=1}^j\binom di\), \(N=|\Xi|\), and let \(I_r\)
count ordered direct \(r\)-tuples from \(\Xi\), with \(I_0=1\).
By [(7) and (10) of the threshold proof](HECKE_EXACT_SIXTEEN.md#counting-dependencies),
for fixed \(r\)
\[
 \mathbb E I_r\longrightarrow\mu^r,\qquad
 \mathbb E[(N-r)I_r-I_{r+1}]=o(1).                              \tag{7}
\]
The extra cut on history mass is harmless even here since all
these counts are at most \(2^{O_r(n^2)}\).

For each regular \(Q\) the number \(L_Q\) of spaces eligible for
the independent sampling is uniformly
\[
       (1+o(1)){n\brack d}_2\,2^{-m_2(d)}.
\]
To extend a totally singular \(i\)-space disjoint from the radical,
take its polar perpendicular, of codimension \(i\). There the
polar rank is at least \(n/3-2i\), so half the vectors are zeros
up to exponentially small error by the sign sum bound. Excluding
the old span plus the radical costs an exponentially small fraction.
Multiply these counts for \(0\le i<d\) and divide by the number of
ordered bases. The same count starting with any prescribed first
vector bounds each atom of the first vector of a uniform basis
by \(O(2^{-n})\). By basis symmetry this holds for any fixed
nonzero combination of that basis.

Take \(r\) independent spaces with independent bases. With
probability \(1-o(1)\) their sum is direct and has no nonzero word
of tail weight at most two. Indeed each nontrivial combination has
maximum atom \(O(2^{-n})\) by conditioning on the other bases.
Union bound over \(2^{rd}\) combinations and \(2^{O_C(\log n)}\)
short words including zero. Call such tuples good.

On a good tuple, vanishing on all its spaces has conditional
probability \(2^{-r m_3(d)}+O(\exp(-c n^6))\). Each restriction
is cubic on its space by overlap reciprocity. The fixed carry
restricts to a cubic there too, by subtracting the ambient cubic.
All these restrictions can be prescribed independently in the
cubic evaluation space by projection on the direct summands.
Apply the conditioning argument preceding (5) with \(d_0=rd\).
Given success the normal estimate for \(T(Z)\) still holds uniformly.
Since \(L_Q2^{-m_3(d)}\to\mu\) uniformly by the critical equality,
the good tuples exhaust the first expectation in (7). The other
direct tuples have negligible total expected count.

For the passage to the whole configuration, fix \(m\ge0\). Give
each ordered direct \(r\)-tuple, \(r\ge m\), weight
\(f\,{\bf1}_{T(Z)\le t}\), with \(|f|\le1\) and the threshold
\(t\) both allowed to depend on the history and its first \(m\)
spaces. Let \(G_r(z)\) be the expectation of the sum of these
weights times \(z^{N-r}\), taking an empty sum as zero. The good
tuple computation gives
\[
       G_r(1)=\mu^r\mathbb E^*[f\Phi(t)]+o(1)
\]
uniformly in these choices, where the star uses the same history
and \(m\) independent draws. For \(0\le z\le1\),
\(|G'_r(z)-G_{r+1}(z)|\) is at most the second expectation in (7),
because extensions preserve the weight. Integrate back from one,
iterating \(l\) times. The remainder has limit superior at most
\(\mu^{m+l}/l!\) by the first part of (7). Hence
\(G_m(0)=e^{-\mu}\mu^m\mathbb E^*[f\Phi(t)]+o(1)\).

With high probability the whole configuration is direct by (7)
and tightness, and the same is true of the draws. Use symmetric
weights and thresholds, divide by \(m!\) and sum over bounded
\(m\), then let the cutoff tend to infinity. Taking \(t=+\infty\)
gives the total variation assertion. Replacing the model law for
locations by the actual law now costs \(o(1)\). Choose the threshold
and the sign of \(f\) separately on each history and configuration
to approach the absolute supremum. This proves (6) after removing
the regularity conditioning. The maximum drops precisely on the
empty configuration up to probability \(o(1)\), and that event
has positive limiting probability. \(\square\)

## A finite count congruence at every height

A different feature is invisible at the Gaussian scale. On **every**
six-dimensional affine slice of \(K\), the parity of the exact-eight
count is determined by the second pairing alone. In particular a
nonsingular polar form forces an odd count, regardless of the third
readings. There is a version for every exponent.

**Theorem (Lowest count bit).**
Let \(j\ge2\) and put \(L=2^{j-1}\). In any affine \(m\)-space
\(W\subseteq K\), let \(N_j(W)\) count twists with rank zero and
exact two-primary group \((\mathbb Z/2^j)^2\). Write \(B\) for the
polar form of \(Q\) restricted to the direction space of \(W\). Then
\[
  2^{\max(0,\lceil(m-(2L-2))/L\rceil)}\mid N_j(W).
\]
At \(m=L(h+1)-2\), \(h\ge1\), one has the sharper formula
\[
       N_j(W)\equiv 2^{h-1}{\bf1}_{B\ {\rm nonsingular}}
                                         \pmod {2^h}.             \tag{8}
\]
In particular when \(n=4h+2\),
\[
 \Pr\big(v_2(Z_8)=h-1\big)\ \longrightarrow\
             \prod_{i\ge1}(1-2^{1-2i})=0.41942\ldots
\]
in the growing populations along that dimension sequence. Use
\(v_2(0)=+\infty\).

If \(Q\) has polar rank \(\rho\ge 2^j-2\), then
\[
                        N_j(K)\ge 2^{n-(2^j-2)} .               \tag{9}
\]
Indeed **every coset** of a nonsingular \((2^j-2)\)-space has odd
count. One can choose this space on coordinate positions. Thus in
a typical cube every height from two through
\(\lfloor\log_2(\rho+2)\rfloor\) occurs simultaneously, with
\(\rho=n-O_{\Pr}(1)\). This is an existence conclusion for many
twists, not a Gaussian approximation at growing heights.

**Proof.** By [integral overlap reciprocity (1)](HECKE_OVERLAPPING_CUBES.md#reciprocity-on-every-subspace),
\(S=a/4\bmod L\) is defined on \(K\) and reduces to \(Q\) modulo
two. We count exactly \(S=L/2\bmod L\), by the argument for (1)
at height \(j\). In affine coordinates on \(W\), the integral
squarefree expansion of \(S\) has coefficients of degree \(d\)
divisible by \(2^{\max(d-2,0)}\). Indeed before dividing by four
each difference of an integral character sum contributes a factor
two, including after any affine substitution.

Write \(C_i\) for the binary digit of \(S\) of weight
\(2^{i-2}\), \(2\le i\le j\). These are functions on the whole slice,
even when later lifting pairings are undefined. We claim that
\(C_i\) has degree at most \(D_i=2^{i-1}\). Its degree-\(D_i\)
part is the sum of products of \(2^{i-2}\) disjoint quadratic
edges of \(Q|_W\), counting each unordered matching once.

To see this take the coefficient of \(t^{2^{i-2}}\) in
\((1+t)^S\) over the binary Boolean ring modulo \(t^L\).
This gives the digit by binary expansion. Each bit of weight
\(2^v\) in the coefficient of a monomial \(x_J\) supplies a factor
\(1+x_J t^{2^v}\). We have \(|J|\le v+2\le2\cdot 2^v\), with
equality throughout only at \(v=0,\ |J|=2\). Thus attaining the
degree bound requires precisely the disjoint edges asserted.

The divisibility now agrees with the binary Ax–Katz bound for
the simultaneous equations \(C_2=\cdots=C_{j-1}=0,\ C_j=1\)
([Clark–Schauz, Theorem 1.1(b)](https://arxiv.org/pdf/2305.01304#page=2)).
We give the count since the equality terms matter. Lift each
digit to its zero-one integer value by expanding the exclusive
sum of its monomials. Each nonempty selection of \(b\) distinct
monomials gives their product times \((-2)^{b-1}\), by expanding
the product of their signs. Use the integer indicator
\(C_j\prod_{i<j}(1-C_i)\), with \(i\) starting at two.
For a term choosing \(b_i\) monomials at digit \(i\), let \(u\)
be the number of uncovered coordinates. Its contribution after
summing has valuation
\[
  c=u+\sum_{b_i>0}(b_i-1),\qquad
  m\le u+\sum_i b_iD_i\le (2L-2)+Lc .
\]
This proves the divisibility. For (8) only equality with \(c=h-1\)
can contribute. It requires \(u=0\), every digit present, exactly
one monomial per lower digit and \(h\) at the top. They have full
degree, disjoint supports and cover all coordinates.

By the digit calculation we have to count perfect matchings of
quadratic edges with their edges grouped into one batch of each
size \(1,2,\ldots,2^{j-3}\) **in powers of two** (empty list for
\(j=2\)) and \(h\) unordered batches of size \(L/2\). For each
matching the grouping count is odd. Indeed with \(b=L/2\) it is
\[
 \frac{(bh+b-1)!}{h!\,(b!)^h\prod_{a=0}^{j-3}(2^a)!}.
\]
The two valuations agree by \(v_2(t!)=t-s_2(t)\), with \(s_2\)
the binary digit sum, since \(s_2(bh+b-1)=s_2(h)+j-2\).
Consequently the remaining bit is the parity of perfect matchings,
equal to \(\det B\) over the binary field. In the determinant
expansion cycles longer than two cancel by reversal and diagonal
entries vanish. This proves (8).

The probability assertion uses the zero-nullity term of the
[polar law](HECKE_SELMER_ORIGIN.md#the-exact-size-of-a-largest-surviving-subspace).
To obtain (9), select a nonsingular principal minor of size
\(2^j-2\) by pivoting on a nonzero off-diagonal entry and repeating
on the alternating Schur complement. Applying (8) at \(h=1\)
on its cosets gives (9). In the prime basis the coset containing
zero therefore supplies a witness supported on at most \(2^j-2\)
primes plus a possible pivot. \(\square\)


## Counting by conductor

There are two natural totals. Count each twist once, or count its
occurrences as a subproduct of different sampled products. For
\(\mathcal S=\mathcal P,\mathcal U_0\) respectively let
\((\delta,\alpha)=(1/384,1/4),(1/192,1/8)\). All sums here run over
squarefree \(d\le X\) supported on \(\mathcal S\). Define
\[
 c_z=\frac1{\Gamma(z\delta)}
 \prod_p (1-p^{-1})^{z\delta}
          (1+z{\bf1}_{p\in\mathcal S}/p),\qquad z=1,2
\]
in increasing prime order. Write \(E_8(d)\) for the exact-eight
rank-zero indicator of \(A^{(d)}\), and \(Z_8(d)=\sum_{b\mid d}E_8(b)\).

**Corollary (Distinct twists and occurrences).**
As \(X\to\infty\),
\[
 \sum_d E_8(d)\sim\alpha c_1 X(\log X)^{\delta-1},
 \qquad
 \sum_d Z_8(d)\sim\alpha c_2 X(\log X)^{2\delta-1}.             \tag{10}
\]
Thus the mean count per sampled product is asymptotic to
\(\alpha(c_2/c_1)(\log X)^\delta\). For the first total the conductor
cutoff is \(N(A)X^2\), since the primes are odd, good and the twist
is trivial at two. For the second it is a bound on the largest
conductor in the cube.

**Proof.** With \(k\to\infty,\ k\le C\log\log X\), test the **full**
product by the [uniform estimate (8)](HECKE_GROWING_PAIRINGS.md#uniform-estimate-on-a-face)
using one block of all \(k\) primes. For each of heights one through
three take the last one, two or three primes respectively as active,
starting at height two for \(\mathcal P\). With high probability the
last three satisfy \(\log p\ge k^{12}\) by the size cut above.
Impose those individual cutoffs and apply (8) with the original
denominator. The sign of each test multiplied by its availability
has mean \(o(1)\). Hence each test halves the mass still available
up to \(o(1)\), giving \(\mathbb E E_8(d)=\alpha+o(1)\).
For the second total use (2)–(3) and boundedness to get
\(\mathbb E[Z_8(d)/2^k]=\alpha+o(1)\) at each such \(k\).

Here are details on the normalizations. For \(w(d)=z^{\omega(d)}\)
on this support and zero elsewhere,
\[
           \sum_{d\le X} w(d)\sim c_z X(\log X)^{z\delta-1}.
\]
For \(z=1\) compare [Bellaïche–Soundararajan, Theorem 6](https://arxiv.org/pdf/1508.02095#page=6)
with trivial group. To cover both weights directly, put \(b=z\delta\).
The fixed-field prime theorem with its integrable error gives
convergence of the product for \(c_z\) to a positive constant
by partial summation of \(({\bf1}_{p\in\mathcal S}-\delta)/p\).
Factoring out \(\zeta(1+s)^b\) therefore gives
\(\sum w(d)d^{-1-s}\sim c_z\Gamma(b)s^{-b}\) as \(s\downarrow0\).
It follows that \(H(X)=\sum_{d\le X}w(d)/d\sim(c_z/b)(\log X)^b\).
Indeed give \(t=\log d/\log X\) probability proportional to
\(w(d)e^{-t}/d\). The moments of \(e^{-t}\) tend to
\((1+l)^{-b}\) at each integer order \(l\), those from the density
\(t^{b-1}e^{-t}/\Gamma(b)\) on \(t>0\). Polynomial approximation
on \([0,1]\) gives convergence, so one can integrate
\(e^t{\bf1}_{t\le1}\) since the limit has no atom at one.

Now distinguish a prime in the sum weighted by \(\log d\). This gives
\[
 \sum_{d\le X} w(d)\log d=
 z\sum_{a\le X}w(a)
       \sum_{\substack{p\le X/a,\ p\in\mathcal S\\p\nmid a}}\log p
                       \sim b X H(X).
\]
For \(a\le X^{1-\epsilon}\) the inner sum is uniformly
\((\delta+o(1))X/a\), since omissions cost at most \(\log a\).
The rest costs \(O(X(H(X)-H(X^{1-\epsilon})))\). Let
\(\epsilon\downarrow0\) and use partial summation to remove the log.
Finally under either weight \(k\sim b\log\log X\) in probability.
As in the [product bound (2)](HECKE_GROWING_PAIRINGS.md#counting-products),
the large-product upper bound after weighting is proportional to
the Poisson weights at \(k-1\) with mean \(b\log\log X+O(1)\)
times \(X(\log X)^{b-1}\). Products below \(\sqrt X\) contribute
\(O(\sqrt X\log X)\) by the divisor bound. Weighting leaves the
conditional law at each \(k\) unchanged. This proves (10).
\(\square\)


## The full count law on six-dimensional subspaces

**Corollary (Odd binomial counts).**
Inside a sampled growing cube, list the six-dimensional linear
subspaces \(U\) of \(K\) with nonsingular restricted polar form.
Separate them by \(b=|(U\cap Z)\setminus\{0\}|\), either 35 or 27.
For each type the fraction of these spaces with \(N_3(U)=l\)
converges in probability to
\[
             \begin{cases}
                2^{1-b}\binom bl & l\ \text{odd},\\
                0               & l\ \text{even}.
             \end{cases}                                      \tag{11}
\]
In particular every possible odd count of each type occurs with
high probability in a single cube. All directions including ones
with overlapping prime supports are counted.

**Proof.** Fix a regular history. First take such a space with
minimum tail weight at least three. By the prescription argument
before (5), the third table on its \(b\) points is uniform up to
\(O(\exp(-c n^6))\) in total variation on a translate of the
restrictions of zero-constant cubics. Every such cubic has even
weight there. Multiply by \(1+Q|_U\) and sum over the binary
six-space, where every monomial of degree at most five sums to zero.

There is only one dependency. Extend a relation on the \(b\)
points by zero elsewhere and choose its value at the origin so
it kills constants too. As a function on the full six-space
it is orthogonal to all cubics, hence is quadratic of degree at
most two. Indeed all quadratics are orthogonal by the same
degree bound and the dimensions add to \(22+42=64\). This
quadratic \(R\) satisfies \(qR=0\) for \(q=Q|_U\). To see directly
that \(R\) is a multiple of \(1+q\), use symplectic coordinates
where the top part of \(q\) is the sum of three disjoint edges.
In degree four of \(qR\), a cross edge of \(R\) times the third
disjoint edge can occur only once. Thus all cross coefficients
vanish. The three parallel coefficients agree by comparing each
pair of whole edges. Subtract the corresponding multiple of
\(1+q\). A remaining linear term would give a nonzero cubic term
against a disjoint edge, and a remaining constant must vanish too.
This gives codimension one. By (8) the translate is exactly the
odd tables. Thus a single such space has the law in (11) up to
the stated error.

Both types have proportions bounded below among all six-spaces.
For a random ordered basis the six singleton and fifteen polar
entries are jointly asymptotically uniform. At step \(i\) exclude
a span meeting the ambient radical nontrivially, at exponentially
small cost by the rank bound. Prescribing pairings with the previous
vectors cuts an affine slice of codimension \(i-1\). On it the
remaining quadratic has rank at least \(n/3-2(i-1)\), so its
value is balanced up to exponentially small error. On a
nonsingular six-space the sign sum has absolute value eight by
squaring, giving the two stated sizes. Both occur by adding
linear forms to the sum of three disjoint edges, for instance
zero or the sum of both variables of the first edge.

Two independent uniform spaces of either specified type are in
direct sum with no nonzero word of tail weight at most two in
that sum except with probability \(2^{-n+O_C(\log n)}\). This
follows by counting the short words for two unrestricted random
bases and then conditioning on the types. On a good pair the
two cubic restrictions can be prescribed independently by
projection. The preceding calculation therefore gives conditional
variance \(2^{-n+O_C(\log n)}\) or smaller for each empirical
frequency. This proves (11) on removing the regularity cuts.
\(\square\)


## Reproduction and limits

Run [check_eight_count.py](hecke-slice-profiles/replay/check_eight_count.py)
with Python 3.10 or later and assertions enabled. It enumerates the
maximal paired column spaces in even lengths two through eight
(counts \(1,3,15,105\)) and tests all 10,368 mixed-column choices
for three disjoint bases in four rows. Exactly 2,592 survive.

There is also a finite control with a nonzero carry. For
\(Q=x_1x_2+x_3x_4\), the 16,384 zero-constant cubic coefficient
lists give each of 512 third tables on the ten zeros exactly 32
times. The count histogram is \(32\binom9i\). For \(Q=0\) instead,
every cubic has even weight on the sixteen points. Independent
fair point bits off the origin would give the wrong answer. The
checker also computes the four limiting even moments above.
It checks the parity assertion for all 32,768 polar tables in six
variables with two different lifts each, including 13,888 nonsingular
tables. Exact convolutions on disjoint edges test (8) on 72 more
models through height seven, with both singular and nonsingular
polar forms. All 64 linear shifts of the six-variable symplectic
example have restriction rank 34 on 35 points or 26 on 27 points
and odd carry. These are finite algebra checks. They do not sample primes, prove
the cancellations or give a local limit law for individual counts.
