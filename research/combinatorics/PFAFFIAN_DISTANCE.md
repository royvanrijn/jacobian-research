# Sharp distances from higher coefficient bits

A rank-two change flips a four-space Pfaffian with probability
\(105/256\) in the uniform local model. This number is the sharp
limiting relative minimum distance at positive rate. In particular,
**the third bit breaks the second bit's \(3/8\) ceiling**. The codes
may be nonlinear.

Put \(P_0=1\) and define
\[
 P_s=\prod_{j=1}^s(1-2^{1-2j}),\qquad
 \Delta_s=(1-2^{-2s})P_s,\qquad
 \Delta_\infty=\prod_{j\ge1}(1-2^{1-2j}).
\]
Here \(s\) is the order of the Pfaffian. The coefficient bit is
number \(s+1\).

| Bit | Dimension of the restriction | Sharp limiting distance |
|---|---:|---:|
| Second | 2 | \(3/8\) |
| Third | 4 | \(105/256=0.41015625\) |
| Fourth | 6 | \(13671/32768=0.417205810546875\) |
| \(s+1\) | \(2s\) | \(\Delta_s\) |
| Unrestricted | variable | \(\Delta_\infty=0.419422441795\ldots\) |

Indeed \(P_s\) is the nonsingularity probability for a uniform binary
alternating matrix in dimension \(2s\), by splitting off one symplectic
pair at a time. With \(x=2^{-2s}\),
\(\Delta_{s+1}/P_s=(1-x/4)(1-x/2)>1-x\).
We use \(5/12\le P_s\) for \(s\ge1\) by subtracting the sum of the
tail factors' deficits after the first factor, and
\(\Delta_s<\Delta_\infty<P_5<0.42\).

## Model and statements

Use the [layer law](HIGHER_BITS.md#proof-of-the-single-coordinate-law)
and the level-1724 form in
[Universal Binary Codes in One Modular Form](../../unpublished/universal-binary-codes/main.tex),
Theorem 2.1 and §§6, 8. The fixed primes are \(1\bmod4\), the one moving
prime \(q\) is \(3\bmod4\), and all are nonsquares modulo 431. Each
coordinate has its own fixed odd support \(S\) from the pool and reads
\[
  2^{-s-(|S|+1)/2}c\left(q\prod_{p\in S}p\right)\bmod2 .
\]
Require integrality for **every** eligible \(q\) before selection.
A live coordinate has old graph nullity \(2s+1\) and a row detecting
that kernel. It tests nonsingularity of the first Cassels–Tate form on
the surviving \(2s\)-space. Other admissible coordinates give zero
on that row. First bits, if included, are fixed on a row.

Take relative natural densities among eligible moving primes at each
fixed finite design, then send the length \(n\) to infinity. The
selected law is uniform on a binary code \(C\) with rate
\(\log_2|C|/n\) and minimum Hamming distance \(d\). Throughout, the
number of fixed primes is \(m=O(\sqrt n)\). Selectors in the
constructions may compute functions of the lower bits, including
rank tests. They need no requested-layer coefficient. The law and
code membership are required on the selection. We do not impose
code membership on rejected primes. The arithmetic
inputs retain the [manuscript's review limits](../../unpublished/universal-binary-codes/README.md),
including its ordinary comparison. There are no height, efficiency or
independent verification claims.

**Theorem F (Fixed order).**
For each fixed \(s\ge2\) and \(0<\delta<\Delta_s\), any fixed positive
rate
\[
                  R<(\Delta_s-\delta)^2/\log 2                \tag{1}
\]
is attainable in the limit with \(d\ge\lceil\delta n\rceil\) for all sufficiently
large \(n\).
Here and below \(\log\) is natural. A first-bit pivot and a rank
threshold on second bits suffice, with density tending to \(1/2\).
In particular \(s=2,\ \delta=2/5,\ R=1/10000\) work.
With additional tests on the same lower bits, rate \(1/1000\) and
\(\liminf d/n\ge\Delta_s\) hold together, still at density tending
to \(1/2\). All outputs on the pivot are Pfaffians of restrictions
of **one** alternating form, with no offsets. For \(s=1\) the
[plane construction, Theorem 3](THETA_GRASSMANN.md#the-distance-of-a-random-puncturing)
already attains \(3/8\) in the limit using just the pivot.

**Theorem C (Converse for arbitrary supports).**
If the rate and selection density are bounded below by positive
constants then, even with arbitrary selection and mixed orders \(s_i\),
\[
                d/n\le n^{-1}\sum_{i=1}^n\Delta_{s_i}+o(1).
                                                               \tag{2}
\]
Take \(\Delta_0=0\). Orders may grow with \(n\). Translations of the
individual restrictions are allowed. In particular the limits in the
table are ceilings, and the endpoint in Theorem F is a limit.

**Theorem G (Growing order).**
The limit \(\Delta_\infty\) itself is attainable at rate \(1/1000\)
and density tending to \(1/2\). Here each length uses one order
\(s=\Theta(\sqrt n)\). Matched pairs of fixed auxiliary primes
implement translations of the common form inside the individual
readings. There is still just one raw coefficient per output. In all
three existence assertions for \(s\ge2\), if a power-of-two code size
is desired, one can retain exactly half of the full message cube by a
fixed ordering of the admitted forms. This gives density \(1/4\)
and the same limits.

The distinction between (1) and the endpoint is useful. A fixed
distance slack permits a union bound over all pairs. At the endpoint
we only need to discard occasional bad **messages** for rank-two
differences. Conversely, a bound on the average distance over all
messages would say little about a dense selection. We locate affine
families containing many distinct selected words and control which
coordinates can vary on them.

## The local calculation

Over \(\mathbb F_2\) the Pfaffian \(p\) of an even alternating
matrix is the indicator of nonsingularity. For covectors \(f,g\),
expansion in perfect matchings gives
\[
 p(M+f\wedge g)+p(M)=
 \sum_{a<b}(f_ag_b+f_bg_a)\,p(M_{\widehat a\widehat b}).
                                                               \tag{3}
\]
Indeed grouping terms by the vertices matched using the perturbation
gives zero on four or more such vertices, by rank at most two.
The empty Pfaffian is one. Thus the change is alternating bilinear
in \(f,g\). If the two are linearly independent, use them as the first two
dual basis vectors. The flip is the Pfaffian on their common kernel.
For \(M\) uniform in dimension \(2s\) and independent uniform
covectors (which can be linearly dependent), the flip probability is
\[
 (1-2^{-2s})(1-2^{1-2s})P_{s-1}=\Delta_s.                    \tag{4}
\]
In four dimensions this is \((15/16)(7/8)(1/2)\).

We use binary Fourier analysis with uniform averages. The characters
on \(\operatorname{Alt}(Y)\) are
\(\chi_T(B)=(-1)^{\langle T,B\rangle}\) for
\(T\in\bigwedge^2Y\), paired by evaluation on wedges. Their
orthogonality follows by translating by any point where a nontrivial
character is negative. In particular they are an orthonormal basis.
The bivector \(T\) defines an alternating form on the dual space, and
\[
 \mathbb E_{f,g}\chi_T(f\wedge g)=2^{-\operatorname{rank}T}.   \tag{5}
\]
Average first over \(g\) to test whether \(f\) is in its radical.

For comparison, [Abiad, Alfarano and Ravagnani, Lemma 3.7](https://arxiv.org/pdf/2405.09254#page=5)
gives the adjacency spectrum for differences of **exact** rank two
over finite fields. Formula (5) includes the zero step. Their
rank-metric bounds do not measure Hamming distances of the outputs.
[Nogin, Theorem 3](https://www.researchgate.net/publication/245681409_Codes_associated_to_Grassmannians)
computes the full plane spectrum. The low-bias linear hypothesis in
[Guruswami–Mosheiff, Theorem 1](https://arxiv.org/pdf/2109.11725#page=8)
does not follow for the higher Pfaffian image. We prove the needed
distance estimates here and make no priority claim.

## Fixed order construction

### Realizing the restrictions

Let \(W=\mathbb F_2^t,\ K=\binom t2\) and use the independent core
\(X=\langle a\rangle\oplus W\), with pivot \(a\). Choose the core with
all insertion changes zero by
[Independent changes at a third vertex](ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing).
On \(z(a)=1\) pull the pairing on \(X\cap\ker z\) back by
\(w\mapsto w+z(w)a\). Call the result \(B\). The pivot event is that
the first bit on \(aq\) equals one, of density \(1/2\). Conditional on this pivot the
form \(B\) is uniform by Lemma 8.2 of the manuscript. Its entries
are exactly the second bits on the pivot triples, since insertion
of all omitted vertices has zero change on the corrected classes.
This uses the zero-change case of the cited lemma also when the
whole core has odd dimension after correction.

Write \(l=2s\). For any prescribed \(l\)-space \(V_i\) use the
entire core and \(t-l\) helpers whose rows vanish on \(a\) and form
a basis of \(V_i^\perp\) on \(W\). Choose the helpers together by
Lemma 8.3 of the manuscript, after fixing the core. As in the
[one-pivot proof](THETA_GRASSMANN.md#reading-arbitrary-planes),
the independent columns force zero helper components, leaving old
kernel \(\langle a\rangle\oplus V_i\). On the pivot, preservation
of the pairing gives the output \(p(B|_{V_i})\). Global divisibility
holds by the old nullity. There are \(2t+2-l\) factors including
\(q\). A list of \(O_s(t)\) rows suffices even for all \(V_i\).
For a given \(V\) and \(w\notin V\), a random row kills \(V\)
and detects \(w\) with probability \(2^{-l-1}\). Fewer than
\(2^{(l+1)t}\) tests suffice, so the union bound gives such a list.
This separation property gives spanning by duality.

### Comparing two messages

Keep forms of rank at least \(t/2\). The rejected fraction is \(o(1)\).
In fact for a uniform alternating form on an \(a\)-space,
\[
       \Pr(\operatorname{nullity}\ge b)\le4\,2^{-b(b-1)/2}.     \tag{6}
\]
There are at most \(4\cdot 2^{b(a-b)}\) subspaces of dimension \(b\),
by counting ordered bases and using
\(\prod_{j\ge1}(1-2^{-j})>1/4\) (multiply the first two factors
and bound the rest by one minus the sum of their deficits).
Each costs \(b(a-b)+\binom b2\) zero entries in an adapted basis.

Consider two different retained forms \(B,B+D\), with
\(\operatorname{rank}D=2r\). Pull them back along \(l\) independent
uniform samples in \(W\), initially allowing linear dependence.
The pair of pullbacks of \(B,D\) has, up to \(O_s(2^{-t/2})\)
in total variation, the law
\[
           (M,\ \sum_{j=1}^r f_j\wedge g_j),                   \tag{7}
\]
with \(M\) uniform alternating of size \(l\) and all covectors
independent uniform, also independent of \(M\). For the second
marginal use symplectic normal form for \(D\). For any joint
character using some entry \(ab\) of the first pullback, fix all
sampled vectors but those two. The exponent in the remaining
variables has bilinear part \(B\) or \(B+D\) and affine terms.
Averaging over the first variable forces a linear equation of
rank at least \(t/2\) on the other. Thus this coefficient has
absolute value at most \(2^{-t/2}\). Fourier inversion uses only
a bounded number of coefficients at fixed \(s\). Conditioning
on a frame changes the law by \(O_s(2^{-t})\) and gives a uniform
\(l\)-space.

By (5) and orthogonality the disagreement in (7) is
\[
 q_r=2\sum_{T\ne0}\widehat p(T)^2(1-2^{-r\operatorname{rank}T}).
                                                               \tag{8}
\]
In particular \(q_1=\Delta_s\) by (4), and
\(q_\infty=2P_s(1-P_s)\) by Parseval. The worst difference has
rank two. Since each nonconstant multiplier is at most \(1/4\),
\[
 q_r\ge\Delta_s+\tfrac34(q_\infty-\Delta_s)
          >\Delta_s+0.04 \qquad(r\ge2).                       \tag{9}
\]
Here \(q_\infty\ge 2(5/12)(7/12)\).

### From a single test to minimum distance

Take \(t\) largest with \(K\le Rn\), so \(t=\Theta(\sqrt n)\)
and \(K/n\to R\). Sample \(n\) spaces independently. For a fixed
pair with mean disagreement \(p_*\), the chance of relative distance
below \(p_*-b\) is at most \(\exp(-2nb^2)\). Indeed the centered
log moment generating function of a bit has second derivative
at most \(1/4\) by tilted variance. Sum the resulting quadratic
bounds and apply exponential Markov with parameter \(-4b\).
For (1), a union bound over at most \(2^{2K}\) ordered pairs
succeeds by (7)–(8). The map is injective on the retained set,
so each word has exactly the same selected mass.

For the endpoint use \(R=1/1000\). By (9), all pairs with
difference of rank at least four have distance at least
\(n\Delta_s\) with probability tending to one, since even
\(0.03^2>R\log 2\). For rank two, let \(\epsilon_n=n^{-1/5}\).
At a fixed retained \(B\) there are at most \(2^{2t}\) such
differences. The probability of any retained neighbour at
distance below \(n(\Delta_s-\epsilon_n)\) is at most
\[
        2^{2t}\exp(-n\epsilon_n^2/2)=o(1).
\]
Thus the expected fraction of bad messages is \(o(1)\). By Markov
some designs meet the first condition and lose only \(o(1)\) of
the cube to these deletions. The selector checks (3) for all
rank-two differences with a retained neighbour. This only uses
proper sub-Pfaffians calculated from the second-bit entries. For
four-spaces it is a test of linear expressions in those entries.
No comparison of requested coefficients is needed. Fix the design
before taking prime densities. This proves Theorem F.

## Affine families in a dense selection

We prove Theorem C. First reduce the arithmetic to a statement
about uniform forms. In a row and a refined progression, list
**all matrix entries** on a basis of each live space \(V_i\).
Lemma 8.2 gives these as restrictions of a uniform form \(B\)
on \(Y=\mathbb F_2^m\) up to fixed alternating offsets \(A_i\).
A form on the sum extends to \(Y\) with constant fibre size.
As in [Proposition 4](THETA_GRASSMANN.md#how-much-information-one-prime-can-supply)
there are at most \(2^{2m+1}\) components. Indeed record the row,
the choice modulo eight and the \(m\) old quadratic signs. For
equal records the comparing character splits at every old place.
In the comparison of Lemma 8.2 each relation among the listed
basis wedges has residual quadratic character supported at
\(2,431,\infty\) and the old primes. Its values agree by these
records and the common class of nonsquares modulo 431. Thus the
two translates agree **before** applying the Pfaffians. This
argument applies to all entries together, regardless of old
nullity. In a component we therefore have a deterministic word
\[
             F_i(B)=p(B|_{V_i}+A_i)                           \tag{10}
\]
or a constant. No affine assertion about the image of (10) is needed.

Write \(|C|=2^k\) and let \(\alpha>0\) bound the selected density
below. In each component discard words having unselected conditional
mass greater than \(2^{-k/2}\) in that component. The union of the
discard lists has size at most \(2^{2m+1+k/2}=o(2^k)\).
Uniformity on \(C\) gives unselected mass at least
\(\alpha(1-o(1))\) to \(C\) outside that union. Hence in one
component the preimage \(S\) of these remaining codewords has
uniform measure at least \(\alpha/2\). Every fibre in \(S\) has
measure at most \(2^{-k/2}\). We need no conditional selection
densities inside the components.

For a covector \(f\), call \(B+f\wedge Y^\vee\) its slice through
\(B\). The map on this slice is affine by (3). For all but
\(o(1)\) of \(B\) in \(S\), all but \(o(1)\) of the \(f\)'s give
slices with at least \(n\) **distinct** words from \(S\).
To see this, write \(h_x\) for the indicator of the fibre in \(S\)
of word \(x\), and \(\rho_x=\mathbb E h_x\). Put
\(L=\lceil 6\log_2 n\rceil\). By (5),
\[
 \begin{aligned}
 \mathbb E_{B,f,g}\sum_x h_x(B)h_x(B+f\wedge g)
 &=\sum_{x,T}\widehat h_x(T)^2\,2^{-\operatorname{rank}T}\\
 &\le 2^{2mL}\sum_x\rho_x^2+2^{-L}\sum_x\rho_x
 =O(n^{-6}).
 \end{aligned}                                                 \tag{11}
\]
There are at most \(2^{2mL}\) low-rank matrices by factoring
through dimension \(L\). For fixed \(f\) and a uniform slice, the
left side averages the sum of squared relative fibre sizes there.
On slices with fewer than \(n\) words, the squared relative size
of \(S\) is at most \(n\) times that sum. Cauchy–Schwarz and then
Markov give the assertion since \(S\) has positive density.

Call a slice with at least \(n\) distinct such words good.
For a good slice and **any** subspace \(G\le Y^\vee\) of
codimension at most a fixed \(c\), some coset in the \(g\) variable
still gives \(N\ge n/2^c\) distinct such words. Count distances
over unordered pairs. Each varying coordinate separates at most
\(N^2/4\) pairs, and its flip probability from \(B\) over \(g\in G\)
is \(1/2\) by linearity. Therefore
\[
 (1-1/N)d/n\le
 \frac1n\sum_i\Pr_{g\in G}[F_i(B+f\wedge g)\ne F_i(B)].         \tag{12}
\]
The coset need not pass through \(B\). The varying columns are the
same on every coset.

We may now average (12) over \(f\) in any subspace \(H\) of
bounded codimension, even one chosen after seeing \(B\). The bad
fraction increases by at most \(2^{\operatorname{codim}H}\). The
space \(G\) may even depend on \(B,f\). When \(G=H\) write
\(a_i(B,H)\) for the flip probability with both covectors uniform
independently in \(H\). Two monotonicities will be useful.

* Shrinking \(G\) at fixed \(f\) can only decrease the flip probability.
* Shrinking \(H\) for both covectors can only decrease \(a_i(B,H)\).
  Indeed it is \((1-2^{-r})/2\) for the rank \(r\) of the alternating
  form (3) restricted to \(H\).

## The ceiling for bounded orders

Suppose first that \(\dim V_i\le D\) for all live tests, with \(D\)
fixed. For every \(\epsilon,\eta>0\) there is a fixed \(H\) of
codimension bounded in terms of \(D,\epsilon,\eta\) such that,
except on an \(\eta\) fraction of **all** forms \(B\),
\[
         \sum_i a_i(B,H)\le \sum_i\Delta_{s_i}+\epsilon n.     \tag{13}
\]
This estimate works for any nonempty list, with its own length.

Start with \(T=0\) in \(Y\). While a nonzero coset in \(Y/T\)
belongs to at least \(\gamma n\) images of the \(V_i\), adjoin
any representative to \(T\). Each of those intersection dimensions
\(\dim(V_i\cap T)\) increases, and their sum is at most \(Dn\).
Thus \(\dim T\le D/\gamma\).
Set \(H=T^\perp\) in \(Y^\vee\) and condition on \(B|_T\).

For one test put \(J=V_i\cap T\). Its matrix on \(J\) is fixed.
On a complement inside \(V_i\) the remaining entries, including
the cross entries, are independent fair bits up to the fixed offset.
Expose the cross entries too. Split off a nonsingular summand of
the form on \(J\), leaving its radical of dimension \(h\) paired
against the complement by a matrix \(L\) with \(h\) rows. If
\(\operatorname{rank}L<h\) the output is fixed zero. Otherwise
split off these \(h\) pairs. Explicitly, in a basis where
\(L=(I_h\ 0)\), expansion at the radical vertices leaves the
Pfaffian on \(\ker L\). Its form is uniform alternating, since the
first elimination just added a fixed matrix to the free block.
The covectors vanish on \(J\) and restrict independently and
uniformly to this remaining space. Thus (4) gives conditional
mean at most \(\Delta_{s_i}\), including the constant case in
dimension zero.

At termination each image in \(Y/T\) contains fewer than \(2^D\)
nonzero cosets, so at most \(2^D\gamma n^2\) ordered pairs have
intersecting images beyond zero. For the other pairs extend a
basis of \(T\) by lifts of both image bases taken in the respective
spaces. Their still free matrix entries are disjoint, proving
conditional independence. The conditional variance of the average
is at most \(2^D\gamma\). Taking
\(2^D\gamma<\eta\epsilon^2\) proves (13) by Chebyshev.

Choose \(\eta<\alpha/4\). Some \(B\) in \(S\) has both (13) and
the good-slice property from (11). Use \(G=H\) in (12), average
over \(H\), and then let \(\epsilon\) decrease to zero. This
proves (2) for all bounded orders, in particular the sharp
\(105/256\) upper bound without any injectivity assumption.

## Orders growing with length

The preceding variance bound depends on dimension. We next show
that a concentration failure among large spaces can only come from
many nearby tests. A change of coordinates makes all tests near one
centre bounded-dimensional. Only one extra linear condition on
\(g\) is needed per centre.

### Covariance of two tests

Encode a test by the pair \((V,A)\) of its space and offset. For
\((V',A')\) put \(I=V\cap V'\) and
\[
 b=\dim V-\dim I,\quad b'=\dim V'-\dim I,\quad
 R_0=\operatorname{rank}((A+A')|_I),\quad
 \rho=b+b'+R_0.
\]
Here the sum of offsets is taken after restriction.
For uniform \(B\), the covariance of the two scores
\(a_i(B,Y^\vee)\) is bounded in absolute value by
\(5\cdot 2^{-\rho/3}\).

To prove this, each score before applying the offset is a function
of the rank of the restricted form by change of basis. Its Fourier
coefficients are consequently constant on bivectors of a given
rank, by symplectic normal form. Applying the offset multiplies
them by the corresponding signs. Only nonzero bivectors supported
in \(I\) contribute to the covariance, by orthogonality. Here the
support is the image of the associated map from the dual, of
dimension the rank. A uniform rank-\(r\) bivector on \(V\) has
uniform support of dimension \(r\), contained in \(I\) with
probability at most \(2^{-br}\) by sampling a frame successively.
Cauchy–Schwarz and Parseval thus bound the covariance by
\(2^{-b}\), and likewise by \(2^{-b'}\).

For the offset bound we need the following sign estimate. On an
\(a\)-space let \(D\) have rank \(R_0\) and \(T\) be a uniform
bivector of positive even rank \(r\). Then
\[
                |\mathbb E_T\chi_T(D)|
                    \le 2^{-R_0}+4\cdot 2^{-a}.                \tag{14}
\]
Use a uniform \(r\)-frame and sum wedges of consecutive pairs.
The penultimate vector \(x\) is in the radical of \(D\) with
probability at most \(2^{-R_0}\). Otherwise average the last
vector outside the span of the preceding \(r-1\). The character
sum is zero unless that span lies in \(\ker D(x,-)\), and its
normalized magnitude then equals \(1/(2^{a-r+1}-1)\).
Conditional on \(x\), all the other \(r-2\) preceding vectors lie
in this hyperplane with probability at most \(2^{-(r-2)}\).
This gives (14). Grouping the covariance by rank in \(I\) and
using (14) bounds it by \(5\cdot 2^{-R_0}\), since the absolute
products of Fourier coefficients sum to at most one by
Cauchy–Schwarz. At least one of the three parameters is at least
\(\rho/3\), as required.

### Changing the reference space

In \(Y\oplus Y^\vee\) with quadratic form \(Q(x,u)=u(x)\), set
\[
 L(V,A)=\{(x,u):x\in V,\ u|_V=A(x,-)\},\qquad
 L_0=0\oplus Y^\vee .
\]
Each is an \(m\)-space on which \(Q\) vanishes. Conversely every
such space has this form. Project to \(V\) in \(Y\). The vertical
kernel is \(V^\perp\) by polarization and dimension, and \(Q=0\)
gives alternation of the induced form. The test (10) is one
exactly when \(L(V,A)\) meets the graph of \(B\) trivially.
Two test spaces intersect in dimension \(m-\rho\). Indeed their
common first coordinate is in the radical of the offset difference
on \(I\), and the freedom in the second coordinate is
\((V+V')^\perp\). Hence \(\rho\) satisfies the triangle inequality
by intersecting inside a middle space. Its parity is the sum of
the parities of the two projected dimensions.

Choose a centre \(L_*=L(U,A_*)\) with \(\dim U\) even. An isometry
sending \(L_*\) to \(L_0\) is obtained by adding an alternating
extension of \(A_*\) to the second coordinate as a function of
the first, then swapping the \(U\) and \(U^\vee\) coordinates
in a splitting of \(Y\). Every transformed test has projected
dimension its distance from the centre, still even. Whenever
the centre bit is one the transformed graph is a graph of some
alternating \(B'\). On this event the change \(B\mapsto B'\)
is injective. In particular any exceptional set of uniform
measure \(\eta\) in the new coordinates costs at most \(\eta\)
of the original measure on the event of success.

Let \(X_B:Y\to Y\) be the invertible map on first coordinates
of this graph change. To keep the centre bit one when varying
\(B\) by \(f\wedge g\), impose its zero change by (3), a single
linear equation on \(g\) for fixed \(B,f\). Then the change of
\(B'\) is precisely
\[
           (f\circ X_B^{-1})\wedge(g\circ X_B^{-1}).           \tag{15}
\]
For a nonzero step the two old graphs meet above
\(\ker f\cap\ker g\), so the new difference has rank two with
radical the image of that intersection under \(X_B\). Over the
binary field this determines it uniquely. A zero step is immediate.

### Combining the estimates

Fix a small error \(\epsilon>0\). All dimensions and codimensions
called bounded in this argument may depend on \(\epsilon,\alpha\),
and are independent of \(n\). Choose \(s_0\) with
\(\Delta_{s_0}>\Delta_\infty-\epsilon\). Handle orders below \(s_0\)
by (13) with error \(\epsilon\) and exceptional probability less
than \(\alpha/16\). Ignore constants. Among the remaining tests,
while some centre in the remaining list has at least \(\gamma n\)
remaining tests within distance \(D\), remove that ball as a group.
There are at most \(1/\gamma\) groups. For the leftover list the
variance of the sum of unrestricted scores divided by \(n\) is at
most \(\gamma+5\cdot 2^{-D/3}\), by the covariance bound. Fix
\(\gamma\) small and \(D\) large so that Chebyshev allows error
\(\epsilon\) with exceptional probability below \(\alpha/16\).
The expectation of this sum divided by \(n\) is exactly the
corresponding sum of \(\Delta_{s_i}/n\) by (4).

For each removed group fix a bounded list of alternative
centres within bounded distance of its centre. At least one
must succeed for each \(B\) outside an exceptional set
of arbitrarily small prescribed measure. Here are details. In the centre's space of dimension
\(a\) take random subspaces of codimension \(h\), a sufficiently
large fixed even integer, restricting the offset. Use the zero
space if \(a\le h\). By (6) the probability of nullity \(j>h\)
can be made arbitrarily small. For a fixed matrix with \(j\le h\),
sample \(a-h\) independent uniform vectors before conditioning
on a frame. Their images in the symplectic quotient of dimension
\(a-j\) are linearly independent with probability at least \(1/4\)
by the product used to prove (6). Given independence, their span is uniform.
A uniform even \(l\)-space in a symplectic space of dimension at
least \(l\) is nonsingular with probability at least \(P_{l/2}\).

To check this last bound, sample an independent \(l\)-frame.
The first vector has some partner in its span with probability
at least \(1-2^{1-l}\), by drawing the remaining \(l-1\) vectors
outside the successive spans. Until a partner occurs at most half
the available vectors remain orthogonal to the first. Given
success choose a partner uniformly among those in the span pairing
to one. Every containing \(l\)-space for a given pair has the
same weight, since each has the same number \(2^{l-1}\) of
partner choices. The rest of the space in the orthogonal
complement of this pair is thus uniform. Induct from \(l=0\).

Success in the quotient forces the original samples to be a
frame. Hence a uniform subspace of codimension \(h\) succeeds
with probability at least \(P_{(a-h)/2}/4\). Repeated independent
trials followed by averaging over the lists prove the assertion.

The alternative centres are at distance at most \(h\) from the
original. For each of them change coordinates as above. All tests
in the group now have dimension at most \(D+h\). Apply (13)
in these coordinates with error \(\epsilon\) per unit group
length and exception probability as small as needed. Its right
side is at most \((\Delta_\infty+\epsilon)\) times group length,
within \(2\epsilon\) per coordinate of the original target.
There are boundedly many groups and candidate centres. First make
the total failure probability for the lists less than \(\alpha/16\).
Then take the sum of the exception probabilities in (13) over
the fixed lists below \(\alpha/16\). Injectivity on each successful
chart justifies this last union bound.

Choose \(B\in S\) outside all these exceptions satisfying (11)'s
good-slice conclusion. Pick a successful centre per group. Intersect
the space for the small orders with the pullbacks under
\(f\mapsto f\circ X_B^{-1}\) of the spaces from (13) for the chosen
centres. Call this bounded-codimension intersection \(H\).
Draw \(f\) uniformly there and restrict \(g\) to \(G\le H\) by
the one equation per chosen centre. For every group the actual
flips agree with (15) on this sampling set. In bounding its mean
above, first drop the equations on \(g\) in the **transformed**
bilinear expression, then enlarge both transformed covector
spaces to the one from (13). Both operations can only increase
the mean by the two monotonicities after (12). For the small
orders and leftover tests use the same monotonicities in the
original coordinates. Thus the average in (12) is bounded by
the right side of (2) with error at most \(4\epsilon+o(1)\).
Take \(n\) large first, then let \(\epsilon\) decrease. This
proves Theorem C.

## Attaining the limit with a growing order

Using every annihilator needed in the proof of Theorem F would
give a pool constant depending on \(s\). Instead take \(t\) even,
\(K=\binom t2\), and use the whole \(t\)-space for each coordinate.
The task is to implement enough translations with only \(O(t)\)
fixed primes.

### Matched auxiliary pairs

Use the same zero-change core, pivot and entry probes as in
Theorem F. Given any list \(D_1,\ldots,D_b\) of alternating
forms on \(W\), extend each by zero on the pivot. Adjoin \(b\)
disjoint adjacent pairs of auxiliary primes, with all other
edges to the core and between pairs zero. For any subset \(J\)
of the pairs use the whole core and the complete pairs in \(J\).
We can arrange that on the pivot this one reading is
\[
                        p(B+\sum_{j\in J}D_j).                 \tag{16}
\]
The support has \(t+2+2|J|\) factors including \(q\), old nullity
\(t+1\) and surviving space the corrected \(W\), since each
edge is a nonsingular block. Thus the required bit is number
\(t/2+1\), globally admissible.

Here is the arithmetic modification of the preservation argument.
Choose the two primes of each pair in order. Require each to be
one modulo eight and all previous primes and \(13\bmod431\).
Prescribe its row as specified, using the graph theorem. For
the first prime prescribe zero change on the core on inserting
it into the core alone. For the second prescribe change \(D_j\)
on the core on inserting it into the core plus its partner.
Both prescriptions are possible by the single-space part of
Lemma 8.2, taking the full previous row and using the stated
old subset. In the second case the row detects just the partner,
so the entire core survives. These comparisons concern signed
twists, whether or not a reference set is an output support.

The change for each insertion stays the same on \(X\cap\ker z\)
with earlier complete pairs and \(q\) also present. In fact apply
the local comparison in the proof of Lemma 8.3 to that insertion
with its specified base set. The inputs have zero components on
all auxiliaries and are common Selmer classes by the graph
description. They vanish locally at the inserting prime by its
zero row on \(X\), and at \(q\) by the row equation. The inserting
character splits at two, infinity and all earlier vertices,
including the partner. At 431 all base parameters are units
and become squares over the same unramified quadratic extension.
The remaining local conditions are good and unramified. Thus the
two comparisons have identical local contributions, just as
for zero change. In particular the partner edge does not require
the row on the partner to vanish. Insert the chosen pairs in order
and pull back by the pivot correction. The prescribed changes
vanish on the pivot direction, proving (16).

### A small space of translations

Let \(M\) be uniform alternating in even dimension \(t\).
For a fixed difference \(D\) of rank at least four, orthogonality
and (14) give
\[
 \Pr[p(M)\ne p(M+D)]\ge
             2P_{t/2}(1-P_{t/2})(1-1/16-4\cdot2^{-t}).        \tag{17}
\]
Indeed group the nonconstant squared Fourier coefficients of \(p\)
by rank and average the translation sign on each rank orbit.
The right side exceeds \(0.455\) for large \(t\). For rank two
the flip probability is \(P_{t/2-1}\) by (3), since this fixed step
already has rank two.

We need (17) with small **constant** loss for every translate
of a linear space \(\mathcal L\) of dimension \(O(t)\). We give
the argument because rank-distribution identities for a single
linear code, such as [Ravagnani, Lemma 30 and Theorem 31](https://arxiv.org/pdf/1410.1333#page=9)
for rectangular matrix codes, do not directly give a joint estimate
on two shifted alternating matrices.

Fix an integer \(k_0\) to be chosen large and put \(l=2k_0+1\).
Require the annihilator of \(\mathcal L\) under upper-triangle
pairing to contain no nonzero bivector of rank at most \(2l\).
Then on **any** coset of \(\mathcal L\), every joint moment of
total degree at most \(l\) in
\[
           Z(M)=|\ker M|,\qquad Z(M+D)=|\ker(M+D)|
\]
equals its full-space average, for every fixed \(D\). Expand the
powers by ordered tuples of kernel vectors. The conditions specify
the form on at most \(l\) vectors against the entire space. These
rows have their full uniform law subject to alternation and linear
relations. Otherwise a nonzero character of the row image would
vanish on the projection of \(\mathcal L\), giving a nonzero
annihilator that is a sum of at most \(l\) wedges. That sum has
rank at most \(2l\). Inconsistent prescriptions have probability
zero in both models.

For \(j\ge1\) put
\[
 T_j(Z)=\prod_{i=1}^j\frac{1-Z/4^i}{1-1/4^i}.
\]
Nullity is even, so \(Z=4^u\) with \(u\) integral. This polynomial
agrees with \(p\) up to \(u=j\), and \(T_l\le p\) everywhere
since \(l\) is odd. On either the full space or any coset,
\[
 \mathbb E(T_{k_0}-p)^2
    =\mathbb E(T_{k_0}^2-p)
    \le\mathbb E_{\rm full}(T_{k_0}^2-T_l)=O(2^{-k_0}).       \tag{18}
\]
For \(u>j\), \(|T_j(4^u)|\le 2\cdot2^{2uj-j(j+1)}\).
Multiply by the full-space bound \(4\cdot2^{-u(2u-1)}\) from
(6), squaring the polynomial bound for \(j=k_0\).
The resulting exponents for the two tails at \(u=k_0+1\)
and \(u=l+1\) are respectively \(-k_0-1\) and \(-(l+1)^2\),
and decrease at least geometrically in the summands thereafter.

The flip probability is the squared \(L^2\) norm of
\(p(M)-p(M+D)\). Replacing both indicators by \(T_{k_0}\)
changes the norm by \(O(2^{-k_0/2})\) by (18), also on the
shifted coset. The squared norm after replacement agrees exactly
by the joint moments. Thus we can fix \(k_0\), independent of
\(t\), to lose less than \(0.004\) in probability compared with
(17). Every coset then gives flip probability at least
\(\Delta_\infty+0.03\) for all differences of rank at least four
for large \(t\).

### The rank-two error must tend to zero

Choose \(b=(4l+4)t\) independent uniform generator forms \(D_j\)
and take their span as \(\mathcal L\). Failure of the annihilator
condition has probability at most \(2^{4lt-b}\) by the matrix
factorization count and a union bound. Moreover for any fixed
message \(B\) and rank-two difference, average the flips over
all \(2^b\) subsets in (16). The nonempty subset sums are pairwise
independent uniform forms, since distinct nonzero binary coefficient
vectors are independent. The average differs in expectation from
\(P_{t/2-1}\) by at most \(2^{-b}\) and has variance at most
\(2^{-b}\). By Chebyshev and a union bound over at most \(2^{2t}\)
differences, the expected fraction of \(B\)'s with any deviation
larger than \(1/t\) is \(o(1)\). Fix generators meeting the
annihilator condition with only \(o(1)\) exceptional messages.
Keep the nonexceptional messages of rank at least \(t/2\).
A uniform subset yields the uniform law on the span, even if
the generators have relations.

Take \(t\) largest even with \(K\le n/1000\) and sample \(n\)
subsets independently. For rank at least four the same all-pairs
bound as in Theorem F works with slack \(0.03\). For rank two
each remaining mean is at least \(\Delta_\infty-1/t\), so the
same deletion argument with \(\epsilon_n=n^{-1/5}\) leaves
\(1-o(1)\) of the cube with relative distance at least
\(\Delta_\infty-\epsilon_n\). Both the preliminary deviation
test and the last deletion test use only (3) on the known offsets
and second-bit entries. The selector has density tending to
\(1/2\), and injectivity gives exact uniformity in the prime limit.
The pool has \(t+1+2b=O(\sqrt n)\) fixed primes. Together with
(2) this proves Theorem G.

## Finite checks and review boundary

Run `python3 research/combinatorics/replay/pfaffian_distance.py`
from the repository root with assertions enabled. The deterministic
standard-library replay on CPython 3.12.3 used binary elimination
on all \(2,64,32768\) matrices in dimensions two, four and six.
Direct wedge counts gave the first three values of (4). The
two-step counts were \(15/32,3885/8192,1982295/4194304\), agreeing
with (8) by integer Walsh transforms. In dimension four it tests
(3) on all \(64\cdot256\) inputs and enumerates all 135 even
test spaces. Two coordinate changes, with centre dimensions two
and four, verify the projected dimensions and (15) on 5120 and
3808 admissible graph steps respectively. In dimension six the
two cosets cut out by one rank-six equation agree in 20 joint
moment comparisons through degree two, using the first shift of
each rank in binary edge order. A rank-two equation fails the
same suite as a negative control.

These checks concern finite binary identities. The proofs of
concentration, admissibility and positive rate are written arguments.
The replay does not verify the arithmetic comparison, exhibit prime
witnesses or optimize the achievable rate at a specified distance.
