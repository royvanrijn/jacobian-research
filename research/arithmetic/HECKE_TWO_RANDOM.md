# Random two-prime graphs at 431

Let \(E=[1,-1,1,-9,-8]\) and \(G_d=E^{(d)}\). As in the
[twist density theorem](HECKE_TWO_DENSITY.md), take the positive squarefree
\(d\equiv1\bmod8\) with \((d/431)=1\) and write \(Z\) for those with
\(\operatorname{Sel}_2(G_d)=0\). Their relative density among these eligible
parameters is \(\prod_{j\ge1}(1-2^{1-2j})\). We study the distribution
**within** \(Z\).

Here is one sampling rule. Take primes in \((d,2d]\) that are \(1\bmod8\),
nonsquares at 431 and squares at each completely split prime of \(E[2]\)
dividing \(d\). Sample distinct primes uniformly, in labelled order.
For a density-one set in \(Z\), as \(d\) grows, the colours on every
fixed number of sampled vertices become independent with the following law.
Here \(D=G_d^{(pq)}\), \(\Sha=\Sha(D/\mathbb Q)\), and \(2\operatorname{Sel}_4\)
means the image in two-Selmer.

| Colour | Arithmetic test on a pair | Probability |
|---|---|---:|
| \(0\) | \(\operatorname{Sel}_2(D)=0\) | \(1/2\) |
| \(K\) | Rank zero and \(\Sha[2^\infty]\simeq(\mathbb Z/2)^2\) | \(1/4\) |
| \(L\) | \(\dim\operatorname{Sel}_2(D)=2\) and \(2\operatorname{Sel}_4(D)=\operatorname{Sel}_2(D)\) | \(1/4\) |

Colour \(0\) also gives rank zero, with trivial two-primary group.
Colour \(L\) makes no assertion about rank or the eventual lifting height.

## The sampling theorem

Write \(V=E[2]\). Use all primes \(p\in(Y,2Y]\) away from \(2\cdot431d\)
with \((p/431)=-1\), exactly the good odd transpositions there.
Partition them into **cells** by
\[
             p\bmod8,\qquad ((p/\ell))_{\ell\mid d,\ \ell\in\mathcal S},
             \qquad \mathcal S=\{\ell\nmid 2\cdot431:
                         \operatorname{Frob}_\ell|_V=1\}.
\]
Write \(s(d)=\#\{\ell\mid d:\ell\in\mathcal S\}\). Any one cell can be
used. This ensures \(pq\) is a square at two and at the indicated split
primes. No residue condition modulo another vertex is imposed.

**Theorem 1 (One interval).**
Fix \(a>0,\ 0<\eta<1\) and \(A>0\). For all but
\(O_{a,\eta,A}(X/(\log X)^A)\) of the \(d\in Z,\ d\le X\), the following
hold simultaneously for every cell and every real
\[
                      X^a\le Y\le \exp(X^{1-\eta}).                 \tag{1}
\]
They also hold for any one \(Y\ge X^a\) without the upper bound, uniformly
in \(Y\) with the exceptional set then allowed to depend on \(Y\).

* The cell has size
  \[
        N=(1+o(1))2^{-3-s(d)}\int_Y^{2Y}\frac{dt}{\log t}.
  \]
* For a prescribed labelled colouring \(H\) of all pairs on \(k\le N\)
  vertices, with colour counts \(m_0,m_K,m_L\), its frequency among
  ordered distinct samples is
  \[
       2^{-m_0-2m_K-2m_L}+O\big(k^2\exp(-c\sqrt{\log X})\big).     \tag{2}
  \]
  For \(k\le c_1\sqrt{\log X}\) the **total variation** distance of
  the full array from independent colours is \(o(1)\). Here \(c,c_1>0\)
  can depend on the fixed parameters.

In particular there is one subset of relative density one in \(Z\) on
which the product law holds asymptotically for every fixed \(k\), uniformly for
\(d^a\le Y\le\exp(d^{1-\eta})\) for every fixed \(a,\eta\) as above.
The result includes sampling uniformly conditional on all vertices
lying in the same cell, by mixing over cells. It does not mix different
cells **within** a sample.

**Corollary 2 (Probabilistic universality).**
In the total variation range with \(k\to\infty\), with probability
\(1-o(1)\) the sample realizes every three-coloured complete graph on
at most \(1+\lfloor(1-\epsilon)\log_4 k\rfloor\) vertices as an induced
subgraph, for fixed \(0<\epsilon<1\). This includes every simple graph
of that size with only colours \(0,K\) on its pairs. The limiting
countable random graph almost surely contains every countable
three-coloured graph in its given order on a subsequence.

There is also a random graph made entirely of rank-zero pairs.
For \(k\le c_2(\log X)^{1/4}\) with \(c_2>0\) sufficiently small,
the probability that every pair has colour \(0\) or \(K\) is
\((1+o(1))(3/4)^{\binom{k}{2}}\). Conditional on this event the graph
whose edges are the pairs with trivial two-primary group is within
\(o(1)\) in total variation of \(G(k,2/3)\). Conditioning here excludes
the lifting colour, even when such a pair happens to have rank zero.

The countable assertion concerns the random **limit**. The earlier
[countable construction](HECKE_TWO_DENSITY.md#4-two-ways-to-code-a-nonedge)
gives actual increasing prime sequences. We distinguish both conclusions
from a [fixed-base limit](#the-order-of-limits).

## Why four pairings enter

For one base we do not have a bounded-degree Frobenius description of
the absolute first pairing as the second prime moves. The
[quartic formula](HECKE_RADO_PRIME_ROWS.md#one-quartic-field-for-each-sum-of-bits)
has a residue symbol above the moving prime itself. Instead we estimate
inner products of the signed pairing matrices for **different** bases,
even after multiplying each by arbitrary separate vertex weights.
This allows Bessel's inequality to control the largest possible bias
on rectangles, which in turn controls every finite graph.

[Lemma 2 of the density proof](HECKE_TWO_DENSITY.md#3-affinely-independent-products)
compares two bases with identical local conditions. We will compare
*any* distinct \(d,e\in Z\). Their singleton classes at \(p\) can differ.
Squaring the weighted sum introduces a second prime \(p'\) with the same
class difference. In the sum of the four pairings the moving twist
cancels up to one cup product of old classes. This correction, and the
fact that it preserves the desired sign change, are central to the proof.

## Local switches and the old classes

Use the [graph kernel proof](HECKE_RADO_FAMILY.md#the-exact-graph-criterion)
with the original local conditions of \(G_d\) at its bad places.
At an odd good transposition the unramified line and the unique other
singular line are the good and ramified Kummer conditions. This follows
from [Mazur–Rubin, Lemmas 2.10–11](https://arxiv.org/pdf/0904.3709#page=7)
and the common quadratic form in
[Klagsbrun–Mazur–Rubin, Lemmas 5.2 and 5.4](https://arxiv.org/pdf/1111.2321#page=12).
For two vertices of one cell the twist by \(pq\) preserves the old
conditions. At 431 both primes are nonsquares, at infinity they are
positive, and at two and the split divisors use the cell. At transposition
divisors of \(d\) both conditions are the unique ramified line for \(E\).
At three-cycle divisors local \(H^1\) vanishes. All other good places
away from the pair keep the unramified condition.

Switch just the line at \(p\), keeping the old conditions, even when
the single twist by \(p\) would change them. Localization into the new
line is injective by base vanishing, and the
[parity formula, Theorem 3.9](https://arxiv.org/pdf/1111.2321#page=7)
gives a generator \(x_{d,p}\), ramified at \(p\).
Let \(A_d(p,q)\) be its unramified localization at \(q\) in binary
coordinates. Reciprocity gives symmetry. Subtracting the ramified
coordinates leaves a base class, hence zero. Thus switching both lines
gives zero for \(A_d=1\) and the plane on \(x_{d,p},x_{d,q}\) otherwise.
On the plane write \(B_d(p,q)\) for the first Cassels–Tate bit on that
basis, reading \(1/2\) as one. Its alternating form has radical
\(2\operatorname{Sel}_4\) by [the lifting rule](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group).
Bit zero gives \(L\), and bit one gives \(K\) by Kummer and the
[order-four exclusion](HECKE_TWO_DENSITY.md#2-grouping-by-local-conditions).
Conversely in case \(K\) the double image is zero by Kummer, since
there is no rational two-torsion. This proves that the table is a partition.

Take distinct \(d,e\in Z\) and let \(S\) consist of infinity, two, 431
and the prime divisors of \(de\). Put
\[
 \mathcal H=H^1_{\mathrm{unr\ outside}\ S}(\mathbb Q,V),\qquad
 T=\bigoplus_{\ell\in S}H^1(\mathbb Q_\ell,V).
\]
In \(T\) write \(J\) for the localization of \(\mathcal H\) and
\(L_d,L_e\) for the products of the respective Kummer conditions.
These are Lagrangians by the [proof of Theorem 3.9](https://arxiv.org/pdf/1111.2321#page=7).
Both bases have zero Selmer group. Thus localization on \(\mathcal H\)
is injective and \(J\) is complementary to each of \(L_d,L_e\).
All dimensions are \(O(|S|)\), since outside the fixed places an
unramified two-dimensional module at an odd prime has local dimension
at most four.

For any transposition \(q\notin S\) put \(v(q)=x_{d,q}+x_{e,q}\).
This belongs to \(\mathcal H\) since the two ramified local classes
at \(q\) coincide. Moreover, for \(h\in\mathcal H\), reciprocity gives
\[
       \langle h|_S,x_{d,q}|_S\rangle_T
          =\lambda_{\sigma_q}h(\operatorname{Frob}_q),              \tag{3}
\]
where \(\sigma_q\) is the action on \(V\), and
\(\lambda_\sigma:V\to\mathbb F_2\) is the nonzero functional killing
\((\sigma-1)V=V^\sigma\). Indeed the unramified and ramified lines
pair perfectly. The same holds for \(e\). Since each \(L_d,L_e\)
pairs perfectly with \(J\), the functional on the right determines
both old localizations linearly and hence determines \(v(q)\) linearly.
Consequently the indicator of \(v(q)=v\) has a binary Fourier expansion
in the signs
\[
                    (-1)^{\lambda_{\sigma_q} h(\operatorname{Frob}_q)}
                      \qquad(h\in\mathcal H)
\]
with absolute coefficient sum at most one. This will keep the degrees
of the fields used for individual terms bounded.

## The comparison across bases

Use the cell conditions here without any interval cutoff.
Fix a cell for each of \(d,e\), and use their intersection. Partition
the first vertices \(p\) by the two localizations \(x_{d,p}|_S,x_{e,p}|_S\).
There are at most \(2^{O(|S|)}\) parts. For distinct \(p,p'\) in the same
part write
\[
  u=x_{d,p}+x_{e,p}=x_{d,p'}+x_{e,p'},\qquad
  w=x_{d,p}+x_{d,p'}=x_{e,p}+x_{e,p'} .                          \tag{4}
\]
The first equality uses injectivity on \(\mathcal H\), and \(w|_S=0\)
in cohomology. Set \(S'=S\cup\{p,p'\}\).
For \(q\) outside \(S'\) in the intersection let \(F(q)\) be zero
unless all four adjacencies vanish. On these common nonedges put
\[
   F(q)=(-1)^{B_d(p,q)+B_e(p,q)+B_d(p',q)+B_e(p',q)}.
\]
Extend by zero off the intersection.

**Lemma 3 (Four pairings).**
On primes outside \(S'\), \(F\) is a sum of \(2^{O(|S|)}\) bounded
Frobenius class functions with coefficients of modulus at most one.
Each uses a Galois field of absolutely bounded degree unramified outside
\(S'\). Each function has mean zero on every coset of the normal
subgroup generated by inertia at \(p\).

### The cochain identity

Partition the common nonedges by \(v=v(q)\) and by the local squareclasses
of \(q\) at \(S'\). Use binary quadratic characters \(\chi_b\) for the
squareclass of \(b\). Index the four entries by \(i=(f,l)\) where
\(f=d,e\) and \(l=p,p'\), and put \(x_i=x_{f,l}\).
Choose representatives using \(x_{d,p},u,w\) and their sums as in (4),
so \(\sum_i x_i=0\) as cocycles. Further partition by the Frobenius
conjugacy class on
\[
              V,\quad x_{d,p},u,w,v,\quad
              \alpha=\chi_{de},\quad\beta=\chi_{pp'} .             \tag{5}
\]
This notation means the quotient recording the action and all the
listed values, with multiplication by the cocycle rule. Its order is
bounded absolutely. All the indicated cocycles are unramified at \(q\).
For \(v\) the local class is zero because the ramified generators agree.
For every \(x_i\) it is zero by the four nonedge tests.

Take one reference prime \(r\) in each nonempty part. Mark primes over
\(q,r\) giving the same representative \(g\) in (5), and write \(\sigma\)
for its action on \(V\). Add global coboundaries to \(x_{d,p},u,w,v\)
to make all four vanish on \(g\). This is possible by local vanishing,
preserves (4) when the other representatives are defined by addition,
and works at every marked prime of this part. The cocycles now vanish
on the entire marked decomposition groups at \(q,r\).

Use the Weil pairing with \(\mu_2\) written additively. There is a
scalar cochain \(\gamma\) with
\[
                           \partial\gamma=w\smile v.              \tag{6}
\]
Indeed \(w|_S=0\) as a class. At \(p,p'\) both classes entering
\(v(q)\) vanish by symmetry of the nonedge tests. Elsewhere both
inputs are unramified. Thus (6) follows from Kummer theory and
[global Brauer injectivity, Theorem 4](https://www.numdam.org/article/AST_1992__209__215_0.pdf#page=6).
We can take \(\gamma\) unramified outside \(S'\). At any extra ramified
prime \(\ell\), restriction to inertia is a homomorphism by (6).
There are only finitely many by continuity. Since \(\ell\) is odd, add
\(\chi_\ell\) if necessary to kill that restriction. The differential
then makes \(\gamma\) constant on inertia cosets at each such prime.

Take global lifts \(z_i\) of the \(x_i\) to cocycles in
\(G_f^{(lr)}[4]\), four-Kummer off \(r\) and unramified \(V\)-valued at
\(r\). Here is the [relaxed-lift argument](HECKE_RADO_PRIME_ROWS.md#the-local-test)
for these curves. Enlarge the middle local condition at \(r\) to the
entire preimage of the two-Kummer line in the sequence with kernel and
quotient \(V\). Local point lifts give surjectivity, and the kernel
condition at \(r\) becomes unrestricted. The dual Selmer group on the
right of the pairing is therefore the strict line \(\langle x_i\rangle\)
in the plane. By [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
the new pairing restricts the old one in the right argument. Alternation
gives zero against that line for the left argument \(x_i\), hence a
global lift. Adjust by a coboundary to lift the chosen representative.
It is then \(V\)-valued at \(r\). Adding the kernel class \(x_{f,r}\)
if necessary removes the ramified component there while preserving the
other conditions. Inertia acts trivially on \(V\), so this is unramified
as a cocycle.

Identify the underlying four-torsion groups by twisting. The sum
\(Z_r=\sum_i z_i\) takes values in \(V\), since the doubles sum to zero.
It satisfies
\[
            \partial Z_r=\alpha\smile w+\beta\smile u.            \tag{7}
\]
In fact in the untwisted action the differential of \(z_i\) is
\(\chi_{flr}\smile x_i\). Changing the sign of a four-torsion value
adds its double. Summing gives (7), with the character of \(r\)
cancelled. The cochain \(Z_r\) is unramified outside \(S'\), even at
\(r\), by the choice of lifts and the unramified Kummer conditions at
other good odd primes.

We claim the sum of the four bits at \(q\) is
\[
          \lambda_\sigma Z_r(\operatorname{Frob}_q)
             +\gamma(\operatorname{Frob}_q)
             +\gamma(\operatorname{Frob}_r).                       \tag{8}
\]
For \(q\ne r\) use the \(z_i\) as global **cochains** for
\(G_f^{(lq)}[4]\). In those actions their differentials are
\(\chi_{qr}\smile x_i\). Choose \(y_d\) representing \(x_{d,q}\) and
\(y_e=y_d+v\) representing \(x_{e,q}\). In the sum of the four
[Morgan–Smith formulas, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
the required primitive can be taken to be \(\chi_{qr}\smile\gamma\),
since
\[
        \sum_{i=(f,l)}\chi_{qr}\smile x_i\smile y_f
               =\chi_{qr}\smile w\smile v.
\]
Any difference from the sum of individual primitives is a global
Brauer class, whose local invariants sum to zero.

At \(S'\) the character \(\chi_{qr}\) vanishes and the original lifts
are still local four-Kummer lifts. Away from \(S',q,r\) all terms may
be taken unramified and give zero, since the unramified quotient has
cohomological dimension one. At \(r\) use zero local lifts. Each
\(z_i\) there is unramified \(V\)-valued and each \(y_f\) unramified.
At \(q\) also use zero local lifts. The \(z_i\) are unramified
\(V\)-valued there, and both \(y_f\) have the same ramified class.
Pairing gives the first term in (8). At both \(q,r\), \(\gamma\)
is an unramified character locally, and cupping with the ramified
\(\chi_{qr}\) reads its Frobenius value. This proves (8). When \(q=r\)
the individual cocycle lifts give the first term directly, the last
two terms cancelling.

### The class functions and their ramification

Adjoin the values of \(Z_r,\gamma\) to (5). Equations (6)–(7) show
that multiplication is determined by these coordinates, so the new
quotient still has bounded order and is unramified outside \(S'\).
On elements above \(g\) the first two terms in (8) are invariant under
conjugation preserving \(g\) downstairs. Indeed if \(h\) centralizes
\(g\) downstairs then \(u(h),w(h),v(h)\) are fixed by \(\sigma\),
by evaluating their cocycle laws on \(hg,gh\). For any lift \(b\) of
\(g\), compare \(hb\) and \((hbh^{-1})h\) using (6)–(7).
The scalar coordinate is unchanged since \(w,v\) vanish on \(g\).
The vector coordinate becomes
\[
       h Z_r(b)+(1+\sigma)Z_r(h)
                         +\alpha(b)\sigma w(h)+\beta(b)\sigma u(h).
\]
Its projection is unchanged since the action of \(h\) commutes with
\(\sigma\) and the extra terms lie in \(V^\sigma\).
Thus the sign in (8) extends by conjugacy over the class of \(g\)
and by zero outside. The normalization at \(g\) is fixed for this
function.

Multiply by the remaining label indicators. Expand \(v(q)=v\)
using (3), and the squareclasses at \(S'\) by quadratic characters
of \(q\) (two binary signs at two). Each term adds at most one
old \(V\)-cocycle and one quadratic character. Its field has bounded
degree and the same ramification bound. The common nonedge tests
are already in (5). In total there are \(2^{O(|S|)}\) terms, including
the choices of parts. We need the following sign reversal even on
elements where an expanded indicator has lost its original restriction.

In the resulting finite quotient let \(P\) be the normal closure of
inertia at \(p\). There is \(j\in P\) fixing \(V\), killing
\(\alpha,\beta,u,v\), with \(w(j)\) arbitrary in \(V\). Indeed inertia
at \(p\) fixes \(V\), kills \(\alpha,u,v\) and gives a nonzero value of
\(w\) by separate ramification. Conjugates give all three nonzero
vectors by the \(S_3\) action. Products of two conjugates kill \(\beta\)
and their vector sums fill \(V\). They also kill any extra old cocycle.

There is an element \(h\) fixing \(V\) with \(\alpha(h)=1,\ v(h)=0\).
The squareclass \(de\) is nontrivial and positive, whereas the unique
quadratic subfield of \(\mathbb Q(V)\) is imaginary. Thus \(\alpha\)
is onto on the residual kernel. The image of \((\alpha,v)\) there
is a submodule of \(\mathbb F_2\oplus V\). Summing the three translates
of an element with first coordinate one by the order-three subgroup
gives \((1,0)\).

The commutator \(z=[h,j]\in P\) fixes (5) and all extra label
coordinates, since ordinary cocycles restrict to homomorphisms on the
residual kernel. By (6) and (7), comparing \(hj\) and \(jh\) yields
\[
                        \gamma(z)=0,\qquad Z_r(z)=w(j).
\]
Above \(g\), choose \(w(j)\) with \(\lambda_\sigma w(j)=1\).
Left translation by \(z\) reverses the sign and preserves every
other test. On a conjugate fibre use a conjugate of \(z\), still
in \(P\). The functions vanish on the other fibres. This proves
coset cancellation, and hence Lemma 3. \(\square\)

## Cancellation when both primes move

Let \(\mathcal P_R\) be **all** primes in \((R,4R]\) and
\(M=\#\mathcal P_R\asymp R/\log R\). For a real matrix \(F\) on this set put
\[
  \|F\|_\square=\sup_{|f|,|g|\le1}
     \left|M^{-2}\sum_{p,q\in\mathcal P_R}F(p,q)f(p)g(q)\right|.
\]
For a cell \(C\) of base \(d\), use the same local tests throughout
\(\mathcal P_R\), and define two matrices on distinct vertices in \(C\)
by
\[
       T_{d,C}=(-1)^{A_d},\qquad
       K_{d,C}={\bf1}_{A_d=0}(-1)^{B_d},                          \tag{9}
\]
taking the second to be zero on edges. Set both to zero elsewhere,
including the diagonal. The product below is entrywise.

**Proposition 4 (Weighted comparison).**
Fix \(a>0\). For \(R\ge X^a/2\), \(d,e\le X\) in \(Z\) with
\(\omega(d),\omega(e)\le (\log\log X)^2\), uniformly in the chosen cells,
\[
   \|T_{d,C}\|_\square\ll_a \exp(-b\sqrt{\log R}),\qquad
   \|K_{d,C}K_{e,C'}\|_\square\ll_a \exp(-b\sqrt{\log R})
                       \quad(d\ne e)                              \tag{10}
\]
for some \(b=b(a)>0\). Here \(\omega\) counts distinct prime factors.

**Proof.** We detail the uniformity of the
[faithful character argument](HECKE_GROWING_PAIRINGS.md#the-saving-in-a-box).
For the second bound partition \(p\) as in (4), discarding rows outside
the intersection. In one part \(U\), Cauchy–Schwarz in \(q\) removes
\(g(q)\). The squared unnormalized sum is at most
\[
  M\left(M|U|+
    \sum_{\substack{p,p'\in U\\p\ne p'}}
        \left|\sum_{q\in\mathcal P_R} F_{p,p'}(q)\right|\right),     \tag{11}
\]
where \(F_{p,p'}\) is the function of Lemma 3, zero at excluded primes.
Crucially all restrictions involving \(q\), apart from its interval,
are now in that lemma.

For the first bound no partition is necessary. For distinct \(p,p'\)
in \(C\), the analogous function on \(q\in C\) is
\((-1)^{\lambda_{\sigma_q}(x_{d,p}+x_{d,p'})(\operatorname{Frob}_q)}\).
Expand the cell by quadratic characters as before, retaining the
transposition test. In the normal closure of inertia at \(p\), products
of two conjugates still give every vector on this sum and kill every
quadratic character. This again gives coset cancellation. Here use
\(S\) formed with just \(d\).

Expand each bounded class function in irreducible characters. Any
constituent factoring through the quotient by \(P\) has zero coefficient,
by coset cancellation. Thus the fixed field of the kernel of **each**
contributing character is ramified at \(p\). On that field the character
is faithful and irreducible. All degrees, the number of characters per
function and their coefficients are bounded absolutely. These Galois
fields have discriminant at most \(R^{B}\) for some fixed \(B=B(a)\).
Indeed the ramified primes divide \(2\cdot431depp'\), bounded by a fixed
power of \(R\). In bounded degree the local discriminant exponents are
bounded, by tameness at large primes and the different bound
\(e_{\rm ram}-1+e_{\rm ram}v_\ell(e_{\rm ram})\) in each local field
(obtained from the derivative of an Eisenstein polynomial over its
unramified part, whose nonzero terms have distinct valuations modulo
\(e_{\rm ram}\)).

Apply [Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
over \(\mathbb Q\) with this degree bound and fixed \(\varepsilon>0\)
so small that \(2B\varepsilon<1/4\). At most \(O_a(R^{1/4})\) fields
are exceptional. Each excludes \(O_a(1)\) choices of \(p\) in the box,
since \(p\) divides its discriminant. For every other \(p\), all the
faithful prime sums at both endpoints are
\(O_a(M\exp(-b_0\sqrt{\log R}))\) for some \(b_0>0\), since \(R\)
exceeds the required fixed power of the logarithm of the discriminant.
Changing between ramification exclusions costs \(O(|S|+2)\) per term.
For excluded \(p\) use the trivial bound \(M\) on the original inner sum.

Insert these bounds in (11), take square roots and sum over the parts.
All factors \(2^{O(|S|)}\) are \(\exp(o(\sqrt{\log R}))\), including the
cost of the partition. The diagonal and the exceptional fraction
\(O_a(R^{1/4}/M)\) are smaller still. This gives (10). \(\square\)

## How many primes are in a cell?

Discard \(d\le X\) with \(\omega(d)>(\log\log X)^2\), at cost
\(O_A(X/(\log X)^A)\) for any fixed \(A\), since
\(\sum_{d\le X}2^{\omega(d)}\le\sum_{m\le X}\lfloor X/m\rfloor\).
For a further exceptional set of the same order the following argument
ensures the asserted cell sizes **simultaneously for all** \(Y\ge X^a\).

Expand the indicator using the four characters modulo 8, the sign
modulo 431 and the \(s(d)\) Legendre signs. Outside primes dividing
\(2\cdot431d\), each coefficient has magnitude \(2^{-3-s(d)}\).
The principal term gives the stated main term. Every other term uses a
nonprincipal quadratic character whose primitive conductor is between
\(m\) and \(8\cdot431m\) for a squarefree \(m\mid d\) supported on the
split primes. Indeed its odd part away from 431 is exactly \(m\).
The discarded primes cost \(O(1+\omega(d))\) per character.

For \(m\le(\log X)^D\), with \(D\) a sufficiently large fixed constant,
use [Green, Proposition 4.2 (4.4)](sources/green-roth-primes-2005.pdf#page=9)
on each reduced class and partial summation. The moduli are at most
\((\log(2Y))^{D+2}\) for large \(X\). This gives an error
\(O_{a,D}((Y/\log Y)\exp(-c_D\sqrt{\log Y}))\) per character including
the principal estimate, decreasing \(c_D>0\) to absorb polynomial
logarithmic factors.

For larger \(m\), use the same faithful character theorem in degree
two with \(\varepsilon=1/8\). There are \(O(U^{1/2})\) values
\(U<m\le 2U\) giving any exceptional field, since the field determines
\(m\) and has discriminant at most \(16\cdot431U\).
Discard all their multiples up to \(X\), costing
\[
        \ll X\sum_{\substack{U\ {\rm dyadic}\\U\ge(\log X)^D/2}}
                    U^{-1/2}\ll X(\log X)^{-D/2}.
\]
Take \(D>2A+2\). All remaining sums have the same shape of error
throughout \(Y\ge X^a\). Even relative to the principal coefficient,
\(2^{3+s(d)}=\exp(o(\sqrt{\log Y}))\) absorbs into the saving. This
proves the size assertion.

## Removing the absolute bias

For each remaining \(d\in Z\) at scale \(R\), let
\(\delta_d(R)=\max_C\|K_{d,C}\|_\square\).
Choose an optimizing cell and weights \(f_d,g_d\) in (9), reversing
one sign to make the average positive. In the probability space of
two independent uniform primes in \(\mathcal P_R\) put
\(H_d(p,q)=K_{d,C}(p,q)f_d(p)g_d(q)\). Their norms are at most one.
By (10) the off-diagonal inner products are bounded by
\(O_a(\exp(-b\sqrt{\log R}))\), since the weights for two bases still
separate. Applying Bessel's inequality with the Gram matrix bound gives
\[
     \sum_d\delta_d(R)^2
       \le 1+O_a\big(X\exp(-b\sqrt{\log R})\big).                    \tag{12}
\]
Indeed the synthesis map \((t_d)\mapsto\sum t_d H_d\) has squared norm
at most the maximum absolute row sum of the Gram matrix. Apply its
adjoint to the constant function one. The choice of weights **before**
this argument is what bounds cut errors instead of just pair frequencies.

Take dyadic \(R\) with \(R\le Y<2R\) for some \(Y\) in (1). There are
\(O(X^{1-\eta})\) choices. The exponential errors in (12) have a
summable tail over **all** dyadic \(R\ge X^a/2\), bounded after summing
by \(O_a(X\exp(-b_1\sqrt{\log X}))\) for some \(b_1>0\), by integration.
Thus the number of bases for which any such \(\delta_d(R)\) exceeds
\(\exp(-b_2\sqrt{\log X})\) is
\[
 \ll_a e^{2b_2\sqrt{\log X}}
         \left(X^{1-\eta}+X e^{-b_1\sqrt{\log X}}\right)
        \ll_{a,\eta,A} X/(\log X)^A
\]
on taking \(0<2b_2<b_1\). For a single unrestricted \(Y\ge X^a\)
only one \(R\) is needed.

Restrict to the cell in \((Y,2Y]\) by extending weights by zero.
Changing normalization to the \(N\) vertices costs
\((M/N)^2\ll 4^{s(d)}=\exp(o(\sqrt{\log X}))\). Hence both matrices
in (9) on this cell have cut norm \(O(\exp(-c\sqrt{\log X}))\).
Off the diagonal the three indicators are
\[
         (1-T)/2,\qquad (1+T)/4-K_{d,C}/2,\qquad
                         (1+T)/4+K_{d,C}/2,
\]
where \(T=T_{d,C}\). Each differs from its proposed constant in cut
norm by \(O(\exp(-c\sqrt{\log X}))\), including a possible \(O(1/N)\)
for diagonal entries. The signs in these formulas use \(B=1\) for \(K\).

## From cuts to random graphs

First sample with replacement, assigning any one colour on the diagonal.
Resampling to avoid collisions costs at most \(\binom k2/N\).
For a single pattern replace its pair indicators by their constants
one at a time. Fixing every vertex except the two endpoints leaves
separate bounded weights in those two variables, so each replacement
costs at most the cut error. This gives (2). For example a specified
triangle using each colour once has limiting frequency \(1/32\).

For total variation replace one pair at a time by a fresh independent
colour and test any event of the entire array. Condition on the other
vertices and the independent draws for already replaced pairs. Split
according to the colours on all other pairs incident to either endpoint.
There are at most \(3^{2k-4}\) choices and each restriction factors
into two vertex weights. On each part sum the differences for the three
possible colours of the replaced pair. Thus for \(k\ge2\) the total cost
including collisions is
\[
           O(k^2 3^{2k}\exp(-c\sqrt{\log X})+k^2/N)=o(1)
\]
for sufficiently small \(c_1\) in Theorem 1. The cases \(k\le1\) are
immediate. This proves the finite laws.

For the density-one formulation, apply the simultaneous result in
dyadic blocks \(X/2<d\le X\), first with \(a=\eta=1/j\), \(j\ge2\)
fixed. In successive blocks let \(j\) increase to infinity slowly
enough that at most \(X/j\) bases are discarded and the errors for
all \(k\le j\) are at most \(1/j\). Such thresholds exist for each
\(j\). The discarded set has density zero by summing dyadic blocks,
and \(Z\) has positive density by the twist density theorem. Every
stated fixed range in \(d\) is eventually covered. \(\square\)

For Corollary 2 let \(r=\lfloor(1-\epsilon)\log_4 k\rfloor\).
In the independent model each prescription of colours to \(j\le r\)
vertices has probability at least \(4^{-j}\) at each outside vertex,
independently. The probability that some prescription fails is at most
\[
         \sum_{j=0}^r\binom kj3^j \exp(-(k-j)4^{-j})=o(1),
\]
since the exponential saves \(\exp(-\Omega(k^\epsilon))\).
Successive extensions embed every indicated graph. Transfer by total
variation. In the countable independent limit, each of countably many
finite prescriptions occurs arbitrarily late almost surely. On that
single event the same induction embeds every countable graph.

For the conditional assertion, the smallest pattern probability in
the product law is \(4^{-\binom{k}{2}}\). For the stated smaller range
choose \(c_2\) so that \(c_2^2\log 2<c\) in (2). The error there is then
little-oh of this minimum. Thus every pattern has relative error \(o(1)\)
uniformly, and the same is true after summing over any nonempty family.
In the product law, avoiding \(L\) on all pairs has the indicated probability
and leaves independent edges of probability \((1/2)/(3/4)=2/3\).
Dividing the two relative estimates proves the conditional law. \(\square\)

## The order of limits

For example, (12) and (2) give convergence in probability over a uniform
base in \(Z\cap[1,X]\) for **any** common \(Y=Y(X)\ge X^a\), even if
\(Y\) grows faster than (1). In (1) the prime scale may even be selected
separately for each good base. The upper endpoint in (1) keeps the sum of the constant
terms in (12) over dyadic scales smaller than the number of bases.

**Open question (A fixed base).**
Is there a density-one subset of \(Z\) such that, for each fixed member,
(2) has the stated product limit as \(Y\to\infty\) in every cell?
The adjacency estimate already applies with a fixed base. The missing
step is absolute pairing cancellation, for example
\(\delta_d(R)\to0\) along all dyadic scales for each such \(d\).
Even a bound \(\sum_d\delta_d(R)^2\le1\) at each scale allows one
spike per scale, cycling through longer and longer initial lists and
visiting every base infinitely often. Interchanging the sum and the
upper limit would lose this possibility. The argument proves neither
the fixed-base statement nor a row law at prescribed old vertices.
