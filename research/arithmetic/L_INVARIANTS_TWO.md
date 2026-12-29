# Signed distributions of modular L-invariants at two

**Theorem BP2 (Tame level one).**
Fix either sign \(\sigma\). For even
\(k\) count the normalized newforms on \(\Gamma_0(2)\) with
\(a_2(f)=\sigma 2^{(k-2)/2}\), over \(\overline{\mathbb Q}_2\), once per
eigenline. Write \(v=v_2\), \(v(2)=1\), \(v(0)=+\infty\), and use the
Fontaine–Mazur invariant with \(\log_2(2)=0\) for the 2-adic logarithm.
For the empirical distribution of
\[
                           \frac6k v(\mathcal L_f)
\]
the supremum over real \(x\) of the absolute difference between its
cumulative distribution function and that of the uniform law on
\([-1,0]\) is \(O((1+\log k)/k)\) as \(k\) tends to infinity.
The same assertion holds with both signs combined. Counting through
weight \(T\) gives error \(O((1+\log T)/T)\) in each version.
One can count a possible zero invariant at \(+\infty\), or omit such
forms and renormalize. Their proportion is \(O((1+\log k)/k)\).
Individual nonvanishing is left open.

This is the \(p=2,N=1,\bar\rho^{\rm ss}=1\oplus1\) case of
[Bergdall–Pollack, arXiv:2407.17411v2, Conjectures 1.3 and 8.2](https://arxiv.org/pdf/2407.17411v2).
Their sign is the sign of \(a_p\), opposite to the Fricke sign here.
We give an internal proof using [G2](GHOST_TWO.md) and
[BC4](BUZZARD_SLOPES.md#the-full-level-two-spectrum). Their mathematical
review remains open. No priority claim is intended.

## The point of keeping both roots

[An, arXiv:2411.03278v2, Theorems 1.6, 3.14 and 4.17](https://arxiv.org/pdf/2411.03278v2)
relates variation of slopes to a derivative of \(U_p^2\). His distribution
theorem combines the signs and assumes \(p\ge11\) and a globally
irreducible, locally reducible very generic residual representation.
[Anni–Böckle–Gräf–Troya (ABGT), arXiv:1807.10082v2, §3](https://arxiv.org/pdf/1807.10082v2)
extract the polynomial for **one** sign from Fredholm derivatives.

The extra observation here is that the range of degrees available to a
dominant weight coefficient has length exactly the total degree of the
**two** forced factors. After division in characteristic zero its reduction
is a single monomial. It therefore has full norm at both signs, even when
their reductions coincide. This recovers signed valuations directly from
a family of Newton polygons. No comparison of individual interior
Fredholm and ghost coefficients is needed.

## Separation depths

Use the notation
\[
 k=4K+2e\ge12,\quad e=0,1,\quad c=2K+e-1,\quad
 d=\lfloor(K-e)/3\rfloor,\quad n=K-1-2d,\quad m=\lfloor n/2\rfloor .
\]
By BC4 the new ranks are
\(a_\sigma=(n+\sigma(-1)^{e+1}\mathbf1_{2\mid K})/2\), so their
minimum is \(m\). Set \(R=\lfloor\log_2 K\rfloor\), using real logarithms
in bounds. In the G2 chart let \(Z=K+t\), so the varying exponent is
\(k+4t\) and \(w=5^{k+4t}-1\). For \(s=v(t)\ge1\),
\(v(w-w_k)=s+4\).

For \(1\le j\le m\), set \(i=d+j,\ r_j=K-2i=n+1-2j\) and
\[
 E_j=r_j+\sum_{q=i-r_j+e}^{i+2r_j+e-1}v(q)
              -v(r_j!)-v((r_j-1)!),\qquad
 B_j=-\sum_{\ell=1}^j E_\ell,\quad B_0=0.                     \tag{1}
\]
The lower hull of \((j,B_j)\), \(0\le j\le m\), gives the left half of the
derivative polygon, read from the outside in. Write its successive slopes
as \(-\tau_1,\ldots,-\tau_m\), with multiplicity, so the depths
\(\tau_j\) are nonincreasing. The other half is its reflection, with
a horizontal unit segment inserted at the center for odd \(n\).
The empty list is allowed. At weights below 12 the only nonempty
new spaces are the one-dimensional spaces at 8 and 10, by the
dimension calculation in G2. Their paired lists are empty and (3)
below still applies to their single rank.

**Lemma BP2.1 (Dyadic separation).**
For \(s>R\) the \(n\) consecutive
slopes of \(U_2\) after the first \(d\) are
\[
 c-(\tau_j-s)_+\quad(1\le j\le m),\qquad
 c\quad(n-2m\text{ times}),\qquad
 c+(\tau_j-s)_+\quad(m\ge j\ge1),                              \tag{2}
\]
where \(u_+=\max(u,0)\). The surrounding slopes are strictly below
and strictly above \(c\), respectively. Thus every \(\tau_j>R\)
gives the exact threshold \(\tau_j+4\) in the \(w\) coordinate for
both indicated ranks. At equality the two slopes are still \(c\).

**Proof.** First take the Gauss valuation at depth \(s\) about \(K\)
in \(Z\). This gives each offset \(Z-h\) the value
\(\min(s,v(K-h))\). By [G2 (21)–(24)](GHOST_TWO.md#matching-the-ghost-ratios)
the successive ghost height differences are the valuations of the
pivots \(D_i\) of [BC1 (4), (11)](BUZZARD_CALEGARI.md#refining-the-weight-disc).
This holds for rational \(s\) by choosing a generic leading residue and
for real \(s\) by the piecewise linear formulas.

Through index \(K-1-d=d+n\) every nonzero integer difference \(K-h\)
in (11) has absolute value at most \(K\). Indeed, writing
\(K=3d+e+z\), \(0\le z\le2\), the largest upper offset is at most
\(3(K-1-d)+e-1=2K+2e+z-4\le2K\).
Hence all noncentral linear factors have their classical valuations
when \(s>R\). For the first \(d\) positions the partial-sum hull has
last slope strictly less than \(c\) by [BC1](BUZZARD_CALEGARI.md#returning-to-the-classical-space)
and [BC2 (18)](BUZZARD_SLOPES.md#sharp-upper-bound), if \(d>0\).
For \(i=d+j\) on the left and \(K-i\) on the right, the simple zero
and simple pole give respectively
\[
                   c+s-E_j,\qquad c-s+E_j
\]
by [BC1 (7)–(10)](BUZZARD_CALEGARI.md#what-survives-at-a-pole).
An unpaired middle pivot has valuation \(c\) by (9) there.
Indeed after removing the factor \(t\) or \(t^{-1}\), each pivot
has constant valuation on this punctured disc. Its leading coefficient
is respectively the derivative or residue calculated in BC1 (10).

Here is a bound for the infinite right side. For \(\ell\ge K-d\)
put \(b=2\ell-K,\ h=\lfloor(\ell-1+e)/2\rfloor\).
Then \(3\ell-e\ge2K\), \(b>0\) and \(h\le\ell/2\le b\).
In BC1 (11) the positive interval has length \(\ell-1+e\),
so it pays at least \(h\) at depth \(s\ge1\). The negative interval
has \(h\) offsets strictly greater than \(K\), with differences at
most \(b-1\). When nonempty their cost is at most
\(v(h!)+\lfloor\log_2(b-1)\rfloor<2b\), by counting multiples of
each power of two in a consecutive interval. The empty cost is zero.
Thus the increment exceeds \(4\ell-1+e-2b=c\).

We explain why exterior chords do not skip the ends of the central
interval. At sufficiently large finite depth the central increments
have mean \(c\) and every proper initial sum lies above the line of
that slope, by the reflected formulas. The bounds on both exteriors
therefore make \(d,d+n\) cuts of the hull (index zero is automatic).
If \(n=0\) the exterior bounds alone suffice. As the Gauss depth
increases from 1, the partition in [BC1, The geometry of one step](BUZZARD_CALEGARI.md#the-geometry-of-one-step)
only merges blocks. Specifically, the initial-sum argument and
(14a)–(14b) keep every existing nonsingleton together, including at
integer endpoints. A cut present at every large depth was therefore
present throughout. This uses the hull argument of BC1, independently
of its matrix inequalities.

Within these cuts subtract the slope \(c\) and start at height zero.
The heights are \(B_j+js\) and their reflections. On the left take
the lower hull through its first minimum, then continue horizontally
to the reflected minimum and reflect the descending part. This convex
minorant is maximal since every breakpoint is a data point. This
proves (2) at Gauss depth. At any actual weight of this depth the
heights through \(d+n\) are unchanged, since the nonzero offsets
there have valuation \(<s\). Later heights can only increase above
the Gauss heights, preserving those cuts and the strict right bound.
Apply G2. At \(t=0\) use the limiting formula, or the two endpoint
heights and the vanishing interior ghost coefficients. \(\square\)

### Exact radii for the other ranks

For clarity, the threshold of rank \(u\) means the smallest \(D\)
such that this rank has slope \(c\) throughout \(v(w-w_k)>D\).
Here is a finite formula also for the ranks left over by (2).
It distinguishes different directions on a circle.

Use \(g_0,\ldots,g_{2c}\) from G2, and let \(A\) be their distinct roots
together with \(w_k\). Write \(m_i(b)\) for the multiplicity at \(b\)
in \(g_i\), zero for \(g_0=1\). For each \(a\in A\) form the functions
\[
 H_i^a(x)=\sum_{b\in A,\ m_i(b)>0}m_i(b)\min(x,v(a-b))-ci,
       \qquad 0<x\le\infty .
\]
Let \(L_a(x),U_a(x)\) be the least and greatest minimizing indices.
The threshold for the absolute slope rank \(u=d+1,\ldots,d+n\) is
\[
 \sup_{a,x:\ u\notin(L_a(x),U_a(x)]}
                 \min(x,v(a-w_k)),                            \tag{3}
\]
with empty supremum zero. Use all breakpoints, crossings and intervening
open intervals of the finite piecewise affine lists, taking one-sided
suprema too. Distances of distinct centers are given by G2 (18).

Indeed terms beyond \(2c\) cannot minimize since their tilted heights
are at least \(3i(i+1)/2-ci>0\). For any weight choose a closest \(a\)
and take \(x=v(w-a)\). Maximality gives the displayed truncated
distances, including at ties. Conversely every positive rational
\(x\) is realized by avoiding finitely many leading residues in
\(\overline{\mathbb F}_2\), and infinity by \(w=a\). All finite
breakpoints are rational. The face of slope \(c\) runs precisely
from the least minimizer to the greatest. This proves (3), including
the case of a singleton minimizer. It is a formula for ordered
slopes, without asserting a radius of continuation of an eigenline.

## A signed transfer from the Newton polygons

We state the argument over \(\mathbb C_p\), with valuation \(v(p)=1\).
For a restricted series \(G\) in \(X\) let \(v_G(G)\) denote the minimum
coefficient valuation. We use the elementary fact that rescaling a
nonzero restricted series to valuation zero and reducing gives a
nonzero polynomial. Multiplicativity and addition of the least and
greatest surviving degrees under products follow over the residue field.

**Lemma BP2.2 (Two signs).**
Let \(F(t,X)=\sum_{j\ge0}t^j F_j(X)\)
be analytic on each closed bidisc \(v(t)\ge s>R,\ v(X)\ge0\) of
rational depth, with a factorization as a germ at \(t=0\)
on the closed \(X\)-disc of the form
\[
 F(t,X)=C(t,X)\prod_{\sigma=\pm1}\prod_{f\in I_\sigma}
                 (1-\sigma X u_f(t)),\qquad
 u_f(0)=1,\quad u'_f(0)=z L_f,
 \qquad z\ne0 .                                               \tag{4}
\]
Put \(a_\sigma=|I_\sigma|,\ n=a_++a_-\).
Suppose \(v_G(F_0)=H\) and its least and greatest minimizing
degrees are \(d,d+n\). For some list \(\tau_1,\ldots,\tau_M\) suppose
at each rational \(s>R\) and generic \(t\) with \(v(t)=s\) that
\[
 v_G(F(t,-))=H-\sum_i(\tau_i-s)_+,\qquad
 \text{extreme minimizing degrees }d+J,\ d+n-J,\quad
 J=\#\{i:\tau_i>s\}.                                          \tag{5}
\]
It suffices that (5) hold off the finitely many listed depths.
Here generic allows finitely many excluded leading residues per depth.
Then for each sign, with \(A=v(2)+v(z)\), there is equality of multisets
\[
       \{v(L_f): f\in I_\sigma,\ v(L_f)<-R-A\}
             =\{-\tau_i-A:\tau_i>R\}.                         \tag{6}
\]

**Proof.** Write \(g_j=v_G(F_j)\), allowing infinity. At a fixed rational
\(s>R\), rescale \(t\) by a scalar of valuation \(s\) and normalize the
bidisc series. Its reduction is a nonzero polynomial in two variables.
Specializing the first variable at a generic unit retains all its nonzero
\(X\)-coefficients. Consequently
\[
             \min_j(g_j+js)=H-\sum_i(\tau_i-s)_+ =:h(s).
\]
On each open interval avoiding the \(\tau_i\) the only minimizing
index is \(J\). Indeed any touching line must have the derivative of
the affine right side, by comparing at neighboring rational depths.
Thus at such a depth the reduction in \(X\) is, up to scale, that of
\(F_J\), with the extreme degrees in (5).

For all \(j\) we have the characteristic-zero factorization
\[
 F_j(X)=(1-X)^{(a_+-j)_+}(1+X)^{(a_--j)_+}Q_j(X).              \tag{7}
\]
Each term in the coefficient expansion of (4) differentiates at most
\(j\) distinct factors, so \(Q_j\) is restricted, \(v_G(Q_j)=g_j\)
and \(Q_0=C(0,-)\). Only a germ in \(t\) was used to divide.
At \(j=J\), the width in (5) is \(n-2J\). The polynomial removed
in (7) has constant coefficient one and unit top coefficient, and
degree at least \(n-2J\), strictly larger if \(J>\min(a_+,a_-)\).
Thus \(J\le\min(a_+,a_-)\) and the normalized \(Q_J\) reduces to
a monomial of degree \(d+J\). This gives \(v(Q_J(\pm1))=g_J\).
The same argument at zero gives \(v(Q_0(\pm1))=H\).

Fix a sign and write \(a=a_\sigma,\ b=a_{-\sigma}\). For \(0\le j\le a\)
let \(e_j^\sigma\) be the elementary symmetric function of the \(L_f\)
of that sign, with \(e_0^\sigma=1\). Substitute \(X=\sigma(1-y)\).
In \([t^j y^{a-j}]F\) exactly \(j\) distinct same-sign factors must
supply their linear \(t\) term. A higher derivative, a term from the
other sign or a positive \(t\)-degree of \(C\) leaves too many factors
of \(y\). Comparing (4) with (7) gives
\[
 2^{(b-j)_+}Q_j(\sigma)=2^b Q_0(\sigma)(-z)^j e_j^\sigma,
 \qquad
 v(e_j^\sigma)\ge g_j-H-jv(z)-\min(j,b)v(2)
                  \ge g_j-H-jA .                             \tag{8}
\]
There is equality throughout at \(j=J\). In particular a possible
extra coefficient on the larger side cannot lower the polygon.

Now minimize \(v(e_j^\sigma)+j(s+A)\). By (8) the minimum equals
\(h(s)-H\), attained at \(J\). By multiplicativity applied to
\(\prod_{f\in I_\sigma}(1+L_f X)\) at \(v(X)=s+A\) the same minimum is
\[
                \sum_{f\in I_\sigma}\min(0,v(L_f)+s+A).
\]
The two continuous piecewise linear functions agree on a dense set.
Their changes of slope for \(s>R\) give (6), including repeated
depths. A zero \(L_f\) contributes identically zero. \(\square\)

## The dyadic derivative

**Theorem BP2.3 (Exact common part).**
With (1), the multiset in
either sign strictly below \(-R-2\) is exactly
\[
                  \{-\tau_j-2:\ \tau_j>R\}.                   \tag{9}
\]
In the coordinate \(t=(k'-k)/4\), the corresponding valuations of
the eigenvalues of the linear coefficient of \(U_2^2\) on the local
newform families are \(k-2-\tau_j\), once per indicated \(j\)
in each sign. All remaining derivative valuations are at least
\(k-2-R\).

**Proof.** Use the cuspidal Fredholm determinant of G2 with
\(X\) replaced by \(2^{-c}X\), so slopes are shifted by \(-c\).
The series is analytic on the bidiscs in BP2.2. Indeed the polynomial
principal minors in [G2.1 (19)](GHOST_TWO.md#the-cuspidal-fredholm-determinant)
converge there also in Gauss norm, by the same uniform bounds on
the binomial factors. After scaling, the coefficient bound is
\(i(i+1)-ci\), tending to infinity. Write \(H\) for the height
of the shifted polygon at \(d\), fixed by the proof of BP2.1.
At \(t=0\) the horizontal face extends from \(d\) to \(d+n\).
In (2) the negative slopes after shifting sum to
\(-\sum(\tau_j-s)_+\). There are \(J\) such slopes and \(J\)
positive ones in the indicated ranks. Thus (5) holds, including
the case of a vertex in place of a horizontal segment.

We detail the local inputs to (4). In [ABGT, §§2–3, Propositions
3.2–3.3](https://arxiv.org/pdf/1807.10082v2#page=5), take \(p=2\),
\(N=1\), trivial character and Fricke eigenvalue \(-\sigma\).
The determinant is on overconvergent cusp forms, with integer
weight character \(x\mapsto x^k\). Each classical newform has
noncritical slope \(c<k-1\), and the old eigenvalues do not meet
either root by BC4. There is one Coleman family per normalized
eigenline as a germ, with analytic \(a_{2,f}(k')\), and their
linear factors divide this determinant with multiplicity.
The two sign products can be taken simultaneously since their
resultant at zero is nonzero, hence invertible after shrinking the
weight disc. Indeed a Bézout identity for these two polynomials
then shows that divisibility by each implies divisibility by the
product in the analytic ring.
Equivalently, on a sufficiently small disc the eigenforms stay
independent by a nonzero minor of their Fourier coefficients.
At every point their common \(U_2\)-eigenvalues then occur with at
least the corresponding multiplicities. Division by the product of
the linear factors has zero remainder there. This explains why
repeated values of \(a_2\) cause no simplicity assumption.

For \(u_f(t)=a_{2,f}(k+4t)/a_{2,f}(k)\) the Greenberg–Stevens
identity in exponent weight gives
\[
 \mathcal L_f=-2\,a'_{2,f}(k)/a_{2,f}(k),\qquad
                      u'_f(0)=-2\mathcal L_f .
\]
See [Bergdall, arXiv:1708.03663v2, Proposition 2.6 and Lemma 4.1,
especially (4.2)](https://arxiv.org/pdf/1708.03663v2)
and [Colmez, Astérisque 331 (2010), Theorem 0.5 and Corollary 0.7](https://www.numdam.org/article/AST_2010__331__13_0.pdf).
Bergdall states the formula for both signs of a cuspidal \(p\)-new
eigenform and uses it at two in §5. In Colmez's application the
Hodge–Tate weights are \(0,1-k'\), the Frobenius parameter is
\(a_p\) and the determinant is cyclotomic up to finite order.
The introductory exceptional-zero setting there uses the positive
sign. The logarithmic derivative is unchanged by a fixed unramified
quadratic twist at \(p\), which multiplies the Frobenius parameter by
\(-1\) and preserves the filtered-module invariant. No hypothesis on
a central complex value is used here.

Thus \(z=-2,\ A=2\) in (6). One unit of valuation comes from the
change of parameter and Greenberg–Stevens, the other from the
opposite sign in (8). This proves (9). In the Coleman eigenbasis
the constant term of \(U_2^2\) is \(2^{k-2}\mathrm{Id}\) and its
linear term is
\[
                  -4\cdot 2^{k-2}\operatorname{diag}(\mathcal L_f).
                                                                    \tag{10}
\]
An analytic basis change conjugates this linear term by its constant
matrix because the constant term of the operator is scalar. Equation
(10) proves the stated derivative valuations. In the exponent
coordinate \(k'-k\) divide (10) by four, and in \(w-w_k\) divide
by \(4\cdot5^k\log(5)\), of valuation four. \(\square\)

## Counting and the residual representation

Write \(\mathrm{wt}(a)\) for binary digit sum. The lower endpoint
\(q_0=i-r_j+e=3i+e-K\) in (1) is positive and
\(q_0+3r_j-1\le K\) as in BP2.1. The product of \(3r_j\)
consecutive integers is divisible by \((3r_j)!\), in turn divisible
by \((2r_j)!\,r_j!\). As \(v((2r)!)=r+v(r!)\), we have \(E_j\ge2r_j\).
On the other hand \(v(a!)=a-\mathrm{wt}(a)\) gives
\[
 E_j=2r_j+1+\mathrm{wt}(q_0-1)-\mathrm{wt}(q_0+3r_j-1)
                     +\mathrm{wt}(r_j)+\mathrm{wt}(r_j-1).
\]
On a hull block \([u,v']\) of increments, \(\tau_j\) is their
mean in the \(E\) convention. The first \(E_u\) is at most that
mean and the last \(E_{v'}\) is at least the mean, by the supporting
chord. Since \(r_j\) decreases, this proves
\[
          2r_j\le\tau_j\le2r_j+1+3(R+1).                      \tag{11}
\]
There are at most \(\lfloor(R+2)/4\rfloor\) paired positions with
\(\tau_j\le R\), since the positive \(r_j\) are spaced by two.
Each sign has at most one more rank. In particular any valuation
occurring with unequal multiplicities in the two signs is at least
\(-R-2\). The number of forms at such valuations through weight \(T\)
is \(O(T\log T)\), as suggested in [Bergdall–Pollack, §5.3,
p. 19](https://arxiv.org/pdf/2407.17411v2#page=19).

For the residual condition we include a check specific to this level.
The basis of BC4 can be rescaled to \(B^K A^e F^j\), \(1\le j<K\),
in the notation of [BC1 (2)–(3)](BUZZARD_CALEGARI.md#the-matrix-and-its-reflected-boundary),
where here \(F=\Delta(q^2)/\Delta(q)\). It is integral unit triangular
in the first \(K-1\) Fourier coefficients. Indeed \(B,A\) are integral
and reduce to 1 by their formulas, and \(F\) reduces to \(\Delta\)
by Frobenius. The Hecke operators at odd primes preserve the lattice
by the Fourier formula. Thus normalized eigenforms have integral
coefficients (the eigenvalues are integral, and the same lattice
works for \(U_2\) and composite Hecke operators), and each reduces
to a nonzero polynomial in \(\Delta\) with zero constant term.
For every odd prime \(\ell\), \(T_\ell\) acts after reduction by the
weight-independent formula of [Nicolas–Serre, arXiv:1204.1036v2,
§§2.2–2.4 and Theorem 5.1(ii)](https://arxiv.org/pdf/1204.1036v2).
It kills each odd power after iteration and commutes with the
substitution \(q\mapsto q^2\), so it is nilpotent on each bounded
span of powers, also over \(\overline{\mathbb F}_2\).
Consequently all \(a_\ell\) at odd primes reduce to zero.
The residual Frobenius polynomials are \((X-1)^2\). By Chebotarev
this holds on the entire finite image. Each element then has square
one, so the image is an elementary abelian 2-group, with only trivial
simple constituents in characteristic two. The same reasoning for
the level-one discriminant realizes the prescribed residual system
at tame level one.

**Proof of BP2.** For either sign put \(a=a_\sigma=k/24+O(1)\).
Order the valuations increasingly. For all except
\(\lfloor(R+2)/4\rfloor+1\) final entries, (9) and (11) give
\[
  \frac6k v(\mathcal L_{f_j})
    =-\frac{12}{k}(n+1-2j)+O((1+\log k)/k)
    =-1+\frac ja+O((1+\log k)/k)
\]
uniformly, since \(n=k/12+O(1)\).
The grid \(-1+j/a\) has cumulative error at most \(1/a\).
At any real threshold, shift the grid threshold both ways by the
uniform error and add the fraction of omitted positions. The limiting
distribution function is 1-Lipschitz, proving the claimed bound.
Omitting infinite valuations changes the distribution by at most
their proportion. Taking the mixture of the two signs preserves the
bound. For weights through \(T\) the denominator in each sign is
\(\asymp T^2\) and the errors in counts sum to \(O(T(1+\log T))\).
Finitely many small weights do not affect either conclusion. \(\square\)

## Sign refinement with An's hypotheses

**Corollary BPp (An's newform families).**
In the setting of
[An v2, §§2.12, 3 and 4](https://arxiv.org/pdf/2411.03278v2),
take \(p\ge11,\ p\nmid N\), a modular irreducible global residual
representation of positive multiplicity \(\mu=m(\bar r)\), locally
upper triangular with diagonal
\(\mathrm{unr}(\bar\alpha)\omega^{a+1+b},
\mathrm{unr}(\bar\beta)\omega^b\) as in Definition 1.5,
\(2\le a\le p-5,\ 0\le b\le p-2\).
Use the even weights \(k\equiv 2+a+2b\bmod(p-1)\) of the given
trivial-character component. Count the \(p\)-new family factors with
the multiplicities of his Proposition 4.10 and Lemma 4.12. Then
each \(a_p\)-sign separately gives the uniform limit on \([-1,0]\)
for \(2(p+1)v_p(\mathcal L_f)/((p-1)k)\), both at single weights
and cumulatively. The formulation uses the family factorization
in that lemma, with no passage to a count of distinct systems after
forgetting tame multiplicities.

**Proof.** Let \(\tau\) list the slopes of An's \(\Delta_k^+\)
repeated \(\mu\) times each, with their original horizontal lengths.
Take \(t=w-w_k,\ w_k=\exp(p(k-2))-1,\ R=M(k)\) as in Definition 3.4.
For each closed disc of rational depth \(>R\) take the analytic
degree \(n=\mu d_k^{\rm new}\) polynomial of Proposition 4.10(2),
in the convention \(\det(1-p^{-(k-2)/2}XU_p)\) on that summand.
These polynomials agree on smaller discs since they select the same
slopes with the corresponding eigenvalues, or by their common germ
from Lemma 4.12. In particular the factorization at the center is
(4) with \(d=H=0\). By Theorem 3.14 the slopes after shifting are
\(\pm(\tau_i-s)_+\) in pairs. This gives exactly (5) with no
assumption about the two sign dimensions or the slope-zero part
of the full Fredholm series. By Lemma 4.16, \(z=-1/(2p\exp(p(k-2)))\),
so \(A=-1\). Hence for **each** sign the valuations strictly below
\(1-M(k)\) are precisely
\[
                    \{1-\tau_i:\tau_i>M(k)\}.                 \tag{12}
\]
By Definition 2.6, \(d_k^{\rm new}=2k/(p+1)+O(1)\) is even.
By Lemma 3.8 and Corollary 3.19(3), only \(O(\log k)\) entries of
the half-list are \(\le M(k)\) for fixed data. Since both signs
contain the list (12) and their dimensions add to \(n\), each has
size \(n/2+O(\log k)\). An's Corollary 2.22 gives the uniform limit
for the normalized half-list on \([0,1]\). Repetition preserves it,
the discarded and additional entries have vanishing proportion,
and (12) reflects the interval with a translation tending to zero.
Averaging with the sign dimensions through \(T\) gives the cumulative
law. \(\square\)

This corollary imports An's stated analytic newform polynomial and
local diagonalization. BP2 uses neither of those results. No general
ghost or variation theorem for the other residual representations
and tame levels is asserted.

## Finite controls and review

The [checker](check_l_invariants_two.py) uses CPython 3.12.3 and
python-flint 0.9.0. Run from the repository root with the
[existing G2 functions](check_ghost_two.py) available.

~~~sh
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_l_invariants_two.py
~~~

For a leading square of size \(D\) in G2.1, expand at \(Z=K+t\)
through \(t^{\lceil n/2\rceil}\). The code uses the \(x=4F\) basis
and checks that all denominators are odd. Compute traces of powers
in this truncated ring modulo \(2^P\), \(P=cD+D+32\).
Newton's identities divide by \(i\) at stage \(i\), retaining at least
\(P-v(i!)\) bits by induction. The code checks divisibility before
inverting the odd part. After substitution of \(2^{-c}\sigma(1-y)\)
in the determinant the precision is at least \(P-v(D!)-cD\).

For omitted minors at Gauss depth four, a binomial of order \(l\)
loses at most \(l/16\) by counting the first four levels of multiples
as in [G2's truncation estimate](GHOST_TWO.md#a-collision-and-exact-controls).
The estimate holds for Gauss valuations since each linear factor
has truncated distance. For a principal index set, the sum of the
indices \(2i-j\) in a permutation term equals the sum of the row
indices. By G2.1 the error in the coefficient of \(t^j y^{a-j}\)
after the substitution has valuation at least
\[
 \min_{i\ge1}\left\{\frac{63}{16}
       \left(\frac{i(i-1)}2+D+1\right)-(c+1)i\right\}-4j.
\]
Extracting a \(y\)-coefficient uses integral binomials. The minimum
is finite to check by increasing first differences. Both precision
bounds must strictly exceed every observed valuation. Subtract
\(H+b+j\) from each observed valuation by (8), using the original
ghost tent height in degree \(d\) minus \(cd\) for \(H\).
Thus these tests recover signed Newton polygons from the operator
independently of (1). For a hand check at \(k=14\) one has \(d=0\),
\(r_1=1\), \(q=1,2,3\) and \(E_1=2>R=1\), predicting \(-4\) twice.

| \(k\) | \(D\) | Depths in (1) | \(a_2>0\) sign | \(a_2<0\) sign | Minimum precision margin |
|---:|---:|---|---|---|---:|
| 14 | 12 | 2 | −4 | −4 | 33 |
| 26 | 16 | 5 | −7, −2 | −7 | 39 |
| 38 | 20 | 8, 4 | −10, −6 | −10, −6 | 769/16 |
| 62 | 28 | 10, 10, 4 | −12, −12, −6 | −12, −12, −6 | 855/16 |
| 116 | 48 | 19, 19, 13, 10, 2 | −21, −21, −15, −12, 1 | −21, −21, −15, −12, −3 | 579/8 |

The first four controls agree with ABGT Table 1, reversing the sign
labels and sorting increasingly. The fifth uses the G2 example
where \(18,20\) pool to \(19,19\). The two fifth entries differ,
so equality of the entire signed lists even when dimensions coincide
would be false (compare ABGT v2, Conjecture 6.4(b), and Bergdall–Pollack
§5.3). The code also tests loss of the opposite-sign power in (8).
These are finite internal checks. No independent replay, formal
verification or external review is recorded. Review should check
the Gauss cuts through mergers, simultaneous division at two, the
signed extraction at the extra index, and the multiplicity conventions
in the separate application of An's results.
